#!/usr/bin/env python3
"""Does more data from another cohort move the cross-study AUC?

Why this exists
---------------
`docs/AI_LEVERAGE_PLAN.md` names the representation as the lever -- the
model class is not what limits the benchmark -- and points at one source of
extra data that is already on disk: the feature cache holds **322 samples
from publications 1, 7 and 9** with the same five channels as the
cross-study cohort (300 cancer, 22 control, recorded in
`data/external_cohort/manifest.json`).

This script asks whether those 322 samples move the pooled cross-study AUC,
and it asks it the way the benchmark is asked: the same features, the same
folds, the same seeds, the same harmonization and the same controls.

The arms
--------
* ``baseline`` -- the benchmark exactly as it stands. It must reproduce the
  committed headline of its own channel (0.9770 +/- 0.0013 on the
  per-sample-normalised channel, 0.9684 +/- 0.0027 on the GC-corrected
  variant), and it does or the run stops.
* ``extra_repr`` -- the extra samples join the *representation* (the PCA is
  fitted on the training rows plus the extra rows); the classifier still
  sees only the training rows. The extra rows' labels are not used.
* ``extra_train`` -- the extra samples join the *training set* with their
  own labels; the representation is fitted on the training rows alone.
* ``extra_both`` -- both.
* ``extra_train_shuffled`` -- ``extra_train`` with the extra rows' labels
  permuted. If the arms agree, the extra cohort changed the model by its
  *data* and not by its *labels*; if they differ, the labels did it.

The controls
------------
* the foldwise permuted-label null, which is what makes the AUC readable;
* the true-confound control -- cancer = Jiang only, healthy = Cristiano
  only -- which must collapse, because a model that separates two studies
  has separated the study rather than the cancer.

One caveat is stated in the artifact: the extra rows' coverage channel is
corrected with a cohort-level GC curve rather than a fold curve, because
the benchmark's own matrix carries a fold-averaged correction. The curve is
label-free and it touches only the extra rows, so no label crosses into the
evaluated cohort.

Usage:
    python scripts/cross_study_extra_cohort.py \\
        --out-json results/cross_study_extra_cohort.json
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from datetime import datetime, timezone

import numpy as np
from sklearn.decomposition import PCA
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(_HERE)
for _path in (_REPO, _HERE):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from representation import (  # noqa: E402
    DEFAULT_REPRESENTATION,
    REPRESENTATIONS,
)

from _paths import FEATURES_DIR, LABELS_TSV  # noqa: E402
from cross_study_finallydb import (  # noqa: E402
    DEFAULT_PCA_N, DEFAULT_SEEDS, apply_cell_line_filter, load_labels_multiclass,
)
from cross_study_model_design import (  # noqa: E402
    auc_rank, fit_predict, harmonize, paired_test,
)
from load5_gc_corrected import (  # noqa: E402
    apply_cohort_gc_curve, fit_cohort_gc_curve, load_gc_reference,
)

EXTRA_FEATURES_DIR = os.path.join(_REPO, "data", "external_cohort", "features")
EXTRA_MANIFEST = os.path.join(_REPO, "data", "external_cohort", "manifest.json")
REPO_GC_NPY = os.path.join(_REPO, "data", "reference", "hg38_100kb_gc_per_bin.npy")
SIBLING_GC_NPY = os.path.expanduser(
    "~/cfdna-fragmentomics-pipeline/data/references/hg38_100kb_gc.npy")

_CHANNELS = ("delfi_5mb_ratio", "delfi_5mb_coverage", "delfi_100kb_ratio",
             "delfi_100kb_counts")

# The committed pooled headline of EACH channel. The run's baseline arm
# must reproduce the one it was measured on, or the comparison against
# the extra cohorts is void: a run on the other channel would be
# compared against a number it cannot reach.
COMMITTED_HEADLINE = {
    "per-sample-normalised": 0.9770,
    "gc-corrected": 0.9684,
}


def load_channel_blocks(feat_dir: str, sample_ids):
    """The five channels of each sample, kept as separate blocks.

    Samples without the full set are skipped, and the ids that were kept
    are returned with the blocks so the rows can be lined up.
    """
    blocks = {name: [] for name in _CHANNELS}
    fsd = []
    kept = []
    for sid in sample_ids:
        paths = {name: os.path.join(feat_dir, f"{sid}.{name}.npy")
                 for name in _CHANNELS}
        fsd_path = os.path.join(feat_dir, f"{sid}.fsd.json")
        if not all(os.path.exists(p) for p in paths.values()):
            continue
        if not os.path.exists(fsd_path):
            continue
        for name in _CHANNELS:
            blocks[name].append(np.load(paths[name]).astype(np.float32))
        with open(fsd_path) as handle:
            bins = json.load(handle)["size_bins"]
        keys = sorted(bins, key=lambda k: int(k.split("-")[0]))
        fsd.append(np.asarray([bins[k] for k in keys], dtype=np.float32))
        kept.append(sid)
    out = {name: np.asarray(values) for name, values in blocks.items()}
    out["fsd"] = np.asarray(fsd)
    return kept, out


def assemble(blocks, c100_values):
    """load5's row layout: 5mb ratio, 5mb coverage, 100kb ratio, coverage, FSD."""
    return np.hstack([blocks["delfi_5mb_ratio"], blocks["delfi_5mb_coverage"],
                      blocks["delfi_100kb_ratio"], c100_values, blocks["fsd"]])


def extra_cohort():
    """The 322 samples from publications 1, 7 and 9, with their labels."""
    manifest = json.load(open(EXTRA_MANIFEST, encoding="utf-8"))
    rows = {r["sample"]: r for r in manifest["samples"]}
    sample_ids = sorted(rows)
    kept, blocks = load_channel_blocks(EXTRA_FEATURES_DIR, sample_ids)
    if len(kept) != len(sample_ids):
        raise SystemExit(
            f"the extra cohort's features are incomplete: {len(kept)} of "
            f"{len(sample_ids)} samples carry all five channels")
    y = np.asarray([rows[s]["label"] for s in sample_ids], dtype=int)
    study = np.asarray([f"p{rows[s]['publication']}" for s in sample_ids])
    return sample_ids, blocks, y, study


def run_arm(X, y, st, extra_X, extra_y, extra_st, seeds, pca_n, arm):
    """One arm's out-of-fold scores.

    ``arm`` is one of baseline, extra_repr, extra_train, extra_both,
    extra_train_shuffled. The extra rows are harmonised once, with their own
    per-publication scalers, because they are never a test fold.
    """
    if arm == "extra_train_shuffled":
        rng = np.random.default_rng(seeds[0])
        extra_y = rng.permutation(extra_y)
    scores = np.zeros(len(y), dtype=float)
    per_seed = []
    for sd in seeds:
        cv = StratifiedKFold(5, shuffle=True, random_state=sd)
        seed_oof = np.zeros(len(y), dtype=float)
        for tr, te in cv.split(X, y):
            Xtr, Xte = X[tr].copy(), X[te].copy()
            Xtr, scalers = harmonize(Xtr, st[tr], None)
            Xte, _ = harmonize(Xte, st[te], scalers)
            Xex = extra_X.copy()
            Xex, _ = harmonize(Xex, extra_st, None)
            # The benchmark's own representation: sklearn's PCA inside the
            # fold, seeded with the fold's seed, so the baseline arm is the
            # committed pipeline and not a variant of it.
            if arm in ("extra_repr", "extra_both"):
                fit_matrix = np.vstack([Xtr, Xex])
            else:
                fit_matrix = Xtr
            max_pca = min(fit_matrix.shape[0], fit_matrix.shape[1])
            pca = PCA(n_components=min(pca_n, max_pca),
                      random_state=sd).fit(fit_matrix)
            Ptr = pca.transform(Xtr)
            Pte = pca.transform(Xte)
            if arm in ("extra_train", "extra_both",
                       "extra_train_shuffled"):
                Pex = pca.transform(Xex)
                model_x = np.vstack([Ptr, Pex])
                model_y = np.concatenate([y[tr], extra_y])
            else:
                model_x, model_y = Ptr, y[tr]
            seed_oof[te] = fit_predict("lr", model_x, model_y, Pte, sd)
        per_seed.append(float(roc_auc_score(y, seed_oof)))
        scores += seed_oof
    return scores / len(seeds), per_seed


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--features-dir", default=str(FEATURES_DIR))
    ap.add_argument("--labels-multiclass", default=str(LABELS_TSV))
    ap.add_argument("--gc-npy", default=None)
    ap.add_argument("--seeds", type=int, nargs="+", default=DEFAULT_SEEDS)
    ap.add_argument("--pca", type=int, default=DEFAULT_PCA_N)
    ap.add_argument("--representation",
                    choices=REPRESENTATIONS,
                    default=DEFAULT_REPRESENTATION,
                    help="which coverage channel the cohort is scored on "
                         "(docs/beachhead/GC_ARM_DECISION.md)")
    ap.add_argument("--out-json", default="results/cross_study_extra_cohort.json")
    args = ap.parse_args()

    gc_npy = args.gc_npy
    if gc_npy is None:
        gc_npy = REPO_GC_NPY if os.path.exists(REPO_GC_NPY) else SIBLING_GC_NPY
    if not os.path.exists(gc_npy):
        print(f"no GC reference at {gc_npy}")
        return 1

    labels, studies, disease_class, publication = load_labels_multiclass(
        args.labels_multiclass, {"6", "8"})
    apply_cell_line_filter(labels, studies, disease_class, publication)

    from load5_gc_corrected import (load5_gc_corrected,
                                     load5_gc_corrected_cv)
    if args.representation == "per-sample-normalised":
        X, y, st = load5_gc_corrected(
            labels, studies, args.features_dir, gc_corrected=False)
    else:
        X, y, st = load5_gc_corrected_cv(
            labels, studies, args.features_dir, seeds=args.seeds,
            gc_npy=gc_npy)
    print(f"evaluated cohort: {X.shape[0]} samples x {X.shape[1]} features, "
          f"cancer {(y == 1).sum()}, healthy {(y == 0).sum()}")

    sample_ids, blocks, extra_y, extra_st = extra_cohort()
    gc_ref = load_gc_reference(gc_npy=gc_npy)
    kept_cohort, cohort_blocks = load_channel_blocks(
        args.features_dir, sorted(labels))
    print(f"  the evaluated cohort's own coverage block: {len(kept_cohort)} "
          f"samples (the benchmark matrix carries {X.shape[0]})")
    fit = fit_cohort_gc_curve(cohort_blocks["delfi_100kb_counts"], gc_ref)
    extra_c100 = apply_cohort_gc_curve(
        blocks["delfi_100kb_counts"], fit)
    extra_X = assemble(blocks, extra_c100)
    print(f"extra cohort: {extra_X.shape[0]} samples x {extra_X.shape[1]} "
          f"features, cancer {(extra_y == 1).sum()}, healthy {(extra_y == 0).sum()}")

    arms = {}
    baseline_scores, baseline_seed = run_arm(
        X, y, st, extra_X, extra_y, extra_st, args.seeds, args.pca, "baseline")
    arms["baseline"] = (baseline_scores, baseline_seed)

    # The gate: the benchmark's own number, or the comparison is void.
    gate = round(float(np.mean(baseline_seed)), 4)
    committed = COMMITTED_HEADLINE[args.representation]
    print(f"gate: this run's baseline reads {gate} (the committed headline is "
          f"{committed:.4f})")
    if abs(gate - committed) > 5e-3:
        print("  the baseline does not reproduce the committed headline; "
              "stopping")
        return 1

    for arm in ("extra_repr", "extra_train", "extra_both",
                "extra_train_shuffled"):
        scores, per_seed = run_arm(
            X, y, st, extra_X, extra_y, extra_st, args.seeds, args.pca, arm)
        arms[arm] = (scores, per_seed)
        print(f"  {arm}: mean {np.mean(per_seed):.4f} "
              f"(delta {np.mean(per_seed) - np.mean(baseline_seed):+.4f})")

    # the permuted-label null, on the arm that uses the extra labels
    rng = np.random.default_rng(args.seeds[0])
    y_perm = rng.permutation(y)
    null_scores, null_seed = run_arm(
        X, y_perm, st, extra_X, extra_y, extra_st, args.seeds, args.pca,
        "extra_both")
    null_auc = round(float(np.mean(null_seed)), 4)
    print(f"  permuted-label null (extra_both): {null_auc}")

    # the true-confound control: cancer = Jiang only, healthy = Cristiano only
    confound = {}
    for arm in ("baseline", "extra_both"):
        mask = ((y == 1) & (st == "jiang")) | ((y == 0) & (st == "cristiano"))
        # The extra cohort is left intact: it is training data, and the
        # control asks whether the *evaluated* cohort's separation is a
        # study effect, not whether a third cohort helps.
        scores, per_seed = run_arm(
            X[mask], y[mask], st[mask], extra_X, extra_y, extra_st,
            args.seeds, args.pca, arm)
        confound[arm] = round(float(np.mean(per_seed)), 4)
        print(f"  true-confound, {arm}: {confound[arm]}")

    payload = {
        "schema_version": "1.0",
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "representation": args.representation,
        "question": "Does the 322 samples from publications 1, 7 and 9 move "
                    "the pooled cross-study AUC, and is any movement the "
                    "extra data's labels or its features?",
        "cohorts": {
            "evaluated": {"publications": [6, 8], "n": int(X.shape[0]),
                          "n_cancer": int((y == 1).sum()),
                          "n_healthy": int((y == 0).sum())},
            "extra": {"publications": [1, 7, 9], "n": int(extra_X.shape[0]),
                      "n_cancer": int((extra_y == 1).sum()),
                      "n_healthy": int((extra_y == 0).sum()),
                      "source": "data/external_cohort/manifest.json"},
        },
        "protocol": {
            "seeds": list(args.seeds),
            "cv": "5-fold StratifiedKFold, pooled over seeds",
            "pca_n": args.pca,
            "harmonization": "per-study z-score, fitted on the training rows",
            "classifier": "LogisticRegression(max_iter=2000)",
            "extra_rows_preprocessing":
                "the extra rows' coverage channel is corrected with a "
                "cohort-level GC curve (label-free, and it touches only the "
                "extra rows); the benchmark's own matrix carries a "
                "fold-averaged correction",
        },
        "gate": {"baseline_mean": gate, "committed_headline": committed,
                 "matches": abs(gate - committed) <= 5e-3},
        "arms": {
            arm: {"mean_auc_per_seed": round(float(np.mean(vals)), 4),
                  "std_auc_per_seed": round(float(np.std(vals)), 4),
                  "per_seed_auc": [round(v, 6) for v in vals],
                  "pooled_auc": round(float(roc_auc_score(y, scores)), 4),
                  "paired_vs_baseline": paired_test(vals, baseline_seed)}
            for arm, (scores, vals) in arms.items()},
        "controls": {
            "permuted_label_null_auc": null_auc,
            "true_confound_auc": confound,
            "reading": "The null has to sit at chance and the true-confound "
                       "control has to collapse, or the arms' numbers are not "
                       "cancer numbers.",
        },
    }

    os.makedirs(os.path.dirname(args.out_json) or ".", exist_ok=True)
    with open(args.out_json, "w") as handle:
        json.dump(payload, handle, indent=2)
        handle.write("\n")
    print(f"\n  wrote {args.out_json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
