#!/usr/bin/env python3
"""Is the tumour-naive benchmark a sequencing-depth artefact?

The question
------------
The flagship number -- the GC-corrected 5-channel profile on the
cross-study cohort -- is the one a low-cost product would rest on. But
the external validation's own depth control says something uncomfortable:
on publication 7 the model's AUC is 0.9444, and **regressing the score
on the sequencing depth drops it to 0.7436**. Depth on its own barely
separates the classes there (0.5342), so the model's separation is
largely running *along* the depth axis.

For a low-cost assay that is the difference between a product and a
measurement artefact: cheap means shallow, shallow means the depth gap
between cases and controls shrinks, and whatever the model was reading
along that axis goes with it.

So this script asks the question on the flagship cohort itself, and it
separates three readings that a product would care about differently:

* **the score-level reading** (conservative): the score is regressed on
  the depth and what is left is scored again. This removes every part of
  the score that happens to correlate with the depth, whether the depth
  caused it or not.
* **the feature-level reading**: the depth axis is regressed out of the
  *features*, per study, fitted on the train folds only -- the same
  discipline the GC correction uses -- so the model never sees the depth
  at all.
* **the transfer reading** (the one that decides the product): the model
  is trained on the DEEP half of the cohort and scored on the SHALLOW
  half, split *within* each study so the study cannot masquerade as the
  depth. If a deep-trained model scores the shallow half as well as it
  scores everything, the assay can run shallow.

And it reports the depth-stratified AUC, so the question "does the
separation survive in the shallow samples?" is answered directly rather
than inferred.

Usage:
    export DEEPCATCH_NAS_ROOT=<the share's root>
    python3 scripts/fragment_depth_invariance.py
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

_HERE = Path(__file__).resolve().parent
_REPO = _HERE.parent
if str(_REPO) not in sys.path:
    sys.path.insert(0, str(_REPO))
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

from representation import (  # noqa: E402
    DEFAULT_REPRESENTATION,
    REPRESENTATIONS,
)

from _paths import NAS_ROOT  # noqa: E402

SEEDS: Tuple[int, ...] = (42, 13, 7, 99, 1234)
PCA_N = 200
N_STRATA = 4


def _depth_by_sample(features_dir: Path, samples: Sequence[str]
                     ) -> Dict[str, float]:
    """Each sample's sequencing depth: the fragment count in its FSD."""
    out: Dict[str, float] = {}
    for sample in samples:
        path = features_dir / f"{sample}.fsd.json"
        if not path.is_file():
            continue
        with open(path, encoding="utf-8") as handle:
            out[sample] = float(json.load(handle)["fragment_count"])
    return out


def _orthogonalise_depth(Xtr: np.ndarray, Xte: np.ndarray,
                         st_tr: np.ndarray, st_te: np.ndarray,
                         d_tr: np.ndarray, d_te: np.ndarray
                         ) -> Tuple[np.ndarray, np.ndarray]:
    """Regress the depth axis out of the features, per study.

    The slope is fitted on the train rows of each study and applied to
    the test rows of the same study, with the train rows' mean depth as
    the origin -- no test information enters the fit.
    """
    Xtr = Xtr.copy()
    Xte = Xte.copy()
    for study in sorted(set(st_tr.tolist())):
        mtr = st_tr == study
        mte = st_te == study
        if not mtr.any() or not mte.any():
            continue
        d = d_tr[mtr]
        centred = d - d.mean()
        denominator = float((centred ** 2).sum())
        if denominator <= 0:
            continue
        beta = ((Xtr[mtr] - Xtr[mtr].mean(axis=0)) *
                centred[:, None]).sum(axis=0) / denominator
        Xtr[mtr] -= beta * centred[:, None]
        Xte[mte] -= beta * (d_te[mte] - d.mean())[:, None]
    return Xtr, Xte


def _fit_fold(Xtr: np.ndarray, ytr: np.ndarray, Xte: np.ndarray,
              seed: int, pca_n: int) -> np.ndarray:
    """One fold of the benchmark's own pipeline."""
    from sklearn.decomposition import PCA

    from cross_study_model_design import fit_predict

    n_components = int(min(pca_n, min(Xtr.shape[0], Xtr.shape[1])))
    pca = PCA(n_components=n_components, random_state=seed)
    pca.fit(Xtr)
    return fit_predict("lr", pca.transform(Xtr), ytr,
                       pca.transform(Xte), seed)


def _oof(X: np.ndarray, y: np.ndarray, st: np.ndarray,
         depth: Optional[np.ndarray], seeds: Sequence[int], pca_n: int,
         orthogonalise: bool) -> Tuple[np.ndarray, List[float], float]:
    """Out-of-fold scores, per seed, on the benchmark's own protocol.

    Per-study z-score harmonisation fitted on the train rows, then the
    optional depth step, then PCA (train only) and logistic regression
    (train only) -- the same pipeline as
    ``scripts/cross_study_model_design.py``.

    Returns the per-seed score matrices, the per-seed AUCs, and the AUC
    of the seed-averaged (pooled) score.
    """
    from sklearn.model_selection import StratifiedKFold

    from cross_study_model_design import harmonize

    seed_scores = []
    for seed in seeds:
        cv = StratifiedKFold(5, shuffle=True, random_state=seed)
        oof = np.zeros(len(y), dtype=float)
        for tr, te in cv.split(X, y):
            Xtr, Xte = X[tr].copy(), X[te].copy()
            Xtr, scalers = harmonize(Xtr, st[tr], None)
            Xte, _ = harmonize(Xte, st[te], scalers)
            if orthogonalise and depth is not None:
                Xtr, Xte = _orthogonalise_depth(
                    Xtr, Xte, st[tr], st[te], depth[tr], depth[te])
            oof[te] = _fit_fold(Xtr, y[tr], Xte, seed, pca_n)
        seed_scores.append(oof)
    scores = np.asarray(seed_scores)
    pooled = scores.mean(axis=0)
    return scores, [_auc(y, s) for s in scores], _auc(y, pooled)


def _auc(y: np.ndarray, score: np.ndarray) -> float:
    from sklearn.metrics import roc_auc_score

    return float(roc_auc_score(y, score))


def _depth_removed(y: np.ndarray, score: np.ndarray, depth: np.ndarray
                    ) -> float:
    """The score with the depth regressed out of it."""
    design = np.vstack([depth, np.ones_like(depth)]).T
    beta, *_ = np.linalg.lstsq(design, score, rcond=None)
    return _auc(y, score - design @ beta)


def _correlation(score: np.ndarray, depth: np.ndarray) -> float:
    """The point-biserial correlation between the score and the depth."""
    if np.std(score) == 0 or np.std(depth) == 0:
        return 0.0
    return float(np.corrcoef(score, depth)[0, 1])


def _strata(depth: np.ndarray, n_strata: int) -> List[np.ndarray]:
    """Depth strata, shallowest first, as row masks.

    The cuts are on the pooled depth distribution, and every stratum keeps
    both classes -- a stratum with one class has no AUC to report.
    """
    order = np.argsort(depth, kind="stable")
    masks: List[np.ndarray] = []
    for part in np.array_split(order, n_strata):
        mask = np.zeros(len(depth), dtype=bool)
        mask[part] = True
        masks.append(mask)
    return masks


def _split_deep_shallow(depth: np.ndarray, st: np.ndarray,
                        y: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """The deep and shallow halves, split within each study AND class.

    The split is made *within* each study, so that the deep half and the
    shallow half both contain both studies: otherwise "deep" and
    "shallow" would be confounded with the study, and the transfer would
    measure the study, not the depth.

    It is made within each CLASS as well, and that matters. Splitting on
    the depth alone lets the class balance drift between the halves --
    measured on this cohort, the deep half came out 62.7% cancer against
    the cohort's 57.9%, because the cancers happen to be the deeper
    libraries. A random-split control that is stratified by the label
    then has a differently balanced test set from the depth arm's, and
    the difference between the two arms is no longer attributable to the
    depth alone. Stratifying the depth split by the label as well puts
    both halves at the cohort's own class balance, so the two arms
    differ only in the depth.

    ``scripts/check_depth_split_balance.py`` measures both splits.
    """
    deep_rows: List[int] = []
    shallow_rows: List[int] = []
    for study in sorted(set(st.tolist())):
        idx = np.where(st == study)[0]
        for label in (0, 1):
            pool = idx[y[idx] == label]
            if len(pool) == 0:
                continue
            ordered = pool[np.argsort(depth[pool], kind="stable")]
            cut = len(ordered) // 2
            deep_rows.extend(ordered[cut:].tolist())
            shallow_rows.extend(ordered[:cut].tolist())
    return (np.asarray(deep_rows, dtype=int),
            np.asarray(shallow_rows, dtype=int))


def _train_and_score(X: np.ndarray, y: np.ndarray, st: np.ndarray,
                      depth: np.ndarray, train: np.ndarray, test: np.ndarray,
                      seeds: Sequence[int], pca_n: int,
                      orthogonalise: bool) -> List[float]:
    """Fit on ``train``, score ``test``, once per seed."""
    from cross_study_model_design import harmonize

    per_seed: List[float] = []
    for seed in seeds:
        Xtr, Xte = X[train].copy(), X[test].copy()
        Xtr, scalers = harmonize(Xtr, st[train], None)
        Xte, _ = harmonize(Xte, st[test], scalers)
        if orthogonalise:
            Xtr, Xte = _orthogonalise_depth(
                Xtr, Xte, st[train], st[test], depth[train], depth[test])
        score = _fit_fold(Xtr, y[train], Xte, seed, pca_n)
        per_seed.append(_auc(y[test], score))
    return per_seed


def _deep_shallow_transfer(X: np.ndarray, y: np.ndarray, st: np.ndarray,
                           depth: np.ndarray, seeds: Sequence[int],
                           pca_n: int, orthogonalise: bool
                           ) -> Dict[str, object]:
    """Train on the deep half of each study, score the shallow half.

    The paired controls matter as much as the arm itself:

    * ``random_split`` -- the same train/test *sizes*, but the rows are
      chosen at random. Any drop here is the cost of halving the
      training set, not of the depth. The depth arm is only about the
      depth if it drops *further* than this.
    * ``shallow_to_shallow`` -- train and test both inside the shallow
      half, so the model never sees a deep sample. This is the arm a
      cheap assay would actually run.
    """
    deep, shallow = _split_deep_shallow(depth, st, y)

    transfer = _train_and_score(X, y, st, depth, deep, shallow, seeds,
                                 pca_n, orthogonalise)

    # Train and score both inside the shallow half, on two disjoint
    # halves of it, so the number is held out rather than in-sample.
    shallow_only: List[float] = []
    for seed in seeds:
        rng = np.random.default_rng(seed)
        half = rng.permutation(shallow)
        cut = len(half) // 2
        shallow_only.extend(_train_and_score(
            X, y, st, depth, half[:cut], half[cut:], [seed], pca_n,
            orthogonalise))

    # The random control: per study, a random half of that study's rows
    # -- the same size as the deep half, drawn without looking at the
    # depth, and stratified by the label so both classes are present.
    random_split: List[float] = []
    for seed in seeds:
        rng = np.random.default_rng(seed)
        train_parts: List[np.ndarray] = []
        for study in sorted(set(st.tolist())):
            idx = np.where(st == study)[0]
            for label in (0, 1):
                pool = idx[y[idx] == label]
                if len(pool) == 0:
                    continue
                take = len(pool) // 2
                train_parts.append(rng.permutation(pool)[:take])
        train = np.concatenate(train_parts)
        test = np.setdiff1d(np.arange(len(y)), train)
        random_split.extend(
            _train_and_score(X, y, st, depth, train, test, [seed], pca_n,
                             orthogonalise))

    return {
        "n_train": int(len(deep)),
        "n_test": int(len(shallow)),
        "n_train_cancer": int((y[deep] == 1).sum()),
        "n_test_cancer": int((y[shallow] == 1).sum()),
        "train_cancer_fraction": round(float((y[deep] == 1).mean()), 4),
        "test_cancer_fraction": round(float((y[shallow] == 1).mean()), 4),
        "train_depth_median": int(np.median(depth[deep])),
        "test_depth_median": int(np.median(depth[shallow])),
        "per_seed_auc": [round(a, 4) for a in transfer],
        "mean_auc": round(float(np.mean(transfer)), 4),
        "random_split_control": {
            "per_seed_auc": [round(a, 4) for a in random_split],
            "mean_auc": round(float(np.mean(random_split)), 4),
            "note": "the same train size, the rows chosen at random and "
                    "stratified by the label: the drop this arm shows is "
                    "the cost of halving the training set, not of the "
                    "depth. The depth split is stratified by the label "
                    "too, so the two arms differ only in the depth",
        },
        "shallow_to_shallow": {
            "per_seed_auc": [round(a, 4) for a in shallow_only],
            "mean_auc": round(float(np.mean(shallow_only)), 4),
            "note": "trained and scored inside the shallow half only",
        },
        "depth_specific_drop": round(
            float(np.mean(random_split) - np.mean(transfer)), 4),
    }


def _arm_block(X: np.ndarray, y: np.ndarray, st: np.ndarray,
               depth: np.ndarray, seeds: Sequence[int], pca_n: int,
               orthogonalise: bool) -> Dict[str, object]:
    """One arm's numbers, under one of the two depth readings."""
    scores, per_seed, pooled = _oof(X, y, st, depth, seeds, pca_n,
                                     orthogonalise)
    pooled_score = scores.mean(axis=0)
    block: Dict[str, object] = {
        "headline_auc_mean_per_seed": {
            "mean": round(float(np.mean(per_seed)), 4),
            "std": round(float(np.std(per_seed, ddof=0)), 4),
        },
        "per_seed_auc": [round(a, 4) for a in per_seed],
        "pooled_score_auc": round(pooled, 4),
        "auc_with_depth_removed_from_the_score": round(
            _depth_removed(y, pooled_score, depth), 4),
        "correlation_score_with_depth": round(
            _correlation(pooled_score, depth), 4),
    }
    strata = []
    for i, mask in enumerate(_strata(depth, N_STRATA)):
        if len(set(y[mask].tolist())) < 2:
            continue
        strata.append({
            "stratum": i,
            "label": "shallowest" if i == 0 else (
                "deepest" if i == len(_strata(depth, N_STRATA)) - 1
                else f"middle_{i}"),
            "n": int(mask.sum()),
            "n_cancer": int((y[mask] == 1).sum()),
            "depth_median": int(np.median(depth[mask])),
            "auc": round(_auc(y[mask], pooled_score[mask]), 4),
        })
    block["depth_strata"] = strata
    block["deep_to_shallow_transfer"] = _deep_shallow_transfer(
        X, y, st, depth, seeds, pca_n, orthogonalise)
    return block


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--nas-root", default=(str(NAS_ROOT)
                                              if NAS_ROOT else None))
    parser.add_argument("--representation",
                        choices=REPRESENTATIONS,
                        default=DEFAULT_REPRESENTATION,
                        help="which coverage channel the depth arms are "
                             "measured on (docs/beachhead/GC_ARM_DECISION.md)")
    parser.add_argument("--out", default=str(
        _REPO / "results" / "fragment_depth_invariance.json"))
    args = parser.parse_args(argv)

    if args.nas_root is None:
        raise SystemExit("no NAS share: pass --nas-root or set "
                         "DEEPCATCH_NAS_ROOT")

    started = time.time()
    representation = args.representation
    from _paths import FEATURES_DIR, LABELS_TSV
    from cross_study_finallydb import (apply_cell_line_filter,
                                        load_labels_multiclass)
    from load5_gc_corrected import (load5_gc_corrected,
                                     load5_gc_corrected_cv)
    from load5_with_motifs import _motif_block

    labels, studies, disease_class, publication = load_labels_multiclass(
        str(LABELS_TSV), {"6", "8"})
    apply_cell_line_filter(labels, studies, disease_class, publication)
    _, order = _motif_block(labels, str(FEATURES_DIR), "zero_fill")
    position = {s: i for i, s in enumerate(order)}

    if representation == "per-sample-normalised":
        X, y_all, st_all = load5_gc_corrected(labels, studies,
                                              str(FEATURES_DIR),
                                              gc_corrected=False)
    else:
        X, y_all, st_all = load5_gc_corrected_cv(labels, studies,
                                                 str(FEATURES_DIR),
                                                 seeds=SEEDS)
    depths = _depth_by_sample(Path(FEATURES_DIR), order)
    samples = [s for s in order if s in depths]
    rows = np.asarray([position[s] for s in samples])
    X, y, st = X[rows], y_all[rows], st_all[rows]
    depth = np.asarray([depths[s] for s in samples], dtype=float)
    print(f"[depth] {len(samples)} samples with a fragment count",
          file=sys.stderr, flush=True)

    pooled = {
        "base": _arm_block(X, y, st, depth, SEEDS, PCA_N, False),
        "base_depth_orthogonalised": _arm_block(X, y, st, depth, SEEDS,
                                                PCA_N, True),
        "depth_alone": {
            "pooled_auc": round(_auc(y, depth), 4),
            "median_cancer": int(np.median(depth[y == 1])),
            "median_control": int(np.median(depth[y == 0])),
            "correlation_with_label": round(_correlation(depth, y), 4),
        },
    }

    per_study: Dict[str, object] = {}
    for study in sorted(set(st.tolist())):
        mask = st == study
        per_study[study] = {
            "n_samples": int(mask.sum()),
            "n_cancer": int((y[mask] == 1).sum()),
            "depth_median": int(np.median(depth[mask])),
            "base": _arm_block(X[mask], y[mask], st[mask], depth[mask],
                               SEEDS, PCA_N, False),
            "base_depth_orthogonalised": _arm_block(
                X[mask], y[mask], st[mask], depth[mask], SEEDS, PCA_N, True),
            "depth_alone_auc": round(_auc(y[mask], depth[mask]), 4),
        }
        print(f"[depth] {study}: base "
              f"{per_study[study]['base']['pooled_score_auc']:.4f} | "
              f"depth-orthogonalised "
              f"{per_study[study]['base_depth_orthogonalised']['pooled_score_auc']:.4f}",
              file=sys.stderr, flush=True)

    payload = {
        "schema_version": "1.0",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "wall_seconds": round(time.time() - started, 1),
        "representation": representation,
        "question": "Is the tumour-naive benchmark a sequencing-depth "
                    "artefact, and does it survive having the depth axis "
                    "regressed out of the features?",
        "config": {
            "coverage_channel": representation,
            "n_samples": len(samples),
            "n_cancer": int((y == 1).sum()),
            "n_healthy": int((y == 0).sum()),
            "seeds": list(SEEDS),
            "pca_n": PCA_N,
            "depth": "the per-sample fragment count (the FSD file's "
                     "fragment_count)",
            "orthogonalisation": "per study, fitted on the train folds "
                                 "only, the same discipline the GC "
                                 "correction uses",
            "deep_shallow_split": "within each study, at that study's own "
                                  "median depth, so the two halves both "
                                  "contain both studies",
        },
        "pooled": pooled,
        "per_study": per_study,
    }
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2, sort_keys=True),
                        encoding="utf-8")
    print(f"[depth] wrote {out_path}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
