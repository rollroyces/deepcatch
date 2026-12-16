#!/usr/bin/env python3
"""Is the 6-mer profile a replacement for the base, or does it add to it?

The question
------------
On the cohort the 6-mer end profile reads 0.9875 when it is added to the
5-channel profile, which reads 0.9770 on its own. That
number does not say which of the two things happened:

* the 6-mer profile **replaces** the 5-channel profile -- it carries the
  signal by itself, and the 5 channels are a summary of something the
  motif word says more directly;
* or it **adds** to it -- the 5-channel profile keeps its own signal and
  the motif word carries a second, independent one, so the two together
  read higher than either alone.

The two have different consequences, and only one of them can be the
headline: a representation that replaces the assay's profile is a
different assay, while one that adds to it is a second channel of the
same assay. So this script measures the arms that tell the two apart:

============================  ==========================================
arm                          what it answers
============================  ==========================================
``base``                     the 5-channel profile alone (0.9684)
``motif6``                   the 6-mer profile alone: does it carry
                             the signal by itself?
``base_motif6``              both, the configuration §4.2a measured
``motif6_permuted``          the same width, the same marginal
                             distribution, the values assigned to the
                             wrong samples: the control that says the
                             lift is in the assignment
============================  ==========================================

and it does so at three PCA budgets, because a 4096-dimensional block
measured through a 200-component PCA is not the same question as the
same block measured through a wider one: if the 6-mer's signal is
spread over many directions, a narrow PCA under-reads it, and the
"base + 6-mer" configuration would then be measuring the base's
directions and the motif's together rather than the motif's signal.

The controls are the repository's: the shared foldwise permuted labels
(``src/foundation/label_control.py``), the family's own permutation, and
the true-confound control in which the class is the study.

Usage:
    export DEEPCATCH_NAS_ROOT=<the share's root>
    python3 scripts/fragment_representation_role.py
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

#: The seeds and the classifier the benchmark's protocol uses.
SEEDS: Tuple[int, ...] = (42, 13, 7, 99, 1234)
#: The PCA budgets the arms are measured at.
PCA_BUDGETS: Tuple[int, ...] = (200, 400, 800)
#: The family this script is about.
FAMILY = "motif6"
#: How many draws the label null is repeated over.
NULL_DRAWS = 5


def _label_null(y: np.ndarray, seeds: Sequence[int], cache
                ) -> Dict[str, object]:
    """The foldwise permuted-label null, on the cached fold components.

    The representation is unsupervised, so the cached PCA stays valid:
    the labels are permuted inside the same fold blocks and the arm is
    refitted. Each seed's permutation is built on that seed's own fold
    blocks, and the null is repeated over several draws -- a
    class-count-preserving permutation leaves the AUC of a permuted label
    vector at 0.5 only in expectation, and the spread grows with how
    well the arm scores the real labels, so a single draw reads high
    for exactly the arms that score highest.
    """
    from cross_study_model_design import fit_predict, roc_auc_score
    from src.foundation.label_control import (assert_not_degenerate,
                                              foldwise_permuted_labels)

    per_draw: List[List[float]] = []
    for draw in range(NULL_DRAWS):
        per_seed: List[float] = []
        for sd in seeds:
            folds = [cache[(sd, fold)][:2] for fold in range(5)]
            y_perm = foldwise_permuted_labels(y, folds,
                                               seed=20261208 + draw)
            assert_not_degenerate(y, y_perm)
            oof = np.zeros(len(y))
            for fold in range(5):
                tr, te, ptr, pte = cache[(sd, fold)]
                oof[te] = fit_predict("lr", ptr, y_perm[tr], pte, sd)
            per_seed.append(round(float(roc_auc_score(y_perm, oof)), 4))
        per_draw.append(per_seed)
    means = [round(float(np.mean(row)), 4) for row in per_draw]
    return {
        "draws": NULL_DRAWS,
        "per_draw_mean_auc": means,
        "mean_auc": round(float(np.mean(means)), 4),
        "std_auc": round(float(np.std(means)), 4),
        "max_auc": round(float(np.max(means)), 4),
    }


def _true_confound(X: np.ndarray, y: np.ndarray, st: np.ndarray,
                   seeds: Sequence[int], pca_n: int) -> Dict[str, float]:
    """The true-confound control: the class is the study.

    Cancer = one study, healthy = the other. A model that separates them
    has separated the study, not the disease.
    """
    from cross_study_model_design import roc_auc_score, run_protocol

    studies = sorted(set(st.tolist()))
    out: Dict[str, float] = {}
    if len(studies) != 2:
        return out
    for left, right in ((studies[0], studies[1]), (studies[1], studies[0])):
        mask = ((y == 1) & (st == left)) | ((y == 0) & (st == right))
        oof, _, _, _ = run_protocol(X[mask], y[mask], st[mask],
                                    list(seeds), pca_n, ["lr"])
        out[f"cancer_{left}_healthy_{right}"] = round(
            float(roc_auc_score(y[mask], oof["lr"])), 4)
    return out


def _arm(name: str, X: np.ndarray, y: np.ndarray, st: np.ndarray,
         pca_n: int, seeds: Sequence[int],
         with_true_confound: bool = True) -> Dict[str, object]:
    """One arm: the protocol, the label null and the true-confound."""
    from cross_study_model_design import run_protocol

    _, per_seed, cache, _ = run_protocol(X, y, st, list(seeds), pca_n,
                                         ["lr"])
    aucs = [round(float(a), 4) for a in per_seed["lr"]]
    n_components = int(min(pca_n, min(X.shape[0] - 1, X.shape[1])))
    record: Dict[str, object] = {
        "name": name,
        "n_features": int(X.shape[1]),
        "pca_budget": int(pca_n),
        "pca_components_used": n_components,
        "per_seed_auc": aucs,
        "mean_auc": round(float(np.mean(aucs)), 4),
        "std_auc": round(float(np.std(aucs)), 4),
        "label_null": _label_null(y, seeds, cache),
    }
    # The true-confound control asks whether the *representation* separates
    # the studies; that is a question about the arm, not about how many
    # PCA components it is measured through, so it is asked once per arm,
    # at the benchmark's own budget.
    if with_true_confound:
        record["true_confound"] = _true_confound(X, y, st, seeds, pca_n)
    else:
        record["true_confound"] = {}
    return record


def _coverage_diagnostics(family: np.ndarray, y: np.ndarray
                          ) -> Dict[str, object]:
    """Is the family a proxy for the library's depth or its coverage?

    A deeper library observes more distinct k-mers, so its frequency
    vector is flatter and denser: the number of observed k-mers and the
    entropy of the distribution are both functions of the depth. If
    either of them reads as a class score, the family's signal is a
    depth proxy rather than sequence composition -- the shape of trap
    §4.2 measured on the motif cache, where the availability bit read
    AUC 0.2975 as a score.
    """
    from sklearn.metrics import roc_auc_score

    support = (family > 0).sum(axis=1).astype(float)
    weights = family / np.maximum(family.sum(axis=1, keepdims=True), 1e-12)
    # The logarithm is written into a zeroed array with `where`, so the
    # zero-frequency k-mers contribute 0 * 0 = 0 rather than 0 * whatever
    # an unwritten output slot happened to hold.
    log_weights = np.zeros_like(weights)
    np.log(weights, out=log_weights, where=weights > 0)
    entropy = -(weights * log_weights).sum(axis=1)
    out: Dict[str, object] = {}
    for name, score in (("support", support), ("entropy", entropy)):
        auc = float(roc_auc_score(y, score))
        out[name] = {
            "univariate_auc": round(auc, 4),
            "univariate_auc_from_the_other_side": round(1.0 - auc, 4),
            "min": round(float(np.min(score)), 4),
            "max": round(float(np.max(score)), 4),
        }
    return {"support_score": support, "entropy_score": entropy,
            "diagnostics": out}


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
                        help="which coverage channel the base matrix is "
                             "measured on "
                             "(docs/beachhead/GC_ARM_DECISION.md)")
    parser.add_argument("--family", default=FAMILY,
                        help="the family to measure (default: motif6)")
    parser.add_argument("--feature-dir", default=None,
                        help="the family cache (default: <nas>/projects/"
                             "deepcatch/fragment_features)")
    parser.add_argument("--out", default=str(
        _REPO / "results" / "fragment_representation_role.json"))
    args = parser.parse_args(argv)

    if args.nas_root is None:
        raise SystemExit("no NAS share: pass --nas-root or set "
                         "DEEPCATCH_NAS_ROOT")
    nas = Path(args.nas_root)
    feature_dir = Path(args.feature_dir) if args.feature_dir else \
        nas / "projects" / "deepcatch" / "fragment_features"

    started = time.time()
    from _paths import FEATURES_DIR, LABELS_TSV
    from cross_study_finallydb import (apply_cell_line_filter,
                                        load_labels_multiclass)
    from cross_study_model_design import paired_test
    from fragment_feature_families import load_family
    from load5_gc_corrected import (load5_gc_corrected,
                                     load5_gc_corrected_cv)
    from load5_with_motifs import _motif_block

    labels, studies, disease_class, publication = \
        load_labels_multiclass(str(LABELS_TSV), {"6", "8"})
    apply_cell_line_filter(labels, studies, disease_class, publication)

    legacy_dir = Path(str(FEATURES_DIR))
    _, order = _motif_block(labels, str(legacy_dir), "zero_fill")
    if args.representation == "per-sample-normalised":
        X_base, y_all, st_all = load5_gc_corrected(
            labels, studies, str(FEATURES_DIR), gc_corrected=False)
    else:
        X_base, y_all, st_all = load5_gc_corrected_cv(
        labels, studies, str(legacy_dir), seeds=SEEDS)
    position = {sample: index for index, sample in enumerate(order)}

    # The samples that have both a base-matrix row and the family's
    # vector, in the base matrix's row order.
    rows: List[int] = []
    kept: List[str] = []
    missing: List[str] = []
    for sample in order:
        vector = load_family(feature_dir, sample, args.family)
        if vector is None:
            missing.append(sample)
            continue
        rows.append(position[sample])
        kept.append(sample)
    if not kept:
        raise SystemExit(f"no sample has a {args.family} vector in "
                         f"{feature_dir}")
    X_base = X_base[np.asarray(rows)]
    y = y_all[np.asarray(rows)]
    st = st_all[np.asarray(rows)]
    family = np.vstack([load_family(feature_dir, sample, args.family)
                        for sample in kept])
    print(f"[role] {len(kept)} samples with both a base row and a "
          f"{args.family} vector; {len(missing)} without the vector",
          file=sys.stderr, flush=True)

    rng = np.random.default_rng(20261211)
    permuted = family[rng.permutation(len(family))]
    coverage = _coverage_diagnostics(family, y)
    diagnostics = coverage["diagnostics"]
    print(f"[role] depth/coverage diagnostics: support "
          f"{diagnostics['support']['univariate_auc']:.4f}, entropy "
          f"{diagnostics['entropy']['univariate_auc']:.4f}", file=sys.stderr,
          flush=True)

    matrices: Dict[str, np.ndarray] = {
        "base": X_base,
        args.family: family,
        f"base_{args.family}": np.hstack([X_base, family]),
        f"{args.family}_permuted": permuted,
        f"{args.family}_plus_support": np.hstack(
            [family, coverage["support_score"].reshape(-1, 1)]),
        f"{args.family}_plus_entropy": np.hstack(
            [family, coverage["entropy_score"].reshape(-1, 1)]),
    }

    results: List[Dict[str, object]] = []
    by_name: Dict[Tuple[str, int], Dict[str, object]] = {}
    for pca_n in PCA_BUDGETS:
        for name, matrix in matrices.items():
            record = _arm(name, matrix, y, st, pca_n, SEEDS,
                          with_true_confound=(pca_n == PCA_BUDGETS[0]))
            record["note"] = (
                "the family's own values permuted among the samples: the "
                "same width and the same marginal distribution, assigned to "
                "the wrong samples" if name.endswith("_permuted") else "")
            results.append(record)
            by_name[(name, pca_n)] = record
            print(f"[role] pca {pca_n:4d}  {name:16s} "
                  f"{record['mean_auc']:.4f}  label null "
                  f"{record['label_null']['mean_auc']:.4f}  confound "
                  f"{list(record['true_confound'].values())}",
                  file=sys.stderr, flush=True)

    comparisons: List[Dict[str, object]] = []
    for pca_n in PCA_BUDGETS:
        family_arm = by_name[(args.family, pca_n)]
        base_arm = by_name[("base", pca_n)]
        both_arm = by_name[(f"base_{args.family}", pca_n)]
        permuted_arm = by_name[(f"{args.family}_permuted", pca_n)]
        comparisons.append({
            "pca_budget": pca_n,
            "family_alone": family_arm["mean_auc"],
            "base_alone": base_arm["mean_auc"],
            "both": both_arm["mean_auc"],
            "family_permuted": permuted_arm["mean_auc"],
            "family_alone_minus_base": round(
                float(family_arm["mean_auc"]) - float(base_arm["mean_auc"]), 4),
            "both_minus_base": round(
                float(both_arm["mean_auc"]) - float(base_arm["mean_auc"]), 4),
            "both_minus_family_alone": round(
                float(both_arm["mean_auc"]) - float(family_arm["mean_auc"]), 4),
            "family_alone_vs_base_paired": paired_test(
                family_arm["per_seed_auc"], base_arm["per_seed_auc"]),
            "both_vs_base_paired": paired_test(
                both_arm["per_seed_auc"], base_arm["per_seed_auc"]),
            "family_alone_vs_permuted_paired": paired_test(
                family_arm["per_seed_auc"], permuted_arm["per_seed_auc"]),
        })

    payload = {
        "schema_version": "1.0",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "wall_seconds": round(time.time() - started, 1),
        "representation": args.representation,
        "question": "Does the 6-mer end profile replace the GC-corrected "
                    "5-channel profile, or does it add to it?",
        "cohort": {
            "n_samples": len(kept),
            "n_without_the_family_vector": len(missing),
            "samples_without_the_family_vector": missing[:50],
            "seeds": list(SEEDS),
            "pca_budgets": list(PCA_BUDGETS),
            "arm": "lr",
            "control": "the family's own values permuted among the samples",
        },
        "arms": results,
        "comparisons": comparisons,
        "depth_and_coverage": diagnostics,
    }
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2, sort_keys=True),
                        encoding="utf-8")
    print(f"[role] wrote {out_path}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
