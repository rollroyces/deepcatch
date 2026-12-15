#!/usr/bin/env python3
"""Does the 6-mer end profile transfer, or does it only fit the cohort?

The question
------------
The 6-mer end profile reads 0.9917 on the cohort's own protocol against
the 5-channel profile's 0.9770 -- the per-sample-normalised channel the
project stands behind -- and it does so at every length of the word.
(The reference here is the same channel the motif block was measured
against, which is why this experiment's verdict is about the motif
block and not about the choice of channel.) All of that is **in-domain**: cross-validation
inside the training cohort, over two studies that the folds mix.

This repository's tumour-naive claim rests on *transfer*. A
representation that wins in-domain and loses out-of-domain is not a
better representation; it is a better fit to the training cohort. So
the family is measured where the claim is made:

* **leave-one-study-out**, the repository's own LOSO benchmark
  (``scripts/cross_study_loso.py``), with the family as the whole
  representation and the 5-channel profile as the reference;
* **per-cancer type**, both pooled (the benchmark's own per-cancer
  table) and on the held-out publication (the LOSO benchmark's
  per-cancer one-vs-rest breakdown).

Everything is computed by the repository's own code -- the same
harmonization, the same seeded PCA, the same classifier, the same folds
-- with the representation swapped, so the numbers are comparable to
``results/cross_study_loso.json`` and
``results/cross_study_finallydb_with_motifs_per_cancer.json`` rather
than to a new benchmark.

The controls are the repository's: the family's own values permuted
among the samples (the assignment must carry the signal), the shared
foldwise/global permuted labels from
``src/foundation/label_control.py``, and the within-study
leave-one-cancer-type-out control, which separates "transfers to an
unseen study" from "detects an unseen cancer type".

Usage:
    export DEEPCATCH_NAS_ROOT=<the share's root>
    python3 scripts/fragment_family_transfer.py
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import numpy as np

_HERE = Path(__file__).resolve().parent
_REPO = _HERE.parent
if str(_REPO) not in sys.path:
    sys.path.insert(0, str(_REPO))
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

from _paths import NAS_ROOT  # noqa: E402

#: The benchmark's PCA budget and seeds (results/cross_study_loso.json).
PCA_N = 200
SEEDS = (42, 13, 7, 99, 1234)
#: The harmonization modes the LOSO benchmark reports.
MODES = ("self_zscore", "train_global")
#: The family this script measures.
FAMILY = "motif6"


def _family_matrix(feature_dir: Path, samples: Sequence[str], family: str
                   ) -> np.ndarray:
    """The family's matrix for these samples, in their order."""
    from fragment_feature_families import load_family

    rows = []
    missing = []
    for sample in samples:
        vector = load_family(feature_dir, sample, family)
        if vector is None:
            missing.append(sample)
            continue
        rows.append(vector)
    if missing:
        raise SystemExit(
            f"{len(missing)} samples have no {family} vector in "
            f"{feature_dir}: {missing[:10]}")
    return np.vstack(rows)


def _with(cohort: Dict[str, object], **changes) -> Dict[str, object]:
    """A copy of the cohort with some fields replaced."""
    out = dict(cohort)
    out.update(changes)
    return out


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--nas-root", default=(str(NAS_ROOT)
                                              if NAS_ROOT else None))
    parser.add_argument("--family", default=FAMILY)
    parser.add_argument("--feature-dir", default=None,
                        help="the family cache (default: <nas>/projects/"
                             "deepcatch/fragment_features)")
    parser.add_argument("--out", default=str(
        _REPO / "results" / "fragment_family_transfer.json"))
    args = parser.parse_args(argv)

    if args.nas_root is None:
        raise SystemExit("no NAS share: pass --nas-root or set "
                         "DEEPCATCH_NAS_ROOT")
    nas = Path(args.nas_root)
    feature_dir = Path(args.feature_dir) if args.feature_dir else \
        nas / "projects" / "deepcatch" / "fragment_features"

    started = time.time()
    import cross_study_finallydb as bench
    import cross_study_loso as loso
    from src.foundation.label_control import (assert_not_degenerate,
                                              global_permuted_labels)

    cohort = loso.load_cohort(str(bench.FEATURES_DIR), str(bench.LABELS_TSV),
                              {"6", "8"})
    samples = cohort["samples"]
    family = _family_matrix(feature_dir, samples, args.family)
    print(f"[transfer] {len(samples)} samples, family {args.family} "
          f"({family.shape[1]} dims)", file=sys.stderr, flush=True)

    rng = np.random.default_rng(20261211)
    permuted = family[rng.permutation(len(family))]
    y = np.asarray(cohort["y"], dtype=int)

    # The label null: a whole-vector permutation (the LOSO benchmark has
    # no folds to be local to). The shared implementation, from
    # src/foundation/label_control.py.
    y_null = global_permuted_labels(y, seed=20261211)
    assert_not_degenerate(y, y_null)

    cohorts = {
        "base": cohort,
        args.family: _with(cohort, X=family),
        f"{args.family}_permuted": _with(cohort, X=permuted),
        f"{args.family}_label_null": _with(cohort, X=family, y=y_null),
    }

    studies = sorted(set(cohort["study"].tolist()))
    loso_rows: List[Dict[str, object]] = []
    for train_study in studies:
        for test_study in studies:
            if train_study == test_study:
                continue
            for mode in MODES:
                for name, arm_cohort in cohorts.items():
                    row = loso.loso_direction(arm_cohort, train_study,
                                              test_study, PCA_N, mode)
                    row["representation"] = name
                    row["family"] = args.family
                    loso_rows.append(row)
                    auc = row.get("pooled_test_auc", {})
                    print(f"[transfer] {train_study:>9s} -> {test_study:<9s} "
                          f"{mode:12s} {name:24s} "
                          f"{auc.get('auc')}", file=sys.stderr, flush=True)

    # The in-domain reference per study, so a transfer number can be read
    # against the representation's own in-domain level.
    in_domain = []
    for name, arm_cohort in cohorts.items():
        for study in studies:
            reference = loso.in_domain_reference(arm_cohort, study, SEEDS,
                                                 PCA_N)
            reference["representation"] = name
            in_domain.append(reference)

    # The within-study leave-one-cancer-type-out control: it separates
    # "transfers to an unseen study" from "detects an unseen cancer type".
    cross_type = []
    for name, arm_cohort in cohorts.items():
        for study in studies:
            control = loso.within_study_cross_type_control(arm_cohort, study,
                                                          PCA_N)
            control["representation"] = name
            cross_type.append(control)

    # The pooled per-cancer table, on the benchmark's own protocol. It is
    # computed for the family and for its permuted control; the base's
    # table is already committed (results/per_cancer_sens_at_spec.json)
    # and recomputing it here would cost hours of PCA on 63,246
    # dimensions for a number that exists.
    per_cancer: Dict[str, object] = {}
    disease_class = dict(zip(samples, cohort["disease"].tolist()))
    for name, arm_cohort in cohorts.items():
        if name in ("base", f"{args.family}_label_null"):
            continue
        dc_arr, artifacts = bench._run_all_cancer_ovr(
            arm_cohort["X"], arm_cohort["y"], arm_cohort["study"], samples,
            disease_class, SEEDS, PCA_N, harmonize=True)
        cancer_types = sorted(
            {str(c) for c in set(dc_arr[(dc_arr != "HEALTHY") & (dc_arr != "")])})
        per_cancer[name] = bench.section_per_cancer(artifacts, cancer_types)
    per_cancer["base"] = {
        "note": "the base's pooled per-cancer table is committed in "
                "results/per_cancer_sens_at_spec.json; it is not recomputed "
                "here (PCA on 63,246 dimensions, hours of compute for a "
                "number that already exists)",
        "artifact": "results/per_cancer_sens_at_spec.json",
        "with_motifs_artifact": "results/cross_study_finallydb_with_motifs_"
                                 "per_cancer.json",
    }

    payload = {
        "schema_version": "1.0",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "wall_seconds": round(time.time() - started, 1),
        "question": "Does the 6-mer end profile transfer to an unseen "
                    "study and to an unseen cancer type, or does it only "
                    "fit the training cohort?",
        "config": {
            "family": args.family,
            "n_features": int(family.shape[1]),
            "n_samples": len(samples),
            "pca_n": PCA_N,
            "seeds": list(SEEDS),
            "classifier": "LogisticRegression(max_iter=2000)",
            "harmonization_modes": list(MODES),
            "protocol": "the repository's own leave-one-study-out benchmark "
                        "(scripts/cross_study_loso.py) and per-cancer table, "
                        "with the representation swapped",
        },
        "representations": {
            # The base comes from scripts/cross_study_loso.py, which loads
            # the sibling pipeline's `load5` -- the per-sample-normalised
            # channel (`cn = c100 / median(c100)`). It was labelled
            # "the GC-corrected 5-channel profile" while the GC
            # correction was the pipeline's default, which was wrong:
            # the base was never the corrected channel. The label is
            # corrected here because the whole point of this experiment
            # is that the family's transfer is measured against a base
            # that is NOT the one it was added to in the motif block.
            "base": "the per-sample-normalised 5-channel profile "
                    "(cross_study_loso.py's loader)",
            args.family: f"the {args.family} end profile, alone",
            f"{args.family}_permuted": "the family's own values permuted "
                                       "among the samples",
            f"{args.family}_label_null": "the shared permuted-label null",
        },
        "loso": loso_rows,
        "in_domain": in_domain,
        "within_study_cross_type": cross_type,
        "per_cancer_pooled": per_cancer,
    }
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2, sort_keys=True),
                        encoding="utf-8")
    print(f"[transfer] wrote {out_path}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
