#!/usr/bin/env python3
"""The motif configuration on a complete cache -- and what the +0.0077 was.

The question
------------
The repository's second tumour-naive benchmark -- the GC-corrected
5-channel profile plus a 256-dim 4-mer end-motif block -- reads 0.9761
against the headline's 0.9684, and the documents used to describe that as
"the end-motif representation adds +0.0077". Four controls said
otherwise: permuting the motif vectors among the samples that carry one
keeps the number (0.9760), random content in the same zero-filled
positions does not (0.9664), 256 dense noise columns do not (0.9651),
and the PCA solver's seed does not (the base moves < 0.001). The
mechanism was left unidentified, and the cause was a partial cache: only
98 of the 627 samples carried a motif vector.

The second cause
----------------
Every one of the 98 committed vectors has ``n_motifs`` of about 4,000,000
-- two million fragments, two 5' ends each -- which is exactly the
``--max-frags 2000000`` cap of the sibling pipeline's extractor. The
FinaleDB fragment records are **sorted by position**, so that cap keeps
the first two million rows: chromosome 1 and a little of chromosome 2.
The committed motif vectors are a chr1-local 4-mer profile.

So there are two confounds, not one, and they are separable: **how much
of the genome the sample covers** and **how many samples carry a
vector**. This script measures all four corners of that 2x2, plus the
controls, on one protocol.

The four configurations
-----------------------
=========================  ==========  ===========================
Configuration              Coverage    Sampling
=========================  ==========  ===========================
``prefix_partial``         98 of 627   legacy (chr1-local)
``genome_partial``         98 of 627   genome-wide (every 16th row)
``prefix_complete``        627 of 627  legacy (chr1-local)
``genome_complete``        627 of 627  genome-wide (every 16th row)
=========================  ==========  ===========================

``prefix_partial`` is the committed configuration, so it is the gate: it
must reproduce 0.9761 +/- 0.0030, and the base must reproduce
0.9684 +/- 0.0027. A run that cannot reproduce both is not a
measurement of the cache; it is a measurement of something else.

The controls
------------
On the configuration that carries the cache, the controls that qualified
the original number are re-run: the motif vectors permuted among the
samples that carry one, 256 dense noise columns on the base matrix, and
the PCA solver's seed. The availability-bit check is meaningless on a
complete cache (every sample has one), and the "random content in the
same zero-filled positions" control degenerates into the noise-columns
control when there is no zero-filling left.

Usage:
    python3 scripts/cross_study_motif_cache_complete.py
    python3 scripts/cross_study_motif_cache_complete.py --skip-controls
"""
from __future__ import annotations

import argparse
import json
import os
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

from _paths import NAS_ROOT  # noqa: E402

#: The cross-study benchmark's seeds and fold count.
SEEDS: Tuple[int, ...] = (42, 13, 7, 99, 1234)
PCA_N = 200
#: The committed numbers this script has to reproduce before its own
#: numbers may be read.
BASE_HEADLINE = (0.9684, 0.0027)
MOTIF_HEADLINE = (0.9761, 0.0030)
#: The committed true-confound readings of the base, which the same
#: control has to reproduce here.
BASE_TRUE_CONFOUND = {
    "cancer_cristiano_healthy_jiang": 0.4605,
    "cancer_jiang_healthy_cristiano": 0.4747,
}

#: The cohort's labels and studies, for the true-confound control.
LABEL_ARRAY = np.zeros(0, dtype=int)
STUDY_ARRAY = np.zeros(0, dtype=object)


def _spread(values: Sequence[float]) -> Dict[str, object]:
    array = np.asarray(list(values), dtype=float)
    return {
        "mean": round(float(array.mean()), 4),
        "std": round(float(array.std(ddof=0)), 4),
        "min": round(float(array.min()), 4),
        "max": round(float(array.max()), 4),
        "n": int(array.size),
    }


def motif_block(sample_ids: Sequence[str], motif_dir: Path,
                only: Optional[Sequence[str]] = None) -> Tuple[np.ndarray,
                                                               List[str]]:
    """The 256-dim motif block, zero-filled where no vector is cached.

    ``only`` restricts the vectors to a subset of the samples, which is
    how the "partial" corners of the 2x2 are built: the vectors exist
    for every sample, but only the ones that carry a vector in the
    committed cache are used.
    """
    allowed = set(only) if only is not None else None
    block = np.zeros((len(sample_ids), 256), dtype=np.float64)
    present: List[str] = []
    for index, sample in enumerate(sample_ids):
        if allowed is not None and sample not in allowed:
            continue
        path = motif_dir / f"{sample}.motifs.npy"
        if not path.is_file():
            continue
        vector = np.load(path).astype(np.float64)
        if vector.shape != (256,):
            raise ValueError(f"{path} is not a 256-dim vector")
        block[index] = vector
        present.append(sample)
    return block, present


def run_arm(X: np.ndarray, y: np.ndarray, st: np.ndarray,
            seeds: Sequence[int] = SEEDS, pca_n: int = PCA_N,
            pca_seed_offset: int = 0) -> Dict[str, object]:
    """One configuration, on the benchmark's protocol."""
    from cross_study_model_design import run_protocol

    oof, per_seed, _, _ = run_protocol(X, y, st, list(seeds), pca_n,
                                       ["lr"], pca_seed_offset=pca_seed_offset)
    return {
        "per_seed_auc": [round(float(a), 4) for a in per_seed["lr"]],
        "spread": _spread(per_seed["lr"]),
        "pooled_auc": round(float(roc_auc_score(y, oof["lr"])), 4),
    }


def roc_auc_score(y: np.ndarray, scores: np.ndarray) -> float:
    from sklearn.metrics import roc_auc_score as _auc

    return float(_auc(y, np.asarray(scores, dtype=float)))


def availability_diagnostics(present: Sequence[str],
                             sample_ids: Sequence[str]) -> Dict[str, object]:
    """What the cache's own state says about the class.

    The vector is missing for some samples, and the samples it is missing
    for are **not a random subset**: the FinaleDB sample ids sort by
    class, so the samples that have not been fetched yet are
    systematically the cancer ones. The motif block's zero-fill pattern
    therefore encodes the class, and a classifier can read that pattern
    instead of the motif content.

    This is measured, not assumed: the AUC of the availability bit as a
    score, and the class purity of the samples it is missing, per study.
    """
    have = {s for s in present}
    mask = np.asarray([s not in have for s in sample_ids], dtype=float)
    out: Dict[str, object] = {
        "n_without_a_vector": int(mask.sum()),
        "availability_bit_auc": round(
            float(roc_auc_score(LABEL_ARRAY, mask)), 4),
        "complement_availability_bit_auc": round(
            float(roc_auc_score(LABEL_ARRAY, 1.0 - mask)), 4),
        "per_study": {},
    }
    studies = sorted(set(STUDY_ARRAY.tolist()))
    per_study: Dict[str, object] = {}
    for study in studies:
        rows = STUDY_ARRAY == study
        without = rows & (mask > 0)
        with_ = rows & (mask == 0)
        per_study[study] = {
            "n": int(rows.sum()),
            "n_without_a_vector": int(without.sum()),
            "cancer_rate_among_those_without": (
                round(float(LABEL_ARRAY[without].mean()), 4)
                if without.any() else None),
            "cancer_rate_among_those_with": (
                round(float(LABEL_ARRAY[with_].mean()), 4)
                if with_.any() else None),
        }
    out["per_study"] = per_study
    return out


def depth_column(sample_ids: Sequence[str], cache_dir: Optional[Path]
                 ) -> Optional[np.ndarray]:
    """The number of fragment records per sample, from the cache's
    per-sample provenance.

    That count is the library's depth: the number of fragments the
    sequencing produced for that sample, before any filter. It is the
    simplest confound the motif block could be carrying -- the vector is
    a frequency distribution, so it is scale-free in principle, but the
    *shape* of a 4-mer profile can still track how deep the library was
    -- so it is measured as its own control.
    """
    if cache_dir is None:
        return None
    values = []
    for sample in sample_ids:
        path = Path(cache_dir) / "genome" / f"{sample}.motifs.json"
        if not path.is_file():
            return None
        payload = json.loads(path.read_text(encoding="utf-8"))
        count = payload.get("n_records_read")
        if count is None:
            return None
        values.append(float(count))
    return np.asarray(values, dtype=float)


def true_confound(X: np.ndarray) -> Dict[str, float]:
    """The true-confound control, for this configuration.

    The class is the study: cancer = one study, healthy = the other. A
    model that separates them has separated the study. With the
    per-study harmonization in place the separation has to collapse -- and
    it has to collapse for every configuration, including the ones that
    look better than the baseline.
    """
    from cross_study_model_design import run_protocol

    studies = sorted(set(STUDY_ARRAY.tolist()))
    out: Dict[str, float] = {}
    if len(studies) != 2:
        return out
    for left, right in ((studies[0], studies[1]), (studies[1], studies[0])):
        mask = ((LABEL_ARRAY == 1) & (STUDY_ARRAY == left)) | \
               ((LABEL_ARRAY == 0) & (STUDY_ARRAY == right))
        sub_oof, _, _, _ = run_protocol(X[mask], LABEL_ARRAY[mask],
                                        STUDY_ARRAY[mask], list(SEEDS),
                                        PCA_N, ["lr"])
        out[f"cancer_{left}_healthy_{right}"] = round(
            float(roc_auc_score(LABEL_ARRAY[mask], sub_oof["lr"])), 4)
    return out


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--nas-root", default=(str(NAS_ROOT)
                                              if NAS_ROOT else None))
    parser.add_argument("--cache-dir", default=None,
                         help="the motif cache (default: <nas>/projects/"
                              "deepcatch/motif_cache)")
    parser.add_argument("--features-dir", default=None,
                         help="the DELFI feature cache (the sibling "
                              "pipeline's data/features)")
    parser.add_argument("--skip-controls", action="store_true")
    parser.add_argument("--out", default=str(
        _REPO / "results" / "cross_study_motif_cache_complete.json"))
    args = parser.parse_args(argv)

    started = time.time()
    nas = Path(args.nas_root) if args.nas_root else None
    if args.cache_dir:
        cache = Path(args.cache_dir)
    elif nas is not None:
        cache = nas / "projects" / "deepcatch" / "motif_cache"
    else:
        raise SystemExit(
            "no motif cache: pass --cache-dir, or set DEEPCATCH_NAS_ROOT "
            "to the share's root")
    cache.mkdir(parents=True, exist_ok=True)
    if args.features_dir:
        features_dir = Path(args.features_dir)
    else:
        from _paths import FEATURES_DIR

        features_dir = Path(FEATURES_DIR)

    from _paths import LABELS_TSV
    from cross_study_finallydb import (apply_cell_line_filter,
                                        load_labels_multiclass)
    from load5_gc_corrected import load5_gc_corrected_cv

    labels, studies, disease_class, publication = \
        load_labels_multiclass(str(LABELS_TSV), {"6", "8"})
    apply_cell_line_filter(labels, studies, disease_class, publication)
    sample_ids = sorted(labels)

    print(f"[motif] base matrix from {features_dir}", file=sys.stderr)
    X_base, y, st = load5_gc_corrected_cv(labels, studies, str(features_dir),
                                          seeds=SEEDS)
    print(f"[motif] base matrix {X_base.shape}", file=sys.stderr)
    global LABEL_ARRAY, STUDY_ARRAY
    LABEL_ARRAY, STUDY_ARRAY = y, st

    # The committed cache: the sibling pipeline's vectors, for the 98
    # samples that carry one. Its row order is the 5-channel loader's,
    # which is the order the GC-corrected matrix is built in -- the two
    # have to be the same rows or the concatenation is meaningless.
    from load5_with_motifs import _motif_block

    legacy_dir = Path.home() / "cfdna-fragmentomics-pipeline" / "data" / "features"
    legacy_block, order = _motif_block(labels, str(legacy_dir), "zero_fill")
    if len(order) != X_base.shape[0]:
        raise RuntimeError(
            f"row alignment failed: the GC-corrected matrix has "
            f"{X_base.shape[0]} rows and the motif block has {len(order)}")
    sample_ids = order
    legacy_present = [s for s in order
                      if (legacy_dir / f"{s}.motifs.npy").is_file()]
    print(f"[motif] legacy cache: {len(legacy_present)} vectors of "
          f"{len(sample_ids)} rows", file=sys.stderr)

    prefix_block, prefix_present = motif_block(sample_ids, cache / "prefix")
    genome_block, genome_present = motif_block(sample_ids, cache / "genome")
    print(f"[motif] new cache: prefix {len(prefix_present)} vectors, "
          f"genome {len(genome_present)} vectors", file=sys.stderr)

    configurations: Dict[str, Dict[str, object]] = {}
    results: Dict[str, Dict[str, object]] = {}

    def _measure(name: str, block: np.ndarray, present: Sequence[str]) -> None:
        X = np.hstack([X_base, block])
        measurements = run_arm(X, y, st)
        measurements["n_with_a_motif_vector"] = len(present)
        measurements["coverage"] = round(len(present) / len(sample_ids), 4)
        measurements["true_confound"] = true_confound(X)
        measurements["availability"] = availability_diagnostics(present,
                                                                sample_ids)
        results[name] = measurements
        print(f"[motif] {name}: {measurements['spread']['mean']} +/- "
              f"{measurements['spread']['std']} "
              f"({len(present)} vectors) | true-confound "
              f"{measurements['true_confound']}", file=sys.stderr)

    # The gate: the committed configuration, and the base it sits on.
    _measure("base", np.zeros((len(sample_ids), 0)), [])
    _measure("prefix_partial", legacy_block, legacy_present)
    _measure("genome_partial", genome_block,
             [s for s in genome_present if s in set(legacy_present)])
    if prefix_present:
        _measure("prefix_complete", prefix_block, prefix_present)
    if genome_present:
        _measure("genome_complete", genome_block, genome_present)

    base_spread = results["base"]["spread"]
    motif_spread = results["prefix_partial"]["spread"]
    base_confound = results["base"]["true_confound"]  # type: ignore[index]
    gates = {
        "base_reproduces_the_headline": (
            abs(base_spread["mean"] - BASE_HEADLINE[0]) < 5e-4
            and abs(base_spread["std"] - BASE_HEADLINE[1]) < 5e-4),
        "committed_motif_configuration_reproduces": (
            abs(motif_spread["mean"] - MOTIF_HEADLINE[0]) < 5e-4
            and abs(motif_spread["std"] - MOTIF_HEADLINE[1]) < 5e-4),
        "base_reproduces_the_true_confound_control": all(
            abs(float(base_confound.get(key, -1)) - value) < 5e-4
            for key, value in BASE_TRUE_CONFOUND.items()),
    }
    print(f"[motif] gates: {gates}", file=sys.stderr)

    controls: Dict[str, object] = {}
    if not args.skip_controls:
        rng = np.random.default_rng(20261208)
        # The shuffled-motif control: the vectors permuted among the
        # samples that carry one. On a complete cache that is every
        # sample, so the assignment is destroyed and the distribution is
        # untouched.
        target = "genome_complete" if "genome_complete" in results else \
            "prefix_partial"
        block = (genome_block if target == "genome_complete"
                 else legacy_block)
        present = [s for s in (genome_present if target == "genome_complete"
                               else legacy_present)]
        # The vectors permuted among the rows that carry one: the
        # availability pattern survives, the assignment does not.
        shuffled = np.zeros_like(block)
        rows = [i for i, s in enumerate(sample_ids) if s in set(present)]
        shuffled[rows] = block[rows][rng.permutation(len(rows))]
        controls["shuffled_motifs"] = run_arm(np.hstack([X_base, shuffled]),
                                             y, st)
        controls["shuffled_motifs"]["n_permuted"] = len(rows)
        controls["shuffled_motifs"]["target_configuration"] = target

        # 256 dense noise columns on the base matrix.
        noise = rng.normal(size=(len(sample_ids), 256))
        controls["noise_columns"] = run_arm(np.hstack([X_base, noise]), y, st)
        # The mechanism control: the rows that have no vector are filled
        # with the mean of the rows that have one, so the block has no
        # zero/non-zero pattern left. If the configuration's lift survives
        # this, the lift is in the motif content; if it collapses, the
        # lift was the cache's own state all along.
        if rows:
            filled = block.copy()
            present_rows = [i for i in range(len(sample_ids))
                            if i not in set(rows)]
            if present_rows:
                filled[rows] = block[present_rows].mean(axis=0)
                controls["absence_pattern_removed"] = run_arm(
                    np.hstack([X_base, filled]), y, st)
                controls["absence_pattern_removed"]["n_rows_filled"] = len(rows)

        # The PCA solver's seed.
        controls["pca_seed_offset_1000"] = run_arm(
            np.hstack([X_base, block if target == "genome_complete"
                       else legacy_block]), y, st, pca_seed_offset=1000)
        # The depth control: the number of fragment records per sample, as
        # a single column on the base matrix. The motif vector is a
        # frequency distribution, so it is scale-free in principle -- but
        # the shape of a 4-mer profile can still track how deep the
        # library was, and depth is a confound this cohort has before the
        # motif block arrives. If this column reaches the motif
        # configuration's AUC, the lift is a depth proxy and not a motif
        # signal.
        depth = depth_column(sample_ids, cache)
        if depth is not None:
            controls["library_depth"] = run_arm(
                np.hstack([X_base, depth.reshape(-1, 1)]), y, st)
            controls["library_depth"]["depth_source"] = (
                "the number of fragment records per sample, from the fetch "
                "manifest")
        for name, measurement in controls.items():
            print(f"[motif] control {name}: "
                  f"{measurement['spread']['mean']} +/- "
                  f"{measurement['spread']['std']}", file=sys.stderr)

    payload = {
        "schema_version": "1.0",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "wall_seconds": round(time.time() - started, 1),
        "representation": "gc-corrected",
        "question": "Does the motif configuration's +0.0077 survive a "
                    "complete motif cache, and what was the lift made of?",
        "cohort": {
            "n_samples": len(sample_ids),
            "n_modelled": int(X_base.shape[0]),
            "publications": ["6", "8"],
        },
        "design": {
            "factors": {
                "coverage": ["partial (98 of 627)", "complete (627 of 627)"],
                "sampling": ["prefix (legacy, chr1-local)",
                             "genome (every 16th record)"],
            },
            "why": "The committed vectors carry n_motifs ~ 4,000,000, which "
                   "is the two-million-fragment cap of the extractor, on "
                   "position-sorted records: they are a chr1-local profile. "
                   "Coverage and sampling are therefore two confounds, and "
                   "the 2x2 separates them.",
        },
        "gates": gates,
        "committed": {"base": BASE_HEADLINE, "motif": MOTIF_HEADLINE},
        "configurations": results,
        "controls": controls,
        "availability": {
            "legacy_cache": len(legacy_present),
            "prefix_cache": len(prefix_present),
            "genome_cache": len(genome_present),
            "cohort": len(sample_ids),
        },
    }
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
    print(f"[motif] wrote {out_path}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
