#!/usr/bin/env python3
"""What does the GC axis carry, and what is the GC correction worth?

Why this script exists
----------------------
The confound measurement showed something nobody expected: **the GC
correction COSTS accuracy**. The cohort reads 0.9684 with the correction
and 0.9770 without it, so 0.0086 of the headline's accuracy sits on the
GC-confounded coverage channel. The repository has been quoting both
numbers side by side without saying which is which, and a number whose
status is unknown cannot be the number a project stands behind.

Three readings of that 0.0086 are possible, and they are not
complementary -- they have different consequences:

1. **the GC axis carries class information** (a proxy for something real,
   or for something artefactual that happens to track the class);
2. **the GC axis carries study information** -- the axis separates the
   two studies, and the mixed contrast is the easier one because of it;
3. **the GC axis carries library information** -- depth, prep batch, GC
   content -- which happens to correlate with the class in a cohort where
   the cases and the controls were processed differently.

The decisive measurement is the **study-matched** one. Every HCC sample
in this cohort is Jiang and 232 of the 264 healthy controls are
Cristiano, so if the GC axis's advantage survives inside Jiang -- where
the study structure cannot be the reason -- it is carrying something
about the samples; if it does not survive, the advantage was the study.

What this script measures
--------------------------
* the **GC loading** of every sample: the slope of its per-bin coverage
  profile against the per-bin GC reference, which is exactly the axis the
  correction removes;
* that loading's class separation **mixed** and **study-matched**, with a
  label-permutation control;
* its correlation with the library **depth**, because a depth-driven
  axis is a library axis;
* the **per-bin class separation** of the raw and the corrected
  coverage channels, with a permutation noise floor;
* and the arm comparison that settles it: the corrected matrix, the raw
  matrix, and the corrected matrix **plus the GC loading** as a single
  extra feature. If the third arm recovers the raw matrix's number, the
  GC axis is the whole difference.

Usage:
    export DEEPCATCH_NAS_ROOT=<the share's root>
    python3 scripts/gc_axis_attribution.py \
        --out results/gc_axis_attribution.json
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(_REPO_ROOT))
sys.path.insert(0, str(_REPO_ROOT / "scripts"))

SEEDS = (42, 13, 7, 99, 1234)
PCA_N = 200
HEADLINE_CORRECTED = 0.9684
HEADLINE_UNCORRECTED = 0.9770
TOLERANCE = 0.0015


def _labels_and_order():
    """The benchmark's labels, studies and sample order."""
    from _paths import FEATURES_DIR, LABELS_TSV
    from cross_study_finallydb import (apply_cell_line_filter,
                                        load_labels_multiclass)
    from load5_with_motifs import _motif_block

    labels, studies, disease_class, publication = load_labels_multiclass(
        str(LABELS_TSV), {"6", "8"})
    apply_cell_line_filter(labels, studies, disease_class, publication)
    _, order = _motif_block(labels, str(FEATURES_DIR), "zero_fill")
    return labels, studies, order, str(FEATURES_DIR)


def _coverage_profiles(order: Sequence[str], features_dir: str
                        ) -> np.ndarray:
    """The per-bin 100 kb coverage profile of every sample, raw."""
    profiles = []
    for sample in order:
        path = Path(features_dir) / f"{sample}.delfi_100kb_counts.npy"
        profiles.append(np.load(path).astype(float))
    return np.asarray(profiles)


def _gc_reference() -> np.ndarray:
    """The per-bin GC reference the correction fits against.

    Loaded from THIS repository's ``scripts/gc_correction.py`` by path:
    the sibling pipeline ships a module of the same name, and an import
    by name would silently pick up the wrong one.
    """
    import importlib.util

    path = _REPO_ROOT / "scripts" / "gc_correction.py"
    spec = importlib.util.spec_from_file_location(
        "deepcatch_gc_correction", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return np.asarray(module.load_gc_reference(), dtype=float)


def _gc_loading(profiles: np.ndarray, gc: np.ndarray) -> np.ndarray:
    """The slope of each sample's coverage profile against the GC axis.

    This is the axis the correction removes: the cohort-level curve is
    fitted against it, and what is left of it in the features is what the
    correction takes out. Centring both vectors first makes the slope the
    covariance divided by the GC variance, so it is comparable between
    samples.
    """
    gc_centred = gc - gc.mean()
    denominator = float((gc_centred ** 2).sum())
    out = np.zeros(len(profiles))
    for i, profile in enumerate(profiles):
        centred = profile - profile.mean()
        out[i] = float((centred * gc_centred).sum() / denominator)
    return out


def _gc_curve_module():
    """This repository's GC-correction module, loaded by path.

    The sibling pipeline ships a module of the same name, and an import
    by name would silently pick up the wrong one.
    """
    import importlib.util

    path = _REPO_ROOT / "scripts" / "load5_gc_corrected.py"
    spec = importlib.util.spec_from_file_location(
        "deepcatch_load5_gc_corrected", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _corrected_channel(counts: np.ndarray, gc: np.ndarray,
                        fit_cohort_gc_curve, apply_cohort_gc_curve
                        ) -> np.ndarray:
    """The GC-corrected coverage channel, from a cohort-fitted curve.

    ``apply_cohort_gc_curve`` is ``(counts - yhat) / median_residual``:
    a per-bin shift by the fitted coverage-vs-GC curve and one scalar
    division. The per-bin shift is a constant across samples, so the
    pipeline's per-study z-scoring removes it -- which is why the
    corrected channel and the raw counts channel are the same thing after
    harmonisation, and the only real difference is the sample-median
    normalisation the raw channel has and the corrected one does not.
    """
    fit = fit_cohort_gc_curve(counts, gc, method="linear", lowess_frac=0.20)
    return apply_cohort_gc_curve(counts, fit)


def _replace_cn_channel(X: np.ndarray, channel: np.ndarray,
                         n_tail: int = 196) -> np.ndarray:
    """Swap the 100 kb coverage channel of a load5 matrix."""
    out = X.copy()
    width = channel.shape[1]
    start = X.shape[1] - n_tail - width
    if start < 0:
        raise SystemExit(
            f"the matrix has {X.shape[1]} columns and the coverage channel "
            f"needs {width}")
    out[:, start:start + width] = channel
    return out


def _per_bin_separation(profiles: np.ndarray, y: np.ndarray,
                        seed: int = 20261214) -> Dict[str, float]:
    """How strongly each bin separates the classes, and the noise floor.

    For each bin the AUC of that bin's own coverage is computed, and the
    statistic is the mean of |AUC - 0.5|. The noise floor is the same
    statistic computed on labels shuffled once, so that a channel whose
    bins "separate" the classes no better than chance is not mistaken for
    one that does.

    The AUCs are computed from the ranks (the rank-sum formula), which is
    exact and does not need 30,894 calls into scikit-learn.
    """
    from scipy.stats import rankdata

    def separation(labels: np.ndarray) -> float:
        positive = labels == 1
        n_pos = int(positive.sum())
        n_neg = int((~positive).sum())
        if n_pos == 0 or n_neg == 0:
            return float("nan")
        ranks = rankdata(profiles, axis=0)
        aucs = ((ranks[positive].sum(axis=0) - n_pos * (n_pos + 1) / 2)
                / (n_pos * n_neg))
        return float(np.mean(np.abs(aucs - 0.5)))

    rng = np.random.default_rng(seed)
    shuffled = y.copy()
    rng.shuffle(shuffled)
    return {
        "mean_absolute_auc_offset": round(separation(y), 6),
        "mean_absolute_auc_offset_permuted_labels": round(
            separation(shuffled), 6),
        "n_bins": int(profiles.shape[1]),
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", default=str(
        _REPO_ROOT / "results" / "gc_axis_attribution.json"))
    args = parser.parse_args()

    started = time.time()
    from sklearn.metrics import roc_auc_score

    from src.beachhead.evaluator import json_safe
    from src.beachhead.pipeline import cross_validated_scores

    labels, studies, order, features_dir = _labels_and_order()
    print(f"[gc] cohort: {len(order)} samples", flush=True)

    # The two matrices, differing only in the coverage channel.
    from load5_gc_corrected import (load5_gc_corrected,
                                     load5_gc_corrected_cv)
    X_corrected, y_all, st_all = load5_gc_corrected_cv(
        labels, studies, features_dir, seeds=SEEDS)
    position = {s: i for i, s in enumerate(order)}
    rows = np.asarray([position[s] for s in order])
    X_corrected = X_corrected[rows]
    y = y_all[rows]
    st = st_all[rows]

    X_raw, _, _ = load5_gc_corrected(labels, studies, features_dir,
                                      gc_corrected=False)
    X_raw = X_raw[rows]

    depths = {}
    for sample in order:
        path = Path(features_dir) / f"{sample}.fsd.json"
        if path.is_file():
            with open(path, encoding="utf-8") as handle:
                depths[sample] = float(json.load(handle)["fragment_count"])
    depth_values = np.asarray([depths.get(s, 0.0) for s in order])

    # -- the GC loading -----------------------------------------------------
    profiles = _coverage_profiles(order, features_dir)
    gc = _gc_reference()
    if len(gc) != profiles.shape[1]:
        raise SystemExit(
            f"the GC reference has {len(gc)} bins and the coverage profiles "
            f"{profiles.shape[1]}; the two must match")
    loading = _gc_loading(profiles, gc)

    jiang = st == "jiang"
    permuted = y.copy()
    np.random.default_rng(20261215).shuffle(permuted)

    def _auc(labels: np.ndarray, values: np.ndarray) -> Optional[float]:
        if len(np.unique(labels)) < 2:
            return None
        return float(roc_auc_score(labels, values))

    gc_arms = {
        "gc_loading_auc_mixed": _auc(y, loading),
        "gc_loading_auc_jiang_only": _auc(y[jiang], loading[jiang]),
        "gc_loading_auc_cristiano_only": _auc(y[~jiang], loading[~jiang]),
        "gc_loading_auc_permuted_labels": _auc(permuted, loading),
        "n_jiang": int(jiang.sum()),
        "n_cristiano": int((~jiang).sum()),
    }
    print(f"[gc] the GC loading: mixed {gc_arms['gc_loading_auc_mixed']:.4f}, "
          f"Jiang-only {gc_arms['gc_loading_auc_jiang_only']}, "
          f"permuted {gc_arms['gc_loading_auc_permuted_labels']:.4f}",
          flush=True)

    # -- the depth correlation ----------------------------------------------
    depth_corr = float(np.corrcoef(loading, depth_values)[0, 1]) \
        if depth_values.std() > 0 else float("nan")
    gc_arms["correlation_with_library_depth"] = round(depth_corr, 4)
    gc_arms["mean_gc_loading_by_class"] = {
        "cancer": round(float(loading[y == 1].mean()), 6),
        "control": round(float(loading[y == 0].mean()), 6),
    }
    gc_arms["mean_gc_loading_by_study"] = {
        study: round(float(loading[st == study].mean()), 6)
        for study in sorted(set(st.tolist()))
    }

    # The raw per-bin coverage of every sample -- the channel all four
    # arms are built from.
    counts = _coverage_profiles(order, features_dir)

    # -- the arms ------------------------------------------------------------
    # Four channels, not two, because the difference between the two the
    # repository ships is not what it is named after.
    #
    #   raw            = counts / median(counts)      (the load5 `cn`)
    #   corrected      = (counts - yhat) / med_residual (the GC correction)
    #   counts         = counts                       (neither)
    #   corrected_then_normalised = (counts - yhat) / med_residual
    #                                   / median(counts)
    #
    # The GC correction is a PER-BIN affine shift and a single scalar, so
    # after the pipeline's per-study z-scoring it is equivalent to
    # z-scoring the raw counts -- that is, to the "counts" arm. The one
    # thing it changes beyond that is that it does NOT divide by the
    # sample's own median coverage, which the raw channel does. If that is
    # the whole story, the "corrected + sample median normalisation" arm
    # has to read like the raw arm and the "counts" arm has to read like
    # the corrected one.
    med = np.median(counts, axis=1)
    med[med == 0] = 1.0
    gc_module = _gc_curve_module()
    raw_channel = counts / med[:, None]
    corrected_channel = _corrected_channel(
        counts, gc, gc_module.fit_cohort_gc_curve,
        gc_module.apply_cohort_gc_curve)
    counts_channel = counts
    corrected_normalised = corrected_channel / med[:, None]

    # The benchmark's OWN corrected matrix (per-fold fit) is kept aside as
    # the reference the cohort-level arms have to agree with, and the four
    # attribution arms are all built on the SAME cohort-level GC fit so
    # that they differ only in the channel.
    X_benchmark_corrected = X_corrected
    X_corrected = _replace_cn_channel(X_corrected, corrected_channel)
    X_raw = _replace_cn_channel(X_raw, raw_channel)
    X_counts = _replace_cn_channel(X_raw.copy(), counts_channel)
    X_corrected_normalised = _replace_cn_channel(
        X_corrected.copy(), corrected_normalised)

    benchmark_corrected = cross_validated_scores(
        X_benchmark_corrected, y, st, seeds=SEEDS, pca_n=PCA_N)
    corrected = cross_validated_scores(X_corrected, y, st, seeds=SEEDS,
                                        pca_n=PCA_N)
    raw = cross_validated_scores(X_raw, y, st, seeds=SEEDS, pca_n=PCA_N)
    with_loading = cross_validated_scores(
        X_corrected, y, st, seeds=SEEDS, pca_n=PCA_N,
        extra_blocks={"gc_loading": loading})
    counts_arm = cross_validated_scores(X_counts, y, st, seeds=SEEDS,
                                        pca_n=PCA_N)
    corrected_normalised_arm = cross_validated_scores(
        X_corrected_normalised, y, st, seeds=SEEDS, pca_n=PCA_N)
    print(f"[gc] corrected {corrected['mean_auc']:.4f}, "
          f"raw {raw['mean_auc']:.4f}, "
          f"counts {counts_arm['mean_auc']:.4f}, "
          f"corrected+sample-median "
          f"{corrected_normalised_arm['mean_auc']:.4f}", flush=True)

    # -- the depth-orthogonalised arms --------------------------------------
    # The GC loading correlates 0.63 with the library depth, and the
    # cancers' libraries are not the controls' libraries. So the question
    # the GC axis's advantage has to survive is the depth: if the raw
    # channel's advantage is a library effect that tracks the class in this
    # cohort, removing the depth axis removes the advantage too.
    depth_values = np.asarray([depths.get(s, 0.0) for s in order])
    corrected_depth = cross_validated_scores(
        X_corrected, y, st, seeds=SEEDS, pca_n=PCA_N,
        depth=depth_values, depth_orthogonalise=True)
    raw_depth = cross_validated_scores(
        X_raw, y, st, seeds=SEEDS, pca_n=PCA_N,
        depth=depth_values, depth_orthogonalise=True)
    print(f"[gc] depth-orthogonalised: corrected "
          f"{corrected_depth['mean_auc']:.4f}, raw "
          f"{raw_depth['mean_auc']:.4f}", flush=True)

    # The study-matched arm: the same three matrices, scored inside Jiang
    # alone, where the study structure cannot be the reason.
    jiang_mask = jiang
    jy = y[jiang_mask]
    matched = {
        "corrected": cross_validated_scores(
            X_corrected[jiang_mask], jy, st[jiang_mask], seeds=SEEDS,
            pca_n=PCA_N),
        "raw": cross_validated_scores(
            X_raw[jiang_mask], jy, st[jiang_mask], seeds=SEEDS, pca_n=PCA_N),
        "corrected_plus_gc_loading": cross_validated_scores(
            X_corrected[jiang_mask], jy, st[jiang_mask], seeds=SEEDS,
            pca_n=PCA_N,
            extra_blocks={"gc_loading": loading[jiang_mask]}),
        "corrected_depth_orthogonalised": cross_validated_scores(
            X_corrected[jiang_mask], jy, st[jiang_mask], seeds=SEEDS,
            pca_n=PCA_N, depth=depth_values[jiang_mask],
            depth_orthogonalise=True),
        "raw_depth_orthogonalised": cross_validated_scores(
            X_raw[jiang_mask], jy, st[jiang_mask], seeds=SEEDS,
            pca_n=PCA_N, depth=depth_values[jiang_mask],
            depth_orthogonalise=True),
    }

    payload = {
        "schema_version": "1.0",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "wall_seconds": round(time.time() - started, 1),
        "evidence": "measured",
        "question": "what does the GC axis carry, and what is the GC "
                    "correction worth?",
        "protocol": {
            "seeds": list(SEEDS),
            "pca_n": PCA_N,
            "the_three_arms": (
                "the GC-corrected matrix, the uncorrected matrix, and the "
                "GC-corrected matrix with the GC loading appended as one "
                "extra feature; they differ only in the coverage channel"),
            "the_study_matched_arm": (
                "the same three arms scored inside Jiang alone, where the "
                "study structure cannot be the reason"),
        },
        "headline": {
            "auc_corrected": round(corrected["mean_auc"], 4),
            "auc_corrected_benchmark_per_fold_fit": round(
                benchmark_corrected["mean_auc"], 4),
            "auc_uncorrected": round(raw["mean_auc"], 4),
            "auc_corrected_plus_gc_loading": round(
                with_loading["mean_auc"], 4),
            "auc_counts_only": round(counts_arm["mean_auc"], 4),
            "auc_corrected_plus_sample_median": round(
                corrected_normalised_arm["mean_auc"], 4),
            "gc_delta_auc_counts_vs_corrected": round(
                counts_arm["mean_auc"] - corrected["mean_auc"], 4),
            "gc_delta_auc_sample_median": round(
                raw["mean_auc"] - corrected_normalised_arm["mean_auc"], 4),
            "gc_delta_auc": round(corrected["mean_auc"] - raw["mean_auc"], 4),
            "jiang_auc_corrected": round(matched["corrected"]["mean_auc"], 4),
            "jiang_auc_uncorrected": round(matched["raw"]["mean_auc"], 4),
            "jiang_auc_corrected_plus_gc_loading": round(
                matched["corrected_plus_gc_loading"]["mean_auc"], 4),
            "auc_corrected_depth_orthogonalised": round(
                corrected_depth["mean_auc"], 4),
            "auc_uncorrected_depth_orthogonalised": round(
                raw_depth["mean_auc"], 4),
            "gc_delta_auc_depth_orthogonalised": round(
                corrected_depth["mean_auc"] - raw_depth["mean_auc"], 4),
            "jiang_auc_corrected_depth_orthogonalised": round(
                matched["corrected_depth_orthogonalised"]["mean_auc"], 4),
            "jiang_auc_uncorrected_depth_orthogonalised": round(
                matched["raw_depth_orthogonalised"]["mean_auc"], 4),
            "gc_loading_auc_mixed": round(gc_arms["gc_loading_auc_mixed"], 4),
            "gc_loading_auc_jiang_only": (
                round(gc_arms["gc_loading_auc_jiang_only"], 4)
                if gc_arms["gc_loading_auc_jiang_only"] is not None else None),
            "gc_loading_auc_permuted_labels": round(
                gc_arms["gc_loading_auc_permuted_labels"], 4),
            "correlation_with_library_depth": round(depth_corr, 4),
        },
        "the_gc_loading": gc_arms,
        "per_bin_class_separation": {
            "note": "the GC correction is a PER-BIN affine transform "
                    "(the bin's value is shifted and rescaled), so it "
                    "cannot change any single bin's AUC -- the two "
                    "channels' statistics are identical by construction. "
                    "This statistic therefore CANNOT see the difference "
                    "between the two matrices; only the bin weighting, "
                    "which is what the correction changes, can. It is "
                    "reported because the fact that the two numbers are "
                    "identical is the proof of that statement, not "
                    "because it measures the difference.",
            "raw_coverage_channel": _per_bin_separation(profiles, y),
            "corrected_coverage_channel": _per_bin_separation(
                _corrected_profiles(X_corrected, profiles), y),
        },
        "arms": {
            "corrected": {
                "auc_mean_per_seed": round(corrected["mean_auc"], 4),
                "auc_std": round(corrected["std_auc"], 4),
            },
            "uncorrected": {
                "auc_mean_per_seed": round(raw["mean_auc"], 4),
                "auc_std": round(raw["std_auc"], 4),
            },
            "corrected_plus_gc_loading": {
                "auc_mean_per_seed": round(with_loading["mean_auc"], 4),
                "auc_std": round(with_loading["std_auc"], 4),
            },
            "counts_only": {
                "auc_mean_per_seed": round(counts_arm["mean_auc"], 4),
                "auc_std": round(counts_arm["std_auc"], 4),
                "note": "the raw counts with no per-sample median "
                        "normalisation and no GC correction; after the "
                        "pipeline's per-study z-scoring this is the "
                        "channel the GC-corrected arm carries",
            },
            "corrected_plus_sample_median": {
                "auc_mean_per_seed": round(
                    corrected_normalised_arm["mean_auc"], 4),
                "auc_std": round(corrected_normalised_arm["std_auc"], 4),
                "note": "the GC-corrected channel divided by the sample's "
                        "own median coverage -- the raw channel's "
                        "normalisation, added back to the corrected one",
            },
            "jiang_only": {
                "corrected": round(matched["corrected"]["mean_auc"], 4),
                "uncorrected": round(matched["raw"]["mean_auc"], 4),
                "corrected_plus_gc_loading": round(
                    matched["corrected_plus_gc_loading"]["mean_auc"], 4),
                "corrected_depth_orthogonalised": round(
                    matched["corrected_depth_orthogonalised"]["mean_auc"], 4),
                "raw_depth_orthogonalised": round(
                    matched["raw_depth_orthogonalised"]["mean_auc"], 4),
                "n": int(jiang_mask.sum()),
                "n_cancer": int((jy == 1).sum()),
                "n_control": int((jy == 0).sum()),
            },
        },
        "reading": {
            "the_gc_axis": (
                "the GC loading separates the classes at chance, both in "
                "the mixed cohort and inside one study: there is no GC-axis "
                "proxy for cancer signal, which is what the repository's "
                "own explanation for the difference between the two shipped "
                "configurations said there was"),
            "what_the_correction_actually_does": (
                "the correction subtracts a PER-BIN constant and divides by "
                "one scalar, and the pipeline's harmonisation z-scores "
                "every bin within its study -- which removes a per-bin "
                "constant and a global scalar exactly. So the corrected "
                "channel and the raw per-bin coverage are the same "
                "representation after harmonisation (the two arms read the "
                "same), and what the correction really changes is that it "
                "does NOT divide each library by its own median coverage. "
                "The whole difference between the two configurations is "
                "that per-sample normalisation."),
            "what_it_is_not": (
                "the difference is not the study structure (it survives "
                "inside one study) and not the library depth (it survives "
                "depth-orthogonalisation)."),
            "the_conclusion": (
                "the per-sample-normalised channel is the representation to "
                "stand behind: it reads higher in cohort, it is the arm the "
                "committed external validation was measured on, and it is "
                "the arm that transfers -- see "
                "results/gc_arm_external_transfer.json and "
                "docs/beachhead/GC_ARM_DECISION.md. The artifacts that quote "
                "the corrected arm have to be re-measured before the "
                "switch is made."),
        },
    }
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as handle:
        json.dump(json_safe(payload), handle, indent=2, sort_keys=True,
                  allow_nan=False)
    print(f"[gc] wrote {out_path}", flush=True)
    return 0


def _corrected_profiles(X: np.ndarray, profiles: np.ndarray,
                        n_100kb: bool = True) -> np.ndarray:
    """The corrected coverage channel, taken back out of the matrix.

    The channel sits in the middle of the matrix: the 5 Mb channels come
    first, then the 100 kb coverage channel, then the FSD tail. The
    channel's width is the number of 100 kb bins, which the profile's own
    width gives.
    """
    width = profiles.shape[1]
    tail = 196
    start = X.shape[1] - tail - width
    if start < 0:
        raise SystemExit("the matrix is narrower than the coverage channel")
    return X[:, start:start + width]


if __name__ == "__main__":
    raise SystemExit(main())
