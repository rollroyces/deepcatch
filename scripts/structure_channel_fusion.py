#!/usr/bin/env python3
"""The methylation structure channel, inside the repository's fusion layer.

What this measures
------------------
The structure channel is a methylation channel that reads the JOINT
pattern of which CpGs were called, instead of one locus at a time. It was
measured on its own, on one cohort
(``results/geo_gse124600_ai_early_detection.json``: out-of-fold AUC 0.9159
against the called-locus count's 0.7688). A channel that is good on its
own is not yet a good *fusion* member: the fusion layer has to be able to
carry it, and the gain has to survive the controls.

This script therefore does four things.

**Part A -- the fused model, on the only paired cross-platform cohort in
this repository.** The publication-7 cohort (the FinaleMe T-series) is the
only place where the same library has BOTH a fragmentomics feature vector
and a decoded methylation matrix. The pairing is not assumed: every
library's SRA run id in ``data/external_cohort/manifest.json`` (the
fragmentomics extraction) is compared with the run id in the cohort's
``cohort_seqruns.tsv`` (the methylation libraries), and the labels are
compared with the cohort's own ``cohort_labels.tsv``. All 31 run ids and
all 31 labels match. The structure channel goes into the fusion layer's
``meth`` slot through the existing
``src/foundation/regularized_fusion.py::regularized_late_fusion_3`` -- no
new estimator.

The protocol is the cross-study benchmark's protocol applied to this
cohort: five seeds (42, 13, 7, 99, 1234), five folds, pooled out-of-fold
AUC, per-seed spread as a population standard deviation (ddof=0). The one
difference from the benchmark is that the folds are **grouped by base
sample**: the cohort ships replicate libraries (``TBR911.rep1`` and
``TBR911.rep2`` are the same patient), and a fold that put a patient's two
libraries on opposite sides would leak the patient into the test fold.

**Part A2 -- the same fusion layer on the cohort where the channel has
power.** Part A's cohort is saturated (the fragmentomics channel alone
reaches the cohort's ceiling), so it cannot show whether the fusion layer
*carries* a good channel. GSE124600 is that cohort: 274 plasma samples,
142 cancer and 132 healthy, where the structure channel reads 0.9159 and
the called-locus count reads 0.7688. It has no fragmentomics, so the
fusion there is methylation-only and the count occupies the fragmentomics
slot; the panel slot is absent again. This part is **supplementary**: it
answers "can the fusion layer carry the channel?", not "what does the
channel add to the multi-modal model?".

**Part B -- the cross-study benchmark gate.** The benchmark itself is
re-measured (the committed headline of the channel it runs on --
0.9770 +/- 0.0013 on the per-sample-normalised channel, 0.9684 +/-
0.0027 on the GC-corrected variant), and the
overlap between the benchmark's sample ids and every methylation cohort in
this repository is measured. That overlap is **zero**, so the benchmark
cohort cannot carry a methylation channel at all: the benchmark is the
protocol and the yardstick here, not the cohort. This is a measured data
gap and it is reported as one -- the structure channel is not scored on
the 627-sample cohort, because no methylation matrix exists for any of
those samples.

**Part C -- the controls.** Every fused number is accompanied by the three
controls that decide whether it means anything:

* the **shuffled channel** -- the structure channel's per-sample scores
  permuted among the samples. The distribution is preserved and the
  assignment destroyed, so the arm answers "does the fused model need the
  channel, or does it just need a third column?";
* the **noise channel** -- the same slot filled with iid Gaussian noise of
  the channel's own scale;
* the **label permutation** -- the whole pipeline re-run on labels
  permuted inside each fold's blocks, using the repository's single
  implementation (``src/foundation/label_control.py``), with the
  degenerate-permutation guard.

and by the **depth controls**, because this cohort's methylation data is a
coverage mask (see "What this is not" below): the called-locus count's
own AUC, the observation count's own AUC, and a depth-matched pass in
which every sample is capped at the same number of loci, so the count
carries no information at all.

What this is not
----------------
* Part A's cohort is **31 libraries from 25 patients**, not 627 samples. A
  difference of a few AUC points here is not a result.
* The decoded matrices are **methylated-CpG call matrices on chr22 only**,
  and every observed CpG in them is 100% methylated (no unmethylated
  observation exists in the public deposit). The "call matrix" the
  structure channel reads is therefore a **coverage mask**: it says which
  CpGs were observed, not which were methylated. Nothing here is a
  methylation-level result.
* The control arm is **liver-transplant patients**, not healthy donors,
  and the cohort is depth-confounded: the observation count alone reads
  0.9744 on it. Every number below is read against that.
* The panel slot is **absent**: these libraries carry no somatic
  mutations. The slot is fed a constant zero vector, and the script
  checks that this changes nothing by comparing against the two-channel
  estimator.

Usage:
    python3 scripts/structure_channel_fusion.py \\
        --cohort-dir <the methylation cohort directory> \\
        --gse124600-matrix-dir <the GSE124600 deposit directory> \\
        --out results/structure_channel_fusion.json
"""
from __future__ import annotations

import argparse
import gzip
import importlib.util
import json
import os
import sys
import time
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.stats import spearmanr

_HERE = Path(__file__).resolve().parent
_REPO = _HERE.parent
if str(_REPO) not in sys.path:
    sys.path.insert(0, str(_REPO))
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

from src.foundation.label_control import (  # noqa: E402
    assert_not_degenerate,
    foldwise_permuted_labels,
    global_permuted_labels,
)
from src.foundation.regularized_fusion import (  # noqa: E402
    regularized_late_fusion,
    regularized_late_fusion_3,
)
from src.fragmentomics.fusion_ablation import _tumor_naive_score  # noqa: E402
from src.methylation.structure_channel import (  # noqa: E402
    structure_channel_scores,
)

#: The cross-study benchmark's seeds. The same five the benchmark uses,
#: so the two measurements are comparable.
SEEDS: Tuple[int, ...] = (42, 13, 7, 99, 1234)
#: The cross-study benchmark's fold count.
N_FOLDS = 5
#: The PCA component count of the cross-study benchmark's head.
PCA_N = 200
#: How many draws the shuffled-channel and noise-channel controls get.
CONTROL_REPEATS = 20
#: How many label permutations the label-permutation null gets.
N_PERMUTATIONS = 20
#: The publications the cross-study benchmark is built from.
BENCHMARK_PUBLICATIONS = ("6", "8")

# The committed pooled headline of each coverage channel. The gate
# re-measures the benchmark on the channel this run uses and compares it
# against that channel's own committed number: a run on the other
# channel could not reach it, so comparing across channels would be
# meaningless.
COMMITTED_HEADLINE = {
    "per-sample-normalised": {"mean": 0.9770, "std": 0.0013},
    "gc-corrected": {"mean": 0.9684, "std": 0.0027},
}
#: The GSE124600 burden AUC this script has to reproduce before its
#: numbers may be read (the committed value, from
#: ``results/methylation_cohort_geo_gse124600.json``).
GSE124600_BURDEN_AUC = 0.7688


def _load_module(name: str, path: Path):
    """Import a script from this repository by path."""
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _read_tsv(path: Path) -> List[List[str]]:
    rows: List[List[str]] = []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if parts and any(part.strip() for part in parts):
                rows.append(parts)
    return rows


def _base_sample(name: str) -> str:
    """The base sample id: the replicate suffix dropped.

    ``TBR911.rep1`` and ``TBR911.rep2`` are two libraries of one patient.
    """
    for suffix in (".rep1", ".rep2"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return name


# ---------------------------------------------------------------- the cohort


def _read_decoded(path: Path) -> Tuple[np.ndarray, np.ndarray]:
    """One sample's decoded methylation: the observed positions and their
    observation counts.

    The decoded file's columns are ``#chr, start, end, methy_perc_predict,
    methy_count_predict, total_count_predict, methy_perc_obs,
    methy_count_obs, total_count_obs``. The channel reads the last
    column: how many reads observed each CpG.
    """
    positions: List[int] = []
    observations: List[float] = []
    with gzip.open(path, "rt") as handle:
        handle.readline()
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            try:
                positions.append(int(parts[1]))
                observations.append(float(parts[8]))
            except ValueError:
                continue
    return (np.asarray(positions, dtype=np.int64),
            np.asarray(observations, dtype=np.float64))


def _load_features(features_dir: Path, samples: Sequence[str]
                   ) -> Tuple[np.ndarray, List[str], List[str]]:
    """The four DELFI channels, per sample.

    These are the same four channels the FRAGMA cohort harness reads for
    this cohort (``src/fragma_ablation/real_cohort.py``), so the
    fragmentomics arm here is the same channel the repository has already
    published on this cohort, not a different feature set.
    """
    suffixes = (".delfi_5mb_ratio.npy", ".delfi_5mb_coverage.npy",
                ".delfi_100kb_ratio.npy", ".delfi_100kb_counts.npy")
    rows: List[np.ndarray] = []
    kept: List[str] = []
    for name in samples:
        parts: List[np.ndarray] = []
        for suffix in suffixes:
            path = features_dir / f"{name}{suffix}"
            if not path.is_file():
                parts = []
                break
            parts.append(np.load(path).reshape(-1))
        if not parts:
            continue
        rows.append(np.concatenate(parts).astype(np.float64))
        kept.append(name)
    names = ["delfi_5mb_ratio", "delfi_5mb_coverage", "delfi_100kb_ratio",
             "delfi_100kb_counts"]
    return (np.vstack(rows) if rows else np.empty((0, 0)), names, kept)


def load_tseries_cohort(cohort_dir: Path, features_dir: Path,
                         min_shared_samples: int = 10) -> Dict[str, object]:
    """The paired cohort: labels, groups, the call matrix and the features.

    The call matrix is ``(n_loci, n_samples)`` and is 1 where the sample
    observed the locus. A locus enters the matrix only if at least
    ``min_shared_samples`` samples observed it, so every column of the
    matrix has a comparable number of cells and the matrix is not dominated
    by the loci only one sample saw.
    """
    labels: Dict[str, int] = {}
    diseases: Dict[str, str] = {}
    labels_path = cohort_dir / "cohort_labels.tsv"
    if not labels_path.is_file():
        raise SystemExit(
            f"{labels_path} is not there. Point --cohort-dir (or the "
            "DEEPCATCH_METHYLATION_DIR environment variable) at the "
            "methylation cohort directory: the one that holds "
            "cohort_labels.tsv, cohort_seqruns.tsv and final_work/.")
    for parts in _read_tsv(labels_path)[1:]:
        if len(parts) < 3:
            continue
        labels[parts[0]] = int(parts[1])
        diseases[parts[0]] = parts[2]

    # The methylation libraries' SRA run ids: the pairing proof.
    seqruns: Dict[str, str] = {}
    for parts in _read_tsv(cohort_dir / "cohort_seqruns.tsv"):
        if len(parts) >= 2:
            seqruns[parts[1]] = parts[0]

    per_sample: Dict[str, Tuple[np.ndarray, np.ndarray]] = {}
    for name in sorted(labels):
        decoded = cohort_dir / "final_work" / f"{name}.decoded.txt.gz"
        if decoded.is_file():
            per_sample[name] = _read_decoded(decoded)

    # The shared loci, sorted, so the matrix does not depend on the order
    # the samples were read in (and not on the hash seed).
    counts: Dict[int, int] = {}
    for positions, _ in per_sample.values():
        for position in positions:
            counts[position] = counts.get(position, 0) + 1
    loci = np.asarray(sorted(p for p, c in counts.items()
                             if c >= min_shared_samples), dtype=np.int64)
    row_of = {int(p): i for i, p in enumerate(loci)}

    features, feature_names, kept = _load_features(features_dir,
                                                    sorted(per_sample))
    if not kept:
        raise SystemExit("no sample has a fragmentomics feature vector")
    keep = np.asarray([sorted(per_sample).index(name) for name in kept])

    samples = list(kept)
    calls = np.zeros((len(loci), len(samples)), dtype=np.float32)
    observed_total = np.zeros(len(samples), dtype=np.float64)
    observation_sum = np.zeros(len(samples), dtype=np.float64)
    for column, name in enumerate(samples):
        positions, observations = per_sample[name]
        for position, observation in zip(positions, observations):
            observed_total[column] += 1.0
            observation_sum[column] += observation
            row = row_of.get(int(position))
            if row is not None:
                calls[row, column] = 1.0

    return {
        "samples": samples,
        "labels": np.asarray([labels[name] for name in samples], dtype=int),
        "diseases": diseases,
        "groups": np.asarray([_base_sample(name) for name in samples]),
        "calls": calls,
        "loci": loci,
        "features": features,
        "feature_names": feature_names,
        "seqruns": seqruns,
        "observed_loci": observed_total,
        "mean_observations": observation_sum / np.maximum(observed_total, 1.0),
        "dropped_without_features": sorted(set(per_sample) - set(kept)),
    }


def load_gse124600_cohort(matrix_dir: Path) -> Dict[str, object]:
    """GSE124600's plasma arm: the call matrix, the labels and the burden.

    The reader is the repository's own
    (``scripts/geo_gse124600_methylation_cohort.py``), imported rather
    than re-implemented, so the matrix and the labels cannot drift apart
    from the committed artifact.
    """
    cohort = _load_module("gse124600_cohort",
                          _HERE / "geo_gse124600_methylation_cohort.py")
    names: List[str] = []
    blocks: List[np.ndarray] = []
    for matrix_name in cohort.PLASMA_MATRICES:
        sample_names, matrix = cohort.read_matrix(
            str(matrix_dir / matrix_name))
        names.extend(sample_names)
        blocks.append(matrix)
    matrix = np.concatenate(blocks, axis=1)
    records = cohort.read_geo_records(str(matrix_dir / "gse124600_gsm.txt"))
    labels = []
    for name in names:
        disease, _ = cohort.match_sample(name, records)
        labels.append(1 if "cancer" in disease.lower() else 0)
    y = np.asarray(labels, dtype=int)
    burden = (matrix > 0).sum(axis=0).astype(float)
    return {
        "sample_names": names,
        "labels": y,
        "calls": (matrix > 0).astype(np.float32),
        "burden": burden,
        "n_loci": int(matrix.shape[0]),
    }


# --------------------------------------------------------------- the folds


def stratified_group_folds(groups: np.ndarray, y: np.ndarray,
                           n_folds: int, seed: int
                           ) -> List[Tuple[np.ndarray, np.ndarray]]:
    """Folds that keep a group together and keep both classes everywhere.

    The repository's own helper (``src/fragma_ablation/run_ablation.py``)
    shuffles the groups and deals them into the folds, which can leave a
    fold without a class; on a cohort of 25 patients (12 cancer, 13
    control) a single-class fold would make the channel's fit block
    degenerate and the measurement impossible. So the groups are dealt
    *within* each class: the cancer groups are shuffled and dealt
    round-robin over the folds, and so are the control groups.
    """
    groups = np.asarray(groups)
    y = np.asarray(y)
    rng = np.random.default_rng(seed)
    assignment: Dict[str, int] = {}
    for label in (0, 1):
        class_groups = np.unique(groups[y == label])
        if len(class_groups) == 0:
            continue
        order = rng.permutation(len(class_groups))
        for position, index in enumerate(order):
            assignment[str(class_groups[index])] = position % n_folds
    fold_of = np.asarray([assignment[str(g)] for g in groups])
    folds: List[Tuple[np.ndarray, np.ndarray]] = []
    for fold in range(n_folds):
        test = np.flatnonzero(fold_of == fold)
        train = np.flatnonzero(fold_of != fold)
        folds.append((train, test))
    return folds


# ------------------------------------------------------------- the channels


def fragmentomics_channel(features: np.ndarray, y: np.ndarray,
                           fit_idx: np.ndarray, score_idx: np.ndarray,
                           groups: np.ndarray, n_inner: int = 5,
                           pca_n: int = PCA_N,
                           seed: int = 0) -> np.ndarray:
    """The fragmentomics channel as a full-length score vector.

    The training rows' scores are cross-fitted inside the fold (an inner
    group-aware CV), so the meta-learner never sees a fragmentomics score
    produced by a model that saw that row; the scored row's score comes
    from a model fitted on the whole training fold. This is the same
    construction the FRAGMA ablation uses.
    """
    n = len(y)
    out = np.zeros(n, dtype=float)
    study = np.asarray(["finaleme"] * n)
    inner = stratified_group_folds(groups[fit_idx], y[fit_idx], n_inner,
                                   seed + 991)
    for inner_train, inner_test in inner:
        sub_fit = np.asarray(fit_idx)[inner_train]
        sub_score = np.asarray(fit_idx)[inner_test]
        out[sub_score] = _tumor_naive_score(
            features[sub_fit], y[sub_fit], study[sub_fit],
            features[sub_score], study[sub_score], pca_n, False)
    out[score_idx] = _tumor_naive_score(
        features[fit_idx], y[fit_idx], study[fit_idx],
        features[score_idx], study[score_idx], pca_n, False)
    return out


def structure_channel(calls: np.ndarray, y: np.ndarray, fit_idx: np.ndarray,
                       score_idx: np.ndarray, groups: np.ndarray,
                       variant: str = "supervised", seed: int = 0
                       ) -> np.ndarray:
    """The structure channel as a full-length score vector.

    The training rows' scores are cross-fitted inside the fold and the
    scored row's score comes from a model fitted on the training fold
    only, so no channel score is ever produced by a model that saw the row
    it scores.
    """
    fit_scores, score_scores = structure_channel_scores(
        calls, y, fit_idx, score_idx, variant=variant, groups=groups,
        seed=seed)
    out = np.zeros(len(y), dtype=float)
    out[np.asarray(fit_idx)] = fit_scores
    out[np.asarray(score_idx)] = score_scores
    return out


# ------------------------------------------------------------------ the arms


def _auc(y: np.ndarray, scores: np.ndarray) -> float:
    from sklearn.metrics import roc_auc_score

    y = np.asarray(y)
    if len(np.unique(y)) < 2:
        return 0.5
    return float(roc_auc_score(y, np.asarray(scores, dtype=float)))


def _spread(values: Sequence[float]) -> Dict[str, object]:
    """The mean and the population standard deviation (ddof=0).

    The repository's convention for a per-seed AUC spread is ddof=0; the
    committed benchmark artifact of the channel it runs on reads
    0.9770 +/- 0.0013 (per-sample-normalised) or 0.9684 +/- 0.0027
    (GC-corrected).
    """
    array = np.asarray(list(values), dtype=float)
    return {
        "mean": round(float(array.mean()), 4),
        "std": round(float(array.std(ddof=0)), 4),
        "min": round(float(array.min()), 4),
        "max": round(float(array.max()), 4),
        "n": int(array.size),
    }


def _misranked_positives(y: np.ndarray, scores: np.ndarray,
                          names: Optional[Sequence[str]] = None
                          ) -> List[str]:
    """The positive samples the arm ranks below the controls' median.

    On a saturated cohort every arm can read the same AUC and still rank
    a different library; the misranked list is what says *which* one.
    """
    y = np.asarray(y)
    scores = np.asarray(scores, dtype=float)
    threshold = float(np.median(scores[y == 0]))
    misranked = np.flatnonzero((y == 1) & (scores < threshold))
    if names is None:
        return [int(i) for i in misranked]
    return [str(names[i]) for i in misranked]


def _fuse(panel: np.ndarray, partner: np.ndarray, meth: np.ndarray,
          y: np.ndarray, fit_idx: np.ndarray, score_idx: np.ndarray,
          groups: np.ndarray) -> np.ndarray:
    """The fusion layer's three-channel estimate for one fold."""
    result = regularized_late_fusion_3(panel, partner, meth, y, fit_idx,
                                       score_idx, groups)
    return np.asarray(result["score"], dtype=float)


def run_seed(calls: np.ndarray, y: np.ndarray, groups: np.ndarray,
             partner_fn: Callable, 
             partner_name: str, seed: int,
             folds: Sequence[Tuple[np.ndarray, np.ndarray]],
             control_repeats: int,
             variants: Sequence[str] = ("supervised",),
             names: Optional[Sequence[str]] = None) -> Dict[str, object]:
    """Every arm, scored on the same out-of-fold samples, for one seed.

    ``partner_fn`` produces the partner channel's full-length score
    vector for one fold (the fragmentomics channel on the publication-7
    cohort, the called-locus count on GSE124600).
    """
    n = len(y)
    panel = np.zeros(n, dtype=float)
    arms = [partner_name, "structure_channel_only"]
    arms += [f"fused_{variant}" for variant in variants]
    arms += [f"fused_two_channel_{variant}" for variant in variants]
    oof = {arm: np.zeros(n, dtype=float) for arm in arms}
    controls = {
        "fused_shuffled_channel": np.zeros((control_repeats, n)),
        "fused_noise_channel": np.zeros((control_repeats, n)),
    }
    block_balance: List[Dict[str, int]] = []
    selection_by_fold: List[Dict[str, object]] = []

    for fold_index, (train, test) in enumerate(folds):
        fit_idx = np.asarray(train)
        score_idx = np.asarray(test)
        block_balance.append({
            "fold": fold_index,
            "n_fit": int(len(fit_idx)),
            "n_score": int(len(score_idx)),
            "n_fit_cancer": int(y[fit_idx].sum()),
            "n_fit_control": int(len(fit_idx) - y[fit_idx].sum()),
            "n_score_cancer": int(y[score_idx].sum()),
            "n_score_control": int(len(score_idx) - y[score_idx].sum()),
        })
        partner = partner_fn(y, fit_idx, score_idx, seed + fold_index)
        meth = {variant: structure_channel(calls, y, fit_idx, score_idx,
                                           groups, variant=variant,
                                           seed=seed + fold_index)
                for variant in variants}
        oof[partner_name][score_idx] = partner[score_idx]
        oof["structure_channel_only"][score_idx] = meth[
            variants[0]][score_idx]
        for variant in variants:
            three_channel_result = regularized_late_fusion_3(
                panel, partner, meth[variant], y, fit_idx, score_idx, groups)
            oof[f"fused_{variant}"][score_idx] = np.asarray(
                three_channel_result["score"], dtype=float)
            # The two-channel estimator, fed the partner channel and the
            # methylation channel: the repository's own convention for a
            # cohort with no somatic panel (``src/fragma_ablation/
            # real_cohort.py``). It is the check on the zero panel slot.
            two_channel_result = regularized_late_fusion(
                partner, meth[variant], y, fit_idx, score_idx, groups)
            oof[f"fused_two_channel_{variant}"][score_idx] = np.asarray(
                two_channel_result["score"], dtype=float)
            if variant == variants[0]:
                selection_by_fold.append({
                    "fold": fold_index,
                    "three_channel": {
                        "selected_C": three_channel_result["selected_C"],
                        "selected_shrink": three_channel_result[
                            "selected_shrink"],
                        "inner_auc": three_channel_result["inner_auc"],
                    },
                    "two_channel": {
                        "selected_C": two_channel_result["selected_C"],
                        "selected_shrink": two_channel_result[
                            "selected_shrink"],
                        "inner_auc": two_channel_result["inner_auc"],
                    },
                    "spearman_between_the_two": round(
                        float(spearmanr(three_channel_result["score"],
                                        two_channel_result["score"]).statistic),
                        6),
                })

        # The two channel controls. The shuffled control permutes the
        # channel's scores among the samples; the noise control replaces
        # them with iid Gaussian noise of the channel's own scale. Both
        # keep the slot populated and the distribution intact, and both
        # destroy the channel's information.
        reference = meth[variants[0]]
        for repeat in range(control_repeats):
            rng = np.random.default_rng([seed, fold_index, 11, repeat])
            shuffled = reference[rng.permutation(n)]
            controls["fused_shuffled_channel"][repeat, score_idx] = _fuse(
                panel, partner, shuffled, y, fit_idx, score_idx, groups)
            rng = np.random.default_rng([seed, fold_index, 23, repeat])
            noise = rng.normal(float(reference.mean()),
                               float(reference.std(ddof=0)), size=n)
            controls["fused_noise_channel"][repeat, score_idx] = _fuse(
                panel, partner, noise, y, fit_idx, score_idx, groups)

    result: Dict[str, object] = {"block_balance": block_balance}
    for arm, values in oof.items():
        result[arm] = {
            "auc": round(_auc(y, values), 4),
            "misranked_positives": _misranked_positives(y, values, names),
            "scores": [round(float(v), 6) for v in values],
        }
    for arm, values in controls.items():
        aucs = [_auc(y, values[repeat]) for repeat in range(control_repeats)]
        result[arm] = {
            "aucs": [round(a, 4) for a in aucs],
            "spread": _spread(aucs),
            "misranked_positives": _misranked_positives(
                y, values[0], names),
        }
    result["panel_slot_equivalence"] = {
        "selection_by_fold": selection_by_fold,
        **{
            variant: {
                "max_abs_score_difference": round(float(np.max(np.abs(
                    oof[f"fused_two_channel_{variant}"]
                    - oof[f"fused_{variant}"]))), 6),
                "auc_three_channel": round(_auc(y, oof[f"fused_{variant}"]), 4),
                "auc_two_channel": round(
                    _auc(y, oof[f"fused_two_channel_{variant}"]), 4),
            }
            for variant in variants
        },
    }
    result["panel_slot_equivalence"]["note"] = (
        "A constant-zero panel slot leaves the estimator's information "
        "unchanged, and the two estimators agree on every AUC. They are not "
        "bit-identical in their probabilities: the meta-learner's L2 penalty "
        "is not scale-invariant and the empty panel slot still takes a third "
        "of the equal-weight average, so the calibration moves while the "
        "ranking does not (the per-fold Spearman between the two score "
        "vectors is 1). The AUCs are what the arms are compared on.")
    return result


def run_label_permutation_null(calls: np.ndarray, y: np.ndarray,
                               groups: np.ndarray,
                               partner_fn: Callable,
                               seed: int,
                               folds: Sequence[Tuple[np.ndarray, np.ndarray]],
                               n_permutations: int,
                               variants: Sequence[str] = ("supervised",),
                               mode: str = "foldwise") -> Dict[str, object]:
    """The label-permutation null: the whole pipeline on relabelled data.

    The labels are permuted inside each fold's training and test blocks
    with the repository's single implementation
    (``src/foundation/label_control.py``), and the pipeline -- the partner
    channel, the structure channel and the fusion -- is re-run on the
    relabelled cohort. The null AUC is the pipeline's AUC against the
    permuted labels, which is what a control has to be compared with; the
    AUC against the true labels is reported next to it, because a
    relabelled pipeline that still separates the true labels would be
    leaking.
    """
    if mode not in ("foldwise", "global"):
        raise ValueError(f"unknown label-permutation mode: {mode}")
    nulls: List[Dict[str, float]] = []
    for permutation in range(n_permutations):
        if mode == "foldwise":
            permuted = foldwise_permuted_labels(y, folds,
                                                seed + 1009 * permutation)
        else:
            permuted = global_permuted_labels(y, seed + 1009 * permutation)
        assert_not_degenerate(y, permuted)
        n = len(y)
        panel = np.zeros(n, dtype=float)
        oof = np.zeros(n, dtype=float)
        for fold_index, (train, test) in enumerate(folds):
            fit_idx = np.asarray(train)
            score_idx = np.asarray(test)
            partner = partner_fn(permuted, fit_idx, score_idx,
                                 seed + fold_index)
            meth = structure_channel(calls, permuted, fit_idx, score_idx,
                                     groups, variant=variants[0],
                                     seed=seed + fold_index)
            oof[score_idx] = _fuse(panel, partner, meth, permuted, fit_idx,
                                   score_idx, groups)
        nulls.append({
            "auc_vs_permuted_labels": round(_auc(permuted, oof), 4),
            "auc_vs_true_labels": round(_auc(y, oof), 4),
        })
    against_permuted = [entry["auc_vs_permuted_labels"] for entry in nulls]
    against_true = [entry["auc_vs_true_labels"] for entry in nulls]
    return {
        "n_permutations": n_permutations,
        "mode": mode,
        "implementation": (
            "src/foundation/label_control.py::foldwise_permuted_labels"
            if mode == "foldwise" else
            "src/foundation/label_control.py::global_permuted_labels"),
        "degenerate_guard": "assert_not_degenerate",
        "auc_vs_permuted_labels": _spread(against_permuted),
        "auc_vs_true_labels": _spread(against_true),
        "permutation_aucs": nulls,
    }


def depth_matched_calls(calls: np.ndarray) -> np.ndarray:
    """Every sample capped at the same number of loci.

    The cap is the smallest number of loci any sample called, so after
    the cap the called-locus count is the same for every sample and
    carries no information at all. This is the cohort version of the
    FRAGMA ablation's depth-matched pass (the plan's R7).
    """
    cap = int(calls.sum(axis=0).min())
    out = np.zeros_like(calls)
    for column in range(calls.shape[1]):
        rows = np.flatnonzero(calls[:, column] > 0)
        out[rows[:cap], column] = calls[rows[:cap], column]
    return out


# -------------------------------------------------------------- the benchmark


def benchmark_gate() -> Dict[str, object]:
    """Re-measure the cross-study benchmark.

    The committed headline of the channel this run uses is 0.9770
    +/- 0.0013 (per-sample-normalised) or 0.9684 +/- 0.0027 (GC-corrected)
    over five seeds; if this
    re-measurement does not reproduce it, the benchmark is not the ruler
    this script claims it is.
    """
    from _paths import FEATURES_DIR, LABELS_TSV

    cross_study = _load_module("cross_study_finallydb",
                                _HERE / "cross_study_finallydb.py")
    load5_gc = _load_module("load5_gc_corrected", _HERE / "load5_gc_corrected.py")
    labels, studies, disease_class, publication = \
        cross_study.load_labels_multiclass(str(LABELS_TSV),
                                           set(BENCHMARK_PUBLICATIONS))
    cross_study.apply_cell_line_filter(labels, studies, disease_class,
                                        publication)
    representation = os.environ.get("DEEPCATCH_REPRESENTATION",
                                    "per-sample-normalised")
    if representation == "per-sample-normalised":
        X, y, st = load5_gc.load5_gc_corrected(labels, studies,
                                               str(FEATURES_DIR),
                                               gc_corrected=False)
    else:
        X, y, st = load5_gc.load5_gc_corrected_cv(labels, studies,
                                                  str(FEATURES_DIR),
                                                  seeds=SEEDS)
    _, _, seed_aucs = cross_study.pooled_oof(X, y, st, SEEDS, PCA_N, True)
    spread = _spread(seed_aucs)
    committed = COMMITTED_HEADLINE[representation]
    return {
        "n_samples": int(len(y)),
        "publications": list(BENCHMARK_PUBLICATIONS),
        "representation": representation,
        "per_seed_auc": [round(float(a), 4) for a in seed_aucs],
        "spread": spread,
        "committed_headline": committed,
        "matches_committed_headline": (
            abs(spread["mean"] - committed["mean"]) < 5e-4
            and abs(spread["std"] - committed["std"]) < 5e-4),
        "sample_ids": sorted(labels),
    }


def methylation_cohort_ids(cohort_dir: Path,
                           matrix_dir: Optional[Path]
                           ) -> Dict[str, List[str]]:
    """Every methylation cohort's sample ids, for the overlap measurement."""
    ids: Dict[str, List[str]] = {}
    labels = cohort_dir / "cohort_labels.tsv"
    if labels.is_file():
        rows = _read_tsv(labels)
        ids["publication_7_t_series"] = sorted(parts[0] for parts in rows[1:]
                                                if parts and parts[0])
    if matrix_dir is not None and matrix_dir.is_dir():
        names: List[str] = []
        for path in sorted(matrix_dir.glob("GSE124600_*.txt.gz")):
            with gzip.open(path, "rt") as handle:
                header = handle.readline().rstrip("\n").split("\t")
            for field in header[7:]:
                names.extend(field.split())
        if names:
            # The depositor's column names carry suffixes (``_dup1.5``,
            # ``_m``), so the union over the two plasma matrices is
            # larger than the 274 samples; the overlap measurement only
            # needs the names.
            ids["gse124600_plasma"] = sorted(set(names))
    return ids


# ---------------------------------------------------------------------- main


def _summarise_arms(per_seed: List[Dict[str, object]],
                     arms: Sequence[str]) -> Dict[str, object]:
    """The per-seed AUCs of every arm, with their spread."""
    out: Dict[str, object] = {}
    for arm in arms:
        values = [float(entry[arm]) for entry in per_seed]  # type: ignore[index]
        out[arm] = {
            "per_seed_auc": [round(v, 4) for v in values],
            "spread": _spread(values),
        }
    return out


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--cohort-dir",
        default=os.environ.get("DEEPCATCH_METHYLATION_DIR",
                               str(_REPO.parent / "methylation_cohort")),
        help="the methylation cohort directory (cohort_labels.tsv, "
             "cohort_seqruns.tsv, final_work/)")
    parser.add_argument(
        "--features-dir",
        default=str(_REPO / "data" / "external_cohort" / "features"),
        help="the DELFI feature directory")
    parser.add_argument(
        "--manifest",
        default=str(_REPO / "data" / "external_cohort" / "manifest.json"),
        help="the external cohort manifest (the fragmentomics extraction's "
             "record of the libraries and their SRA run ids)")
    parser.add_argument(
        "--gse124600-matrix-dir",
        default=None,
        help="the GSE124600 deposit directory: the supplementary "
             "methylation-only fusion and the id-overlap measurement")
    parser.add_argument("--min-shared-samples", type=int, default=10)
    parser.add_argument("--seeds", type=int, nargs="+", default=list(SEEDS))
    parser.add_argument("--folds", type=int, default=N_FOLDS)
    parser.add_argument("--control-repeats", type=int, default=CONTROL_REPEATS)
    parser.add_argument("--n-permutations", type=int, default=N_PERMUTATIONS)
    parser.add_argument("--gse124600-permutations", type=int, default=5)
    parser.add_argument("--skip-benchmark", action="store_true")
    parser.add_argument(
        "--out", default=str(_REPO / "results" / "structure_channel_fusion.json"))
    args = parser.parse_args(argv)

    started = time.time()

    # ---------------------------------------------------------------- Part A
    cohort_dir = Path(args.cohort_dir)
    cohort = load_tseries_cohort(cohort_dir, Path(args.features_dir),
                                  args.min_shared_samples)
    samples = list(cohort["samples"])           # type: ignore[arg-type]
    y = cohort["labels"]                        # type: ignore[assignment]
    groups = cohort["groups"]                   # type: ignore[assignment]
    calls = cohort["calls"]                     # type: ignore[assignment]
    features = cohort["features"]               # type: ignore[assignment]
    n = len(samples)
    print(f"[SCF] publication-7 cohort: {n} libraries, "
          f"{len(set(groups.tolist()))} base samples, {int(y.sum())} cancer / "
          f"{int(n - y.sum())} control", file=sys.stderr)
    print(f"[SCF] call matrix: {calls.shape[0]} loci x {calls.shape[1]} "
          f"samples", file=sys.stderr)

    # The pairing proof: the fragmentomics extraction's run ids against
    # the methylation libraries' run ids, and the labels against the
    # cohort's own labels.
    manifest = json.loads(Path(args.manifest).read_text(encoding="utf-8"))
    manifest_rows = {row["sample"]: row for row in manifest["samples"]}
    seqruns = cohort["seqruns"]                 # type: ignore[assignment]
    matched_runs = sum(
        1 for name in samples
        if name in manifest_rows
        and str(manifest_rows[name].get("seqrun_id")) == str(seqruns.get(name)))
    cohort_labels = {parts[0]: int(parts[1]) for parts in
                     _read_tsv(cohort_dir / "cohort_labels.tsv")[1:]
                     if parts and parts[0]}
    sample_labels = {name: int(y[index]) for index, name in enumerate(samples)}
    matched_labels = sum(1 for name in samples
                         if cohort_labels.get(name) == sample_labels[name])
    pairing = {
        "n_libraries": n,
        "manifest_rows_found": sum(1 for name in samples
                                   if name in manifest_rows),
        "sra_run_ids_matched": matched_runs,
        "labels_matched": matched_labels,
        "source": {"fragmentomics": "data/external_cohort/manifest.json",
                   "methylation": "cohort_seqruns.tsv, cohort_labels.tsv"},
        "claim": "the fragmentomics features and the decoded methylation of "
                 "these libraries come from the same SRA runs, so the two "
                 "channels describe the same samples",
    }

    def frag_partner(y_fit, fit_idx, score_idx, fold_seed):
        return fragmentomics_channel(features, y_fit, fit_idx, score_idx,
                                     groups, seed=fold_seed)

    arms = ["fragmentomics_only", "structure_channel_only",
            "fused_supervised", "fused_one_class",
            "fused_two_channel_supervised", "fused_two_channel_one_class"]
    per_seed: List[Dict[str, object]] = []
    for seed in args.seeds:
        folds = stratified_group_folds(groups, y, args.folds, seed)
        seed_result = run_seed(calls, y, groups, frag_partner,
                               "fragmentomics_only", seed, folds,
                               args.control_repeats,
                               variants=("supervised", "one_class"),
                               names=samples)
        entry: Dict[str, object] = {"seed": seed}
        for arm in arms:
            entry[arm] = seed_result[arm]["auc"]  # type: ignore[index]
            entry[f"{arm}_misranked"] = seed_result[arm][  # type: ignore[index]
                "misranked_positives"]
        for arm in ("fused_shuffled_channel", "fused_noise_channel"):
            entry[arm] = seed_result[arm]["spread"]  # type: ignore[index]
        entry["panel_slot_equivalence"] = seed_result["panel_slot_equivalence"]
        entry["block_balance"] = seed_result["block_balance"]
        per_seed.append(entry)
        print(f"[SCF] seed {seed}: frag {entry['fragmentomics_only']:.4f}  "
              f"structure {entry['structure_channel_only']:.4f}  "
              f"fused(sup) {entry['fused_supervised']:.4f}  "
              f"fused(1-class) {entry['fused_one_class']:.4f}  shuffled "
              f"{entry['fused_shuffled_channel']['mean']:.4f}  noise "  # type: ignore[index]
              f"{entry['fused_noise_channel']['mean']:.4f}",  # type: ignore[index]
              file=sys.stderr)

    # The label-permutation null, on the first seed's folds.
    null_seed = args.seeds[0]
    null_folds = stratified_group_folds(groups, y, args.folds, null_seed)
    label_null = run_label_permutation_null(
        calls, y, groups, frag_partner, null_seed, null_folds,
        args.n_permutations, variants=("supervised", "one_class"))
    print(f"[SCF] label-permutation null: "
          f"{label_null['auc_vs_permuted_labels']['mean']:.4f} +/- "  # type: ignore[index]
          f"{label_null['auc_vs_permuted_labels']['std']:.4f} over "  # type: ignore[index]
          f"{args.n_permutations} permutations", file=sys.stderr)

    # The same null with the label vector permuted as a whole. The
    # repository's label_control module says a paired cohort's null is
    # not centred at 0.5, because the folds keep the replicates
    # together; this is the measurement of that claim on this cohort,
    # against the unpaired construction.
    global_null = run_label_permutation_null(
        calls, y, groups, frag_partner, null_seed, null_folds,
        args.n_permutations, variants=("supervised",), mode="global")
    print(f"[SCF] label-permutation null (global): "
          f"{global_null['auc_vs_permuted_labels']['mean']:.4f} +/- "  # type: ignore[index]
          f"{global_null['auc_vs_permuted_labels']['std']:.4f}", file=sys.stderr)

    # The depth controls.
    observed = cohort["observed_loci"]           # type: ignore[index]
    mean_obs = cohort["mean_observations"]        # type: ignore[index]
    depth_controls: Dict[str, object] = {
        "called_loci_count_auc": round(_auc(y, observed), 4),
        "mean_observations_auc": round(_auc(y, mean_obs), 4),
        "called_loci_count_spread": {
            "min": int(np.min(observed)), "max": int(np.max(observed)),
            "median": int(np.median(observed)),
        },
    }
    matched_calls = depth_matched_calls(calls)
    depth_folds = stratified_group_folds(groups, y, args.folds, null_seed)
    depth_result = run_seed(matched_calls, y, groups, frag_partner,
                            "fragmentomics_only", null_seed, depth_folds,
                            args.control_repeats,
                            variants=("supervised", "one_class"),
                            names=samples)
    depth_controls["depth_matched"] = {
        "cap": int(matched_calls.sum(axis=0).min()),
        "seed": null_seed,
        "n_passes": 1,
        "fused_supervised_auc": depth_result["fused_supervised"]["auc"],  # type: ignore[index]
        "fused_one_class_auc": depth_result["fused_one_class"]["auc"],  # type: ignore[index]
        "structure_channel_only_auc": depth_result[  # type: ignore[index]
            "structure_channel_only"]["auc"],
        "fragmentomics_only_auc": depth_result[  # type: ignore[index]
            "fragmentomics_only"]["auc"],
        "fused_shuffled_channel_mean": depth_result[  # type: ignore[index]
            "fused_shuffled_channel"]["spread"]["mean"],
        "fused_noise_channel_mean": depth_result[  # type: ignore[index]
            "fused_noise_channel"]["spread"]["mean"],
    }
    print(f"[SCF] depth-matched (cap "
          f"{depth_controls['depth_matched']['cap']} loci): fused(sup) "
          f"{depth_controls['depth_matched']['fused_supervised_auc']:.4f}",
          file=sys.stderr)

    # --------------------------------------------------------------- Part A2
    supplementary: Dict[str, object] = {}
    if args.gse124600_matrix_dir:
        gse = load_gse124600_cohort(Path(args.gse124600_matrix_dir))
        gy = gse["labels"]                        # type: ignore[assignment]
        gburden = gse["burden"]                   # type: ignore[assignment]
        gcalls = gse["calls"]                     # type: ignore[assignment]
        burden_auc = round(_auc(gy, gburden), 4)
        print(f"[SCF] GSE124600: {len(gy)} plasma samples, {int(gy.sum())} "
              f"cancer; burden AUC {burden_auc:.4f}", file=sys.stderr)

        def count_partner(y_fit, fit_idx, score_idx, fold_seed,
                          _burden=gburden):
            """The called-locus count: the channel the structure channel
            has to beat, as the fusion's partner. It needs no fitting --
            the count is the same number for every fold -- and it must not
            be fitted on the labels, so the callback's label argument is
            deliberately unused."""
            return np.asarray(_burden, dtype=float)

        g_groups = np.arange(len(gy))
        g_per_seed: List[Dict[str, object]] = []
        for seed in args.seeds:
            folds = stratified_group_folds(g_groups, gy, args.folds, seed)
            seed_result = run_seed(gcalls, gy, g_groups, count_partner,
                                   "count_only", seed, folds,
                                   args.control_repeats,
                                   variants=("supervised",),
                                   names=gse["sample_names"])  # type: ignore[index]
            entry = {"seed": seed}
            for arm in ("count_only", "structure_channel_only",
                        "fused_supervised", "fused_two_channel_supervised"):
                entry[arm] = seed_result[arm]["auc"]
            for arm in ("fused_shuffled_channel", "fused_noise_channel"):
                entry[arm] = seed_result[arm]["spread"]
            g_per_seed.append(entry)
            print(f"[SCF] GSE124600 seed {seed}: count "
                  f"{entry['count_only']:.4f}  structure "
                  f"{entry['structure_channel_only']:.4f}  fused "
                  f"{entry['fused_supervised']:.4f}  shuffled "
                  f"{entry['fused_shuffled_channel']['mean']:.4f}  noise "
                  f"{entry['fused_noise_channel']['mean']:.4f}",
                  file=sys.stderr)
        g_null_folds = stratified_group_folds(g_groups, gy, args.folds,
                                              args.seeds[0])
        g_null = run_label_permutation_null(
            gcalls, gy, g_groups, count_partner, args.seeds[0], g_null_folds,
            args.gse124600_permutations, variants=("supervised",))
        supplementary = {
            "status": "supplementary: a methylation-only fusion, because "
                      "GSE124600 has no fragmentomics; the called-locus "
                      "count occupies the fragmentomics slot and the panel "
                      "slot is absent",
            "cohort": {"accession": "GSE124600", "n_samples": len(gy),
                       "n_cancer": int(gy.sum()),
                       "n_healthy": int(len(gy) - gy.sum()),
                       "n_loci": gse["n_loci"]},
            "gate": {"burden_auc_expected": GSE124600_BURDEN_AUC,
                     "burden_auc_observed": burden_auc,
                     "matches": abs(burden_auc - GSE124600_BURDEN_AUC) < 5e-4},
            "arms": _summarise_arms(
                g_per_seed,
                ("count_only", "structure_channel_only", "fused_supervised",
                 "fused_two_channel_supervised")),
            "controls": {"label_permutation": g_null},
            "per_seed": g_per_seed,
        }

    # --------------------------------------------------------------- Part B
    benchmark: Dict[str, object] = {}
    overlap: Dict[str, object] = {}
    if not args.skip_benchmark:
        benchmark = benchmark_gate()
        benchmark_ids = set(benchmark.pop("sample_ids"))  # type: ignore[arg-type]
        methylation_ids = methylation_cohort_ids(
            cohort_dir,
            Path(args.gse124600_matrix_dir) if args.gse124600_matrix_dir
            else None)
        overlap = {
            # The label universe is wider than the modelled cohort: the
            # feature cache lacks some of the labels' vectors, so the
            # 627 modelled samples sit inside this id set. The overlap
            # is measured against the wider set, which is the stricter
            # direction.
            "benchmark_label_universe": len(benchmark_ids),
            "benchmark_modelled_samples": benchmark["n_samples"],
            "per_cohort": {
                name: {
                    "n_samples": len(ids),
                    "overlap_with_benchmark": len(benchmark_ids & set(ids)),
                }
                for name, ids in methylation_ids.items()
            },
        }
        print(f"[SCF] benchmark: {benchmark['spread']['mean']:.4f} +/- "  # type: ignore[index]
              f"{benchmark['spread']['std']:.4f}; overlap "  # type: ignore[index]
              f"{json.dumps(overlap['per_cohort'])}", file=sys.stderr)

    payload = {
        "schema_version": "1.0",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "wall_seconds": round(time.time() - started, 1),
        "representation": os.environ.get("DEEPCATCH_REPRESENTATION",
                                         "per-sample-normalised"),
        "question": "Does the methylation structure channel add anything to "
                    "the repository's fusion layer, and does the gain "
                    "survive the shuffled-channel, noise-channel and "
                    "label-permutation controls?",
        "cohort": {
            "name": "publication-7 T-series (the FinaleMe bisulfite cohort)",
            "n_libraries": n,
            "n_base_samples": int(len(set(groups.tolist()))),
            "n_cancer": int(y.sum()),
            "n_control": int(n - y.sum()),
            "control_arm": "liver transplant (not healthy donors)",
            "n_loci": int(calls.shape[0]),
            "min_shared_samples": args.min_shared_samples,
            "called_loci_per_sample": depth_controls["called_loci_count_spread"],
            "feature_channels": cohort["feature_names"],
            "n_features": int(features.shape[1]),
            "dropped_without_features": cohort["dropped_without_features"],
        },
        "pairing_proof": pairing,
        "matrix_semantics": {
            "reading": "The decoded matrices are methylated-CpG CALL "
                       "matrices on chr22 only, and every observed CpG in "
                       "them is 100% methylated: there is no unmethylated "
                       "observation in the public deposit. The matrix the "
                       "structure channel reads is therefore a COVERAGE "
                       "MASK -- which CpGs were observed, not which were "
                       "methylated.",
            "consequence": "No number in this artifact is a "
                           "methylation-level result.",
        },
        "protocol": {
            "seeds": list(args.seeds),
            "n_folds": args.folds,
            "fold_rule": "stratified by class, grouped by base sample "
                         "(the replicate libraries of one patient stay "
                         "together)",
            "pca_n": PCA_N,
            "fusion_estimator": "src/foundation/regularized_fusion.py::"
                                "regularized_late_fusion_3",
            "methylation_slot": "src/methylation/structure_channel.py::"
                                "structure_channel_scores",
            "panel_slot": "absent: these libraries carry no somatic "
                          "mutations, so the slot is fed a constant zero "
                          "vector and the two-channel estimator is run as "
                          "an equivalence check",
            "inner_cross_fitting": "the training rows' channel scores are "
                                   "cross-fitted inside the fold, with "
                                   "group-aware inner splits",
            "spread_convention": "population standard deviation (ddof=0)",
        },
        "arms": _summarise_arms(per_seed, arms),
        "per_seed": per_seed,
        "controls": {
            "shuffled_channel": {
                "definition": "the structure channel's per-sample scores "
                              "permuted among the samples: the distribution "
                              "is preserved and the assignment destroyed",
                "n_draws_per_seed": args.control_repeats,
                "per_seed_mean": [entry["fused_shuffled_channel"]["mean"]
                                  for entry in per_seed],
                "spread_over_seeds": _spread(
                    [entry["fused_shuffled_channel"]["mean"]
                     for entry in per_seed]),
            },
            "noise_channel": {
                "definition": "the same slot filled with iid Gaussian noise "
                              "of the channel's own mean and scale",
                "n_draws_per_seed": args.control_repeats,
                "per_seed_mean": [entry["fused_noise_channel"]["mean"]
                                  for entry in per_seed],
                "spread_over_seeds": _spread(
                    [entry["fused_noise_channel"]["mean"]
                     for entry in per_seed]),
            },
            "label_permutation": label_null,
            "label_permutation_global": global_null,
        },
        "depth_controls": depth_controls,
        "supplementary_gse124600": supplementary,
        "benchmark_gate": {
            "benchmark": benchmark,
            "overlap": overlap,
            "conclusion": "The benchmark cohort and every methylation "
                          "cohort in this repository share zero samples, "
                          "so the structure channel cannot be scored on "
                          "the benchmark. The benchmark is the protocol "
                          "and the yardstick here; the fused measurement "
                          "runs on the paired publication-7 cohort.",
        },
        "caveats": [
            "31 libraries from 25 patients: a difference of a few AUC "
            "points is not a result on this cohort.",
            "The control arm is liver-transplant patients, not healthy "
            "donors.",
            "The methylation channel reads a coverage mask, not "
            "methylation levels.",
            "The cohort is depth-confounded: the observation count alone "
            "reads " + str(depth_controls["mean_observations_auc"]) + " on "
            "it, and every arm has to be read against that.",
        ],
    }
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
    print(f"[SCF] wrote {out_path}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
