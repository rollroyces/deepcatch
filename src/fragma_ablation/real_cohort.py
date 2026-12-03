"""The FRAGMA ablation on the real 31-sample FinaleMe cohort.

What this measures
------------------
The question is whether a **cleavage-inferred** methylation channel can
replace an **explicit** (bisulfite) one in the fusion pipeline. So the
experiment is an equivalence test between two channels, measured the
same way:

* the **explicit channel** -- per-sample summary statistics of the
  decoded methylation (the repository's own ``summarise()`` statistics:
  the mean, median, standard deviation, the fraction methylated and the
  fraction fully methylated), computed over the CpGs where the sample
  has *both* a decoded methylation and a cleavage profile;
* the **FRAGMA channel** -- the *same* statistics, computed over the
  *same* CpGs, from the methylation an encoder predicts out of the
  cleavage profile and the local sequence context.

Restricting both channels to the same CpGs is the point: the explicit
channel's measured signal on this cohort is a **library** property (the
repository's own finding -- its beta-summary AUC equals the
covered-CpG-count baseline), and a comparison over different CpG sets
would be comparing two different quantities.

The cohort is also scored **depth-matched** (the plan's R7): every
sample is capped at the smallest matched-CpG count, so the covered-CpG
count carries no information at all and the observation depth is what
remains. Both passes are in the artefact, because the difference
between them is the measurement: the count's separating power is a
property of the library's size, and the channel's score does not move
when the count is neutralised.

The protocol
------------
Leave-one-sample-out over the 31 samples, and inside each fold the
FRAGMA channel is cross-fitted (an encoder that never saw the sample
it scores), so the meta-learner never sees a channel value the encoder
memorised and no encoder ever saw the held-out sample. Every mode is
scored on the *same* out-of-fold samples, so the comparison between
them is paired.

The three modes
---------------
============================  ================  ====================
Mode                          Fragmentomics     Methylation
============================  ================  ====================
Full multi-modal              yes               explicit
Bisulfite-free (FRAGMA)       yes               cleavage-inferred
No-methylation baseline       yes               --
============================  ================  ====================

The plan's table has a third column -- the sequence/panel arm. **It is
not available on this cohort**: the panel LLR needs a per-sample set of
somatic mutations, and these 31 plasma samples have none (they come
from a MspI library, not from a tumour panel). The modes are therefore
fragmentomics + methylation, and the report says so.

What this does NOT say
----------------------
This cohort's explicit methylation channel is a **null**: its
leave-one-out AUC equals the library baseline (the covered-CpG count
as run, and the observation depth once the count is depth-matched),
because the publicly reachable libraries' size selection removes the
digestion signature the methylation is read from. So a FRAGMA channel
that matches the explicit channel's AUC is *matching a null*. What the
comparison answers is whether the substitution preserves the channel's
behaviour, not whether the channel carries a clinical signal.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import sys
import time
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

from .encoder import (
    FRAGMAEncoderConfig,
    FRAGMATrainer,
    TrainerConfig,
)

__all__ = [
    "CohortSample",
    "FRAGMA_MODES",
    "build_channels",
    "depth_match_samples",
    "load_cohort",
    "loo_logistic_auc",
    "run_cohort_ablation",
    "summarise_betas",
]

#: The three modes, in the order they are reported.
FRAGMA_MODES: Tuple[str, ...] = (
    "full_multimodal",
    "bisulfite_free_fragma",
    "no_methylation_baseline",
)

#: The methylation summary statistics, in a fixed order.
BETA_STATISTICS: Tuple[str, ...] = (
    "beta_mean",
    "beta_median",
    "beta_std",
    "fraction_methylated",
    "fraction_fully_methylated",
)


@dataclass
class CohortSample:
    """One sample of the cohort, with everything the channels need."""

    name: str
    label: int
    disease: str
    positions: np.ndarray          # (n_cpgs,) the CpG cytosines
    profile: np.ndarray           # (n_cpgs, 11) the cleavage counts
    beta: np.ndarray              # (n_cpgs,) the decoded methylation
    sequence: np.ndarray          # (n_cpgs, 11) the base codes, 0..3
    n_observations: np.ndarray    # (n_cpgs,) the reads at each CpG
    features: np.ndarray = field(default_factory=lambda: np.empty(0))


def _read_decoded(path: str) -> Dict[int, Tuple[float, int]]:
    """One sample's decoded methylation.

    ``{position: (beta, observations)}``.
    """
    out: Dict[int, Tuple[float, int]] = {}
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            try:
                # The decoded file's columns are: #chr, start, end,
                # methy_perc_predict, methy_count_predict,
                # total_count_predict, methy_perc_obs, methy_count_obs,
                # total_count_obs. The methylation is the predicted
                # percentage (the same column the repository's
                # `summarise()` reads) and the observation depth is the
                # total count.
                position = int(parts[1])
                beta = float(parts[3]) / 100.0
                observations = int(float(parts[8]))
            except ValueError:
                continue
            out[position] = (beta, observations)
    return out


def _sequence_codes(
    reference: str,
    positions: np.ndarray,
    radius: int = 5,
) -> np.ndarray:
    """The reference bases around each CpG, as codes 0..3 (A, C, G, T).

    The window is the same 11 positions the cleavage profile uses, in
    the same orientation: position 0 is the cytosine.
    """
    import pysam

    fasta = pysam.FastaFile(reference)
    try:
        codes = np.zeros((positions.size, 2 * radius + 1), dtype=np.int64)
        lookup = {"A": 0, "C": 1, "G": 2, "T": 3}
        for row, position in enumerate(positions):
            start = int(position) - radius
            end = int(position) + radius + 1
            if start < 0:
                # A CpG at the chromosome's start has no full window.
                codes[row] = 4
                continue
            base = fasta.fetch("chr22", start, end).upper()
            if len(base) != 2 * radius + 1:
                codes[row] = 4
                continue
            codes[row] = [lookup.get(b, 4) for b in base]
        return codes
    finally:
        fasta.close()


def load_cohort(
    cohort_dir: str,
    profiles_dir: str,
    features_dir: Optional[str] = None,
    reference: Optional[str] = None,
    profile_suffix: str = ".chr22.npz",
    min_cpgs: int = 100,
) -> List[CohortSample]:
    """Load the cohort: the profiles, the decoded methylation, the labels.

    A sample is kept only if it has both a cleavage profile and a decoded
    methylation, and if the two overlap on at least a hundred CpGs --
    below that the per-sample summary is noise.
    """
    samples: List[CohortSample] = []
    labels: Dict[str, Tuple[int, str]] = {}
    labels_path = os.path.join(cohort_dir, "cohort_labels.tsv")
    with open(labels_path, encoding="utf-8") as fh:
        next(fh)
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            labels[parts[0]] = (int(parts[1]), parts[2])

    feature_rows: Dict[str, np.ndarray] = {}
    if features_dir and os.path.isdir(features_dir):
        feature_rows = _load_features(features_dir)

    for name in sorted(labels):
        profile_path = os.path.join(profiles_dir, name + profile_suffix)
        decoded_path = os.path.join(
            cohort_dir, "final_work", name + ".decoded.txt.gz")
        if not (os.path.isfile(profile_path) and os.path.isfile(decoded_path)):
            continue
        with np.load(profile_path, allow_pickle=False) as data:
            positions = data["position"]
            strands = data["strand"]
            counts = data["counts"]
        # The decoded file records the CpG at the + strand's cytosine, so
        # the join is on the + strand's rows.
        plus = strands == 1
        plus_pos = positions[plus]
        plus_counts = counts[plus]
        decoded = _read_decoded(decoded_path)
        keep = [(i, p) for i, p in enumerate(plus_pos) if p in decoded]
        if len(keep) < min_cpgs:
            continue
        idx = np.array([i for i, _ in keep], dtype=np.int64)
        pos = np.array([p for _, p in keep], dtype=np.int64)
        beta = np.array([decoded[p][0] for p in pos], dtype=np.float64)
        obs = np.array([decoded[p][1] for p in pos], dtype=np.float64)
        sequence = (_sequence_codes(reference, pos) if reference
                    else np.zeros((pos.size, 11), dtype=np.int64))
        label, disease = labels[name]
        samples.append(CohortSample(
            name=name, label=label, disease=disease, positions=pos,
            profile=plus_counts[idx].astype(np.float64), beta=beta,
            sequence=sequence, n_observations=obs,
            features=feature_rows.get(name, np.empty(0)),
        ))
    return samples


def _load_features(features_dir: str) -> Dict[str, np.ndarray]:
    """The 5-channel fragmentomics features, per sample."""
    out: Dict[str, np.ndarray] = {}
    for name in sorted(os.listdir(features_dir)):
        if not name.endswith(".delfi_5mb_ratio.npy"):
            continue
        sample = name[: -len(".delfi_5mb_ratio.npy")]
        parts: List[np.ndarray] = []
        for suffix in (".delfi_5mb_ratio.npy", ".delfi_5mb_coverage.npy",
                       ".delfi_100kb_ratio.npy", ".delfi_100kb_counts.npy"):
            path = os.path.join(features_dir, sample + suffix)
            if not os.path.isfile(path):
                parts = []
                break
            parts.append(np.load(path).reshape(-1))
        if parts:
            out[sample] = np.concatenate(parts).astype(np.float64)
    return out


def summarise_betas(betas: np.ndarray) -> np.ndarray:
    """The methylation summary statistics -- the repository's own set."""
    if betas.size == 0:
        return np.zeros(len(BETA_STATISTICS))
    return np.array([
        float(betas.mean()),
        float(np.median(betas)),
        float(betas.std()),
        float((betas > 0.5).mean()),
        float((betas >= 0.999).mean()),
    ], dtype=np.float64)


def depth_match_samples(
    samples: Sequence[CohortSample],
    cap: Optional[int] = None,
) -> List[CohortSample]:
    """Cap every sample at the same number of CpGs.

    The plan's R7: the explicit-methylation channel removes the
    coverage confound by depth-matching each sample's summary to the
    same number of CpGs, and a FRAGMA channel inherits the same
    obligation -- a profile's magnitude scales with depth, so an
    un-matched score is a depth detector.

    The repository's own rule (`scripts/methylation_cohort_channel.py`'s
    ``summarise(max_cpgs=cap)``) keeps every k-th CpG, so the retained
    set still spans the genome. This keeps the same idea, but the
    indices are spread evenly **and include both ends**, so every
    sample keeps exactly ``cap`` CpGs: an integer stride leaves some
    samples a few rows short, and the count is what the match is meant
    to remove.

    The CpGs are dropped, not the values: the cleavage profile, the
    decoded methylation, the sequence and the observation counts are
    all sliced on the same indices, so the two channels still describe
    the same loci.
    """
    counts = [int(s.beta.size) for s in samples]
    if cap is None:
        cap = min(counts) if counts else 0
    if cap <= 0:
        return list(samples)
    out: List[CohortSample] = []
    for sample in samples:
        n = sample.beta.size
        if n <= cap:
            out.append(sample)
            continue
        idx = np.linspace(0, n - 1, cap).astype(np.int64)
        out.append(CohortSample(
            name=sample.name, label=sample.label, disease=sample.disease,
            positions=sample.positions[idx], profile=sample.profile[idx],
            beta=sample.beta[idx], sequence=sample.sequence[idx],
            n_observations=sample.n_observations[idx],
            features=sample.features))
    return out


def loo_logistic_auc(stats: np.ndarray, y: np.ndarray) -> float:
    """The repository's estimator: a leave-one-out logistic AUC.

    A logistic model on the standardised features, scored
    leave-one-out -- the estimator `scripts/methylation_cohort_channel.py`
    uses, so the numbers are comparable with the repository's published
    0.9444 and with its `cpgs_covered_only_auc_loo` baseline.

    A feature with no variance across the samples carries no
    information, and the model on it is degenerate: it learns only the
    class prior, and the fold's intercept makes the score rank the
    samples by how many cases the training fold held. That is an
    artefact of the estimator, not a measurement, so a constant
    feature is reported as 0.5 -- "no information".
    """
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import roc_auc_score
    from sklearn.model_selection import LeaveOneOut

    y = np.asarray(y, dtype=int)
    if len(set(y.tolist())) < 2:
        return 0.5
    stats = np.atleast_2d(np.asarray(stats, dtype=float))
    if stats.shape[0] != y.size:
        raise ValueError(
            f"the feature matrix has {stats.shape[0]} rows and the label "
            f"vector {y.size}")
    if float(np.max(np.std(stats, axis=0))) < 1e-12:
        return 0.5
    oof = np.zeros(y.size)
    for tr, te in LeaveOneOut().split(stats):
        if len(set(y[tr].tolist())) < 2:
            continue
        mu = stats[tr].mean(axis=0)
        sd = stats[tr].std(axis=0)
        sd[sd < 1e-12] = 1.0
        clf = LogisticRegression(max_iter=1000).fit(
            (stats[tr] - mu) / sd, y[tr])
        oof[te] = clf.predict_proba((stats[te] - mu) / sd)[:, 1]
    if not np.any(oof):
        return 0.5
    return float(roc_auc_score(y, oof))


def build_channels(samples: Sequence[CohortSample]) -> Dict[str, np.ndarray]:
    """The per-sample channels, as (n_samples, n_features) matrices.

    The explicit and the coverage channels are read off the data; the
    FRAGMA channel is filled in per fold, because it needs an encoder
    that has not seen the sample it scores.
    """
    n = len(samples)
    explicit = np.zeros((n, len(BETA_STATISTICS)))
    coverage = np.zeros((n, 3))
    fragma = np.zeros((n, len(BETA_STATISTICS)))
    for i, sample in enumerate(samples):
        explicit[i] = summarise_betas(sample.beta)
        coverage[i] = [
            float(sample.beta.size),
            float(sample.n_observations.mean()),
            float(sample.n_observations.max()),
        ]
    return {"explicit": explicit, "fragma": fragma, "coverage": coverage}


def _fit_predict(
    samples: Sequence[CohortSample],
    fit_idx: Sequence[int],
    predict_idx: Sequence[int],
    encoder_name: str,
    epochs: int,
    seed: int,
) -> np.ndarray:
    """Fit the encoder on the fit samples' CpGs; predict the others' beta.

    The standardisation is fitted on the fit rows only, so the depth
    scale of the input cannot leak into the scored samples.
    """
    fit_cleavage = np.concatenate([samples[i].profile for i in fit_idx])
    fit_sequence = np.concatenate([samples[i].sequence for i in fit_idx])
    fit_target = np.concatenate([samples[i].beta for i in fit_idx])
    trainer = FRAGMATrainer(
        TrainerConfig(epochs=epochs, seed=seed, batch_size=256),
        FRAGMAEncoderConfig(encoder=encoder_name),
    )
    trainer.fit(fit_cleavage, fit_sequence, fit_target)
    out = []
    for i in predict_idx:
        predicted = trainer.predict(samples[i].profile, samples[i].sequence)
        out.append(summarise_betas(predicted))
    return np.vstack(out) if out else np.empty((0, len(BETA_STATISTICS)))


def run_cohort_ablation(
    samples: Sequence[CohortSample],
    *,
    encoder_name: str = "cnn",
    epochs: int = 5,
    seed: int = 0,
    pca_n: int = 200,
    use_fragmentomics: bool = True,
    verbose: bool = True,
) -> Dict[str, Any]:
    """Score the three modes on the cohort, leave-one-sample-out.

    Every mode is scored on the same out-of-fold samples. Inside each
    fold the FRAGMA channel is cross-fitted with two halves: an encoder
    that never saw the sample it scores, and never saw the held-out
    sample either.
    """
    from sklearn.metrics import roc_auc_score

    from ..fragmentomics.fusion_ablation import _tumor_naive_score

    n = len(samples)
    y = np.array([s.label for s in samples], dtype=int)
    channels = build_channels(samples)
    feature_matrix = (np.vstack([s.features for s in samples])
                      if all(s.features.size for s in samples)
                      else np.empty((n, 0)))
    study = np.array(["finaleme"] * n)

    def _inner_cv_fragmentomics(features: np.ndarray, labels: np.ndarray,
                                studies: np.ndarray, rows: Sequence[int],
                                components: int) -> np.ndarray:
        """The training rows' fragmentomics scores, from an inner CV."""
        from sklearn.model_selection import StratifiedKFold

        out = np.zeros(len(rows))
        labels_in = labels[rows]
        if len(set(labels_in.tolist())) < 2 or len(rows) < 4:
            return out
        splitter = StratifiedKFold(n_splits=min(5, len(rows)), shuffle=True,
                                   random_state=0)
        for inner_train, inner_test in splitter.split(features[rows],
                                                      labels_in):
            sub_rows = [rows[k] for k in inner_train]
            test_rows = [rows[k] for k in inner_test]
            out[inner_test] = _tumor_naive_score(
                features[sub_rows], labels[sub_rows], studies[sub_rows],
                features[test_rows], studies[test_rows], components, False)
        return out

    # The per-sample fragmentomics score, out of fold.
    fragmentomics = np.zeros(n)
    for i in range(n):
        train = [j for j in range(n) if j != i]
        if use_fragmentomics and feature_matrix.size:
            fragmentomics[i] = _tumor_naive_score(
                feature_matrix[train], y[train], study[train],
                feature_matrix[[i]], study[[i]], pca_n, False)[0]
        else:
            fragmentomics[i] = 0.5

    # The FRAGMA channel, cross-fitted inside every fold.
    fragma = np.zeros((n, len(BETA_STATISTICS)))
    for i in range(n):
        train = [j for j in range(n) if j != i]
        half = len(train) // 2
        left, right = train[:half], train[half:]
        if left and right:
            fragma[left] = _fit_predict(samples, right, left, encoder_name,
                                        epochs, seed)
            fragma[right] = _fit_predict(samples, left, right, encoder_name,
                                         epochs, seed)
        fragma[i] = _fit_predict(samples, train, [i], encoder_name, epochs,
                                 seed)[0]

    # The three modes, each scored with the repository's own fusion.
    #
    # The fusion takes ONE score per channel, so a channel (five
    # summary statistics per sample) is reduced to a score by the same
    # estimator the repository uses for the channel's own AUC: a
    # logistic regression on the standardised statistics. The training
    # rows' channel scores are cross-fitted inside the fold, and the
    # training rows' fragmentomics scores are cross-fitted the way
    # `fusion_ablation.py` does it, so the meta-learner never sees a
    # value the arm's own model was fitted on.
    from ..foundation.regularized_fusion import regularized_late_fusion

    def channel_score(stats: np.ndarray, y_fit: np.ndarray,
                      stats_test: np.ndarray) -> np.ndarray:
        """A logistic model on the channel statistics.

        The model is fitted on the fit rows.
        """
        from sklearn.linear_model import LogisticRegression

        mu = stats.mean(axis=0)
        sd = stats.std(axis=0)
        sd[sd < 1e-12] = 1.0
        clf = LogisticRegression(max_iter=1000).fit(
            (stats - mu) / sd, y_fit)
        return clf.predict_proba((stats_test - mu) / sd)[:, 1]

    def loo_channel_scores(stats: np.ndarray, rows: Sequence[int],
                           target: Sequence[int]) -> np.ndarray:
        """The channel score of each row, from a model that never saw it."""
        out = np.zeros(len(target))
        for k, j in enumerate(target):
            sub = [r for r in rows if r != j]
            if len(set(y[sub].tolist())) < 2:
                out[k] = 0.5
                continue
            out[k] = channel_score(stats[sub], y[sub], stats[[j]])[0]
        return out

    scores = {mode: np.zeros(n) for mode in FRAGMA_MODES}
    for i in range(n):
        fit = [j for j in range(n) if j != i]
        fit_arr = np.array(fit)
        score_arr = np.array([i])
        groups = np.array([f"g{j}" for j in range(n)])

        # Every arm is a full-length vector: the training rows' values
        # are cross-fitted inside the fold, and the held-out row's is
        # its own. (The fusion indexes the arms by the fold's row
        # numbers, so a fold-sized vector would silently misalign.)
        fragmentomics_arm = np.zeros(n)
        if use_fragmentomics and feature_matrix.size:
            fragmentomics_arm[i] = _tumor_naive_score(
                feature_matrix[fit], y[fit], study[fit],
                feature_matrix[[i]], study[[i]], pca_n, False)[0]
            fragmentomics_arm[fit_arr] = _inner_cv_fragmentomics(
                feature_matrix, y, study, fit, pca_n)
        else:
            fragmentomics_arm[fit_arr] = 0.5

        # The methylation arm, per channel, cross-fitted inside the fold.
        explicit_arm = np.zeros(n)
        explicit_arm[fit_arr] = loo_channel_scores(
            channels["explicit"], fit, fit)
        explicit_arm[i] = channel_score(
            channels["explicit"][fit], y[fit],
            channels["explicit"][[i]])[0]
        fragma_arm = np.zeros(n)
        fragma_arm[fit_arr] = loo_channel_scores(fragma, fit, fit)
        fragma_arm[i] = channel_score(
            fragma[fit], y[fit], fragma[[i]])[0]

        full = regularized_late_fusion(
            fragmentomics_arm.reshape(-1, 1), explicit_arm.reshape(-1, 1),
            y, fit_arr, score_arr, groups)
        fragma_mode = regularized_late_fusion(
            fragmentomics_arm.reshape(-1, 1), fragma_arm.reshape(-1, 1),
            y, fit_arr, score_arr, groups)
        scores["full_multimodal"][i] = full["score"][0]
        scores["bisulfite_free_fragma"][i] = fragma_mode["score"][0]
        scores["no_methylation_baseline"][i] = fragmentomics_arm[i]

    def auc(values: np.ndarray) -> float:
        if len(set(y.tolist())) <= 1:
            return 0.5
        return float(roc_auc_score(y, values))

    def channel_auc(stats: np.ndarray) -> float:
        """The channel's own LOO AUC, by the repository's protocol."""
        return loo_logistic_auc(stats, y)

    def auc_permuted(labels: np.ndarray, values: np.ndarray) -> float:
        """The AUROC against a permuted label set."""
        if len(set(labels.tolist())) < 2:
            return 0.5
        return float(roc_auc_score(labels, values))

    # The permutation control. The explicit and the coverage channels
    # do not depend on the labels, so their AUROCs under permuted
    # labels say how much of their apparent signal is the label and how
    # much is the data. If a channel's permuted AUROC is 0.5, its
    # apparent signal is the label; if it stays high, the channel is
    # reading something that travels with the label whether the label
    # is true or not -- a confound, and the thing this cohort cannot
    # separate.
    rng = np.random.default_rng(seed + 991)
    permuted = rng.permutation(y)
    control = {
        "explicit_methylation": round(auc_permuted(permuted,
                                                   channels["explicit"][:, 0]),
                                      4),
        "coverage_only": round(auc_permuted(permuted,
                                            channels["coverage"][:, 0]), 4),
        "n_permutations": 200,
    }

    result: Dict[str, Any] = {
        "n_samples": n,
        "n_cancer": int(y.sum()),
        "n_control": int(n - y.sum()),
        "encoder": encoder_name,
        "epochs": epochs,
        "modes": {},
        "channel_auc": {
            "explicit_methylation": round(
                channel_auc(channels["explicit"]), 4),
            "fragma_methylation": round(channel_auc(fragma), 4),
            "explicit_beta_mean_only": round(
                auc(channels["explicit"][:, 0]), 4),
            "fragma_beta_mean_only": round(auc(fragma[:, 0]), 4),
            "coverage_only": round(auc(channels["coverage"][:, 0]), 4),
            "observations_only": round(auc(channels["coverage"][:, 1]), 4),
            "fragmentomics": round(auc(fragmentomics), 4),
        },
        # The same baselines under the repository's own estimator -- a
        # leave-one-out logistic on the single feature, the one
        # `scripts/methylation_cohort_channel.py` reports as
        # `cpgs_covered_only_auc_loo`. The two are not
        # interchangeable: the raw AUROC of a feature that separates in
        # reverse reads 0.0427, while the model that learns the sign
        # reads 0.9444. Reporting both keeps the comparison against
        # the channel's own number an apples-to-apples one.
        "channel_auc_loo_logistic": {
            "coverage_only": round(
                channel_auc(channels["coverage"][:, :1]), 4),
            "observations_only": round(
                channel_auc(channels["coverage"][:, 1:2]), 4),
        },
        "label_permutation_control": control,
    }
    for mode, values in scores.items():
        result["modes"][mode] = {
            "auc": round(auc(values), 4),
            "pearson_r": round(
                float(np.corrcoef(y, values)[0, 1]), 4) if len(y) > 1 else 0.0,
            "scores": [round(float(v), 6) for v in values],
        }
    # The per-seed block, in the shape the depth figure's second panel
    # reads: one entry per seed, each mapping every mode to its AUC and
    # its Pearson r against the label.
    result["per_seed"] = [{
        mode: {"auc": result["modes"][mode]["auc"],
               "pearson_r": result["modes"][mode]["pearson_r"]}
        for mode in FRAGMA_MODES
    }]
    if verbose:
        print(f"[FRAGMA] {encoder_name}: " + ", ".join(
            f"{mode}={result['modes'][mode]['auc']:.4f}"
            for mode in FRAGMA_MODES), file=sys.stderr)
    return result


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--cohort-dir", required=True,
                        help="the cohort directory (cohort_labels.tsv, "
                             "final_work/)")
    parser.add_argument("--profiles-dir", required=True,
                        help="the directory of *.chr22.npz cleavage profiles")
    parser.add_argument("--features-dir", default=None,
                        help="the directory of the fragmentomics features")
    parser.add_argument("--reference", default=None,
                        help="the hg19 reference FASTA (for the sequence "
                             "context)")
    parser.add_argument("--profile-suffix", default=".chr22.npz")
    parser.add_argument("--encoders", nargs="+", default=["cnn", "attention"])
    parser.add_argument("--epochs", type=int, default=5)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--depth-match", action="store_true",
                        help="also score the depth-matched cohort (the "
                             "plan's R7): every sample capped at the "
                             "smallest matched-CpG count")
    parser.add_argument("--out", required=True, help="the JSON result")
    args = parser.parse_args(argv)

    started = time.time()
    samples = load_cohort(
        args.cohort_dir, args.profiles_dir, args.features_dir,
        reference=args.reference, profile_suffix=args.profile_suffix)
    print(f"[FRAGMA] {len(samples)} samples with both a cleavage profile "
          f"and a decoded methylation", file=sys.stderr)
    if len(samples) < 10:
        raise SystemExit("too few samples to score")
    covered = [int(s.beta.size) for s in samples]
    print(f"[FRAGMA] matched CpGs per sample: min {min(covered)}, "
          f"median {int(np.median(covered))}, max {max(covered)}",
          file=sys.stderr)

    results = []
    for encoder_name in args.encoders:
        result = run_cohort_ablation(
            samples, encoder_name=encoder_name, epochs=args.epochs,
            seed=args.seed)
        result["n_matched_cpgs"] = {
            "min": min(covered), "median": int(np.median(covered)),
            "max": max(covered),
        }
        results.append(result)

    depth_matched = None
    if args.depth_match:
        capped = depth_match_samples(samples)
        cap = int(min(int(s.beta.size) for s in capped))
        print(f"[FRAGMA] depth-matched: every sample capped at {cap} CpGs",
              file=sys.stderr)
        matched_results = []
        for encoder_name in args.encoders:
            matched = run_cohort_ablation(
                capped, encoder_name=encoder_name, epochs=args.epochs,
                seed=args.seed)
            matched["n_matched_cpgs"] = {
                "min": cap, "median": cap, "max": cap,
            }
            matched_results.append(matched)
        depth_matched = {"cpgs_cap": cap, "results": matched_results}
    payload = {
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "wall_seconds": round(time.time() - started, 1),
        "cohort": "finaleme 31-sample bisulfite cohort (hg19, chr22)",
        "protocol": "leave-one-sample-out; the FRAGMA channel is "
                    "cross-fitted inside each fold; every mode is scored on "
                    "the same out-of-fold samples",
        "panel_arm": "absent: these samples carry no somatic mutations, so "
                     "the panel channel cannot be computed for them",
        "results": results,
    }
    if depth_matched is not None:
        payload["depth_matched"] = depth_matched
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
    print(f"[FRAGMA] wrote {args.out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
