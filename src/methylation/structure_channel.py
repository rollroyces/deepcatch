"""A methylation channel that reads the joint call structure, not the count.

What this is
------------
The repository's methylation channel is a per-locus channel: it summarises
each CpG and aggregates. Measured on the one public stage-labelled plasma
cohort (GSE124600) that summary is a **null** -- the per-locus summaries are
anti-correlated with cancer (AUC 0.27-0.41) and the only class signal is the
number of loci called per sample, a coverage proxy.

A per-locus summary cannot read the JOINT structure of which loci are called,
and a model can. Measured on the same cohort, out-of-fold
(:func:`supervised_scores`) reaches AUC 0.9159 against the count's 0.7688,
the Stage I arm reaches 0.8558 against 0.7130, and the residualised structure
score carries a stage trend the count does not
(Spearman 0.2414, p = 0.0038 against 0.0961, p = 0.26). The numbers and the
controls are in ``results/geo_gse124600_ai_early_detection.json``; the
measurement is ``scripts/geo_gse124600_ai_early_detection.py``.

Two facts travel with that number and are not optional:

* **The values are call counts, not methylation levels.** 91% of the cells of
  the deposited matrix are exactly 0, and a zero means "this CpG was not
  called methylated in this sample". Nothing this channel produces is a
  methylation-level result.
* **The signal's tumour origin is unverified.** A tumour-vs-mucosa
  classifier trained on the deposited tissue samples transfers to plasma at
  0.5508, the two tissue classes sit in disjoint SRA accession blocks (so
  that contrast is confounded with submission order), and the patient pairing
  a tumour-informed test would need is not established.

Why a module
------------
The measurement lived in one script, which made it a result rather than a
component. This module is the component: the same functions the experiment
calls, so a later fusion layer can score a structure channel on the same
cohorts the other channels use, under the same controls.

That fusion layer now exists: :func:`structure_channel_scores` produces the
channel's per-sample scores for one fold, and they go into the ``meth`` slot
of ``src/foundation/regularized_fusion.py::regularized_late_fusion_3``. The
measurement is ``scripts/structure_channel_fusion.py`` and the artifact is
``results/structure_channel_fusion.json``: on GSE124600 the fused model
reads 0.9102 against the called-locus count's 0.7688, and it falls back to
that count when the channel is permuted (0.7587) or replaced by noise
(0.7589). The controls are part of the API, not a remark: every score is
produced **out of fold** (a basis or a classifier never sees the sample it
scores), and :func:`residualise_on_burden` exists because a score that only
re-reads coverage is not a structure result.
"""
from __future__ import annotations

from typing import Optional

import numpy as np

__all__ = [
    "DEFAULT_SEED",
    "call_indicators",
    "called_loci_count",
    "sample_normalised",
    "structure_scores",
    "structure_channel_scores",
    "residualise_on_burden",
    "supervised_scores",
    "welch_t",
]

DEFAULT_SEED = 20261208


def call_indicators(matrix) -> np.ndarray:
    """The binary call matrix (loci x samples): 1 where a locus was called.

    The deposited public matrices are methylated-CpG CALL matrices with
    normalised counts -- 91% of the cells are exactly 0, and a zero means
    "this CpG was not called methylated in this sample", not "this CpG is 0%
    methylated". The channel reads WHICH loci were called; it never reads the
    counts as methylation levels.
    """
    return (np.asarray(matrix) > 0).astype(np.float32)


def called_loci_count(calls) -> np.ndarray:
    """The coverage proxy: how many loci each sample called.

    This is the baseline every structure score has to beat, and the quantity
    :func:`residualise_on_burden` removes.
    """
    return np.asarray(calls).sum(axis=0).astype(float)


def sample_normalised(calls) -> np.ndarray:
    """Each sample's calls divided by its own call rate.

    A global depth difference between two cohorts (the deposited tissue arm
    is far deeper than the plasma arm) otherwise rides into every score.
    """
    calls = np.asarray(calls, dtype=np.float32)
    rate = calls.mean(axis=0, keepdims=True)
    return calls / np.maximum(rate, 1e-12)


def _pca_basis(centered: np.ndarray, k: int) -> np.ndarray:
    """An orthonormal locus-space basis for the top-k principal directions.

    The Gram matrix is (n_samples x n_samples), so this never forms the
    (loci x loci) covariance.
    """
    gram = centered.T @ centered
    weights, vectors = np.linalg.eigh(gram)
    order = np.argsort(weights)[::-1][:k]
    basis = centered @ vectors[:, order]
    norms = np.linalg.norm(basis, axis=0, keepdims=True)
    return basis / np.maximum(norms, 1e-12)


def structure_scores(calls: np.ndarray, healthy: np.ndarray, n_components: int = 20,
                     folds: int = 5, seed: int = DEFAULT_SEED) -> np.ndarray:
    """Reconstruction error against a PCA basis fitted on the healthy arm.

    Every sample is scored against a basis that never saw it. Fitting and
    scoring on the same healthy sample would make every healthy sample look
    normal by construction, and the resulting AUC would measure that artefact
    rather than the cohort -- on the measured cohort it was worth 0.10 AUC
    (0.9504 in-sample against 0.8508 out of fold).

    The healthy arm is split into folds; each fold's basis is fitted on the
    other folds' healthy samples and scores that fold's held-out healthy
    samples together with the cancer samples assigned to it, so every sample
    is scored by exactly one out-of-sample basis.
    """
    healthy_idx = np.where(healthy)[0]
    cancer_idx = np.where(~healthy)[0]
    rng = np.random.default_rng(seed)
    assignment = rng.permutation(len(cancer_idx)) % folds
    scores = np.zeros(calls.shape[1], dtype=float)
    for fold in range(folds):
        held = healthy_idx[fold::folds]
        fit_idx = np.setdiff1d(healthy_idx, held)
        fit = calls[:, fit_idx]
        mean = fit.mean(axis=1, keepdims=True)
        basis = _pca_basis(fit - mean, n_components)
        for group in (held, cancer_idx[assignment == fold]):
            if len(group) == 0:
                continue
            centered = calls[:, group] - mean
            residual = centered - basis @ (basis.T @ centered)
            scores[group] = (residual ** 2).sum(axis=0)
    return scores


def structure_channel_scores(calls: np.ndarray, y: np.ndarray,
                             fit_idx: np.ndarray, score_idx: np.ndarray,
                             variant: str = "supervised",
                             n_components: int = 50, n_inner: int = 3,
                             seed: int = DEFAULT_SEED,
                             groups: Optional[np.ndarray] = None) -> tuple:
    """Fusion-ready structure-channel scores for one fold.

    Returns ``(fit_scores, score_scores)``, both aligned to the index
    arrays they were asked for.

    * ``score_scores`` -- the scored rows, from a model fitted on
      ``fit_idx`` and nothing else.
    * ``fit_scores`` -- the training rows, **cross-fitted inside
      ``fit_idx``**: each training row is scored by a model that never saw
      it. A fusion's meta-learner is trained on the training rows' channel
      scores, so scores produced in-sample would make the meta-learner
      over-weight that channel; the FRAGMA ablation cross-fits its
      encoder channel for the same reason
      (``src/fragma_ablation/run_ablation.py``).

    ``groups`` -- one group id per row -- makes the inner cross-fitting
    **group-aware**: the inner folds are drawn with
    ``StratifiedGroupKFold``, so two libraries of the same patient never
    sit on opposite sides of an inner split. Without it the inner split is
    stratified by label only, and a cohort that ships replicate libraries
    (``TBR911.rep1`` / ``TBR911.rep2``) would let a training row be
    scored by a model that had seen its own replicate.

    Two variants, both reading the JOINT call pattern of the matrix:

    * ``"supervised"`` -- principal components of the binary call matrix,
      then an L2 logistic regression on their projections. This is the arm
      that reads 0.9159 on GSE124600 against the called-locus count's
      0.7688.
    * ``"one_class"`` -- the reconstruction error against a basis fitted on
      the healthy rows only. It never sees a label, so it cannot overfit
      the class, and it is the variant to use when the fusion's own
      meta-learner should be the only place labels are used.
    """
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import StratifiedKFold

    if variant not in ("supervised", "one_class"):
        raise ValueError(f"unknown structure-channel variant: {variant}")

    calls = np.asarray(calls, dtype=np.float32)
    y = np.asarray(y)
    fit_idx = np.asarray(fit_idx)
    score_idx = np.asarray(score_idx)

    def _fit(train_rows: np.ndarray):
        """Fit the channel on ``train_rows``; return what scores it needs."""
        # The principal components live in the sample space (a Gram matrix
        # of the rows), so there can be at most ``len(train_rows) - 1``
        # of them. Asking for more would index past the eigendecomposition.
        k = int(max(2, min(n_components, len(train_rows) - 1)))
        if variant == "one_class":
            healthy = train_rows[y[train_rows] == 0]
            if len(healthy) < 2:
                raise ValueError(
                    "the one-class variant needs at least two healthy rows "
                    "in the fitting pool")
            healthy_calls = calls[:, healthy]
            healthy_mean = healthy_calls.mean(axis=1, keepdims=True)
            healthy_basis = _pca_basis(healthy_calls - healthy_mean, k)
            return healthy_basis, healthy_mean, None
        train = calls[:, train_rows]
        if len(np.unique(y[train_rows])) < 2:
            raise ValueError(
                "the supervised structure channel needs both classes in the "
                "fitting pool; a single-class pool would fit a constant")
        mean = train.mean(axis=1, keepdims=True)
        basis = _pca_basis(train - mean, k)
        x = (basis.T @ (train - mean)).T
        model = LogisticRegression(C=1.0, max_iter=5000).fit(x, y[train_rows])
        return basis, mean, model

    def _score(basis, mean, model, rows: np.ndarray) -> np.ndarray:
        centered = calls[:, rows] - mean
        if variant == "one_class":
            residual = centered - basis @ (basis.T @ centered)
            return (residual ** 2).sum(axis=0)
        return model.decision_function((basis.T @ centered).T)

    basis, mean, model = _fit(fit_idx)
    score_scores = _score(basis, mean, model, score_idx)

    fit_scores = np.zeros(len(fit_idx), dtype=float)
    n_splits = int(max(2, min(n_inner, len(fit_idx))))
    if groups is None:
        splitter = StratifiedKFold(n_splits=n_splits, shuffle=True,
                                   random_state=seed)
        splits = splitter.split(np.zeros(len(fit_idx)), y[fit_idx])
    else:
        from sklearn.model_selection import StratifiedGroupKFold

        groups = np.asarray(groups)
        splitter = StratifiedGroupKFold(n_splits=n_splits, shuffle=True,
                                        random_state=seed)
        splits = splitter.split(np.zeros(len(fit_idx)), y[fit_idx],
                                groups[fit_idx])
    for tr_in, te_in in splits:
        inner_basis, inner_mean, inner_model = _fit(fit_idx[tr_in])
        fit_scores[te_in] = _score(inner_basis, inner_mean, inner_model,
                                   fit_idx[te_in])
    return fit_scores, score_scores


def residualise_on_burden(score: np.ndarray, burden_values: np.ndarray,
                          healthy: np.ndarray) -> np.ndarray:
    """The score's residual after regressing on log burden, fitted on healthy.

    A structure score that survives this is not simply a coverage score.
    """
    x = np.log(np.asarray(burden_values, dtype=float))
    xc = x - x[healthy].mean()
    slope = float((xc[healthy] * (score[healthy] - score[healthy].mean())).sum()
                  / max((xc[healthy] ** 2).sum(), 1e-12))
    return score - (score[healthy].mean() + slope * xc)


def supervised_scores(calls: np.ndarray, y: np.ndarray, n_components: int = 50,
                      folds: int = 5, seed: int = DEFAULT_SEED):
    """Out-of-fold decision scores: fold-internal PCA, then L2 logistic
    regression.

    Nothing is fitted on the test fold. Returns the scores and the fold
    splits, so a null control can permute the labels inside the same folds
    (``src.foundation.label_control.foldwise_permuted_labels``).
    """
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import StratifiedKFold

    splitter = StratifiedKFold(n_splits=folds, shuffle=True, random_state=seed)
    scores = np.zeros(len(y), dtype=float)
    splits = []
    for train, test in splitter.split(np.zeros(len(y)), y):
        splits.append((train, test))
        mean = calls[:, train].mean(axis=1, keepdims=True)
        basis = _pca_basis(calls[:, train] - mean, n_components)
        train_x = (basis.T @ (calls[:, train] - mean)).T
        test_x = (basis.T @ (calls[:, test] - mean)).T
        model = LogisticRegression(C=1.0, max_iter=5000)
        model.fit(train_x, y[train])
        scores[test] = model.decision_function(test_x)
    return scores, splits


def welch_t(x_pos: np.ndarray, x_neg: np.ndarray) -> np.ndarray:
    """Welch t per locus, on sample-normalised calls."""
    mean_pos, mean_neg = x_pos.mean(axis=1), x_neg.mean(axis=1)
    var_pos = x_pos.var(axis=1, ddof=1) / x_pos.shape[1]
    var_neg = x_neg.var(axis=1, ddof=1) / x_neg.shape[1]
    return (mean_pos - mean_neg) / np.sqrt(np.maximum(var_pos + var_neg, 1e-12))
