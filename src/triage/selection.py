"""Feature selection for the triage layer, done inside the fold.

The rule this module exists to enforce
--------------------------------------
Feature selection runs on the training fold only. Every number this
module produces -- a mutual-information score, a permutation importance,
a selected feature list -- is a function of the training data and the
labels of the training data, and it must be recomputed for each fold.

The repository has already paid for the other way round. The Jiang
re-analysis selected its top-50 discriminative motifs *before* the
cross-validation split, which inflated the reported AUC; fixing it meant
moving the selection inside the fold and accepting a lower headline
number (``data/JIANG_DATA_REQUEST.md``). The same mistake here would be
worse, because the whole point of this layer is that its numbers are
used to decide who pays for an expensive test.

Two rankings are produced
-------------------------
* **Mutual information** -- label-agnostic with respect to the model
  class, so it is the honest first cut when the model class itself is
  still being chosen. It is computed in nats and converted to bits by
  :func:`src.triage.registry.mutual_information_bits`.
* **Permutation importance** -- model-specific, and the one to trust when
  the model has to be defended to a clinician, because it measures the
  damage a single feature does when it is scrambled.

They usually disagree, and the disagreement is information: a feature that
is MI-ranked highly but permutation-irrelevant is one the model has found
a proxy for.
"""
from __future__ import annotations

from typing import Sequence

import numpy as np

__all__ = [
    "fit_medians",
    "apply_medians",
    "mutual_information_ranking",
    "permutation_ranking",
    "select_features",
    "selection_stability",
]


def fit_medians(X: np.ndarray) -> np.ndarray:
    """The per-column training median, ignoring missing values.

    A column that is entirely missing in the training fold gets a median
    of 0 and is reported by the caller as unavailable; it must not reach
    the model as a real value.
    """
    X = np.asarray(X, dtype=float)
    with np.errstate(all="ignore"):
        medians = np.nanmedian(X, axis=0)
    medians = np.where(np.isfinite(medians), medians, 0.0)
    return medians


def apply_medians(X: np.ndarray, medians: np.ndarray) -> np.ndarray:
    """Replace missing values with the training median."""
    X = np.asarray(X, dtype=float)
    medians = np.asarray(medians, dtype=float)
    mask = ~np.isfinite(X)
    if mask.any():
        X = X.copy()
        X[mask] = np.broadcast_to(medians, X.shape)[mask]
    return X


def mutual_information_ranking(X: np.ndarray,
                               y: np.ndarray,
                               feature_names: Sequence[str],
                               random_state: int = 42,
                               ) -> list[tuple[str, float]]:
    """Rank features by mutual information with the label, in bits.

    The matrix is expected to be finite; the caller imputes first.
    """
    from sklearn.feature_selection import mutual_info_classif

    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=int)
    if X.shape[0] == 0:
        raise ValueError("mutual information needs at least one sample")
    if len(set(y.tolist())) < 2:
        raise ValueError(
            "mutual information needs both classes present in the training "
            f"fold; got labels {sorted(set(y.tolist()))}"
        )
    scores = mutual_info_classif(
        X, y, random_state=random_state, discrete_features=False
    )
    scores = np.nan_to_num(scores, nan=0.0, posinf=0.0, neginf=0.0)
    ranked = sorted(
        zip(feature_names, scores.tolist()),
        key=lambda item: (-item[1], item[0]),
    )
    return [(name, float(score) / 0.6931471805599453) for name, score in ranked]


def permutation_ranking(model,
                         X: np.ndarray,
                         y: np.ndarray,
                         feature_names: Sequence[str],
                         n_repeats: int = 20,
                         random_state: int = 42,
                         ) -> list[tuple[str, float]]:
    """Rank features by permutation importance on the given data.

    The model must already be fitted. The importance is the drop in
    scoring performance when one column is shuffled, averaged over
    ``n_repeats`` shuffles.
    """
    from sklearn.inspection import permutation_importance

    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=int)
    result = permutation_importance(
        model, X, y, n_repeats=n_repeats, random_state=random_state,
        scoring="roc_auc",
    )
    scores = np.nan_to_num(result.importances_mean, nan=0.0)
    ranked = sorted(
        zip(feature_names, scores.tolist()),
        key=lambda item: (-item[1], item[0]),
    )
    return ranked


def select_features(X: np.ndarray,
                    y: np.ndarray,
                    feature_names: Sequence[str],
                    k: int = 5,
                    method: str = "mutual_info",
                    model=None,
                    random_state: int = 42,
                    ) -> tuple[list[str], dict[str, float]]:
    """Choose the ``k`` most informative features.

    ``method`` is ``"mutual_info"`` or ``"permutation"``. Permutation
    needs a fitted ``model``; mutual information does not.

    Returns the selected feature names and the full ranking as a dict, so
    a caller can report the whole ordering rather than only the cut.
    """
    if k <= 0:
        raise ValueError(f"k must be positive; got {k}")
    if method == "mutual_info":
        ranked = mutual_information_ranking(X, y, feature_names, random_state)
    elif method == "permutation":
        if model is None:
            raise ValueError("method='permutation' needs a fitted model")
        ranked = permutation_ranking(
            model, X, y, feature_names, random_state=random_state
        )
    else:
        raise ValueError(f"unknown selection method {method!r}")

    scores = {name: score for name, score in ranked}
    selected = [name for name, _ in ranked[:k]]
    return selected, scores


def selection_stability(X: np.ndarray,
                        y: np.ndarray,
                        feature_names: Sequence[str],
                        k: int = 5,
                        method: str = "mutual_info",
                        n_seeds: int = 10,
                        random_state: int = 42,
                        ) -> dict:
    """How often each feature survives selection across seeds.

    A feature selected in every seed is a different claim from a feature
    selected in one. This runs the selection on bootstrapped resamples of
    the *given* data -- it is a stability probe of the selection step, not
    a performance estimate, and it says nothing about how the model would
    behave on a new cohort.
    """
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=int)
    n = X.shape[0]
    if n == 0:
        raise ValueError("stability needs at least one sample")
    counts = {name: 0 for name in feature_names}
    rng = np.random.default_rng(random_state)
    for seed in range(n_seeds):
        idx = rng.choice(n, size=n, replace=True)
        if len(set(y[idx].tolist())) < 2:
            continue
        try:
            selected, _ = select_features(
                X[idx], y[idx], feature_names, k=k, method=method,
                random_state=random_state + seed,
            )
        except ValueError:
            continue
        for name in selected:
            counts[name] += 1
    return {
        "selection_frequency": {
            name: count / n_seeds for name, count in counts.items()
        },
        "k": k,
        "n_seeds": n_seeds,
        "method": method,
    }
