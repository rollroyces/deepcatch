"""The triage model: a small, calibrated, self-checking classifier.

What this model is for
----------------------
It is a *gate*. It sits in front of an expensive confirmatory test and
decides who is worth testing. That changes what "good" means:

* The AUC is not the headline. The headline is **how many expensive tests
  the gate lets through, and how many cancers it keeps**.
* The probability has to mean what it says. A score of 30% that is read
  as "30% chance of cancer" is a risk communication to a patient, and a
  miscalibrated model miscommunicates.
* The confidence has to be checkable. A model that reports "82% confident"
  has made a claim that can be falsified, and this module falsifies it on
  every fit.

Why the calibration is done this way
------------------------------------
DeepCatch already ran the obvious experiment and it failed: post-hoc
isotonic calibration of the LR fusion regressed the AUC on every one of
ten seeds and collapsed Sens@99 from 0.833 to 0.646, in two seeds to zero
(``docs/FUSION_ISOTONIC.md``). The explanation in that document is the
one this module is built around: the input was already a [0, 1] class
posterior, so a second monotone map removed information instead of adding
it.

So the calibration here is applied to the **decision margin**, not to the
posterior, and it is fitted on **out-of-fold margins**, not in-sample
scores. A margin is unbounded and its relationship to the probability is
a genuine two-parameter shape that the data should be allowed to set.

Isotonic is kept as a challenger rather than dropped: the argument above
is specific to already-posterior inputs, and the margin is not one. The
challenger has to *win* to be adopted -- lower Brier and lower expected
calibration error, with no loss of discrimination -- or the default stays
Platt.

Three numbers come out of a prediction, not one
------------------------------------------------
1. ``p_cancer`` -- the calibrated probability.
2. ``confidence`` -- the calibrated probability that *the reported call*
   is correct. This is not the same as ``p_cancer`` and it is not
   ``max(p, 1-p)``: a case called positive at p = 0.52 has a call accuracy
   of about 52%, and reporting "52% confident" is the honest answer.
3. ``review_required`` -- set when the case is out of distribution, when
   the conformal prediction set is ambiguous, or when the confidence is
   below a floor.

The confidence is *conditional* on the call, which is why it needs its
own calibration: a globally calibrated model is not automatically
calibrated within the subset it decided to call positive.

The gate on the gate
--------------------
:func:`src.triage.stats.confidence_accuracy_gate` bins the out-of-fold
cases by reported confidence and checks that the observed accuracy in
each bin matches what was reported. If it does not, the fit reports
``confidence_gate.passed = False`` and the confidence must not be shown
to a clinician. A confidence score that has not been checked against the
outcomes it claims to predict is decoration.

Research use only. Not a clinical device.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Optional, Sequence

import numpy as np

from .selection import (
    apply_medians,
    fit_medians,
    mutual_information_ranking,
    select_features,
)

__all__ = [
    "Preprocessor",
    "MarginCalibrator",
    "ConfidenceModel",
    "OODDetector",
    "TriageModel",
    "threshold_at_specification",
    "conformal_quantile",
    "conformal_set",
]


# ---------------------------------------------------------------------------
# Preprocessing
# ---------------------------------------------------------------------------

@dataclass
class Preprocessor:
    """Median imputation, missing indicators and standardisation.

    Every statistic is fitted on the training fold. The missing-indicator
    columns are appended, so the model can tell "this value was imputed"
    from "this value was measured and it is the median".
    """

    medians: np.ndarray
    missing_columns: list[int]
    mean_: np.ndarray
    scale_: np.ndarray
    feature_names: list[str] = field(default_factory=list)

    @classmethod
    def fit(cls, X: np.ndarray, feature_names: Sequence[str]) -> "Preprocessor":
        X = np.asarray(X, dtype=float)
        medians = fit_medians(X)
        missing = [
            index for index in range(X.shape[1])
            if not np.isfinite(X[:, index]).all()
        ]
        imputed = apply_medians(X, medians)
        mean = imputed.mean(axis=0)
        scale = imputed.std(axis=0)
        scale = np.where(scale > 1e-12, scale, 1.0)
        return cls(
            medians=medians,
            missing_columns=missing,
            mean_=mean,
            scale_=scale,
            feature_names=list(feature_names),
        )

    def base(self, X: np.ndarray) -> np.ndarray:
        """Imputed and standardised features, without the indicators."""
        imputed = apply_medians(np.asarray(X, dtype=float), self.medians)
        return (imputed - self.mean_) / self.scale_

    def transform(self, X: np.ndarray) -> np.ndarray:
        """The model-input matrix: standardised values plus indicators."""
        X = np.asarray(X, dtype=float)
        imputed = apply_medians(X, self.medians)
        standardised = (imputed - self.mean_) / self.scale_
        if not self.missing_columns:
            return standardised
        indicators = np.isnan(X).astype(float)
        return np.hstack([standardised, indicators[:, self.missing_columns]])

    @property
    def output_names(self) -> list[str]:
        names = list(self.feature_names)
        names.extend(
            f"{self.feature_names[index]}_missing"
            for index in self.missing_columns
        )
        return names


# ---------------------------------------------------------------------------
# Calibration
# ---------------------------------------------------------------------------

class MarginCalibrator:
    """Maps a decision margin to a probability.

    ``platt`` fits a logistic function of the margin (two parameters).
    ``isotonic`` fits a free monotone map, which needs far more calibration
    data than this layer is likely to have and is kept only as a
    challenger.
    """

    def __init__(self, method: str = "platt"):
        if method not in {"platt", "isotonic"}:
            raise ValueError(f"unknown calibrator {method!r}")
        self.method = method
        self._model = None
        self._fitted = False

    def fit(self, margins: np.ndarray, y: np.ndarray) -> "MarginCalibrator":
        margins = np.asarray(margins, dtype=float).ravel()
        y = np.asarray(y, dtype=int).ravel()
        if len(y) == 0:
            raise ValueError("cannot fit a calibrator on no data")
        if len(set(y.tolist())) < 2:
            # A single-class calibration set cannot identify a probability
            # map. Fall back to the observed base rate, which is at least
            # honest about what the data supports.
            self._model = ("constant", float(y.mean()))
            self._fitted = True
            return self
        if self.method == "platt":
            from sklearn.linear_model import LogisticRegression
            model = LogisticRegression(C=1e6, max_iter=1000)
            model.fit(margins.reshape(-1, 1), y)
            self._model = ("platt", model)
        else:
            from sklearn.isotonic import IsotonicRegression
            model = IsotonicRegression(y_min=0.0, y_max=1.0,
                                       out_of_bounds="clip")
            model.fit(margins, y)
            self._model = ("isotonic", model)
        self._fitted = True
        return self

    def predict_proba(self, margins: np.ndarray) -> np.ndarray:
        if not self._fitted:
            raise RuntimeError("calibrator is not fitted")
        margins = np.asarray(margins, dtype=float).ravel()
        kind, payload = self._model
        if kind == "constant":
            return np.full(len(margins), payload, dtype=float)
        if kind == "platt":
            return payload.predict_proba(margins.reshape(-1, 1))[:, 1]
        return np.asarray(payload.predict(margins), dtype=float)

    def as_dict(self) -> dict:
        if not self._fitted:
            return {"fitted": False}
        kind, payload = self._model
        if kind == "platt":
            return {
                "fitted": True,
                "method": self.method,
                "slope": float(payload.coef_[0][0]),
                "intercept": float(payload.intercept_[0]),
            }
        if kind == "isotonic":
            return {
                "fitted": True,
                "method": self.method,
                "n_thresholds": int(len(payload.X_thresholds_)),
            }
        return {"fitted": True, "method": self.method, "constant": payload}


class ConfidenceModel:
    """The calibrated probability that the *call* is correct.

    The rule is short, and it is short for a reason.

    The call is a deterministic function of the calibrated probability: it
    is ``p`` compared against a threshold. So the event "the call is
    positive" is measurable with respect to the score, and conditioning on
    it cannot change the distribution of the label given the score:

    * the call is positive -> the call is right exactly when ``y = 1``,
      so ``P(correct) = P(y = 1 | score) = p``;
    * the call is negative -> the call is right exactly when ``y = 0``,
      so ``P(correct) = 1 - p``.

    Fitting a *separate* calibration to each side of the threshold -- the
    apparently more careful thing to do -- is wrong, and measurably so.
    The two sides have different class compositions, so the two
    calibrations disagree at the same score, and the reported confidence
    then jumps when a case crosses the threshold for no reason at all. On
    the PHTS cohort that artefact was visible directly: two cases with the
    same margin and the same calibrated probability were given confidences
    of 0.83 and 0.13. This class keeps one calibrator and applies the
    identity above.

    The confidence is still checked against outcomes after every fit; see
    :func:`src.triage.stats.confidence_accuracy_gate`.
    """

    def __init__(self, calibrator: str = "platt"):
        self.calibrator = calibrator
        self.fitted = False

    def fit(self, p_calibrated: np.ndarray,
            calls: np.ndarray) -> "ConfidenceModel":
        self.fitted = True
        return self

    def predict_confidence(self, p_calibrated: np.ndarray,
                           calls: np.ndarray) -> np.ndarray:
        if not self.fitted:
            raise RuntimeError("confidence model is not fitted")
        p = np.asarray(p_calibrated, dtype=float).ravel()
        calls = np.asarray(calls, dtype=int).ravel()
        confidence = np.where(calls == 1, p, 1.0 - p)
        return np.clip(confidence, 0.0, 1.0)

    def as_dict(self) -> dict:
        return {
            "fitted": self.fitted,
            "rule": "p for a positive call, 1 - p for a negative call",
            "note": (
                "The call is a deterministic function of the calibrated "
                "probability, so conditioning on the call cannot change "
                "P(y=1|score); a per-side calibration would only introduce "
                "an inconsistency at the threshold."
            ),
        }


# ---------------------------------------------------------------------------
# Threshold, OOD, conformal
# ---------------------------------------------------------------------------

def threshold_at_specification(y_true: np.ndarray,
                               scores: np.ndarray,
                               target_specificity: float) -> float:
    """The smallest score threshold that keeps specificity at the target.

    Returns ``inf`` when no threshold achieves the target, which makes the
    model call nothing positive -- the honest outcome when the negatives
    outrank the positives at every cut.
    """
    y_true = np.asarray(y_true, dtype=int)
    scores = np.asarray(scores, dtype=float)
    negatives = scores[y_true == 0]
    positives = scores[y_true == 1]
    if len(negatives) == 0:
        return float("-inf")
    # Specificity >= target means at most (1 - target) of the negatives
    # may be above the threshold.
    allowed = int(np.floor((1.0 - target_specificity) * len(negatives)))
    if allowed <= 0:
        return float("inf")
    ordered = np.sort(negatives)[::-1]
    candidate = ordered[allowed - 1]
    if len(positives) and candidate < positives.max():
        # The cut has to sit above every positive it keeps; if the
        # specificity-optimal cut is below the top positive, move it up to
        # the smallest positive above it so no positive is lost.
        above = positives[positives > candidate]
        if len(above):
            candidate = float(np.min(above))
    return float(candidate)


class OODDetector:
    """Mahalanobis distance to the training feature distribution.

    A cheap, deterministic out-of-distribution flag: how far a sample sits
    from the centre of the training data, in units of the training
    covariance. The threshold is the training set's own quantile, so by
    construction about one training sample in a hundred is flagged.
    """

    def __init__(self, quantile: float = 0.99):
        self.quantile = quantile
        self.mean_: Optional[np.ndarray] = None
        self.precision_: Optional[np.ndarray] = None
        self.threshold_: Optional[float] = None
        self._fitted = False

    def fit(self, X_base: np.ndarray) -> "OODDetector":
        X_base = np.asarray(X_base, dtype=float)
        if X_base.shape[0] < 2:
            raise ValueError("OOD detector needs at least two training rows")
        self.mean_ = X_base.mean(axis=0)
        covariance = np.cov(X_base, rowvar=False)
        covariance = np.atleast_2d(covariance)
        # A regularised inverse: with a handful of samples and correlated
        # features the raw covariance can be singular.
        covariance = covariance + 1e-6 * np.eye(covariance.shape[0])
        self.precision_ = np.linalg.pinv(covariance)
        # The detector is usable from here on; the quantile below needs the
        # distance function, which checks this flag.
        self._fitted = True
        distances = self.distances(X_base)
        self.threshold_ = float(np.quantile(distances, self.quantile))
        return self

    def distances(self, X_base: np.ndarray) -> np.ndarray:
        if not self._fitted:
            raise RuntimeError("OOD detector is not fitted")
        X_base = np.asarray(X_base, dtype=float)
        delta = X_base - self.mean_
        quadratic = np.einsum("ij,jk,ik->i", delta, self.precision_, delta)
        return np.maximum(quadratic, 0.0)

    def is_ood(self, X_base: np.ndarray) -> np.ndarray:
        return self.distances(X_base) > self.threshold_

    def as_dict(self) -> dict:
        return {
            "fitted": self._fitted,
            "quantile": self.quantile,
            "threshold": self.threshold_,
        }


def conformal_quantile(p_cal: np.ndarray, y_cal: np.ndarray,
                       alpha: float) -> float:
    """The split-conformal quantile of the nonconformity scores.

    The nonconformity of a case is ``1 - p`` if it is a cancer and ``p``
    if it is not. The conformal prediction set of a new case is every
    label whose nonconformity is below the quantile.
    """
    p_cal = np.asarray(p_cal, dtype=float).ravel()
    y_cal = np.asarray(y_cal, dtype=int).ravel()
    if len(y_cal) == 0:
        return 1.0
    scores = np.where(y_cal == 1, 1.0 - p_cal, p_cal)
    n = len(scores)
    level = min(1.0, math.ceil((n + 1) * (1.0 - alpha)) / n)
    return float(np.quantile(scores, level, method="higher"))


def conformal_set(p: float, q: float) -> list[int]:
    """The conformal prediction set for one calibrated probability."""
    labels: list[int] = []
    if p <= q:
        labels.append(0)
    if (1.0 - p) <= q:
        labels.append(1)
    return labels


# ---------------------------------------------------------------------------
# The model
# ---------------------------------------------------------------------------

def _make_base_model(base: str, seed: int):
    """The base learner.

    ``lr`` is the default on purpose. Araujo et al. (Sci Rep 2024) found
    ridge regression on three CBC quantities beat LightGBM on 396,848
    women, and this repository's own foundation-model experiment found a
    linear model beat a neural encoder on n=40. A boosted tree is kept as
    a challenger and has to win on the evidence.

    No ``class_weight``: re-weighting the classes changes the implied
    prior, and a model whose probabilities do not reflect the population
    prior cannot be calibrated into probabilities that do.
    """
    if base == "lr":
        from sklearn.linear_model import LogisticRegression
        return LogisticRegression(max_iter=5000, random_state=seed)
    if base == "gbdt":
        from sklearn.ensemble import HistGradientBoostingClassifier
        return HistGradientBoostingClassifier(
            max_iter=200, learning_rate=0.05, max_depth=3,
            l2_regularization=1.0, random_state=seed,
        )
    raise ValueError(f"unknown base model {base!r}")


class TriageModel:
    """A calibrated, self-checking binary classifier for the triage gate.

    Parameters
    ----------
    base:
        ``"lr"`` (default) or ``"gbdt"``.
    calibrator:
        ``"platt"`` (default) or ``"isotonic"``.
    target_specificity:
        The specificity the operating threshold is set to, on the
        out-of-fold scores.
    alpha:
        The conformal miscoverage level. ``alpha = 0.10`` means a
        prediction set that contains the true label at least 90% of the
        time.
    n_seeds / n_splits:
        The cross-validation protocol. The default (5 seeds of stratified
        5-fold) is the protocol the rest of this repository's benchmarks
        use.
    select_k:
        When set, the number of features selected **inside each training
        fold** by mutual information. ``None`` keeps every feature.
    """

    def __init__(self,
                 base: str = "lr",
                 calibrator: str = "platt",
                 target_specificity: float = 0.95,
                 alpha: float = 0.10,
                 seed: int = 42,
                 n_seeds: int = 5,
                 n_splits: int = 5,
                 select_k: Optional[int] = None,
                 select_method: str = "mutual_info",
                 confidence_tolerance: float = 0.15,
                 confidence_gate_z: float = 2.0,
                 confidence_gate_strict: bool = False,
                 ood_quantile: float = 0.99):
        self.base = base
        self.calibrator = calibrator
        self.target_specificity = target_specificity
        self.alpha = alpha
        self.seed = seed
        self.n_seeds = n_seeds
        self.n_splits = n_splits
        self.select_k = select_k
        self.select_method = select_method
        self.confidence_tolerance = confidence_tolerance
        self.confidence_gate_z = confidence_gate_z
        self.confidence_gate_strict = confidence_gate_strict
        self.ood_quantile = ood_quantile

        self.feature_names: list[str] = []
        self.report_: dict = {}
        self.preprocessor_: Optional[Preprocessor] = None
        self.model_ = None
        self.calibrator_: Optional[MarginCalibrator] = None
        self.confidence_: Optional[ConfidenceModel] = None
        self.ood_: Optional[OODDetector] = None
        self.threshold_: Optional[float] = None
        self.conformal_q_: Optional[float] = None

    # -- internals ---------------------------------------------------------

    def _fit_fold(self, X_tr, y_tr, X_te, seed, w_tr=None):
        """Fit on a training fold, return the artefacts and the test scores."""
        feature_names = self.feature_names
        columns = list(range(X_tr.shape[1]))

        if self.select_k is not None and self.select_k < len(columns):
            preprocessor = Preprocessor.fit(X_tr, feature_names)
            finite = preprocessor.transform(X_tr)
            selected, _ = select_features(
                finite, y_tr, feature_names, k=self.select_k,
                method=self.select_method, random_state=seed,
            )
            keep = [index for index, name in enumerate(feature_names)
                    if name in set(selected)]
            columns = keep
            X_tr = X_tr[:, columns]
            X_te = X_te[:, columns]
            feature_names = [feature_names[index] for index in columns]

        preprocessor = Preprocessor.fit(X_tr, feature_names)
        X_tr_t = preprocessor.transform(X_tr)
        X_te_t = preprocessor.transform(X_te)

        model = _make_base_model(self.base, seed).fit(
            X_tr_t, y_tr, sample_weight=w_tr)
        margins_tr = _decision_function(model, X_tr_t)
        margins_te = _decision_function(model, X_te_t)

        # --- calibration is fitted on out-of-fold margins of the training
        # fold, never on the model's own in-sample margins.
        inner = _stratified_splits(X_tr, y_tr, self.n_splits, seed + 7919)
        inner_margins = np.zeros(len(y_tr), dtype=float)
        for inner_tr, inner_te in inner:
            inner_pre = Preprocessor.fit(X_tr[inner_tr], feature_names)
            inner_model = _make_base_model(self.base, seed).fit(
                inner_pre.transform(X_tr[inner_tr]), y_tr[inner_tr],
                sample_weight=(None if w_tr is None else w_tr[inner_tr]),
            )
            inner_margins[inner_te] = _decision_function(
                inner_model, inner_pre.transform(X_tr[inner_te])
            )

        calibrator = MarginCalibrator(self.calibrator).fit(inner_margins, y_tr)
        p_inner = calibrator.predict_proba(inner_margins)
        threshold = threshold_at_specification(
            y_tr, p_inner, self.target_specificity
        )
        calls_inner = (p_inner >= threshold).astype(int)
        confidence_model = ConfidenceModel(self.calibrator).fit(
            p_inner, calls_inner
        )
        conformal_q = conformal_quantile(p_inner, y_tr, self.alpha)
        ood = OODDetector(self.ood_quantile).fit(preprocessor.base(X_tr))

        p_te = calibrator.predict_proba(margins_te)
        calls_te = (p_te >= threshold).astype(int)
        confidence_te = confidence_model.predict_confidence(p_te, calls_te)
        ood_te = ood.is_ood(preprocessor.base(X_te))
        sets_te = [conformal_set(float(p), conformal_q) for p in p_te]

        return {
            "p": p_te,
            "calls": calls_te,
            "confidence": confidence_te,
            "ood": ood_te,
            "sets": sets_te,
            "margins": margins_te,
            "threshold": threshold,
            "calibrator": calibrator,
            "confidence_model": confidence_model,
            "ood_detector": ood,
            "conformal_q": conformal_q,
            "feature_names": feature_names,
        }

    # -- public API --------------------------------------------------------

    def fit(self, X: np.ndarray, y: np.ndarray,
            feature_names: Optional[Sequence[str]] = None,
            sample_weight: Optional[np.ndarray] = None) -> "TriageModel":
        """Fit the model, optionally with survey weights.

        ``sample_weight`` is a per-sample weight, and it is how a complex
        survey enters the model: NHANES oversamples some groups, and an
        unweighted fit answers a question about the *sample* rather than
        about the population the sample stands for. The weights are passed
        to the base learner's fit; they are not used to reweight the
        calibration set, because the calibration is already fitted on
        out-of-fold margins from the same weighted fit.
        """
        X = np.asarray(X, dtype=float)
        y = np.asarray(y, dtype=int).ravel()
        if sample_weight is not None:
            sample_weight = np.asarray(sample_weight, dtype=float).ravel()
            if len(sample_weight) != len(y):
                raise ValueError(
                    f"sample_weight has {len(sample_weight)} entries for "
                    f"{len(y)} samples")
            if (sample_weight <= 0).any():
                raise ValueError("sample_weight must be positive")
        if X.shape[0] != len(y):
            raise ValueError(
                f"X has {X.shape[0]} rows and y has {len(y)} entries"
            )
        if len(set(y.tolist())) < 2:
            raise ValueError("the training labels must contain both classes")
        if feature_names is None:
            feature_names = [f"f{index}" for index in range(X.shape[1])]
        if len(feature_names) != X.shape[1]:
            raise ValueError(
                f"{len(feature_names)} feature names for {X.shape[1]} columns"
            )
        self.feature_names = list(feature_names)

        per_seed: list[dict] = []
        pooled: dict[str, list] = {
            "y": [], "p": [], "calls": [], "confidence": [], "ood": [],
            "sets": [], "margins": [],
        }
        for seed in range(self.seed, self.seed + self.n_seeds):
            splits = _stratified_splits(X, y, self.n_splits, seed)
            y_seed, p_seed, calls_seed = [], [], []
            conf_seed, ood_seed, sets_seed, margin_seed = [], [], [], []
            thresholds: list[float] = []
            for train_idx, test_idx in splits:
                fold = self._fit_fold(
                    X[train_idx], y[train_idx], X[test_idx], seed,
                    w_tr=(None if sample_weight is None
                          else sample_weight[train_idx]),
                )
                y_seed.extend(y[test_idx].tolist())
                p_seed.extend(fold["p"].tolist())
                calls_seed.extend(fold["calls"].tolist())
                conf_seed.extend(fold["confidence"].tolist())
                ood_seed.extend(fold["ood"].tolist())
                sets_seed.extend(fold["sets"])
                margin_seed.extend(fold["margins"].tolist())
                thresholds.append(float(fold["threshold"]))
            y_arr = np.asarray(y_seed)
            p_arr = np.asarray(p_seed)
            calls_arr = np.asarray(calls_seed)
            conf_arr = np.asarray(conf_seed)
            from sklearn.metrics import roc_auc_score
            auc = float(roc_auc_score(y_arr, p_arr))
            per_seed.append({
                "seed": seed,
                "auc": auc,
                "fold_thresholds": thresholds,
            })
            if seed == self.seed:
                pooled["y"].extend(y_arr.tolist())
                pooled["p"].extend(p_arr.tolist())
                pooled["calls"].extend(calls_arr.tolist())
                pooled["confidence"].extend(conf_arr.tolist())
                pooled["ood"].extend(ood_seed)
                pooled["sets"].extend(sets_seed)
                pooled["margins"].extend(margin_seed)

        y_pool = np.asarray(pooled["y"], dtype=int)
        p_pool = np.asarray(pooled["p"], dtype=float)
        calls_pool = np.asarray(pooled["calls"], dtype=int)
        conf_pool = np.asarray(pooled["confidence"], dtype=float)
        ood_pool = np.asarray(pooled["ood"], dtype=bool)

        # The final model is fitted on all the data, with its own
        # out-of-fold calibration.
        self.preprocessor_, self.model_, self.calibrator_, self.confidence_, \
            self.ood_, self.threshold_, self.conformal_q_ = \
            self._fit_final(X, y, w=sample_weight)

        from .stats import (
            brier_score,
            calibration_slope_intercept,
            confidence_accuracy_gate,
            expected_calibration_error,
            max_calibration_error,
            reliability_table,
        )
        from sklearn.metrics import roc_auc_score

        slope, intercept = calibration_slope_intercept(y_pool, p_pool)
        weighted_block = None
        if sample_weight is not None:
            from sklearn.metrics import roc_auc_score as _roc_auc

            from .stats import (
                weighted_brier_score,
                weighted_expected_calibration_error,
            )
            w_pool = np.asarray(sample_weight, dtype=float)
            weighted_block = {
                "auc": float(_roc_auc(y_pool, p_pool, sample_weight=w_pool)),
                "brier": weighted_brier_score(y_pool, p_pool, w_pool),
                "ece": weighted_expected_calibration_error(
                    y_pool, p_pool, w_pool),
                "note": (
                    "Weighted by the survey weights. A complex survey is "
                    "not a simple random sample, so the unweighted numbers "
                    "above answer a question about the sample rather than "
                    "about the population the sample stands for."
                ),
            }
        coverage = float(np.mean([
            int(y_pool[index]) in pooled["sets"][index]
            for index in range(len(y_pool))
        ]))
        ambiguous = float(np.mean([
            len(set(pooled["sets"][index])) > 1 for index in range(len(y_pool))
        ]))
        gate = confidence_accuracy_gate(
            y_pool, calls_pool, conf_pool,
            tolerance=self.confidence_tolerance,
            z=self.confidence_gate_z,
            strict=self.confidence_gate_strict,
        )
        # The strict rule (every bin inside the tolerance, accuracy
        # non-decreasing) is always computed as well, so a reader can see
        # what the statistical rule is relaxing.
        strict_gate = confidence_accuracy_gate(
            y_pool, calls_pool, conf_pool,
            tolerance=self.confidence_tolerance,
            strict=True,
        )

        specificity = float(np.mean(
            1.0 - calls_pool[y_pool == 0]
        )) if np.any(y_pool == 0) else float("nan")
        sensitivity = float(np.mean(
            calls_pool[y_pool == 1]
        )) if np.any(y_pool == 1) else float("nan")

        aucs = [entry["auc"] for entry in per_seed]
        self.report_ = {
            "n": int(X.shape[0]),
            "n_pos": int((y == 1).sum()),
            "n_neg": int((y == 0).sum()),
            "base": self.base,
            "calibrator": self.calibrator,
            "target_specificity": self.target_specificity,
            "alpha": self.alpha,
            "n_seeds": self.n_seeds,
            "n_splits": self.n_splits,
            "select_k": self.select_k,
            "auc_mean": float(np.mean(aucs)),
            "auc_std": float(np.std(aucs)),
            "per_seed_auc": per_seed,
            "pooled_oof": {
                "auc": float(roc_auc_score(y_pool, p_pool)),
                "brier": brier_score(y_pool, p_pool),
                "ece": expected_calibration_error(y_pool, p_pool),
                "mce": max_calibration_error(y_pool, p_pool),
                "calibration_slope": slope,
                "calibration_intercept": intercept,
                "reliability_table": reliability_table(y_pool, p_pool),
                "specificity_at_threshold": specificity,
                "sensitivity_at_threshold": sensitivity,
                "conformal_coverage": coverage,
                "conformal_ambiguous_rate": ambiguous,
                "ood_rate": float(np.mean(ood_pool)),
                "mean_confidence": float(np.mean(conf_pool)),
                "per_specificity_table": _per_specificity_table(y_pool, p_pool),
                "prevalence_note": (
                    "The operating point is set on this cohort's own "
                    "prevalence. A screening population has a prevalence "
                    "around 0.4%, so the threshold has to be re-derived "
                    "there; the sensitivity-at-specificity table is the "
                    "transferable part."
                ),
            },
            "weighted": weighted_block,
            "confidence_gate": gate,
            "confidence_gate_strict": {
                "passed": strict_gate["passed"],
                "reason": strict_gate["reason"],
                "note": "the exact rule, reported for comparison",
            },
            "feature_ranking": [
                {"feature": name, "mutual_information_bits": score}
                for name, score in mutual_information_ranking(
                    apply_medians(X, fit_medians(X)), y, self.feature_names,
                    random_state=self.seed,
                )
            ],
            "operating_threshold": self.threshold_,
            "conformal_q": self.conformal_q_,
        }
        return self

    def _fit_final(self, X: np.ndarray, y: np.ndarray, w=None):
        """Fit the deployable artefacts on all the data."""
        feature_names = self.feature_names
        if self.select_k is not None and self.select_k < X.shape[1]:
            preprocessor = Preprocessor.fit(X, feature_names)
            selected, _ = select_features(
                preprocessor.transform(X), y, feature_names,
                k=self.select_k, method=self.select_method,
                random_state=self.seed,
            )
            keep = [index for index, name in enumerate(feature_names)
                    if name in set(selected)]
            X = X[:, keep]
            feature_names = [feature_names[index] for index in keep]
            self.feature_names = feature_names

        preprocessor = Preprocessor.fit(X, feature_names)
        X_t = preprocessor.transform(X)
        model = _make_base_model(self.base, self.seed).fit(
            X_t, y, sample_weight=w)
        margins = _decision_function(model, X_t)

        inner = _stratified_splits(X, y, self.n_splits, self.seed + 104729)
        inner_margins = np.zeros(len(y), dtype=float)
        for inner_tr, inner_te in inner:
            inner_pre = Preprocessor.fit(X[inner_tr], feature_names)
            inner_model = _make_base_model(self.base, self.seed).fit(
                inner_pre.transform(X[inner_tr]), y[inner_tr],
                sample_weight=(None if w is None else w[inner_tr]),
            )
            inner_margins[inner_te] = _decision_function(
                inner_model, inner_pre.transform(X[inner_te])
            )

        calibrator = MarginCalibrator(self.calibrator).fit(inner_margins, y)
        p_inner = calibrator.predict_proba(inner_margins)
        threshold = threshold_at_specification(
            y, p_inner, self.target_specificity
        )
        calls_inner = (p_inner >= threshold).astype(int)
        confidence_model = ConfidenceModel(self.calibrator).fit(
            p_inner, calls_inner
        )
        conformal_q = conformal_quantile(p_inner, y, self.alpha)
        ood = OODDetector(self.ood_quantile).fit(preprocessor.base(X))
        return (preprocessor, model, calibrator, confidence_model, ood,
                threshold, conformal_q)

    def predict(self, X: np.ndarray) -> list[dict]:
        """Score samples, returning the full record for each."""
        if self.model_ is None:
            raise RuntimeError("model is not fitted")
        X = np.asarray(X, dtype=float)
        X_t = self.preprocessor_.transform(X)
        margins = _decision_function(self.model_, X_t)
        p = self.calibrator_.predict_proba(margins)
        calls = (p >= self.threshold_).astype(int)
        confidence = self.confidence_.predict_confidence(p, calls)
        ood = self.ood_.is_ood(self.preprocessor_.base(X))
        sets = [conformal_set(float(value), self.conformal_q_) for value in p]

        records: list[dict] = []
        for index in range(len(p)):
            reasons: list[str] = []
            if ood[index]:
                reasons.append("out_of_distribution")
            if len(set(sets[index])) > 1:
                reasons.append("ambiguous_conformal_set")
            if confidence[index] < 0.60:
                reasons.append("low_confidence")
            records.append({
                "p_cancer": float(p[index]),
                "call": "cancer" if calls[index] else "no_cancer",
                "confidence": float(round(confidence[index] * 100.0, 2)),
                "review_required": bool(reasons),
                "review_reasons": reasons,
                "conformal_set": list(sets[index]),
                "out_of_distribution": bool(ood[index]),
            })
        return records


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------

def _decision_function(model, X: np.ndarray) -> np.ndarray:
    """The decision margin, with a fallback for models without one."""
    if hasattr(model, "decision_function"):
        return np.asarray(model.decision_function(X), dtype=float).ravel()
    return np.asarray(model.predict_proba(X))[:, 1].astype(float)


def _per_specificity_table(y_true: np.ndarray,
                           y_score: np.ndarray) -> list[dict]:
    """Sensitivity at a fixed list of specificities.

    Reuses the repository's own ``src/fragmentomics/decision_curve.py`` so
    the triage layer's operating table is produced by the same routine
    the rest of the benchmark uses.

    This table, unlike a net-benefit curve, does not depend on the
    cohort's prevalence, so it is the part of the operating-point
    analysis that transfers to a screening population.
    """
    try:
        try:
            from ..fragmentomics.decision_curve import per_specificity_table
        except (ImportError, ValueError):
            from fragmentomics.decision_curve import per_specificity_table
    except (ImportError, ValueError):
        return []
    return per_specificity_table(
        np.asarray(y_true, dtype=int), np.asarray(y_score, dtype=float)
    )


def _stratified_splits(X: np.ndarray, y: np.ndarray, n_splits: int,
                       seed: int):
    from sklearn.model_selection import StratifiedKFold
    counts = np.bincount(np.asarray(y, dtype=int))
    smallest = int(counts[counts > 0].min()) if counts.size else 0
    if smallest < 2:
        raise ValueError(
            "stratified cross-validation needs at least two samples of "
            f"every class; the rarest class here has {smallest}"
        )
    n_splits = max(2, min(n_splits, smallest))
    return list(
        StratifiedKFold(n_splits=n_splits, shuffle=True,
                        random_state=seed).split(X, y)
    )
