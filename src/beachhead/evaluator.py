"""The standard evaluator for the beachhead's arms.

Why this exists
---------------
The beachhead compares several arms -- LI-RADS + AFP/GALAD, cfDNA
single-sample, cfDNA longitudinal delta, and the combined models -- and
every one of them has to be scored the same way, on the same folds,
with the same metrics. Otherwise a difference between arms is a
difference between the scoring procedures.

The beachhead also has two properties that a generic AUC script does not
handle, and both of them are ways to fool yourself:

**PPV and NPV depend on the prevalence.** The same scores give a PPV of
0.12 in a general cirrhosis population and a PPV of 0.53 in an
LR-3-enriched one (`docs/beachhead/COMPETITOR_MATRIX.md` §1). A PPV
quoted without the prevalence it was computed at is not a number, so
every operating point here carries the prevalence it was computed at, and
the prevalence is an INPUT, never an assumption buried in the code.

**A threshold chosen on the test data is a fitted parameter.** The
thresholds here are read from the training folds and then applied to the
held-out folds. A caller that wants a threshold chosen on the data it
then evaluates has to do that itself, deliberately, and this module
does not provide a way to do it by accident.

What it reports
---------------
Per arm: the AUC with a DeLong CI, sensitivity at fixed specificities,
PPV/NPV at the stated prevalence, calibration (slope, intercept,
Brier, ECE), the decision curve's net benefit over a threshold range,
and per-subgroup AUCs with CIs.

Evidence labelling
------------------
Every result carries ``evidence``: ``measured`` for a result computed on
real specimens, ``simulation`` for one computed on a diluted or
spiked mixture. A dilution curve's numbers are simulations, and the
label travels with them so that a figure or a sentence cannot quote a
simulation as a measurement.
"""
from __future__ import annotations

import sys
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

EVIDENCE_MEASURED = "measured"
EVIDENCE_SIMULATION = "simulation"


@dataclass
class OperatingPoint:
    """One threshold, at one stated prevalence."""

    threshold: float
    prevalence: float
    sensitivity: float
    specificity: float
    ppv: float
    npv: float
    n_pos: int
    n_neg: int


@dataclass
class ArmResult:
    """Everything the evaluator reports about one arm."""

    name: str
    evidence: str
    n_pos: int
    n_neg: int
    auc: float
    auc_ci95: Tuple[float, float]
    sensitivity_at_specificity: Dict[str, float]
    operating_points: List[OperatingPoint]
    calibration: Dict[str, float]
    decision_curve: Dict[str, float]
    subgroups: Dict[str, Dict[str, float]] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, object]:
        out = asdict(self)
        out["auc_ci95"] = list(self.auc_ci95)
        out["operating_points"] = [asdict(p) for p in self.operating_points]
        return out


def _auc(y: np.ndarray, scores: np.ndarray) -> float:
    from sklearn.metrics import roc_auc_score

    return float(roc_auc_score(y, scores))


def _delong_auc_ci(y: np.ndarray, scores: np.ndarray,
                   alpha: float = 0.05) -> Tuple[float, float]:
    """The AUC's CI, from the repository's DeLong implementation.

    The variance of a single AUC is the same quantity DeLong's test
    computes for one of its two arms, so the test is run with the arm
    compared against itself.
    """
    from validation.delong_test import delong_test

    result = delong_test(y, scores, scores, alpha=alpha)
    auc = float(result["auc_a"])
    se = float(np.sqrt(max(result["var_a"], 0.0)))
    from scipy.stats import norm

    z = float(norm.ppf(1.0 - alpha / 2.0))
    return auc, (auc - z * se, auc + z * se)


def _sensitivity_at_specificity(y: np.ndarray, scores: np.ndarray,
                                specificities: Sequence[float]
                                ) -> Dict[str, float]:
    """The sensitivity each stated specificity buys."""
    from sklearn.metrics import roc_curve

    fpr, tpr, _ = roc_curve(y, scores)
    out: Dict[str, float] = {}
    for spec in specificities:
        # The ROC's first axis is the FALSE POSITIVE RATE, so the
        # condition "specificity at least s" is fpr <= 1 - s. Filtering
        # on fpr <= s instead selects a point whose specificity is far
        # below the target -- the ROC reaches tpr = 1 while fpr is still
        # 0.72, so the wrong filter returns 1.0 for every target.
        ok = np.where(fpr <= (1.0 - spec) + 1e-12)[0]
        out[f"{spec:g}"] = float(tpr[ok[-1]]) if len(ok) else 0.0
    return out


def _operating_points(y: np.ndarray, scores: np.ndarray,
                       thresholds: Sequence[float], prevalence: float
                       ) -> List[OperatingPoint]:
    """PPV and NPV at each threshold, at the stated prevalence.

    The prevalence is used to re-weight the two classes, because the
    cohort's own class balance is a property of the cohort and not of
    the population the product will run in.
    """
    from sklearn.metrics import roc_curve

    fpr, tpr, thr = roc_curve(y, scores)
    pos = int((y == 1).sum())
    neg = int((y == 0).sum())
    out: List[OperatingPoint] = []
    for threshold in thresholds:
        # Interpolate the ROC at this threshold.
        sens = float(np.interp(-threshold, -thr, tpr))
        spec = float(np.interp(-threshold, -thr, 1.0 - fpr))
        # A threshold above every score predicts nothing: sens = 0 and
        # spec = 1, so both denominators collapse. The PPV and the NPV are
        # then UNDEFINED rather than zero -- "no positives predicted" is
        # not "a positive prediction that is always wrong" -- and the
        # division is guarded instead of raising.
        ppv_den = sens * prevalence + (1 - spec) * (1 - prevalence)
        npv_den = spec * (1 - prevalence) + (1 - sens) * prevalence
        ppv = (sens * prevalence / ppv_den) if ppv_den > 0 else float("nan")
        npv = (spec * (1 - prevalence) / npv_den) if npv_den > 0 \
            else float("nan")
        out.append(OperatingPoint(
            threshold=float(threshold), prevalence=float(prevalence),
            sensitivity=sens, specificity=spec, ppv=float(ppv),
            npv=float(npv), n_pos=pos, n_neg=neg))
    return out


def _calibration(y: np.ndarray, scores: np.ndarray,
                 n_bins: int = 10) -> Dict[str, float]:
    """Calibration slope, intercept, Brier and ECE.

    Implemented here rather than taken from ``validation/calibration.py``
    because that module cannot be imported: it depends on
    ``validation_framework``, which is not in the repository (the same
    missing module that makes ``run_bioinfo_validation.py`` and four
    other validation modules unimportable). The definitions are the
    standard ones -- the slope and intercept of a logistic regression
    of the outcome on the logit of the predicted probability, the mean
    squared error, and the expected calibration error over equal-width
    probability bins.
    """
    from sklearn.linear_model import LogisticRegression

    p = np.clip(np.asarray(scores, dtype=float), 1e-6, 1 - 1e-6)
    logit = np.log(p / (1 - p))
    if len(np.unique(y)) < 2:
        return {"slope": float("nan"), "intercept": float("nan"),
                "brier": float("nan"), "ece": float("nan")}
    try:
        model = LogisticRegression(C=1e6, max_iter=2000)
        model.fit(logit.reshape(-1, 1), y)
        slope = float(model.coef_[0][0])
        intercept = float(model.intercept_[0])
    except Exception:
        slope = float("nan")
        intercept = float("nan")
    brier = float(np.mean((p - y) ** 2))
    edges = np.linspace(0.0, 1.0, n_bins + 1)
    ece = 0.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        mask = (p > lo) & (p <= hi) if lo > 0 else (p >= lo) & (p <= hi)
        if not mask.any():
            continue
        ece += mask.mean() * abs(y[mask].mean() - p[mask].mean())
    return {"slope": slope, "intercept": intercept, "brier": brier,
            "ece": float(ece)}


def _decision_curve(y: np.ndarray, scores: np.ndarray,
                     thresholds: Sequence[float],
                     prevalence: float) -> Dict[str, float]:
    """The net benefit at each threshold, against "treat everyone".

    NB(t) = TP(t)/N - FP(t)/N * (1 - prevalence)/(1 - t)

    Implemented here for the same reason as the calibration: the
    repository's ``validation/decision_curve.py`` cannot be imported
    (it depends on the missing ``validation_framework``). The prevalence
    is the one the caller states, because the net benefit of a triage
    rule is a function of the population it runs in.
    """
    n = len(y)
    out: Dict[str, float] = {}
    for threshold in thresholds:
        if threshold >= 1.0:
            out[f"{threshold:g}"] = 0.0
            continue
        positives = scores[y == 1] >= threshold
        negatives = scores[y == 0] >= threshold
        tp = float(positives.sum()) / n
        fp = float(negatives.sum()) / n
        weight = (1.0 - prevalence) / (1.0 - threshold)
        out[f"{threshold:g}"] = tp - fp * weight
    return out


def _subgroup_aucs(y: np.ndarray, scores: np.ndarray,
                   subgroups: Dict[str, np.ndarray]) -> Dict[str, Dict[str, float]]:
    """The AUC within each subgroup, with its CI."""
    out: Dict[str, Dict[str, float]] = {}
    for name, mask in subgroups.items():
        mask = np.asarray(mask, dtype=bool)
        if mask.sum() == 0:
            continue
        y_sub = y[mask]
        if len(np.unique(y_sub)) < 2:
            out[name] = {"auc": float("nan"), "n": int(mask.sum()),
                          "note": "one class only"}
            continue
        auc, (lo, hi) = _delong_auc_ci(y_sub, scores[mask])
        out[name] = {"auc": auc, "ci95_low": lo, "ci95_high": hi,
                     "n": int(mask.sum()),
                     "n_pos": int((y_sub == 1).sum())}
    return out


def evaluate_arm(name: str, y: np.ndarray, scores: np.ndarray, *,
                 prevalence: float,
                 thresholds: Sequence[float] = (0.1, 0.2, 0.3, 0.5, 0.7, 0.8),
                 specificities: Sequence[float] = (0.90, 0.95, 0.99),
                 subgroups: Optional[Dict[str, np.ndarray]] = None,
                 evidence: str = EVIDENCE_MEASURED) -> ArmResult:
    """Evaluate one arm.

    ``prevalence`` is the population the PPV and NPV are stated for, and
    it is required: a PPV without one is not a number. ``thresholds`` are
    the operating points to report, and the caller must have chosen them
    on training data.

    ``evidence`` is ``measured`` unless the scores came from a diluted
    or spiked mixture, in which case it must be ``simulation``.
    """
    y = np.asarray(y).ravel()
    scores = np.asarray(scores, dtype=float).ravel()
    if len(y) != len(scores):
        raise ValueError(f"length mismatch: {len(y)} labels, "
                         f"{len(scores)} scores")
    if len(np.unique(y)) < 2:
        raise ValueError("an arm needs both classes to be evaluated")
    if evidence not in (EVIDENCE_MEASURED, EVIDENCE_SIMULATION):
        raise ValueError(f"unknown evidence label: {evidence!r}")

    auc, (lo, hi) = _delong_auc_ci(y, scores)
    return ArmResult(
        name=name,
        evidence=evidence,
        n_pos=int((y == 1).sum()),
        n_neg=int((y == 0).sum()),
        auc=auc,
        auc_ci95=(lo, hi),
        sensitivity_at_specificity=_sensitivity_at_specificity(
            y, scores, specificities),
        operating_points=_operating_points(y, scores, thresholds, prevalence),
        calibration=_calibration(y, scores),
        decision_curve=_decision_curve(y, scores, thresholds,
                                         prevalence),
        subgroups=_subgroup_aucs(y, scores, subgroups or {}),
    )


def json_safe(obj):
    """The object with every non-finite float replaced by None.

    ``NaN`` is not valid JSON -- ``json.dump`` writes it by default and
    ``jq`` refuses to read it -- so an undefined quantity is written as
    ``null`` instead. The alternative, a number that means "undefined" but
    parses, is worse: it would be read as a measurement.
    """
    import math

    if isinstance(obj, dict):
        return {k: json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [json_safe(v) for v in obj]
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, (np.floating,)):
        value = float(obj)
        return value if math.isfinite(value) else None
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    return obj


def compare_arms(y: np.ndarray, arm_scores: Dict[str, np.ndarray], *,
                  prevalence: float,
                  thresholds: Sequence[float] = (0.1, 0.2, 0.3, 0.5, 0.7, 0.8),
                  specificities: Sequence[float] = (0.90, 0.95, 0.99),
                  subgroups: Optional[Dict[str, np.ndarray]] = None,
                  evidence: str = EVIDENCE_MEASURED,
                  baseline: Optional[str] = None) -> Dict[str, object]:
    """Evaluate several arms and compare them pairwise, on the same rows.

    The arms are compared with the repository's DeLong test, which is a
    paired comparison on the same samples -- the right test for arms
    scored on one cohort.
    """
    from validation.delong_test import delong_test

    y = np.asarray(y).ravel()
    arms = {name: evaluate_arm(name, y, scores, prevalence=prevalence,
                                thresholds=thresholds,
                                specificities=specificities,
                                subgroups=subgroups, evidence=evidence)
            for name, scores in arm_scores.items()}

    comparisons: Dict[str, object] = {}
    names = list(arm_scores)
    base = baseline or names[0]
    for name in names:
        if name == base:
            continue
        result = delong_test(y, arm_scores[base], arm_scores[name])
        comparisons[f"{base} vs {name}"] = {
            "delta_auc": float(result["delta_auc"]),
            "p_value": float(result["p_value"]),
            "ci95_lower": float(result["ci95_lower"]),
            "ci95_upper": float(result["ci95_upper"]),
            "significant": bool(result["significant"]),
        }

    return {
        "prevalence": float(prevalence),
        "evidence": evidence,
        "baseline": base,
        "arms": {name: arm.to_dict() for name, arm in arms.items()},
        "comparisons": comparisons,
    }
