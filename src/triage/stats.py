"""Calibration and discrimination metrics for the triage layer.

Self-contained on numpy / scipy / scikit-learn, for the same reason
``src/fragmentomics/decision_curve.py`` is: the triage layer's CLI has to
run in an environment where the heavier framework modules may not import.

Why the calibration metrics are here and not borrowed
------------------------------------------------------
``validation/calibration.py`` exists and has the right metrics, but it
imports ``validation_framework``, which is not in the tree, so it cannot
be imported at all. Rather than depend on a module that raises on import,
the triage layer carries the handful of metrics it needs. The formulas are
the standard ones (Brier 1950; Naeini et al. 2015 for ECE; Niculescu-Mizil
& Caruana 2005 for the slope and intercept).

The confidence gate
-------------------
:func:`confidence_accuracy_gate` is the one function here that is not a
standard metric, and it is the reason this module exists.

A confidence score is a claim: "this call is right, with this much
probability". The only way to check the claim is to bin the cases by
their reported confidence and measure the empirical accuracy inside each
bin. If a case scored 80% is right 80% of the time, the score is a
number worth showing a clinician. If a case scored 80% is right 55% of
the time, the score is decoration and the pipeline should refuse to
report it.

The gate returns a pass/fail with the evidence attached, because a gate
that only says "pass" is not auditable.
"""
from __future__ import annotations

import os
import sys
from typing import Optional

import numpy as np

__all__ = [
    "brier_score",
    "design_based_proportion_ci",
    "weighted_brier_score",
    "weighted_expected_calibration_error",
    "expected_calibration_error",
    "max_calibration_error",
    "calibration_slope_intercept",
    "reliability_table",
    "confidence_accuracy_gate",
    "delong_paired",
]


def _logit(p: np.ndarray, eps: float = 1e-6) -> np.ndarray:
    p = np.clip(np.asarray(p, dtype=float), eps, 1.0 - eps)
    return np.log(p / (1.0 - p))


def brier_score(y_true: np.ndarray, y_prob: np.ndarray) -> float:
    """Mean squared error of the predicted probability."""
    y_true = np.asarray(y_true, dtype=float)
    y_prob = np.asarray(y_prob, dtype=float)
    return float(np.mean((y_prob - y_true) ** 2))


def weighted_brier_score(y_true: np.ndarray,
                          y_prob: np.ndarray,
                          sample_weight: np.ndarray) -> float:
    """The Brier score of a weighted sample.

    A complex survey is not a simple random sample: some groups are
    over-sampled and carry more weight, so the score has to be weighted
    or it answers a question about the sample rather than about the
    population.
    """
    y_true = np.asarray(y_true, dtype=float)
    y_prob = np.asarray(y_prob, dtype=float)
    w = np.asarray(sample_weight, dtype=float)
    total = w.sum()
    if total <= 0:
        return float("nan")
    return float(np.sum(w * (y_prob - y_true) ** 2) / total)


def weighted_expected_calibration_error(y_true: np.ndarray,
                                         y_prob: np.ndarray,
                                         sample_weight: np.ndarray,
                                         n_bins: int = 10) -> float:
    """The expected calibration error of a weighted sample."""
    y_true = np.asarray(y_true, dtype=float)
    y_prob = np.asarray(y_prob, dtype=float)
    w = np.asarray(sample_weight, dtype=float)
    total = w.sum()
    if total <= 0:
        return float("nan")
    edges = np.linspace(0.0, 1.0, n_bins + 1)
    error = 0.0
    for index in range(n_bins):
        low, high = edges[index], edges[index + 1]
        if index == n_bins - 1:
            mask = (y_prob >= low) & (y_prob <= high)
        else:
            mask = (y_prob >= low) & (y_prob < high)
        weight = w[mask].sum()
        if weight <= 0:
            continue
        gap = abs(float((y_prob[mask] * w[mask]).sum() / weight)
                  - float((y_true[mask] * w[mask]).sum() / weight))
        error += (weight / total) * gap
    return float(error)


def reliability_table(y_true: np.ndarray,
                      y_prob: np.ndarray,
                      n_bins: int = 10) -> list[dict]:
    """Binned predicted-vs-observed table.

    Bins are equal-width on the probability scale. A perfectly calibrated
    model has ``observed_frequency`` equal to ``mean_predicted`` in every
    bin that holds samples.
    """
    y_true = np.asarray(y_true, dtype=float)
    y_prob = np.asarray(y_prob, dtype=float)
    edges = np.linspace(0.0, 1.0, n_bins + 1)
    table: list[dict] = []
    for index in range(n_bins):
        low, high = edges[index], edges[index + 1]
        if index == n_bins - 1:
            mask = (y_prob >= low) & (y_prob <= high)
        else:
            mask = (y_prob >= low) & (y_prob < high)
        n = int(mask.sum())
        table.append({
            "bin_lower": float(low),
            "bin_upper": float(high),
            "n": n,
            "mean_predicted": float(y_prob[mask].mean()) if n else None,
            "observed_frequency": float(y_true[mask].mean()) if n else None,
        })
    return table


def expected_calibration_error(y_true: np.ndarray,
                               y_prob: np.ndarray,
                               n_bins: int = 10) -> float:
    """The sample-weighted mean gap between predicted and observed rate."""
    table = reliability_table(y_true, y_prob, n_bins=n_bins)
    total = sum(row["n"] for row in table)
    if total == 0:
        return 0.0
    error = 0.0
    for row in table:
        if not row["n"]:
            continue
        gap = abs(row["mean_predicted"] - row["observed_frequency"])
        error += (row["n"] / total) * gap
    return float(error)


def max_calibration_error(y_true: np.ndarray,
                           y_prob: np.ndarray,
                           n_bins: int = 10) -> float:
    """The largest per-bin gap between predicted and observed rate."""
    table = reliability_table(y_true, y_prob, n_bins=n_bins)
    gaps = [
        abs(row["mean_predicted"] - row["observed_frequency"])
        for row in table if row["n"]
    ]
    return float(max(gaps)) if gaps else 0.0


def calibration_slope_intercept(y_true: np.ndarray,
                                y_prob: np.ndarray) -> tuple[float, float]:
    """Slope and intercept of the logistic recalibration of ``y_prob``.

    The standard fit is ``y ~ logistic(a * logit(p) + b)``. A well
    calibrated model gives ``a = 1`` and ``b = 0``. ``a < 1`` means the
    predictions are too extreme (over-confident); ``a > 1`` means they are
    too timid.
    """
    from sklearn.linear_model import LogisticRegression

    y_true = np.asarray(y_true, dtype=float)
    if len(set(y_true.tolist())) < 2:
        return (float("nan"), float("nan"))
    x = _logit(y_prob).reshape(-1, 1)
    # A very large C is effectively no regularisation: the recalibration
    # slope and intercept are the quantities of interest, and a penalty
    # would bias both towards zero.
    model = LogisticRegression(C=1e6, max_iter=1000)
    model.fit(x, y_true.astype(int))
    return float(model.coef_[0][0]), float(model.intercept_[0])


def confidence_accuracy_gate(y_true: np.ndarray,
                             calls: np.ndarray,
                             confidence: np.ndarray,
                             n_bins: int = 5,
                             tolerance: float = 0.15,
                             z: float = 2.0,
                             strict: bool = False,
                             ) -> dict:
    """Check that a reported confidence tracks the observed accuracy.

    The cases are binned by reported confidence into equal-count bins.
    Inside each bin the empirical accuracy is compared with the mean
    reported confidence.

    A bin fails when the gap between the two is **both** larger than
    ``tolerance`` **and** larger than ``z`` standard errors of the
    empirical accuracy. The second condition is what makes the gate a
    statement about the model rather than about the cohort size: the
    empirical accuracy of a bin of twenty cases has a standard error
    around 0.1, so an exact "within 0.15" rule fires on binomial noise
    and a gate that cries wolf gets deleted. A gap that is two standard
    errors wide is a discrepancy the data can distinguish from zero.

    The monotonicity check is the same shape: a drop in empirical accuracy
    from one bin to the next is a violation only when it exceeds two
    standard errors of the difference. The requirement is non-decreasing
    rather than strictly increasing, because with ninety-nine samples the
    top bin's empirical accuracy is a step function of the sample count.

    ``strict=True`` restores the exact rule (every bin within
    ``tolerance``, accuracy non-decreasing) for a reader who wants it.

    Returns a dict with ``passed``, the per-bin evidence, and the reason.
    """
    y_true = np.asarray(y_true, dtype=int)
    calls = np.asarray(calls, dtype=int)
    confidence = np.asarray(confidence, dtype=float)
    n = len(y_true)
    if n == 0:
        return {
            "passed": False,
            "reason": "no cases",
            "bins": [],
            "tolerance": tolerance,
            "z": z,
            "strict": strict,
        }
    correct = (calls == y_true).astype(float)

    order = np.argsort(confidence, kind="mergesort")
    chunks = np.array_split(order, min(n_bins, n))
    bins: list[dict] = []
    for chunk in chunks:
        if len(chunk) == 0:
            continue
        empirical = float(correct[chunk].mean())
        reported = float(confidence[chunk].mean())
        count = int(len(chunk))
        standard_error = float(
            np.sqrt(max(empirical * (1.0 - empirical), 0.0) / count)
        )
        gap = reported - empirical
        bins.append({
            "n": count,
            "confidence_min": float(confidence[chunk].min()),
            "confidence_max": float(confidence[chunk].max()),
            "mean_reported_confidence": reported,
            "empirical_accuracy": empirical,
            "gap": gap,
            "standard_error": standard_error,
            "gap_in_standard_errors": (
                float(abs(gap) / standard_error) if standard_error > 0 else
                (0.0 if abs(gap) < 1e-12 else float("inf"))
            ),
            "within_tolerance": bool(abs(gap) <= tolerance),
        })

    if not bins:
        return {
            "passed": False,
            "reason": "no cases",
            "bins": [],
            "tolerance": tolerance,
            "z": z,
            "strict": strict,
        }

    def _bin_fails(entry: dict) -> bool:
        if strict:
            return not entry["within_tolerance"]
        return (not entry["within_tolerance"]
                and entry["gap_in_standard_errors"] > z)

    out_of_tolerance = [entry for entry in bins if _bin_fails(entry)]

    accuracies = [entry["empirical_accuracy"] for entry in bins]
    monotone_violations: list[dict] = []
    for index in range(len(accuracies) - 1):
        drop = accuracies[index] - accuracies[index + 1]
        if drop <= 0:
            continue
        left, right = bins[index], bins[index + 1]
        pooled = (left["empirical_accuracy"] * left["n"]
                  + right["empirical_accuracy"] * right["n"]) / (
                      left["n"] + right["n"])
        difference_se = float(np.sqrt(
            max(pooled * (1.0 - pooled), 0.0)
            * (1.0 / left["n"] + 1.0 / right["n"])
        ))
        if strict or drop > z * difference_se:
            monotone_violations.append({
                "from_bin": index,
                "to_bin": index + 1,
                "drop": float(drop),
                "difference_standard_error": difference_se,
            })

    passed = (not out_of_tolerance) and (not monotone_violations)
    if out_of_tolerance:
        reason = (
            f"{len(out_of_tolerance)} of {len(bins)} confidence bins are more "
            f"than {tolerance:.2f} from their observed accuracy by more than "
            f"{z:g} standard errors"
        )
    elif monotone_violations:
        reason = (
            "empirical accuracy drops across confidence bins (the strict "
            "rule requires it never to)"
            if strict else
            "empirical accuracy drops across confidence bins by more than "
            f"{z:g} standard errors"
        )
    else:
        reason = "reported confidence tracks observed accuracy within tolerance"

    # A single number for the confidence's own calibration: the
    # sample-weighted mean gap between the reported confidence and the
    # observed accuracy, in the same units as the expected calibration
    # error of the probability.
    total = sum(entry["n"] for entry in bins)
    confidence_ece = sum(
        (entry["n"] / total)
        * abs(entry["mean_reported_confidence"] - entry["empirical_accuracy"])
        for entry in bins
    ) if total else 0.0

    return {
        "passed": bool(passed),
        "reason": reason,
        "bins": bins,
        "tolerance": tolerance,
        "z": z,
        "strict": strict,
        "n_cases": n,
        "overall_accuracy": float(correct.mean()),
        "mean_reported_confidence": float(confidence.mean()),
        "overall_gap": float(confidence.mean() - correct.mean()),
        "confidence_ece": float(confidence_ece),
        "monotone_violations": monotone_violations,
    }


def delong_paired(y_true: np.ndarray,
                  score_a: np.ndarray,
                  score_b: np.ndarray) -> dict:
    """Paired DeLong test between two scores on the same cases.

    Uses the repository's own ``validation/delong_test.py`` so the triage
    layer's comparisons are made with the same routine the rest of the
    benchmark uses. Returns ``{}`` with a ``"available": False`` marker
    when that module cannot be imported, rather than failing the run.
    """
    root = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
    if root not in sys.path:
        sys.path.insert(0, root)
    try:
        from validation.delong_test import delong_test
    except Exception:  # pragma: no cover - import guard
        return {
            "available": False,
            "note": "validation.delong_test could not be imported",
        }
    result = delong_test(
        np.asarray(y_true, dtype=int),
        np.asarray(score_a, dtype=float),
        np.asarray(score_b, dtype=float),
    )
    payload = dict(result) if isinstance(result, dict) else {"result": result}
    payload["available"] = True
    return payload


def design_based_proportion_ci(y_true: np.ndarray,
                                strata: np.ndarray,
                                psu: np.ndarray,
                                sample_weight: np.ndarray,
                                alpha: float = 0.05,
                                ) -> dict:
    """A design-based interval for a weighted proportion.

    A weighted proportion is a ratio estimator, so its variance under a
    clustered design can be estimated by the **stratified cluster
    jackknife**: within each stratum, the PSU totals of the linearised
    variable are jackknifed, and the stratum contributions are combined
    with the squared stratum weights.

    This is the Rao-Wu-Yue collapsed-PSU method, and it is the right
    estimator for the quantity the triage gate's decisions rest on: the
    cancer rate in the discharged group (the rule-out) and in the
    confirmed group (the positive predictive value).

    The **AUC is deliberately not given a design-based interval here.**
    An AUC is a U-statistic, not a ratio of sums, so its survey
    linearisation is a different piece of work; an interval produced by
    treating it as a ratio would be wrong, and a wrong interval is worse
    than an interval whose method is stated. The strata and the primary
    sampling unit are carried in the cohort file, so the inputs for that
    work are in place.

    Returns the point estimate, the standard error, the interval, and
    the strata and PSU counts it was computed on.
    """
    y_true = np.asarray(y_true, dtype=float).ravel()
    weights = np.asarray(sample_weight, dtype=float).ravel()
    strata = np.asarray(strata)
    psu = np.asarray(psu)
    if not (len(y_true) == len(weights) == len(strata) == len(psu)):
        raise ValueError("y_true, strata, psu and sample_weight must align")
    if weights.sum() <= 0:
        raise ValueError("the weights sum to zero")

    units = {(stratum, unit) for stratum, unit in zip(strata, psu)}
    if len(units) < 2:
        raise ValueError(
            "a design-based interval needs at least two sampling units; "
            f"this group has {len(units)}")

    total_weight = float(weights.sum())
    theta = float((weights * y_true).sum() / total_weight)
    # The linearised variable of a ratio estimator: the weighted sum of
    # it is zero at the point estimate, and the design variance of that
    # sum, divided by the squared total weight, is the variance of the
    # estimate itself.
    z = (y_true - theta) / total_weight

    total_variance = 0.0
    used_strata = 0
    for stratum in np.unique(strata):
        members = np.unique(psu[strata == stratum])
        count = len(members)
        if count < 2:
            # A stratum with one PSU contributes no within-stratum
            # variance; it is counted, not silently dropped.
            continue
        used_strata += 1
        scale = count / (count - 1)
        replicate_totals = []
        for member in members:
            # This stratum's other PSUs only: a stratum's jackknife
            # replicates are about that stratum's contribution.
            keep = (strata == stratum) & (psu != member)
            replicate_totals.append(
                float((weights[keep] * z[keep]).sum() * scale))
        replicate_totals = np.asarray(replicate_totals)
        centre = replicate_totals.mean()
        stratum_variance = ((count - 1) / count) * float(
            np.sum((replicate_totals - centre) ** 2))
        # The stratum's contribution to the linearised total. The strata
        # are independent, so their variances add; there is no weight
        # share here, because a ratio estimator's variance comes from
        # the total's variance, not from a weighted average of separate
        # stratum estimates.
        total_variance += stratum_variance

    standard_error = float(np.sqrt(total_variance))
    z_value = 1.959963984540054 if abs(alpha - 0.05) < 1e-9 else None
    return {
        "proportion": theta,
        "standard_error": standard_error,
        "ci_low": (theta - z_value * standard_error
                   if z_value is not None else None),
        "ci_high": (theta + z_value * standard_error
                    if z_value is not None else None),
        "n_strata_used": used_strata,
        "n_strata_total": int(len(np.unique(strata))),
        "n_psu": int(len({
            (stratum, unit) for stratum, unit in zip(strata, psu)
        })),
        "method": ("stratified cluster jackknife (Rao-Wu-Yue collapsed PSU) "
                   "on the linearised weighted proportion"),
    }
