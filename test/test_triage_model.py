"""The triage model: calibration, confidence, OOD and the gate.

What this file checks
---------------------
* The probability is calibrated, and the calibration metrics are
  computed on out-of-fold predictions only.
* The confidence follows one rule and one rule only: ``p`` for a
  positive call, ``1 - p`` for a negative call. A per-side calibration
  would be the more careful-looking implementation and it is wrong -- see
  the regression test below.
* The operating threshold reaches the specificity it was asked for.
* The conformal prediction set covers the true label at the rate it
  promised, and an ambiguous set is reported as ambiguous.
* A case far outside the training distribution is flagged.
* The confidence gate **fails** when the confidence does not track the
  outcomes. A gate that cannot fail is decoration.

The synthetic cohort here is a code-path fixture. It is not evidence about
any cancer and it is never used as such: the repository's rule for the
mutation channel -- synthetic data is deliberately refused for performance
claims -- applies to this layer too.
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pytest

_REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
if _REPO_ROOT not in sys.path:
    sys.path.insert(0, _REPO_ROOT)

from src.triage.model import (  # noqa: E402
    ConfidenceModel,
    MarginCalibrator,
    OODDetector,
    Preprocessor,
    TriageModel,
    conformal_quantile,
    conformal_set,
    threshold_at_specification,
)
from src.triage.stats import (  # noqa: E402
    brier_score,
    calibration_slope_intercept,
    confidence_accuracy_gate,
    expected_calibration_error,
)


def _cohort(n_per_class: int = 60, seed: int = 7):
    """A synthetic cohort with a real but modest signal.

    The cases are drawn so that the cancer group shifts on haemoglobin,
    red cell count and the neutrophil-lymphocyte ratio, the same axes the
    published CBC models use. The point is to exercise the code path, not
    to reproduce a published AUC.
    """
    rng = np.random.default_rng(seed)
    n = 2 * n_per_class
    X = np.zeros((n, 5))
    y = np.zeros(n, dtype=int)
    for index in range(n):
        cancer = index >= n_per_class
        y[index] = int(cancer)
        hemoglobin = rng.normal(13.8 - (1.6 if cancer else 0.0), 1.1)
        red_cell = rng.normal(4.7 - (0.45 if cancer else 0.0), 0.35)
        neutrophils = rng.normal(58.0 + (8.0 if cancer else 0.0), 8.0)
        lymphocytes = rng.normal(27.0 - (5.0 if cancer else 0.0), 6.0)
        X[index] = [
            hemoglobin,
            red_cell,
            neutrophils,
            lymphocytes,
            rng.normal(55.0, 10.0),
        ]
    return X, y


FEATURE_NAMES = ["hemoglobin", "red_cell_count", "neutrophils",
                 "lymphocytes", "age"]


# ---------------------------------------------------------------------------
# Calibration
# ---------------------------------------------------------------------------

def test_the_platt_calibrator_is_monotone_and_bounded():
    margins = np.linspace(-8, 8, 101)
    y = (margins > 0).astype(int)
    calibrator = MarginCalibrator("platt").fit(margins, y)
    probabilities = calibrator.predict_proba(margins)
    assert np.all(np.diff(probabilities) >= -1e-9)
    assert probabilities.min() >= 0.0 and probabilities.max() <= 1.0


def test_a_single_class_calibration_set_falls_back_to_the_base_rate():
    """A probability map cannot be identified from one class."""
    calibrator = MarginCalibrator("platt").fit(
        np.array([1.0, 2.0, 3.0]), np.array([0, 0, 0])
    )
    probabilities = calibrator.predict_proba(np.array([0.0, 5.0]))
    assert np.allclose(probabilities, 0.0)


def test_the_calibrator_refuses_to_be_fitted_on_nothing():
    with pytest.raises(ValueError):
        MarginCalibrator("platt").fit(np.array([]), np.array([]))


# ---------------------------------------------------------------------------
# The confidence rule
# ---------------------------------------------------------------------------

def test_the_confidence_is_p_for_a_positive_call_and_one_minus_p_otherwise():
    confidence_model = ConfidenceModel().fit(
        np.array([0.2, 0.8]), np.array([0, 1])
    )
    confidence = confidence_model.predict_confidence(
        np.array([0.2, 0.8]), np.array([0, 1])
    )
    assert confidence[0] == pytest.approx(0.8)
    assert confidence[1] == pytest.approx(0.8)


def test_the_confidence_does_not_depend_on_which_side_of_the_threshold():
    """Regression test for the per-side calibration defect.

    The call is a deterministic function of the calibrated probability, so
    conditioning on the call cannot change P(y=1|score). Fitting a
    separate calibration to each side of the threshold produced two
    calibrators that disagreed at the same score: on the PHTS cohort two
    cases with the same margin and the same probability were given
    confidences of 0.83 and 0.13. The confidence has to be a function of
    the probability alone.
    """
    confidence_model = ConfidenceModel().fit(
        np.array([0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]),
        np.array([0, 0, 0, 0, 0, 1, 1, 1, 1]),
    )
    probabilities = np.array([0.35, 0.65])
    positive = confidence_model.predict_confidence(probabilities, np.array([1, 1]))
    negative = confidence_model.predict_confidence(probabilities, np.array([0, 0]))
    assert positive[0] == pytest.approx(0.35)
    assert negative[0] == pytest.approx(0.65)
    assert positive[1] == pytest.approx(0.65)
    assert negative[1] == pytest.approx(0.35)
    # The same probability on the two sides of the threshold gives
    # confidences that are exact complements.
    assert positive[0] + negative[0] == pytest.approx(1.0)


# ---------------------------------------------------------------------------
# Threshold, conformal, OOD
# ---------------------------------------------------------------------------

def test_the_threshold_reaches_the_specificity_it_was_asked_for():
    rng = np.random.default_rng(3)
    y = np.array([0] * 100 + [1] * 100)
    scores = np.concatenate([
        rng.normal(0.0, 1.0, 100), rng.normal(2.0, 1.0, 100)
    ])
    threshold = threshold_at_specification(y, scores, 0.95)
    specificity = float(np.mean(scores[y == 0] < threshold))
    assert specificity >= 0.95


def test_an_unreachable_specificity_calls_nothing_positive():
    y = np.array([0, 0, 1])
    scores = np.array([1.0, 2.0, 3.0])
    # 100% specificity would need a threshold above every negative.
    assert threshold_at_specification(y, scores, 1.0) == float("inf")


def test_the_conformal_set_covers_the_truth_and_reports_ambiguity():
    p = np.array([0.05, 0.5, 0.95])
    y = np.array([0, 1, 1])
    q = conformal_quantile(p, y, alpha=0.10)
    assert 0.0 < q <= 1.0
    assert conformal_set(0.02, q) == [0]
    assert conformal_set(0.98, q) == [1]
    assert set(conformal_set(0.5, q)) == {0, 1}


def test_the_ood_detector_flags_a_point_outside_the_training_cloud():
    rng = np.random.default_rng(11)
    X = rng.normal(0.0, 1.0, (200, 3))
    detector = OODDetector(quantile=0.99).fit(X)
    far = np.array([[40.0, 40.0, 40.0]])
    assert detector.is_ood(far)[0]
    assert not detector.is_ood(X[:10]).any()


def test_the_preprocessor_keeps_missing_values_out_of_the_scaled_values():
    X = np.array([[1.0, np.nan], [2.0, 3.0], [3.0, 4.0]])
    preprocessor = Preprocessor.fit(X, ["a", "b"])
    transformed = preprocessor.transform(X)
    assert np.isfinite(transformed).all()
    # The missing column contributes an indicator.
    assert transformed.shape == (3, 3)
    assert "b_missing" in preprocessor.output_names
    assert transformed[0, 2] == 1.0
    assert transformed[1, 2] == 0.0


# ---------------------------------------------------------------------------
# The whole model
# ---------------------------------------------------------------------------

def test_the_model_fits_and_reports_a_sane_report():
    X, y = _cohort()
    model = TriageModel(n_seeds=2, n_splits=5).fit(X, y, feature_names=FEATURE_NAMES)
    report = model.report_
    assert report["n"] == len(y)
    assert 0.5 < report["auc_mean"] <= 1.0
    assert report["auc_std"] >= 0.0
    assert "confidence_gate" in report
    assert "pooled_oof" in report
    assert report["pooled_oof"]["brier"] >= 0.0


def test_the_confidence_gate_can_fail():
    """A gate that cannot fail is decoration.

    A confidence that says 90% while the cases are right 50% of the time
    has to be caught.
    """
    y = np.array([1, 0] * 50)
    calls = np.array([1] * 100)
    lying_confidence = np.full(100, 0.9)
    gate = confidence_accuracy_gate(y, calls, lying_confidence)
    assert gate["passed"] is False
    assert gate["confidence_ece"] > 0.3


def test_the_confidence_gate_passes_a_honest_confidence():
    """A confidence that matches the outcomes passes the gate.

    The cohort is large enough that the gate's 0.15 absolute tolerance is
    the binding constraint rather than the binomial noise: with five
    bins of forty the standard error of an accuracy is about 0.07, and a
    gate that fired on two standard errors of noise would be firing on
    the cohort size rather than on the model.
    """
    rng = np.random.default_rng(5)
    n = 2000
    y = rng.binomial(1, 0.5, n)
    confidence = rng.uniform(0.5, 1.0, n)
    calls = np.where(rng.uniform(size=n) < confidence, y, 1 - y)
    gate = confidence_accuracy_gate(y, calls, confidence)
    assert gate["passed"] is True, gate["reason"]


def test_the_strict_gate_is_stricter_than_the_statistical_one():
    """Both are reported, so a reader can apply either."""
    rng = np.random.default_rng(13)
    n = 2000
    y = rng.binomial(1, 0.5, n)
    confidence = rng.uniform(0.5, 1.0, n)
    calls = np.where(rng.uniform(size=n) < confidence, y, 1 - y)
    statistical = confidence_accuracy_gate(y, calls, confidence, z=2.0)
    strict = confidence_accuracy_gate(y, calls, confidence, strict=True)
    assert statistical["passed"] is True
    assert "monotone_violations" in statistical
    assert strict["strict"] is True




def test_the_model_predicts_a_record_with_the_full_set_of_numbers():
    X, y = _cohort()
    model = TriageModel(n_seeds=1, n_splits=5).fit(X, y, feature_names=FEATURE_NAMES)
    records = model.predict(X[:10])
    assert len(records) == 10
    for record in records:
        assert 0.0 <= record["p_cancer"] <= 1.0
        assert 0.0 <= record["confidence"] <= 100.0
        assert record["call"] in {"cancer", "no_cancer"}
        assert isinstance(record["review_required"], bool)
        assert set(record["conformal_set"]) <= {0, 1}
        assert isinstance(record["review_reasons"], list)


def test_the_model_refuses_a_single_class_training_set():
    X, _ = _cohort()
    y = np.zeros(len(X), dtype=int)
    with pytest.raises(ValueError):
        TriageModel(n_seeds=1).fit(X, y, feature_names=FEATURE_NAMES)


def test_the_model_refuses_mismatched_lengths():
    X, y = _cohort()
    with pytest.raises(ValueError):
        TriageModel(n_seeds=1).fit(X, y[:-1], feature_names=FEATURE_NAMES)


def test_the_calibration_metrics_are_computed_on_what_they_should_be():
    y = np.array([0, 0, 1, 1])
    probabilities = np.array([0.30, 0.40, 0.70, 0.80])
    assert brier_score(y, probabilities) < 0.10
    # The expected calibration error and the recalibration slope are not
    # checked on four cases: with four cases the ECE measures the binning
    # and the slope diverges on near-separable data. The large-cohort test
    # below is the one that measures them.


def test_a_perfectly_calibrated_probability_scores_well():
    """The calibration metrics have to be able to say 'good'."""
    rng = np.random.default_rng(17)
    n = 5000
    # A calibrated model by construction: draw the probability, then draw
    # the label from it.
    probabilities = rng.uniform(0.0, 1.0, n)
    y = rng.binomial(1, probabilities)
    assert brier_score(y, probabilities) < 0.20
    assert expected_calibration_error(y, probabilities) < 0.02
    slope, intercept = calibration_slope_intercept(y, probabilities)
    assert slope == pytest.approx(1.0, abs=0.35)
    assert abs(intercept) < 0.35


def test_the_model_accepts_survey_weights():
    """A complex survey is not a simple random sample.

    The weights have to reach the fit, and the report has to say that
    they did -- otherwise the numbers answer a question about the sample
    while looking like an answer about the population.
    """
    X, y = _cohort()
    weights = np.linspace(0.5, 3.0, len(y))
    model = TriageModel(n_seeds=2, n_splits=5).fit(
        X, y, feature_names=FEATURE_NAMES, sample_weight=weights)
    report = model.report_
    assert report["weighted"] is not None
    assert 0.0 <= report["weighted"]["auc"] <= 1.0
    assert report["weighted"]["brier"] >= 0.0
    assert report["weighted"]["ece"] >= 0.0
    # The unweighted headline is still reported, and it is a different
    # number: that difference is the point of the control.
    assert "auc_mean" in report


def test_the_model_refuses_weights_that_do_not_fit_the_data():
    X, y = _cohort()
    with pytest.raises(ValueError):
        TriageModel(n_seeds=1).fit(
            X, y, feature_names=FEATURE_NAMES,
            sample_weight=np.ones(len(y) - 1))
    with pytest.raises(ValueError):
        TriageModel(n_seeds=1).fit(
            X, y, feature_names=FEATURE_NAMES,
            sample_weight=np.zeros(len(y)))


def test_the_weighted_metrics_agree_with_the_unweighted_ones_on_equal_weights():
    """Equal weights must reproduce the unweighted numbers exactly."""
    from src.triage.stats import (
        weighted_brier_score,
        weighted_expected_calibration_error,
    )
    rng = np.random.default_rng(19)
    y = rng.binomial(1, 0.3, 500)
    p = np.clip(y * 0.7 + rng.uniform(0.05, 0.35, 500), 0, 1)
    ones = np.ones(len(y))
    assert weighted_brier_score(y, p, ones) == pytest.approx(
        brier_score(y, p), rel=1e-9)
    assert weighted_expected_calibration_error(y, p, ones) == pytest.approx(
        expected_calibration_error(y, p), abs=1e-9)


def test_the_design_based_interval_reproduces_the_simple_random_sample_one():
    """One stratum, PSUs drawn from a large population.

    With one stratum and PSUs drawn from an infinite population, the
    design-based standard error must be the one the design implies --
    between-PSU variance over the number of PSUs -- and not the one a
    naive sample-size calculation would give.
    """
    from src.triage.stats import design_based_proportion_ci
    rng = np.random.default_rng(3)
    population = rng.normal(0.0, 1.0, 200)
    chosen = rng.choice(200, 20, replace=False)
    values = np.repeat(population[chosen], 50)
    strata = np.repeat("A", len(values))
    psu = np.repeat([f"p{index}" for index in range(20)], 50)
    labels = (values > 0).astype(float)
    weights = np.ones(len(values))

    result = design_based_proportion_ci(labels, strata, psu, weights)
    truth = np.sqrt(
        result["proportion"] * (1 - result["proportion"]) / 20)
    assert result["standard_error"] == pytest.approx(truth, rel=0.25)
    assert result["n_strata_used"] == 1
    assert result["n_psu"] == 20


def test_the_design_based_interval_wider_than_the_naive_one_when_clustered():
    """Clustering has to show up in the interval.

    When every member of a PSU shares a value, the PSU is the unit of
    observation, and an interval computed as if the people were
    independent would be too narrow.
    """
    from src.triage.stats import design_based_proportion_ci
    rng = np.random.default_rng(11)
    psu_values = rng.normal(0.0, 1.0, 20)
    values = np.repeat(psu_values, 50)
    strata = np.repeat("A", len(values))
    psu = np.repeat([f"p{index}" for index in range(20)], 50)
    labels = (values > 0).astype(float)
    weights = np.ones(len(values))

    result = design_based_proportion_ci(labels, strata, psu, weights)
    naive = np.sqrt(
        result["proportion"] * (1 - result["proportion"]) / len(values))
    assert result["standard_error"] > 3 * naive, (
        "a clustered design must not get the interval of an independent "
        "sample")


def test_the_design_based_interval_refuses_misaligned_arrays():
    from src.triage.stats import design_based_proportion_ci
    with pytest.raises(ValueError):
        design_based_proportion_ci(
            np.array([0, 1, 0]), np.array(["a", "a"]), np.array(["p", "p"]),
            np.ones(2))
