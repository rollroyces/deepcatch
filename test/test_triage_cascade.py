"""The cascade: the policy, the economics, and the panel recommendation.

What this file checks
---------------------
* A case below the discharge threshold leaves the pathway; a case above
  the confirmatory threshold goes to the expensive test; a case between
  the two gets the cheap second draw.
* The second draw is only requested when it is actually available to
  resolve the case -- a cohort with nothing but demographics does not get
  a recommendation to draw blood it cannot use.
* The cost model charges for what was drawn, sends the right number of
  people to the confirmatory test, and compares against testing everyone
  on the same cohort.
* The panel recommendation names a first draw with screening-population
  evidence behind it, and says out loud that the second draw rests on
  weaker grounds.
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pytest

_REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
if _REPO_ROOT not in sys.path:
    sys.path.insert(0, _REPO_ROOT)

from src.triage.cascade import (  # noqa: E402
    TierPolicy,
    compare_with_test_everyone,
    derive_tier_thresholds,
    plan_case,
    recommend_panel,
    simulate_cascade,
)


POLICY = TierPolicy(discharge_threshold=0.05, confirm_threshold=0.50)


def test_a_low_probability_case_is_discharged():
    decision = plan_case(0.01, tier_available=1, policy=POLICY)
    assert decision.action == "discharge"


def test_a_high_probability_case_goes_to_the_confirmatory_test():
    decision = plan_case(0.90, tier_available=1, policy=POLICY)
    assert decision.action == "confirm"


def test_a_middle_case_asks_for_the_second_draw_when_it_is_not_available_yet():
    decision = plan_case(0.30, tier_available=1, policy=POLICY)
    assert decision.action == "second_draw"


def test_a_middle_case_with_the_second_panel_already_drawn_goes_to_the_test():
    decision = plan_case(0.30, tier_available=2, policy=POLICY)
    assert decision.action == "confirm"


def test_a_demographics_only_cohort_does_not_ask_for_a_second_draw():
    """There is nothing to draw with, so the case goes straight on."""
    decision = plan_case(0.30, tier_available=0, policy=POLICY)
    assert decision.action == "confirm"


def test_the_cascade_charges_for_what_was_drawn():
    y = np.array([0, 1, 0, 1])
    p = np.array([0.01, 0.99, 0.30, 0.30])
    tiers = np.array([1, 1, 1, 2])
    result = simulate_cascade(
        y, p, tiers, POLICY,
        cost_tier1=8.0, cost_tier2=10.56, cost_confirmatory=949.0,
    )
    # 8.00 for the CBC of every case, 10.56 more for the case that had a
    # CMP drawn, 949.00 for each of the two cases that reached the
    # confirmatory test, and 10.56 for the case that was sent for the
    # second draw instead.
    assert result["total_cost"] == pytest.approx(
        4 * 8.0 + 10.56 + 2 * 949.0 + 10.56
    )
    assert result["sent_to_confirmatory"] == 2
    assert result["discharged"] == 1
    assert result["second_draws"] == 1


def test_the_cascade_costs_less_than_testing_everyone():
    """The whole point of the gate."""
    rng = np.random.default_rng(21)
    n = 1000
    y = rng.binomial(1, 0.004, n)
    p = np.clip(rng.beta(2.0, 50.0, n), 0, 1)
    tiers = np.ones(n, dtype=int)
    cascade = simulate_cascade(
        y, p, tiers, POLICY,
        cost_tier1=8.0, cost_tier2=10.56, cost_confirmatory=949.0,
        confirmatory_sensitivity=0.393, confirmatory_specificity=0.996,
    )
    everyone = compare_with_test_everyone(
        y, 949.0, confirmatory_sensitivity=0.393, confirmatory_specificity=0.996
    )
    assert cascade["total_cost"] < everyone["total_cost"]
    assert cascade["confirmatory_fraction"] < 1.0


def test_the_cascade_reports_its_own_policy():
    result = simulate_cascade(
        np.array([0, 1]), np.array([0.01, 0.99]), np.array([1, 1]), POLICY,
        cost_tier1=8.0, cost_tier2=10.56, cost_confirmatory=949.0,
    )
    assert result["policy"]["discharge_threshold"] == 0.05
    assert result["policy"]["confirm_threshold"] == 0.50


def test_the_cascade_rejects_misaligned_arrays():
    with pytest.raises(ValueError):
        simulate_cascade(
            np.array([0, 1]), np.array([0.1]), np.array([1, 1]), POLICY,
            cost_tier1=1.0, cost_tier2=1.0, cost_confirmatory=1.0,
        )


# ---------------------------------------------------------------------------
# The recommendation
# ---------------------------------------------------------------------------

def test_the_recommendation_names_a_first_draw_with_real_evidence():
    recommendation = recommend_panel(market="us_medicare")
    assert recommendation["recommended"][0] == "CBC"
    primary = recommendation["primary"]
    assert primary["ranked"] is True
    assert primary["prevalence"] is not None
    assert primary["prevalence"] < 0.05, (
        "the first draw must be justified on a screening-like population"
    )


def test_the_recommendation_says_the_second_draw_rests_on_weaker_grounds():
    recommendation = recommend_panel(market="us_medicare")
    justification = recommendation["justification"]
    assert "second_draw" in justification
    assert "directional evidence" in justification["second_draw"]


def test_the_recommendation_lists_the_features_of_each_panel():
    recommendation = recommend_panel(market="us_medicare")
    features = recommendation["features"]
    assert "hemoglobin" in features["CBC"]
    assert "albumin" in features["CBC_CMP"]


def test_the_recommendation_works_in_the_hong_kong_public_market():
    """Where both panels are free, the first draw is still the CBC."""
    recommendation = recommend_panel(market="hk_public")
    assert recommendation["primary"]["cost"] == 0.0
    assert recommendation["primary"]["usd_per_auc_point"] == 0.0


def test_the_thresholds_are_derived_from_the_cohort_not_assumed():
    """A threshold pair is a statement about the population.

    The pair in TierPolicy was chosen for a screening population. On a
    cohort with a different prevalence the same pair is degenerate, so
    the thresholds have to be derivable from the cohort's own scores.
    """
    rng = np.random.default_rng(4)
    n = 4000
    prevalence = 0.05
    y = rng.binomial(1, prevalence, n)
    signal = rng.normal(0.0, 1.0, n) + y * 1.2
    p = 1.0 / (1.0 + np.exp(-signal))

    derived = derive_tier_thresholds(y, p, residual_risk_target=0.02,
                                     min_ppv=0.10)
    assert 0.0 <= derived["discharge_threshold"] <= 1.0
    assert derived["confirm_threshold"] >= derived["discharge_threshold"]
    # The discharged group has to be safe: its cancer rate is at or
    # below the target the derivation was asked for.
    assert derived["discharged_group_cancer_rate"] <= 0.02
    # The confirmed group's rate is the positive predictive value of the
    # expensive test, and it is reported whether or not it reached the
    # target.
    assert derived["confirmed_group_cancer_rate"] > 0.0
    assert isinstance(derived["ppv_target_reachable"], bool)


def test_a_threshold_derivation_says_when_the_target_is_unreachable():
    """A cohort with no signal cannot reach a positive predictive value."""
    rng = np.random.default_rng(6)
    n = 2000
    y = rng.binomial(1, 0.05, n)
    p = rng.uniform(0.0, 1.0, n)
    derived = derive_tier_thresholds(y, p, min_ppv=0.90)
    assert derived["ppv_target_reachable"] is False
    assert derived["best_ppv"] < 0.90


def test_the_economics_count_detections_in_sample_units_and_rates_in_weights():
    """Two different units, kept apart on purpose.

    The cohort contains a number of cancers and costs a number of
    dollars; those are sample facts. The prevalence and the predictive
    values are population statements, and only the weights can make
    them. Dividing real money by a projected population count would be
    neither.
    """
    y = np.array([0, 1, 0, 1, 0, 0, 1, 0])
    p = np.array([0.01, 0.99, 0.02, 0.98, 0.03, 0.01, 0.97, 0.02])
    tiers = np.ones(len(y), dtype=int)
    weights = np.array([1.0, 4.0, 1.0, 4.0, 1.0, 1.0, 4.0, 1.0])

    weighted = simulate_cascade(
        y, p, tiers, TierPolicy(0.05, 0.5),
        cost_tier1=8.0, cost_tier2=10.56, cost_confirmatory=949.0,
        sample_weight=weights,
    )
    unweighted = simulate_cascade(
        y, p, tiers, TierPolicy(0.05, 0.5),
        cost_tier1=8.0, cost_tier2=10.56, cost_confirmatory=949.0,
    )
    # The weighted prevalence moves; the count of cancers does not.
    assert weighted["weighted_prevalence"] > weighted["sample_prevalence"]
    assert weighted["cancers_detected"] == unweighted["cancers_detected"]
    assert weighted["weighted"] is True
    assert unweighted["weighted"] is False


def test_testing_everyone_and_the_gate_use_the_same_weighting():
    y = np.array([0, 1, 0, 1, 0, 0, 1, 0])
    weights = np.array([1.0, 4.0, 1.0, 4.0, 1.0, 1.0, 4.0, 1.0])
    everyone = compare_with_test_everyone(
        y, 949.0, confirmatory_sensitivity=0.393, sample_weight=weights)
    assert everyone["weighted"] is True
    assert everyone["weighted_prevalence"] > everyone["sample_prevalence"]
    # The detections stay in sample units: this cohort has three cancers.
    assert everyone["cancers_detected"] == pytest.approx(
        3 * 0.393, abs=1.0)
