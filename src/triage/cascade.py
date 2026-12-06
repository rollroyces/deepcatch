"""The cascade: what to test, in what order, and what it costs.

The shape of the argument
-------------------------
A one-draw triage panel cannot replace a multi-cancer early detection
test. The published numbers are not close:

* A CBC-based colorectal screen reaches AUC 0.77 (Los et al. 2025) and a
  CBC-based breast screen reaches AUC 0.64 (Araujo et al. 2024).
* DeepCatch's own fragmentomics channel reaches AUC 0.9684 inside its
  training cohort and 0.7385 pooled across held-out publications, and on
  the PHTS cohort it does not separate at all (0.4506 transferred, 0.5465
  fitted inside the cohort -- see ``results/
  external_cohort_zenodo_phts.json``).

So the honest design is not a replacement. It is a **gate with three
outcomes**: discharge, request the second draw, or send to the expensive
confirmatory test. The gate's job is not to be the most accurate test in
the pipeline; it is to send fewer people to the expensive test while
keeping the cancers that the expensive test would have caught.

Two facts make this worth doing rather than merely cheaper:

1. **Cost.** A CBC plus a CMP is $18.56 to the lab under the 2026 US
   Medicare Clinical Laboratory Fee Schedule, against $949 for Galleri.
   In Hong Kong's public system both are free of charge for eligible
   persons; in Hong Kong's private market the same two panels are about
   HK$2,342 against a private multi-cancer test that is not on the
   published fee schedules at all.

2. **Resilience.** On the one cohort where DeepCatch's expensive channel
   fails, a routine-chemistry panel measured at AUC 0.64-0.77 would carry
   more signal than the channel that costs two orders of magnitude more.
   A cheap gate in front of an expensive test is also a hedge against the
   expensive test's blind spots.

The economic model
------------------
:func:`simulate_cascade` compares a cascade policy against testing
everyone with the confirmatory test, on the same cohort, counting money
and cancers. The confirmatory test's sensitivity and specificity are
parameters, not assumptions hidden in the code: a cascade that only looks
good because the confirmatory test was assumed perfect is not a result.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

import numpy as np

from .registry import ASSAYS, EVIDENCE, canonical_features, rank_panels

__all__ = [
    "TierPolicy",
    "CascadeDecision",
    "plan_case",
    "derive_tier_thresholds",
    "simulate_cascade",
    "compare_with_test_everyone",
    "recommend_panel",
]


@dataclass(frozen=True)
class TierPolicy:
    """Where the two thresholds sit.

    ``discharge_threshold`` is the probability below which the patient
    leaves the pathway. ``confirm_threshold`` is the probability above
    which the patient goes straight to the confirmatory test. Between the
    two sits the band where the cheap second draw is worth taking.

    The band is where the economics live: a case in the band is sent to a
    $10.56 CMP instead of a $949 test, and the CMP either moves it into
    the discharge region or out of it into the confirmatory region.
    """

    discharge_threshold: float = 0.05
    confirm_threshold: float = 0.50
    require_second_draw_in_band: bool = True

    def as_dict(self) -> dict:
        return {
            "discharge_threshold": self.discharge_threshold,
            "confirm_threshold": self.confirm_threshold,
            "require_second_draw_in_band": self.require_second_draw_in_band,
        }


@dataclass(frozen=True)
class CascadeDecision:
    """What the gate decided for one case."""

    action: str          # "discharge" | "second_draw" | "confirm"
    reason: str
    p_cancer: float
    tier_used: int

    def as_dict(self) -> dict:
        return {
            "action": self.action,
            "reason": self.reason,
            "p_cancer": self.p_cancer,
            "tier_used": self.tier_used,
        }


def plan_case(p_cancer: float,
              tier_available: int,
              policy: TierPolicy,
              ) -> CascadeDecision:
    """Decide what happens to one case.

    ``tier_available`` is the deepest tier whose features are actually
    present: 0 for demographics only, 1 with a CBC, 2 with a CBC and a
    CMP.

    The rule differs by tier, because the tiers have different costs. With
    only demographics the gate has nothing to spend, so an elevated
    probability means "confirm" immediately. With a CBC in hand, a case in
    the ambiguous band costs one more $8 draw to resolve, which is
    cheaper than a $949 test and much cheaper than a false-positive
    workup.
    """
    p = float(p_cancer)
    if p < policy.discharge_threshold:
        return CascadeDecision("discharge", "probability below the discharge "
                              "threshold", p, tier_available)
    if p >= policy.confirm_threshold:
        return CascadeDecision("confirm", "probability at or above the "
                              "confirmatory threshold", p, tier_available)
    if tier_available < 1:
        # Nothing has been drawn, so there is no cheap test to resolve
        # the case with; the only remaining move is the confirmatory one.
        return CascadeDecision("confirm", "in the confirmatory band with no "
                              "blood test on file to resolve it", p,
                              tier_available)
    if tier_available >= 2 or not policy.require_second_draw_in_band:
        return CascadeDecision("confirm", "in the confirmatory band with no "
                              "further cheap test available", p,
                              tier_available)
    return CascadeDecision("second_draw", "in the ambiguous band; the second "
                          "draw is cheaper than the confirmatory test",
                          p, tier_available)


def derive_tier_thresholds(y_true: np.ndarray,
                           p_cancer: np.ndarray,
                           residual_risk_target: float = 0.005,
                           min_ppv: float = 0.20,
                           ) -> dict:
    """Derive the gate's two thresholds from the cohort's own scores.

    A threshold pair is a statement about the population the gate is
    used in, so it cannot be a constant. The pair used in
    :class:`TierPolicy` was chosen for a **screening** population
    (prevalence around 0.4%), where a probability above 0.5 is a rare
    and meaningful event. On a cohort with 15% prevalence the same pair
    is degenerate: almost nobody clears it, and the gate sends nobody to
    the confirmatory test.

    This function derives the pair from the scores instead:

    * the **discharge threshold** is the largest cut whose discharged
      group carries no more than ``residual_risk_target`` of cancer --
      the rule-out has to be safe, and "safe" is a number, not a shape;
    * the **confirm threshold** is the smallest cut whose group clears
      ``min_ppv``. When no cut reaches that positive predictive value,
      the best available cut is used and ``ppv_target_reachable`` is
      False -- which is itself the finding: at this label quality and
      this instrument, no cut makes the expensive test worth ordering.

    Returns the thresholds plus the evidence for them.
    """
    y_true = np.asarray(y_true, dtype=int).ravel()
    p_cancer = np.asarray(p_cancer, dtype=float).ravel()
    if len(y_true) != len(p_cancer):
        raise ValueError("y_true and p_cancer must align")
    if len(y_true) == 0:
        raise ValueError("cannot derive thresholds on no cases")

    candidates = np.unique(p_cancer)
    candidates = np.concatenate([[0.0], candidates, [1.0]])

    discharge = 0.0
    for cut in candidates:
        below = p_cancer < cut
        if not below.any():
            continue
        risk = float(y_true[below].mean())
        if risk <= residual_risk_target:
            discharge = float(cut)
        else:
            break

    confirm = 1.0
    best_ppv = 0.0
    reachable = False
    for cut in candidates:
        above = p_cancer >= cut
        if not above.any():
            continue
        ppv = float(y_true[above].mean())
        if ppv > best_ppv:
            best_ppv = ppv
            confirm = float(cut)
        if ppv >= min_ppv:
            confirm = float(cut)
            reachable = True
            break

    if confirm <= discharge:
        # The two cuts crossed: the confirmatory band is empty. Keep the
        # pair ordered rather than let the policy discharge a case it
        # would also confirm.
        confirm = discharge

    return {
        "discharge_threshold": discharge,
        "confirm_threshold": confirm,
        "residual_risk_target": residual_risk_target,
        "min_ppv": min_ppv,
        "ppv_target_reachable": reachable,
        "best_ppv": best_ppv,
        "discharged_group_cancer_rate": (
            float(y_true[p_cancer < discharge].mean())
            if (p_cancer < discharge).any() else 0.0
        ),
        "confirmed_group_cancer_rate": (
            float(y_true[p_cancer >= confirm].mean())
            if (p_cancer >= confirm).any() else 0.0
        ),
    }


def simulate_cascade(y_true: np.ndarray,
                     p_cancer: np.ndarray,
                     tier_available: Sequence[int],
                     policy: TierPolicy,
                     cost_tier1: float,
                     cost_tier2: float,
                     cost_confirmatory: float,
                     confirmatory_sensitivity: float = 1.0,
                     confirmatory_specificity: float = 1.0,
                     sample_weight: Optional[np.ndarray] = None,
                     ) -> dict:
    """Run the cascade over a cohort and count the money and the cancers.

    Every case pays for whatever was drawn before the decision. A case
    sent to the confirmatory test also pays for that test, and is counted
    as a cancer detected only if it really was one and the confirmatory
    test would have found it.

    The confirmatory test's operating characteristics are parameters
    because the honest comparison depends on them: a cascade in front of a
    perfect test and a cascade in front of a 40%-sensitive test are
    different products, and only one of them is a screening pathway.
    """
    y_true = np.asarray(y_true, dtype=int).ravel()
    p_cancer = np.asarray(p_cancer, dtype=float).ravel()
    tiers = np.asarray(tier_available, dtype=int).ravel()
    if not (len(y_true) == len(p_cancer) == len(tiers)):
        raise ValueError("y_true, p_cancer and tier_available must align")
    if sample_weight is None:
        weights = np.ones(len(y_true), dtype=float)
    else:
        weights = np.asarray(sample_weight, dtype=float).ravel()
        if len(weights) != len(y_true):
            raise ValueError("sample_weight must align with y_true")

    n = len(y_true)
    decisions = [
        plan_case(p_cancer[index], int(tiers[index]), policy)
        for index in range(n)
    ]

    total_cost = 0.0
    sent_to_confirm = 0
    cancers_detected = 0
    false_positives = 0
    discharged = 0
    second_draws = 0
    for index in range(n):
        tier = int(tiers[index])
        if tier >= 1:
            total_cost += cost_tier1
        if tier >= 2:
            total_cost += cost_tier2
        action = decisions[index].action
        if action == "discharge":
            discharged += 1
            continue
        if action == "second_draw":
            second_draws += 1
            total_cost += cost_tier2
            continue
        sent_to_confirm += 1
        total_cost += cost_confirmatory
        # Expected counts, not simulated ones: a cost model that reports
        # a simulated number of cancers detected has a sampling error the
        # reader cannot see. The confirmatory test's operating
        # characteristics are applied to the cases that actually reach it.
        # The detections are counted in SAMPLE units: this cohort
        # contains this many cancers, and the cost is this cohort's real
        # cost. The weights carry the RATES (prevalence, positive
        # predictive value, residual risk), which are what a population
        # statement needs. Mixing the two would divide real money by a
        # projected population count.
        if y_true[index] == 1:
            cancers_detected += confirmatory_sensitivity
        else:
            false_positives += (1.0 - confirmatory_specificity)

    weight_total = float(weights.sum())
    weighted_prevalence = (
        float((weights * y_true).sum() / weight_total) if weight_total else 0.0
    )
    prevalence = (
        weighted_prevalence if sample_weight is not None
        else (float(y_true.mean()) if n else 0.0)
    )
    return {
        "n": n,
        "prevalence": prevalence,
        "weighted": sample_weight is not None,
        "sample_prevalence": float(y_true.mean()) if n else 0.0,
        "weighted_prevalence": weighted_prevalence,
        "total_cost": float(total_cost),
        "cost_per_case": float(total_cost / n) if n else 0.0,
        "sent_to_confirmatory": sent_to_confirm,
        "confirmatory_fraction": float(sent_to_confirm / n) if n else 0.0,
        "cancers_detected": cancers_detected,
        "false_positives": false_positives,
        "discharged": discharged,
        "second_draws": second_draws,
        "cost_per_cancer_detected": (
            float(total_cost / cancers_detected) if cancers_detected else None
        ),
        "policy": policy.as_dict(),
    }


def compare_with_test_everyone(y_true: np.ndarray,
                                cost_confirmatory: float,
                                confirmatory_sensitivity: float = 1.0,
                                confirmatory_specificity: float = 1.0,
                                sample_weight: Optional[np.ndarray] = None,
                                ) -> dict:
    """The baseline: every screened person gets the confirmatory test.

    With survey weights, the detections are counted in weighted
    population units rather than in people, so that the baseline and the
    cascade are in the same units and can be compared. The cost is still
    the cost of testing every person in the cohort.
    """
    y_true = np.asarray(y_true, dtype=int).ravel()
    n = len(y_true)
    if n == 0:
        return {"n": 0}
    if sample_weight is None:
        weights = np.ones(n, dtype=float)
    else:
        weights = np.asarray(sample_weight, dtype=float).ravel()
        if len(weights) != n:
            raise ValueError("sample_weight must align with y_true")
    total_weight = float(weights.sum())
    weighted_prevalence = (
        float((weights * y_true).sum() / total_weight) if total_weight else 0.0
    )
    prevalence_sample = float(y_true.mean())
    total_cost = n * cost_confirmatory
    # Sample units again: this cohort contains this many cancers and
    # this is its real cost.
    cancers_detected = float(
        round(prevalence_sample * n * confirmatory_sensitivity))
    false_positives = float(
        round((1 - prevalence_sample) * n * (1.0 - confirmatory_specificity)))
    return {
        "n": n,
        "prevalence": (
            weighted_prevalence if sample_weight is not None
            else prevalence_sample),
        "weighted": sample_weight is not None,
        "sample_prevalence": prevalence_sample,
        "weighted_prevalence": weighted_prevalence,
        "total_cost": float(total_cost),
        "cost_per_case": float(cost_confirmatory),
        "sent_to_confirmatory": n,
        "confirmatory_fraction": 1.0,
        "cancers_detected": cancers_detected,
        "false_positives": false_positives,
        "cost_per_cancer_detected": (
            float(total_cost / cancers_detected) if cancers_detected else None
        ),
    }


def recommend_panel(market: str = "us_medicare",
                    max_draws: int = 2,
                    ) -> dict:
    """The recommended one-or-two-test panel, with the reasoning attached.

    The first test is chosen by the ranking: the panel with the best
    cost-to-information ratio among those reachable within ``max_draws``
    venipunctures, using only evidence measured on a screening-like
    population.

    The second test is chosen differently, and the difference is stated
    rather than hidden. A CBC plus a CMP has **no** screening-prevalence
    cancer-detection AUC in the literature read here: the closest result
    (a multiple-myeloma referral cohort, AUC 0.955) was measured at 48%
    prevalence against clinical mimickers, which is not the question the
    gate is asking. The second draw is therefore recommended on
    directional grounds -- total protein, calcium, haemoglobin and
    albumin were the strongest independent predictors in that study, and
    they are the analytes a CMP adds -- and its value is the open
    experiment, not a settled number.

    The ranking is returned in full, with every row's citation, so a
    reader can disagree with the choice on the evidence rather than on
    taste.
    """
    ranking = rank_panels(market=market)
    ranked = [row for row in ranking
              if row["ranked"] and ASSAYS[row["panel"]].draws <= max_draws]
    if not ranked:
        raise ValueError(
            f"no panel within {max_draws} draws in market {market!r} has "
            "comparable screening-population evidence"
        )
    primary = ranked[0]

    panels = [primary["panel"]]
    justification = {
        "first_draw": (
            f"{primary['name']} ({primary['cost']} {primary['currency']} in "
            f"{market}): best cost-to-information ratio among panels with "
            "screening-population evidence."
        ),
    }
    if primary["panel"] != "CBC_CMP":
        panels.append("CBC_CMP")
        justification["second_draw"] = (
            "A comprehensive metabolic panel on the same venipuncture. "
            "Recommended on directional evidence, not on a ranking: the "
            "strongest independent predictors in the closest published "
            "chemistry study were total protein, calcium, haemoglobin and "
            "albumin, and that study was measured at 48% prevalence in a "
            "referral cohort, so it is not comparable with the screening "
            "figures the first draw is ranked on."
        )

    return {
        "recommended": panels,
        "primary": primary,
        "ranking": ranking,
        "justification": justification,
        "evidence": [e.as_dict() for e in EVIDENCE],
        "features": {
            panel: list(canonical_features(panel)) for panel in panels
        },
    }
