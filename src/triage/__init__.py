"""The low-cost triage layer for DeepCatch.

A gate in front of the expensive confirmatory test: one draw of blood, a
small calibrated model, and an explicit statement of how much to trust
each answer.

The modules:

* :mod:`src.triage.registry` -- assay costs and published evidence, with a
  source attached to every figure, and the cost-to-information ratio.
* :mod:`src.triage.features` -- feature assembly, the tier ladder, and the
  rule that an absent panel selects a shallower model instead of being
  zero-filled.
* :mod:`src.triage.selection` -- mutual information and permutation
  importance, computed inside the cross-validation fold.
* :mod:`src.triage.model` -- the calibrated classifier, its confidence
  score, its out-of-distribution flag and its conformal prediction sets.
* :mod:`src.triage.stats` -- calibration metrics and the confidence gate
  that checks the confidence against the outcomes it claims to predict.
* :mod:`src.triage.cascade` -- the tier policy and its economics.

Research use only. Not a medical device. Not FDA-approved.
"""
from __future__ import annotations

from .cascade import (
    CascadeDecision,
    TierPolicy,
    compare_with_test_everyone,
    derive_tier_thresholds,
    plan_case,
    recommend_panel,
    simulate_cascade,
)
from .features import (
    CBC_CORE_FEATURES,
    CMP_CORE_FEATURES,
    DEMOGRAPHIC_FEATURES,
    REQUIRED_BLOOD_COLUMNS,
    TIERS,
    TierSpec,
    build_feature_matrix,
    derive_cbc_ratios,
    load_blood_panel_file,
    load_blood_panel_tsv,
    load_demographics_tsv,
    resolve_tier,
)
from .model import (
    ConfidenceModel,
    MarginCalibrator,
    OODDetector,
    Preprocessor,
    TriageModel,
    conformal_quantile,
    conformal_set,
    threshold_at_specification,
)
from .registry import (
    ASSAYS,
    EVIDENCE,
    Assay,
    CostFigure,
    Evidence,
    canonical_features,
    cost_to_information_ratio,
    mutual_information_bits,
    panel_cost,
    rank_panels,
)
from .selection import (
    mutual_information_ranking,
    permutation_ranking,
    select_features,
    selection_stability,
)
from .stats import (
    brier_score,
    calibration_slope_intercept,
    confidence_accuracy_gate,
    delong_paired,
    expected_calibration_error,
    max_calibration_error,
    reliability_table,
)

__all__ = [
    "ASSAYS",
    "EVIDENCE",
    "Assay",
    "CascadeDecision",
    "CBC_CORE_FEATURES",
    "CMP_CORE_FEATURES",
    "ConfidenceModel",
    "CostFigure",
    "DEMOGRAPHIC_FEATURES",
    "Evidence",
    "MarginCalibrator",
    "OODDetector",
    "Preprocessor",
    "REQUIRED_BLOOD_COLUMNS",
    "TIERS",
    "TierPolicy",
    "TierSpec",
    "TriageModel",
    "brier_score",
    "build_feature_matrix",
    "calibration_slope_intercept",
    "canonical_features",
    "compare_with_test_everyone",
    "derive_tier_thresholds",
    "confidence_accuracy_gate",
    "conformal_quantile",
    "conformal_set",
    "cost_to_information_ratio",
    "delong_paired",
    "derive_cbc_ratios",
    "expected_calibration_error",
    "load_blood_panel_file",
    "load_blood_panel_tsv",
    "load_demographics_tsv",
    "max_calibration_error",
    "mutual_information_bits",
    "mutual_information_ranking",
    "panel_cost",
    "permutation_ranking",
    "plan_case",
    "rank_panels",
    "recommend_panel",
    "reliability_table",
    "resolve_tier",
    "select_features",
    "selection_stability",
    "simulate_cascade",
    "threshold_at_specification",
]
