"""The LI-RADS indeterminate liver nodule beachhead.

This package holds the clinical layer for the beachhead: the standard
evaluator its arms are scored with, and (as the work proceeds) the
longitudinal score and the cohort definitions.

It is deliberately separate from ``src/clinical/``, which holds the
earlier gastric-cancer serology work: that code is real and reusable,
but its markers and its detection framing are not this beachhead's.
"""

from .evaluator import (  # noqa: F401
    EVIDENCE_MEASURED,
    EVIDENCE_SIMULATION,
    ArmResult,
    OperatingPoint,
    compare_arms,
    evaluate_arm,
)

__all__ = [
    "EVIDENCE_MEASURED",
    "EVIDENCE_SIMULATION",
    "ArmResult",
    "OperatingPoint",
    "compare_arms",
    "evaluate_arm",
]
