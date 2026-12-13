#!/usr/bin/env python3
"""Are the beachhead success criteria jointly satisfiable?

Why this file exists
--------------------
The project's target for the LR-3 / LR-4 beachhead is: 12-month HCC
sensitivity >= 90%, specificity >= 75%, NPV >= 97.5%. Those three are
quoted together, so they read as one achievable specification. They are
not one: NPV is a function of sensitivity, specificity AND the
prevalence, and the prevalence in this population is not free -- it is
set by how many indeterminate liver nodules are actually malignant.

The indeterminate-nodule population is enriched. The published LR-3
observation cohort (Catalano et al., J Nucl Med 2026;67(4):521-527)
had 13 HCC among 54 LR-3 observations, i.e. 24.1%. At that prevalence
the three criteria cannot hold at once, and this script says by how
much, and what does hold.

The script also checks the formula against the one published operating
point that carries all three numbers -- the CLiMB trial's PPV of 12.6%
at 47.8% sensitivity, 87.6% specificity and 3.6% prevalence -- so the
arithmetic in the competitor matrix is not merely asserted.

Usage:
    python3 scripts/check_beachhead_criteria.py
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence

_HERE = Path(__file__).resolve().parent
_REPO = _HERE.parent

# The criteria as the project states them.
TARGET_SENSITIVITY = 0.90
TARGET_SPECIFICITY = 0.75
TARGET_NPV = 0.975

# The prevalence of the beachhead population, from the published LR-3
# observation cohort (13 HCC of 54 LR-3 observations).
LR3_PREVALENCE = 13.0 / 54.0

# The one published operating point carrying sensitivity, specificity and
# prevalence together: the CLiMB trial (Taggart et al., J Hepatol 2026).
CLIMB = {
    "name": "CLiMB (HelioLiver Dx, prospective, 1268 evaluable)",
    "sensitivity": 47.8 / 100.0,
    "specificity": 87.6 / 100.0,
    "prevalence": 46.0 / 1268.0,
    "published_ppv": 0.126,
}

# The imaging incumbent on the actual beachhead task.
PSMA_LR3 = {
    "name": ("68Ga-PSMA-11 PET/MRI on 54 LR-3 observations "
             "(Catalano et al., J Nucl Med 2026)"),
    "sensitivity": 12.0 / 13.0,
    "specificity": 39.0 / 41.0,
    "prevalence": 13.0 / 54.0,
}


def npv(sensitivity: float, specificity: float, prevalence: float) -> float:
    """Negative predictive value at a given operating point."""
    true_negative = specificity * (1.0 - prevalence)
    false_negative = (1.0 - sensitivity) * prevalence
    total = true_negative + false_negative
    return true_negative / total if total > 0 else 1.0


def ppv(sensitivity: float, specificity: float, prevalence: float) -> float:
    """Positive predictive value at a given operating point."""
    true_positive = sensitivity * prevalence
    false_positive = (1.0 - specificity) * (1.0 - prevalence)
    total = true_positive + false_positive
    return true_positive / total if total > 0 else 0.0


def specificity_for_npv(sensitivity: float, prevalence: float,
                        target: float = TARGET_NPV) -> float:
    """The specificity needed to reach an NPV target, at a given sens."""
    headroom = (1.0 - target) * (1.0 - prevalence)
    if headroom <= 0:
        return 1.0
    return target * (1.0 - sensitivity) * prevalence / headroom


def sensitivity_for_npv(specificity: float, prevalence: float,
                         target: float = TARGET_NPV) -> float:
    """The sensitivity needed to reach an NPV target, at a given spec."""
    if target * prevalence <= 0:
        return 1.0
    return 1.0 - ((1.0 - target) * specificity * (1.0 - prevalence)
                  / (target * prevalence))


def _arm(name: str, sensitivity: float, specificity: float,
         prevalence: float, note: str) -> Dict[str, object]:
    return {
        "arm": name,
        "sensitivity": round(sensitivity, 4),
        "specificity": round(specificity, 4),
        "prevalence": round(prevalence, 4),
        "npv": round(npv(sensitivity, specificity, prevalence), 4),
        "ppv": round(ppv(sensitivity, specificity, prevalence), 4),
        "note": note,
    }


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--out", default=str(
        _REPO / "results" / "beachhead_criteria_check.json"))
    args = parser.parse_args(argv)

    started = time.time()

    # -- the formula, validated against a published operating point ------
    climb_ppv = ppv(CLIMB["sensitivity"], CLIMB["specificity"],
                    CLIMB["prevalence"])
    formula_ok = abs(climb_ppv - CLIMB["published_ppv"]) < 0.005

    # -- the criteria as stated, at the beachhead prevalence --------------
    stated = _arm(
        "the stated criteria", TARGET_SENSITIVITY, TARGET_SPECIFICITY,
        LR3_PREVALENCE,
        "sensitivity >= 0.90, specificity >= 0.75, NPV >= 0.975, at the "
        "published LR-3 malignancy prevalence")
    stated["meets_npv_target"] = bool(
        stated["npv"] >= TARGET_NPV)

    # -- what the criteria would require ---------------------------------
    spec_needed = specificity_for_npv(TARGET_SENSITIVITY, LR3_PREVALENCE)
    sens_needed_at_spec95 = sensitivity_for_npv(0.95, LR3_PREVALENCE)
    sens_needed_at_spec75 = sensitivity_for_npv(0.75, LR3_PREVALENCE)

    # -- the prevalence at which the criteria become satisfiable ---------
    satisfiable_at: List[Dict[str, object]] = []
    for prevalence in (0.241, 0.20, 0.15, 0.10, 0.05, 0.036):
        arm = _arm(f"prevalence {prevalence:.0%}", TARGET_SENSITIVITY,
                   TARGET_SPECIFICITY, prevalence, "")
        arm["meets_npv_target"] = bool(arm["npv"] >= TARGET_NPV)
        satisfiable_at.append(arm)

    arms = [
        stated,
        _arm("at spec 0.95, sens 0.90", 0.90, 0.95, LR3_PREVALENCE, ""),
        _arm("the PSMA PET/MRI LR-3 result",
             PSMA_LR3["sensitivity"], PSMA_LR3["specificity"],
             PSMA_LR3["prevalence"],
             "the imaging incumbent on the same task, from its own counts"),
        _arm("the CLiMB result", CLIMB["sensitivity"],
             CLIMB["specificity"], CLIMB["prevalence"],
             "a prospective trial of a marketed test, in general cirrhosis "
             "rather than an LR-3-enriched population"),
    ]

    payload = {
        "schema_version": "1.0",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "wall_seconds": round(time.time() - started, 1),
        "question": "Can the beachhead's stated success criteria hold "
                    "simultaneously in the population it targets?",
        "criteria": {
            "sensitivity": TARGET_SENSITIVITY,
            "specificity": TARGET_SPECIFICITY,
            "npv": TARGET_NPV,
        },
        "prevalence": {
            "lr3_malignancy": round(LR3_PREVALENCE, 4),
            "source": "13 HCC among 54 LR-3 observations (Catalano et al., "
                      "J Nucl Med 2026;67(4):521-527)",
            "general_cirrhosis_surveillance": round(
                CLIMB["prevalence"], 4),
        },
        "arms": arms,
        "what_the_criteria_require": {
            "specificity_needed_at_sens_0.90": round(spec_needed, 4),
            "specificity_needed_is_feasible": bool(spec_needed <= 1.0),
            "sensitivity_needed_at_spec_0.95": round(sens_needed_at_spec95,
                                                     4),
            "sensitivity_needed_at_spec_0.75": round(sens_needed_at_spec75,
                                                     4),
            "max_npv_at_sens_0.90_and_perfect_specificity": round(
                npv(0.90, 1.0, LR3_PREVALENCE), 4),
        },
        "criteria_satisfiable_at_the_beachhead_prevalence": bool(
            stated["meets_npv_target"]),
        "by_prevalence": satisfiable_at,
        "formula_validation": {
            "source": CLIMB["name"],
            "computed_ppv": round(climb_ppv, 4),
            "published_ppv": CLIMB["published_ppv"],
            "agrees": bool(formula_ok),
        },
        "verdict": (
            "the stated criteria cannot all hold at the LR-3 malignancy "
            "prevalence"
            if not stated["meets_npv_target"] else
            "the stated criteria are jointly satisfiable at the LR-3 "
            "malignancy prevalence"),
    }

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2, sort_keys=True),
                        encoding="utf-8")
    print(json.dumps(payload, indent=2, sort_keys=True))
    print(f"[criteria] wrote {out_path}", file=sys.stderr)
    if not formula_ok:
        print("[criteria] the NPV/PPV formula does not reproduce the "
              "published CLiMB PPV", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
