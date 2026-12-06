"""Command-line entry point for the triage layer.

``deepcatch-triage`` reads a cohort file, fits the triage model, and
writes a JSON report containing the discrimination, the calibration, the
confidence gate and the tier recommendation.

Two input shapes are accepted and told apart by the header, not by a flag
the reader has to remember:

* a **blood-panel file** -- has the CBC columns the tier-1 feature set
  needs;
* a **demographics file** -- has ``sample_id``, ``label`` and an age
  column only.

That distinction matters: a demographics-only cohort is the tier-0 floor,
and a report must say which tier it was produced at rather than let a
reader assume a blood panel was involved.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from typing import Optional

import numpy as np

if __package__ in (None, ""):  # pragma: no cover - script invocation
    sys.path.insert(0, os.path.abspath(
        os.path.join(os.path.dirname(__file__), "..", "..")
    ))
    from src.triage.cascade import recommend_panel
    from src.triage.features import (
        REQUIRED_BLOOD_COLUMNS,
        TIERS,
        build_feature_matrix,
        load_blood_panel_file,
        load_demographics_tsv,
        resolve_tier,
    )
    from src.triage.model import TriageModel
else:
    from .cascade import recommend_panel
    from .features import (
        REQUIRED_BLOOD_COLUMNS,
        TIERS,
        build_feature_matrix,
        load_blood_panel_file,
        load_demographics_tsv,
        resolve_tier,
    )
    from .model import TriageModel


def _header_of(path: str) -> set[str]:
    """The column names of a panel file, whatever its delimiter."""
    with open(path, newline="", encoding="utf-8") as handle:
        first = handle.readline()
    delimiter = "," if first.count(",") > first.count("\t") else "\t"
    return {name.strip() for name in first.rstrip("\n").split(delimiter)}


def _is_blood_panel(path: str) -> bool:
    header = _header_of(path)
    required = set(REQUIRED_BLOOD_COLUMNS) - {"sample_id", "label"}
    return required.issubset(header)


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Fit and evaluate the DeepCatch low-cost triage layer.",
    )
    parser.add_argument("--cohort", required=True,
                        help="TSV with one row per sample. A blood-panel "
                             "file if it carries the CBC columns, a "
                             "demographics file otherwise.")
    parser.add_argument("--out", default=None,
                        help="Write the JSON report here (default: stdout)")
    parser.add_argument("--seeds", type=int, default=5,
                        help="Number of cross-validation seeds (default 5)")
    parser.add_argument("--splits", type=int, default=5,
                        help="Folds per seed (default 5)")
    parser.add_argument("--base", default="lr", choices=["lr", "gbdt"],
                        help="Base learner (default lr)")
    parser.add_argument("--calibrator", default="platt",
                        choices=["platt", "isotonic"],
                        help="Margin calibrator (default platt)")
    parser.add_argument("--target-specificity", type=float, default=0.95,
                        help="Specificity the operating threshold targets "
                             "(default 0.95)")
    parser.add_argument("--alpha", type=float, default=0.10,
                        help="Conformal miscoverage level (default 0.10)")
    parser.add_argument("--select-k", type=int, default=None,
                        help="Number of features selected inside each "
                             "training fold (default: keep every feature)")
    parser.add_argument("--confidence-tolerance", type=float, default=0.15,
                        help="How far a confidence bin may sit from its "
                             "observed accuracy (default 0.15)")
    parser.add_argument("--market", default="us_medicare",
                        help="Cost market for the panel ranking "
                             "(default us_medicare)")
    parser.add_argument("--tier", default="auto",
                        choices=["auto", "0", "1", "2"],
                        help="Which instrument to score with: 0 = "
                             "demographics only, 1 = CBC, 2 = CBC + CMP. "
                             "'auto' takes the deepest tier the cohort's "
                             "columns support.")
    parser.add_argument("--no-panel-recommendation", action="store_true",
                        help="Skip the cost-to-information ranking")
    args = parser.parse_args(argv)

    if not os.path.exists(args.cohort):
        print(f"[triage] cohort file not found: {args.cohort}", file=sys.stderr)
        return 1

    is_blood = _is_blood_panel(args.cohort)
    records = (load_blood_panel_file(args.cohort) if is_blood
               else load_demographics_tsv(args.cohort))

    tier = resolve_tier(
        *build_feature_matrix(records, TIERS[-1].features)
    ) if is_blood else 0
    if args.tier != "auto":
        # Force the instrument. A cohort can carry more than one panel's
        # columns, and running the same cohort through the first-draw
        # model and the two-draw model is how the second draw's worth is
        # measured rather than asserted.
        forced = int(args.tier)
        if forced > tier:
            print(
                f"[triage] tier {forced} was requested but the cohort only "
                f"carries tier {tier}'s columns",
                file=sys.stderr,
            )
            return 1
        tier = forced

    feature_names = list(TIERS[tier].features)
    X, feature_names = build_feature_matrix(records, feature_names)
    y = np.asarray([record["label"] for record in records], dtype=int)

    print(f"[triage] cohort={args.cohort} n={len(y)} "
          f"positives={int((y == 1).sum())} tier={TIERS[tier].name} "
          f"features={len(feature_names)}", file=sys.stderr)

    model = TriageModel(
        base=args.base,
        calibrator=args.calibrator,
        target_specificity=args.target_specificity,
        alpha=args.alpha,
        n_seeds=args.seeds,
        n_splits=args.splits,
        select_k=args.select_k,
        confidence_tolerance=args.confidence_tolerance,
    ).fit(X, y, feature_names=feature_names)

    report = dict(model.report_)
    report["cohort"] = {
        "path": os.path.abspath(args.cohort),
        "tier": TIERS[tier].as_dict(),
        "features": feature_names,
        "is_blood_panel": is_blood,
        "note": (
            "Tier 0 only: this cohort carries demographics, not blood "
            "chemistry. Every number below is the floor that a blood "
            "panel has to beat, not a blood-panel result."
            if tier == 0 else
            f"Tier {tier}: {TIERS[tier].name}."
        ),
    }
    if not args.no_panel_recommendation:
        report["panel_recommendation"] = recommend_panel(market=args.market)

    payload = json.dumps(report, indent=2, default=float)
    if args.out:
        with open(args.out, "w", encoding="utf-8") as handle:
            handle.write(payload + "\n")
        print(f"[triage] wrote {args.out}", file=sys.stderr)
    else:
        print(payload)
    return 0


if __name__ == "__main__":
    sys.exit(main())
