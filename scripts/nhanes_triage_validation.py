#!/usr/bin/env python3
"""The triage layer's economics on a real blood-panel cohort.

What this does
--------------
Takes a blood-panel file in the contract's format, fits the triage model
on it, and reports what the gate actually buys:

* the discrimination and the calibration of each instrument (the
  first-draw CBC model and the two-draw CBC + CMP model),
* **what the second draw adds** -- the difference in AUC between the two
  instruments on the same cohort, which is the only honest way to price
  the second venipuncture,
* the **confidence gate** on each instrument,
* the **cascade economics**: how many people the gate sends to the
  expensive confirmatory test, how many cancers it keeps, and what that
  costs per cancer detected, against testing everyone.

The confirmatory test's sensitivity and specificity are **parameters**,
not assumptions: the whole comparison depends on them, and a cascade that
looks good only because the confirmatory test was assumed perfect is not
a result.

The cohort is whatever file is passed in. The NHANES-derived file is the
one this was written for:

    python scripts/nhanes_triage_validation.py \
        --cohort data/nhanes_blood_panel_contract.csv \
        --out results/nhanes_triage_validation.json

Research use only. Not a clinical device.
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np

if __package__ in (None, ""):  # pragma: no cover - script invocation
    sys.path.insert(0, os.path.abspath(
        os.path.join(os.path.dirname(__file__), "..")
    ))
    from src.triage.cascade import (
        TierPolicy,
        compare_with_test_everyone,
        derive_tier_thresholds,
        simulate_cascade,
    )
    from src.triage.features import (
        TIERS,
        build_feature_matrix,
        load_blood_panel_file,
    )
    from src.triage.model import TriageModel
else:
    from .cascade import (
        TierPolicy,
        compare_with_test_everyone,
        derive_tier_thresholds,
        simulate_cascade,
    )
    from .features import (
        TIERS,
        build_feature_matrix,
        load_blood_panel_file,
    )
    from .model import TriageModel


#: The confirmatory test's operating characteristics. PATHFINDER 2
#: (Nabavizadeh N, et al., Nat Med 32(10):3760, 2026): specificity 99.6%,
#: sensitivity 39.3% of cancers diagnosed within a year, 13.6-21.4% at
#: stage I, 60.3% of positives confirmed as cancer. These are the numbers
#: the economics are run at; they are not this repository's measurements.
CONFIRMATORY_SENSITIVITY = 0.393
CONFIRMATORY_SPECIFICITY = 0.996

#: The prices the economics use. 2026 US Medicare Clinical Laboratory Fee
#: Schedule for the lab work; the published self-pay list price for the
#: multi-cancer test.
COST_CBC_USD = 8.00
COST_CMP_USD = 10.56
COST_CONFIRMATORY_USD = 949.00

#: The Hong Kong public system charges eligible persons nothing for the
#: basic blood items, so the gate's marginal cost there is the
#: venipuncture alone and the economics are run a second time with the
#: laboratory at zero.
COST_CBC_HK_PUBLIC_USD = 0.00
COST_CMP_HK_PUBLIC_USD = 0.00


def _fit(tier: int, X, y, feature_names, seeds: int, weights=None):
    model = TriageModel(n_seeds=seeds, n_splits=5).fit(
        X, y, feature_names=feature_names, sample_weight=weights)
    return model


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cohort", required=True,
                        help="Blood-panel file in the contract's format")
    parser.add_argument("--out", default=None,
                        help="Write the JSON report here")
    parser.add_argument("--seeds", type=int, default=5)
    parser.add_argument("--cycles", type=int, default=4,
                        help="How many two-year cycles the cohort pools; "
                             "the survey weights are divided by this "
                             "(default 4)")
    parser.add_argument("--target-specificity", type=float, default=0.95)
    args = parser.parse_args(argv)

    records = load_blood_panel_file(args.cohort)
    y = np.asarray([record["label"] for record in records], dtype=int)

    # --- the survey weights ---------------------------------------------
    # NHANES is a complex survey: some groups are over-sampled and carry
    # more weight. An unweighted fit answers a question about the sample
    # rather than about the population the sample stands for, so the
    # weights are applied when they are in the file.
    #
    # The division by the number of cycles is the CDC's own rule for
    # combining two-year cycles: each cycle's two-year weight expands its
    # sample to that cycle's population, so a pooled estimate divides by
    # the number of cycles combined (the 2017-March 2020 continuous file
    # applies the same correction inside its own weights).
    weights = None
    weight_note = "no survey weights in the file; every estimate is unweighted"
    strata = None
    psu = None
    if "mec_weight" in records[0]:
        raw = np.asarray(
            [float(record.get("mec_weight") or 0.0) for record in records])
        if raw.sum() > 0:
            cycles = args.cycles
            weights = raw / cycles
            weight_note = (
                f"WTMEC2YR divided by {cycles} two-year cycles, the CDC's "
                "rule for combining cycles. MEC weights, because the blood "
                "was drawn at the MEC exam."
            )
    if "strata" in records[0] and "psu" in records[0]:
        strata = np.asarray([str(record.get("strata")) for record in records])
        psu = np.asarray([str(record.get("psu")) for record in records])

    def _design_ci(mask, label_text):
        """A design-based interval for a group's cancer rate."""
        if weights is None or strata is None:
            return None
        from src.triage.stats import design_based_proportion_ci
        try:
            return design_based_proportion_ci(
                y[mask], strata[mask], psu[mask], weights[mask])
        except ValueError:
            return None

    report: dict = {
        "cohort": {
            "path": os.path.abspath(args.cohort),
            "n": len(y),
            "n_pos": int((y == 1).sum()),
            "prevalence": float(y.mean()),
        },
        "survey_weights": {
            "applied": weights is not None,
            "note": weight_note,
        },
        "confirmatory_test": {
            "sensitivity": CONFIRMATORY_SENSITIVITY,
            "specificity": CONFIRMATORY_SPECIFICITY,
            "cost_usd": COST_CONFIRMATORY_USD,
            "source": (
                "PATHFINDER 2 (Nabavizadeh N, et al., Nat Med 32(10):3760, "
                "2026); published self-pay list price for the multi-cancer "
                "early detection test. These are the literature's numbers, "
                "not this repository's measurements."
            ),
        },
        "instruments": {},
    }

    # --- true-confound controls -------------------------------------------
    # The headline AUC has to be read against what the demographics
    # already know. Cancer mortality is steeply age-dependent, so a model
    # that carries age can look excellent for reasons that have nothing
    # to do with the blood panel. These baselines are the control.
    controls: dict = {}
    for name, columns in (
        ("age_only", ["age"]),
        ("sex_only", ["sex_male"]),
        ("age_and_sex", ["age", "sex_male"]),
        ("cbc_analyses_only", ["hemoglobin", "red_cell_count", "rdw",
                                "nlr", "siri"]),
    ):
        Xc, names_c = build_feature_matrix(records, columns)
        control = TriageModel(n_seeds=args.seeds, n_splits=5).fit(
            Xc, y, feature_names=names_c, sample_weight=weights)
        controls[name] = {
            "features": columns,
            "auc_mean": control.report_["auc_mean"],
            "auc_std": control.report_["auc_std"],
            "weighted_auc": (
                control.report_["weighted"]["auc"]
                if control.report_.get("weighted") else None
            ),
        }
        print(f"[validation] control {name}: AUC "
              f"{control.report_['auc_mean']:.4f}", file=sys.stderr)
    report["confound_controls"] = controls

    fitted: dict[int, TriageModel] = {}
    for tier_index in (1, 2):
        tier = TIERS[tier_index]
        X, feature_names = build_feature_matrix(records, tier.features)
        model = _fit(tier_index, X, y, feature_names, args.seeds, weights)
        fitted[tier_index] = model
        pooled = model.report_["pooled_oof"]
        gate = model.report_["confidence_gate"]
        report["instruments"][tier.name] = {
            "features": list(tier.features),
            "auc_mean": model.report_["auc_mean"],
            "auc_std": model.report_["auc_std"],
            "per_seed_auc": [entry["auc"] for entry in model.report_["per_seed_auc"]],
            "pooled_oof": {
                key: value for key, value in pooled.items()
                if key != "reliability_table"
            },
            "confidence_gate": {
                "passed": gate["passed"],
                "reason": gate["reason"],
                "confidence_ece": gate["confidence_ece"],
                "overall_gap": gate["overall_gap"],
                "bins": gate["bins"],
            },
            "feature_ranking": model.report_["feature_ranking"],
            "weighted": model.report_.get("weighted"),
        }
        print(
            f"[validation] {tier.name}: AUC {model.report_['auc_mean']:.4f} "
            f"+/- {model.report_['auc_std']:.4f} | confidence gate "
            f"{'PASS' if gate['passed'] else 'FAIL'}",
            file=sys.stderr,
        )

    auc_first = report["instruments"][TIERS[1].name]["auc_mean"]
    auc_second = report["instruments"][TIERS[2].name]["auc_mean"]
    age_only = controls["age_only"]["auc_mean"]
    age_sex = controls["age_and_sex"]["auc_mean"]
    report["confound_controls"]["what_the_blood_panel_adds_over_age"] = {
        "age_only_auc": age_only,
        "age_and_sex_auc": age_sex,
        "tier1_auc": auc_first,
        "tier1_gain_over_age_and_sex": auc_first - age_sex,
        "cbc_analyses_alone_auc": controls["cbc_analyses_only"]["auc_mean"],
        "note": (
            "The headline AUC is a number about the cohort's age structure "
            "as much as about the blood panel. These controls say which "
            "part of it the blood panel is responsible for."
        ),
    }

    weighted_block = {
        name: inst.get("weighted") for name, inst in
        report["instruments"].items() if inst.get("weighted")
    }
    weighted_deltas = {}
    for name, block in weighted_block.items():
        weighted_deltas[name] = block["auc"]
    report["second_draw_worth"] = {
        "delta_auc": auc_second - auc_first,
        "weighted_delta_auc": (
            weighted_deltas.get("tier2_cbc_cmp", 0.0)
            - weighted_deltas.get("tier1_cbc", 0.0)
            if weighted_deltas else None
        ),
        "cost_usd": COST_CMP_USD,
        "usd_per_auc_point": (
            COST_CMP_USD / (auc_second - auc_first)
            if auc_second > auc_first else None
        ),
        "note": (
            "The same cohort, the same protocol, the same seeds: the only "
            "difference between the two instruments is the chemistry panel."
        ),
    }
    print(
        f"[validation] the second draw buys {auc_second - auc_first:+.4f} AUC "
        f"for ${COST_CMP_USD:.2f}",
        file=sys.stderr,
    )

    # --- the cascade economics -------------------------------------------
    tier1 = fitted[1]
    X1, names1 = build_feature_matrix(records, TIERS[1].features)
    # Out-of-fold probabilities: the economics must not be run on the
    # model's own in-sample scores.
    oof = _out_of_fold(tier1, X1, y, names1, args.seeds, weights)
    derived = derive_tier_thresholds(y, oof)
    policy = TierPolicy(
        discharge_threshold=derived["discharge_threshold"],
        confirm_threshold=derived["confirm_threshold"])
    report["derived_thresholds"] = derived
    print(
        f"[validation] thresholds derived from this cohort's own scores: "
        f"discharge < {derived['discharge_threshold']:.4f} (discharged group's "
        f"cancer rate {derived['discharged_group_cancer_rate']:.4f}), confirm "
        f">= {derived['confirm_threshold']:.4f} (confirmed group's cancer rate "
        f"{derived['confirmed_group_cancer_rate']:.4f}); the PPV target was "
        f"{'reachable' if derived['ppv_target_reachable'] else 'NOT reachable'}",
        file=sys.stderr,
    )
    tiers_available = np.ones(len(y), dtype=int)
    economics: dict = {}
    for label, cost_cbc, cost_cmp in (
        ("us_medicare", COST_CBC_USD, COST_CMP_USD),
        ("hk_public", COST_CBC_HK_PUBLIC_USD, COST_CMP_HK_PUBLIC_USD),
    ):
        cascade = simulate_cascade(
            y, oof, tiers_available, policy,
            cost_tier1=cost_cbc, cost_tier2=cost_cmp,
            cost_confirmatory=COST_CONFIRMATORY_USD,
            confirmatory_sensitivity=CONFIRMATORY_SENSITIVITY,
            confirmatory_specificity=CONFIRMATORY_SPECIFICITY,
            sample_weight=weights,
        )
        everyone = compare_with_test_everyone(
            y, COST_CONFIRMATORY_USD,
            confirmatory_sensitivity=CONFIRMATORY_SENSITIVITY,
            confirmatory_specificity=CONFIRMATORY_SPECIFICITY,
            sample_weight=weights,
        )
        economics[label] = {"cascade": cascade, "test_everyone": everyone}
        print(
            f"[validation] {label}: the gate sends "
            f"{cascade['confirmatory_fraction']:.3f} of the cohort to the "
            f"confirmatory test (testing everyone would send 1.000) and "
            f"keeps {cascade['cancers_detected']:.0f} of "
            f"{everyone['cancers_detected']:.0f} expected detections "
            f"(weighted units: {cascade['weighted']})",
            file=sys.stderr,
        )
    report["economics"] = economics

    # --- design-based intervals for the rates the gate rests on ----------
    design_intervals = {
        "prevalence": _design_ci(
            np.ones(len(y), dtype=bool), "prevalence"),
    }
    if strata is not None:
        discharged = oof < derived["discharge_threshold"]
        confirmed = oof >= derived["confirm_threshold"]
        design_intervals["discharged_group"] = _design_ci(
            discharged, "discharged group")
        design_intervals["confirmed_group"] = _design_ci(
            confirmed, "confirmed group")
    report["design_based_intervals"] = design_intervals
    for name, block in design_intervals.items():
        if block:
            print(
                f"[validation] design-based {name}: "
                f"{block['proportion']:.5f} "
                f"(95% CI {block['ci_low']:.5f} to {block['ci_high']:.5f}, "
                f"{block['n_strata_used']} strata, {block['n_psu']} PSUs)",
                file=sys.stderr,
            )
    for name, inst in report["instruments"].items():
        if inst.get("weighted"):
            report.setdefault("weighted_instruments", {})[name] = inst["weighted"]

    payload = json.dumps(report, indent=2, default=float)
    if args.out:
        with open(args.out, "w", encoding="utf-8") as handle:
            handle.write(payload + "\n")
        print(f"[validation] wrote {args.out}", file=sys.stderr)
    else:
        print(payload)
    return 0


def _out_of_fold(model: TriageModel, X, y, feature_names, seeds: int,
                 weights=None):
    """Pooled out-of-fold probabilities, for the economics.

    The cascade's decisions have to come from scores the model has not
    seen, or the economics would be measured on the model's own
    confidence in itself.
    """
    from src.triage.model import _decision_function, _stratified_splits
    from src.triage.selection import apply_medians, fit_medians

    scores = np.zeros(len(y), dtype=float)
    for seed in range(model.seed, model.seed + seeds):
        splits = _stratified_splits(X, y, model.n_splits, seed)
        seed_scores = np.zeros(len(y), dtype=float)
        for train_idx, test_idx in splits:
            fold = model._fit_fold(
                X[train_idx], y[train_idx], X[test_idx], seed,
                w_tr=(None if weights is None else weights[train_idx]))
            seed_scores[test_idx] = fold["p"]
        scores += seed_scores
    return scores / seeds


if __name__ == "__main__":
    sys.exit(main())
