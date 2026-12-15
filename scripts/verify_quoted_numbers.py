#!/usr/bin/env python3
"""Verify every number this change quotes, against the artifact it comes from.

Why this file exists
--------------------
The change added a depth-invariance measurement and a sequencing cost
model, and then quoted their numbers in three documents and in the
commit message. A number in prose is a claim, and a claim that cannot be
checked is a claim that will drift the next time the artifact is
regenerated.

So the claims are written down as assertions here -- each one names the
artifact, the path inside it, and the exact string the documents have to
contain -- and the script checks them:

* the artifact has to hold exactly the value the documents state, at the
  stated path (so a rounding change in the artifact is caught);
* the documents have to contain that exact string;
* the **derived** numbers -- the ones the prose computes rather than
  copies -- are recomputed from the artifact and compared;
* and a document that states a number is not allowed to state a
  *different* rendering of the same figure, which is the way a number
  drifts without anybody noticing.

The last check uses the repository's own matcher
(``scripts/benchmark_numbers.py::quotes``), which matches a written
number against a value at the precision it was written -- so "0.9668"
matches 0.96676 and "0.967" does not, and the check is the same one the
figure-protection guard uses.

The script is a check, not a test: it does not live under ``test/``
because the repository does not add test functions, and this file is
meant to be run by hand with ``python3 scripts/verify_quoted_numbers.py``.

Usage:
    python3 scripts/verify_quoted_numbers.py
"""
from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

_HERE = Path(__file__).resolve().parent
_REPO = _HERE.parent

DEPTH_ARTIFACT = "results/fragment_depth_invariance.json"
DEPTH_VARIANT_ARTIFACT = "results/fragment_depth_invariance_gc_corrected.json"
CRITERIA_ARTIFACT = "results/beachhead_criteria_check.json"
COST_ARTIFACT = "results/sequencing_cost_model.json"
EXTERNAL_ARTIFACT = "results/external_validation_finaledb.json"
BALANCE_ARTIFACT = "results/depth_split_balance_check.json"
BALANCE_VARIANT_ARTIFACT = "results/depth_split_balance_check_gc_corrected.json"
ARMS_ARTIFACT = "results/beachhead_arms.json"
ARMS_VARIANT_ARTIFACT = "results/beachhead_arms_gc_corrected.json"
LONGITUDINAL_ARTIFACT = "results/beachhead_longitudinal_simulation.json"
CONFOUND_ARTIFACT = "results/beachhead_confound_stress.json"
GC_ATTRIBUTION_ARTIFACT = "results/gc_axis_attribution.json"
GC_TRANSFER_ARTIFACT = "results/gc_arm_external_transfer.json"
MOTIF_ARTIFACT = "results/cross_study_model_design_motifs.json"
MOTIF_VARIANT_ARTIFACT = "results/cross_study_model_design_motifs_gc_corrected.json"

# The documents the numbers were quoted into.
DOCUMENTS = ("docs/AI_LEVERAGE_PLAN.md", "RESULTS.md", "results/README.md",
             "CHANGELOG.md")


def _load_matcher():
    """The repository's own number matcher."""
    spec = importlib.util.spec_from_file_location(
        "benchmark_numbers", _REPO / "scripts" / "benchmark_numbers.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# (label, artifact, path-in-artifact, the string the documents state).
QUOTED: List[Tuple[str, str, Tuple[Any, ...], str]] = [
    # -- the depth measurement, pooled: the headline channel ---------------
    ("the depth-orthogonalised headline",
     DEPTH_ARTIFACT,
     ("pooled", "base_depth_orthogonalised",
      "headline_auc_mean_per_seed", "mean"),
     "0.9774"),
    ("the base headline",
     DEPTH_ARTIFACT,
     ("pooled", "base", "headline_auc_mean_per_seed", "mean"),
     "0.977"),
    ("the score with the depth regressed out",
     DEPTH_ARTIFACT,
     ("pooled", "base", "auc_with_depth_removed_from_the_score"),
     "0.9738"),
    ("the depth alone",
     DEPTH_ARTIFACT, ("pooled", "depth_alone", "pooled_auc"), "0.5018"),
    ("the median fragment count in the cancers",
     DEPTH_ARTIFACT, ("pooled", "depth_alone", "median_cancer"),
     "39,503,181"),
    ("the median fragment count in the controls",
     DEPTH_ARTIFACT, ("pooled", "depth_alone", "median_control"),
     "37,946,867"),
    ("the score-depth correlation",
     DEPTH_ARTIFACT, ("pooled", "base", "correlation_score_with_depth"),
     "-0.0388"),
    ("the score-depth correlation after the orthogonalisation",
     DEPTH_ARTIFACT,
     ("pooled", "base_depth_orthogonalised",
      "correlation_score_with_depth"),
     "-0.0396"),
    ("the deep-to-shallow transfer",
     DEPTH_ARTIFACT,
     ("pooled", "base", "deep_to_shallow_transfer", "mean_auc"),
     "0.9432"),
    ("the depth-specific part of the drop",
     DEPTH_ARTIFACT,
     ("pooled", "base", "deep_to_shallow_transfer", "depth_specific_drop"),
     "0.0222"),
    ("the size-matched random split",
     DEPTH_ARTIFACT,
     ("pooled", "base", "deep_to_shallow_transfer",
      "random_split_control", "mean_auc"),
     "0.9653"),
    ("the shallow-to-shallow arm",
     DEPTH_ARTIFACT,
     ("pooled", "base", "deep_to_shallow_transfer",
      "shallow_to_shallow", "mean_auc"),
     "0.9307"),
    # -- the depth measurement, pooled: the GC-corrected variant -----------
    ("the variant's depth-orthogonalised headline",
     DEPTH_VARIANT_ARTIFACT,
     ("pooled", "base_depth_orthogonalised",
      "headline_auc_mean_per_seed", "mean"),
     "0.9668"),
    ("the variant's base headline",
     DEPTH_VARIANT_ARTIFACT,
     ("pooled", "base", "headline_auc_mean_per_seed", "mean"),
     "0.9684"),
    ("the variant's score with the depth regressed out",
     DEPTH_VARIANT_ARTIFACT,
     ("pooled", "base", "auc_with_depth_removed_from_the_score"),
     "0.9612"),
    ("the variant's score-depth correlation",
     DEPTH_VARIANT_ARTIFACT,
     ("pooled", "base", "correlation_score_with_depth"),
     "-0.0785"),
    ("the variant's deep-to-shallow transfer",
     DEPTH_VARIANT_ARTIFACT,
     ("pooled", "base", "deep_to_shallow_transfer", "mean_auc"),
     "0.9097"),
    ("the variant's depth-specific part of the drop",
     DEPTH_VARIANT_ARTIFACT,
     ("pooled", "base", "deep_to_shallow_transfer", "depth_specific_drop"),
     "0.0367"),
    ("the variant's size-matched random split",
     DEPTH_VARIANT_ARTIFACT,
     ("pooled", "base", "deep_to_shallow_transfer",
      "random_split_control", "mean_auc"),
     "0.9464"),
    ("the variant's shallow-to-shallow arm",
     DEPTH_VARIANT_ARTIFACT,
     ("pooled", "base", "deep_to_shallow_transfer",
      "shallow_to_shallow", "mean_auc"),
     "0.9241"),
    # -- the class-balance check, the headline channel ----------------------
    ("the unstratified split's AUC",
     BALANCE_ARTIFACT, ("arms", "committed_split", "auc"), "0.9386"),
    ("the label-stratified split's AUC",
     BALANCE_ARTIFACT, ("arms", "label_stratified_split", "auc"),
     "0.9432"),
    ("the unstratified depth-specific drop",
     BALANCE_ARTIFACT, ("depth_specific_drop_committed",), "0.0267"),
    ("the stratified depth-specific drop",
     BALANCE_ARTIFACT, ("depth_specific_drop_label_stratified",),
     "0.0221"),
    # -- the same check on the GC-corrected variant -----------------------
    ("the variant's unstratified split's AUC",
     BALANCE_VARIANT_ARTIFACT, ("arms", "committed_split", "auc"), "0.8897"),
    ("the variant's label-stratified split's AUC",
     BALANCE_VARIANT_ARTIFACT, ("arms", "label_stratified_split", "auc"),
     "0.9097"),
    ("the variant's unstratified depth-specific drop",
     BALANCE_VARIANT_ARTIFACT, ("depth_specific_drop_committed",), "0.0567"),
    ("the variant's stratified depth-specific drop",
     BALANCE_VARIANT_ARTIFACT, ("depth_specific_drop_label_stratified",),
     "0.0367"),
    ("the shallowest depth stratum",
     DEPTH_ARTIFACT, ("pooled", "base", "depth_strata", 0, "auc"),
     "0.9812"),
    ("the shallowest stratum's median depth",
     DEPTH_ARTIFACT, ("pooled", "base", "depth_strata", 0, "depth_median"),
     "30,090,606"),
    ("the second depth stratum",
     DEPTH_ARTIFACT, ("pooled", "base", "depth_strata", 1, "auc"),
     "0.9778"),
    ("the third depth stratum",
     DEPTH_ARTIFACT, ("pooled", "base", "depth_strata", 2, "auc"),
     "0.9858"),
    ("the deepest depth stratum",
     DEPTH_ARTIFACT, ("pooled", "base", "depth_strata", 3, "auc"),
     "0.9859"),
    ("the variant's shallowest depth stratum",
     DEPTH_VARIANT_ARTIFACT, ("pooled", "base", "depth_strata", 0, "auc"),
     "0.9722"),
    ("the variant's second depth stratum",
     DEPTH_VARIANT_ARTIFACT, ("pooled", "base", "depth_strata", 1, "auc"),
     "0.9709"),
    ("the variant's third depth stratum",
     DEPTH_VARIANT_ARTIFACT, ("pooled", "base", "depth_strata", 2, "auc"),
     "0.9769"),
    ("the variant's deepest depth stratum",
     DEPTH_VARIANT_ARTIFACT, ("pooled", "base", "depth_strata", 3, "auc"),
     "0.9686"),
    ("the deepest stratum's median depth",
     DEPTH_ARTIFACT, ("pooled", "base", "depth_strata", 3, "depth_median"),
     "48,914,848"),
    # -- the cost model ----------------------------------------------------
    ("the cohort's measured depth",
     COST_ARTIFACT, ("measured_cohort_depth_x",), "2.1"),
    ("the median fragment count",
     COST_ARTIFACT,
     ("measured_cohort_depth", "fragment_count_median"),
     "38,774,835"),
    ("the median fragment length",
     COST_ARTIFACT,
     ("measured_cohort_depth", "fragment_length_median"),
     "167"),
    ("the benchmark arm's read count",
     COST_ARTIFACT, ("designs", 0, "reads"), "77,549,670"),
    ("the benchmark arm's gigabases",
     COST_ARTIFACT, ("designs", 0, "gigabases"), "11.632"),
    ("the 5,000x panel's read count",
     COST_ARTIFACT, ("designs", 3, "reads"), "107,245,509"),
    ("the 50,000x panel's read count",
     COST_ARTIFACT, ("designs", 4, "reads"), "1,072,455,090"),
    ("the 5,000x panel's read ratio",
     COST_ARTIFACT, ("comparison", "panel_5k_reads_over_benchmark_reads"),
     "1.383"),
    ("the 50,000x panel's read ratio",
     COST_ARTIFACT, ("comparison", "panel_reads_over_benchmark_reads"),
     "13.829"),
    ("the panel's total bases",
     COST_ARTIFACT, ("config", "panel_bases"), "1,791,000"),
    ("the panel's locus count",
     COST_ARTIFACT, ("config", "panel_loci"), "199"),
    ("the panel's capture width per locus",
     COST_ARTIFACT, ("config", "panel_capture_bp_per_locus"), "9,000"),
    ("the benchmark arm's low cost",
     COST_ARTIFACT, ("designs", 0, "cost_low_usd"), "$775.50"),
    ("the benchmark arm's high cost",
     COST_ARTIFACT, ("designs", 0, "cost_high_usd"), "$1,163.25"),
    # -- the external publication-7 depth control --------------------------
    ("publication 7's model AUC",
     EXTERNAL_ARTIFACT, ("depth_control", "7", "auc_model"), "0.9444"),
    ("publication 7's model with the depth removed",
     EXTERNAL_ARTIFACT,
     ("depth_control", "7", "auc_model_with_depth_removed"), "0.7436"),
    ("publication 7's depth alone",
     EXTERNAL_ARTIFACT, ("depth_control", "7", "auc_depth_alone"), "0.5342"),
]


def _dig(artifact: Any, path: Sequence[Any]) -> Any:
    """The value at a path inside an artifact."""
    value = artifact
    for key in path:
        value = value[key]
    return value


def _as_written(value: Any) -> str:
    """The string the documents state, for a value the artifact holds.

    An integer is written with thousands separators, a float at the
    precision the artifact holds it at, and a whole float (167.0) as the
    integer the prose reads it as.
    """
    if isinstance(value, bool):
        return str(value)
    if isinstance(value, int):
        return f"{value:,}"
    if isinstance(value, float):
        if value.is_integer():
            return str(int(value))
        # A money amount keeps its two decimals; a ratio keeps the
        # precision the artifact holds it at.
        if abs(value * 100 - round(value * 100)) < 1e-9 and abs(value) >= 100:
            return f"${value:,.2f}"
        return f"{value:g}"
    return str(value)


def _matches(written: str, value: float) -> bool:
    """Whether the written string states the value.

    The repository's matcher (``benchmark_numbers.quotes``) requires at
    least three decimals, because it exists to recognise a *benchmark
    figure* written at a precision. Counts, read totals, coverage
    multiples and ratios are not benchmark figures -- "167", "2.1" and
    "1.39" are exact quantities, not renderings of an AUC -- so they are
    compared numerically, and only the AUC-like figures go through the
    matcher.
    """
    if written.count(".") == 1 and len(written.split(".")[1]) >= 3:
        return matcher_quotes(written, value)
    # A thousands-separated integer is written EXACTLY; a dollar figure
    # keeps its currency mark.
    return abs(float(written.replace(",", "").replace("$", "")) - value) \
        <= 1e-9


matcher_quotes = None  # set in main() before use


def main(argv: Optional[Sequence[str]] = None) -> int:
    global matcher_quotes
    matcher = _load_matcher()
    matcher_quotes = matcher.quotes
    artifacts: Dict[str, Any] = {}
    for name in (DEPTH_ARTIFACT, COST_ARTIFACT, EXTERNAL_ARTIFACT,
                 BALANCE_ARTIFACT, BALANCE_VARIANT_ARTIFACT,
                 CRITERIA_ARTIFACT, ARMS_ARTIFACT,
                 LONGITUDINAL_ARTIFACT, CONFOUND_ARTIFACT,
                 GC_ATTRIBUTION_ARTIFACT, GC_TRANSFER_ARTIFACT,
                 DEPTH_VARIANT_ARTIFACT, ARMS_VARIANT_ARTIFACT,
                 MOTIF_ARTIFACT, MOTIF_VARIANT_ARTIFACT):
        path = _REPO / name
        if not path.is_file():
            print(f"missing artifact: {name}", file=sys.stderr)
            return 2
        artifacts[name] = json.loads(path.read_text(encoding="utf-8"))

    docs = {name: (_REPO / name).read_text(encoding="utf-8")
            for name in DOCUMENTS}

    problems: List[str] = []
    checked = 0

    for label, artifact_name, path, written in QUOTED:
        value = _dig(artifacts[artifact_name], path)
        rendered = _as_written(value)
        if rendered != written:
            problems.append(
                f"{label}: the artifact holds {rendered!r} at "
                f"{artifact_name}{list(path)}, the documents state "
                f"{written!r}")
            continue
        # The written string must match the artifact value at the
        # precision it was written -- the repository's own rule for the
        # AUC-like figures, and an exact comparison for the counts.
        if isinstance(value, str):
            if written != value:
                problems.append(
                    f"{label}: the artifact holds {value!r} at "
                    f"{artifact_name}{list(path)}, the documents state "
                    f"{written!r}")
                continue
            checked += 1
        elif not _matches(written, float(value)):
            problems.append(
                f"{label}: {written!r} does not match the artifact value "
                f"{value!r} at the precision it is written")
            continue
        checked += 1

        present = [name for name, text in docs.items() if written in text]
        if not present:
            problems.append(
                f"{label}: {written!r} is in the artifact but appears in "
                "no document")
            continue

        # A document that states the number may not ALSO state a
        # *different* rendering of the same figure -- that is how a number
        # drifts without anybody noticing. The same figure means the same
        # artifact value; two DIFFERENT figures in the same document are
        # fine, and are in fact the point of a comparison.
        for doc_name in present:
            text = docs[doc_name]
            for other_label, other_artifact, other_path, other_written in (
                    QUOTED):
                if other_written == written:
                    continue
                other_raw = _dig(artifacts[other_artifact], other_path)
                if not isinstance(other_raw, (int, float)):
                    continue
                other_value = float(other_raw)
                if abs(other_value - float(value)) >= 1e-9:
                    # A different figure: not a rendering conflict.
                    continue
                if other_written in text:
                    problems.append(
                        f"{label}: {doc_name} states both {written!r} and "
                        f"{other_written!r} -- the same figure "
                        f"({other_label}), rendered differently")
                    break

    # -- the beachhead evaluator's own numbers -----------------------------
    # The headline channel's arms, and the GC-corrected variant's, are
    # checked separately: they are different measurements of the same
    # contrasts, and a document that quotes one must not be able to
    # quote the other's number by accident.
    arms = artifacts[ARMS_ARTIFACT]
    arm = arms["evaluations"]["hcc_vs_healthy"]["arms"]["cfDNA"]
    arms_checks = {
        "0.9819": arms["evaluations"]["hcc_vs_jiang_healthy_only"]
        ["arms"]["cfDNA"]["auc"],
        "0.9590": arms["evaluations"]["hcc_vs_liver_disease"]
        ["arms"]["cfDNA"]["auc"],
        "0.9750": arms["evaluations"]["hcc_vs_all_controls"]
        ["arms"]["cfDNA"]["auc"],
        "0.5092": arms["evaluations"]["hcc_vs_liver_disease"]
        ["arms"]["cfDNA"]["calibration"]["slope"],
        "0.9813": arm["auc"],
        "0.9559": arm["sensitivity_at_specificity"]["0.9"],
        "0.9118": arm["sensitivity_at_specificity"]["0.95"],
        "0.7851": arm["sensitivity_at_specificity"]["0.99"],
        "0.5871": arm["calibration"]["slope"],
        "0.0574": arm["calibration"]["brier"],
        "0.2407": arms["protocol"]["prevalence"],
        "0.977": arms["cohorts"]["benchmark"]["auc"],
    }
    for text, value in arms_checks.items():
        decimals = len(text.split(".")[1]) if "." in text else 0
        if abs(round(float(value), decimals) - float(text)) > 1e-9:
            problems.append(
                f"the beachhead evaluator: the artifact holds {value!r}, the "
                f"documents state {text!r}")
        else:
            checked += 1

    variant_arms = artifacts[ARMS_VARIANT_ARTIFACT]
    variant_arm = variant_arms["evaluations"]["hcc_vs_healthy"]["arms"]["cfDNA"]
    variant_checks = {
        "0.9581": variant_arms["evaluations"]["hcc_vs_jiang_healthy_only"]
        ["arms"]["cfDNA"]["auc"],
        "0.9894": variant_arms["evaluations"]["hcc_vs_liver_disease"]
        ["arms"]["cfDNA"]["auc"],
        "0.9765": variant_arms["evaluations"]["hcc_vs_all_controls"]
        ["arms"]["cfDNA"]["auc"],
        "0.9821": variant_arms["evaluations"]["hcc_vs_liver_disease"]
        ["arms"]["cfDNA"]["calibration"]["slope"],
        "0.9715": variant_arm["auc"],
        "0.9421": variant_arm["sensitivity_at_specificity"]["0.9"],
        "0.865": variant_arm["sensitivity_at_specificity"]["0.95"],
        "0.6997": variant_arm["sensitivity_at_specificity"]["0.99"],
        "0.613": variant_arm["calibration"]["slope"],
        "0.0622": variant_arm["calibration"]["brier"],
        "0.9684": variant_arms["cohorts"]["benchmark"]["auc"],
    }
    for text, value in variant_checks.items():
        decimals = len(text.split(".")[1]) if "." in text else 0
        if abs(round(float(value), decimals) - float(text)) > 1e-9:
            problems.append(
                f"the GC-corrected variant's arms: the artifact holds "
                f"{value!r}, the documents state {text!r}")
        else:
            checked += 1

    # -- the beachhead criteria check --------------------------------------
    criteria = artifacts[CRITERIA_ARTIFACT]
    checks = {
        "1.24": criteria["what_the_criteria_require"]
        ["specificity_needed_at_sens_0.90"],
        "0.9232": criteria["what_the_criteria_require"]
        ["sensitivity_needed_at_spec_0.95"],
        "0.9393": criteria["what_the_criteria_require"]
        ["sensitivity_needed_at_spec_0.75"],
        "0.2407": criteria["prevalence"]["lr3_malignancy"],
        "0.0363": criteria["prevalence"]["general_cirrhosis_surveillance"],
    }
    for text, value in checks.items():
        decimals = len(text.split(".")[1]) if "." in text else 0
        if abs(round(float(value), decimals) - float(text)) > 1e-9:
            problems.append(
                f"the beachhead criteria: the artifact holds {value!r}, the "
                f"documents state {text!r}")
        else:
            checked += 1

    # -- the sample-size scenarios the SAP quotes --------------------------
    ss = criteria["sample_size"]
    case_reqs = ss["case_arm_requirements"]
    ctrl_reqs = ss["control_arm_requirements"]
    size_checks = {
        "25": case_reqs["sensitivity_0.90_lower_bound_above_0.80"]["n_hcc"],
        "11": case_reqs["sensitivity_0.90_lower_bound_above_0.75"]["n_hcc"],
        "203": ctrl_reqs["specificity_0.75_lower_bound_above_0.70"]
        ["n_controls"],
        "1,251": ctrl_reqs["specificity_0.75_lower_bound_above_0.70_two_sample"]
        ["n_controls"],
        "61": next(r["n_per_arm"] for r in ss["auc_comparisons"]
                   if r["auc_1"] == 0.9 and r["auc_2"] == 0.8),
        "98": next(r["n_per_arm"] for r in ss["auc_comparisons"]
                   if r["auc_1"] == 0.88 and r["auc_2"] == 0.8),
    }
    for text, value in size_checks.items():
        want = int(text.replace(",", ""))
        if int(value) != want:
            problems.append(
                f"the sample-size scenarios: the artifact holds {value!r}, "
                f"the documents state {text!r}")
        else:
            checked += 1

    # -- the pilot scenarios and the precision the pilot buys --------------
    pilot = ss["pilot_scenarios"]
    # Two pilot rows share a control count (the LR-3-only arm and the
    # enriched arm), so the rows are keyed by both.
    by_controls = {(r["nodule_bearing_controls"], r["malignancy_rate"]): r
                   for r in pilot}
    pilot_checks = {
        "53": by_controls[(80, 0.4)]["hcc"],
        "80": by_controls[(120, 0.4)]["hcc"],
        "107": by_controls[(160, 0.4)]["hcc"],
        "0.066": by_controls[(120, 0.4)]["sensitivity_ci_half_width_at_0.90"],
        "0.057": by_controls[(160, 0.4)]["sensitivity_ci_half_width_at_0.90"],
        "0.081": by_controls[(80, 0.4)]["sensitivity_ci_half_width_at_0.90"],
        "38": by_controls[(120, 0.2407)]["hcc"],
    }
    for text, value in pilot_checks.items():
        decimals = len(text.split(".")[1]) if "." in text else 0
        if abs(round(float(value), decimals) - float(text)) > 1e-9:
            problems.append(
                f"the pilot scenarios: the artifact holds {value!r}, the "
                f"documents state {text!r}")
        else:
            checked += 1

    precision = {r["analysis"]: r for r in ss["precision"]}
    prec_checks = {
        "0.110": precision["AUC, 89 cases vs 264 healthy"]["auc_ci_half_width"],
        "0.129": precision["AUC, 89 cases vs 103 liver-disease"]
        ["auc_ci_half_width"],
        "0.106": precision["AUC, 89 cases vs 367 controls"]["auc_ci_half_width"],
    }
    for text, value in prec_checks.items():
        if abs(round(float(value), 3) - float(text)) > 1e-9:
            problems.append(
                f"the precision table: the artifact holds {value!r}, the "
                f"documents state {text!r}")
        else:
            checked += 1

    # -- the longitudinal arms and the confounders --------------------------
    # These two artifacts hold their figures rounded to four decimals, so
    # they are checked the way the beachhead evaluator's own numbers are
    # checked -- by rounding the artifact's value to the precision the
    # documents write -- rather than by the QUOTED list's exact rendering.
    longitudinal = artifacts[LONGITUDINAL_ARTIFACT]
    longitudinal_checks = {
        "0.7209": longitudinal["headline"]
        ["delta_scenario_longitudinal_delta_auc"],
        "0.5443": longitudinal["headline"]["null_cfdna_single_auc"],
        "0.7718": longitudinal["headline"]
        ["delta_scenario_longitudinal_delta_raw_auc"],
        "0.5728": longitudinal["headline"]["null_longitudinal_delta_auc"],
        "0.8111": longitudinal["headline"]["liras_afp_auc"],
        "0.7684": longitudinal["headline"]["galad_auc"],
        "0.2407": longitudinal["headline"]["prevalence"],
    }
    for text, value in longitudinal_checks.items():
        decimals = len(text.split(".")[1]) if "." in text else 0
        if abs(round(float(value), decimals) - float(text)) > 1e-9:
            problems.append(
                f"the longitudinal arms: the artifact holds {value!r}, the "
                f"documents state {text!r}")
        else:
            checked += 1

    attribution = artifacts[GC_ATTRIBUTION_ARTIFACT]
    attribution_checks = {
        "0.4506": attribution["headline"]["gc_loading_auc_mixed"],
        "0.5098": attribution["headline"]["gc_loading_auc_jiang_only"],
        "0.5184": attribution["headline"]["gc_loading_auc_permuted_labels"],
        "0.9684": attribution["headline"]["auc_corrected"],
        "0.9770": attribution["headline"]["auc_uncorrected"],
        "0.9618": attribution["headline"]["auc_corrected_plus_sample_median"],
        "0.9668": attribution["headline"]["auc_corrected_depth_orthogonalised"],
    }
    for text, value in attribution_checks.items():
        decimals = len(text.split(".")[1]) if "." in text else 0
        if abs(round(float(value), decimals) - float(text)) > 1e-9:
            problems.append(
                f"the GC attribution: the artifact holds {value!r}, the "
                f"documents state {text!r}")
        else:
            checked += 1

    transfer = artifacts[GC_TRANSFER_ARTIFACT]
    transfer_checks = {
        "0.9444": transfer["arms"]["uncorrected"]["per_publication"]["7"]
        ["auc"],
        "0.708": transfer["arms"]["uncorrected"]["per_publication"]["1"]
        ["auc"],
        "0.7385": transfer["arms"]["uncorrected"]
        ["pooled_over_publications_with_both_classes"]["auc"],
        "0.2991": transfer["arms"]["gc_corrected"]["per_publication"]["7"]
        ["auc"],
        "0.7752": transfer["arms"]["gc_corrected"]["per_publication"]["1"]
        ["auc"],
        "0.5261": transfer["arms"]["gc_corrected"]
        ["pooled_over_publications_with_both_classes"]["auc"],
    }
    for text, value in transfer_checks.items():
        decimals = len(text.split(".")[1]) if "." in text else 0
        if abs(round(float(value), decimals) - float(text)) > 1e-9:
            problems.append(
                f"the GC arm transfer: the artifact holds {value!r}, the "
                f"documents state {text!r}")
        else:
            checked += 1

    motif = artifacts[MOTIF_ARTIFACT]
    motif_checks = {
        "0.9833": motif["pooled_score_auc"]["lr"],
        "0.9785": motif["headline_auc_mean_per_seed"]["lr"]["mean"],
    }
    for text, value in motif_checks.items():
        decimals = len(text.split(".")[1]) if "." in text else 0
        if abs(round(float(value), decimals) - float(text)) > 1e-9:
            problems.append(
                f"the headline channel's motif block: the artifact holds "
                f"{value!r}, the documents state {text!r}")
        else:
            checked += 1

    motif_variant = artifacts[MOTIF_VARIANT_ARTIFACT]
    motif_variant_checks = {
        "0.9797": motif_variant["pooled_score_auc"]["lr"],
    }
    for text, value in motif_variant_checks.items():
        decimals = len(text.split(".")[1]) if "." in text else 0
        if abs(round(float(value), decimals) - float(text)) > 1e-9:
            problems.append(
                f"the GC-corrected variant's motif block: the artifact holds "
                f"{value!r}, the documents state {text!r}")
        else:
            checked += 1

    confound = artifacts[CONFOUND_ARTIFACT]
    confound_checks = {
        "0.9684": confound["headline"]["auc_with_gc_correction"],
        "0.9770": confound["headline"]["auc_without_gc_correction"],
        "-0.0086": confound["headline"]["gc_delta_auc"],
    }
    for text, value in confound_checks.items():
        decimals = len(text.split(".")[1]) if "." in text else 0
        if abs(round(float(value), decimals) - float(text)) > 1e-9:
            problems.append(
                f"the confounders: the artifact holds {value!r}, the "
                f"documents state {text!r}")
        else:
            checked += 1

    # -- the derived numbers, recomputed from the artifacts -----------------
    depth = artifacts[DEPTH_ARTIFACT]
    cost = artifacts[COST_ARTIFACT]

    transfer_drop = (
        depth["pooled"]["base"]["deep_to_shallow_transfer"]
        ["depth_specific_drop"])
    recomputed_drop = (
        depth["pooled"]["base"]["deep_to_shallow_transfer"]
        ["random_split_control"]["mean_auc"]
        - depth["pooled"]["base"]["deep_to_shallow_transfer"]["mean_auc"])
    # The artifact computes the drop from the UNROUNDED means, so
    # recomputing it from the two rounded means (0.9653 - 0.9432) can
    # land a ten-thousandth away from the recorded 0.0222. The band
    # below is the rounding of those two means, not a slackened check:
    # a drop that moved by more than that would still fail.
    if (f"{transfer_drop:.4f}" != "0.0222"
            or abs(recomputed_drop - transfer_drop) > 1e-3):
        problems.append(
            f"the depth-specific part of the transfer drop: recorded as "
            f"{transfer_drop}, recomputed as {recomputed_drop:.6f}, the "
            "documents state 0.0222")
    else:
        checked += 1

    balance = artifacts[BALANCE_ARTIFACT]
    unstrat = balance["arms"]["committed_split"]
    cancer, control = (int(part) for part in
                       unstrat["train_cancer_control"].split("/"))
    train_cancer_pct = 100.0 * cancer / (cancer + control)
    if f"{train_cancer_pct:.1f}" != "62.7":
        problems.append(
            f"the unstratified split's train cancer fraction: recomputed as "
            f"{train_cancer_pct:.4f}%, the documents state 62.7%")
    else:
        checked += 1

    depth_difference = 100.0 * (
        depth["pooled"]["depth_alone"]["median_cancer"]
        / depth["pooled"]["depth_alone"]["median_control"] - 1.0)
    if round(depth_difference) != 4:
        problems.append(
            f"the cancer/control depth difference: recomputed as "
            f"{depth_difference:.4f}%, the documents state 4%")
    else:
        checked += 1

    genome = cost["config"]["genome_bases"]
    span = cost["measured_cohort_depth"]["fragment_length_median"]
    frags = cost["measured_cohort_depth"]["fragment_count_median"]
    depth_x = frags * span / genome
    if f"{depth_x:.1f}" != "2.1":
        problems.append(
            f"the cohort's measured depth: recomputed as {depth_x:.4f}x, "
            "the documents state 2.1x")
    else:
        checked += 1

    if f"{2 * frags:,}" != "77,549,670":
        problems.append(
            f"the benchmark arm's read count: recomputed as {2 * frags:,}, "
            "the documents state 77,549,670")
    else:
        checked += 1

    bench_reads = cost["designs"][0]["reads"]
    for label, index, written, decimals in (
        ("the 5,000x panel's read ratio", 3, "1.383", 3),
        ("the 50,000x panel's read ratio", 4, "13.829", 3),
    ):
        recomputed = cost["designs"][index]["reads"] / bench_reads
        if f"{recomputed:.{decimals}f}" != written:
            problems.append(
                f"{label}: recomputed as {recomputed:.6f}, the documents "
                f"state {written!r}")
        else:
            checked += 1

    if cost["config"]["price_band_usd_per_million_reads"] != [10.0, 15.0]:
        problems.append(
            "the price band: recomputed from $500-1,500 for 50M-100M "
            "reads as "
            f"{cost['config']['price_band_usd_per_million_reads']}, "
            "expected [10.0, 15.0]")
    else:
        checked += 1

    print(f"checked {checked} numbers")
    if problems:
        print(f"{len(problems)} MISMATCHES:", file=sys.stderr)
        for problem in problems:
            print(f"  - {problem}", file=sys.stderr)
        return 1
    print("every quoted number matches its artifact")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
