"""The Zenodo survey and the ccRCC cohort must agree with their artifacts.

Why this file exists
--------------------
The goal asks for public cfDNA features that need no IRB, and Zenodo had
two known records and no search. The search is now recorded
(`results/zenodo_cfdna_survey.json`), and one of the records it found --
Zenodo 21269430, per-sample hg38 fragment BED files from six ccRCC
patients and six healthy controls -- was extracted with the repository's
own extractor and scored with the same protocol as the FinaleDB
held-out cohorts (`results/external_cohort_zenodo_ccrcc.json`).

The number is the interesting one: AUC 0.9444 [0.8156, 1.0] with an
exact permutation p of 0.0043, in a cohort of a different cancer type,
a different laboratory and a different data source from the one the
manuscript's held-out cohort comes from. It is also the number most
likely to be misread, because the same cohort carries three honest
caveats -- every patient is pT3a (stage III), the assay is about 30x
shallower than the training cohort's, and the absolute threshold does
not travel (the ranking does). Those caveats belong with the number,
so these tests check that they travel with it:

* the artifacts' own arithmetic must hold;
* the cohort's size, stage and numbers are pinned, so a re-run that
  moves them has to be deliberate;
* every document that mentions the accession must state the cohort's
  numbers and its limits;
* the extractor's BED-header fix is tested both ways -- a file with a
  header and the same file without one must give the same features.

What this test does not do
--------------------------
It does not fetch anything. The sources are public records, read on the
date the artifacts record, and the artifacts are the record of that
reading.
"""
from __future__ import annotations

import io
import json
import os
import re
from pathlib import Path

import pytest

_REPO_ROOT = Path(__file__).resolve().parent.parent

_SURVEY_ARTIFACT = "results/zenodo_cfdna_survey.json"
_COHORT_ARTIFACT = "results/external_cohort_zenodo_ccrcc.json"
_PHTS_ARTIFACT = "results/external_cohort_zenodo_phts.json"
_PHTS_PREP_ARTIFACT = "results/zenodo_phts_prep.json"

# The column names a deposit may use for its per-sample id.
_SAMPLE_COLUMNS = ("sample", "sample_id", "id")

_CCRCC_DOI = "10.5281/zenodo.21269430"
_PHTS_DOI = "10.5281/zenodo.15109495"

# The cohort, pinned. A re-run that moves any of these has to be a
# deliberate act, not a silent drift.
EXPECTED_N_CANCER = 6
EXPECTED_N_HEALTHY = 6
EXPECTED_AUC = 0.9444
EXPECTED_CI_LO = 0.8156
EXPECTED_CI_HI = 1.0
EXPECTED_PERMUTATION_P = 0.0043
EXPECTED_PERMUTATIONS = 924
EXPECTED_STAGE = "pT3a"
EXPECTED_SPECIFICITY_AT_TRAIN_THRESHOLD = 0.5

# The Cleveland Clinic PHTS screening cohort, pinned. The arm sizes
# are the depositor's own split and do not move; the numbers below
# them are the measured ones.
EXPECTED_CCRCC_DEPTH_AUC = 0.8333
EXPECTED_CCRCC_DEPTH_REMOVED_AUC = 0.9722
EXPECTED_PHTS_N = 99
EXPECTED_PHTS_N_CANCER = 49
EXPECTED_PHTS_N_HEALTHY = 50
EXPECTED_PHTS_PRE_DIAGNOSIS = 9
EXPECTED_PHTS_POST_DIAGNOSIS = 40
EXPECTED_PHTS_N_STAGED = 39
EXPECTED_PHTS_MAX_LEAD_TIME_DAYS = 7
EXPECTED_PHTS_AUC = 0.4506
EXPECTED_PHTS_CI_LO = 0.3343
EXPECTED_PHTS_CI_HI = 0.5669
EXPECTED_PHTS_PERMUTATION_P = 0.8025
EXPECTED_PHTS_PRE_AUC = 0.5
EXPECTED_PHTS_SHORT_LONG_AUC = 0.6455
EXPECTED_PHTS_ABSOLUTE_AUC = 0.5388

# The SAUNA cohort, pinned. This is the cohort with a GRADED cancer
# label, so its numbers are correlations rather than AUCs, and the
# within-CRC figures are the ones that carry the finding.
# The end-motif cohort, pinned. The number that matters here is the
# CONFOUND: the same features separate two cancer groups from different
# studies better than they separate cancer from healthy, so the class
# AUCs are not class signals.
EXPECTED_ENDMOTIF_N = 223
EXPECTED_ENDMOTIF_N_CANCER = 136
EXPECTED_ENDMOTIF_N_HEALTHY = 87
EXPECTED_ENDMOTIF_CLAIM_AUC = 0.8207
EXPECTED_ENDMOTIF_CONF_AUC = 0.9996
_ENDMOTIF_ARTIFACT = "results/external_cohort_zenodo_endmotif.json"

EXPECTED_SAUNA_N = 9
EXPECTED_SAUNA_N_CRC = 7
EXPECTED_SAUNA_N_BENIGN = 2
EXPECTED_SAUNA_RHO_ALL = 0.6611
EXPECTED_SAUNA_RHO_CRC = 0.8154
EXPECTED_SAUNA_CHANNEL_RHO_CRC = 0.9643
_SAUNA_ARTIFACT = "results/external_cohort_zenodo_sauna.json"
EXPECTED_PHTS_WITHIN_COHORT_AUC = 0.5465

# The immunotherapy cohort, pinned. It is the first public cohort whose
# readout is a TREATMENT RESPONSE rather than a cancer/healthy
# contrast, and the number that matters here is the CONFOUND: the same
# features separate two collection centres that share a response label
# at 0.9813, so what the cohort's structure carries is the centre.
#
# The response AUC itself is BELOW chance (0.3373), and the study's own
# unsupervised statistic finds nothing at all (0 of 5,527 bins at
# FDR < 0.1, where the study reports 1,080). The batch correction the
# study applies does not change the reading (0.4162), and the depth is
# not the explanation either (depth alone 0.453; with the depth
# regressed out 0.3356).
_IMMUNOTHERAPY_ARTIFACT = "results/external_cohort_zenodo_immunotherapy.json"
_IMMUNOTHERAPY_PREP_ARTIFACT = "results/zenodo_immunotherapy_prep.json"
_IMMUNOTHERAPY_DOI = "10.5281/zenodo.15738112"
EXPECTED_IMMUNOTHERAPY_N = 184
EXPECTED_IMMUNOTHERAPY_N_RESPONDERS = 107
EXPECTED_IMMUNOTHERAPY_N_NON_RESPONDERS = 77
EXPECTED_IMMUNOTHERAPY_N_PATIENTS = 68
EXPECTED_IMMUNOTHERAPY_N_INSTITUTES = 6
EXPECTED_IMMUNOTHERAPY_N_LABELLED = 185
EXPECTED_IMMUNOTHERAPY_BINS = 5527
EXPECTED_IMMUNOTHERAPY_BINS_UNION = 5531
EXPECTED_IMMUNOTHERAPY_AUC = 0.3373
EXPECTED_IMMUNOTHERAPY_BATCH_CORRECTED_AUC = 0.4162
EXPECTED_IMMUNOTHERAPY_MOTIF_AUC = 0.4539
EXPECTED_IMMUNOTHERAPY_CONTROL_AUC = 0.9813
EXPECTED_IMMUNOTHERAPY_SIGNIFICANT_BINS = 0
EXPECTED_IMMUNOTHERAPY_DEPTH_AUC = 0.453
EXPECTED_IMMUNOTHERAPY_DEPTH_REMOVED_AUC = 0.3356

# The limits that have to travel with this cohort's number. The cohort
# answers a clinical question (who responds to pembrolizumab), the
# features are dominated by the collection centre, and the measured
# separation is below chance -- so a document that quotes any of these
# numbers without saying what the cohort can and cannot answer is
# overclaiming.
REQUIRED_IMMUNOTHERAPY_LIMITS = (
    # the centre control: the features separate two centres that share
    # a response label better than they separate the response
    "0.9813",
    # the measured AUC, which is below chance
    "0.3373",
    # the endpoint, so a reader does not take it for a cancer/healthy
    # contrast
    "responder",
    # and the number of bins the study's own statistic finds, which is
    # none of them
    "5,527",
)

_ISO_DATE = re.compile(r"^\d{4}-\d{2}-\d{2}$")

# The limits that have to travel with the number. A document that states
# the AUC without them is overclaiming: the cohort is stage III, and the
# score scale does not travel. The threshold caveat is required as the
# word rather than as a number -- "0.5" is not a distinctive string, and
# a limit that cannot be recognised is not a check.
REQUIRED_LIMITS = (
    "pT3a",
    "0.0043",
    "threshold",
    # The depth baseline. This cohort's two arms were sequenced to
    # different depths and depth alone separates them, so a document
    # that quotes the AUC without that number reads a stronger claim
    # than the measurement supports.
    "0.8333",
)

# The screening cohort's limits. "pre-diagnosis" reads as an
# early-detection arm unless the interval is stated next to it, and the
# arm's size is what makes it a measurement rather than a result.
# Every document that quotes this cohort's numbers has to carry the
# within-cohort control. Without it, a null read as a statement about
# the model, and that is the one reading the measurement rules out.
REQUIRED_PHTS_LIMITS = (
    "0.5465",
)

# The pre-diagnosis arm's own limits, required only where a document
# talks about that arm: a document that never mentions it cannot be
# misread through it.
REQUIRED_PRE_ARM_LIMITS = (
    "lead time",
    "7 days",
    "n=9",
)

_PRE_ARM_MARKERS = ("pre-diagnosis", "Pre-SMN", "Pre-PMN", "pre_diagnosis")

# The SAUNA cohort's limits: the two correlations the finding rests on,
# and the size of the cohort they were measured in.
# The end-motif cohort's limits: its class AUC and the control that
# rules the class reading out. Both, or the AUC reads as a result.
REQUIRED_ENDMOTIF_LIMITS = (
    "0.8207",
    "0.9996",
)

REQUIRED_SAUNA_LIMITS = (
    "0.8154",
    "0.9643",
    "nine",
)


def _load(rel: str) -> dict:
    path = _REPO_ROOT / rel
    if not path.is_file():
        pytest.skip(f"{rel} is not present")
    return json.loads(path.read_text(encoding="utf-8"))


def _survey() -> dict:
    return _load(_SURVEY_ARTIFACT)


def _cohort() -> dict:
    return _load(_COHORT_ARTIFACT)


def _phts() -> dict:
    return _load(_PHTS_ARTIFACT)


def _phts_prep() -> dict:
    return _load(_PHTS_PREP_ARTIFACT)


def _immunotherapy() -> dict:
    return _load(_IMMUNOTHERAPY_ARTIFACT)


def _immunotherapy_prep() -> dict:
    return _load(_IMMUNOTHERAPY_PREP_ARTIFACT)


def _documents_mentioning(needle: str) -> list[Path]:
    """The documents that mention a cohort.

    The docs site is included, not just the markdown: it is the page a
    reader lands on first, and its cohort table quotes the same numbers
    the repository's documents quote -- so the limits that have to
    travel with a number have to travel there too. It was not scanned
    before, so the landing page was the one place a cohort's number
    could travel without its limits.
    """
    found: list[Path] = []
    for pattern in ("*.md", "*.html"):
        for path in sorted(_REPO_ROOT.rglob(pattern)):
            parts = path.relative_to(_REPO_ROOT).parts
            if any(part in {".git", "node_modules", "__pycache__", "dist",
                            "build", ".pytest_cache"} for part in parts):
                continue
            try:
                text = path.read_text(encoding="utf-8")
            except (OSError, UnicodeDecodeError):
                continue
            if needle in text:
                found.append(path)
    return found


def test_the_survey_records_its_queries_and_the_candidates_it_read():
    """A survey with no queries is not a survey."""
    survey = _survey()
    assert _ISO_DATE.match(survey.get("surveyed", "")), (
        "the survey artifact has no plain survey date")
    method = survey.get("method") or {}
    queries = method.get("queries") or []
    assert len(queries) >= 4, (
        "the Zenodo survey ran fewer queries than it claims")
    for entry in queries:
        assert entry.get("query"), "a query entry has no query text"
        if "error" not in entry:
            assert isinstance(entry.get("dataset_hits"), int), (
                f"the query {entry['query']!r} has no hit count")
    candidates = survey.get("candidates") or []
    assert candidates, "the survey artifact records no candidate records"
    for candidate in candidates:
        assert candidate.get("doi"), "a candidate has no DOI"
        if "error" not in candidate:
            assert candidate.get("title"), (
                f"{candidate['doi']} has no title")
            assert candidate.get("publication_date"), (
                f"{candidate['doi']} has no publication date")
            assert isinstance(candidate.get("n_files"), int), (
                f"{candidate['doi']} has no file count")
            # A deposit that carries a per-sample cohort table must have
            # been read: the labels live in the table, not in the record's
            # description, and a survey that stops at the description
            # reports a labelled cohort as unlabelled.
            table = candidate.get("cohort_table")
            if candidate.get("cohort_table_files"):
                assert table is not None, (
                    f"{candidate['doi']} declares a cohort table "
                    f"({', '.join(candidate['cohort_table_files'])}) but the "
                    "survey did not read it")
            if table is not None:
                assert table.get("columns"), (
                    f"{candidate['doi']}'s cohort table has no columns")
                assert table.get("rows"), (
                    f"{candidate['doi']}'s cohort table has no rows")
                for row in table["rows"]:
                    # A per-sample table identifies its samples in a column
                    # whose name is not standardised across deposits:
                    # SAUNA calls it "sample", the Cleveland Clinic PHTS
                    # cohort calls it "id" (its values are sample ids of
                    # the form CCF00016-01-001). What matters is that a
                    # row can be tied to a sample.
                    assert any(name in row for name in _SAMPLE_COLUMNS), (
                        f"{candidate['doi']}'s cohort table has a row without "
                        "a sample column (none of "
                        f"{', '.join(_SAMPLE_COLUMNS)})")


def test_the_ccrcc_record_is_one_of_the_candidates():
    """The cohort that was scored must be in the survey that found it."""
    survey = _survey()
    dois = {c.get("doi") for c in survey.get("candidates") or []}
    assert _CCRCC_DOI in dois, (
        f"{_CCRCC_DOI} is not among the survey's candidates")
    candidate = next(c for c in survey["candidates"] if c["doi"] == _CCRCC_DOI)
    assert candidate["n_files"] >= 2, (
        "the ccRCC record's file list does not hold the fragment archive and "
        "the sample metadata")
    assert candidate["total_bytes"] > 0


def test_the_cohort_artifact_is_internally_consistent():
    """The numbers in the artifact must add up to each other."""
    artifact = _cohort()
    result = artifact["result"]
    cohort = artifact["cohort"]
    assert cohort["n"] == EXPECTED_N_CANCER + EXPECTED_N_HEALTHY
    assert result["n_pos"] == EXPECTED_N_CANCER
    assert result["n_neg"] == EXPECTED_N_HEALTHY
    assert result["ci_lo"] <= result["auc"] <= result["ci_hi"], (
        "the DeLong interval does not contain the point estimate")
    # The specificity at the transferred threshold is a count, not a
    # claim: it must be reproducible from the two counts.
    healthy_above = result["n_healthy_above_train_threshold"]
    assert result["specificity_at_train_threshold"] == pytest.approx(
        1.0 - healthy_above / EXPECTED_N_HEALTHY, abs=1e-4)
    assert result["n_cancer_above_train_threshold"] + healthy_above == (
        result["n_above_train_threshold"])
    # The permutation test is exact over all C(12,6) assignments.
    assert result["exact_permutations"] == EXPECTED_PERMUTATIONS
    assert 0.0 < result["exact_permutation_p"] <= 1.0
    # Every cancer sample is labelled 1 and every control 0.
    labels = cohort["labels"]
    assert sum(labels.values()) == EXPECTED_N_CANCER
    assert len(labels) == EXPECTED_N_HEALTHY + EXPECTED_N_CANCER

    # The same arithmetic for the screening cohort: 99 samples, 49 with
    # a malignant neoplasm and 50 without.
    phts = _phts()
    phts_cohort = phts["cohort"]
    phts_result = phts["result"]
    assert phts_cohort["n"] == EXPECTED_PHTS_N
    assert phts_cohort["n_cancer"] == EXPECTED_PHTS_N_CANCER
    assert phts_cohort["n_healthy"] == EXPECTED_PHTS_N_HEALTHY
    assert phts_result["n_pos"] == EXPECTED_PHTS_N_CANCER
    assert phts_result["n_neg"] == EXPECTED_PHTS_N_HEALTHY
    assert phts_result["ci_lo"] <= phts_result["auc"] <= phts_result["ci_hi"], (
        "the DeLong interval does not contain the point estimate")
    assert len(phts_cohort["labels"]) == EXPECTED_PHTS_N
    assert sum(phts_cohort["labels"].values()) == EXPECTED_PHTS_N_CANCER
    # The arms are the depositor's own split, and they have to add up.
    arms = phts_cohort["arms"]
    assert arms["no_cancer"] == EXPECTED_PHTS_N_HEALTHY
    assert arms["pre_smn"] + arms["pre_pmn"] == EXPECTED_PHTS_PRE_DIAGNOSIS
    assert arms["post_smn"] + arms["post_pmn"] == EXPECTED_PHTS_POST_DIAGNOSIS
    assert (arms["no_cancer"] + arms["pre_smn"] + arms["post_smn"]
            + arms["pre_pmn"] + arms["post_pmn"]) == EXPECTED_PHTS_N
    # The stage counts are the depositor's: 0: 5, 1: 22, 2: 10, 3: 2.
    counts = phts_cohort["stage_counts"]
    assert sum(counts.values()) == EXPECTED_PHTS_N_STAGED
    assert counts["0"] == 5 and counts["1"] == 22
    assert counts["2"] == 10 and counts["3"] == 2

    # And the immunotherapy cohort: 184 samples from 68 patients, and
    # every patient contributes samples of ONE response class only --
    # a patient's response does not change between three draws, so the
    # patient is the unit the cross-validation has to group on.
    immuno = _immunotherapy()
    immuno_cohort = immuno["cohort"]
    assert immuno_cohort["samples"] == EXPECTED_IMMUNOTHERAPY_N
    assert immuno_cohort["responders"] == EXPECTED_IMMUNOTHERAPY_N_RESPONDERS
    assert immuno_cohort["non_responders"] == (
        EXPECTED_IMMUNOTHERAPY_N_NON_RESPONDERS)
    assert (immuno_cohort["responders"] + immuno_cohort["non_responders"]
            == immuno_cohort["samples"])
    assert immuno_cohort["patients"] == EXPECTED_IMMUNOTHERAPY_N_PATIENTS
    assert len(immuno_cohort["institutes"]) == EXPECTED_IMMUNOTHERAPY_N_INSTITUTES
    assert sum(immuno_cohort["per_institute"].values()) == (
        EXPECTED_IMMUNOTHERAPY_N)
    # The label has to agree with the study's own response grade, and
    # the cohort's grid has to be the one every sample has.
    assert immuno_cohort["the_label_is_internally_consistent"] is True
    assert immuno_cohort["rmds_bins"] == EXPECTED_IMMUNOTHERAPY_BINS
    assert immuno_cohort["rmds_bins_in_the_union"] == (
        EXPECTED_IMMUNOTHERAPY_BINS_UNION)
    # The preparation report has to agree with the cohort's own count.
    prep = _immunotherapy_prep()
    assert prep["samples"]["prepared"] == EXPECTED_IMMUNOTHERAPY_N
    assert prep["samples"]["labelled"] == EXPECTED_IMMUNOTHERAPY_N_LABELLED
    assert len(prep["per_sample"]) == EXPECTED_IMMUNOTHERAPY_N
    # The deposited files are NOT the study's filtered set, so the
    # filters are applied here and the report has to say so.
    assert prep["filters"]["min_fragment_length"] == 50
    assert prep["filters"]["max_fragment_length"] == 350
    assert prep["filters"]["min_mapq"] == 30
    assert prep["filters"]["blacklist_excluded"] is False


def test_the_cohort_numbers_are_pinned():
    """The cohort cannot quietly change size, stage or number."""
    artifact = _cohort()
    result = artifact["result"]
    cohort = artifact["cohort"]
    assert result["auc"] == EXPECTED_AUC, (
        f"the ccRCC AUC changed to {result['auc']}. If the cohort or the "
        "protocol changed, update the pins here and in the documents at the "
        "same time.")
    assert result["ci_lo"] == EXPECTED_CI_LO
    assert result["ci_hi"] == EXPECTED_CI_HI
    assert round(result["exact_permutation_p"], 4) == EXPECTED_PERMUTATION_P
    assert result["specificity_at_train_threshold"] == (
        EXPECTED_SPECIFICITY_AT_TRAIN_THRESHOLD)
    assert cohort["doi"] == _CCRCC_DOI
    # The stage of the PATIENTS. The controls carry a placeholder ("-"),
    # which is not a stage and must not be read as one.
    stages = {stage for sample, stage in cohort["stage"].items()
              if cohort["labels"][sample] == 1 and stage
              and stage != "-"}
    assert stages == {EXPECTED_STAGE}, (
        f"the cohort's stages changed to {sorted(stages)}; the limit that "
        "travels with the number has to change with it")
    assert cohort["n_cancer"] == EXPECTED_N_CANCER
    assert cohort["n_healthy"] == EXPECTED_N_HEALTHY

    # And the NUMBER of cohorts the documents claim. The landing page
    # said "Four more external cohorts" and described four after the
    # immunotherapy cohort had been scored -- while the repository has
    # five -- and nothing caught it, because the guard below only looked
    # at the cohorts a document mentioned, and a count is not a cohort.
    # The changelog and the dated audit reports are records of what was
    # said when, so they are exempt.
    expected = "five"
    count_pattern = re.compile(
        r"\b(\w+)\s+(?:more|further)\s+(?:external\s+|public\s+)?"
        r"(?:plasma\s+)?cohorts\b", re.I)
    problems = []
    for pattern in ("*.md", "*.html"):
        for path in sorted(_REPO_ROOT.rglob(pattern)):
            rel = path.relative_to(_REPO_ROOT)
            if rel.name in {"CHANGELOG.md", "AUDIT_REPORT_2.md"}:
                continue
            if any(part in {".git", "node_modules", "__pycache__", "dist",
                            "build"} for part in rel.parts):
                continue
            text = path.read_text(encoding="utf-8")
            for match in count_pattern.finditer(text):
                if match.group(1).lower() != expected:
                    problems.append(
                        f"{rel} says '{match.group(0)}'; the repository has "
                        f"{expected} public plasma cohorts")
    assert not problems, (
        "a document states the wrong number of cohorts:\n  "
        + "\n  ".join(problems)
        + "\nThe count is what a reader takes away, and a cohort that was "
          "scored but not counted reads as a cohort that does not exist.")

    # The screening cohort's numbers, pinned the same way. These are the
    # measured ones, and a re-run that moves them has to be deliberate.
    phts = _phts()
    phts_result = phts["result"]
    phts_cohort = phts["cohort"]
    assert phts_result["auc"] == EXPECTED_PHTS_AUC, (
        f"the screening cohort's AUC changed to {phts_result['auc']}. If "
        "the cohort or the protocol changed, update the pins here and in "
        "the documents at the same time.")
    assert phts_result["ci_lo"] == EXPECTED_PHTS_CI_LO
    assert phts_result["ci_hi"] == EXPECTED_PHTS_CI_HI
    assert round(phts_result["permutation_p"], 4) == EXPECTED_PHTS_PERMUTATION_P
    assert phts_result["score_saturation"]["saturated"] is True, (
        "the cohort's scores are no longer saturated; the mechanism the "
        "null is attributed to has to be re-measured")
    # The stage arms, pinned: a null in every one of them.
    arms = phts["stage_question"]["arms_against_no_cancer"]
    assert arms["pre_diagnosis"]["auc"] == EXPECTED_PHTS_PRE_AUC
    assert arms["pre_diagnosis"]["n_pos"] == EXPECTED_PHTS_PRE_DIAGNOSIS
    for name in ("stage_0", "stage_0_1", "stage_2_3", "all_staged"):
        block = arms[name]
        assert block["ci_lo"] <= 0.5 <= block["ci_hi"], (
            f"the {name} arm's interval no longer includes 0.5 "
            f"({block['ci_lo']}, {block['ci_hi']}) -- the null has moved")
    # The depth control: the cohort's arms differ in sequencing depth
    # and depth alone separates them, so the headline has to be checked
    # against it -- and it survives.
    depth = _cohort()["depth_control"]
    assert depth["auc_depth_alone"] == EXPECTED_CCRCC_DEPTH_AUC
    assert depth["auc_model"] == EXPECTED_AUC
    assert depth["auc_model_with_depth_removed"] == EXPECTED_CCRCC_DEPTH_REMOVED_AUC
    assert depth["the_separation_is_not_the_depth"] is True
    # The channel that DOES separate, and the direction the depositor's
    # own paper reports: this is what makes the null a transfer failure
    # rather than an absence of signal, so it is pinned too.
    channel = phts["single_channel_readout"]["genome_short_long_ratio"]
    assert channel["post_smn"]["auc"] == EXPECTED_PHTS_SHORT_LONG_AUC
    assert channel["post_smn"]["ci_lo"] > 0.5, (
        "the short/long ratio no longer separates the second-neoplasm arm; "
        "the mechanism the null is attributed to has to be re-measured")
    assert channel["post_smn"]["median_pos"] > channel["post_smn"]["median_neg"], (
        "the direction of the depositor's published effect has flipped")
    assert phts["published_direction_check"]["direction_reproduced"] is True
    assert phts_cohort["doi"] == _PHTS_DOI
    # The control that normalises the held-out cohort by the TRAINING
    # cohort's statistics, so its absolute position in feature space is
    # preserved. If the null is an artefact of the harmonisation, this is
    # where it would show.
    absolute = phts["harmonization_sensitivity"][
        "train_global_test_train_statistics"]
    assert absolute["auc"] == EXPECTED_PHTS_ABSOLUTE_AUC
    assert absolute["ci_lo"] <= 0.5 <= absolute["ci_hi"], (
        "the absolute-harmonisation control no longer includes 0.5 -- the "
        "null has moved and the mechanism attributed to it has to be "
        "re-measured")
    # The control that keeps the null from being over-read: a model
    # fitted and cross-validated INSIDE the cohort cannot separate its
    # classes either. If it ever does, this cohort becomes a statement
    # about the transfer and every document that quotes it has to change.
    within = phts["within_cohort_model"]["all_cancer_vs_no_cancer"]
    assert within["auc"] == EXPECTED_PHTS_WITHIN_COHORT_AUC
    assert within["ci_lo"] <= 0.5 <= within["ci_hi"], (
        "a model fitted inside the cohort now separates its classes; the "
        "null has moved, and the conclusion about this cohort has to be "
        "re-measured rather than inherited")
    verdict = phts["stage_question"]["verdict"]
    assert verdict["a_model_fitted_here_separates"] is False

    # The immunotherapy cohort's numbers, pinned the same way. The
    # reading is a null, and a null that drifts into a positive result
    # has to be a deliberate act.
    immuno = _immunotherapy()
    immuno_model = immuno["model"]
    assert immuno_model["rmds_bins"]["pooled_out_of_fold_auc"] == (
        EXPECTED_IMMUNOTHERAPY_AUC), (
        f"the immunotherapy cohort's response AUC changed to "
        f"{immuno_model['rmds_bins']['pooled_out_of_fold_auc']}. If the "
        "cohort, the protocol or the rMDS changed, update the pins here and "
        "in the documents at the same time.")
    assert immuno_model["rmds_bins_batch_corrected"]["pooled_out_of_fold_auc"] == (
        EXPECTED_IMMUNOTHERAPY_BATCH_CORRECTED_AUC)
    assert immuno_model["motifs_256"]["pooled_out_of_fold_auc"] == (
        EXPECTED_IMMUNOTHERAPY_MOTIF_AUC)
    # The study's own unsupervised statistic: it reports 1,080 bins
    # differential at FDR < 0.1, and here there are none.
    assert immuno["published_claim_rmds"]["bins_fdr_below_0.1"] == (
        EXPECTED_IMMUNOTHERAPY_SIGNIFICANT_BINS), (
        "the study's per-bin differential now finds bins on the deposited "
        "data; the reading of this cohort has to be re-measured")
    assert immuno["published_claim_rmds_batch_corrected"][
        "bins_fdr_below_0.1"] == EXPECTED_IMMUNOTHERAPY_SIGNIFICANT_BINS
    # The confound control, which is what decides how the numbers above
    # read: the same features separate two collection centres that share
    # a response label, so the cohort's structure is the centre.
    control = immuno["confound_control_centres"]["rmds_bins"]
    assert max(v["auc"] for v in control.values()) == (
        EXPECTED_IMMUNOTHERAPY_CONTROL_AUC), (
        "the centre control moved; the conclusion about this cohort is a "
        "conclusion ABOUT the centre, and it has to be re-measured")
    # And the depth is not what does the separating either.
    immuno_depth = immuno["depth_control"]
    assert immuno_depth["auc_depth_alone"] == EXPECTED_IMMUNOTHERAPY_DEPTH_AUC
    assert immuno_depth["auc_model_with_depth_removed"] == (
        EXPECTED_IMMUNOTHERAPY_DEPTH_REMOVED_AUC)
    assert immuno["doi"] == _IMMUNOTHERAPY_DOI


def test_every_document_that_mentions_the_cohort_states_its_limits():
    """The number and the caveats travel together.

    The documents are found by scanning the tree, so a document that
    quotes the cohort without its limits is covered without anyone
    remembering to register it.
    """
    documents = _documents_mentioning(_CCRCC_DOI)
    assert documents, "nothing mentions the ccRCC cohort"
    problems: list[str] = []
    for path in documents:
        rel = path.relative_to(_REPO_ROOT)
        text = path.read_text(encoding="utf-8")
        if Path(_COHORT_ARTIFACT).name not in text:
            problems.append(f"{rel} does not name {_COHORT_ARTIFACT}")
        if str(EXPECTED_AUC) not in text:
            problems.append(f"{rel} does not state the AUC")
        for limit in REQUIRED_LIMITS:
            if limit not in text:
                problems.append(
                    f"{rel} does not state {limit!r} -- one of the limits that "
                    "has to travel with the number")
    assert not problems, "\n  ".join(problems)

    # The screening cohort has the same obligation, and its limits are
    # the ones a reader is most likely to skip: that the "pre-diagnosis"
    # arm was drawn within a week of the diagnosis, and that it holds
    # nine samples.
    phts_documents = _documents_mentioning(_PHTS_DOI)
    assert phts_documents, "nothing mentions the screening cohort"
    problems = []
    for path in phts_documents:
        rel = path.relative_to(_REPO_ROOT)
        text = path.read_text(encoding="utf-8")
        if Path(_PHTS_ARTIFACT).name not in text:
            problems.append(f"{rel} does not name {_PHTS_ARTIFACT}")
        if str(EXPECTED_PHTS_AUC) not in text:
            problems.append(
                f"{rel} does not state the cohort's headline figure "
                f"{EXPECTED_PHTS_AUC}")
        for limit in REQUIRED_PHTS_LIMITS:
            if limit not in text:
                problems.append(
                    f"{rel} does not state {limit!r} -- one of the limits "
                    "that has to travel with the number")
        if any(marker in text for marker in _PRE_ARM_MARKERS):
            for limit in REQUIRED_PRE_ARM_LIMITS:
                if limit not in text:
                    problems.append(
                        f"{rel} mentions the pre-diagnosis arm but does not "
                        f"state {limit!r} -- the interval between the draw "
                        "and the diagnosis is what that arm is")
    assert not problems, "\n  ".join(problems)

    # The immunotherapy cohort has the same obligation, and its limits
    # are the ones a reader is most likely to skip: that the endpoint is
    # a treatment response, that the collection centre carries the
    # cohort's structure, and that the measured separation is below
    # chance.
    immuno_documents = _documents_mentioning(_IMMUNOTHERAPY_DOI)
    assert immuno_documents, "nothing mentions the immunotherapy cohort"
    problems = []
    for path in immuno_documents:
        rel = path.relative_to(_REPO_ROOT)
        text = path.read_text(encoding="utf-8")
        if Path(_IMMUNOTHERAPY_ARTIFACT).name not in text:
            problems.append(f"{rel} does not name {_IMMUNOTHERAPY_ARTIFACT}")
        if str(EXPECTED_IMMUNOTHERAPY_AUC) not in text:
            problems.append(
                f"{rel} does not state the cohort's headline figure "
                f"{EXPECTED_IMMUNOTHERAPY_AUC}")
        for limit in REQUIRED_IMMUNOTHERAPY_LIMITS:
            if limit not in text:
                problems.append(
                    f"{rel} does not state {limit!r} -- one of the limits "
                    "that has to travel with the number")
    assert not problems, "\n  ".join(problems)

    # One more number travels with the cohorts: the training cohort's
    # depth. It is recorded by two preparations -- the SAUNA one and the
    # PHTS one -- under the same key, and it is the same number in both.
    # Two documents stated it: the SAUNA section says 38.8 M, and the
    # ccRCC table said "about 30 M", which is 23% off and in the other
    # direction. Nothing held either, because the depth is a property of
    # the TRAINING cohort, not of the cohort being measured -- so it is
    # not one of the cohorts' own figures, and none of the checks above
    # covers it.
    #
    # The rule is therefore narrow: where a document gives the training
    # cohort's depth in millions of fragments, the figure has to be the
    # one the artifacts record. The CHANGELOG is exempt because it is a
    # dated record of what was said and when, in the same sense the
    # other checks exempt it.
    sauna = _load("results/external_cohort_zenodo_sauna.json")
    expected = sauna["cohort"]["library"]["training_median_fragment_count"]
    assert _phts()["cohort"]["library"]["training_median_fragment_count"] == expected, (
        "the SAUNA and PHTS preparations record different median fragment "
        "counts for the training cohort, so there is no single figure to "
        "state"
    )
    problems = []
    for path in _documents_mentioning("training cohort"):
        if path.name == "CHANGELOG.md":
            continue
        text = path.read_text(encoding="utf-8")
        for paragraph in re.split(r"\n\s*\n", text):
            # Sentence by sentence, not paragraph by paragraph: the
            # SAUNA cohort's own depth ("about 148 M fragments per
            # sample") is stated in the same paragraph as a comparison
            # with the training cohort's, and it is the cohort's figure,
            # not the training cohort's.
            for sentence in re.split(r"(?<=[.;])\s+", paragraph):
                if "training cohort" not in sentence.lower():
                    continue
                for match in re.finditer(r"(\d+(?:\.\d+)?)\s*M\b", sentence):
                    stated = float(match.group(1))
                    if abs(stated - expected / 1e6) > 0.5:
                        problems.append(
                            f"{path.relative_to(_REPO_ROOT)}: {stated} M")
    assert not problems, (
        "these documents state the training cohort's depth as something "
        f"other than what the artifacts record ({expected / 1e6:.1f} M): "
        f"{problems}. The depth is what the cohorts' depth comparisons "
        "rest on -- the ccRCC cohort's is shallow enough for depth alone "
        "to separate its arms, and the SAUNA cohort's is deep enough not "
        "to carry that confound."
    )


def test_the_extractor_reads_a_bed_file_with_a_header():
    """The deposited files are BED files, and BED files have a header."""
    import gzip
    import sys

    sys.path.insert(0, str(_REPO_ROOT / "src"))
    from fragmentomics import finale_features as ff

    rows = [
        "#chrom\tstart\tend\tname\tmapq\tstrand",
        "chr1\t1000\t1120\t.\t60\t+",
        "chr1\t2000\t2200\t.\t60\t-",
        "chr2\t3000\t3300\t.\t60\t+",
    ]
    body = "\n".join(rows[1:]) + "\n"

    # The names carry the process id: two runs of this suite at once
    # used to write the same two files, and on a network volume the
    # second one failed with "Resource busy" -- or, worse, read the first
    # one's half-written file.
    unique = f"{os.getpid()}"
    results_dir = _REPO_ROOT / "results"
    results_dir.mkdir(parents=True, exist_ok=True)
    with_header = results_dir / f"_tmp_header_test.{unique}.frag.bed.gz"
    without_header = results_dir / f"_tmp_noheader_test.{unique}.frag.bed.gz"
    try:
        with gzip.open(with_header, "wt") as handle:
            handle.write("\n".join(rows) + "\n")
        with gzip.open(without_header, "wt") as handle:
            handle.write(body)
        with_header_codes, _, _, _ = ff.read_fragments(str(with_header))
        plain_codes, _, _, _ = ff.read_fragments(str(without_header))
        assert len(with_header_codes) == 3, (
            "the header line was read as data (or a row was dropped)")
        assert list(with_header_codes) == list(plain_codes), (
            "a file with a header and the same file without one must give the "
            "same fragments")
    finally:
        for path in (with_header, without_header):
            try:
                if path.exists():
                    path.unlink()
            except OSError:
                # A file the volume will not release is not a test
                # failure; the name is unique, so it cannot affect
                # another run.
                pass

    # The Cleveland Clinic PHTS deposit ships BEDPE, not fragment BED:
    # one row per read PAIR, with the two mates' coordinates in separate
    # columns. The extractor's first three columns are the FIRST mate's
    # coordinates, so the extractor reads a BEDPE as a set of fragments
    # that are one read long. It does not fail -- it is quietly wrong.
    # The preparation script is what converts one into the other, and
    # this is the check that the conversion is the right one.
    sys.path.insert(0, str(_REPO_ROOT / "scripts"))
    from prepare_zenodo_phts_cohort import convert_member

    bedpe_rows = [
        "chr1\t1000\t1120\tchr1\t1100\t1180\tread1\t60\t+\t-\t180",
        "chr1\t5000\t5146\tchr1\t5000\t5099\tread2\t60\t-\t+\t146",
        "chr2\t2000\t2146\tchr2\t2100\t2200\tread3\t60\t+\t-\t200",
    ]
    raw = results_dir / f"_tmp_bedpe_test.{unique}.frag.bed.gz"
    converted = results_dir / f"_tmp_bedpe_converted.{unique}.frag.bed.gz"
    try:
        with gzip.open(raw, "wt") as handle:
            handle.write("\n".join(bedpe_rows) + "\n")
        stats: dict = {}
        with gzip.open(raw, "rt") as handle:
            convert_member(handle, str(converted), stats)
        assert stats["rows"] == 3, "a converted pair was dropped"
        assert stats["rows_dropped"] == 0

        _codes, start, end, _mapq = ff.read_fragments(str(converted))
        converted_lengths = sorted(int(e - s) for s, e in zip(start, end))
        assert converted_lengths == [146, 180, 200], (
            "the converted file does not carry the fragments' outer "
            f"coordinates (got {converted_lengths})")

        # The same file read without the conversion gives the first
        # mate's length instead of the fragment's -- which is the whole
        # reason the conversion exists.
        _codes, start, end, _mapq = ff.read_fragments(str(raw))
        raw_lengths = sorted(int(e - s) for s, e in zip(start, end))
        assert raw_lengths == [120, 146, 146], (
            "the unconverted BEDPE no longer reads as the first mate's "
            f"coordinates (got {raw_lengths}); the check that follows it "
            "would no longer mean anything")
        assert raw_lengths != converted_lengths
    finally:
        for path in (raw, converted):
            if path.exists():
                path.unlink()


def test_the_cohort_artifact_names_its_sources():
    """The artifact must say where the data came from."""
    artifact = _cohort()
    cohort = artifact["cohort"]
    assert cohort["record"].startswith("https://zenodo.org/records/")
    design = artifact.get("design") or {}
    for field in ("question", "train", "test", "harmonization", "model",
                  "threshold"):
        assert design.get(field), f"the artifact's design has no {field}"
    limits = artifact.get("limits") or []
    assert len(limits) >= 3, (
        "the artifact records fewer limits than the cohort has")
    for limit in limits:
        assert limit.strip(), "an empty limit string is not a limit"

    # The screening cohort's artifact says the same kind of things,
    # and it has to carry the depositor's own paper.
    phts = _phts()
    phts_cohort = phts["cohort"]
    assert phts_cohort["record"].startswith("https://zenodo.org/records/")
    assert phts_cohort["doi"] == _PHTS_DOI
    phts_design = phts.get("design") or {}
    for field in ("question", "train", "test", "harmonization", "model",
                  "threshold", "paper"):
        assert phts_design.get(field), (
            f"the screening cohort's design has no {field}")
    assert "xcrm" in phts_design["paper"], (
        "the screening cohort's artifact does not name the depositor's paper")
    phts_limits = phts.get("limits") or []
    assert len(phts_limits) >= 3, (
        "the screening cohort's artifact records fewer limits than the "
        "cohort has")
    for limit in phts_limits:
        assert limit.strip(), "an empty limit string is not a limit"

    # The lead time is the fact that decides what the "pre" arms are.
    # It has to be in the artifact, and the limit that says it has to
    # be in the limits -- a reader who sees "pre-diagnosis" without it
    # would read an early-detection claim into it.
    lead = phts.get("lead_time") or {}
    assert lead.get("max_lead_time_days") == EXPECTED_PHTS_MAX_LEAD_TIME_DAYS, (
        "the cohort's longest lead time changed; the limit that travels "
        "with the numbers has to change with them")
    assert lead.get("by_arm", {}).get("pre_diagnosis"), (
        "the artifact does not report the pre-diagnosis arm's intervals")
    assert any("lead-time" in limit for limit in phts_limits), (
        "the limits do not say that this is not a lead-time cohort")
    verdict = (phts.get("stage_question") or {}).get("verdict") or {}
    assert verdict.get("is_a_lead_time_cohort") is False, (
        "the verdict claims this is a lead-time cohort; the depositor's "
        "own date_diff column says otherwise")

    # The preparation report records the conversion and the genome
    # build, rather than leaving either of them implicit.
    prep = _phts_prep()
    conversion = prep.get("conversion") or {}
    assert "BEDPE" in conversion.get("from", ""), (
        "the preparation report does not say what the deposit ships")
    assert conversion.get("target_suffix"), (
        "the preparation report does not name the files it wrote")
    build = prep.get("genome_build") or {}
    assert build.get("verdict") == "hg19", (
        f"the deposit's genome build reads as {build.get('verdict')!r}; the "
        "extractor's grid is hg38 and the mismatch has to be accounted for")
    assert build.get("chromosomes_past_the_hg38_length"), (
        "the build verdict names no chromosome that runs past hg38's "
        "length, so it is not evidence of anything")
    assert build.get("depositor_statement"), (
        "the build verdict is not cross-checked against the depositor's "
        "own statement")
    dropped = build.get("hg38_grid_fraction_dropped")
    assert dropped is not None and 0.0 <= dropped < 0.05, (
        "the fraction of fragments the hg38 grid drops is not recorded, or "
        "it is not the fraction the coordinates imply")
    samples = prep.get("per_sample") or {}
    assert samples, "the preparation report records no per-sample check"
    for sample, stats in samples.items():
        assert stats["mode_fragment_length"] >= 150, (
            f"{sample}'s fragment lengths do not peak on the nucleosome "
            "peak")
        assert stats["di_nucleosome_fraction"] >= 0.008, (
            f"{sample}'s fragment lengths have no di-nucleosome shoulder")

    # The SAUNA cohort: a graded cancer label, so the finding is a
    # correlation with the tumour fraction rather than an AUC.
    sauna = _load(_SAUNA_ARTIFACT)
    cohort = sauna["cohort"]
    assert cohort["n"] == EXPECTED_SAUNA_N
    assert cohort["n_crc"] == EXPECTED_SAUNA_N_CRC
    assert cohort["n_benign"] == EXPECTED_SAUNA_N_BENIGN
    dose = sauna["result"]["dose_response"]
    assert dose["rho_model_vs_tumour_fraction"] == EXPECTED_SAUNA_RHO_ALL
    assert dose["rho_crc_only"] == EXPECTED_SAUNA_RHO_CRC
    assert dose["permutation_p_crc_only"] < 0.05, (
        "the within-CRC dose response is no longer significant; the "
        "finding this cohort was read for has moved")
    channel = sauna["single_channel_readout"]["genome_short_long_ratio"]
    assert channel["rho_vs_tumour_fraction_crc_only"] == (
        EXPECTED_SAUNA_CHANNEL_RHO_CRC)
    assert channel["permutation_p_crc_only"] < 0.01
    # The longitudinal series: the same patient three times, so no
    # cohort shift can move it.
    series = sauna["longitudinal_series"]
    assert series["n_draws"] == 3
    assert series["short_long_ratio_monotone"] is True, (
        "the longitudinal series no longer rises with the tumour fraction")
    fractions = [d["tumour_fraction"] for d in series["draws"]]
    ratios = [d["short_long_ratio"] for d in series["draws"]]
    assert fractions == sorted(fractions)
    assert ratios == sorted(ratios)

    # The end-motif cohort, and the reason its class AUCs cannot be
    # read as class signals: the features separate two CANCER groups
    # from different studies better than they separate cancer from
    # healthy.
    endmotif = _load(_ENDMOTIF_ARTIFACT)
    cohort = endmotif["cohort"]
    assert cohort["n"] == EXPECTED_ENDMOTIF_N
    assert cohort["n_cancer"] == EXPECTED_ENDMOTIF_N_CANCER
    assert cohort["n_healthy"] == EXPECTED_ENDMOTIF_N_HEALTHY
    control = endmotif["confound_control"]["BC_vs_NSCLC"]
    assert control["auc"] == EXPECTED_ENDMOTIF_CONF_AUC
    assert control["shared_label"] == "cancer"
    assert endmotif["published_claim"]["auc"] == EXPECTED_ENDMOTIF_CLAIM_AUC
    assert endmotif["published_claim"]["permutation_p"] < 0.05
    # The structural fact, not just the number: the control is stronger
    # than the class effect it is a control for.
    assert control["auc"] > endmotif["within_cohort_model"]["pooled"]["auc"], (
        "the confound control no longer exceeds the class AUC; the "
        "conclusion about this cohort has to be re-measured")

    # Every document that quotes this cohort carries the confound
    # control with it -- a class AUC without it is not a result.
    endmotif_documents = _documents_mentioning("17253504")
    assert endmotif_documents, "nothing mentions the end-motif cohort"
    problems = []
    for path in endmotif_documents:
        rel = path.relative_to(_REPO_ROOT)
        text = path.read_text(encoding="utf-8")
        if Path(_ENDMOTIF_ARTIFACT).name not in text:
            problems.append(f"{rel} does not name {_ENDMOTIF_ARTIFACT}")
        if str(EXPECTED_ENDMOTIF_CLAIM_AUC) not in text:
            problems.append(
                f"{rel} does not state the cohort's headline figure "
                f"{EXPECTED_ENDMOTIF_CLAIM_AUC}")
        for limit in REQUIRED_ENDMOTIF_LIMITS:
            if limit not in text:
                problems.append(
                    f"{rel} does not state {limit!r} -- the confound "
                    "control has to travel with the class AUC")
    assert not problems, "\n  ".join(problems)

    # Every document that quotes this cohort carries the two numbers
    # the finding rests on.
    sauna_documents = _documents_mentioning("15097509")
    assert sauna_documents, "nothing mentions the SAUNA cohort"
    problems = []
    for path in sauna_documents:
        rel = path.relative_to(_REPO_ROOT)
        text = path.read_text(encoding="utf-8")
        if Path(_SAUNA_ARTIFACT).name not in text:
            problems.append(f"{rel} does not name {_SAUNA_ARTIFACT}")
        if str(EXPECTED_SAUNA_RHO_CRC) not in text:
            problems.append(
                f"{rel} does not state the cohort's headline figure "
                f"{EXPECTED_SAUNA_RHO_CRC}")
        for limit in REQUIRED_SAUNA_LIMITS:
            if limit not in text:
                problems.append(
                    f"{rel} does not state {limit!r} -- one of the limits "
                    "that has to travel with the number")
    assert not problems, "\n  ".join(problems)
