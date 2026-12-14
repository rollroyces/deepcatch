"""Tests for the unified stage-stratified evaluation gate.

Covers:
- Ordinal stage coercion: every documented token form, roman-vs-substage
  disambiguation (``III`` must not resolve as ``II``), prefixed field
  values, and unparseable tokens landing in ``UNKNOWN`` with a record
- Stage-label coverage: counts, fraction, healthy-arm immunity, and the
  minimum-positives usability flag
- Per-stage rows: separation verdict, null verdict, underpowered rows
  that still emit point estimates
- Degenerate placement CI repair at the sensitivity boundary
- Monotonicity: sign, availability guards
- Aggregation: headline sentence, per-cohort rows, markdown rendering,
  and the no-usable-cohort case
- CLI: synthetic smoke, TSV ingestion, missing-stage-column rejection,
  aggregate round-trip
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

_REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(_REPO_ROOT))

from src.per_cancer_sens_at_spec import MIN_POSITIVES_FOR_CI  # noqa: E402
from src.stage_benchmark import (  # noqa: E402
    REPORTED_STAGES,
    SCHEMA_VERSION,
    STAGE_0,
    STAGE_I,
    STAGE_II,
    STAGE_III,
    STAGE_IV,
    STAGE_UNKNOWN,
    VERDICT_INSUFFICIENT,
    VERDICT_NULL,
    VERDICT_SEPARATED,
    aggregate_stage_benchmarks,
    build_stage_benchmark,
    coerce_stage_ordinal,
    render_markdown,
    stage_label_coverage,
    stage_monotonicity,
    unrecognised_stage_tokens,
)

SCRIPT = _REPO_ROOT / "scripts" / "stage_benchmark.py"


# ──────────────────────────────────────────────────────────────────────
# Ordinal coercion
# ──────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize(
    ("raw", "expected"),
    [
        ("I", STAGE_I),
        ("i", STAGE_I),
        ("1", STAGE_I),
        ("IA", STAGE_I),
        ("T1b", STAGE_I),
        ("Stage_I", STAGE_I),
        ("crc grade: Stage_II", STAGE_II),
        ("II", STAGE_II),
        ("2A", STAGE_II),
        ("IIIA", STAGE_III),
        ("Stage IIIB", STAGE_III),
        ("3", STAGE_III),
        ("IV", STAGE_IV),
        ("Stage_IV", STAGE_IV),
        ("4", STAGE_IV),
        ("Stage 0", STAGE_0),
        ("Tis", STAGE_0),
        ("NA", STAGE_UNKNOWN),
        ("", STAGE_UNKNOWN),
        (None, STAGE_UNKNOWN),
        ("?", STAGE_UNKNOWN),
        ("GRADE 3", STAGE_UNKNOWN),
    ],
)
def test_coerce_stage_ordinal_tokens(raw, expected):
    assert coerce_stage_ordinal([raw])[0] == expected


def test_roman_three_does_not_collapse_to_two():
    """A prefix-based parser would read 'III' as 'II'; exact tokens must not."""
    out = coerce_stage_ordinal(["II", "III", "IIIB", "IV"])
    assert list(out) == [STAGE_II, STAGE_III, STAGE_III, STAGE_IV]


def test_unrecognised_tokens_are_recorded_but_na_is_not():
    labels = ["I", "NA", "", "GRADE 3", "banana", "GRADE 3"]
    tokens = unrecognised_stage_tokens(labels)
    assert tokens == ["GRADE 3", "banana"]
    # NA-like values are legitimately unannotated, not parse failures.
    assert "NA" not in tokens


# ──────────────────────────────────────────────────────────────────────
# Coverage
# ──────────────────────────────────────────────────────────────────────

def test_stage_label_coverage_counts_and_fraction():
    y = np.array([0, 0, 1, 1, 1, 1])
    stage = np.array(["I", "IV", "I", "I", "II", "NA"], dtype=object)
    cov = stage_label_coverage(y, stage)
    assert cov["n_cancer"] == 4
    assert cov["n_stage_annotated"] == 3
    assert cov["covered_fraction"] == pytest.approx(0.75)
    assert cov["per_stage_counts"][STAGE_I] == 2
    assert cov["per_stage_counts"][STAGE_II] == 1
    assert cov["per_stage_counts"][STAGE_UNKNOWN] == 1
    assert cov["is_usable_for_stage_claim"] is (2 >= MIN_POSITIVES_FOR_CI)


def test_healthy_stage_values_do_not_count_as_annotation():
    """Stage is a tumour property; a control carrying 'I' must not inflate coverage."""
    y = np.array([0, 0, 1])
    stage = np.array(["I", "I", "NA"], dtype=object)
    cov = stage_label_coverage(y, stage)
    assert cov["n_stage_annotated"] == 0
    assert cov["covered_fraction"] == 0.0


def test_coverage_rejects_length_mismatch():
    with pytest.raises(ValueError):
        stage_label_coverage([0, 1], ["I"])


# ──────────────────────────────────────────────────────────────────────
# Per-stage rows
# ──────────────────────────────────────────────────────────────────────

def _cohort(stage_shift: dict[str, float], per_stage: int = 40,
            n_healthy: int = 200, seed: int = 7):
    rng = np.random.default_rng(seed)
    y = [0] * n_healthy
    score = list(rng.normal(0.0, 1.0, n_healthy))
    stage = ["UNKNOWN"] * n_healthy
    for label, shift in stage_shift.items():
        y.extend([1] * per_stage)
        score.extend(rng.normal(shift, 1.0, per_stage))
        stage.extend([label] * per_stage)
    return np.array(y), np.array(score), np.array(stage, dtype=object)


def test_stage_one_separates_when_the_signal_is_real():
    y, score, stage = _cohort({STAGE_I: 2.5, STAGE_IV: 2.5})
    res = build_stage_benchmark(y, score, stage, cohort="strong")
    row = res["per_stage"][STAGE_I]
    assert row["verdict"] == VERDICT_SEPARATED
    assert row["auc_ci"][0] > 0.5
    assert res["headline"]["verdict"] == VERDICT_SEPARATED
    assert res["headline"]["n_stage_i"] == 40
    assert res["headline"]["sensitivity"] > 0.5


def test_stage_one_is_null_when_the_signal_is_absent():
    y, score, stage = _cohort({STAGE_I: 0.0, STAGE_IV: 2.0})
    res = build_stage_benchmark(y, score, stage, cohort="null")
    row = res["per_stage"][STAGE_I]
    assert row["verdict"] == VERDICT_NULL
    assert row["auc_ci"][0] <= 0.5 <= row["auc_ci"][1]


def test_underpowered_stage_is_flagged_but_still_reports_point_estimates():
    y, score, stage = _cohort({STAGE_I: 3.0}, per_stage=MIN_POSITIVES_FOR_CI - 1)
    res = build_stage_benchmark(y, score, stage, cohort="thin")
    row = res["per_stage"][STAGE_I]
    assert row["skipped"] is True
    assert row["verdict"] == VERDICT_INSUFFICIENT
    assert "skip_reason" in row
    # Point estimates survive for context.
    assert row["auc_mean"] is not None
    assert row["sens_at_spec"]
    assert res["stage_label_coverage"]["is_usable_for_stage_claim"] is False


def test_empty_stage_bucket_is_skipped_not_zeroed():
    y, score, stage = _cohort({STAGE_I: 1.0}, per_stage=40)
    res = build_stage_benchmark(y, score, stage, cohort="only-stage-i")
    assert res["per_stage"][STAGE_IV]["skipped"] is True
    assert res["per_stage"][STAGE_IV]["auc_mean"] is None
    assert "no cancer samples" in res["per_stage"][STAGE_IV]["skip_reason"]


def test_artifact_schema_and_bucket_completeness():
    y, score, stage = _cohort({STAGE_I: 1.0, STAGE_II: 1.5})
    res = build_stage_benchmark(y, score, stage, cohort="schema")
    assert res["schema"] == SCHEMA_VERSION
    assert set(res["per_stage"]) == set(REPORTED_STAGES)
    assert res["n_samples"] == len(y)
    assert res["n_healthy"] == 200
    # JSON-serialisable end to end.
    json.dumps(res)
    for row in res["per_stage"].values():
        for block in row["sens_at_spec"].values():
            assert "ci_method" in block


def test_degenerate_placement_ci_is_repaired_at_the_boundary():
    """Sensitivity exactly 0 must not report a zero-width CI."""
    # Controls all above the cancer scores: no positive clears the threshold.
    y = np.concatenate([np.zeros(200, dtype=int), np.ones(40, dtype=int)])
    score = np.concatenate([np.linspace(10.0, 20.0, 200), np.linspace(0.0, 1.0, 40)])
    stage = np.array(["UNKNOWN"] * 200 + ["I"] * 40, dtype=object)
    res = build_stage_benchmark(y, score, stage, cohort="inverse")
    block = res["per_stage"][STAGE_I]["sens_at_spec"]["0.99"]
    assert block["sensitivity"] == 0.0
    assert block["ci_hi"] > 0.0
    assert block["ci_method"].startswith("clopper_pearson")


# ──────────────────────────────────────────────────────────────────────
# Monotonicity
# ──────────────────────────────────────────────────────────────────────

def test_monotonicity_detects_a_burden_reader():
    y, score, stage = _cohort(
        {STAGE_0: 0.1, STAGE_I: 0.5, STAGE_II: 1.0, STAGE_III: 1.5, STAGE_IV: 2.0}
    )
    mono = stage_monotonicity(y, score, stage)
    assert mono["available"] is True
    assert mono["rho"] > 0.2
    assert mono["p_value"] < 0.05
    assert mono["n"] == 200


def test_monotonicity_unavailable_with_single_stage():
    y, score, stage = _cohort({STAGE_I: 1.0}, per_stage=40)
    mono = stage_monotonicity(y, score, stage)
    assert mono["available"] is False
    assert mono["rho"] is None
    assert "variance" in mono["reason"] or "3" in mono["reason"]


def test_monotonicity_ignores_controls():
    y, score, stage = _cohort({STAGE_I: 1.0, STAGE_IV: 2.0}, per_stage=30)
    mono = stage_monotonicity(y, score, stage)
    assert mono["n"] == 60  # 30 + 30 cancer samples only


# ──────────────────────────────────────────────────────────────────────
# Aggregation
# ──────────────────────────────────────────────────────────────────────

def test_aggregate_reports_range_and_does_not_pool():
    y1, s1, st1 = _cohort({STAGE_I: 0.0}, per_stage=40, seed=1)
    y2, s2, st2 = _cohort({STAGE_I: 2.5}, per_stage=40, seed=2)
    r1 = build_stage_benchmark(y1, s1, st1, cohort="null_cohort")
    r2 = build_stage_benchmark(y2, s2, st2, cohort="signal_cohort")
    agg = aggregate_stage_benchmarks([r1, r2])
    assert agg["kind"] == "aggregate"
    assert agg["n_cohorts"] == 2
    assert agg["total_stage_i_cancers"] == 80
    assert {row["cohort"] for row in agg["cohorts"]} == {"null_cohort", "signal_cohort"}
    sentence = agg["headline_sentence"]
    assert "Stage I sensitivity" in sentence
    assert "ranges" in sentence
    json.dumps(agg)


def test_aggregate_with_no_usable_cohort_says_unmeasured():
    y, score, stage = _cohort({STAGE_I: 1.0}, per_stage=MIN_POSITIVES_FOR_CI - 1)
    res = build_stage_benchmark(y, score, stage, cohort="tiny")
    agg = aggregate_stage_benchmarks([res])
    assert "unmeasured rather than negative" in agg["headline_sentence"]


def test_render_markdown_contains_rows_and_caveat():
    y, score, stage = _cohort({STAGE_I: 0.0})
    agg = aggregate_stage_benchmarks(
        [build_stage_benchmark(y, score, stage, cohort="md_cohort")]
    )
    md = render_markdown(agg)
    assert "md_cohort" in md
    assert "Stage I sens" in md
    assert "tumour burden" in md


# ──────────────────────────────────────────────────────────────────────
# CLI
# ──────────────────────────────────────────────────────────────────────

def _run(args: list[str]) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        capture_output=True, text=True, cwd=str(_REPO_ROOT),
    )


def test_cli_synthetic_smoke(tmp_path):
    out = tmp_path / "synth.json"
    proc = _run(["--synthetic", "--n", "120", "--out", str(out)])
    assert proc.returncode == 0, proc.stderr
    payload = json.loads(out.read_text())
    assert payload["schema"] == SCHEMA_VERSION
    assert payload["cohort"] == "synthetic"
    assert payload["stage_label_coverage"]["unrecognised_tokens"] == ["GRADE 3"]


def test_cli_tsv_ingestion(tmp_path):
    tsv = tmp_path / "cohort.tsv"
    lines = ["sample_id\tscore\ty\tstage"]
    for i in range(20):
        lines.append(f"h{i}\t{0.0 + 0.01 * i}\t0\tNA")
    for i in range(12):
        lines.append(f"a{i}\t{1.5 + 0.01 * i}\t1\tI")
        lines.append(f"b{i}\t{2.5 + 0.01 * i}\t1\tIV")
    tsv.write_text("\n".join(lines) + "\n")
    out = tmp_path / "out.json"
    proc = _run(["--scores-tsv", str(tsv), "--cohort-name", "tsv_cohort", "--out", str(out)])
    assert proc.returncode == 0, proc.stderr
    payload = json.loads(out.read_text())
    assert payload["cohort"] == "tsv_cohort"
    assert payload["n_cancer"] == 24
    assert payload["per_stage"][STAGE_IV]["n_pos"] == 12


def test_cli_rejects_tsv_without_stage_column(tmp_path):
    tsv = tmp_path / "nostage.tsv"
    tsv.write_text("sample_id\tscore\ty\ns1\t0.5\t0\n")
    proc = _run(["--scores-tsv", str(tsv), "--out", str(tmp_path / "x.json")])
    assert proc.returncode != 0
    assert "stage" in proc.stderr.lower()


def test_cli_aggregate_round_trip(tmp_path):
    a = tmp_path / "a.json"
    b = tmp_path / "b.json"
    assert _run(["--synthetic", "--out", str(a)]).returncode == 0
    assert _run(["--synthetic", "--synthetic-effect", "3", "--cohort-name", "strong",
                 "--out", str(b)]).returncode == 0
    out = tmp_path / "agg.json"
    md = tmp_path / "agg.md"
    proc = _run(["--aggregate", str(a), str(b), "--out", str(out), "--out-md", str(md)])
    assert proc.returncode == 0, proc.stderr
    payload = json.loads(out.read_text())
    assert payload["n_cohorts"] == 2
    assert "Stage I sensitivity" in md.read_text()


def test_cli_rejects_non_stage_artifact_in_aggregate(tmp_path):
    bad = tmp_path / "bad.json"
    bad.write_text(json.dumps({"schema": "something.else"}))
    proc = _run(["--aggregate", str(bad), "--out", str(tmp_path / "o.json")])
    assert proc.returncode != 0
    assert "not a stage_benchmark artifact" in proc.stderr


def test_cli_rejects_aggregate_of_an_aggregate(tmp_path):
    """Re-feeding an aggregate would yield empty rows; it must error instead."""
    a = tmp_path / "a.json"
    assert _run(["--synthetic", "--out", str(a)]).returncode == 0
    agg = tmp_path / "agg.json"
    assert _run(["--aggregate", str(a), "--out", str(agg)]).returncode == 0
    proc = _run(["--aggregate", str(agg), "--out", str(tmp_path / "o.json")])
    assert proc.returncode != 0
    assert "already an aggregate" in proc.stderr
