"""Feature assembly: missing data must stay missing until it is handled.

What this file checks
---------------------
* A blood-panel file missing a required column is an error that names the
  column, not a file that is quietly trained on whatever is there.
* A CBC ratio whose denominator is zero or absent is missing data, not a
  measured value of zero.
* Sex and label encodings reject nonsense rather than coercing it.
* The tier resolver picks the deepest tier whose features are present, so
  an absent panel selects a shallower model instead of being zero-filled.

The zero-fill defect is the one this file exists for. ``src/clinical/
serological_fusion.py`` fills an absent serum marker with
``np.zeros_like(...)`` and then standardises the matrix. After
standardisation a zero is a *value*, not an absence, so a patient whose
CMP was never taken lands at a point on the CMP axis that no real patient
occupies, and the model scores that point with full confidence. Nothing
downstream can tell that case from a real one.
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pytest

_REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
if _REPO_ROOT not in sys.path:
    sys.path.insert(0, _REPO_ROOT)

from src.triage.features import (  # noqa: E402
    CBC_CORE_FEATURES,
    CMP_CORE_FEATURES,
    DEMOGRAPHIC_FEATURES,
    REQUIRED_BLOOD_COLUMNS,
    TIERS,
    build_feature_matrix,
    derive_cbc_ratios,
    load_blood_panel_file,
    load_blood_panel_tsv,
    load_demographics_tsv,
    resolve_tier,
)

_HEADER = "\t".join(REQUIRED_BLOOD_COLUMNS + ("age", "sex", "platelets")) + "\n"


def _write(tmp_path, name, header, rows):
    path = tmp_path / name
    path.write_text(header + "\n".join(rows) + "\n", encoding="utf-8")
    return str(path)


def _row(sample, label, **overrides):
    values = {
        "sample_id": sample,
        "label": label,
        "hemoglobin": "13.5",
        "red_cell_count": "4.6",
        "rdw": "13.2",
        "neutrophils": "60",
        "lymphocytes": "25",
        "monocytes": "8",
        "age": "55",
        "sex": "Female",
        "platelets": "250",
    }
    values.update(overrides)
    return "\t".join(str(values[column]) for column in
                     REQUIRED_BLOOD_COLUMNS + ("age", "sex", "platelets"))


def test_a_missing_required_column_is_an_error_that_names_it(tmp_path):
    header = "\t".join(
        column for column in REQUIRED_BLOOD_COLUMNS if column != "rdw"
    ) + "\tsex\n"
    path = _write(tmp_path, "broken.tsv", header,
                  ["S1\t1\t13.5\t4.6\t60\t25\t8\tFemale"])
    with pytest.raises(ValueError) as excinfo:
        load_blood_panel_tsv(path)
    message = str(excinfo.value)
    assert "rdw" in message
    assert "broken.tsv" in message


def test_a_missing_file_is_an_error(tmp_path):
    with pytest.raises(FileNotFoundError):
        load_blood_panel_tsv(str(tmp_path / "absent.tsv"))


def test_a_label_that_is_not_zero_or_one_is_an_error(tmp_path):
    path = _write(tmp_path, "labels.tsv", _HEADER, [_row("S1", "2")])
    with pytest.raises(ValueError) as excinfo:
        load_blood_panel_tsv(path)
    assert "S1" in str(excinfo.value)


def test_the_ratios_are_derived_from_the_differential_counts(tmp_path):
    path = _write(tmp_path, "ok.tsv", _HEADER, [_row("S1", "1")])
    records = load_blood_panel_tsv(path)
    assert len(records) == 1
    record = records[0]
    assert record["nlr"] == pytest.approx(60.0 / 25.0)
    assert record["siri"] == pytest.approx(60.0 / 8.0)
    assert record["lmr"] == pytest.approx(25.0 / 8.0)
    assert record["plr"] == pytest.approx(250.0 / 25.0)
    assert record["sii"] == pytest.approx(250.0 * 60.0 / 25.0)
    assert record["aisi"] == pytest.approx(60.0 * 250.0 / 8.0)


def test_an_undefined_ratio_is_missing_rather_than_zero():
    rows = derive_cbc_ratios([
        {"sample_id": "S1", "neutrophils": "60", "lymphocytes": "0",
         "monocytes": "8", "platelets": "250"},
    ])
    assert rows[0]["nlr"] is None
    assert rows[0]["sii"] is None
    # A ratio that is defined is still computed.
    assert rows[0]["siri"] == pytest.approx(60.0 / 8.0)


def test_a_missing_analyte_stays_missing_in_the_matrix():
    """The loader does not impute; the model does, inside the fold."""
    records = [{
        "sample_id": "S1", "label": 1, "age": 55.0, "sex_male": 0.0,
        "hemoglobin": None, "red_cell_count": 4.6, "rdw": 13.2,
        "nlr": 2.4, "siri": 7.5,
    }]
    X, names = build_feature_matrix(records, CBC_CORE_FEATURES)
    assert np.isnan(X[0, names.index("hemoglobin")])
    assert not np.isnan(X[0, names.index("rdw")])


def test_sex_is_encoded_and_unknown_sexes_are_missing():
    records = [
        {"sample_id": "S1", "sex": "Male"},
        {"sample_id": "S2", "sex": "female"},
        {"sample_id": "S3", "sex": "not recorded"},
    ]
    from src.triage.features import _encode_sex
    assert _encode_sex("Male") == 1.0
    assert _encode_sex("female") == 0.0
    assert _encode_sex("not recorded") is None
    assert _encode_sex(None) is None


def test_the_tier_resolver_picks_the_deepest_available_panel():
    features = list(DEMOGRAPHIC_FEATURES) + list(CBC_CORE_FEATURES) \
        + list(CMP_CORE_FEATURES)
    # An absent panel is absent: its columns are missing, not zero.
    matrix = np.full((4, len(features)), np.nan)
    for name in DEMOGRAPHIC_FEATURES:
        matrix[:, features.index(name)] = 1.0

    assert resolve_tier(matrix, features) == 0

    with_cbc = matrix.copy()
    for name in CBC_CORE_FEATURES:
        with_cbc[:, features.index(name)] = 1.0
    assert resolve_tier(with_cbc, features) == 1

    with_both = with_cbc.copy()
    for name in CMP_CORE_FEATURES:
        with_both[:, features.index(name)] = 1.0
    assert resolve_tier(with_both, features) == 2


def test_a_column_that_is_entirely_missing_does_not_count_as_available():
    """An absent panel is absent, not a column of zeros."""
    features = list(DEMOGRAPHIC_FEATURES) + list(CBC_CORE_FEATURES)
    matrix = np.zeros((4, len(features)))
    matrix[:, features.index("hemoglobin")] = np.nan
    assert resolve_tier(matrix, features) == 0


def test_the_tiers_are_ordered_and_nested():
    names = [tier.features for tier in TIERS]
    assert set(DEMOGRAPHIC_FEATURES).issubset(names[0])
    assert set(names[0]).issubset(names[1])
    assert set(names[1]).issubset(names[2])


def test_the_demographics_loader_accepts_the_age_draw_spelling(tmp_path):
    path = tmp_path / "phts.tsv"
    path.write_text(
        "sample_id\tlabel\tsex\tage.draw\nS1\t1\tMale\t61\nS2\t0\tFemale\t48\n",
        encoding="utf-8",
    )
    records = load_demographics_tsv(str(path))
    assert len(records) == 2
    assert records[0]["age"] == pytest.approx(61.0)
    assert records[0]["sex_male"] == 1.0
    assert records[1]["sex_male"] == 0.0


def test_the_demographics_loader_refuses_a_file_without_a_label(tmp_path):
    path = tmp_path / "broken.tsv"
    path.write_text("sample_id\tsex\nS1\tMale\n", encoding="utf-8")
    with pytest.raises(ValueError) as excinfo:
        load_demographics_tsv(str(path))
    assert "label" in str(excinfo.value)


def test_the_loader_reads_a_comma_separated_file(tmp_path):
    """A panel file that arrives as a spreadsheet is still a panel file.

    The contract's own format is tab-separated, but the file that
    actually turns up is often a CSV, and a loader that refuses it makes
    the collaborator do the conversion by hand.
    """
    header = ",".join(REQUIRED_BLOOD_COLUMNS + ("age", "sex"))
    values = ["S1", "1", "13.5", "4.6", "13.2", "60", "25", "8", "55", "Female"]
    path = tmp_path / "panel.csv"
    path.write_text(header + "\n" + ",".join(values) + "\n", encoding="utf-8")
    records = load_blood_panel_file(str(path))
    assert len(records) == 1
    assert records[0]["label"] == 1
    # The loader keeps the analytes as the raw strings the file carries;
    # the matrix builder is what converts them.
    assert records[0]["hemoglobin"] == "13.5"
    assert records[0]["nlr"] == pytest.approx(60.0 / 25.0)
    matrix, names = build_feature_matrix(records, ["hemoglobin"])
    assert matrix[0, names.index("hemoglobin")] == pytest.approx(13.5)


def test_the_strict_tsv_loader_refuses_a_comma_separated_file(tmp_path):
    """The strict form stays strict: a comma file is not a TSV."""
    header = ",".join(REQUIRED_BLOOD_COLUMNS)
    values = ["S1", "1", "13.5", "4.6", "13.2", "60", "25", "8"]
    path = tmp_path / "panel.csv"
    path.write_text(header + "\n" + ",".join(values) + "\n", encoding="utf-8")
    with pytest.raises(ValueError):
        load_blood_panel_tsv(str(path))
