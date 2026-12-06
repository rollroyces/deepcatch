"""Feature assembly for the low-cost triage layer.

What this module does
---------------------
Turns a per-sample blood record into the matrix the triage model consumes,
and it does so with three rules that the rest of the repository's
discipline requires:

1. **A missing panel is a different model, not a zero.** If the second
   draw (a CMP) has not been taken, the model fitted on CBC features is
   the one that scores the sample. It is not scored by the two-panel
   model with the CMP columns zero-filled: ``src/clinical/
   serological_fusion.py`` does exactly that, and after standardisation a
   zero is a *value*, not an absence, so the sample lands somewhere on the
   CMP axis that no real patient occupies. Here the absent panel selects
   the shallower model instead.

2. **A missing analyte inside an available panel is an indicator.** When
   the CBC was run but one field (say platelets) is absent, the value is
   imputed with the training median AND the row gets a missing-indicator
   column, so the model can learn that the value was imputed rather than
   measured.

3. **Nothing is imputed across the train/test boundary.** Medians,
   standardisation statistics and derived-ratio denominators are all fitted
   on the training fold only.

The tiers
---------
Tier 0 is demographics: age and sex. They cost nothing, they are present
in every published routine-lab model, and they are the floor that any
blood panel has to beat.

Tier 1 is one CBC draw. The feature set follows the published models
rather than an exhaustive panel: age + sex + haemoglobin + RDW + red cell
count + the two inflammation ratios that carry the signal (neutrophil-
lymphocyte and neutrophil-monocyte). Araujo et al. (Sci Rep 2024) and Los
et al. (Int J Colorectal Dis 2025) both reached their reported AUC with
fewer than five measured quantities plus age, and both found that a
richer panel did not beat a small one.

Tier 2 adds one CMP draw: albumin, total protein, calcium, glucose,
creatinine, AST, ALT. The multiple-myeloma work in Diagnostics 2026 put
total protein, calcium, haemoglobin and albumin among the strongest
independent predictors, which is the clearest published case for spending
the second draw on chemistry rather than on more haematology.

Research use only. Not a clinical device.
"""
from __future__ import annotations

import csv
import math
import os
from dataclasses import dataclass
from typing import Optional, Sequence

import numpy as np

__all__ = [
    "TierSpec",
    "TIERS",
    "DEMOGRAPHIC_FEATURES",
    "CBC_CORE_FEATURES",
    "CMP_CORE_FEATURES",
    "REQUIRED_BLOOD_COLUMNS",
    "build_feature_matrix",
    "derive_cbc_ratios",
    "load_blood_panel_tsv",
    "load_blood_panel_file",
    "load_demographics_tsv",
    "resolve_tier",
    "tier_feature_names",
]


#: Demographics. Free, and in every published routine-lab model.
DEMOGRAPHIC_FEATURES: tuple[str, ...] = ("age", "sex_male")

#: The CBC quantities the published models actually used. Deliberately not
#: the whole panel: Araujo et al. reached AUC 0.64 with age + NLR + red
#: blood cell count, and found LightGBM no better, so the extra analytes
#: buy nothing measurable and cost a second look at the missingness.
CBC_CORE_FEATURES: tuple[str, ...] = (
    "hemoglobin",
    "red_cell_count",
    "rdw",
    "nlr",
    "siri",
)

#: The CMP quantities with published independent signal.
CMP_CORE_FEATURES: tuple[str, ...] = (
    "albumin",
    "total_protein",
    "calcium",
    "glucose",
    "creatinine",
)


@dataclass(frozen=True)
class TierSpec:
    """One level of the ladder: a feature set and the draw it costs."""

    name: str
    features: tuple[str, ...]
    panels: tuple[str, ...]
    note: str = ""

    def as_dict(self) -> dict:
        return {
            "name": self.name,
            "features": list(self.features),
            "panels": list(self.panels),
            "note": self.note,
        }


TIERS: tuple[TierSpec, ...] = (
    TierSpec(
        name="tier0_demographics",
        features=DEMOGRAPHIC_FEATURES,
        panels=(),
        note="Age and sex only. The floor any blood panel must beat, and "
             "the only tier available with zero assay cost.",
    ),
    TierSpec(
        name="tier1_cbc",
        features=DEMOGRAPHIC_FEATURES + CBC_CORE_FEATURES,
        panels=("CBC",),
        note="One CBC draw. Five measured quantities plus age and sex, "
             "following Araujo et al. 2024 and Los et al. 2025.",
    ),
    TierSpec(
        name="tier2_cbc_cmp",
        features=DEMOGRAPHIC_FEATURES + CBC_CORE_FEATURES + CMP_CORE_FEATURES,
        panels=("CBC", "CMP"),
        note="One CBC draw plus one CMP draw. The chemistry tier; albumin "
             "and total protein carry the strongest published independent "
             "signal for a solid-tumour signal (Diagnostics 2026).",
    ),
)

#: The raw columns a blood-panel file must carry for the CBC ratios to be
#: derivable. A file missing one of these cannot produce the tier-1
#: feature set and the loader refuses it rather than filling the ratio
#: with a placeholder.
REQUIRED_BLOOD_COLUMNS: tuple[str, ...] = (
    "sample_id",
    "label",
    "hemoglobin",
    "red_cell_count",
    "rdw",
    "neutrophils",
    "lymphocytes",
    "monocytes",
)


def tier_feature_names(tier: int) -> tuple[str, ...]:
    """The feature names for a tier index (0 = demographics)."""
    if not 0 <= tier < len(TIERS):
        raise IndexError(f"tier {tier} out of range 0..{len(TIERS) - 1}")
    return TIERS[tier].features


# ---------------------------------------------------------------------------
# Derived ratios
# ---------------------------------------------------------------------------

def derive_cbc_ratios(rows: list[dict]) -> list[dict]:
    """Add the standard CBC-derived inflammation ratios to each row.

    All ratios are computed from the *percentage* differentials, which is
    what the published models use, and which is what a routine CBC report
    carries without an extra differential count.

    * ``nlr``   = neutrophils / lymphocytes
    * ``siri``  = neutrophils / monocytes
    * ``lmr``   = lymphocytes / monocytes
    * ``plr``   = platelets / lymphocytes
    * ``sii``   = platelets * neutrophils / lymphocytes
    * ``aisi``  = neutrophils * platelets / monocytes

    A ratio whose denominator is zero or absent is left as ``None`` rather
    than set to zero: an undefined ratio is missing data, not a measured
    value of zero.
    """
    out: list[dict] = []
    for row in rows:
        enriched = dict(row)
        neut = _as_float(row.get("neutrophils"))
        lymph = _as_float(row.get("lymphocytes"))
        mono = _as_float(row.get("monocytes"))
        plt = _as_float(row.get("platelets"))

        enriched["nlr"] = _ratio(neut, lymph)
        enriched["siri"] = _ratio(neut, mono)
        enriched["lmr"] = _ratio(lymph, mono)
        enriched["plr"] = _ratio(plt, lymph)
        enriched["sii"] = _product_ratio(plt, neut, lymph)
        enriched["aisi"] = _product_ratio(neut, plt, mono)
        out.append(enriched)
    return out


def _as_float(value) -> Optional[float]:
    if value is None:
        return None
    if isinstance(value, (int, float)):
        return float(value) if math.isfinite(float(value)) else None
    text = str(value).strip()
    if not text or text.upper() in {"NA", "N/A", "NAN", "NULL", "-", "."}:
        return None
    try:
        parsed = float(text)
    except ValueError:
        return None
    return parsed if math.isfinite(parsed) else None


def _ratio(numerator: Optional[float],
           denominator: Optional[float]) -> Optional[float]:
    if numerator is None or denominator is None or denominator == 0:
        return None
    return numerator / denominator


def _product_ratio(a: Optional[float], b: Optional[float],
                   denominator: Optional[float]) -> Optional[float]:
    if a is None or b is None or denominator is None or denominator == 0:
        return None
    return (a * b) / denominator


# ---------------------------------------------------------------------------
# Loading
# ---------------------------------------------------------------------------

def _sniff_delimiter(path: str) -> str:
    """The delimiter of a panel file, from its header line.

    Tab-separated is the contract's own format; comma-separated is what a
    spreadsheet produces, and a file that arrives as one should not have
    to be converted by hand to be usable.
    """
    with open(path, newline="", encoding="utf-8") as handle:
        header = handle.readline()
    tabs = header.count("\t")
    commas = header.count(",")
    if commas > tabs:
        return ","
    return "\t"


def load_blood_panel_file(path: str,
                           required: Sequence[str] = REQUIRED_BLOOD_COLUMNS,
                           delimiter: Optional[str] = None,
                           ) -> list[dict]:
    """Read a blood-panel file into per-sample records.

    The file contract is a delimited file with a header row and one row
    per sample:

    ``sample_id``, ``label`` (1 = cancer, 0 = control), the raw CBC
    columns listed in ``REQUIRED_BLOOD_COLUMNS``, and optionally the CMP
    columns, ``age`` and ``sex``.

    The delimiter is taken from the header unless one is given: a
    tab-separated file is the contract's own format and a comma-separated
    file is what a spreadsheet produces. Both are read the same way.

    A missing required column is an error that names the file and the
    column. It is not a warning and it is not a skipped sample: a panel
    file that is missing haemoglobin is a different file, and quietly
    training on what happens to be there is how a benchmark ends up
    reporting an AUC for a panel it never measured.
    """
    if not os.path.exists(path):
        raise FileNotFoundError(f"blood-panel file not found: {path}")
    if delimiter is None:
        delimiter = _sniff_delimiter(path)
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        if reader.fieldnames is None:
            raise ValueError(f"{path}: the file has no header row")
        header = {name.strip() for name in reader.fieldnames}
        missing = [column for column in required if column not in header]
        if missing:
            raise ValueError(
                f"{path}: missing required column(s) {missing}. "
                f"Present columns: {sorted(header)}. The tier-1 feature set "
                f"cannot be derived without them."
            )
        rows = [dict(row) for row in reader]

    if not rows:
        raise ValueError(f"{path}: the file has a header but no data rows")

    for row in rows:
        row["label"] = _as_float(row.get("label"))
        if row["label"] is None or row["label"] not in (0.0, 1.0):
            raise ValueError(
                f"{path}: sample {row.get('sample_id')!r} has label "
                f"{row.get('label')!r}; expected 1 (cancer) or 0 (control)."
            )
        row["label"] = int(row["label"])
        row["age"] = _as_float(row.get("age"))
        row["sex_male"] = _encode_sex(row.get("sex"))

    return derive_cbc_ratios(rows)


def load_blood_panel_tsv(path: str,
                         required: Sequence[str] = REQUIRED_BLOOD_COLUMNS,
                         ) -> list[dict]:
    """Read a **tab-separated** blood-panel file into per-sample records.

    The strict form of :func:`load_blood_panel_file`: the delimiter is
    tab and a comma-separated file is a malformed one, not a file to be
    re-read with a different guess.
    """
    return load_blood_panel_file(path, required=required, delimiter="\t")


def load_demographics_tsv(path: str) -> list[dict]:
    """Read a demographics-only cohort file.

    Used for the tier-0 floor: a file with ``sample_id``, ``label``,
    ``age`` and ``sex``. The age column may be called ``age`` or
    ``age.draw`` (the spelling the PHTS metadata uses).
    """
    if not os.path.exists(path):
        raise FileNotFoundError(f"demographics file not found: {path}")
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError(f"{path}: the file has no header row")
        header = {name.strip() for name in reader.fieldnames}
        if "sample_id" not in header or "label" not in header:
            raise ValueError(
                f"{path}: needs at least 'sample_id' and 'label' columns; "
                f"present: {sorted(header)}"
            )
        age_column = next(
            (name for name in ("age", "age.draw") if name in header), None
        )
        rows = [dict(row) for row in reader]

    records: list[dict] = []
    for row in rows:
        label = _as_float(row.get("label"))
        if label is None or label not in (0.0, 1.0):
            raise ValueError(
                f"{path}: sample {row.get('sample_id')!r} has label "
                f"{row.get('label')!r}; expected 1 or 0."
            )
        age = _as_float(row.get(age_column)) if age_column else None
        records.append({
            "sample_id": row.get("sample_id"),
            "label": int(label),
            "age": age,
            "sex_male": _encode_sex(row.get("sex")),
        })
    return records


def _encode_sex(value) -> Optional[float]:
    """Encode sex as 1 = male, 0 = female, ``None`` = not recorded."""
    if value is None:
        return None
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        if float(value) in (0.0, 1.0):
            return float(value)
        return None
    text = str(value).strip().lower()
    if text in {"m", "male", "man"}:
        return 1.0
    if text in {"f", "female", "woman"}:
        return 0.0
    return None


# ---------------------------------------------------------------------------
# Matrix assembly
# ---------------------------------------------------------------------------

def build_feature_matrix(records: Sequence[dict],
                         feature_names: Sequence[str],
                         ) -> tuple[np.ndarray, list[str]]:
    """Assemble the numeric matrix for a set of records.

    Missing values stay missing here. Imputation is a training-fold
    concern and belongs to the model, not to the data loader, so that the
    training statistics never touch a test row.
    """
    matrix = np.full((len(records), len(feature_names)), np.nan, dtype=float)
    for row_index, record in enumerate(records):
        for column_index, name in enumerate(feature_names):
            matrix[row_index, column_index] = _as_float(record.get(name))
    return matrix, list(feature_names)


def resolve_tier(matrix: np.ndarray,
                 feature_names: Sequence[str],
                 tiers: Sequence[TierSpec] = TIERS,
                 ) -> int:
    """The deepest tier whose features are all present in the matrix.

    Presence is judged per *column*: a tier is usable when every column it
    needs has at least one observed value in the matrix. An individual row
    can still be missing some of those columns; the model handles that
    with a missing-indicator.

    Returns 0 when even the demographics are incomplete.
    """
    observed = {
        name for index, name in enumerate(feature_names)
        if np.isfinite(matrix[:, index]).any()
    }
    for tier_index in range(len(tiers) - 1, -1, -1):
        if set(tiers[tier_index].features).issubset(observed):
            return tier_index
    return 0


def observed_columns(matrix: np.ndarray,
                     feature_names: Sequence[str]) -> list[str]:
    """The columns with at least one observed value."""
    return [
        name for index, name in enumerate(feature_names)
        if np.isfinite(matrix[:, index]).any()
    ]
