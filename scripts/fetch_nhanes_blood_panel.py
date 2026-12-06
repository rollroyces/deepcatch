#!/usr/bin/env python3
"""Fetch the public NHANES files and build the triage contract cohorts.

What it does
------------
Downloads the CDC/NCHS NHANES data files for four cycles (2011-2012,
2013-2014, 2015-2016, 2017-2018), joins the demographics, the
self-reported cancer question, the complete blood count with the 5-part
differential and the standard biochemistry profile, links the public-use
Linked Mortality File, and writes two files in the column contract of
``data/TRIAGE_BLOOD_PANEL_REQUEST.md``:

* ``data/nhanes_blood_panel_contract.csv`` -- label = self-reported
  "ever told you had a cancer other than skin cancer" (MCQ010).
* ``data/nhanes_blood_panel_cancer_death.csv`` -- label = death from
  malignant neoplasms, from the linked mortality file's leading-cause
  recode. The blood draw precedes the death.

Both are real, public and unmodified: every value is a measurement from a
named participant, and nothing is imputed. The caveats -- the label
quality, the prevalence, the survey weights, the top-coded age -- are in
``docs/NHANES_BLOOD_PANEL.md``.

Usage
-----
    python scripts/fetch_nhanes_blood_panel.py

The download is a few megabytes per cycle and needs the network; the
output is written under ``data/``, which this repository gitignores
because the files are regenerable by exactly this command.

Research use only. Not a clinical device.
"""

from __future__ import annotations

import os
import sys
import urllib.request

import pandas as pd

RAW_DIR = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "data", "nhanes_raw",
)
BASE = "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{year}/DataFiles/{file}.xpt"

#: (cycle label, data-directory year, NHANES file suffix)
CYCLES = (
    ("2017-2018", "2017", "J"),
    ("2015-2016", "2015", "I"),
    ("2013-2014", "2013", "H"),
    ("2011-2012", "2011", "G"),
)

#: NHANES variable -> contract column. Every unit matches the contract.
COLUMN_MAP = {
    "LBXHGB": "hemoglobin",      # g/dL
    "LBXHCT": "hematocrit",      # %
    "LBXRBCSI": "red_cell_count",  # 10^6/cell == 10^12/L
    "LBXRDW": "rdw",             # %
    "LBXMCVSI": "mcv",           # fL
    "LBXMCHSI": "mch",           # pg
    "LBXWBCSI": "wbc",           # 1000/cell == 10^9/L
    "LBXNEPCT": "neutrophils",   # %
    "LBXLYPCT": "lymphocytes",   # %
    "LBXMOPCT": "monocytes",     # %
    "LBXPLTSI": "platelets",     # 1000/cell == 10^9/L
    "LBXSAL": "albumin",         # g/dL
    "LBXSTP": "total_protein",   # g/dL
    "LBXSCA": "calcium",         # mg/dL
    "LBXSGL": "glucose",         # mg/dL (LBXSGTSI is the mmol/L twin)
    "LBXSCR": "creatinine",      # mg/dL (LBXSCK is the umol/L twin)
}

CONTRACT_ORDER = [
    "sample_id", "label", "age", "sex",
    "hemoglobin", "hematocrit", "red_cell_count", "rdw", "mcv", "mch",
    "wbc", "neutrophils", "lymphocytes", "monocytes", "platelets",
    "albumin", "total_protein", "calcium", "glucose", "creatinine",
    "ast", "alt",
]


def _fetch(url: str, dest: str) -> str:
    if os.path.exists(dest) and os.path.getsize(dest) > 1000:
        return dest
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(request, timeout=180) as response:
        payload = response.read()
    if not payload.startswith(b"HEADER RECORD"):
        raise RuntimeError(
            f"{url} did not return an SAS XPORT file "
            f"(first bytes: {payload[:16]!r})"
        )
    with open(dest, "wb") as handle:
        handle.write(payload)
    return dest


def _read(cycle: str, year: str, suffix: str, stem: str) -> pd.DataFrame:
    url = BASE.format(year=year, file=f"{stem}_{suffix}")
    dest = os.path.join(RAW_DIR, f"{stem}_{suffix}.xpt")
    path = _fetch(url, dest)
    frame = pd.read_sas(path, format="xport")
    print(f"  {cycle} {stem}: {frame.shape}", file=sys.stderr)
    return frame


# ---------------------------------------------------------------------------
# The linked mortality file: a second, cleaner label
# ---------------------------------------------------------------------------

#: Column positions in the public-use Linked Mortality File, 1-based and
#: inclusive, from the CDC's own read-in program
#: (``R_ReadInProgramAllSurveys.R``).
MORTALITY_POSITIONS = {
    "seqn": (1, 6), "eligstat": (15, 15), "mortstat": (16, 16),
    "ucod_leading": (17, 19), "diabetes": (20, 20), "hyperten": (21, 21),
    "permth_int": (43, 45), "permth_exm": (46, 48),
}

#: The public-use file's leading-cause recode: "002" is malignant
#: neoplasms (C00-C97). The CDC's data dictionary states the full list.
MORTALITY_CANCER_CODE = "002"

MORTALITY_BASE = (
    "https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/"
    "linked_mortality/NHANES_{cycle}_MORT_2019_PUBLIC.dat"
)


def _parse_mortality(path: str, cycle: str) -> pd.DataFrame:
    """Parse the fixed-width public-use Linked Mortality File.

    pandas' ``read_fwf`` is not used: given both ``col_specs`` and
    ``names`` it does not reliably honour the positions, and a mortality
    file parsed at the wrong offsets is worse than no file at all.
    """
    records = []
    with open(path, encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line.strip():
                continue
            record = {
                name: line[start - 1:end].strip()
                for name, (start, end) in MORTALITY_POSITIONS.items()
            }
            record["cycle"] = cycle
            records.append(record)
    frame = pd.DataFrame(records)
    for column in ("eligstat", "mortstat"):
        frame[column] = pd.to_numeric(frame[column], errors="coerce")
    return frame


def build_mortality_label(raw_dir: str) -> pd.DataFrame:
    """The per-sample cancer-death label for every cycle."""
    frames = []
    for cycle, _year, _suffix in CYCLES:
        name = f"NHANES_{cycle.replace('-', '_')}_MORT_2019_PUBLIC.dat"
        dest = os.path.join(raw_dir, name)
        if not os.path.exists(dest):
            url = MORTALITY_BASE.format(cycle=cycle.replace("-", "_"))
            request = urllib.request.Request(
                url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(request, timeout=180) as response:
                payload = response.read()
            with open(dest, "wb") as handle:
                handle.write(payload)
        frame = _parse_mortality(dest, cycle.replace("-", "_"))
        frames.append(frame)
        print(
            f"  {cycle} mortality: {len(frame)} rows, "
            f"{int((frame['mortstat'] == 1).sum())} deceased",
            file=sys.stderr,
        )
    mortality = pd.concat(frames, ignore_index=True)
    mortality["seqn"] = pd.to_numeric(
        mortality["seqn"], errors="coerce").astype("Int64")
    mortality["cancer_death"] = (
        (mortality["mortstat"] == 1)
        & (mortality["ucod_leading"] == MORTALITY_CANCER_CODE)
    )
    return mortality


def main() -> int:
    os.makedirs(RAW_DIR, exist_ok=True)
    rows: list[pd.DataFrame] = []
    for cycle, year, suffix in CYCLES:
        print(f"[nhanes] {cycle}", file=sys.stderr)
        demo = _read(cycle, year, suffix, "DEMO")
        mcq = _read(cycle, year, suffix, "MCQ")
        cbc = _read(cycle, year, suffix, "CBC")
        bio = _read(cycle, year, suffix, "BIOPRO")

        merged = demo.merge(mcq, on="SEQN", how="left", suffixes=("", "_MCQ"))
        merged = merged.merge(cbc, on="SEQN", how="left", suffixes=("", "_CBC"))
        merged = merged.merge(bio, on="SEQN", how="left", suffixes=("", "_BIO"))
        merged["_cycle"] = cycle
        rows.append(merged)

    data = pd.concat(rows, ignore_index=True)
    print(f"[nhanes] joined rows: {len(data)}", file=sys.stderr)

    mortality = build_mortality_label(RAW_DIR)
    data["SEQN"] = pd.to_numeric(data["SEQN"], errors="coerce").astype("Int64")
    data["_cycle_key"] = data["_cycle"].str.replace("-", "_")
    data = data.merge(
        mortality[["seqn", "cycle", "cancer_death", "permth_int"]],
        left_on=["SEQN", "_cycle_key"], right_on=["seqn", "cycle"], how="left",
    )

    out = pd.DataFrame()
    out["sample_id"] = (
        data["_cycle"].str.replace("-", "_")
        + "_"
        + data["SEQN"].map(lambda v: str(int(v)) if pd.notna(v) else "")
    )
    # MCQ010: 1 = yes (cancer other than skin cancer), 2 = no.
    # 7 (don't know) and 9 (refused) and blank are dropped, not coerced.
    mcq010 = data["MCQ010"]
    out["label"] = (
        mcq010.where(mcq010.isin([1.0, 2.0]))
        .map({1.0: 1, 2.0: 0})
        .astype("Int64")
    )
    out["age"] = data["RIDAGEYR"]
    out["sex"] = data["RIAGENDR"].map({1.0: "Male", 2.0: "Female"})
    for nhanes_name, column in COLUMN_MAP.items():
        out[column] = data[nhanes_name] if nhanes_name in data.columns else None
    # Extra columns: ignored by the loader, useful to a reader.
    out["cancer_type"] = data.get("MCQ230A")
    # The cancer-death label: a future outcome relative to the blood
    # draw, and a far cleaner one than "ever told you had cancer".
    out["label_cancer_death"] = (
        data["cancer_death"].astype("Int64").where(
            data["cancer_death"].notna()))
    out["months_to_death"] = pd.to_numeric(
        data.get("permth_int"), errors="coerce")
    out["exam_weight"] = data.get("WTINT2YR")
    out["mec_weight"] = data.get("WTMEC2YR")
    # The design variables: the strata and the primary sampling unit.
    # They are what a design-based variance estimator needs (Taylor
    # linearisation, or a jackknife over the PSUs), and they are cheap to
    # carry now and impossible to recover later: the analysis file is the
    # only place they exist.
    out["strata"] = data.get("SDMVSTRA")
    # The PSU identifier is qualified by its stratum: the PSU numbers
    # restart inside every stratum, so "1.0" alone names four different
    # units.
    out["psu"] = [
        f"{stratum}_{unit}" for stratum, unit
        in zip(data.get("SDMVSTRA"), data.get("SDMVPSU"))
    ]

    # A row is usable only with the label, the age, the sex and a complete
    # CBC -- the tier-1 feature set cannot be derived without it.
    required = [
        "label", "age", "sex", "hemoglobin", "red_cell_count", "rdw",
        "neutrophils", "lymphocytes", "monocytes",
    ]
    before = len(out)
    out = out.dropna(subset=required)
    out = out[out["age"] >= 18]
    print(
        f"[nhanes] kept {len(out)} rows (dropped {before - len(out)} "
        f"without a usable label / demographics / CBC)",
        file=sys.stderr,
    )

    out = out.sort_values("sample_id").reset_index(drop=True)
    columns = [c for c in CONTRACT_ORDER if c in out.columns]
    columns += [c for c in out.columns if c not in columns]
    out = out[columns]

    destination = os.path.join(
        os.path.dirname(RAW_DIR), "nhanes_blood_panel_contract.csv")
    out.to_csv(destination, index=False)

    # The same measured blood chemistry with the cancer-death label.
    mortality_out = out[out["label_cancer_death"].notna()].copy()
    mortality_out["label"] = mortality_out["label_cancer_death"].astype(int)
    mortality_out = mortality_out.drop(columns=["label_cancer_death"])
    mortality_out = mortality_out[
        ["sample_id", "label"] + [c for c in mortality_out.columns
                                  if c not in ("sample_id", "label")]
    ]
    mortality_destination = os.path.join(
        os.path.dirname(RAW_DIR), "nhanes_blood_panel_cancer_death.csv")
    mortality_out.to_csv(mortality_destination, index=False)
    deaths = int(mortality_out["label"].sum())
    print(
        f"[nhanes] wrote {mortality_destination}: {len(mortality_out)} rows, "
        f"{deaths} cancer deaths, prevalence {deaths / max(len(mortality_out), 1):.4f}",
        file=sys.stderr,
    )
    positives = int(out["label"].sum())
    with_chem = int(out["albumin"].notna().sum())
    print(
        f"[nhanes] wrote {destination}: {len(out)} rows, "
        f"{positives} cancer / {len(out) - positives} control, "
        f"prevalence {positives / max(len(out), 1):.3f}, "
        f"{with_chem} rows also carry the chemistry panel",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
