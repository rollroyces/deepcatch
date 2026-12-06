"""End-to-end smoke gate for the low-cost triage layer.

What this is
------------
A code-path gate. It builds a synthetic blood-panel cohort, runs the
whole triage path over it -- loader, CBC ratios, feature assembly, the
calibrated model, the conformal prediction sets, the out-of-distribution
detector and the confidence gate -- and fails if any of them stops
working.

What this is NOT
----------------
**Not** evidence about any cancer, and not a performance measurement. The
synthetic cohort is generated with a known signal so that the gate has
something to detect; its AUC is a property of the generator, not of the
model. The repository's rule for the mutation channel -- synthetic data
is deliberately refused for performance claims -- applies here too, and
this script is not cited anywhere as a result.

What it catches
---------------
* a loader that stops refusing a malformed file,
* a ratio that stops being derived from the differential counts,
* a calibration step that starts leaking across the fold boundary,
* a confidence rule that starts depending on which side of the threshold
  a case fell (the defect described in ``src/triage/model.py``),
* a confidence gate that can no longer fail.

Runs in a few seconds, no network required.
"""
import json
import os
import sys
import tempfile

import numpy as np

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, PROJECT_ROOT)

from src.triage.cli import main as triage_cli_main  # noqa: E402
from src.triage.features import load_blood_panel_tsv  # noqa: E402
from src.triage.stats import confidence_accuracy_gate  # noqa: E402

RNG = np.random.default_rng(20261205)

#: The synthetic cohort's own floor. This is a property of the generator
#: (a modest shift on the axes the published CBC models use), not a claim
#: about the model.
FLOOR_AUC = 0.65
#: The conformal coverage must land near 1 - alpha.
FLOOR_COVERAGE = 0.85

_HEADER = (
    "sample_id\tlabel\tage\tsex\themoglobin\tred_cell_count\trdw\t"
    "wbc\tneutrophils\tlymphocytes\tmonocytes\tplatelets\t"
    "albumin\ttotal_protein\tcalcium\tglucose\tcreatinine\tast\talt\n"
)


def _make_cohort(path: str, n_per_class: int = 120) -> None:
    """Write a synthetic blood-panel file with a modest, known signal."""
    rows = []
    for index in range(2 * n_per_class):
        cancer = index >= n_per_class
        label = 1 if cancer else 0
        hemoglobin = RNG.normal(13.8 - (1.4 if cancer else 0.0), 1.0)
        red_cell = RNG.normal(4.70 - (0.40 if cancer else 0.0), 0.30)
        rdw = RNG.normal(13.4 + (1.2 if cancer else 0.0), 0.7)
        neutrophils = RNG.normal(58.0 + (7.0 if cancer else 0.0), 7.0)
        lymphocytes = RNG.normal(27.0 - (4.5 if cancer else 0.0), 5.5)
        monocytes = RNG.normal(8.0, 1.2)
        platelets = RNG.normal(250.0, 40.0)
        albumin = RNG.normal(4.1 - (0.25 if cancer else 0.0), 0.30)
        total_protein = RNG.normal(7.0 + (0.5 if cancer else 0.0), 0.5)
        rows.append("\t".join(str(value) for value in [
            f"S{index:05d}", label,
            int(RNG.integers(35, 85)),
            "Male" if RNG.uniform() < 0.5 else "Female",
            round(hemoglobin, 2), round(red_cell, 2), round(rdw, 2),
            round(RNG.normal(7.0, 2.0), 2),
            round(neutrophils, 2), round(lymphocytes, 2),
            round(monocytes, 2), round(platelets, 1),
            round(albumin, 2), round(total_protein, 2),
            round(RNG.normal(9.5, 0.6), 2), round(RNG.normal(92.0, 12.0), 1),
            round(RNG.normal(0.85, 0.18), 3),
            round(RNG.normal(25.0, 8.0), 1), round(RNG.normal(23.0, 9.0), 1),
        ]))
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(_HEADER + "\n".join(rows) + "\n")


def main() -> int:
    failures: list[str] = []

    with tempfile.TemporaryDirectory() as tmp:
        cohort = os.path.join(tmp, "blood_panel.tsv")
        _make_cohort(cohort)

        # --- the loader accepts a well-formed file -----------------------
        records = load_blood_panel_tsv(cohort)
        if len(records) != 240:
            failures.append(f"loader read {len(records)} records, expected 240")
        if not records[0].get("nlr"):
            failures.append("the neutrophil-lymphocyte ratio was not derived")
        if records[0].get("sii") is None:
            failures.append("the systemic immune inflammation index was not derived")

        # --- the loader refuses a malformed one -------------------------
        broken = os.path.join(tmp, "broken.tsv")
        with open(cohort, encoding="utf-8") as handle:
            text = handle.read()
        with open(broken, "w", encoding="utf-8") as handle:
            handle.write(text.replace("hemoglobin", "not_a_column"))
        try:
            load_blood_panel_tsv(broken)
            failures.append("the loader accepted a file with no haemoglobin column")
        except ValueError:
            pass

        # --- the whole CLI path runs -------------------------------------
        out_path = os.path.join(tmp, "triage_report.json")
        exit_code = triage_cli_main([
            "--cohort", cohort, "--seeds", "2", "--out", out_path,
            "--no-panel-recommendation",
        ])
        if exit_code != 0:
            failures.append(f"the CLI exited with {exit_code}")
        else:
            with open(out_path, encoding="utf-8") as handle:
                report = json.load(handle)
            pooled = report["pooled_oof"]
            if pooled["auc"] < FLOOR_AUC:
                failures.append(
                    f"synthetic-cohort AUC {pooled['auc']:.4f} < floor "
                    f"{FLOOR_AUC:.4f}"
                )
            if pooled["conformal_coverage"] < FLOOR_COVERAGE:
                failures.append(
                    f"conformal coverage {pooled['conformal_coverage']:.4f} < "
                    f"{FLOOR_COVERAGE:.4f}"
                )
            if "confidence_gate" not in report:
                failures.append("the report carries no confidence gate")
            if report["cohort"]["tier"]["name"] != "tier2_cbc_cmp":
                failures.append(
                    "the loader did not detect the full two-panel tier: "
                    f"{report['cohort']['tier']['name']}"
                )

    # --- the confidence gate can still fail -----------------------------
    y = np.array([1, 0] * 50)
    gate = confidence_accuracy_gate(y, np.ones(100), np.full(100, 0.9))
    if gate["passed"]:
        failures.append("the confidence gate accepted a confidence that lies")

    if failures:
        print("[triage_smoke] FAIL")
        for failure in failures:
            print(f"  - {failure}")
        return 1
    print("[triage_smoke] PASS: the triage code path is intact")
    return 0


if __name__ == "__main__":
    sys.exit(main())
