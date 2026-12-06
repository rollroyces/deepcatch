# Routine Blood Panel Request — the data the triage layer needs

**What this is:** a field-contract request for the routine chemistry that
accompanies a plasma draw. It is what turns the triage layer from a
literature-grounded design into a measured one.

**Why it is needed:** the repository's PHTS, ccRCC, FinaleDB,
immunotherapy and methylation cohorts carry sequencing features and
clinical annotations. None carries a haemoglobin, a platelet count or an
albumin. Without those columns the mutual-information ranking of the
triage layer cannot be computed on this repository's own data, and the
layer's performance claims would rest entirely on other people's cohorts.

**Scope of the ask:** routine chemistry from the **same blood draw** as
the plasma sample if at all possible, so that the blood panel and the
cfDNA are from the same person on the same day. A separate draw is
acceptable but should be dated.

---

## 1. The file format

One TSV, one row per sample, a header row, tab-separated:

```
sample_id	label	age	sex	hemoglobin	hematocrit	red_cell_count	rdw	mcv	mch	wbc	neutrophils	lymphocytes	monocytes	platelets	albumin	total_protein	calcium	glucose	creatinine	ast	alt
```

### Required columns

The tier-1 feature set cannot be derived without these. The loader
refuses a file that is missing any of them, and names the file and the
column in the error — it does not train on whatever happens to be there.

| Column | Unit | Notes |
|---|---|---|
| `sample_id` | — | Must match the sample IDs used by the sequencing cohort |
| `label` | 0 / 1 | 1 = cancer, 0 = control |
| `hemoglobin` | g/dL | |
| `red_cell_count` | 10¹²/L | |
| `rdw` | % | Red cell distribution width — carried in both published CBC models |
| `neutrophils` | % | Percentage differential, not the absolute count |
| `lymphocytes` | % | Percentage differential |
| `monocytes` | % | Percentage differential |

### Strongly recommended columns

| Column | Unit | Why |
|---|---|---|
| `age` | years | The strongest single feature in **every** published routine-lab model |
| `sex` | Male / Female | Same |
| `platelets` | 10⁹/L | Needed for the platelet-lymphocyte and systemic-immune-inflammation ratios |
| `albumin` | g/dL | Adjusted OR 0.16 in the multiple-myeloma model |
| `total_protein` | g/dL | Adjusted OR 11.95 in the same study — the strongest chemistry predictor published |
| `calcium` | mg/dL | Adjusted OR 9.62 |
| `creatinine` | mg/dL | Kidney function; also a confounder to record |
| `glucose` | mg/dL | |
| `ast`, `alt` | U/L | Liver function; the CMP's "M" component |
| `hematocrit`, `mcv`, `mch` | %, fL, pg | Complete the CBC; the derived ratios need some of them |
| `hba1c` | % | Optional; a separate assay, so it usually arrives separately |

### Missing values

**Leave them empty.** Do not write 0, and do not drop the row.

An empty cell is a missing analyte, and the layer handles it with a
median imputation plus a missing-indicator column, fitted on the training
fold. A written 0 is a *value*, and after standardisation it is a value no
real patient has.

### Conventions

* Units: as in the table above, consistently. If a unit has to be
  converted, convert it and say so in the covering note — the layer does
  not do unit conversion.
* Differential counts: **percentages**, not absolutes. The published
  ratios use percentages, and the layer computes them the same way.
* `sex`: `Male` / `Female` (the loader also accepts `M` / `F`).
* `label`: the cancer label **already used by the sequencing cohort**,
  so the two files join without a mapping step.
* One row per sample. If a person was drawn more than once, use separate
  rows and keep the dates somewhere — the layer will treat them as
  independent samples otherwise, which inflates the confidence.

---

## 2. Why these particular analytes

The tier-1 set is five quantities plus age and sex, and that is not
minimalism for its own sake. Two large studies found that a small set
carried the signal and that a bigger model did not carry more:

* **Los et al., *Int J Colorectal Dis* 2025** (28,450 adults, 1.8%
  prevalence): ridge regression on **age + RDW + SIRI + haemoglobin**
  reached AUC 0.77 (95% CI 0.75–0.77) for colorectal cancer.
* **Araujo et al., *Sci Rep* 2024** (396,848 women, 0.72% prevalence):
  ridge regression on **age + NLR + red blood cell count** reached AUC
  0.64 (95% CI 0.64–0.65) for breast cancer, and **LightGBM was slightly
  worse** and less interpretable.

The derived ratios are computed from the differential counts, so the
request asks for three percentages rather than a full differential panel:

| Ratio | Formula |
|---|---|
| `nlr` | neutrophils / lymphocytes |
| `siri` | neutrophils / monocytes |
| `lmr` | lymphocytes / monocytes |
| `plr` | platelets / lymphocytes |
| `sii` | platelets × neutrophils / lymphocytes |
| `aisi` | neutrophils × platelets / monocytes |

---

## 3. The ask, in one paragraph

> For each plasma sample already in the repository, the routine chemistry
> from the same blood draw: a complete blood count (haemoglobin,
> haematocrit, red cell count, RDW, MCV, MCH, white cell count and the
> percentage differential), a comprehensive metabolic panel (albumin,
> total protein, calcium, glucose, creatinine, AST, ALT), plus the
> patient's age and sex. One row per sample, the same `sample_id` and
> `label` as the sequencing cohort, empty cells where an analyte was not
> measured.

---

## 4. What happens when the file arrives

```bash
# The loader refuses a file that is missing a required column, and says
# which one. Tier is detected from the columns that are actually present.
python -m src.triage.cli \
    --cohort data/<your_file>.tsv \
    --seeds 5 \
    --out results/triage_blood_panel.json
```

The report contains the mutual-information ranking of the features, the
out-of-fold AUC with the five-seed spread, the calibration metrics
(Brier, ECE, calibration slope and intercept), the conformal coverage,
the out-of-distribution rate, and the **confidence gate** — a pass/fail
with the per-bin evidence, so the confidence score can be checked against
the outcomes rather than trusted.

Two things are worth knowing before the run:

* **The operating point has to be set at the target prevalence.** A
  threshold chosen on a case-control cohort does not transfer to a
  screening population. The report prints the sensitivity-at-specificity
  table for that reason.
* **The confidence gate can fail.** If it does, the confidence number
  must not be shown to a clinician until the discrepancy is understood.
  That is the gate doing its job, not a failure of the run.

---

## 5. Privacy and handling

* Patient-identifiable fields are **not** requested and must not be
  included. `sample_id` is a study identifier, not a name or a medical
  record number.
* If the cohort requires a data-use agreement, this request is made
  under that agreement and the derived artefacts inherit its terms.
* The layer's outputs are cohort-level statistics. Nothing it produces
  should be publishable at the individual level, and the gate that checks
  the confidence is a cohort-level check by construction.

---

**Related:** `docs/TRIAGE_PANEL.md` for the architecture, the evidence and
the measured tier-0 baseline; `src/triage/` for the implementation.
