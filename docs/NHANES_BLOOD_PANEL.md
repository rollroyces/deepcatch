# NHANES Blood Panel — the Real Data the Triage Layer Runs On

> **Research use only.** Not a medical device. Not a clinical validation.
> The cohort below is a general-population survey, the labels are
> survey answers and death certificates rather than diagnoses, and the
> numbers are discrimination measurements on an open public dataset. The
> caveats are not a footnote; they are the reason each number below is
> stated with the control it needs.

**What this is:** the first *real* cohort the triage layer has ever been
scored on. Everything before this in
[`docs/TRIAGE_PANEL.md`](TRIAGE_PANEL.md) was either a design argument,
a published cohort's numbers, or a synthetic code-path fixture. This is
21,659 real participants with measured blood chemistry, linked to a real
outcome, scored through the same pipeline.

---

## 1. Provenance

| | |
|---|---|
| **Source** | CDC/NCHS **National Health and Nutrition Examination Survey (NHANES)**, 2011-2012, 2013-2014, 2015-2016 and 2017-2018 |
| **Files** | `DEMO` (demographics), `MCQ` (health questionnaire), `CBC` (complete blood count with the 5-part differential), `BIOPRO` (standard biochemistry profile), and the public-use **Linked Mortality File** |
| **Download** | `https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/<year>/DataFiles/<FILE>_<suffix>.xpt` and `https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/` |
| **Rebuild** | `python scripts/fetch_nhanes_blood_panel.py` — the script downloads, joins, links and writes both cohorts; nothing is hand-edited |
| **Licence** | US federal government work, in the public domain. NHANES is a probability sample of the US civilian non-institutionalised population; the survey weights are carried in the file as extra columns. |
| **Citation** | Centers for Disease Control and Prevention, National Center for Health Statistics. *National Health and Nutrition Examination Survey.* `https://wwwn.cdc.gov/nchs/nhanes/` |

Nothing in these files is simulated. Every value is a measurement from a
named participant, carried through unmodified; the only derived values
are the CBC ratios the layer computes from the differential counts.

---

## 2. The two cohorts

Both files are in the column contract of
[`data/TRIAGE_BLOOD_PANEL_REQUEST.md`](../data/TRIAGE_BLOOD_PANEL_REQUEST.md).

| | `nhanes_blood_panel_contract.csv` | `nhanes_blood_panel_cancer_death.csv` |
|---|---|---|
| Label | **Ever told you had a cancer** other than skin cancer (`MCQ010`) | **Death from malignant neoplasms** (linked mortality, leading-cause recode `002` = C00–C97) |
| n | 21,659 | 21,659 |
| positives | 3,291 | **286** |
| prevalence | **15.2%** | **1.32%** |
| rows carrying the chemistry panel | 21,240 | 21,240 |
| what the label is | a self-reported answer | a death certificate, up to 8 years after the blood draw |
| what the label is **not** | a contemporaneous diagnosis | a diagnosis |

**The two labels answer different questions, and the gap between them
is the most important thing on this page.** "Ever told you had cancer"
counts cancers diagnosed and treated years before the blood draw; a
person cured of breast cancer in 1998 has a completely normal blood
count in 2015, and that dilutes the signal towards chance. "Will die of
cancer" is a future outcome with the blood draw *before* it, so the
systemic derangement the model can see is still there.

### The unit check that had to happen

NHANES ships two columns for several analytes, one in conventional units
and one in SI units, and they differ by the conversion factor:

| Contract column | NHANES variable | Unit | The column that is **not** it |
|---|---|---|---|
| `glucose` | `LBXSGL` | mg/dL | `LBXSGTSI` (mmol/L) |
| `creatinine` | `LBXSCR` | mg/dL | `LBXSCK` (µmol/L) |

Taking the SI columns would have put glucose at 14 and creatinine at 108
and produced a model trained on the wrong scale. The medians are the
check: `LBXSGL` has median 92 (mg/dL), `LBXSCR` has median 0.82
(mg/dL). Every other mapping was checked the same way against its
reference range.

`ast` and `alt` are **empty in these files**: NHANES does not publish
them for these cycles. They are left empty rather than filled, which is
the contract's rule and the model's missing-analyte path — median
imputation plus an explicit missing-indicator column.

---

## 3. What was measured

Command:

```bash
python scripts/nhanes_triage_validation.py \
    --cohort data/nhanes_blood_panel_cancer_death.csv \
    --out results/nhanes_triage_validation.json
```

Five seeds of stratified five-fold cross-validation, the tier-1 model
scored on age + sex + five CBC quantities, the tier-2 model on the same
plus five chemistry quantities, and the **true-confound controls** the
headline AUC has to be read against.

### Cohort A — cancer death (n = 21,659, 286 events, prevalence 1.32%)

| Model | AUC (5 seeds) |
|---|---|
| age alone | 0.8278 |
| sex alone | 0.5215 |
| age + sex | 0.8291 |
| **CBC analytes alone** (no age, no sex) | **0.7231** |
| **tier 1: age + sex + CBC** | **0.8396 ± 0.0007** |
| tier 2: + CMP | 0.8392 ± 0.0005 |

| | tier 1 (CBC) | tier 2 (CBC + CMP) |
|---|---|---|
| Brier | 0.0127 | 0.0127 |
| Expected calibration error | 0.0003 | 0.0003 |
| Calibration slope / intercept | 1.029 / 0.105 | 1.016 / 0.052 |
| Specificity / sensitivity at the 95% threshold | 0.952 / 0.290 | 0.951 / 0.294 |
| Conformal coverage (α = 0.10) | 0.898 | 0.900 |
| Out-of-distribution rate | 0.010 | 0.010 |
| **Confidence gate** | **PASS** (confidence ECE 0.0010) | **PASS** (confidence ECE 0.0011) |

### Cohort B — ever diagnosed (n = 21,659, 3,291 events, prevalence 15.2%)

| Model | AUC (5 seeds) |
|---|---|
| age alone | 0.5388 |
| sex alone | 0.5295 |
| age + sex | 0.5570 |
| CBC analytes alone | 0.5314 |
| tier 1: age + sex + CBC | 0.5714 ± 0.0012 |
| tier 2: + CMP | 0.5840 ± 0.0009 |

Both instruments pass the confidence gate on both cohorts (confidence ECE
0.0075–0.0111), with every confidence bin inside two standard errors of
its observed accuracy.

---

## 4. The three findings, and what they cost

### 4.1 The headline AUC is mostly age, and the blood panel says so

On the cancer-death cohort the headline is 0.8396. **Age alone is
0.8278.** The blood panel's own contribution, over age and sex, is
**+0.0105 AUC**; the CBC analytes on their own, with no demographics,
reach 0.7231.

This is the control that stops the number being quoted wrong. A report
that said "a $8 CBC predicts cancer with AUC 0.84" would be misleading
by 98% of its margin: it is mostly the age structure of the cohort. The
honest sentence is: **a $8 blood panel adds about one AUC point over
age and sex, and the CBC analytes carry about as much as a decade of
age.**

### 4.2 The second draw buys nothing on this cohort

| Cohort | Δ AUC from adding the CMP | Cost |
|---|---|---|
| cancer death | **−0.0004** | $10.56 |
| ever diagnosed | **+0.0126** | $10.56 |

On the cohort with the cleaner outcome the chemistry panel adds
**nothing** — a negative result, measured, on real data, at n = 21,659.
On the diluted-label cohort it adds a measurable but small +0.0126, at
$838 per AUC point.

This is the answer to "when should the second test be triggered", and
it is not the answer the design hoped for: on this evidence, **the
second draw should not be automatic.** It should be triggered by
something other than the model's own uncertainty — and the honest
candidate for that trigger is not in the blood panel at all.

### 4.3 The gate is not yet worth building as a screen

With the thresholds derived from the cohort's own scores
(`derive_tier_thresholds`), on the cancer-death cohort:

| | cancer death | ever diagnosed |
|---|---|---|
| discharge threshold | < 0.0202 (discharged group's cancer rate **0.0050**) | < 0.0842 (**0.0000**) |
| confirm threshold | ≥ 0.1428 (confirmed group's cancer rate **0.1818**) | ≥ 0.1914 (**0.2000**) |
| PPV target (0.20) reachable? | **no** | yes |
| sent to the confirmatory test | 0.15% of the cohort | 9.8% of the cohort |
| cost per cancer detected (gate) | $106,066 | $14,358 |
| cost per cancer detected (test everyone) | $183,521 | $15,897 |

The gate is cheaper per cancer detected in both cohorts, but the
cancer-death cohort's gate detects **2 of the 112 expected detections**:
it is not a screening gate, it is a way of spending 0.15% of the budget
to find almost nothing. The reason is visible in the controls — with
1.32% prevalence and a model whose margin over chance is mostly age,
there is no cut at which a $949 test is worth ordering.

**The honest summary: at this prevalence and with this instrument, a
cheap blood panel does not make an expensive multi-cancer test
worthwhile.** The economics only work in the diluted-label cohort, where
the prevalence is 15% and the gate can be aggressive. Neither cohort
supports the strong version of the original brief.

---

## 5. Limitations

1. **The label is not a diagnosis.** Cohort A's label is a death
   certificate; cohort B's is a self-reported answer. A cohort of
   *contemporaneous* cancer diagnoses — the thing the contract actually
   asks for — would sit between them and would probably land nearer the
   published 0.64–0.77 than either.
2. **NHANES is not a screening population.** It oversamples certain
   groups; the survey weights are carried in the file but **not applied**
   by the pipeline, so the prevalences here are unweighted and the
   variance estimates are understated. A weighted pipeline is a real
   piece of work and is not done.
3. **Age is top-coded at 80** in these cycles, which flattens the
   strongest predictor at the top of the range.
4. **The blood draw precedes the death by up to eight years.** Cohort A
   measures prognosis, not detection. A person who would die of cancer
   in 2025 may have had no disease in 2014; the model's 0.72 on the CBC
   analytes is a mixture of early-detection and late-stage signal.
5. **`ast` and `alt` are absent** from the panel, so the chemistry
   tier is five analytes, not seven.
6. **The cohort is 2011–2018 and American.** It says nothing about a
   Hong Kong population or about any cohort with a plasma cfDNA sample
   attached.
7. **Two endpoints, one dataset.** Every comparison between the cohorts
   is also a comparison between two labels, and the two labels are not
   interchangeable.

---

## 6. Reproducing

```bash
# Fetch and rebuild both cohorts from the CDC (a few minutes, network).
python scripts/fetch_nhanes_blood_panel.py

# The full validation: both instruments, the confound controls, the
# confidence gate and the cascade economics.
python scripts/nhanes_triage_validation.py \
    --cohort data/nhanes_blood_panel_cancer_death.csv \
    --out results/nhanes_triage_validation.json

python scripts/nhanes_triage_validation.py \
    --cohort data/nhanes_blood_panel_contract.csv \
    --out results/nhanes_triage_validation_contract.json
```

`data/` is gitignored in this repository, so the two cohort files are not
committed: they are regenerable by exactly the first command, and the
numbers above are reproducible from them. `results/*.json` is gitignored
for the same reason the repository's other artifacts are.

---

## 7. What this changes in the design

Three things in [`docs/TRIAGE_PANEL.md`](TRIAGE_PANEL.md) were written
before this data existed and are now measured rather than assumed:

| Claim before | Measured |
|---|---|
| "a CBC-based screen reaches AUC 0.77" (published) | 0.72 on the CBC analytes alone in NHANES; 0.84 with age — and the age is most of it |
| "the second draw buys confirmation" (directional) | **−0.0004 AUC** on the clean-outcome cohort, **+0.0126** on the diluted one |
| "the gate cuts the expensive test's volume" | true (0.15%–9.8% of the cohort), but it also loses most of the cancers, and the PPV target is unreachable on the cleaner cohort |

The recommendation therefore narrows: **one draw (CBC), used as a
triage instrument in front of a confirmatory test, with the confidence
score checked against outcomes — and no automatic second draw until a
contemporaneous-diagnosis cohort says otherwise.**
