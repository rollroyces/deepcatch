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
| prevalence (unweighted) | 15.19% | 1.32% |
| rows carrying the chemistry panel | 21,240 | 21,240 |
| strata and PSU (for a design-based interval) | 21,659 | 21,659 |
| what the label is | a self-reported answer | a death certificate, up to 8 years after the blood draw |
| what the label is **not** | a contemporaneous diagnosis | a diagnosis |
| prevalence, weighted | **15.46%** | **1.11%** |
| prevalence, unweighted | 15.19% | 1.32% |

**The survey weights are applied.** NHANES over-samples some groups, so
an unweighted fit answers a question about the sample rather than about
the population. The model is fitted with `WTMEC2YR` divided by the four
two-year cycles (the CDC's rule for combining cycles), and every rate
below is weighted. The unweighted numbers are kept beside the weighted
ones so that the difference is visible rather than buried.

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

**Both numbers are given from here on.** NHANES is a complex survey:
some groups are over-sampled and carry more weight, so an unweighted fit
answers a question about the *sample* rather than about the population
the sample stands for. The model is fitted with the survey weights
(`WTMEC2YR` divided by the four two-year cycles, the CDC's own rule for
combining cycles), and the **weighted** column is the population
estimate. The unweighted column is kept beside it, because the
difference between them is itself a measurement: it says how much the
over-sampled groups were distorting the answer.

### Cohort A — cancer death (n = 21,659, 286 events)

| Model | AUC unweighted | AUC weighted |
|---|---|---|
| age alone | 0.8278 | **0.8358** |
| sex alone | 0.5229 | 0.5286 |
| age + sex | 0.8288 | 0.8367 |
| **CBC analytes alone** (no age, no sex) | 0.7159 | **0.7015** |
| **tier 1: age + sex + CBC** | 0.8343 | **0.8394** |
| tier 2: + CMP | 0.8317 | **0.8366** |

| | tier 1 (CBC) | tier 2 (CBC + CMP) |
|---|---|---|
| Weighted Brier | 0.01373 | 0.01374 |
| Weighted expected calibration error | 0.00126 | 0.00162 |
| Conformal coverage (α = 0.10) | 0.900 | 0.899 |
| Out-of-distribution rate | 0.010 | 0.010 |
| **Confidence gate** | **PASS** (confidence ECE 0.0012) | **PASS** (confidence ECE 0.0014) |

Weighted prevalence **1.11%**; the sample's own prevalence is 1.32%.

### Cohort B — ever diagnosed (n = 21,659, 3,291 events)

| Model | AUC unweighted | AUC weighted |
|---|---|---|
| age alone | 0.5387 | 0.5403 |
| sex alone | 0.5296 | 0.5260 |
| age + sex | 0.5567 | 0.5529 |
| CBC analytes alone | 0.5316 | 0.5209 |
| tier 1: age + sex + CBC | 0.5727 | **0.5679** |
| tier 2: + CMP | 0.5839 | **0.5842** |

Weighted prevalence **15.46%**; the sample's own is 15.19%.

Both instruments pass the confidence gate on both cohorts, with every
confidence bin inside two standard errors of its observed accuracy.

## 4. The findings, and what they cost

### 4.1 The headline AUC is mostly age, and the blood panel says so

On the cancer-death cohort the weighted headline is **0.8394**. **Age
alone is 0.8358.** The blood panel's own contribution, over age and
sex, is **+0.0027 AUC**; the CBC analytes on their own, with no
demographics, reach **0.7015**.

This is the control that stops the number being quoted wrong. A report
that said "a $8 CBC predicts cancer with AUC 0.84" would be misleading
by almost all of its margin: it is the age structure of the cohort. The
honest sentence is: **a $8 blood panel adds almost nothing over age and
sex here, while the CBC analytes carry about as much as a decade of age.**

### 4.2 The second draw buys nothing on the clean-outcome cohort

| Cohort | Δ AUC, unweighted | Δ AUC, weighted | Cost |
|---|---|---|---|
| cancer death | −0.0027 | **−0.0029** | $10.56 |
| ever diagnosed | +0.0112 | **+0.0163** | $10.56 |

On the cohort with the cleaner outcome the chemistry panel adds
**nothing** — a negative result, measured, on real data, at n = 21,659.
On the diluted-label cohort it adds a measurable but small amount, at
$647 per AUC point (weighted).

This is the answer to "when should the second test be triggered", and
it is not the answer the design hoped for: on this evidence, **the
second draw should not be automatic.** It should be triggered by
something other than the model's own uncertainty — and the honest
candidate for that trigger is not in the blood panel at all.

### 4.3 The rates the gate rests on, with design-based intervals

The gate's decisions are made on two rates: the cancer rate in the group
it discharges (the rule-out) and the cancer rate in the group it confirms
(the positive predictive value). Both are ratio estimators under a
clustered design, so both get a **design-based** interval — a stratified
cluster jackknife over the 59 strata and 121 primary sampling units the
cohort file carries.

On the cancer-death cohort:

| Rate | Point | 95% design-based CI |
|---|---|---|
| weighted prevalence | 0.01115 | 0.00933 – 0.01296 |
| discharged group's cancer rate (the rule-out) | 0.00429 | 0.00299 – 0.00559 |
| confirmed group's cancer rate (the PPV) | 0.13810 | 0.08623 – 0.18997 |

On the ever-diagnosed cohort the same estimator gives:

| Rate | Point | 95% design-based CI |
|---|---|---|
| weighted prevalence | 0.15463 | 0.14712 – 0.16214 |
| confirmed group's cancer rate (the PPV) | 0.21158 | 0.17990 – 0.24325 |

and **no discharged group at all**: the discharge threshold derived for
that cohort sits at zero, so nobody is ruled out and there is no
rule-out rate to put an interval on.

The third row of the first table is the one that settles the question. The gate's
positive-predictive-value target was 0.20, and the point estimate misses
it — but the **upper end of the design-based interval is 0.190**, so the
miss is not noise: at this prevalence, with this instrument, a cut that
sends 0.16% of the cohort to a $949 test does not reach a 20%
positive predictive value, and the design says so with an interval rather
than a shrug.

The AUC keeps its simple-random-sampling interval, and that is a
deliberate line: an AUC is a U-statistic rather than a ratio of sums, so
its survey linearisation is a different piece of work, and an interval
produced by treating it as a ratio would be wrong. The strata and the
PSU are in the file, so the inputs for that work are in place.

### 4.4 The gate is not yet worth building as a screen

With the thresholds derived from the cohort's own scores
(`derive_tier_thresholds`), on the cancer-death cohort:

| | cancer death | ever diagnosed |
|---|---|---|
| weighted prevalence | 1.11% | 15.46% |
| discharge threshold | < 0.0183 (discharged group's cancer rate **0.0050**) | < 0.0000 (**0.0000**) |
| confirm threshold | ≥ 0.1550 (confirmed group's cancer rate **0.1765**) | ≥ 0.2009 (**0.2000**) |
| PPV target (0.20) reachable? | **no** | yes |
| sent to the confirmatory test | 0.16% of the cohort | 5.93% of the cohort |
| cost per cancer detected (gate) | $108,259 | $15,920 |
| cost per cancer detected (test everyone) | $183,521 | $15,897 |

The gate is cheaper per cancer detected on the cancer-death cohort and
slightly *more* expensive on the ever-diagnosed one, where the
difference is inside the noise. And on the cancer-death cohort the gate
detects **2 of the 112 expected detections**: it is not a screening
gate, it is a way of spending 0.16% of the budget to find almost
nothing. The reason is visible in the controls — with 1.11% prevalence
and a model whose margin over chance is mostly age, there is no cut at
which a $949 test is worth ordering.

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
2. **The weights are applied to the model and to the rates, and the
   rates the gate rests on carry design-based intervals; the AUC's does
   not.** The fit uses the survey weights, and the reported AUC, Brier and
   ECE are weighted. The prevalence, the discharged group's cancer rate
   and the confirmed group's cancer rate get a stratified cluster
   jackknife interval over the 59 strata and 121 PSUs, because they are
   ratio estimators. The **AUC** keeps a simple-random-sampling
   interval: an AUC is a U-statistic, not a ratio of sums, so its survey
   linearisation is a different piece of work, and an interval produced by
   treating it as a ratio would be wrong. The strata and the PSU are in
   the file, so the inputs for that work are in place; they cannot be
   recovered later, because the analysis file is the only place they
   exist.
3. **Age is top-coded at 80** in these cycles, which flattens the
   strongest predictor at the top of the range.
4. **The blood draw precedes the death by up to eight years.** Cohort A
   measures prognosis, not detection. A person who would die of cancer
   in 2025 may have had no disease in 2014; the model's 0.70 on the CBC
   analytes is a mixture of early-detection and late-stage signal.
5. **`ast` and `alt` are absent** from the panel, so the chemistry
   tier is five analytes, not seven.
6. **The cohort is 2011–2018 and American.** It says nothing about a
   Hong Kong population or about any cohort with a plasma cfDNA sample
   attached.
7. **Two endpoints, one dataset.** Every comparison between the cohorts
   is also a comparison between two labels, and the two labels are not
   interchangeable.
8. **The weights are MEC weights.** Blood was drawn at the MEC exam and
   NHANES does not publish a phlebotomy-specific weight for these
   cycles, so the MEC weight is the closest available.

---

## 6. Reproducing

```bash
# Fetch and rebuild both cohorts from the CDC (a few minutes, network).
python scripts/fetch_nhanes_blood_panel.py

# The full validation: both instruments, the confound controls, the
# confidence gate and the cascade economics. --cycles says how many
# two-year cycles the cohort pools; the survey weights are divided by it.
python scripts/nhanes_triage_validation.py \
    --cohort data/nhanes_blood_panel_cancer_death.csv \
    --cycles 4 \
    --out results/nhanes_triage_validation.json

python scripts/nhanes_triage_validation.py \
    --cohort data/nhanes_blood_panel_contract.csv \
    --cycles 4 \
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
| "a CBC-based screen reaches AUC 0.77" (published) | **0.70** on the CBC analytes alone in NHANES; **0.84** with age — and the age is most of it (age alone: 0.836) |
| "the second draw buys confirmation" (directional) | **−0.0029 AUC** on the clean-outcome cohort, **+0.0163** on the diluted one |
| "the gate cuts the expensive test's volume" | true (0.16%–5.9% of the cohort), but it also loses most of the cancers, and the PPV target is unreachable on the cleaner cohort |
| "the survey weights are not applied" (a stated limitation) | **applied**: the fit and the reported AUC, Brier and ECE use `WTMEC2YR / 4`. The intervals are still simple-random-sampling intervals, so that part of the limitation stands. |

The recommendation therefore narrows: **one draw (CBC), used as a
triage instrument in front of a confirmatory test, with the confidence
score checked against outcomes — and no automatic second draw until a
contemporaneous-diagnosis cohort says otherwise.**
