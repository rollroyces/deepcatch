# Prospective observational protocol (Tier 2) — the only protocol that can answer the question

**Status:** research use only, and **not yet submittable**. This
protocol has no IRB approval, no data-use agreement, no registration and
no funding. It is written to be reviewed, corrected and approved; the
decisions marked **DECISION** below are the author's, and two of them
block submission.

**Version:** 0.1 (2026-12-13) · **Companion documents:** `TPP.md`,
`RETROSPECTIVE_TIER1.md`, `SAP.md`.

---

## 1. Why a prospective cohort is unavoidable

The retrospective tier measures a bias in an existing signal. It cannot
answer the beachhead's question, because four of the required data
elements do not exist anywhere in the repository or in the public
caches it holds (`docs/beachhead/DATA_AVAILABILITY_AUDIT.md`):

| required element | exists? |
|---|---|
| benign-liver-nodule controls (FNH, haemangioma, adenoma, dysplastic/regenerative nodule) | **no** |
| LI-RADS category per patient | **no** |
| AFP (and AFP-L3), nodule size, Child-Pugh | **no** |
| a paired repeat draw at 6-12 weeks | **no** in any liver cohort |
| a 12-month HCC outcome label | **no** |

No public dataset named in the repository's own access templates supplies
any of them. **A prospective cohort is not the preferred design here; it
is the only one.**

## 2. Design

**Prospective observational, three-way, two-draw, at a tertiary
hepatology centre.**

### 2.1 Population

Adults (>=18) with cirrhosis or chronic hepatitis B, under HCC
surveillance, whose diagnostic CT or MRI reports an **indeterminate
liver nodule**:

- **LR-3** (observably indeterminate), and
- **selected LR-4** (probably HCC), where "selected" is pre-specified by
  the protocol -- for example LR-4 with a nodule <=20 mm, where the
  malignancy rate is lower and the workup decision is most contested.

**DECISION 1 (author):** the LR-4 inclusion rule. The rate of
malignancy in the enrolled cohort determines every prevalence-dependent
number in the SAP, so the rule must be fixed before enrolment and not
tuned afterwards. A working proposal is in §6.

### 2.2 The three arms, and why the controls are the study

| arm | who | n (see §6) |
|---|---|---|
| **cases** | nodule-bearing, HCC confirmed within 12 months | from the enrolled cohort |
| **primary controls** | nodule-bearing, **no HCC within 12 months** | from the enrolled cohort |
| **secondary controls** | cirrhosis or chronic hepatitis B, **no nodule** | from the same clinic |

**The primary controls are the study.** A control set of healthy
volunteers would answer a different question and would overstate the
performance; the current benchmark's headline is a case-control AUC in
exactly that shape, and its healthy-control dependence is what the
retrospective tier measures.

The secondary controls answer a different and also useful question: does
the score separate "has a nodule" from "has cirrhosis", which is the
false-positive mechanism a screening test would face.

### 2.3 The two draws

| draw | timing | purpose |
|---|---|---|
| baseline | within 4 weeks of the index imaging | the level |
| repeat | **6-12 weeks** after baseline | the delta |

Both are taken before any diagnostic escalation, so that the trajectory
is not contaminated by a biopsy. A **third draw is not required**: the
product is a two-point trajectory, and a third point would make the
schedule harder for exactly the patients who are hardest to bring back.

**DECISION 2 (author):** the repeat window. Six weeks is cheap for the
patient and catches more change; twelve weeks is closer to the imaging
interval and loses fewer patients to dropout. The protocol should
pre-specify **6 weeks as the primary window with a 12-week draw
accepted as a pre-specified sensitivity analysis**, rather than a window
chosen after seeing the dropout rate.

### 2.4 Outcomes

**Primary outcome:** HCC confirmed within 12 months of the index
imaging, by **histopathology or the imaging standard used in the
published LR-3 comparator** -- multiphasic MRI showing a lesion
definite for HCC, or histopathology, or a lesion that met the criteria
and was treated as HCC. The standard is taken from the PSMA PET/MRI
LR-3 study (Catalano et al., *J Nucl Med* 2026), which used
"histopathology or a follow-up MRI within 12 months" as its reference
standard. **A nodule that stays indeterminate for 12 months is a
non-case**, and so is a nodule that resolves.

**Secondary outcomes:** the 6- and 12-month imaging and blood test
results; the actual workup received (biopsy / 3-month repeat /
6-month surveillance); the time to diagnosis; and the change in the
score between the two draws.

### 2.5 What is measured on each draw

The **five-channel fragmentomics profile** this repository already
computes (`src/fragmentomics/finale_features.py`), plus the **per-bin
mean fragment length** (`delfi_100kb_meanlen`, `delfi_5mb_meanlen`),
which the extractor already writes and the benchmark does not use --
it is Jiang 2015's spatial "shortening" signal and it is the natural
length axis for a longitudinal delta, available at no additional data
acquisition cost.

Alongside: LI-RADS category and its major and ancillary features, AFP
(and AFP-L3 where available), nodule size and number, aetiology,
Child-Pugh, age, sex, BMI, and the six clinical risk factors a GALAD
score uses.

## 3. The comparator

**LI-RADS + AFP (and GALAD where AFP-L3 and DCP are available), applied
to the same patients, at the same decision points.** This is the
incumbent the product must improve on, and it is free.

The **external** reference point, for the reader who wants to know what
"good" looks like on this task, is the imaging incumbent: PSMA PET/MRI
on 54 LR-3 observations, sensitivity 92%, specificity 95%, PPV 86%, NPV
97% at a 24.1% malignancy prevalence.

## 4. The endpoints

**Primary:** decision-curve net benefit against LI-RADS + AFP over the
threshold range corresponding to the three branches, at the cohort's own
malignancy prevalence. The analysis is fixed in `SAP.md` §3.

**Co-primary:** a reduction of **>=30%** in the proportion of patients
receiving a biopsy or a 3-month repeat scan, **at no increase in missed
HCC** -- the missed-HCC bound is pre-specified in `SAP.md` §3.3.

**Secondary:** AUC with its DeLong CI, sensitivity at fixed specificity,
PPV and NPV at the cohort's own prevalence, calibration, the aetiology
and severity subgroups, and the longitudinal contribution (a model with
the delta against the same model without it, on the same folds).

## 5. The analysis discipline

Every item that could leak is fixed in advance, and the protocol says
so rather than leaving it to the analyst:

- **Preprocessing, feature selection, harmonisation, PCA, the classifier
  and every threshold are fitted on the training data only.** The
  threshold that produces the three branches is read from the training
  folds; it is never chosen on the test cohort.
- **The fold structure is stratified on the outcome and on the study
  site**, so a site effect cannot masquerade as a signal.
- **The primary analysis is by patient, not by nodule**: a patient with
  two indeterminate nodules contributes one outcome and two draws.
- **The dilution curve is measured, not assumed.** A serial-dilution
  series (tumour fraction 10%, 5%, 1%, 0.5%, 0.1%, 0.05%) built by
  mixing tumour-derived and non-tumour cfDNA at the fragment level,
  scored with the locked model. **The series is a simulation** and every
  output from it is labelled as such.
- **The analysis is registered** (ClinicalTrials.gov or an equivalent
  registry) before the first outcome is inspected, and the plan is
  frozen there.

## 6. Sample size

All of the arithmetic is in `SAP.md` §4 and is computed, not asserted.
The short version:

- **The comparator is LI-RADS** (pooled sensitivity 0.80, specificity
  0.89), so the question is whether the fragmentomics test beats it on
  the same patients.
- **The case arm is cheap.** Showing a sensitivity of 0.90 with a
  one-sided 95% lower bound above 0.80 needs **25 HCC**; a
  five-point non-inferiority bound needs **11**.
- **The control arm is the expensive one.** A specificity of 0.75 with
  a one-sided lower bound above 0.70 needs **203 nodule-bearing
  non-HCC patients**; comparing against the comparator's *observed*
  rate rather than a fixed bound needs **1,251**. **Which of the two
  the study adopts is the single largest driver of the cohort's size**,
  and it is decision D3.
- **An AUC comparison fits.** Detecting a difference between AUC 0.90
  and 0.80 needs about **61 per arm**; between 0.88 and 0.80, about 98
  per arm.
- **A feasible pilot** at an enriched malignancy rate (LR-3 plus
  selected LR-4, roughly 40% malignant) is **120 nodule-bearing
  controls -> about 80 HCC**: enough for the AUC comparison, enough for
  the sensitivity requirement, and short of the specificity floor.
  **The pilot must therefore be described as an AUC-calibration study
  with a well-estimated sensitivity, not as a study that has met the
  specificity floor.**

**DECISION 3 (author):** whether the first cohort is a pilot of the
size above or an adequately powered study -- which turns on whether the
specificity floor is measured against a **fixed** bound (203 controls)
or against the comparator's **observed** rate (1,251 controls). That
choice, not the number of HCC cases, sets the cohort's size.

## 7. What this protocol does not do

- It does not claim regulatory readiness, and it is not a device
  evaluation.
- It does not establish a treatment recommendation; the output is a
  triage suggestion for the clinician, and the clinician decides.
- It does not use healthy volunteers as primary controls, and it does
  not use a synthetic spike-in as a performance estimate.
- It does not assume the tumour-naive representation transfers: the
  retrospective tier's result gates whether the feature set is carried
  over unchanged.

## 8. What has to happen before this can be submitted anywhere

1. **DECISION 1, 2, 3** above.
2. **The primary-control definition** -- the exact nodule entities
   (FNH, haemangioma, adenoma, regenerative and dysplastic nodules) and
   how they are adjudicated, and how "no HCC within 12 months" is
   established for them.
3. **An ethics and data-governance route**: the cohort is identifiable
   clinical data, so the draws, the imaging and the outcomes need a
   data-use agreement and an IRB submission, and the local law (Hong
   Kong PDPO, and the country of each site) has to be satisfied.
4. **A site**: at least one tertiary hepatology centre with a cirrhosis
   surveillance programme and a paired-draw protocol that patients will
   actually attend.
5. **A registration** before the first outcome is inspected.
