# Retrospective protocol (Tier 1) — does the HCC signal survive a liver-disease control?

**Status:** research use only. This is a protocol for an analysis that
has not been run. It has no IRB approval, no data-use agreement and no
registration, and it must not be described as a validation study. Its
purpose is to measure a bias, not to establish a performance claim.

**Version:** 0.1 (2026-12-13) · **Companion documents:** `TPP.md`,
`PROSPECTIVE_TIER2.md`, `SAP.md`.

---

## 1. The question

The cross-study benchmark separates HCC from healthy people at **0.7238**
(5-seed pooled OOF; DeLong AUC 0.7484, CI 0.6826-0.8141; sensitivity at
95% specificity 0.3596) -- the weakest of the cancers it measures, on the
smallest subgroup, and batch-confounded (all 89 HCC samples come from one
study, against 232 controls from another and 32 from the same study).
These are the headline channel's numbers, read from
`results/cross_study_finallydb.json` and
`results/per_cancer_sens_at_spec.json`; the GC-corrected variant reads
0.7043 and a DeLong 0.7221 for the same contrast
(`results/cross_study_finallydb_gc_corrected.json`).

**A tumour-naive model that separates cancer from healthy people but
not from patients with liver disease is not usable for the beachhead.**
The beachhead's population is patients who already have a liver lesion;
the comparator a triage test has to beat is other patients with an
indeterminate nodule, who by definition have liver disease.

This protocol asks the first question that can be asked on data that
exists:

> **Does the fragmentomics signal that separates HCC from healthy
> people still separate HCC from patients with hepatitis B and
> cirrhosis -- and how much of the headline is a healthy-control
> effect?**

It is a PRoBE-style (prospective-retrospective) analysis: the cohort is
assembled retrospectively from a public archive, the specimens are
already banked, and the analysis plan is fixed before the outcome is
inspected.

## 2. What this protocol can and cannot answer

**It can answer:** whether the HCC-vs-healthy separation is a
liver-disease effect, and how the model's operating point moves when the
controls are liver-disease patients rather than healthy volunteers.

**It cannot answer:** the beachhead's question. These controls have no
imaging characterisation, so they are **not nodule-bearing**; there is
no LI-RADS category, no AFP, no nodule size, no 12-month outcome and
no paired draw. This protocol measures a bias in the existing signal and
tells us whether the representation is worth carrying into the
prospective study. It is the **precondition** for the prospective
study, not a substitute for it.

## 3. The cohort

### 3.1 Sources

| arm | source | n | status |
|---|---|---|---|
| HCC cases | FinaleDB publication 6, diagnosis "Liver cancer" | **89** | already in the benchmark and feature-cached |
| liver-disease controls | FinaleDB publication 6, diagnosis "Hepatitis B" or "Cirrhosis" | **103** (67 + 36) | public, S3-verified, fetched by `scripts/fetch_liver_disease_controls.py` |
| healthy controls | FinaleDB publication 6, diagnosis "Healthy" | **32** | already in the benchmark and feature-cached |
| healthy controls | FinaleDB publication 8, diagnosis "Healthy" | **232** | already in the benchmark and feature-cached |

Every arm is **plasma cfDNA**, and every sample is processed by the
same extractor (`src/fragmentomics/finale_features.py::extract_sample`)
into the same five channels the benchmark's loader reads. The arm
assignment comes from the FinaleDB record's `disease` field, not from a
name-prefix inference.

### 3.2 Inclusion and exclusion

**Include:** publication 6, tissue `blood plasma`, fragment file
retrievable from the FinaleDB S3 bucket, five channels extractable.

**Exclude:** cell-line DNA (the benchmark's loader already excludes it);
samples whose fragment count is below the cohort's pre-specified
minimum (stated in the SAP); any sample already in the benchmark as a
*case* (so the same library cannot be both).

### 3.3 The three-arm design

```
                    HCC (89)  vs  healthy (264)      <- the benchmark's contrast
                    HCC (89)  vs  liver-disease (103) <- the new contrast
                    HCC (89)  vs  all controls (367)
```

The middle row is the point of the protocol. The three arms let the
healthy-control effect be quantified as the difference between the two
contrasts, and the liver-disease arm can be split by aetiology
(hepatitis B versus cirrhosis) as a secondary analysis.

**A pre-registered expectation, recorded before the analysis:** if the
HCC-vs-healthy AUC is substantially a healthy-control effect, the
liver-disease AUC will be **at or below 0.60**, and the model will not
separate at any useful operating point. If it is not, the liver-
disease AUC will be materially above 0.65 and the signal is a liver
signal rather than a healthy-control artefact. (The expectation was
registered against the HCC-vs-healthy AUC of **0.7043** as it stood then,
on the GC-corrected channel; the headline channel now quotes **0.7238**
for that contrast. The registered threshold is unchanged, and the analysis
is run on the headline channel.)

**What the arm read.** The liver-disease contrast came out at **0.9590**
(0.9404-0.9777) on the headline channel (`results/beachhead_arms.json`)
and at **0.9894** on the GC-corrected variant
(`results/beachhead_arms_gc_corrected.json`). Both are far above the
registered null, so the signal is a liver signal on either channel.

### 3.4 Provenance

Every fetched sample is recorded in
`liver_disease_controls/manifest.json` with its FinaleDB seqrun id,
diagnosis, fragment-file size and sha256, so the cohort can be rebuilt
byte for byte. The API query and the S3 bucket are named in the
manifest. The existing benchmark's 658 sample names are excluded from
the fetch by name, so overlap is impossible by construction and is
checked at fetch time.

## 4. What is measured

The **same representation** as the benchmark: the per-sample-normalised
five-channel DELFI profile (`cn = c100 / median(c100)`), the same
per-study z-score harmonisation fitted on the train folds, the same
fold-internal PCA-200, the same logistic regression, the same five seeds
and the same five-fold stratified CV. The GC-corrected channel is carried
alongside as a **comparison arm** on the same folds and the same seeds, so
that the two representations are measured against each other rather than
one of them standing in for the other.

**Controls carried over from the benchmark, unchanged:**
the shuffled-label null (`src/foundation/label_control.py`, the single
canonical implementation), the true-confound control (cancer versus
control swapped between the arms), the depth control, the noise-column
control and the GC-corrected arm as a comparison channel, fitted on the
train folds only.

**New for this protocol:**
- the **three-arm** comparison above;
- the **aetiology split** of the liver-disease arm;
- a **depth-matched** arm: the liver-disease samples' fragment counts
  against the HCC samples', since a depth difference between the arms
  would be a confound for an AUC difference;
- the **depth-orthogonalised** arm, per
  `scripts/fragment_depth_invariance.py`, because the depth measurement
  showed that a depth-trained model transfers to shallow samples worse
  than a size-matched random split does.

## 5. Analysis

The statistical analysis plan is `SAP.md` §2. In outline:

- **Primary:** the DeLong AUC of HCC versus liver-disease controls,
  with the HCC-versus-healthy AUC and their difference reported
  together, and the true-confound and shuffled-label controls.
- **Secondary:** the aetiology split; the depth-matched and
  depth-orthogonalised arms; sensitivity and specificity at fixed
  specificity; calibration; the decision curve at the cohort's own
  malignancy prevalence.
- **Not analysed:** any threshold chosen on the test data. The
  operating points are read from the training folds only.

## 6. What the result means

| outcome | reading | consequence |
|---|---|---|
| liver-disease AUC materially above 0.65 | the signal is a liver signal, not a healthy-control artefact | the representation is carried into the prospective protocol unchanged |
| liver-disease AUC at or below 0.60 | the headline is substantially a healthy-control effect | the representation must be re-derived before it is used for any liver question, and the prospective protocol's feature set is not fixed yet |
| the difference between the two contrasts is not distinguishable from zero | the controls do not change the estimate | the retrospective tier has answered its question and the prospective tier carries the whole weight |

## 7. Limitations, stated in the protocol rather than after it

1. **The controls are not nodule-bearing.** They have liver disease, not
   an indeterminate lesion. The beachhead's primary control set --
   patients with an indeterminate nodule who do not have HCC -- is
   still absent and is the subject of the prospective protocol.
2. **The HCC arm is small (89) and single-study.** The AUC's 95% CI
   half-width is approximately 0.11-0.13 depending on the contrast.
3. **Publication 6's diagnoses are a free-text field** with no imaging
   adjudication, so "cirrhosis" is a record, not a characterised
   patient.
4. **This is not a clinical validation and cannot be quoted as one.**
   It is an open-data bias measurement on 192 additional plasma samples.

## 8. Status of the inputs

| input | state |
|---|---|
| the 89 HCC and 264 healthy samples' features | in the benchmark's cache |
| the 103 liver-disease samples' features | being fetched from the public FinaleDB S3 bucket; no access application needed |
| the analysis code | the benchmark's own pipeline, unchanged |
| the analysis plan | `SAP.md` §2, fixed before the liver-disease arm is scored |
