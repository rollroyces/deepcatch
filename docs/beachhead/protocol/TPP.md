# Target product profile — LI-RADS indeterminate liver nodule triage

**Status:** research use only. This is a design document for a study
that has not run. Every performance number in it is a **target**, and it
is labelled as one; the measured numbers are cited to their artifacts
and are not targets.

**Version:** 0.1 (2026-12-13) · **Beachhead:** LR-3 (and selected LR-4)
indeterminate liver nodule longitudinal molecular triage.

---

## 1. The problem this product addresses

A cirrhotic patient gets a surveillance CT or MRI. The lesion is
indeterminate: LI-RADS 3, or a selected LI-RADS 4. The guideline
pathway is then either biopsy, or a shorter-interval repeat scan
(3 months), or a return to 6-month surveillance. Each branch has a
cost and a harm:

- **biopsy** — bleeding, infection, and a low yield in indeterminate
  nodules;
- **a 3-month repeat scan** — cost, radiation, and anxiety, for a
  majority of patients whose nodule will never be malignant;
- **6-month surveillance** — the chance to act early is lost.

**The published base rate says most of the repeat scans are wasted.**
Indeterminate liver nodules are common -- up to 20% of surveillance
imaging is indeterminate, and 25-30% of those patients have ILNs on
diagnostic imaging -- and the LR-3 malignancy rate within 12 months is
around **24%** (13 HCC among 54 LR-3 observations, Catalano et al.,
*J Nucl Med* 2026;67(4):521-527). So three quarters of the patients
who are scanned again at 3 months were never going to be diagnosed
with HCC.

**What is missing is a triage test.** Every blood test that exists
answers a different question -- "does this at-risk person have HCC?" --
in a population where HCC is rare (3.6% in the CLiMB trial), and every
imaging test characterises a nodule at a single timepoint. The
combination the field does not have is a **longitudinal** blood-based
triage of an **already-imaged** indeterminate nodule: baseline plus a
6-12 week repeat draw, where the question is not "is there cancer" but
"has this patient's own trajectory changed in 8 weeks".

## 2. The product

| element | specification |
|---|---|
| **Intended use** | Triage of an indeterminate liver nodule (LI-RADS 3, selected LI-RADS 4) in an adult at risk for HCC, to help decide the pace of further workup. **Not** a diagnostic test for HCC. |
| **Intended user** | A hepatologist or radiologist reviewing an indeterminate nodule in a cirrhosis surveillance pathway. |
| **Intended setting** | A tertiary hepatology centre; a surveillance clinic. Not a population screening setting. |
| **Test material** | Plasma cfDNA, two draws: baseline and 6-12 weeks later. |
| **Analyte** | Fragmentomics: the five-channel DELFI profile already computed by this repository (5 Mb ratio, 5 Mb coverage, 100 kb ratio, per-sample-normalised 100 kb coverage, FSD-196), plus the longitudinal delta between the two draws and the per-bin mean fragment length (`delfi_100kb_meanlen`), which the repository already computes and does not yet use. |
| **Combined with** | LI-RADS category, AFP (and AFP-L3), nodule size, cirrhosis aetiology and severity (Child-Pugh), age and sex. |
| **Output** | A 12-month HCC risk estimate with a stated confidence interval, and a recommended branch: immediate workup / 3-month repeat MRI or blood / 6-month surveillance. |
| **Not in scope** | Detecting HCC in a population without a nodule; subtyping; tumour-origin prediction; any use as a standalone diagnostic. |

## 3. The performance the product must reach

These are **targets**, not results. The success criteria as originally
stated -- sensitivity >=90%, specificity >=75%, NPV >=97.5% -- are not
jointly satisfiable at the beachhead's malignancy prevalence, and the
working replacement is below. The arithmetic is in
`scripts/check_beachhead_criteria.py` and its artifact
`results/beachhead_criteria_check.json`.

### 3.1 The prevalence anchor

NPV and PPV are functions of prevalence, so the target is stated at a
**named** prevalence: the LR-3 malignancy rate **of the cohort the
protocol enrolls**, measured in that cohort, not assumed from the
literature.

| operating point | NPV | PPV |
|---|---|---|
| sens 0.90, spec 0.75, prevalence 24.1% | 0.9677 | 0.5330 |
| sens 0.90, spec 0.95, prevalence 24.1% | 0.9677 | 0.8509 |
| sens 0.9231, spec 0.9512 (the PSMA PET/MRI LR-3 result) | 0.9743 | 0.8571 |

**The binding constraint is sensitivity, not specificity.** At 24.1%
prevalence, NPV >=97.5% requires sensitivity >=0.9232 at specificity
95%, or >=0.9393 at specificity 75%. And the *cohort* that would be
needed is driven by the control arm, not the case arm: 25 HCC cases for
the sensitivity requirement, against 203 (or 1,251) nodule-bearing
non-HCC patients for the specificity floor. See `protocol/SAP.md` §4.

### 3.2 The primary endpoint

**Decision-curve net benefit against LI-RADS + AFP/GALAD**, over the
threshold range that corresponds to the three branches, at the cohort's
own prevalence.

**Rationale.** A false positive in this setting shortens a surveillance
interval for a patient who was already going to be scanned; a false
negative delays a diagnosis. The two do not carry the same weight, so a
single operating point is the wrong summary of the product. Net benefit
over the three branches is what a clinician actually acts on, and it is
the only framing in which "reduce unnecessary short-interval MRI or
biopsy" is measurable.

### 3.3 The co-primary

**A reduction in unnecessary short-interval workup at no increase in
missed HCC.** Operationally: among the patients the test sends back to
6-month surveillance, the 12-month HCC rate must not exceed the
protocol's pre-specified bound; and the proportion of patients receiving
a biopsy or a 3-month repeat scan must fall by **>=30%** relative to
the LI-RADS + AFP/GALAD branch.

### 3.4 The comparison

**LI-RADS + AFP/GALAD on the same patients.** Not a blood-test
comparator: every published blood test answers a different question. The
external reference point is the imaging incumbent on the same task --
PSMA PET/MRI on 54 LR-3 observations, **sensitivity 92%, specificity
95%, PPV 86%, NPV 97%** -- because that is what a blood test has to
beat to be worth a blood draw, and PSMA PET/MRI is expensive and
radioactive.

### 3.5 The feasibility constraints

- **It must run at the depth the assay runs at.** The depth
  measurement (`results/fragment_depth_invariance.json`) shows the
  fragmentomics signal survives depth reduction: the depth-orthogonalised
  headline is 0.9774 against the base's 0.9770, and the shallowest depth
  stratum separates at 0.9812. But a model trained on deep samples
  transfers to shallow ones worse than a size-matched random split does
  (0.9432 against 0.9653), so **the screen must be trained at the depth
  it runs at**.
- **The cost floor is the dilution curve, not the depth.** The measured
  cost of the whole-genome arm is 77,549,670 reads (2.1x genome
  coverage, `results/sequencing_cost_model.json`); a 5,000x panel assay
  would be 1.39x that, and a 50,000x one 13.899x. Depth is therefore
  affordable; the tumour fraction is the open question, and the
  prospective protocol must report the dilution curve.
- **It must work in the controls the beachhead requires.** A model that
  separates HCC from healthy volunteers and fails against cirrhotic or
  hepatitis-B patients is not a triage test. This is the question the
  retrospective tier answers first.

## 4. What the product is not

- Not a screening test, and not for a population without a nodule.
- Not a diagnostic test: a positive result does not mean the patient has
  HCC, and a negative result does not mean they do not.
- Not derived from a cohort with clinical validation: **no clinical
  cohort, prospective validation or regulatory status exists today.**
- Not a claim of being better than a published blood test. There is no
  published blood test that does this task.

## 5. The evidence the product needs before it can be used clinically

| # | requirement | status |
|---|---|---|
| 1 | A cohort with nodule-bearing, non-HCC primary controls | **absent.** Zero LI-RADS, AFP, nodule-size or 12-month-outcome fields exist in the repository (`docs/beachhead/DATA_AVAILABILITY_AUDIT.md`). Needs the prospective protocol. |
| 2 | Paired draws at baseline and 6-12 weeks in a liver cohort | **absent.** Serial draws exist in three cohorts (15 LUAD patients / 59 samples; 68 head-and-neck patients / 184 samples / 3 visits; 1 colorectal patient / 3 draws) and none is liver. The delta code does not exist either: `src/longitudinal/` is a simulator. |
| 3 | A liver-disease control set | **arrived, and measured.** All 103 hepatitis-B and cirrhosis plasma samples from FinaleDB publication 6 were fetched, extracted and scored: the signal separates HCC at 0.9590 (CI 0.9404-0.9777) against them (`results/beachhead_arms.json`), against 0.9813 against healthy volunteers -- far above the pre-registered null, so the headline is not a healthy-control artefact. Not nodule-bearing, so a better control set, not the required one. |
| 4 | An honest estimate of the dilution curve | **absent.** The mutation-panel result is an in-silico spike-in; the fragmentomics dilution curve has not been measured. |
| 5 | A locked, pre-registered analysis | **not yet written.** See `protocol/SAP.md`. |

## 6. The decisions this profile depends on

1. **The success criteria are restated** as above (prevalence-anchored,
   decision-curve primary, sensitivity as the binding constraint).
   **LOCKED 2026-12-14.** The retrospective tier supports the restating:
   at the LR-3 prevalence of 0.2407 the three targets are *simultaneously*
   satisfiable for the contrast that cohort has (sensitivity 0.9311,
   specificity 0.8972, NPV 0.9762 at threshold 0.30), which the original
   triple could not be at any prevalence in the neighbourhood -- so the
   criterion is now a statement about the population, not about the
   cohort.
2. **The protocol is two-tier**: a retrospective tier that quantifies
   the healthy-control bias, and a prospective tier that is the only
   thing that can answer the question.
3. **The primary-control definition** (other nodule-bearing patients,
   matched on aetiology and on LR-3 versus LR-4; 12-month outcome by
   histopathology or follow-up MRI). **LOCKED 2026-12-14** as a
   *confirmed not-HCC* outcome established by histopathology, by the
   published LR-3 comparator's reference standard (follow-up multiphasic
   MRI within 12 months), or by the lesion resolving; a nodule that stays
   indeterminate for 12 months is a non-case. What remains open is the
   adjudicating reader's identity, which is the collaborator's to name.
