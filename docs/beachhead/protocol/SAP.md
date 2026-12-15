# Statistical analysis plan and sample-size scenarios

**Status:** research use only. This plan is written **before** the
analyses it governs. It is not registered yet, and it cannot be
registered until the three decisions in §1 are made.

**Version:** 0.1 (2026-12-13) · **Companion documents:** `TPP.md`,
`RETROSPECTIVE_TIER1.md`, `PROSPECTIVE_TIER2.md`.

**Every number in §4 and §5 is computed by
`scripts/check_beachhead_criteria.py` and its artifact
`results/beachhead_criteria_check.json`**, and every number quoted from
another artifact is checked by `scripts/verify_quoted_numbers.py`.

---

## 1. The decisions this plan depends on

**All four were locked on 2026-12-14**, before the prospective cohort
exists and before any of its outcome data are seen. The reasoning for
each is in `PROSPECTIVE_TIER2.md` §2.1 (D1), §2.3 (D2) and §6 (D3).

| # | decision | **locked as** | effect if it had been left open |
|---|---|---|---|
| D1 | how the success criteria are restated | **prevalence-anchored, decision-curve primary, sensitivity as the binding constraint** — the PPV and NPV are reported at a named population prevalence, never at the cohort's own class balance | the primary endpoint is undefined |
| D1b | the LR-4 inclusion rule | **LR-3 is the primary stratum; LR-4 is admitted only under a rule fixed before enrolment** — the rule is the one in `PROSPECTIVE_TIER2.md` §6, and the malignancy rate it implies is the prevalence the criteria are stated at | the prevalence is undefined, and with it every prevalence-dependent number |
| D2 | the primary-control definition, and how "no HCC within 12 months" is established for a nodule-bearing control | **a patient with an indeterminate nodule whose 12-month outcome is confirmed not-HCC**, established by histopathology, by the published LR-3 comparator's reference standard (follow-up multiphasic MRI within 12 months), or by the lesion resolving; a nodule that stays indeterminate for 12 months is a non-case | the cohort is not enrollable and the outcome is not adjudicable |
| D3 | pilot versus adequately powered cohort | **pilot first** (120 nodule-bearing controls, 80 HCC), with the escalation rule fixed before the pilot is read out | the sample size is undefined, and a pilot read as a powered study produces an interval that cannot support the claim |

Two things are **not** locked, and both are the collaborator's to decide
rather than the analyst's: the governance route (an ethics approval and
a data-use agreement) and the identity of the adjudicating reader. Neither
of them can be pre-specified by this document, and neither of them can be
back-filled afterwards.

## 2. Tier 1 — the retrospective analysis

### 2.1 Population and arms

As in `RETROSPECTIVE_TIER1.md` §3: 89 HCC cases (publication 6, plasma),
103 liver-disease controls (67 hepatitis B, 36 cirrhosis, fetched from
the public FinaleDB S3 bucket), 264 healthy controls (32 from publication
6, 232 from publication 8).

### 2.2 The representation

Unchanged from the benchmark: the per-sample-normalised five-channel DELFI
profile (`cn = c100 / median(c100)`); per-study z-score harmonisation
fitted on the train folds; fold-internal PCA-200; logistic regression;
five seeds (42, 13, 7, 99, 1234); five-fold stratified CV. The
GC-corrected channel is run alongside as a **comparison arm** on the same
folds and the same seeds, with its correction fitted on the train folds
only, per `scripts/load5_gc_corrected.py`. The arms are held in
`results/beachhead_arms.json` (the headline channel) and
`results/beachhead_arms_gc_corrected.json` (the comparison arm).

### 2.3 Endpoints

**Primary:** the DeLong AUC of HCC versus liver-disease controls, with
its 95% CI, reported alongside the HCC-versus-healthy AUC.

**The pre-registered contrast** (fixed before the liver-disease arm is
scored): the difference between the two AUCs. If the healthy-control
effect is real, the liver-disease AUC is expected to be materially
lower.

**Secondary:**
1. the aetiology split (hepatitis B versus cirrhosis);
2. the depth-matched arm (the arms' fragment-count distributions
   compared; a depth difference is a confound for an AUC difference);
3. the depth-orthogonalised arm, per
   `scripts/fragment_depth_invariance.py` -- with the depth axis
   regressed out of the features, fitted per study on the train folds;
4. sensitivity at fixed specificity (95% and 99%), and the DeLong CI of
   each;
5. calibration (calibration slope and intercept, and the
   calibration-in-the-large);
6. the decision curve at the cohort's own malignancy prevalence.

**Controls, carried over unchanged from the benchmark:**
- the shuffled-label null, from the single canonical implementation
  (`src/foundation/label_control.py`), which is a no-op-safe permutation
  of the labels inside the fold blocks;
- the true-confound control (cancer and control arms swapped), which
  must collapse to chance;
- the noise-column control (256 noise columns on the base matrix);
- the depth control.

### 2.4 Multiplicity

The primary endpoint is a single contrast, so no adjustment is needed.
The secondary analyses are **descriptive** and are reported with their
confidence intervals and explicitly labelled as not corrected for
multiplicity. The cohort is a single cohort, and the arms are not
independent samples, so a per-arm test would overstate the evidence.

### 2.5 What is forbidden

- Choosing any threshold on the test cohort. Every operating point is
  read from the training folds.
- Selecting the arms after seeing the result. The arm definitions are
  the diagnoses in the FinaleDB record.
- Adding the liver-disease arm to the benchmark and re-quoting the
  headline. The headline stays 0.9770; the liver-disease contrast is a
  **new** number, reported as such.

## 3. Tier 2 — the prospective analysis

### 3.1 Analysis populations

- **All enrolled** with a baseline draw.
- **All enrolled** with both draws (the longitudinal population) --
  reported alongside the single-draw population, with the difference
  between them reported (a statement about how much the second draw
  costs in attrition, which is itself a feasibility number).
- **All enrolled** with an adjudicated 12-month outcome (the primary
  analysis population).

### 3.2 Models compared

On the same folds, with the same pre-processing, in this order:

1. **LI-RADS + AFP/GALAD** (the comparator; no cfDNA).
2. **cfDNA single-sample** (the baseline draw alone).
3. **cfDNA longitudinal delta** (the delta between the two draws).
4. **cfDNA level + delta** (both, with the clinical covariates).
5. **the full model** (4 plus LI-RADS, AFP/GALAD and the clinical risk
   factors).

The comparison is the same folds and the same pre-processing for every
arm, so the difference between arms is attributable to the arm.

**A complex model must beat the simple baseline.** The longitudinal
delta arm is only reported as a success if it beats the single-sample
arm on the same folds; if it does not, the delta is reported as a
negative finding and the product is the single-sample score with a
longitudinal component that did not help.

### 3.3 The primary endpoint, and the missed-HCC bound

**Decision-curve net benefit** against LI-RADS + AFP, over the
threshold range that maps onto the three branches, at the cohort's own
malignancy prevalence, with the net benefit's confidence interval by
bootstrap over patients (not over nodules).

The co-primary is the **>=30% reduction in biopsy-or-3-month-repeat**
**at no increase in missed HCC**. The missed-HCC bound is stated as: the
number of 12-month HCC cases that the test's 6-month surveillance branch
would have delayed is **at most zero** in the analysis population, and
the upper bound of the 95% CI on that number is **at most 3** -- the
bound is fixed here because it is a clinical-safety statement, not a
performance claim, and it must be fixed before the outcome is seen.

### 3.4 The longitudinal delta: the pre-specified definitions

The delta is defined on the **five channels**, per bin, with the sign
fixed as *repeat minus baseline*. Three candidate summaries are
pre-specified, and **all three are reported**:

1. **the mean delta** of the 100 kb short/long ratio over the bins
   (the simplest, and the one whose behaviour the depth measurement
   predicts);
2. **the delta of the per-bin mean fragment length** (the Jiang
   "shortening" axis, available without new data acquisition);
3. **the changepoint statistic** from `src/longitudinal/bayesian_changepoint.py`
   applied to the per-bin ratio trajectory -- a re-use of existing code,
   **not** a new model.

A composite is **not** fitted: the candidate set is fixed and each
candidate is reported, because a composite selected on the same data
would be the in-domain overfitting the repository has already been
burned by once (the motif block's +0.0077).

### 3.5 Confounder stress tests

Every confounder the literature and this repository's own audits name,
each as a separate arm on the same folds:

| confounder | arm |
|---|---|
| sequencing depth | the depth-orthogonalised arm, per `scripts/fragment_depth_invariance.py` |
| GC bias | the GC-corrected channel as a comparison arm, fitted per fold, alongside the per-sample-normalised default |
| batch / study | the per-study harmonisation, and the true-confound control |
| liver severity | Child-Pugh as a covariate in the model, and the severity subgroup |
| nodule size | nodule size as a covariate, and the size subgroup |
| aetiology | the hepatitis B versus cirrhosis split |
| assay depth over time | whether the baseline and repeat draws are comparable in depth -- a repeat draw at a third of the depth is not the same measurement |

**A model that only holds with the confounder regressed out is
reported as not holding.** That is the rule the motif block failed.

### 3.6 The dilution curve

A serial-dilution series at tumour fractions 10%, 5%, 1%, 0.5%, 0.1%,
0.05%, built by mixing tumour-derived and non-tumour cfDNA **at the
fragment level**, then scored with the locked model. **Every output
from this series is a simulation** and is labelled as one in the
artifact, the figure and the text. The series is a simulation of the
*measurement*, not evidence of clinical performance.

## 4. The sample-size scenarios

Computed, not asserted. The inputs are the published LR-3 malignancy
rate of 24.1% (13 of 54 LR-3 observations, Catalano et al. *J Nucl Med*
2026) and the proposed enrichment.

### 4.1 Why the prevalence anchor changes everything

| prevalence | sens 0.90 / spec 0.75 | NPV | PPV |
|---|---|---|---|
| 24.1% (LR-3) | -- | **0.9594** | 0.5330 |
| 20% | -- | 0.9677 | 0.4740 |
| 10% | -- | 0.9854 | 0.2860 |
| 3.6% (CLiMB, general cirrhosis) | -- | 0.9950 | 0.1185 |

At the LR-3 prevalence, a test at 90% sensitivity and 75% specificity
has a **PPV of 0.53** -- roughly half its positive calls would be false.
The same test in the general cirrhosis population has a PPV of 0.12. **A
number quoted without its prevalence is not a number.**

### 4.2 The comparator

**LI-RADS**, pooled from a meta-analysis (Arian et al., *Cureus*
2023;15(3):e36082): **sensitivity 0.80, specificity 0.89**. The
fragmentomics test has to be better than this on the same patients.

### 4.3 The arms cost different things, and the CONTROL arm is the
expensive one

| requirement | arm | n |
|---|---|---|
| sensitivity 0.90, one-sided 95% lower bound above 0.80 | cases | **25** |
| sensitivity 0.90, one-sided lower bound above 0.75 (non-inferiority, five points) | cases | **11** |
| specificity 0.75, one-sided lower bound above 0.70 | controls | **203** |
| specificity 0.75 against an **observed** comparator rate rather than a fixed bound | controls | **1,251** |

**The case arm is cheap; the control arm is not.** This is the opposite
of the intuition that a rare cancer needs a big cohort: the cases are
enriched by referral, while the specificity floor has to be measured
against the nodule-bearing non-HCC patients, and there are only a few
dozen such patients per centre per year. A design that fixes the
comparator rate at 0.70 needs **203** controls; a design that compares
against the comparator's *observed* rate needs **1,251**. **Which of
those two the study adopts is decision D3**, and it is the single
largest driver of the cohort's size.

### 4.4 The AUC design fits

DeLong comparison of two AUCs, alpha 0.05, power 0.80:

| comparison | n per arm | total |
|---|---|---|
| AUC 0.90 vs 0.80 | 61 | 122 |
| AUC 0.88 vs 0.80 | 98 | 196 |
| AUC 0.92 vs 0.85 | 109 | 218 |
| AUC 0.90 vs 0.85 | 224 | 448 |

### 4.5 The feasible pilot

At an enriched malignancy rate (LR-3 plus selected LR-4, roughly 40%
malignant):

| nodule-bearing controls | HCC | total | enough for the AUC arm? | enough for the sensitivity requirement? | enough for the specificity floor (203)? |
|---|---|---|---|---|---|
| 80 | 53 | 133 | no | yes | no |
| 120 | 80 | 200 | yes | yes | no |
| 160 | 107 | 267 | yes | yes | no |

Without the LR-4 enrichment, at the LR-3 malignancy rate of 24.1%, 120
nodule-bearing controls would yield only **38** HCC -- enough for the
sensitivity requirement but not for the AUC arm. **The enrichment is
what makes the pilot viable**, and it is decision D1.

**Conclusion:** a 120- to 160-control pilot is an **AUC-calibration
study with a well-estimated sensitivity**, not a study that has met the
specificity floor, and it must be described that way. A study that claims
the specificity floor needs **>=203** nodule-bearing non-HCC patients.

### 4.6 The precision the pilot actually buys

| analysis | n | 95% CI half-width |
|---|---|---|
| AUC, 89 cases vs 264 healthy (today) | 89/264 | 0.110 |
| AUC, 89 cases vs 103 liver-disease | 89/103 | 0.129 |
| AUC, 89 cases vs 367 controls | 89/367 | 0.106 |
| sensitivity at 90%, 80 HCC | 80 | 0.066 |
| sensitivity at 90%, 160 HCC | 160 | 0.057 |

## 5. The numbers this plan produces, and what they may be called

| output | may be called |
|---|---|
| the Tier 1 three-arm AUCs and their CIs | a **bias measurement on open data** |
| the Tier 2 decision-curve net benefit | a **single-centre prospective estimate, research use only** |
| the dilution curve | a **simulation** |
| anything computed on the spike-in panel detector | an **in-silico spike-in** |

None of them may be described as clinical performance, as a validation,
or as evidence of regulatory readiness, and none of them may be quoted
without the prevalence it was computed at.

## 6. Reporting

The analysis code, the frozen plan and the artifact are committed
together, and the numbers are checked by
`scripts/verify_quoted_numbers.py` against the artifact that holds
them -- the same discipline the repository already applies to its
headline figures.
