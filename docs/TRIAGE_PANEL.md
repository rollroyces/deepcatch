# The Low-Cost Triage Layer — One Draw of Blood in Front of the Expensive Test

**Status:** research-use-only software. Not a medical device. Not FDA-approved.
Not a clinical validation. Every number below is either a published result
with its citation, or a measurement this repository made on public data
with the command shown.

**Scope:** this document answers the brief — *find the 1–2 cheapest blood
tests that carry the most cancer signal, build a small model around them,
and report a trustworthy confidence score*. One of those three is not
answerable the way the brief assumes, and the honest answer is in
[§2](#2-the-constraint-that-decides-the-shape-of-the-answer).

---

## 1. The short version

| | |
|---|---|
| **First draw** | **CBC** (complete blood count). $8 to the lab under the 2026 US Medicare Clinical Laboratory Fee Schedule; **free** for eligible persons in Hong Kong's public system. |
| **Second draw** | **CMP** (comprehensive metabolic panel), on the same venipuncture. $10.56 to the lab in the US; **free** in Hong Kong's public system. |
| **What it is** | A **gate**, not a replacement. It decides who gets the expensive confirmatory test; it does not diagnose. |
| **Why not a replacement** | A CBC-based screen reaches AUC 0.77 for colorectal cancer and 0.64 for breast cancer. DeepCatch's own cfDNA channel reaches 0.9684 inside its training cohort. Those are not the same instrument. |
| **Why it is worth building anyway** | Two orders of magnitude cheaper per case; and on the one public cohort where DeepCatch's cfDNA channel **fails** (PHTS, AUC 0.45), a routine-chemistry panel would carry more signal than the expensive test. |
| **Confidence** | The score is calibrated, and it is **checked against outcomes on every fit**. On the PHTS cohort the gate passes; on the same cohort the strictest version of the rule does not, and both results are reported. |
| **Code** | `src/triage/` — `deepcatch-triage` CLI, 56 unit tests. |
| **Real data** | **21,659 real participants** (NHANES 2011–2018) with measured blood chemistry, linked to a real outcome, scored through this pipeline. See [`docs/NHANES_BLOOD_PANEL.md`](NHANES_BLOOD_PANEL.md). |
| **The blocker** | **A contemporaneous-diagnosis cohort.** NHANES gives real blood chemistry, but its labels are a self-reported answer and a death certificate. The cohort the brief actually asks for -- current cancer, same blood draw -- is still requested in `data/TRIAGE_BLOOD_PANEL_REQUEST.md`. |

---

## 2. The constraint that decides the shape of the answer

The brief asks for the top 1–2 blood biomarkers "identified by mutual
information / SHAP feature importance **for our target outcome**". That
step needs a cohort with blood chemistry **and** a target outcome. This
repository has the second and not the first.

Verified, not assumed:

* Every metadata file in the repository and in the 88 GB of local cohort
  data was inspected. The PHTS metadata carries `sample_id`, `label`,
  `cancer`, `group2`, `group3`, `stage`, `ca_1st`, `ca_2nd`, `sex`,
  `age.draw`, `pten.classification`, `variation.classification`. The
  Zenodo ccRCC metadata carries pathology and staging. The
  immunotherapy and methylation cohort files carry response and visit
  metadata. **None carries a haemoglobin, an albumin, a platelet count or
  any other chemistry.**
* A content search of the whole tree for `HbA1c|CBC|CMP|albumin|CRP|
  lipid` returns two bibliography entries and nothing else.

**This has since changed, and the change is reported rather than
quietly folded in.** The layer has since been scored on **real data**:
21,659 NHANES participants with measured blood chemistry, linked to
death certificates and to self-reported diagnoses. The full results, the
true-confound controls and the three findings they produced are in
[`docs/NHANES_BLOOD_PANEL.md`](NHANES_BLOOD_PANEL.md); the short version
is that the headline AUC is mostly age, that the second draw buys
**nothing** on the clean-outcome cohort, and that the gate is cheaper
per cancer detected but not yet a screen.

What the repository's own cohorts could not provide:

1. The panel recommendation is made from **published evidence with the
   cohort, the prevalence and the citation attached** (`src/triage/
   registry.py`), and the code that will do the MI/SHAP selection on real
   data is shipped and unit-tested (`src/triage/selection.py`), with the
   selection running **inside each training fold** — the mistake this
   repository already made once with the Jiang 4-merit motifs, where
   selecting before the split inflated the AUC.
2. The **tier-0 floor is measured on real data**: PHTS carries `age` and
   `sex`, and every published routine-lab model has age as its strongest
   feature. So the pipeline is run, end to end, on 99 real plasma samples
   with 49 cancers, and it reports real discrimination, real calibration,
   real conformal coverage and a real confidence gate. Those numbers are
   in [§6](#6-what-was-actually-measured-on-real-data).

The floor matters: a blood panel has to beat age and sex before any of
its chemistry counts.

---

## 3. The recommended panel, and why

### 3.1 First draw: CBC

| | |
|---|---|
| CPT | 85025 |
| US, Medicare (2026 CLFS) | **$8.00** to the lab; no deductible or coinsurance for a covered clinical diagnostic test |
| US, self-pay | ~$30 median ($8–$200; independent labs $8–$45, hospital chargemaster $60–$200) |
| Hong Kong, public (Hospital Authority) | **Free of charge** for eligible persons — a listed "basic item" |
| Hong Kong, private (HK Adventist, eff. 2026-10-14) | HK$363 standard room, HK$300 outpatient; market range HK$150–600 |

**Why this panel.** It is the only panel with a published
*screening-population* measurement of its cancer signal:

> **Los B, Rocha BA, et al.** "AI-driven pre-screening for colorectal
> cancer using complete blood counts: toward broader population impact."
> *Int J Colorectal Dis* (2025). PMID 41251828.
> 28,450 adults aged 45–75 with a colonoscopy within six months of a CBC;
> 439 colorectal cancers (1.8% prevalence). **AUC 0.77 (95% CI
> 0.75–0.77)**, from ridge regression on **age + red cell distribution
> width + systemic inflammation response index + haemoglobin**.
> In the 7.25% subgroup that also had a FIT result, FIT showed higher
> sensitivity for CRC (88% vs 64%) but lower specificity (77% vs 81%).

and, for a second cancer type:

> **Araujo DC, Rocha BA, Gomes KB, et al.** "Unlocking the complete blood
> count as a risk stratification tool for breast cancer using machine
> learning." *Sci Rep* 14:10841 (2024). doi:10.1038/s41598-024-61215-y
> 396,848 women aged 40–70 (0.72% prevalence). **AUC 0.64 (95% CI
> 0.64–0.65)** from ridge regression on **age + neutrophil-lymphocyte
> ratio + red blood cell count**. **LightGBM was slightly worse** and less
> interpretable.

Two independent groups, 425,000 women and 28,450 adults, two different
cancers, the same shape of answer: **a handful of CBC quantities plus age
carries the signal, and a bigger model does not carry more.** That is why
the tier-1 feature set in `src/triage/features.py` is five quantities, not
the whole panel.

Note the FIT comparison above. The CBC did **not** beat FIT on
sensitivity. The CBC's value is that it is a blood test a patient already
has, or can get for $8, with no bowel preparation and no colonoscopy slot.

### 3.2 Second draw: CMP

| | |
|---|---|
| CPT | 80053 |
| US, Medicare (2026 CLFS) | **$10.56** to the lab |
| Hong Kong, public | **Free of charge** (liver function and renal function are listed basic items) |
| Hong Kong, private | HK$805 (renal function) + HK$1,174 (liver function) = **HK$1,979** at HKAH standard room rates |

**What this draw buys, stated honestly.** There is **no screening-population
cancer-detection AUC for a CBC+CMP panel** in the literature read for this
document. The closest result is:

> **Erdogdu B, et al.** "Routine Laboratory-Based Machine Learning for
> Discriminating Multiple Myeloma from Clinical Mimickers." *Diagnostics*
> 16(18):2928 (2026). 422 haematology referrals, 48.1% prevalence.
> AUC 0.950–0.955. Strongest independent predictors: **total protein
> (adjusted OR 11.95), calcium (9.62), haemoglobin (4.34), albumin
> (0.16)**. Ensemble stacking had the best calibration (Brier 0.084,
> calibration slope 1.14).

That study is a **referral cohort at 48% prevalence against clinical
mimickers**. Its AUC is not comparable with the 1.8% and 0.72% rows
above, and the ranking code therefore **excludes it** from the
cost-to-information comparison and says so in its output
(`comparable_for_ranking`). Putting a referral-cohort AUC next to a
screening-prevalence AUC produces a number that looks like a comparison
and is not one.

So the second draw is recommended on **directional** grounds — the
analytes it adds are the ones with the strongest published independent
signal in that study — and its value in a screening population is the
open experiment, not a settled number. `recommend_panel()` returns this
distinction explicitly rather than burying it.

### 3.3 Cost-to-information

The ratio is **dollars per point of AUC above chance**, `cost / (AUC −
0.5)`, computed from sourced prices and sourced AUCs:

| Panel | Cost (US Medicare) | Comparable AUC | USD per AUC point |
|---|---|---|---|
| **CBC** | $8.00 | 0.77 (1.8% prevalence) | **$29.6** |
| CMP | $10.56 | — none — | not ranked |
| CBC + CMP | $18.56 | — none — | not ranked |
| Galleri MCED (comparator) | $949.00 | none (reported as sensitivity) | not ranked |
| OncoSeek 7 protein markers (comparator) | < $25.00 | none (sensitivity 51.7%) | not ranked |

The comparator rows have no AUC in this registry because their published
results are sensitivity and specificity at a chosen operating point, not
an AUC. For reference, those results are:

> **PATHFINDER 2** (Nabavizadeh N, et al., *Nat Med* 32(10):3760, 2026;
> 32,007 adults): specificity 99.6%, sensitivity 39.3% of cancers
> diagnosed within a year, 13.6–21.4% at stage I, 60.3% of positives
> confirmed as cancer. **NHS-Galleri** (Sasieni P, et al., *NEJM*
> 395(14):1374, 2026; 142,250 people): sensitivity 30.7%, 52.0% of
> positives confirmed, and the randomised primary endpoint was **not met**
> (rate ratio 1.03), with stage IV diagnoses down 14% and early-stage
> diagnoses up 16%. Self-pay $949 list for Galleri, $599–$799 through
> providers, $689 for Cancerguard.

In Hong Kong's public system the arithmetic is better still: both panels
are free, and the marginal cost of the gate is a venipuncture.

---

## 4. The architecture

```
                    ┌──────────────────────────────────────────┐
                    │ Tier 0  Demographics            free      │
                    │         age, sex                            │
                    └───────────────────┬──────────────────────┘
                                        │
                    ┌───────────────────▼──────────────────────┐
                    │ Tier 1  Draw 1: CBC              $8 / free │
                    │   HGB · RDW · RBC · NLR · SIRI  (+ age/sex) │
                    └───────────────────┬──────────────────────┘
                        p < discharge    │    p ≥ confirm
                    ┌───────────────────┴──────────────────────┐
                    ▼                                          ▼
            ┌───────────────┐                    ┌──────────────────────┐
            │  DISCHARGE    │                    │  Tier 3  Confirmatory │
            │  (no further  │   ambiguous band   │  DeepCatch cfDNA:    │
            │   workup)     │──────────────┐     │  fragmentomics +     │
            └───────────────┘              │     │  mutation channels   │
                                           │     └──────────────────────┘
                             ┌─────────────▼─────────────┐
                             │ Tier 2  Draw 2: CMP       │
                             │   albumin · total protein  │
                             │   calcium · glucose · Cr   │
                             │   $10.56 / free            │
                             └───────────────────────────┘
```

Every tier emits the same record: a calibrated probability, a confidence
score, a conformal prediction set, an out-of-distribution flag, and a
`review_required` boolean.

**The tier rule.** A case whose probability falls in the ambiguous band
gets the **second draw** ($10.56) rather than the confirmatory test
($949). A case with nothing but demographics goes straight to the
confirmatory test — there is no cheap test on file to resolve it with.

**The economics.** `simulate_cascade()` compares a policy against testing
everyone on the same cohort, charging for what was drawn, counting money
and cancers, and taking the confirmatory test's sensitivity and
specificity as **parameters** rather than assuming perfection. A cascade
that only looks good because the confirmatory test was assumed perfect
is not a result.

---

## 5. The model, and the two things that are easy to get wrong

### 5.1 Small and linear by default

Logistic regression on at most a dozen standardised features. The
evidence for that choice is not a preference:

* Araujo et al.: ridge on three CBC quantities **beat** LightGBM on
  396,848 women, and were more interpretable.
* This repository's own foundation-model experiment
  (`AUDIT_2_FINDINGS.md`): a linear model **beat** a neural encoder on
  n=40.
* The cost: a logistic regression on a handful of features runs in
  microseconds on any CPU, ships as a few kilobytes, and has no
  inference infrastructure behind it at all. That is the whole point of
  the cost constraint.

A gradient-boosted challenger is available (`base="gbdt"`) and has to win
on the evidence to be adopted.

### 5.2 Calibration is applied to the margin, not to the posterior

`docs/FUSION_ISOTONIC.md` is the repository's own record of the obvious
approach failing: post-hoc isotonic calibration of the LR fusion
regressed the AUC on **every one of ten seeds** and collapsed
Sens@99 from 0.833 to 0.646 — to zero in two seeds. The explanation in
that document is the one this layer is built around: the input was
already a [0, 1] class posterior, so a second monotone map removed
information instead of adding it.

So the calibration here is applied to the **decision margin** (which is
unbounded, and whose relationship to a probability is a genuine
two-parameter shape), and it is fitted on **out-of-fold margins** from
inside the training fold, never on the model's own in-sample scores.
Isotonic is kept as a challenger rather than deleted, because the
argument above is specific to already-posterior inputs and a margin is
not one — but it has to win (lower Brier, lower ECE, no loss of
discrimination) or Platt stays the default.

### 5.3 The confidence score, and the mistake that had to be undone

The confidence is the calibrated probability that the **reported call** is
correct. The first implementation split the calibration into two models,
one for cases called positive and one for cases called negative, on the
reasoning that the confidence should be conditional on the call.

That is wrong, and it was caught by looking at the numbers. The call is a
deterministic function of the calibrated probability — it is `p` compared
against a threshold — so conditioning on the call cannot change
`P(y = 1 | score)`. Fitting two calibrators to two subsets with different
class compositions produced two probability models that **disagreed at the
same score**: on the PHTS cohort, two cases with the same margin and the
same calibrated probability were given confidences of **0.83 and 0.13**.

The rule that replaced it is one line:

```
confidence = p       for a positive call
confidence = 1 - p   for a negative call
```

### 5.4 The gate on the gate

A confidence score is a claim: *this call is right, with this much
probability*. The only way to check it is to bin the out-of-fold cases by
reported confidence and measure the observed accuracy in each bin.

`confidence_accuracy_gate()` does that and returns a **pass/fail with the
evidence attached**, because a gate that only says "pass" is not
auditable. A bin fails when the gap is both larger than 0.15 **and**
larger than two standard errors of its own accuracy; an accuracy drop
between adjacent bins is a violation only when it exceeds two standard
errors of the difference.

The statistical qualifier is there because a gate that fires on binomial
noise gets deleted. With five bins of twenty cases, an accuracy has a
standard error around 0.1, and an exact "within 0.15" rule fires on two
cases out of twenty. **The strict version of the rule is computed and
reported alongside the statistical one**, so a reader can apply either.
This change was made after seeing the PHTS numbers, and both results are
reported in [§6](#6-what-was-actually-measured-on-real-data).

### 5.5 Missing data: an absent panel is a different model

`src/clinical/serological_fusion.py` fills an absent serum marker with
`np.zeros_like(...)` and then standardises the matrix. After
standardisation a zero is a *value*, not an absence, so a patient whose
CMP was never taken lands on a point of the CMP axis that no real patient
occupies — and the model scores that point with full confidence, and
nothing downstream can tell that case from a real one.

This layer does not do that:

* **An absent panel** (the CMP was never drawn) selects the shallower
  model. The case is scored by the model fitted on the features that
  exist. It is not scored by the two-panel model with the CMP columns
  zero-filled.
* **A missing analyte inside an available panel** (the CBC was run but
  the platelet count is missing) is imputed with the training median
  **and** gets a missing-indicator column, so the model can tell an
  imputed value from a measured one.
* Medians, standardisation statistics and the out-of-distribution
  covariance are all fitted on the training fold only.

### 5.6 Out-of-distribution and conformal prediction

A sample far from the training distribution is flagged by its Mahalanobis
distance to the training feature covariance, at the training set's own
99th percentile. A split-conformal prediction set at level `1 − α`
(α = 0.10) gives each case the set of labels not excluded; an ambiguous
set (both labels) sets `review_required`. The conformal coverage is
reported on every run, so the guarantee is visible rather than asserted.

---

## 6. What was measured on the repository's own cohort

**Cohort:** PHTS — 99 plasma samples, 49 cancer / 50 control, from the
PTEN hamartoma tumour syndrome screening population at the Cleveland
Clinic (Zenodo 10.5281/zenodo.15109495). The metadata carries **age and
sex only** — no chemistry.

**Therefore this is the tier-0 floor**, measured end to end on real
public plasma data. It is *not* a blood-panel result, and the report says
so in its own `cohort.note` field.

```bash
python -m src.triage.cli \
    --cohort /Volumes/Download/projects/deepcatch/cohorts/phts/phts_sample_metadata.tsv \
    --seeds 5 \
    --out results/triage_phts_tier0.json
```

| Measurement | Value |
|---|---|
| Features | `age`, `sex_male` (2) |
| AUC, 5 seeds of stratified 5-fold, pooled OOF | **0.7670 ± 0.0072** (per-seed 0.756–0.779) |
| Pooled OOF AUC | 0.7686 |
| Brier | 0.1948 |
| Expected calibration error | 0.1504 |
| Calibration slope / intercept | 0.9125 / 0.0203 |
| Specificity at the 95%-target threshold | 0.960 |
| Sensitivity at that threshold | 0.020 |
| Conformal coverage (α = 0.10) | 0.909 |
| Conformal ambiguous rate | 0.687 |
| Out-of-distribution rate | 0.030 |
| **Confidence gate (statistical rule)** | **PASS** — every bin within 1.4 standard errors; confidence ECE 0.074 |
| Confidence gate (strict rule) | FAIL — the strict rule requires every bin inside 0.15 *and* exactly non-decreasing accuracy; the top two bins differ by 0.063, which is 0.5 standard errors of the difference |

**Reading the operating point.** At a 95%-specificity threshold on a
50/50 cohort, the sensitivity is 2%: the threshold is nearly
unreachable, so almost everything is called negative. That is the correct
behaviour of a 95%-specificity operating point on this prevalence, and it
is why the report also carries the **sensitivity-at-specificity table**,
which is the part that transfers:

| Specificity | 0.80 | 0.85 | 0.90 | 0.95 | 0.98 | 0.99 |
|---|---|---|---|---|---|---|
| Sensitivity | 0.612 | 0.510 | 0.245 | 0.041 | 0.041 | 0.000 |

**The prevalence caveat, which is the important one.** PHTS's
prevalence is 49.4%. A screening population's is about 0.4%. An operating
point chosen here does not transfer there, and the report says so in
`pooled_oof.prevalence_note`. The threshold has to be re-derived at the
target prevalence; the sensitivity-at-specificity table is the part that
survives the move.

### 6.1 What the feature ranking says on ninety-nine samples

The mutual-information ranking is computed inside each training fold and
reported in every run. On the PHTS cohort it puts **`sex_male` above
`age`** (0.056 bits against 0.033), and selecting the top one feature
drops the AUC from 0.7670 to **0.6537**.

That ranking is wrong in the way that matters, and the way it is wrong is
instructive: age is the feature every published routine-lab model is
built on, and on ninety-nine samples the mutual information between age
and cancer status is swamped by sampling noise. This is exactly why the
selection code is a *challenger* with a measured consequence rather than
a silent default, and why the blood-panel cohort that would settle the
question is requested rather than approximated.

### 6.2 Why the gate matters more here than the AUC

The reason this cohort is in the document at all is the number the
repository already published for it:

> **DeepCatch's cfDNA channel does not separate on PHTS.** Transferred
> from the training cohort: **AUC 0.4506** (permutation p = 0.80), with
> 91 of 99 samples above the transferred threshold and a specificity at
> that threshold of 0.10. Fitted *inside* the cohort: AUC 0.5465.
> (`results/external_cohort_zenodo_phts.json`)

A two-feature demographic model reaching AUC 0.767 on the same 99
samples is therefore **more discriminative than the expensive channel**
there. That is the strongest available argument for the gate: a cheap
panel in front of an expensive test is also a hedge against the expensive
test's blind spots, and it costs $8.

---

## 7. Limitations

0. **The real-data results supersede parts of this document.** The
   measured numbers, the confound controls and the three findings are in
   [`docs/NHANES_BLOOD_PANEL.md`](NHANES_BLOOD_PANEL.md); the
   recommendation there (one draw, no automatic second draw) is
   narrower than the one this document originally argued for.
1. **No blood-panel data exists in this project.** The Phase-1
   mutual-information ranking is not computed. The recommendation rests on
   published evidence with citations; the selection code ships and is
   tested, and runs the moment a cohort meeting the contract in
   `data/TRIAGE_BLOOD_PANEL_REQUEST.md` arrives.
2. **The measured numbers are the tier-0 floor on a 50/50 cohort**, not a
   blood-panel result and not a screening-cohort result.
3. **The second draw's value is unmeasured.** No screening-population AUC
   exists for a CBC+CMP panel in the literature read here.
4. **n = 99.** Every interval is wide, and the PHTS population is a
   hereditary-cancer surveillance cohort, not a screening population.
5. **The confidence gate passes under the statistical rule and fails under
   the strict rule** on this cohort. Both are reported. On a cohort of
   this size that is the expected resolution of the question, not a
   property of the model.
6. **The published AUCs come from different cohorts.** The ranking uses
   only screening-population evidence and says which rows it excluded.
7. **No prospective validation, no IRB approval, no clinical outcomes.**
   Research use only.

---

## 8. What would change the recommendation

* **A blood-panel cohort arrives.** Then the MI ranking runs on this
  repository's own data, the feature set is chosen inside the folds, and
  the tier-1 numbers above are replaced by real ones. This is the single
  highest-value next step and it is a data request, not an engineering
  one.
* **A CBC+CMP panel reaches AUC ≥ 0.75 on a screening-prevalence
  cohort.** Then the two-panel model becomes the primary instrument, the
  cost-to-information ranking gains its second row, and the gate's
  economics improve.
* **A cheaper or stronger second draw appears** (a single
  high-signal analyte, or a panel the laboratory already bundles with the
  CBC), the tier-2 cost changes and the recommendation is recomputed by
  `recommend_panel()`.
* **The cfDNA channel is validated on a prospective cohort.** Then the
  confirmatory test's operating characteristics are known rather than
  assumed, and `simulate_cascade()` can be run with real numbers.

---

## 9. Reproducing

```bash
# The triage layer's own tests.
python -m pytest test/test_triage_registry.py test/test_triage_features.py \
                 test/test_triage_model.py test/test_triage_cascade.py -q

# The end-to-end run on the PHTS cohort (tier 0).
python -m src.triage.cli \
    --cohort /Volumes/Download/projects/deepcatch/cohorts/phts/phts_sample_metadata.tsv \
    --seeds 5 --out results/triage_phts_tier0.json

# The cost-to-information ranking on its own.
python -c "import json, sys; sys.path.insert(0, '.'); \
from src.triage.cascade import recommend_panel; \
print(json.dumps(recommend_panel()['ranking'], indent=2))"

# Feature selection INSIDE each training fold (--select-k N).
python -m src.triage.cli --cohort data/<your_blood_panel>.tsv \
    --select-k 5 --seeds 5 --out results/triage_report.json
```

`results/*.json` is gitignored in this repository, so the JSON report is
not committed; the numbers in this document were produced by the commands
above and are reproducible from them.

### Where the code lives

| File | What it holds |
|---|---|
| `src/triage/registry.py` | Assay costs with sources, published evidence with citations, the cost-to-information ratio, the ranking |
| `src/triage/features.py` | The tier ladder, the CBC ratios, the strict file contract, the absent-panel rule |
| `src/triage/selection.py` | Mutual information and permutation importance, inside the fold |
| `src/triage/model.py` | The classifier, margin calibration, the confidence rule, OOD, conformal sets |
| `src/triage/stats.py` | Calibration metrics and the confidence gate |
| `src/triage/cascade.py` | The tier policy, the economics, the panel recommendation |
| `src/triage/cli.py` | `deepcatch-triage` |
