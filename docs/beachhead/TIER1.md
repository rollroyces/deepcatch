# Tier 1 — the HCC signal is not a healthy-control artefact

**Status: research use only.** This is the retrospective tier: the signal
is measured against the control type the beachhead needs. **The control
cohort is complete** — all 103 hepatitis-B and cirrhosis plasma samples
from publication 6 were fetched, extracted and scored. The artifact is
`results/beachhead_arms.json` and the analysis is
`scripts/beachhead_evaluate.py`.

**The cohort's provenance is committed**: every sample with its FinaleDB
run id, its diagnosis and the sha256 of its fragment file is in
[`results/liver_disease_controls_manifest.json`](../../results/liver_disease_controls_manifest.json),
and the artifact records that manifest's digest.

**What is measured.** The same representation, the same protocol and the
same folds as the benchmark — the GC-corrected five-channel DELFI profile,
per-study z-score harmonisation on the train folds, fold-internal PCA-200,
logistic regression, five seeds — scored five ways.

| arm | who | n (pos / neg) | AUC | 95% CI | sens @90% spec |
|---|---|---|---|---|---|
| `hcc_vs_healthy` | HCC vs all healthy controls | 363 / 264 | **0.9715** | 0.9604–0.9826 | 0.9421 |
| `hcc_vs_jiang_healthy_only` | HCC vs the **Jiang** healthy controls only | 363 / 32 | **0.9581** | 0.9373–0.9789 | 0.8926 |
| `hcc_vs_liver_disease` | HCC vs hepatitis B and cirrhosis | 363 / 103 | **0.9894** | 0.9825–0.9963 | 0.9725 |
| `hcc_vs_all_controls` | HCC vs every control there is | 363 / 367 | 0.9765 | 0.9671–0.9860 | 0.9532 |

Every AUC was verified twice: once with `sklearn`'s `roc_auc_score` and
once by a brute-force count of pairwise comparisons (the two agree to six
decimals).

---

## What this says

**1. The signal is not a healthy-control artefact.** The pre-registered
expectation in `protocol/RETROSPECTIVE_TIER1.md` §3.3 was that if the
headline were substantially a healthy-control effect, the liver-disease
contrast would come out at or below 0.60. **It came out at 0.9894** —
higher than the healthy contrast, not lower, and the interval (0.9825 to
0.9963) is far from the pre-registered null. Against hepatitis-B and
cirrhosis patients — the control type the beachhead actually needs — the
fragmentomics signal separates HCC *better* than it separates healthy
volunteers. The n = 35 prefix this was first measured on read slightly
lower; the complete cohort reads 0.9894.

**2. But the headline carries a study effect, and it is the other way
round from what one might assume.** Every one of the 363 HCC samples is
Jiang; the 264 healthy controls are 232 Cristiano and 32 Jiang. Compare
HCC against the **Jiang** healthy controls only — like for like, both
arms inside one study — and the AUC falls to **0.9581**. So the
benchmark's 0.9684 is not inflated by the study structure; if anything
the mixed contrast is the *easier* one, and the study-matched number
(0.9581) is the more honest one for a single-study question.

**3. The study-matched liver-disease contrast is the cleanest number
here**, because both arms are Jiang: HCC (89) against hepatitis-B and
cirrhosis plasma (103) from the same publication.

**4. The scores are well calibrated against the liver-disease controls,
and badly calibrated against the healthy ones.** The calibration slope is
**0.9821** for the liver-disease contrast and **0.613** for the healthy
one. A slope near 1 means the predicted probabilities mean what they say.
A slope of 0.613 means the healthy-contrast scores are far too extreme:
the model is right about the ranking and wrong about the confidence. The
same model, the same fold models, the same protocol — the difference is
the control set. Against healthy volunteers the over-confidence is
severe; against liver-disease patients, where the cases sit much closer
to the controls in the representation, it nearly disappears.

**5. The success criteria are arithmetically reachable at the LR-3
prevalence — and this is not yet the beachhead's claim.** At the stated
LR-3 malignancy prevalence of **0.2407**, the all-controls contrast at
threshold 0.30 reads sensitivity **0.9532**, specificity **0.8959**,
PPV **0.7438** and NPV **0.9837**: all three of the target criteria
(sensitivity ≥ 0.90, specificity ≥ 0.75, NPV ≥ 0.975) hold *simultaneously*
at that operating point. The liver-disease contrast at threshold 0.20
reads sensitivity 0.9621, specificity 0.9903, PPV 0.9692 and NPV 0.9880.

**Read that carefully.** It says the representation *can* satisfy the
targets in a population whose prevalence is 24%. It does **not** say the
targets are met in the beachhead's population, for three reasons:

1. the cases here are **established HCC**, not the indeterminate nodules
   the product triages;
2. the controls here are **healthy volunteers and liver-disease
   patients**, not people with an indeterminate nodule;
3. the prevalence is a *stated* population parameter, not this cohort's
   own class balance — the cohort's own balance (363/367) is not the
   prevalence anyone will run in.

What it does establish is that the target is not arithmetically
impossible, which the first version of the criteria was (see
`docs/beachhead/COMPETITOR_MATRIX.md` §4). That was the point of
checking it.

---

## What this does NOT say

1. **These controls are not nodule-bearing.** Hepatitis B and cirrhosis
   patients have liver disease; they do not have an indeterminate liver
   lesion, and they carry no LI-RADS category, no AFP, no nodule size and
   no 12-month outcome. **The beachhead's primary control set still does
   not exist.** This tier narrows the gap; it does not close it.
2. **The prevalence is an input, not a measurement.** Every PPV and NPV
   above is computed at 0.2407. At this cohort's own balance the same
   scores would give different numbers, and quoting them there would be
   the error the evaluator exists to prevent.
3. **A third arm was measured and is DEGENERATE, so it is not reported.**
   Scoring the external samples with a single fold model instead of the
   average of five gives an AUC of 1.0000 — but all 103 external scores
   are far below every other sample's, and the calibration slope is 2.284.
   That is a sigmoid underflow, not a perfect separation, and the number
   is in the artifact only so that it is not mistaken for a finding.
4. **The over-confidence is unresolved for the healthy contrast.** A slope
   of 0.613 means no threshold shipped from this model can be trusted as
   a probability until it is recalibrated — and recalibration has to be
   fitted on the population it will run in, not on this cohort.

---

## Why the liver-disease arm is scored the way it is

The hepatitis-B and cirrhosis samples are **all controls** (label 0), so
they cannot be cross-validated on their own: a fold with one class cannot
train a classifier. They are therefore scored by the model each benchmark
fold fitted on the benchmark's training rows, and the cases are scored
out-of-fold as usual. The benchmark's own 264 healthy controls are **not**
in the liver-disease arm — mixing them in would answer a different
question, and an earlier version of the script did exactly that, which is
why the arm's n_neg is 103 and not 367.

---

## What happens next

The Tier 1 question is answered: **the representation separates HCC from
liver-disease patients at least as well as it separates HCC from healthy
people, so it can be carried into the prospective protocol unchanged.**
The retrospective tier's own limit is now the binding constraint — the
primary controls have to be nodule-bearing, and no public cohort here is.

The next measurements are the confounders
(`results/beachhead_confound_stress.json`), the longitudinal schema and
its arms (`docs/beachhead/LONGITUDINAL_SCHEMA.md`), and then the cohort
that only a collaborator can supply.

**No number in this document may be quoted outside the repository
without its n, its prevalence and its evidence label.**
