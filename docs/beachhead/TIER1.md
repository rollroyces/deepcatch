# Tier 1 — the HCC signal is not a healthy-control artefact

**Status: research use only.** This is the retrospective tier: the signal
is measured against the control type the beachhead needs. **The control
cohort is complete** — all 103 hepatitis-B and cirrhosis plasma samples
from publication 6 were fetched, extracted and scored. The artifact is
`results/beachhead_arms.json` and the analysis is
`scripts/beachhead_evaluate.py`.

**The arms below are measured on the headline representation** — the
per-sample-normalised coverage channel (`cn = c100 / median(c100)`), the
channel the pipeline has defaulted to since 2026-12-15. The GC-corrected
channel is measured on the same protocol and is quoted where it differs;
its artifact is `results/beachhead_arms_gc_corrected.json`. The decision
and the full evidence are in [`GC_ARM_DECISION.md`](GC_ARM_DECISION.md).

**The cohort's provenance is committed**: every sample with its FinaleDB
run id, its diagnosis and the sha256 of its fragment file is in
[`results/liver_disease_controls_manifest.json`](../../results/liver_disease_controls_manifest.json),
and the artifact records that manifest's digest.

**What is measured.** The same representation, the same protocol and the
same folds as the benchmark — the per-sample-normalised five-channel DELFI
profile, per-study z-score harmonisation on the train folds,
fold-internal PCA-200, logistic regression, five seeds — scored five ways.

| arm | who | n (pos / neg) | AUC | 95% CI | sens @90% spec |
|---|---|---|---|---|---|
| `hcc_vs_healthy` | HCC vs all healthy controls | 363 / 264 | **0.9813** | 0.9732–0.9894 | 0.9559 |
| `hcc_vs_jiang_healthy_only` | HCC vs the **Jiang** healthy controls only | 363 / 32 | **0.9819** | 0.9685–0.9953 | 0.9669 |
| `hcc_vs_liver_disease` | HCC vs hepatitis B and cirrhosis | 363 / 103 | **0.9590** | 0.9404–0.9777 | 0.9229 |
| `hcc_vs_all_controls` | HCC vs every control there is | 363 / 367 | 0.9750 | 0.9654–0.9846 | 0.9311 |

Every AUC was verified twice: once with `sklearn`'s `roc_auc_score` and
once by a brute-force count of pairwise comparisons (the two agree to six
decimals).

---

## What this says

**1. The signal is not a healthy-control artefact.** The pre-registered
expectation in `protocol/RETROSPECTIVE_TIER1.md` §3.3 was that if the
headline were substantially a healthy-control effect, the liver-disease
contrast would come out at or below 0.60. **It came out at 0.9590**
(0.9404–0.9777) — *below* the healthy contrast's 0.9813, and nowhere near
the pre-registered null. Against hepatitis-B and cirrhosis patients — the
control type the beachhead actually needs — the fragmentomics signal still
separates HCC at 0.959. The n = 35 prefix this was first measured on read
slightly lower; the complete cohort reads 0.9590 on this channel.

**Which channel is the headline changes this contrast, and the difference
is not cosmetic.** On the GC-corrected variant the same contrast reads
**0.9894** (`results/beachhead_arms_gc_corrected.json`) and the healthy
contrast reads 0.9715, so on that channel the liver-disease contrast was
the *stronger* one. On the headline channel the two read the other way
round: 0.9590 against 0.9813. **The headline is the weaker of the two
arms on the liver-disease contrast**, and it was chosen for its transfer,
not for this contrast — an inversion on a held-out publication is not
repairable by a recalibration, and an over-confident score is. Both
readings are reported here because both are measured.

**2. The headline is not inflated by the study structure.** Every one of
the 363 HCC samples is Jiang; the 264 healthy controls are 232 Cristiano
and 32 Jiang. Compare HCC against the **Jiang** healthy controls only —
like for like, both arms inside one study — and the AUC reads **0.9819**
against the mixed contrast's **0.9813**. The two agree to a thousandth, so
the mixed contrast is neither easier nor harder than the study-matched one
on this channel, and the headline is not a study artefact. On the
GC-corrected variant the same pair reads 0.9581 against 0.9715 — there the
study-matched number was the more honest one.

**3. The study-matched liver-disease contrast is the cleanest number
here**, because both arms are Jiang: HCC (89) against hepatitis-B and
cirrhosis plasma (103) from the same publication. It reads 0.9590 on the
headline channel.

**4. The scores are over-confident against every control set, and the
protocol's recalibration step is what repairs that.** The calibration
slope is **0.5092** for the liver-disease contrast, **0.5871** for the
healthy one, **0.6691** against the Jiang healthy controls only and
**0.5397** against every control together. A slope near 1 means the
predicted probabilities mean what they say; a slope near 0.5 means the
probabilities are far too extreme in both directions. **The over-confidence
is the headline channel's main measured weakness, and it is not cosmetic.** It is
also repairable in the way the protocol already assumes: the threshold is
recalibrated in the population the test will run in, and the slopes here
are measured at the *cohort's* 58% prevalence, not the target's 24%. The
GC-corrected variant calibrates better on the liver-disease contrast
(slope 0.9821) and worse on the healthy one (0.6130) — it trades a
repairable calibration defect for an irrepairable transfer failure, and
that trade is stated explicitly in the decision record.

**5. The success criteria are arithmetically reachable at the LR-3
prevalence — and this is not yet the beachhead's claim.** At the stated
LR-3 malignancy prevalence of **0.2407**, the all-controls contrast at
threshold 0.30 reads sensitivity **0.9311**, specificity **0.8972**,
PPV **0.7417** and NPV **0.9762**: all three of the target criteria
(sensitivity ≥ 0.90, specificity ≥ 0.75, NPV ≥ 0.975) hold *simultaneously*
at that operating point, with the NPV close to its floor. The liver-disease
contrast at threshold 0.20 reads sensitivity 0.9504, specificity 0.7766,
PPV 0.5742 and NPV 0.9802.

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
3. **A third arm was measured, and it is degenerate on the GC-corrected
   variant, so it is not reported as a result.** Scoring the external
   samples with a single fold model instead of the average of five gives
   an AUC of 1.0000 on that variant — but all 103 external scores are far
   below every other sample's, and the calibration slope is 2.284
   (`results/beachhead_arms_gc_corrected.json`). That is a sigmoid
   underflow, not a perfect separation, and the number is in that artifact
   only so that it is not mistaken for a finding. **On the headline
   channel the same arm is not degenerate**: it reads 0.9629 with a
   calibration slope of 0.4823 (`results/beachhead_arms.json`). Both
   readings are in the artifacts, and the degenerate one stays flagged as
   the null it is.
4. **The over-confidence is unresolved, and on this channel it is not
   confined to the healthy contrast.** A slope of 0.5092 against the
   liver-disease controls (and 0.5871 against the healthy ones) means no
   threshold shipped from this model can be trusted as a probability until
   it is recalibrated — and recalibration has to be fitted on the
   population it will run in, not on this cohort. This is the cost of the
   switch, and the protocol's recalibration step is the remedy for it.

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
liver-disease patients at 0.9590 on the headline channel — far above the
pre-registered null, so the signal is a liver signal and not a
healthy-control artefact — and it can be carried into the prospective
protocol unchanged, with its over-confidence repaired by the protocol's
recalibration step.** The retrospective tier's own limit is now the binding
constraint — the primary controls have to be nodule-bearing, and no public
cohort here is.

The next measurements are the confounders
(`results/beachhead_confound_stress.json`), the longitudinal schema and
its arms (`docs/beachhead/LONGITUDINAL_SCHEMA.md`), and then the cohort
that only a collaborator can supply.

**No number in this document may be quoted outside the repository
without its n, its prevalence and its evidence label.**
