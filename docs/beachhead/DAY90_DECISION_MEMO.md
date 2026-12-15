# Day-90 decision memo: the LR-3 / LR-4 beachhead

**Question the memo answers:** can longitudinal cfDNA triage, in patients
with an indeterminate liver nodule, reduce unnecessary imaging or biopsy
without missing early HCC?

**Answer so far:** *the machinery is built and the signal is real, and
the decisive cohort does not exist yet.* Everything below is labelled
**measured**, **simulation** or **hypothesis**, and nothing in this
repository is a clinical performance claim.

---

## 1. What the 90 days produced

| | |
|---|---|
| **Audit** | `docs/beachhead/AUDIT_SUMMARY.md` — 14 contradicted numbers, 18 stale or overstated claims, 14 unsourced; five P0 defects found and fixed (the API used random weights to output a "cancer" call, read arbitrary file paths, allowed any CORS origin, could not be used from an installed package, and CI never installed the project or tested the API) |
| **Protocol set** | `docs/beachhead/protocol/` — TPP, retrospective and prospective protocols, SAP, and a sample-size calculation that **changed the design**: the case arm is cheap (25 HCC for the sensitivity bound), the control arm is expensive (203 controls for the specificity bound, 1,251 against the measured comparison-group rate) |
| **The retrospective tier** | `docs/beachhead/TIER1.md` — the liver-disease control cohort is **complete** (103 hepatitis-B and cirrhosis samples), and the signal separates HCC at **0.9590** (CI 0.9404–0.9777) against them, against 0.9813 against healthy volunteers — far above the pre-registered null, and *below* the healthy contrast on the headline channel |
| **The longitudinal score** | `docs/beachhead/LONGITUDINAL_SCHEMA.md` — the schema, six arms, the per-batch calibration, and the fail-closed clinical contract. **Every longitudinal number is a simulation**, because no cohort available here contains a patient with two draws |
| **The confounders** | `results/beachhead_confound_stress.json` — the GC correction **costs** 0.0086 AUC (0.9684 with, 0.9770 without) — **measured on the GC-corrected arm**, which is now the variant; 13.2% of the representation's variance is between-study; the liver-disease controls score *below* the healthy ones (0.3560) while HCC scores above both |

## 2. The three findings that change the plan

**1. The headline is not a healthy-control artefact.** This was the audit's
central worry and it is now settled on real specimens: the liver-disease
contrast reads **0.9590** (CI 0.9404–0.9777) on the headline channel, far
above the pre-registered null of 0.60, so the signal is a liver signal and
not a healthy-control effect. On this channel it sits *below* the healthy
contrast (0.9813); on the GC-corrected variant the two read the other way
round (0.9894 against 0.9715). The study-matched contrast reads 0.9819
against the mixed contrast's 0.9813, so the headline is not a study
artefact either.

**2. The GC correction is a no-op on the axis it was built for, and the
arm it produces inverts on a held-out publication.** The repository had
been quoting 0.9684 (GC-corrected) beside 0.9770 (uncorrected) without
saying which is which, and explaining the difference as "GC-axis proxy
detection". **That explanation is measured to be wrong**: the GC axis
carries no class signal (AUC 0.4506 mixed, 0.5098 inside one study), the
correction subtracts a per-bin constant that the harmonisation removes
anyway, and the 0.0086 turns out to be the per-sample median
normalisation. On the held-out publications the two arms are not close:
the per-sample-normalised arm reads **0.9444 / 0.708 / 0.7385** and the
corrected arm **0.2991 / 0.7752 / 0.5261** -- the corrected arm
*inverts* on publication 7. **This was resolved on 2026-12-15**: the
default representation was flipped to the per-sample-normalised channel
and the project's artifacts were re-measured on it. The full evidence is in
[`GC_ARM_DECISION.md`](GC_ARM_DECISION.md).

**3. The score is monotone in liver severity.** The liver-disease controls
score below the healthy ones while HCC scores above both. That is good
news for the biology and a constraint for the product: in an LR-3
population, where everyone has liver disease, the score has to be read
against the patient's severity, not on its own.

## 3. The gap that decides everything

**No nodule-bearing control set exists.** Not in this repository, and not
in any public cohort the audit found. Every control set available —
healthy volunteers, hepatitis-B and cirrhosis plasma — lacks the LI-RADS
category, the AFP, the nodule size and the 12-month outcome that the
product's comparison needs.

This is the honest state of the beachhead: **the representation has been
shown to work on the wrong population.** Everything downstream of it —
the incremental value over imaging, the decision-curve net benefit, the
30% reduction in unnecessary short-interval MRI without more missed HCC —
is untested and untestable without a cohort that only a collaborator can
supply.

## 4. The decision

**Recommendation: proceed to the prospective observational study, as a
pilot, with the analysis run on the collaborator's side.** The
alternative — building more in the repository — has hit its limit: the
next meaningful measurement requires specimens this repository cannot
obtain.

The pilot is the right size first because of what the arithmetic says:
the control arm is the expensive one, and a pilot that is read and then
resized is no longer a pilot. **The escalation rule has to be written
down before the pilot is read out.**

### Go / no-go criteria for the pilot, fixed in advance

| | criterion |
|---|---|
| **Feasibility** | ≥ 90% of enrolled patients have both draws inside the window, and ≥ 90% of those pass the specimen QC |
| **Data quality** | ≥ 95% of the clinical fields in the intake checklist are complete — a field present for 90% of the cohort is a hole that gets imputed in practice |
| **Signal** | the longitudinal delta separates the pilot's cases at an AUC whose **lower 95% bound is above 0.60** in the study-matched contrast — a deliberately low bar, because the pilot is a feasibility study and the interesting question is whether the *delta* carries anything at all |
| **Calibration** | the calibration slope's lower bound above 0.5 on the pilot's own prevalence — the over-confidence measured here (0.5871 against healthy controls, 0.5092 against the liver-disease controls) must not reproduce in the target population |
| **Decision-curve** | a positive net benefit against "investigate everyone" at the pre-specified threshold, at the LR-3 prevalence |

### What would falsify the hypothesis

- the delta arm does not separate the cases in a cohort where the single-sample arm does (the signal is not longitudinal);
- the delta arm separates them **only** in the uncalibrated comparison (the delta is a batch artefact);
- the net benefit is negative at every threshold once the prevalence is
  stated at 0.2407 (the rule reduces unnecessary testing but costs more
  than it saves);
- the incremental value over LI-RADS + GALAD is within noise at the
  pilot's size.

Each of these is a clean, pre-specified, measurable failure — which is
the point of writing them down before the data exist.

## 5. The decisions still open

| | decision | recommendation |
|---|---|---|
| — (closed) | **which representation** | **decided 2026-12-15: the per-sample-normalised channel (0.9770 in cohort)** -- it reads higher, it is the arm the committed external validation was measured on, it is the arm that transfers, and the correction it replaces is a no-op on the axis it was built for. **But neither arm dominates**: the corrected channel fails the *transfer* (it inverts on a held-out publication, which no recalibration repairs) while the per-sample-normalised one fails the *calibration* (slope 0.5092 against 0.9821, which the protocol's recalibration step exists to fix). The beachhead's four contrasts on the chosen channel read 0.9813 / 0.9819 / 0.9590 / 0.9750 — its discrimination holds, and its liver-disease contrast is the **weaker** of the two arms (0.9590 against the variant's 0.9894). The artifacts were re-measured on the new default; see [`GC_ARM_DECISION.md`](GC_ARM_DECISION.md) |
| D1 | the success criteria | **prevalence-anchored**: sensitivity as a constraint, decision-curve net benefit as the primary endpoint, NPV reported at a named prevalence. The original triple (sens ≥ 90% / spec ≥ 75% / NPV ≥ 97.5%) is arithmetically impossible at 24% prevalence, and the retrospective tier shows it is *satisfiable* for this contrast once the prevalence is stated (sens 0.9311, spec 0.8972, NPV 0.9762 at threshold 0.30) — but only for a contrast whose controls are not nodule-bearing |
| D1 | the LR-4 inclusion rule | LR-3 as the primary stratum with a **pre-written** rule for the selected LR-4s. The rule has to exist before enrolment, because the rule sets the malignancy prevalence and the prevalence sets every PPV and NPV |
| D2 | the re-draw window | **6 weeks as the primary window, 12 weeks accepted as a pre-specified sensitivity analysis** — chosen before the dropout rate is known |
| D2 | the primary-control definition | a patient with an indeterminate nodule whose 12-month outcome is confirmed not-HCC; "confirmed" means histopathology, or the imaging standard in the published LR-3 comparator |
| D3 | pilot or powered | **pilot first** (120 controls / 80 HCC), with the escalation rule written down before the pilot is read out |
| — | publishing | **nothing has been pushed, merged, released or submitted.** Every branch and artifact in this repository is local, and the upstream state is unchanged |

## 6. The next 30 days, in order

1. **Finish the document and release pass on the per-sample-normalised
   channel** (no new specimens needed). **The re-measurement was done on
   2026-12-15**: the beachhead's own arms read 0.9813 / 0.9819 / 0.9590 /
   0.9750 on the new default, with the calibration still to be repaired;
   the headline is 0.9770, the depth measurement reads 0.9774
   depth-orthogonalised against a base of 0.9770, and the motif block's
   pooled reading is 0.9833. What is left is the rest of the document pass
   — every document that quotes the old number has to be updated and
   re-checked against its artifact — and the rebuild of the LaTeX, the
   arXiv bundle and the submission PDF. The motif block is the
   interesting one: its in-domain lift was not a representation gain and
   its transfer failed, and that failure was measured against a
   per-sample-normalised base from the start, so the switch does not
   change it.
2. **Fix the protocol's open decisions** (D1–D3) and re-lock the SAP.
3. **Prepare the collaborator package** — pitch, intake checklist and
   federated evaluation spec are written; what is missing is the pinned
   commit and the named study agreement.
4. **Do not contact anyone yet.** The materials are ready; the outreach
   is the user's call.

---

*No number in this document may be quoted outside the repository without
its n, its prevalence and its evidence label.*
