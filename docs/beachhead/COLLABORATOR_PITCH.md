# A one-page pitch: the LR-3 indeterminate liver nodule study

**DeepCatch** · research use only · no clinical claim is made anywhere in
this document

---

## The clinical question

A patient gets an ultrasound for liver surveillance and the report says
**"indeterminate nodule, LI-RADS 3"** — or LR-4, if the nodule is large
enough or the reader is cautious. Every radiologist then faces the same
choice, and it is a choice about *waiting*:

| option | what it costs | what it risks |
|---|---|---|
| investigate at once (MRI, biopsy) | false positives, procedures on benign lesions, cost, anxiety | — |
| re-image in three months | a three-month delay if it is cancer | a delay in a disease where the size of the delay is the outcome |
| back to six-monthly surveillance | nothing extra | the same delay, six months instead of three |

There is no blood test that helps with that decision today. AFP alone is
not it: it is raised in a minority of early HCC and raised in pregnancy
and cirrhosis without cancer. GALAD and the other serology panels need
AFP-L3% and PIVKA-II, are built for *detecting* HCC rather than for
*triageing* a nodule, and are validated in populations that do not look
like an LR-3 patient.

## What we propose

**Two plasma draws, 6–12 weeks apart, from patients with an indeterminate
liver nodule, read against their imaging and their serology**, to estimate
the risk of HCC within 12 months and say which of the three options above
to take.

The biological claim we would test is narrow and checkable: *a tumour
that is too small to call on imaging is already changing the fragmentome
of the plasma between two draws.* A blood assay that can see that change
turns "come back in three months" from a reflex into a decision.

## Why it is worth doing, and why us

**The signal is there, and it is not a healthy-control artefact.** Against
hepatitis-B and cirrhosis plasma — the control type this question needs —
the fragmentomics signal separates HCC at **0.9894** (95% CI
0.9825–0.9963), *better* than it separates HCC from healthy volunteers
(0.9715) ([`TIER1.md`](TIER1.md)). The study-matched contrast (0.9581) is
the harder one, so the mixed contrast is not flattering itself.

**Nobody else is in this cell.** Every blood competitor answers "does this
high-risk person have HCC?" — a low-prevalence screening question. Every
imaging competitor answers at one time point. Longitudinal × blood × an
already-imaged indeterminate nodule is empty
([`COMPETITOR_MATRIX.md`](COMPETITOR_MATRIX.md)).

**We bring the analysis, already built and open source.** The feature
extractor, the harmonisation, the statistical protocol (DeLong intervals,
sensitivity at fixed specificity, PPV/NPV at the population's own
prevalence, decision curves), the calibration, the confound controls and
the longitudinal harness all exist and are committed. You bring the
patients.

## What we are asking for

| | |
|---|---|
| **Samples** | plasma, two draws per patient (baseline and 6–12 weeks), EDTA, not hemolysed |
| **Labels** | HCC confirmed within 12 months (histopathology, or the imaging standard in the published LR-3 comparator), or confirmed not-HCC at 12 months |
| **Clinical fields** | LI-RADS category, AFP, AFP-L3%, DCP, nodule size and count, Child-Pugh, aetiology, age, sex |
| **Size** | a pilot first — 120 nodule-bearing controls and 80 HCC, with the escalation rule written down in advance |
| **Governance** | no patient data has to leave your institution: the analysis runs on your side (see [`FEDERATED_EVALUATION_SPEC.md`](FEDERATED_EVALUATION_SPEC.md)), and only aggregate artifacts come back |

## What we will not claim

- No clinical performance claim until a prospective cohort with nodule-bearing
  controls exists. The 103 hepatitis-B and cirrhosis samples are a *better*
  control set for the liver question; they are **not** the beachhead's
  primary control set, because they carry no nodule and no outcome.
- No measured longitudinal performance exists yet: no cohort available to us
  contains a patient with two draws. The longitudinal machinery is exercised
  on a synthetic cohort, labelled `simulation` everywhere.
- No medical-device status, no regulatory submission, nothing for patient use.

## The honest risk, stated first

This is a **risk-weighted triage** study, and the risk is asymmetric: a
false negative means a cancer is followed for three months instead of
being investigated now. That is why the co-primary endpoint is not "lower
NPV" but "**fewer unnecessary short-interval MRI or biopsies without
increasing missed HCC**", and why the protocol fixes the decision rule,
the prevalence it is stated at, and the threshold before the data are
seen.
