# Cohort intake checklist

What a collaborator has to hand over for the LR-3 / LR-4 study to be
runnable at all. Every line is a line the repository currently cannot
fill: **no cohort available to this repository carries any of them**, and
that is the gap this study exists to close.

Check this list before anything else. A cohort that fails line 1 cannot
be rescued by a larger n.

---

## 1. Population — the four questions that decide whether the cohort is usable

| # | requirement | why it is not negotiable |
|---|---|---|
| 1.1 | **Every** patient has an imaging-defined liver nodule (LI-RADS 3, 4, 5, M or TIV) with the **category recorded**, not re-read for this study | the product triages a nodule. A cohort of cirrhotic patients without nodules is a screening cohort, and the screening question is a different one |
| 1.2 | The nodule's **size in mm** and the **number** of nodules are recorded | size is a confounder and a component of the imaging arm; without it the score cannot be read against the imaging |
| 1.3 | **Outcome at 12 months** from the index imaging: HCC confirmed, or confirmed not-HCC | the endpoint is 12-month HCC. A cohort with no outcome follow-up cannot answer the question, whatever its size |
| 1.4 | A **benign** control is a patient with an indeterminate nodule whose 12-month outcome is confirmed not-HCC | the primary controls are nodule-bearing non-HCC patients. Healthy volunteers and liver-disease patients without nodules are a *better control set for the signal* and the *wrong control set for the product* |

## 2. Samples

| # | requirement | note |
|---|---|---|
| 2.1 | **Plasma**, not serum | the whole representation is plasma fragmentomics |
| 2.2 | Two draws per patient: **baseline** (at or before the index imaging) and **repeat** at 6–12 weeks | 6 weeks is the protocol's primary window; a 12-week draw is accepted as a pre-specified sensitivity analysis |
| 2.2a | The draw dates are recorded to the day | the window is an analysis variable and the delta is only interpretable with the interval |
| 2.3 | EDTA tubes, **double-centrifuged within 6 hours**, plasma frozen at −80 °C | a haemolysed or delayed sample changes the fragmentome and there is no way to tell afterwards |
| 2.4 | **cfDNA concentration and library yield** are recorded per draw | sequencing depth is a measured confounder, and the assay has to be run at the depth it was trained at |
| 2.5 | A **pooled QC reference plasma is run in every batch** | the calibration is against the QC material, not against the batch's own patients — a retrospective cohort that runs its cases and its controls in different batches would otherwise have the calibration remove the signal with the batch |
| 2.6 | Tumour tissue, where available, is kept for the tumour-informed panel arm | optional; not required for the primary analysis |

## 3. Clinical layer — every field, no imputation

| field | unit | needed by |
|---|---|---|
| LI-RADS category | 3 / 4 / 5 / M / TIV | the imaging arm, the inclusion rule |
| AFP | ng/mL | the imaging arm, GALAD |
| AFP-L3% | % | GALAD |
| des-gamma-carboxy prothrombin (PIVKA-II) | ng/mL | GALAD |
| age, sex | years, 1/0 | GALAD |
| nodule size, count | mm, n | the imaging arm, the size confounder |
| Child-Pugh class | A / B / C | the calibration subgroup analysis |
| aetiology | HBV / HCV / alcohol / MASLD / other | the calibration subgroup analysis |
| cirrhosis | 1 / 0 | the subgroup analysis |
| platelets, albumin, bilirubin | 10⁹/L, g/dL, mg/dL | BALAD-2, the severity adjustment |
| diabetes, BMI | | the severity adjustment |
| outcome at 12 months | HCC / not-HCC / lost | the endpoint |
| outcome ascertainment | histopathology or the imaging standard | the endpoint's definition |

**A missing clinical input fails closed.** An arm that cannot be built
raises, naming the field it is missing, rather than quietly degrading
into a different arm. If a field will be missing for a large share of
the cohort, say so before the data arrive — a hole in a clinical input
is filled by imputation in practice.

## 4. Governance

- [ ] IRB / ethics approval covering the secondary use of stored plasma
      **and** the re-draw
- [ ] data-use agreement that permits the analysis to run on the
      collaborator's side, with only aggregate artifacts returned (see
      [`FEDERATED_EVALUATION_SPEC.md`](FEDERATED_EVALUATION_SPEC.md))
- [ ] de-identified linkage table held at the site: study id, index
      imaging date, draw dates, outcome — and the specimen id
- [ ] a named clinical contact for adjudication, and a named statistical
      contact for the analysis
- [ ] the decision to run the analysis **blind** to the cfDNA result: the
      imaging and outcome calls are made and locked before any score is
      computed, because the alternative is a study that measures the
      reader's expectation

## 5. What is NOT needed, so nobody spends effort on it

- ~~Tumour-normal sequencing of the same patients~~ — the primary arm is
  tumour-naive
- ~~Matched tumour tissue~~ — enables the tumour-informed arm only
- ~~A 3-year outcome~~ — the endpoint is 12 months
- ~~A second cohort~~ — one cohort with paired draws is worth more than
  two without

## 6. The size conversation, before the first patient is enrolled

The pilot runs first. The arithmetic is in
[`protocol/SAP.md`](protocol/SAP.md) §sample size, and the escalation
rule has to be written down **before** the pilot is read out:

| | controls | HCC |
|---|---|---|
| pilot (LR-3 + a selected LR-4) | 120 | 80 |
| the same pilot restricted to LR-3 only | 120 | 38 |
| sensitivity bound (specificity 0.75, lower bound above 0.70) | 203 | — |
| against the measured comparison-group rate | 1,251 | — |

The last two rows are the difference between a pilot and a powered study,
and they are not interchangeable: **a pilot that is read as a powered
study will produce an interval that cannot support the claim.** Write the
escalation rule down first.
