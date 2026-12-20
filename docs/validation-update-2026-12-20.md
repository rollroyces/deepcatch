# Validation update — 2026-12-20

Three pre-declared validation exercises were run after the v2.6.2
release and JOSS submission. None changes the headline representation
or any previously reported number; all three point the same way.

## 1. Locked leave-one-study-out (2026-12-19)

Protocol frozen before extraction: five arms (per-sample-normalised
base, GC-corrected base, base + 4-mer end motifs, motifs only,
simplified base with nested training-only selection), train-global
harmonisation only, thresholds locked from training-study OOF scores,
both directions reported separately, 627 FinaleDB samples
(Cristiano 506, Jiang 121). Features were independently re-extracted;
base-arm replication matched committed artifacts within 0.003 AUC.

| Direction | Base AUC | sens@99% spec | Locked-threshold specificity |
|---|---|---|---|
| Cristiano → Jiang | 0.929 | 0.562 | 0.000 (nominal 95% and 99%) |
| Jiang → Cristiano | 0.668 | 0.161 | 0.047 / 0.177 |

No arm improved sens@99% over base in both directions. Every arm's
training-locked threshold collapsed on held-out controls
(specificity 0.00–0.36 at nominal 95–99%). Motif and GC gains seen
in pooled/self-zscore analyses do not survive single-sample
train-global processing. True-confound controls confirm the
representation identifies study almost perfectly (AUC ≈ 1.000).

## 2. Frozen healthy reference (2026-12-20)

One pre-declared variant: scaler fitted on training-study healthy
controls only, everything else unchanged. Ranking improved in both
directions (AUC 0.940 / 0.681; sens@99% 0.663 / 0.226) but
locked-threshold specificity remained ≈ 0. It failed the
pre-declared success criterion, so no further normalisation
variants will be tried on this public data.

A FinaleDB audit confirms no third study with usable healthy
controls is available open-access (Snyder: 4 healthy; Sun and
Adalsteinsson: none; Burnham/Rabinowitz: labels missing). Larger
cohorts (LUCAS/Mathios, liver fragmentome validation) are
controlled-access and require institutional application.

## 3. External validation on Zhou et al. CRAG cohort (2026-12-20)

Zenodo 6914806 (CC-BY): 25 matched breast-cancer pairs and 8 matched
early-stage HCC pairs, case/control processed in the same batch.
hg19 fragment coordinates lifted to hg38 (~93% mapped), identical
feature definitions, Cristiano-trained base model, thresholds locked
from Cristiano OOF scores; Zhou data influenced no decision.

| Variant | Subset | AUC | sens@95% spec | Locked-95% sens/spec |
|---|---|---|---|---|
| train-global | all 66 | 0.777 | 0.000 | 0.939 / 0.455 |
| train-global | breast 50 | 0.718 | 0.000 | 0.920 / 0.440 |
| train-global | HCC 16 | 0.953 | 0.625 | 1.000 / 0.500 |
| frozen healthy | all 66 | 0.769 | 0.061 | 0.364 / 0.939 |
| frozen healthy | HCC 16 | 0.969 | 0.750 | 0.375 / 1.000 |

Ranking partly transfers; absolute scores and locked thresholds do
not, in either scaler variant. Sensitivity at 95% specificity is
near zero for early-stage breast cancer in this cohort.

## Decision

Stop adding features/models on public data. The bottleneck is assay
standardisation, a frozen reference panel, and a real standardised
cohort with disease controls — not model capacity. DeepCatch's
defensible position remains an artifact-first benchmark and
independent-validation evidence base. Code stays frozen during JOSS
review; this document is the record of why.
