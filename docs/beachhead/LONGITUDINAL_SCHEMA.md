# The longitudinal score: the schema, the arms, and what is still missing

**Status: research use only. The score does not exist as a measured
performance.** No cohort available to this repository contains a patient
with two blood draws: every specimen in every public cohort here is a
single time point. What follows is therefore the *specification* of the
score, the machinery that builds and scores it, and the measurement of
that machinery on a **synthetic** cohort — which is labelled
`simulation` everywhere, including in the artifact.

| what | where | evidence |
|---|---|---|
| the schema, the arms, the calibration, the fold harness | `src/beachhead/longitudinal.py` | code |
| the arm comparison on the synthetic cohort | `scripts/beachhead_longitudinal.py` → `results/beachhead_longitudinal_simulation.json` | **simulation** |
| the confounders, measured on the real specimens | `scripts/beachhead_confound_stress.py` → `results/beachhead_confound_stress.json` | **measured** |
| the scoring rules (AUC, sens@spec, PPV/NPV at a stated prevalence, calibration, decision curve) | `src/beachhead/evaluator.py` | code |

---

## 1. What one draw contributes

The full representation is 63,246 numbers per sample — the five channels
(5 Mb ratio and coverage, 100 kb ratio and coverage, and the 196 end-motif
fractions). A difference taken over 63,246 numbers is neither
interpretable nor stable: every one of those numbers moves with the
library's depth. The schema therefore reduces each draw to **seven
summary features** before any difference is taken.

| feature | unit | what it is |
|---|---|---|
| `len_mean` | bp | median fragment length across the 100 kb bins (`delfi_100kb_meanlen`) |
| `len_short_frac` | fraction | fraction of fragments shorter than 150 bp |
| `cn_median` | ratio | median of the 5 Mb copy-number ratio profile |
| `cn_iqr` | ratio | interquartile range of the same profile |
| `short_ratio_median` | ratio | median of the 100 kb short/long ratio profile |
| `motif_entropy` | nats | entropy of the 196-dimensional end-motif distribution |
| `motif_top1_share` | fraction | largest single end-motif share |

`len_mean` is the one the benchmark **computes and never uses** — the
fragment-length axis (Jiang's "shortening"). A repeat draw is the only
place where a *change* in that axis can be observed, which is why it is
first in the list.

## 2. What the clinical layer contributes

None of these fields exists in any cohort this repository can read. They
are the ingestion contract: every one has to arrive with the specimens.

| field | unit | needed by |
|---|---|---|
| `li_rads` | LI-RADS category (3, 4, 5, M, TIV) | the imaging arm, the inclusion rule |
| `afp_ng_ml` | ng/mL | the imaging arm, GALAD |
| `afp_l3_pct` | % | GALAD |
| `dcp_ng_ml` | ng/mL (des-gamma-carboxy prothrombin / PIVKA-II) | GALAD |
| `age` | years | GALAD |
| `sex` | 1 male, 0 female | GALAD |
| `nodule_size_mm` | mm | the imaging arm, the size confounder |
| `child_pugh` | A / B / C | the calibration subgroup analysis |
| `etiology` | HBV / HCV / alcohol / MASLD / other | the calibration subgroup analysis |

**GALAD** is the published score, with the published coefficients (Luo et
al., *J Hepatol* 2019;70(1):131–140, as stated in the validation
literature, e.g. PMC12576547):

```
Z = -10.08 + 1.67 x gender + 0.09 x age + 0.04 x AFP-L3
    + 2.34 x log10(AFP) + 1.33 x log10(DCP)
```

**A missing clinical input fails closed.** An arm that needs AFP-L3% and
DCP and is given neither does not quietly become "cfDNA-only" and then get
reported as "GALAD" — it raises, naming the fields it is missing. The
check is over the whole cohort, not over one record: an arm whose inputs
are present for 90% of the cohort is an arm with a 10% hole in it, and a
hole in a clinical input is filled by imputation in practice.

## 3. The six arms

All six are scored on the **same folds**, with the same thresholds
policy, and reported with the standard evaluator.

| arm | what it is |
|---|---|
| `liras_afp` | the clinical baseline: LI-RADS category, log AFP, nodule size |
| `galad` | the published GALAD score |
| `cfdna_single` | the baseline cfDNA draw only |
| `combined_clinical_cfdna` | the imaging arm and the baseline draw together |
| `longitudinal_delta` | the baseline draw **and** the calibrated change between the two draws |
| `longitudinal_delta_raw` | the same change taken on the RAW features, with no calibration — the control for the arm above |

## 4. The calibration, and why the delta has to be taken in it

Two draws of the same patient are six to twelve weeks apart, so they are
in different library-prep batches, at different depths and with different
GC content. **A raw difference between them is not a quantity that means
anything**: the difference between the batches is larger than the
difference between a healthy liver and a tumour.

The rule the schema uses: **each draw is calibrated against the
reference distribution of its own calibration group, and the delta is the
difference of the two calibrated values.** The reference is a **QC
material** — a pooled reference plasma run in every batch — and not the
batch's own patients.

That last part is not a detail. If the reference were the batch's
patients, and a retrospective cohort ran its cases in one batch and its
controls in another, then the reference's mean would carry the batch's
*patient mix*, the batch's mix is label-correlated, and the calibration
would take the signal away with the batch. The reference material carries
the batch and not the patient.

The calibration is fitted **inside each fold**, on the training patients'
groups, and applied to the held-out patients' draws.

**What the calibration is worth, measured on the synthetic cohort.** The
simulation plants a batch offset on the raw features, correlates the
batch with the label (the classic retrospective confound: cases in one
batch, controls in another) and plants the tumour signal where the
scenario says it is. In the scenario where the signal is in the delta:

| arm | AUC |
|---|---|
| `cfdna_single` | **0.5443** — chance, because there is no signal in the baseline draw |
| `longitudinal_delta` (calibrated) | **0.7209** — the planted delta signal, without the batch |
| `longitudinal_delta_raw` (no calibration) | **0.7718** — the same signal **plus** the batch |

and in the negative-control scenario, where no signal is planted at all:

| arm | AUC |
|---|---|
| `cfdna_single` | **0.5443** |
| `longitudinal_delta` (calibrated) | **0.5728** |
| `longitudinal_delta_raw` (no calibration) | **0.5737** |

Two things follow, and both of them are properties of the **generator**,
not findings about patients:

1. the calibrated arm recovers the planted delta signal where the
   single-sample arm is at chance — so the harness responds to a planted
   signal in the place it is planted;
2. the uncalibrated arm's 0.7718 is **inflated by the batch**, and the
   inflation is visible in the null scenario too — where an arm with no
   biology in it still reads above chance.

Every number in this section is a **simulation**. The artifact says so in
its `evidence` field, and the scenarios are labelled.

The clinical arms in the synthetic cohort read `liras_afp` **0.8111** and
`galad` **0.7684**, and they are identical in all three scenarios by
construction — the simulation's clinical layer does not change, so a
difference between the scenarios is a difference in the planted signal and
not in the cohort. They are *not* GALAD's real performance, which the
literature reports much higher; they are what a generator with overlapping
classes produces.

## 5. The confounders: measured, and not measurable

| confounder | status | what it says |
|---|---|---|
| **GC content** | **measured** | the GC axis carries **no class signal**: the GC loading separates the classes at chance — 0.4506 in the mixed cohort, 0.5098 inside one study, 0.5184 on permuted labels — so there is no GC-axis proxy for cancer signal to remove. What the GC correction actually does is drop the **per-sample median normalisation**, and that is the whole 0.0086 gap: after harmonisation the corrected channel and the raw per-bin counts are the *same* representation (both 0.9684), and the per-sample-normalised channel reads **0.9770**. **The headline is the per-sample-normalised channel**; the corrected one is the variant, at 0.9684 (`results/cross_study_finallydb_gc_corrected.json`). Measured in `results/gc_axis_attribution.json`; the decision is in `docs/beachhead/GC_ARM_DECISION.md`. |
| **Batch and study** | **measured** | **13.2%** of the representation's variance sits between the two studies (median feature 17.9%). The study-matched contrast — HCC against the Jiang healthy controls only — is **0.9819** against the mixed contrast's **0.9813**, so on the headline channel the mixed contrast is no easier than the study-matched one and the headline is not inflated by the study structure. On the GC-corrected variant the same pair reads 0.9581 against 0.9715. Quoted from `results/beachhead_arms.json` and `results/beachhead_arms_gc_corrected.json`. |
| **Liver severity** | **measured** | the scores separate **healthy** from **hepatitis-B and cirrhosis** controls at **0.3560** — that is, the liver-disease patients score *lower* than the healthy ones, and the HCC patients score above both. The score is monotone in liver disease severity, which is what a severity-ordered signal looks like, and it is why a score in an LR-3 population has to be read against the patient's liver disease rather than on its own. HCC against the same liver-disease controls reads **0.9590** on the headline channel (`results/beachhead_arms.json`) and 0.9894 on the GC-corrected variant. **The 0.3560 reading is measured on the corrected arm** (`results/beachhead_confound_stress.json`) and has not been re-measured on the new default. |
| **Sequencing depth** | **measured** | the depth-orthogonalised headline is **0.9774** against the base's 0.9770, and the deep-to-shallow transfer reads **0.9432** with a depth-specific drop of 0.0222. Quoted from `results/fragment_depth_invariance.json`. The GC-corrected variant reads 0.9668 against a base of 0.9684, with a transfer of 0.9097 and a depth-specific drop of 0.0367 (`results/fragment_depth_invariance_gc_corrected.json`). |
| **Nodule size** | **not measurable** | no cohort this repository can read carries a nodule diameter — and the nodules are the population the product runs in. LI-RADS, AFP, AFP-L3%, DCP, Child-Pugh, aetiology and the 12-month outcome are missing in the same way. |

**The nodule-size row is the important one.** It is not a small
omission. The comparison the product makes — against imaging, against
GALAD, against the alternatives a clinician already has — is *impossible*
until these fields arrive with the specimens, and no amount of additional
plasma fixes it.

## 6. What has to happen next for this score to be real

1. **A cohort with two draws per patient**, 6–12 weeks apart, with the
   clinical layer attached and a 12-month outcome. The schema above is
   the ingestion contract for it.
2. **The LR-4 inclusion rule** (an open decision): it sets the malignancy
   prevalence, and the prevalence sets every PPV and NPV.
3. **The re-draw window and the primary-control definition** (open
   decisions): what a "benign nodule" control is, and how "no HCC within
   12 months" is established.
4. **Pilot or adequately powered** (open decision): the arithmetic in
   `docs/beachhead/protocol/SAP.md` puts the control arm at 203 for the
   sensitivity bound and at 1,251 for the comparison-group rate.

Until (1) exists, every longitudinal number in this repository is a
simulation or a single-sample measurement, and this document says so.
