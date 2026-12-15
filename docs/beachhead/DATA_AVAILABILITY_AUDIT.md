# Data availability audit — LR-3 / LR-4 indeterminate liver nodule triage

**Status:** research use only. This document measures what data exists and
what does not. It contains no DeepCatch performance claim.

**Scope.** The DeepCatch repository, its sibling pipeline
(`~/cfdna-fragmentomics-pipeline`, the feature cache and label files
live there), the NAS-mounted cohort archives, and the live FinaleDB
public API (queried 2026-12-13, 2,579 seqrun records fetched).

**Why it exists.** The beachhead asks whether a longitudinal cfDNA
fragmentomics trajectory can triage LI-RADS LR-3 indeterminate liver
nodules. The protocol cannot be written honestly until the data
situation is measured, because the protocol's *primary controls* must be
other patients who also have an indeterminate nodule — not healthy
volunteers. This document states, with sources, what is in hand and what
is missing.

---

## 1. What the current cohort actually is

**It is a cancer-versus-healthy plasma cfDNA classification cohort. It
is not a liver cohort, not a nodule cohort, and not longitudinal.**

### 1.1 The 627-sample benchmark (FinaleDB publications 6 + 8)

| property | value | source |
|---|---|---|
| cohort | 627 (363 cancer / 264 healthy) | `results/cross_study_finallydb.json` → `.cohort` |
| labels on file | 658 rows (364 cancer / 294 healthy); 31 dropped for missing artifacts | same |
| per study | jiang 121 (89 cancer / 32 healthy); cristiano 537 (275 / 262) | same → `.cohort.per_study` |
| per cancer | HCC_J 89, LUAD 79, PAAD 60, BRCA 54, OV 28, CRC 27, OTHER_C 27 | same → `.cohort.per_cancer` |

**Cases and controls are both plasma cfDNA.** No cell-line DNA, no tissue
DNA in the benchmark cohort (`.cohort.n_dropped_cell_line` = 0; the
loader `scripts/load5_with_motifs.py:203-222` only ever reads
`.frag.tsv.bgz` fragment files).

**Label definition.** `labels_multiclass.tsv` has columns
`sample, disease_class, label, study` and `label` is `cancer`/`healthy`
only — there is no third label state. The `disease_class` column is
**inferred from the sample-ID prefix, not validated against FinaleDB**
(`~/cfdna-fragmentomics-pipeline/docs/MULTICANCER_RESULTS.md:29-40`).

**The load-bearing defect: the 264 controls are all `Healthy`.** There
is not one benign-liver-nodule, FNH, haemangioma, adenoma or cirrhotic
patient in the benchmark cohort.

### 1.2 Clinical metadata anywhere

The FinaleDB sample record for publication 6 carries exactly
`{id, altId, name, age, gender, tissue, disease}`. **`age` and `gender`
are null for all 225 publication-6 samples**, there is no stage field,
no LI-RADS field, no AFP field and no outcome field on any record.

| term | repo-wide hits | reality |
|---|---|---|
| `LI-RADS` / `LR-3` / `LR-4` | literature prose only | **no data field** |
| `GALAD` | literature prose only | **no data field** |
| `Child-Pugh` | **0** | never appears |
| `AFP` | gene/protein-name lists and prose | **no AFP value anywhere** |
| `nodule` | literature prose only | **no nodule measurement** |
| `cirrhosis` | a FinaleDB *diagnosis* (pub 6, n=36) and a label map | **no patient-level flag** |

### 1.3 Serial draws inside the 627 — they exist, and they are undocumented

The sibling's label file encodes them in the sample ID:

- **15 LUAD patients, 59 samples, `_D<day>` suffix**, days from **−38 to
  +328** relative to an anchor documented in neither repository.
- **16 `_Rep` entries** — technical replicates, not new patients.

All 59 are cached and labelled, so they sit **inside** the 627. The
`_D` anchor is unrecoverable from either repo; it needs Cristiano 2019's
supplementary tables.

---

## 2. The 103 excluded liver-disease patients — the highest-value, lowest-cost win

`docs/PUBLIC_DATA_SOURCES.md:83-89` records that CRAG's label table is
exactly publication 6's composition. Queried against the live API,
**publication 6 is 225 plasma samples: 90 liver cancer, 67 hepatitis B,
36 cirrhosis, 32 healthy.** The benchmark uses only 121 of them.

**The 67 hepatitis-B and 36 cirrhosis samples are public, labelled,
plasma, and simply not in the benchmark.** Five were S3-HEAD-verified
fetchable today: `GM886`, `GM918`, `GM920` (HBV) and `GM1403`, `GM1490`
(cirrhosis), each an `entries/EE<id>/hg19/EE<id>.hg19.frag.tsv.bgz` of
168–250 MB, HTTP 200.

The label map already exists at `scripts/fetch_external_cohort.py:75-86`
and the extractor at `src/fragmentomics/finale_features.py`. **What
this buys:** the first cohort in this project whose primary control is a
liver-disease patient rather than a healthy volunteer. **What it does
not buy:** a nodule phenotype — these patients have no imaging
characterisation, so they are a *better* control set, not the *required*
one.

---

## 3. Longitudinal data: what exists

| cohort | patients | samples | interval | disease | usable? |
|---|---|---|---|---|---|
| benchmark LUAD serials | 15 | 59 | −38…+328 days, anchor undocumented | lung | method prototype only |
| immunotherapy (`results/external_cohort_zenodo_immunotherapy.json`) | 68 | 184 | 3 visits: Screen / Day 0 / **Adj Wk 1** | head and neck | closest structural analogue; signal is a documented null (response AUC 0.4539, 0.3373, 0.4162) |
| SAUNA (`results/external_cohort_zenodo_sauna.json`) | 1 | 3 | 3 draws | colorectal | n=3 |
| FLARE / GSE317007 | 6 | 12 | baseline C1D1 + on-treatment C5D1 (~4 weeks) | HNSCC | patient↔timepoint mapping and RECIST labels **not obtained** (`data/FLARE_CONTACT_TEMPLATE.md` is the unsent request) |

**There is no code that computes a delta between two real samples.**
`src/longitudinal/` is a simulator end to end
(`simulation.py:20-32`, `run_final.py:19-37`); `src/screening_policy/rl_agent.py:39-40`
has `prior_screen_score` / `delta_screen_score` fields, but they are
simulator-filled.

---

## 4. Liver-specific signal available today

### 4.1 The HCC contrast that exists

`results/cross_study_finallydb.json` → `.per_cancer.HCC_J`:

| metric | value |
|---|---|
| n_pos / n_neg | **89 / 264** |
| AUC (5-seed pooled OOF) | **0.7238 ± 0.0183** |
| DeLong AUC | 0.7484, 95% CI [0.6826, 0.8141] |
| sens @95% spec | **0.3596** |
| sens @99% spec | 0.1573 |

The 264 negatives are all healthy, so this is HCC-versus-healthy, not
HCC-versus-benign-nodule. It is also the **weakest** of the cancers
in the same table (LUAD 0.98255, OV 0.99716, BRCA 0.97556, CRC 0.97391,
OTHER_C 0.96451, PAAD 0.94356),
and it is batch-confounded: all 89 HCC samples come from Jiang, while
the healthy controls are 232 Cristiano + 32 Jiang. The GC-corrected
variant reads 0.7043 ± 0.0139 and a DeLong 0.7221 for the same contrast
(`results/cross_study_finallydb_gc_corrected.json`).

**Stage is unavailable for all 89** — publication 6's sample record has no
stage field, so "early-stage versus late" is unknowable for every HCC
sample in the repository.

### 4.2 Every non-HCC liver-disease patient in the repository

| location | n | who | features present? |
|---|---|---|---|
| benchmark cohort | **0** | — | — |
| held-out external cohort (`results/external_validation_finaledb.json` → `.per_disease_auc`) | **13** | liver-transplant recipients (publication 7, Sun 2019) | **yes** — `data/external_cohort/features/TBR1448..TBR1578.*`, all in `data/external_cohort/manifest.json` with `status: ok` |
| `results/prof_jiang_4mer_analysis/` | **17** | HBV carriers (plus 34 HCC, 38 healthy) | **no** — `data/deepcatch_data.xlsx` was removed from git (`data/README.md:12-18`) |
| public, not fetched | **103** | 67 hepatitis B + 36 cirrhosis (publication 6) | **no**, but S3-verified fetchable |

**Total non-HCC liver-disease plasma: 13 in-repo + 103 fetchable today.**
None carries LI-RADS, AFP, nodule size or an indeterminate-nodule
designation, and none is a patient with an indeterminate nodule.

**A trap for anyone writing new code against the FinaleDB API.** The
seqrun endpoint caps its page size at **50 rows regardless of the
`page_size` parameter** -- asking for 1,000 returns 50, with
`total: 2579`. Code that advances the offset by the requested page size
instead of by the number of rows returned skips every other page and
sees 1,300 records; publication 6 then looks like 119 samples (46 liver
cancer, 40 hepatitis B, 17 healthy, 16 cirrhosis) instead of 225, and
the hepatitis-B and cirrhosis controls look like 56 instead of 103.
The repository's `scripts/fetch_external_cohort.py::fetch_seqruns`
advances by `len(results)` and stops against the response's `total`, so
it is correct -- but the trap is invisible, and it was found here only
because two independent counts of the same cohort disagreed.

**The nearest existing result:** `results/prof_jiang_4mer_analysis/part4_hbv_hcc_results.txt:5,15`
— HBV versus HCC, n = 17 versus 34, **AUC 0.9048** (elastic-net LR,
5-fold CV; sens@95% = 0.382). This is the only place in the repository
where a fragmentomics model separates HCC from a liver-disease control
population. Its caveats are the repository's own: it uses only the
256-dim 4-mer end-motif vector, not the 5-channel DELFI profile, so it
does not transfer to the benchmark's feature space; the raw data is not
in the repository; and `data/JIANG_DATA_REQUEST.md:19-24` records that
the headline HCC-vs-Control AUC 0.9845 was **leaky** (feature selection
before CV splitting) and needs re-running under nested CV.

### 4.3 A feature the beachhead should use that is already computed

`extract_delfi.py:186-199` writes **per-bin mean fragment length**
(`delfi_100kb_meanlen.npy`, `delfi_5mb_meanlen.npy`) — Jiang 2015's
"shortening" signal, spatial. It is excluded from the 5-channel headline
but it is exactly the per-sample length axis a longitudinal delta needs,
and it is already on disk for every cached sample. **It is available at
no additional data-acquisition cost.**

---

## 5. The five channels are all single-sample

Measured array shapes (`H342`): `delfi_5mb_ratio (631,)`,
`delfi_5mb_coverage (631,)`, `delfi_100kb_ratio (30894,)`,
`delfi_100kb_counts (30894,)`, `fsd.json["size_bins"]` 196 bins.
**631 + 631 + 30,894 + 30,894 + 196 = 63,246** — the documented vector
length.

| channel | dim | reading | paired? |
|---|---|---|---|
| `5mb_ratio` | 631 | per-5 Mb-bin short(100–150 bp) / long(150–220 bp) fragment ratio | no |
| `5mb_coverage` | 631 | per-5 Mb-bin fragment count, median-normalised — depth-independent CNV profile | no |
| `100kb_ratio` | 30,894 | same ratio at 100 kb — chromatin/accessibility fingerprint | no |
| `100kb_counts` (`c100` — per-sample-normalised in the headline config, GC-corrected in the variant) | 30,894 | per-100 kb-bin coverage, divided by the library's own median coverage in the headline config — the copy-number/signal channel | no |
| `FSD-196` | 196 | fragment-size histogram, 5 bp bins 20–1000 bp — the short-fragment enrichment signal | no |

**Consequence: the longitudinal feature needs no new mathematics.** A
repeat draw yields a second independent instance of the same five
channels, so the delta is a difference of two single-sample vectors plus
a paired test. What does not exist is the code that does it.

---

## 6. Clinical covariate plumbing: nothing ingests any of it

| module | what it actually is | verdict |
|---|---|---|
| `src/clinical/clinical_interpretation.py` | renders a report from a table of **256 4-mer motif** statistics | real code, wrong modality |
| `src/clinical/serological_fusion.py` | LR over `['cfdna_score','pg_ratio','gastrin_17','hpylori_igg']` — **gastric** markers (`:19-38`); missing markers silently `np.zeros_like` (`:59-64`) | real implementation of a gastric branch; a silent-fill hazard |
| `src/clinical/cet_cross_validator.py` | leakage-free nested CV over a motif matrix with binary labels; its own demo path is synthetic (`:973-982`) | real algorithm, generic labels |
| `src/screening_policy/rl_agent.py` | SAC agent for screening intervals; `CANCER_INCIDENCE_BY_AGE` covers lung/colorectal/breast/pancreas only, **no liver** (`:85-102`); entirely synthetic (`:129-148`, outcomes from `np.random.random()`) | synthetic |
| `src/foundation/pretrain.py` + `config.py:15-24` | modality slots include `sero 4` = PG-I, PG-II, G-17, H. pylori | gastric serology slot |
| `api/schemas.py:26-243` | `/predict` takes a nucleotide sequence or a FASTA path and returns a cancer/healthy verdict | no clinical covariates at all |
| `src/longitudinal/*` | changepoint detectors over a synthetic VAF trajectory | simulator only |

**Not one module ingests a single one of LI-RADS, AFP, GALAD, nodule
size, cirrhosis/Child-Pugh or a 12-month outcome.** The plumbing has to
be written from scratch, together with a schema and a real three-way
triage policy.

---

## 7. Gap table

| # | required element | in repo? | n available | how to obtain |
|---|---|---|---|---|
| 1 | cfDNA fragmentomics, HCC cases | yes | **89** | nothing — but stage unknown, all one study |
| 2 | cfDNA fragmentomics, healthy controls | yes | 264 | nothing |
| 3 | cfDNA fragmentomics, **non-HCC liver-disease** controls | partial | **0 in-repo, 103 fetchable today** | fetch publication 6; label map and extractor exist |
| 4 | cfDNA fragmentomics, **benign liver-nodule** controls | **no** | **0** | **new cohort** — HepaAiQ's 266-control training set is the precedent to approach |
| 5 | **LI-RADS category** | **no** | **0** | **new cohort** + radiologist adjudication; absent from FinaleDB, GEO and the Jiang table |
| 6 | **AFP** (and AFP-L3) | **no** | **0** | **new cohort** |
| 7 | **GALAD** inputs (sex, age, AFP, AFP-L3, DCP) | **no** | **0** | **new cohort** — note age/sex are null for all 225 publication-6 samples, so GALAD cannot be reconstructed from the current cohort either |
| 8 | **Nodule size** | **no** | **0** | **new cohort** (imaging report) |
| 9 | **Cirrhosis status / Child-Pugh** | **no** | 36 as a whole-cohort diagnosis only | publication 6 gives a coarse status; Child-Pugh needs a new cohort |
| 10 | **Paired repeat draw, 6–12 weeks** | partial, wrong axes | **0 liver**; 15 LUAD patients / 59 samples; 68 H&N patients / 184 samples | **new cohort**; the delta code does not exist |
| 11 | **12-month HCC outcome** | **no** | **0** | **new cohort** with histopathology-or-MRI-follow-up at 12 months |
| 12 | 5-channel extractor (63,246-dim) | yes | n/a | nothing |
| 13 | 4-mer motif block | partial | **98 of 627** cached | re-extract, or use the 5-channel profile |
| 14 | Paired-delta code path | **no** | 0 | write it — subtraction plus a paired test |
| 15 | Clinical-covariate ingestion | **no** | 0 | write it, plus a schema and a triage policy |
| 16 | Decision-curve / net-benefit machinery | yes (generic) | n/a | re-anchor to the three-way triage and the 24.1% prevalence |

---

## 8. What this forces

**A retrospective protocol on existing data cannot answer the beachhead
question.** Elements 4, 5, 6, 7, 8, 10 (liver interval) and 11 are
zero, and no dataset named in the repo's own access templates supplies
them. The protocol must therefore be two-tier, and say so in the
protocol itself:

**Tier 1 — retrospective, doable today on public data.** *Does the
tumour-naive fragmentomics signal that separates HCC from healthy still
separate HCC from liver-disease patients?* Inputs: 89 HCC (cached)
against 103 hepatitis-B/cirrhosis plasma (fetchable today, code path
exists) plus 13 liver-transplant controls (cached) plus optionally 17
HBV carriers (Jiang Table S1). This is the only retrospective analysis
in the beachhead space that uses the *right kind* of control, and it
quantifies directly the healthy-control bias the competitor matrix
assumes. The 15-patient LUAD serial set is added as a **method
prototype** for the delta, with the anchor caveat stated — not as
evidence for the beachhead.

**Tier 2 — prospective, and the only thing that answers the
question.** A nodule-bearing cohort with LI-RADS adjudication,
AFP/GALAD, nodule size, cirrhosis aetiology and Child-Pugh, paired
draws at baseline and 6–12 weeks, and 12-month outcome by the
PSMA-study standard (histopathology or follow-up MRI within 12 months).
Primary controls are the other nodule-bearing non-HCC patients (FNH,
haemangioma, adenoma, dysplastic/regenerative nodules), matched on
aetiology and on LR-3 versus LR-4.

---

## 9. Two cheap recoveries that materially change Tier 1

1. **Obtain the `_D` anchor** for the 59 LUAD serial samples from
   Cristiano 2019's supplementary tables — without it the usable serial
   interval in the benchmark cohort is unknown.
2. **Request publication 6's 103 hepatitis-B/cirrhosis fragments.**
   The access is a public FinaleDB download and the fetch script already
   supports it (`scripts/fetch_external_cohort.py`). Nothing in this
   document required new access applications.

---

## 10. Open questions and risks

1. **`disease_class` is prefix-inferred, not API-validated.** The
   HCC_J (89/90) and Healthy (32/32) counts agree with the API, but
   LUAD/PAAD/BRCA/OV/CRC/OTHER_C remain inference.
2. **One HCC sample is unaccounted for.** The API says publication 6 has
   90 liver cancers; the labels have 89. `GM1100` (seqrun 85881, 45.4 M
   fragments) is in the feature cache but in **neither** labels file,
   and nothing records why it was dropped.
3. **Publication 8's `OTHER_C` is a mixed bucket** — the API's 25
   bile-duct samples appear not to be represented in the label file at
   all.
4. **The 31 missing-artifact drops are not itemised**
   (`.cohort.n_dropped_due_to_missing_features` = 31, no id list), so
   the artifact cannot show whether the drops are random or
   class-correlated.
5. **The NAS is a live dependency.** `paper/BIORXIV_SUBMISSION.md:847-856`
   warns the mount is not permanent and three local symlinks dangle
   while it is down.
6. **The FLARE patient↔timepoint mapping and RECIST labels are still
   unobtained** — `data/README.md:44-58` records the motif matrix was
   written to a temp path and no copy survives.
