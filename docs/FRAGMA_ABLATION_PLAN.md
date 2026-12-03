# FRAGMA-style bisulfite-free cfDNA fragmentomics: Phase 1 audit and plan

**Status: this is the Phase 1 snapshot — the audit and the plan as they
were written before the build. The FRAGMA branch has since been built,
measured on real data and written up in
[`FRAGMA_ABLATION.md`](FRAGMA_ABLATION.md); this document is kept as the
record of what the audit found and why the plan is shaped the way it is.
Where the two disagree about the state of the code, `FRAGMA_ABLATION.md`
is the current one.**

The goal is a new, third methylation channel: infer methylation from
cleavage at CpG sites (FRAGMA-style, bisulfite-free) and measure what it
buys in a three-way fusion ablation, across simulated depths. This
document says what the repository is today, what is wrong with it, and
exactly what will be built and where — so that the build can start on
approval.

---

## 1. What the repository does today

The three "channels" are **not** aligned at the fragment or position
level. They are aligned **at the sample level**: every channel
contributes one feature vector per sample, and the fusion combines
those per-sample scores. That is the seam the FRAGMA branch plugs into
(see §4.2).

| Channel | Produced by | Per-sample contribution |
|---|---|---|
| Tumor-informed mutation panel | `src/fragmentomics/` + the panel LLR | one panel score (the synthetic 0.902 calibration) |
| Tumor-naive fragmentomics | `src/fragmentomics/finale_features.py` → `train_tumor_naive.py` | one LR-on-PCA score over the 5-channel DELFI+FSD features |
| Explicit methylation (bisulfite) | `scripts/methylation_cohort_channel.py` → FinaleMe HMM → per-sample beta summary | one depth-matched summary score |

The fusion lives in two places, and they differ:

- `src/fragmentomics/fusion_ablation.py` — five arms
  (`tumor_naive`, `mutation_only`, `naive_average`, `lr_fusion`,
  `lr_fusion_isotonic`), each a per-sample score, compared by paired
  DeLong tests on the same out-of-fold samples.
- `src/foundation/regularized_fusion.py` — `regularized_late_fusion()`
  and `bayesian_model_average()`, which take a panel score and a
  fragmentomics score (`zp`, `zf`) and combine them under a
  **per-patient `GroupKFold`**.

---

## 2. Audit: scientific and engineering red flags

### R1 — The two fusion families are not measured under the same protocol (highest severity)

`scripts/cross_study_finallydb.py` (the headline 0.9684 benchmark) and
`src/fragmentomics/fusion_ablation.py` (the 0.9884 naive average) both
use **`StratifiedKFold(5, shuffle=True)` — per-sample folds**. The
foundation family uses **`GroupKFold`** — per-patient folds — after the
audit-2 P0-A finding that a per-sample split lets the model memorise the
patient (`scripts/foundation_real_smoke.py` says so in its own comments).

The labels file has **no patient column**:

```
sample	disease_class	label	study
H342	HCC_J	cancer	jiang
```

658 rows, 658 distinct sample ids, no patient id. So for the FinaleDB
6+8 cohort a patient cannot be *read off* the labels file. The foundation
arm was fixed; the panel and fusion arms were not — and their numbers are
quoted side by side (0.9884 in the preprint's abstract, 0.9825 in
`ULTRA_EARLY_READINESS.md` and the methods manuscript). Under equal
protocols the "better" method would not be the lower number, and a
reviewer will ask.

**The leak is not only formal, and it is bounded.** The patient *is*
recoverable from the sample ids themselves: the Cristiano ids carry a
draw suffix (`CGPLLU13_D28`, `CGPLLU13_D5`, `CGPLLU13_D91`,
`CGPLLU13_D-2`), so the prefix before `_D` is the patient. Measured on
the labels file:

| | |
|---|---|
| Cristiano samples (of the 627 training samples) | 537 |
| distinct patients | 493 |
| patients contributing more than one draw | 15 |
| samples belonging to such a patient | **59 (11.0% of the cohort, 9.4% of the training set)** |
| Jiang samples (121), ids carrying a draw suffix | 0 — one sample per patient |

So under the per-sample split, 59 of the training samples have another
draw of the same patient in the training folds. That is the same
mechanism the audit-2 P0-A finding fixed for the foundation arm, and it
was never applied to the panel and fusion arms. The fix is cheap: the
patient id is the id prefix, no new data is needed, and the training
cohort's own labels file carries the information the split needs.

**Consequence for this work:** a new FRAGMA arm must be fitted under a
**patient-grouped** protocol, and the panel arms it is compared against
must be re-run under the same one, or the ablation is not interpretable.
This needs a patient id in the labels file (see §5, request 1).

### R1c — The screening cohort's within-cohort arm has the same leak, and the paper's conclusion survives it

The PHTS cohort carries serial draws too: the sample ids are
`CCF03230-01-001`, so the prefix before the draw index is the patient.
Measured on `data/external_cohort/phts_sample_metadata.tsv`: 99 samples,
**96 distinct patients**, **3 patients with more than one draw**
(`CCF03230`, `CCF04689`, `CCF04706`), and **6 samples (6.1% of the
cohort) belonging to a patient with another draw**.

The cohort is scored once by a model trained on FinaleDB, so the
headline 0.4506 is a transfer measurement and is not affected. But the
cohort also has a **within-cohort cross-validated** arm (0.5465), and
that arm has the same leak as R1: six of its 99 samples can have the
same patient in the training folds.

Here the leak runs in the paper's favour, so the published conclusion
holds a fortiori: a leak can only make the within-cohort arm look
*better* than it is, and the manuscript's claim is that **not even a
model fitted and cross-validated inside that cohort separates it**
(0.5465, CI [0.4319, 0.6612]). The honest number is at or below
0.5465, so the claim is conservative. The FRAGMA arm must not inherit
the leak, though: with serial draws in the cohort, an arm measured
per-sample there would be measuring something the transfer number is
not.

### R1b — One stale depth figure survives in a source docstring

`src/fragmentomics/finale_features.py` says the FinaleDB files "hold
about 37 M fragments each". The artefacts record **38,774,835**
fragments per sample, and the repository's depth guard holds every
document that states the depth to that number — this plan's first
draft tripped it. The docstring is a source comment rather than a
published document, so the guard does not see it; it is corrected when
the FRAGMA branch touches that file, or on request.

### R2 — The cohorts are on different genome builds, and a CpG-anchored window is build-sensitive

| Cohort | Build | Where it is stated |
|---|---|---|
| FinaleDB 6+8 (training) | hg38 grid | `src/fragmentomics/finale_features.py` bin grid |
| PHTS screening (99 samples) | **hg19** | `results/zenodo_phts_prep.json` → `genome_build.verdict` |
| SAUNA, immunotherapy, ccRCC | **hg38** | the fragment filenames |

The repository already measures the consequence: PHTS fragments are hg19
while the extractor's bin grid is hg38, so **1,310,997 fragments
(0.43%)** are dropped at the chromosome ends. That is a rounding
problem for binned features. For FRAGMA it is a different problem: the
**CpG coordinate itself** differs between builds, so a window computed
against the wrong reference is not a slightly noisy profile, it is a
profile anchored on the wrong positions.

**Consequence:** the cleavage extractor takes a reference per cohort and
records the build in its output, and the cross-cohort comparison states
which reference produced which profile.

### R3 — The channels align at the sample level (this is good news)

No fragment-level or position-level tensor alignment exists between
fragmentomics, methylation and sequence, so there is nothing to break.
The methylation channel's contribution is one depth-matched summary per
sample (`scripts/methylation_cohort_channel.py`, `summarise()` — the
depth matching is what removes the coverage confound). A FRAGMA channel
that produces one depth-matched summary per sample slots into the same
interface.

### R4 — Fragment parsing is already vectorised and chunked (also good news)

`src/fragmentomics/finale_features.py::iter_fragments` reads with
pandas' C engine in 20 M-row chunks, categorises the chromosome column
into integer codes, and yields arrays. The docstring records why: the
SAUNA deposit holds up to 290 M fragments per sample and reading one
whole would exhaust memory.

Measured on the PHTS file that is on disk now
(the network share's `cohorts/phts/frag/CCF00016-01-001.hg19.frag.bed.gz`,
26 MB gzipped, **2,833,699 fragments**): one gzip-decompress-and-parse
pass takes **1.4 s**, i.e. ~2.0 M fragments/s before any CpG work. So
the throughput risk is **not** the TSV read; it is the join against the
reference genome and the per-CpG window accumulation. That is where the
extractor must be vectorised.

### R5 — The strand column exists everywhere but is currently discarded

All three raw fragment formats carry a strand, and the current extractor
does not read it (`usecols=[0,1,2,mapq]`):

| Cohort | Format | Columns |
|---|---|---|
| PHTS (hg19) | `*.hg19.frag.bed.gz` (no header) | chrom, start, end, mapq, strand |
| SAUNA (hg38) | `*.hg38.frag.tsv.bgz` (no header) | chrom, start, end, mapq, strand |
| Immunotherapy (hg38) | `*.hg38.frag.bed.gz` (**BED header**) | #chrom, start, end, name, mapq, strand |

The strand is what tells the 5' end from the 3' end of a fragment, which
is what a cleavage profile counts. It is also how the reverse-strand CpG
orientation is handled: a `+` fragment's 5' end is its left end, a `-`
fragment's is its right end.

### R6 — There is no Parquet reader, and no Parquet on disk

The objective names "Parquet/BED/BAM" as fragment inputs. What exists on
this machine is gzipped TSV/BED (§2 R5) — the NA's Parquet files belong
to an unrelated trading project. The plan therefore supports the
formats that exist (gzipped TSV/BED, with and without a BED header)
**and** accepts Parquet as an optional input, since a future deposit may
be Parquet.

*As built, the reader takes a BAM as well.* The objective names BAM,
and the repository writes BAMs of its own
(`scripts/finaleme_bam_from_frag.py` turns a fragment file into a BAM
in which every fragment is a read pair at the same coordinates), so the
extractor reads one through pysam. A BAM counts **both** ends of every
fragment, where a text file counts the one end it records; the
difference and the check that the two readers agree are in
[`FRAGMA_ABLATION.md`](FRAGMA_ABLATION.md) §3b.

### R7 — The methylation channel is depth-matched, and the FRAGMA channel must be too

The existing explicit-methylation channel removes the coverage confound
by depth-matching each sample's summary to the same number of CpGs. A
FRAGMA channel inherits the same obligation: a profile's magnitude scales
with depth, so an un-matched FRAGMA score would be a depth detector.

### R8 — One cohort's data is already a cleavage-adjacent table

The end-motif cohort is deposited as **spreadsheets of 4-mer counts** --
one sheet per group and assay, the 256 motifs as rows and the samples as
columns (`scripts/prepare_zenodo_endmotif_cohort.py`) -- not as
fragments. It carries no coordinates, so it cannot produce the 11-nt
window; it is out of scope for the extractor and in scope for a later
cross-check against a cleavage-derived signal.

---

## 3. What already exists that this work will use

| Asset | Location | Note |
|---|---|---|
| hg19 reference + `.fai` + `.2bit` | `~/.hermes/.local/finaleme/hg19.fa` (the `FINALEME_HOME` directory the methylation pipeline already uses) | the FinaleMe home (`FINALEME_HOME`) |
| hg38 reference + `.fai` | the network share's `inputs/hg38/hg38.fa` | NAS |
| FinaleMe jar + methylome prior | `~/.hermes/.local/finaleme/` | the explicit-methylation channel's engine |
| PHTS raw fragments (hg19) | the network share's `cohorts/phts/frag/` | 99 samples, the honest-null cohort |
| SAUNA raw fragments (hg38) | the network share's `cohorts/sauna/` | `.frag.tsv.bgz` |
| Immunotherapy raw fragments (hg38) | the network share's `cohorts/immunotherapy/Frag_Files/` | BED with a header |
| ccRCC raw fragments (hg38) | the network share's `inputs/zenodo_ccrcc/frags/` | |
| Methylation cohort matrices | `../methylation_cohort/` | the explicit channel's per-sample input |
| Chunked fragment reader | `src/fragmentomics/finale_features.py` | the header/mapq-detection logic to reuse |
| Depth-matched summary | `scripts/methylation_cohort_channel.py::summarise()` | the pattern the FRAGMA summary must follow |
| Per-sample score arms | `src/fragmentomics/fusion_ablation.py` | where a FRAGMA arm is added |
| Late-fusion functions | `src/foundation/regularized_fusion.py` | where a third channel is combined |

### 3b. What the Phase 2 build has to work with (measured)

| Dependency | Present | Note |
|---|---|---|
| numpy 2.4.4, pandas 3.0.2 | yes | the chunked reader already uses them |
| pyarrow 25.0.1 | yes | the Parquet input path needs no new install |
| **polars** | **no** | not installed: the extractor is planned on numpy + pyarrow, and polars is not assumed |
| pysam 0.24.1 | yes | BAM input, if a BAM cohort is added later |
| torch 2.11.0 | yes | the two encoders |
| matplotlib 3.10.8 | yes | the two figures |

The references are reachable but in two different shapes, which the
extractor's `--reference` flag has to accept:

- **hg19** is a symlink into the network share
  (`~/.hermes/.local/finaleme/hg19.fa` -> the share's
  `inputs/finaleme/hg19.fa`), with a **local** `.fai` beside it and a
  `.2bit` for the random access;
- **hg38** is a 3.0 GB file on the share itself, with its `.fai` beside
  it.

The CpG index is not the expensive part, and this was measured rather
than assumed: with the `.fai`'s offsets, a byte-level scan of one
chromosome finds its CG dinucleotides in **0.86 s for chr21** (48.1 Mb,
**380,444** CpG sites) and 4.32 s for chr1 (249.3 Mb, **2,284,470**
sites). The whole genome is **28,700,086** CpG sites and one threaded
pass takes 50 s. (These are the counts of `CG` *dyads*; each site has a
cytosine on each strand, so the index holds two cytosines per site -- see
§4.3.) The cost in this pipeline is therefore the **join** between
37-290 M fragment ends and that index -- which is why the plan
vectorises the join (`np.searchsorted` against a sorted CpG array,
`np.add.at` into the window counts) instead of looping over fragments.

**Not on this machine:** the raw fragments of the *training* cohort
(FinaleDB 6+8, 627 samples, 38,774,835 fragments each). Only the extracted
features are cached locally; the fragments are rebuilt from the public
FinaleDB API (`run_cross_study.py --parallel 8 --max-mb 500` in the
sibling pipeline). A FRAGMA benchmark on the training cohort therefore
costs a re-download; the PHTS cohort on the NAS does not.

---

### 3c. Where the FRAGMA encoder's training signal comes from, and how small it is

A cleavage-to-methylation encoder is supervised: it needs, for the same
samples, both the cleavage profile and the explicit methylation it is
supposed to predict. **The only place in this repository where both
exist for the same samples is the 31-sample FinaleMe cohort** — the
cohort `scripts/methylation_cohort_channel.py` decodes with FinaleMe
(18 colorectal cancer, 13 liver-transplant controls).

What that cohort needs, and what is on disk:

| Input | Where it is |
|---|---|
| the explicit methylation matrices and per-sample betas | `workspace/methylation_cohort` — a symlink to the share's `inputs/methylation_cohort` ✓ |
| the cohort's labels (31 samples: `TBR917.rep2`, `TBR924`, `TBR1573`, …) | the same directory, `cohort_labels.tsv` ✓ |
| the 23 per-sample BAMs the matrices were decoded from | the share's `inputs/finaleme/` ✓ |
| one sample's raw fragments (`TBR921.hg19.frag.tsv.bgz`) | the same directory ✓ |
| **the other 30 samples' raw fragments** | **not on disk** — they have to be re-fetched |

The re-fetch is a scripted, known operation rather than an expedition:
the cohort's samples come from the held-out publications, and
`scripts/fetch_external_cohort.py --publications 9 7 1` is the script
that fetched them in the first place (`TRAINING_PUBLICATIONS = {6, 8}`
— the other two are never trained on).

Two consequences the plan now states outright, because they shape
Phase 2, Phase 3 and the README's limitations section:

1. **The FRAGMA encoder's training set is at most 31 samples, and it
   must be split patient-disjoint.** The ablation's own test (no
   overlap between train, val and test sample ids) therefore applies to
   the *encoder's* split as much as to the fusion's: the encoder is
   trained on one patient-disjoint part of the 31 and scored on the
   rest, or the ablation measures its own training data.
2. **What the ablation can honestly measure is transfer, not absolute
   accuracy.** With a training set of that size, the number that
   matters is whether the cleavage-inferred channel still separates
   cancer from control at the reduced depths on a cohort it was never
   trained on — not how close its methylation estimate is to bisulfite.
   The README's "Validation Scope & Limitations" has to say exactly that.

The alternative — training the encoder on the 627-sample training
cohort — is not available: that cohort has **no explicit methylation**
for its samples, so there would be nothing to predict the methylation
from. The FRAGMA encoder can only be supervised where bisulfite
methylation exists, and that is a 31-sample cohort.

### 3d. The training loops the encoder has to fit into

Three loops exist today, and they set the conventions the FRAGMA
encoder should follow rather than invent:

| Loop | What it does | Convention it fixes |
|---|---|---|
| `src/foundation/pretrain.py` (`FoundationPretrainer`) | masked-modality reconstruction | **the standardisation is fitted on the training split** (`_fit_modality_stats`) and applied afterwards (`_apply_modality_standardisation`) — a statistic computed over all samples would leak the test set into the input |
| `src/foundation/downstream.py` (`FoundationDownstream`) | fine-tunes an encoder and adds a `ClassificationHead` | the checkpoint shape: `{"encoder_state_dict", "classifier_state_dict", "config", "n_classes", "fitted", "loss_history"}` (`save_checkpoint` / `load_checkpoint`), and the encoder is loaded by `checkpoint["encoder_state_dict"]` |
| `src/methylation_gnn/gnn_trainer.py` (`GNNTrainer`) | a graph trainer with phases | the device convention (`cuda` → `mps` → `cpu`), `_to_device` per batch, and checkpoints written with both the model and the optimiser state |

Two consequences for Phase 2 and Phase 3:

- **The FRAGMA encoder's input normalisation follows the pretrainer's
  discipline.** The cleavage profile and the local sequence context are
  both per-CpG quantities whose scale depends on the sample's depth, so
  their statistics have to be fitted on the encoder's training split
  and applied to the rest -- the same rule the pretrainer already
  follows, and the same rule the depth-matching requirement of R7
  implies.
- **Mixed precision would be the first in this repository.** There is
  no `autocast`, no `GradScaler` and no `bfloat16`/`float16` anywhere
  in `src/` or `scripts/` today. The objective asks for `torch.amp`
  support, so the FRAGMA trainer has to be the first path that uses it
  -- and it has to fall back cleanly on a CPU-only machine, because CI
  runs the suite without a GPU. On CPU, `torch.amp.autocast("cpu")`
  wants `bfloat16`, and the smoke test has to pass there.

## 4. The plan

### 4.1 Files to add

| File | Contents |
|---|---|
| `src/fragma_ablation/__init__.py` | package marker, typed public API |
| `src/fragma_ablation/cleavage_extractor.py` | the CpG cleavage extractor (§4.3) |
| `src/fragma_ablation/downsample.py` | seeded fragment-level downsampling (§4.4) |
| `src/fragma_ablation/splits.py` | the patient-disjoint split helper (§4.4a) |
| `src/fragma_ablation/formats.py` | the fragment-file layouts, shared by the extractor and the downsampler |
| `src/fragma_ablation/encoder.py` | `FRAGMACNN`, `FRAGMAAttention` (§4.5) |
| `src/fragma_ablation/run_ablation.py` | the three-way fusion ablation + `--smoke-test` (§4.6) |
| `src/fragma_ablation/plot_results.py` | the two publication figures (§4.7) |
| `test/test_fragma_ablation.py` | unit tests (§4.8) |
| `docs/FRAGMA_ABLATION.md` | the method write-up (mirrors `docs/METHYLATION_PIPELINE.md`) |

### 4.2 Files to modify (and what must not be touched)

| File | Change | Constraint |
|---|---|---|
| `src/fragmentomics/fusion_ablation.py` | one new arm: `fragma_substituted` | the existing five arms and their artefacts stay byte-identical; no checkpoint is overwritten |
| `src/foundation/regularized_fusion.py` | a three-channel variant (`zp`, `zf`, `zm`) | the two-channel functions keep their signature and their numbers |
| `scripts/benchmark_numbers.py` | register the new artefact's figures | the registry stays the single source of truth for quoted numbers |
| `test/test_test_count_consistency.py` + the 13 documents it names | the suite size changes | the count is measured, never remembered |
| `pyproject.toml` | a `fragma` extra (torch, pyarrow, pysam) and, if needed, a `fragma` pytest marker | |
| `README.md`, `docs/PUBLIC_DATA_SOURCES.md`, `docs/JOURNAL_SUBMISSION.md` | the new channel's method, scope and limitations | no synthetic number ever reaches them |

**Not touched:** `results/*.json` for existing artefacts, `model/`,
`paper/*.tex`, `paper.md`, the Zenodo/ORCID surfaces, and the five
candidate branches from the previous phase (they are unrelated and
stay where they are).

### 4.3 `cleavage_extractor.py`

- **Input**: fragment files in the three formats above (gzipped TSV/BED,
  optional header, optional Parquet), plus a reference FASTA and its
  `.fai`. The layouts live in one module (`formats.py`) that the
  extractor and the downsampler both read, so the file that is measured
  and the file that is copied cannot be read two different ways.
  **BAM is deliberately not an input**: the cohorts ship fragment
  tables, and the repository's BAMs are the 23 FinaleMe ones whose
  fragment ends are already decoded into those tables.
- **Window**: 11 nt, positions **−5 … +5**, where **position 0 is the
  cytosine** of the CpG and **−1 is the base immediately upstream of
  it**.
- **Coordinate convention, stated explicitly in the module docstring
  and asserted in the tests**: the fragment files are **0-based
  half-open** (BED convention: `start` inclusive, `end` exclusive). A
  CpG at 0-based position `p` is a `C` at `p` and a `G` at `p+1` in the
  reference. The cytosine's *cut site* is between `p` and `p+1`; a
  cleavage event is counted at the fragment end whose 5' end falls in
  the window.
- **Reverse-strand CpGs**: a CpG is a **`CG` dinucleotide**, and the
  reverse complement of `CG` is `CG`, so **the same dyad is a CpG read
  on either strand**. In + strand coordinates a `CG` at `(p, p + 1)`
  therefore has *two* cytosines, one base apart: the **+ strand's** at
  `p`, and the **− strand's** at `p + 1`. Each is counted from the
  fragment ends on its own strand -- the + strand's CpG from the 5'
  ends of the `+` fragments, the − strand's from the 5' ends of the
  `−` fragments -- so each CpG counts the cuts on its own strand, and
  the window is measured in that CpG's own orientation: position 0 is
  always the cytosine and −1 always the upstream base.
  A plus-strand **`GC` is not a CpG on either strand** -- its reverse
  complement is `GC` as well, so it reads as a `GC` from both sides.
  (There are about four times as many `GC` dinucleotides in a human
  chromosome as there are CpGs, so an index built from them would
  measure cleavage at a million non-CpG dinucleotides on chr21 alone
  and miss every true minus-strand CpG. The `−` index is the `+` index
  shifted by one base, and the repository's own hg19 CpG index agrees
  with it on all 380,444 chr21 entries.)
- **Vectorisation**: read the fragments in chunks with the existing
  chunked reader's conventions; per chunk, map the fragment ends to
  CpG indices with a sorted-array search (`np.searchsorted`) against a
  precomputed CpG index per chromosome, then accumulate the −5…+5
  window counts with `np.add.at` into a dense per-CpG window array.
  No Python-level loop over rows.
- **CLI**: `--frag-file`, `--reference <fa>` (its `.fai` must sit
  beside it), `--chrom chr21` (restrict to one chromosome ✓),
  `--out-npz`, `--build hg19|hg38` (recorded in the output ✓),
  `--coordinate-system`, `--mapq`, `--chunk-rows`, `--threads`.
  `--threads` parallelises the **reference scan** across
  chromosomes, which is where the time goes; the fragment file itself
  is read in one stream, because a gzip stream cannot be split into
  independently readable ranges.
- **File layouts.** The reader recognises the three layouts in the
  repositories by their columns: five columns without a header (the
  FinaleDB and SAUNA deposits), six columns with a header (the
  immunotherapy deposit), and four columns with the strand last. The
  compression is detected from the file's magic bytes rather than its
  name, because the SAUNA deposit's files end in `.bgz`.
- **Instrumentation**: wall-clock, fragments/s, peak RSS (via
  `resource.getrusage`), and the number of CpGs indexed — all written
  into the output file so the throughput claim is reproducible.

### 4.4 `downsample.py`

Seeded fragment-level subsampling per sample to an effective coverage of
1.0x / 0.5x / 0.2x / 0.1x. Fragment-level (not read-level) ✓, seeded
per sample and per depth so a seed reproduces a set exactly ✓, and the
achieved coverage is recorded (so a requested 0.1x that lands at 0.098x
is visible rather than implied).

Two properties fall out of the implementation and are worth stating
because the depth-decay curve depends on them:

- **The depths are nested.** With one seed for a sample, the 0.1x
  selection is a subset of the 0.5x selection. The random draws are
  the same at every depth and only the threshold moves, so the curve
  compares nested samples rather than four independent draws.
- **The subsample does not depend on the chunking.** The draws come
  from one generator consumed in blocks, so the result is a function of
  `(n_fragments, keep_probability, seed)` alone and not of the block
  size — which is what makes the nesting hold.

The coverage arithmetic uses the effective genome size of the build
(the non-N bases of the primary assembly: 3,095,677,412 for hg19 and
3,088,269,833 for hg38), and the mean fragment length is measured from
the file rather than assumed, because a cohort's library preparation
moves it.

### 4.4a `splits.py`

The patient-disjoint split helper. This file is not in the original
file list, and the audit's R1 is the reason it is needed: a per-sample
split lets a patient's second blood draw sit in the training set
while the first sits in the test set.

- **Patient derivation.** The two id conventions in the repositories
  are applied in order — the Cristiano `_D<draw>` suffix
  (`CGPLLU13_D28`, `CGPLLU13_D-2`) and the PHTS `-NN-NNN` suffix
  (`CCF03230-01-001`) — and a sample that matches neither keeps its
  own id as its patient id. That fallback is the conservative reading:
  it can under-group (one patient seen as several) but never
  over-group (two people merged).
- **The split.** Patients are assigned whole to train / val / test, in
  a seeded random order, to the partition whose class-weighted fill is
  furthest below its target fraction. No patient is ever divided.
- **The check.** `check_split_integrity` reports sample overlaps,
  patient overlaps, and the per-cohort counts;
  `assert_split_integrity` raises. The test file includes a negative
  control — a deliberately broken split — so the check cannot pass by
  construction.

### 4.5 `encoder.py`

Two PyTorch encoders, both mapping `(11-nt cleavage profile + local
sequence context)` to a CpG methylation score / latent embedding:

- `FRAGMACNN` — the 1-D CNN baseline of the original architecture
  (Shen et al., *PNAS* 2022): convolutions over the 11 positions,
  a per-position embedding, then a pooled latent.
- `FRAGMAAttention` — the same input with a lightweight 1-D
  self-attention block over the 11 positions.

Both: mixed precision via `torch.amp`, configurable batch size and
workers, a typed `nn.Module` API, and a checkpoint path that is
**new** (`model/fragma_*.pt`) — the existing checkpoints under `model/`
are never overwritten.

Three details the implementation pinned down, each of which the
conventions of §3d imply:

- **The standardisation covers the cleavage profile only.** The
  profile's scale depends on the sequencing depth, so its statistics
  are fitted on the encoder's **training** rows and applied afterwards
  (the pretrainer's discipline). The sequence is a categorical code
  (A=0, C=1, G=2, T=3), and standardising a category code would invent
  an order that is not there.
- **The checkpoint is the repository's shape**
  (`{"encoder_state_dict", "classifier_state_dict", "config", ...}`),
  and the encoder is read back through
  `checkpoint["encoder_state_dict"]`.
- **Mixed precision falls back on a CPU-only machine.** CUDA uses
  `float16` with a `GradScaler`; CPU uses `bfloat16` with no scaler;
  MPS has it off, because MPS has no autocast support for this
  combination. CI runs the suite without a GPU, so the fallback is the
  normal path rather than an edge case.

The encoder also exposes the per-position attribution the saliency
figure needs: the gradient of the score with respect to each position's
cleavage count, times the count.

### 4.6 `run_ablation.py`

Three fusion modes at each of the four depths, each with both encoders:

| Mode | Fragmentomics | Methylation | Sequence/panel |
|---|---|---|---|
| Full multi-modal | ✓ | explicit (bisulfite) | ✓ |
| Bisulfite-free (FRAGMA-substituted) | ✓ | cleavage-inferred | ✓ |
| No-methylation baseline | ✓ | — | ✓ |

Scored under the **patient-grouped** protocol (R1), with the same
out-of-fold samples for every mode, and reported with the paired DeLong
test and the per-seed spread, exactly as `fusion_ablation.py` does.

Three things the implementation had to get right:

- **The stacker needs a training-fold score for the cleavage-inferred
  channel, and it cannot be one the encoder made on the samples it was
  trained on.** The training fold is therefore cross-fitted: the
  encoder is fitted on each inner part and scores the held-out inner
  part. The protocol is the one `fusion_ablation.py` already uses for
  its tumour-naive channel.
- **A depth is simulated by thinning, not by scaling.** Multiplying
  the counts is undone by the standardisation, so the depth axis comes
  out flat; a Poisson thinning is the count-level statement of what
  dropping a fraction of the fragments does, and it leaves the noise a
  lower depth brings.
- **The three-channel fusion is a new function**
  (`regularized_late_fusion_3`), added next to the two-channel one,
  which keeps its signature and its numbers exactly — the published
  numbers were measured with it.

`--smoke-test` runs the whole thing on tiny synthetic fixtures for CI.
Synthetic numbers are written to a scratch directory, **never** to
`results/`, and a guard asserts that no artefact under `results/` carries
the smoke-test marker (the repository's rule, in the same spirit as the
existing "the bundle carries nothing arXiv would refuse" guard).

### 4.7 `plot_results.py`

- `depth_decay.png` — AUROC (and Pearson r) against depth for the three
  modes × two encoders.
- `cleavage_saliency.png` — the mean input cleavage profile next to the
  gradient/attention attribution across positions −5…+5, with positions
  **0** and **−1** marked.

Both read only real benchmark outputs; if the real outputs are absent
the script refuses to draw (no synthetic fallback). A smoke-test
artefact is refused by name: its numbers are synthetic, and a figure
drawn from them would be indistinguishable from a real one.

### 4.8 `test/test_fragma_ablation.py`

Per the repository's layout (`pyproject.toml` sets `testpaths = ["test"]`,
so the file is `test/…`, not `tests/…`):

1. **Window indexing, both strands.** A hand-built reference with a
   CpG on each strand and synthetic fragment ends at known offsets; the
   extracted profile must place the cut at position 0 (or −1 for the
   mirrored case) with no off-by-one at either edge (−5 and +5).
2. **Coordinate convention.** A fragment that starts exactly at a CpG's
   cytosine, and one that ends exactly at it, must produce the same
   event under the half-open rule and differ under a closed rule — the
   test states which one it asserts.
3. **Downsample reproducibility.** The same seed gives the same
   fragment ids; different seeds give different ones; a given
   coverage is reached within tolerance.
4. **Split integrity.** Train/val/test sample ids are disjoint, and
   with patient metadata present the patient ids are disjoint too — and
   the test asserts that a patient with samples on both sides of a split
   **fails** the check (a negative control, so the guard cannot pass by
   construction).
5. **Smoke-test isolation.** The smoke test writes nothing under
   `results/`.

---

## 5. What I need from you before running real-data benchmarks

1. **Confirmation that the id prefix is the patient** for the Cristiano
   half of the training cohort, so the patient-grouped protocol of R1 can
   be applied to the panel arms. The audit reads `CGPLLU13_D28`,
   `CGPLLU13_D5`, `CGPLLU13_D91` and `CGPLLU13_D-2` as four draws of
   one patient (15 such patients, 59 samples), and the 121 Jiang ids
   carry no draw suffix, so they read as one sample per patient. If the
   prefix is *not* the patient, the fallback is to state the assumption
   explicitly and label the comparison "per-sample, one sample per
   patient assumed" in every table that carries it. The file is
   `labels_multiclass.tsv` in the sibling pipeline (658 rows,
   `sample / disease_class / label / study`).
2. **Confirmation of the FRAGMA reference per cohort** — hg19 for PHTS,
   hg38 for SAUNA / immunotherapy / ccRCC — or a liftover policy if a
   single reference is wanted for the cross-cohort comparison.
3. **Whether the training cohort's raw fragments should be
   re-downloaded** (38,774,835 fragments × 627 samples, ~100 GB) so that the
   FRAGMA channel can be measured on the training cohort, or whether
   the first real-data run should use the cohorts already on the NAS
   (PHTS hg19 first, because it is the cohort where the explicit
   methylation channel also exists and where the honest null lives).
4. **Which channel the "sequence" arm means** in the three-way table:
   the tumor-informed mutation panel (this repository's term) or the
   competitor pipelines' own sequence features. The repository has the
   panel; the competitor's sequence features are a different artefact
   and would need a second provenance note.

---

## 6. What this plan deliberately does not do

- It does not refactor the existing extractors, the fusion code or the
  methylome pipeline; the FRAGMA branch is additive.
- It does not overwrite any checkpoint, artefact or published number.
- It does not put a synthetic number in a table, a plot or the README.
- It does not change the published claims: the FRAGMA channel is a new
  ablation, and the existing results stay exactly as they are until the
  new numbers are measured under the protocol of §4.6.
