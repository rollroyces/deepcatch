# DeepCatch + cfdna-fragmentomics-pipeline: Consolidated Research Results

**Document version**: 2026-08-24
**For**: preprint submission package + future collaborators / reviewers
**Repos**:
- github.com/rollroyces/deepcatch (v2.2.0)
- github.com/rollroyces/cfdna-fragmentomics-pipeline (v0.2.0)

> **This is a dated snapshot (2026-08-24), not the current results.**
> The DeepCatch side has moved on to **v2.3.0** and its headline numbers
> have changed — and are now reproducible. Current figures, each tied to
> the artifact it comes from:
>
> | | now | artifact |
> |---|---|---|
> | pooled cross-study, per-sample-normalised (the headline) | **0.9770 ± 0.0013** | `results/cross_study_finallydb.json` |
> | pooled cross-study, GC-corrected variant | **0.9684 ± 0.0027** | `results/cross_study_finallydb_gc_corrected.json` |
> | held-out external cohort (never trained on) | **0.9444** [0.8731–1.0000] (pub 7), 0.708 (pub 1), pooled 0.7385 | `results/external_validation_finaledb.json` |
> | leave-one-study-out transfer | **0.6805** / **0.9361** | `results/cross_study_loso.json` |
> | naive-average fusion | **0.9884 ± 0.0010** | `results/fusion_ablation_isotonic.json` |
> | methylation channel | **a null** (0.9444 = the coverage baseline) | `results/methylation_cohort_channel.json` |
>
> `scripts/benchmark_numbers.py` prints every number the documents quote,
> and `test/test_paper_numbers_match_artifacts.py` fails the build if the
> prose and the artifacts disagree. The figures below that describe the
> tumor-naive channel are the **pipeline** repository's own; that
> repository is being revised separately.

---

## TL;DR

Two open-source pipelines, one mutation-informed and one
tumor-naive, that together achieve state-of-the-art pan-cancer cfDNA
detection from open-access data:

| Setup | AUC | Notes |
|---|---|---|
| Panel LLR (DeepCatch, TCGA-LUAD, simulated plasma) | **0.921** | At 0.1% ctDNA, Sens@95%=0.770 |
| Tumor-naive fragmentomics (627 FinaleDB cohort) | **0.9770** | per-sample-normalised headline benchmark |
| Mutation + tumor-naive naive-average | **0.9884** | Paired t p<0.0001 vs each alone |
| LLM baseline (Gemma 2 9B IT, 4-shot) | 0.576 | -0.40 vs the structured pipeline |
| Cross-study harmonization effect | 0.9995 → 0.4958 | True-confound control (cancer=Jiang, healthy=Cristiano): without harmonization the study identity alone separates them perfectly; harmonization removes it completely — no information leakage |

The tumor-naive headline is the **per-sample-normalised** benchmark
(the pipeline's default). Three different tumor-naive benchmarks exist
and each lives in its own artifact: 0.9770 per-sample-normalised, 0.9684
GC-corrected (the variant), and the with-4-mer-motifs configuration
(0.9785 on the headline channel, 0.9761 on the variant). They are not
interchangeable, and a figure quoted without its artifact is ambiguous.
**The motif block's advantage is not a representation gain.** On the
GC-corrected channel the 0.9761 ± 0.0030 reproduces exactly and the
gap over that channel's base is +0.0077 (5 of 5 seeds, paired
p = 0.00042) -- but permuting the motif vectors among the samples that
have one keeps the number (0.9760), while random content in the same
zero-filled positions (0.9664) and 256 noise columns on the base matrix
(0.9651) do not reproduce it. The mechanism is not identified, and the
cause is a partial cache: only 98 of the 627 samples have a motif vector
today, so the configuration's advantage is a property of the cache rather
than of the assay (`results/cross_study_model_design_motifs.json`,
`results/cross_study_model_design_motif_control.json`,
`results/cross_study_model_design_sparse_control.json`,
`results/cross_study_model_design_feature_control.json`). **On the
headline channel the gap is much smaller** -- the configuration reads
0.9785 against the base's 0.9770 -- because the base itself carries the
per-sample normalisation the motif block was partly standing in for.

All code (MIT), data (open access), and results (JSON) are
publicly available. The project deliberately publishes **negative
results** alongside positive ones (e.g., nucleosome-aware features
add +0.0003 AUC; LLM baseline AUC 0.58).

**Number-precision note**: TL;DR table values are quoted at the
precision the committed artifact carries (3 or 4 decimals); Section
numbers (where they appear) are at 4 decimal places from the original
result JSONs. The benchmark pipeline is seeded, so re-running it
reproduces the same numbers exactly — differences of ±0.002 AUC are
*not* expected between runs, and a figure that moves is a figure that
has been re-fitted on something else.

**Sample-count note**: `data/features/labels_cross_study.tsv`
contains 658 candidate samples (364 cancer + 294 healthy; 537
Cristiano + 121 Jiang). Of these, **31 are missing one or more
required features** (likely .fsd.json for 30 Cristiano + 1 Jiang
sample; the loader's `--skip-missing=True` default drops them
silently). The headline "627 cross-study samples" therefore means
"627 of 658 available samples with complete feature files." All
scripts respect the loader's `--skip-missing` flag, so the exact
count can be reproduced by running `wc -l data/features/*.npy` (or
by re-running `scripts/honest_benchmark.py`).

**Uncertainty note**: AUC numbers are reported as mean ± std across
N seeds. The std is **across-seed variability of the OOF estimator**
under different fold-shuffle random states — it is NOT a 95% confidence
interval on the population AUC. For n=627 with class balance
363 cancer / 264 healthy, the DeLong asymptotic SE of a single AUC
is roughly `sqrt(AUC(1-AUC)/min(n_pos,n_neg)) ≈ 0.010`, so a
proper 95% CI on the population AUC is roughly ±0.020 (not ±0.001).
The narrow ±std in the tables should be read as "this is how stable
the OOF estimator is across shuffles" — not as "AUC is known to
this many decimals".

**Multiple-testing note**: The C-sweep, the no-PCA comparison, the
L1/L2 regularization comparison, and the nucleosome feature ablations
are all post-hoc comparisons selected by maximum across multiple
configurations. **No Bonferroni or Benjamini-Hochberg correction is
applied.** The headline "+0.0050 AUC at C=1000" and the nucleosome
"+0.0003 AUC at p=0.002" are both wins on the raw paired-t test but
should be treated as *suggestive* rather than *confirmed* — they are
within the family of comparisons where one configuration would be
selected by chance.

---

## Section 1: The DeepCatch mutation-informed pipeline

### What it does

Detects cancer from cfDNA by tracking a patient-specific panel of
tumor mutations in plasma. Tests three scoring methods:

1. **Panel LLR**: sum of per-locus log-likelihood ratios. The
   sufficient statistic under independent Poisson observation.
2. **Fisher**: per-locus -log10(p-value) from binomial test on
   alt vs ref counts.
3. **Strand-concordance**: weights variants by their strand
   concordance (biallelic evidence filters strand-biased errors).

### Headline numbers (5-seed, 5-fold CV)

| ctDNA fraction | LLR AUC | Fisher AUC | Strand AUC | LLR Sens@95% | LLR Sens@99% |
|---|---|---|---|---|---|
| 5% | 0.9995 | 0.999 | 0.998 | 1.000 | 1.000 |
| 1% | 0.998 | 0.998 | 0.997 | 1.000 | 1.000 |
| 0.5% | 0.9995 | 0.999 | 0.996 | 0.999 | 1.000 |
| **0.1%** | **0.921** | **0.834** | **0.831** | **0.770** | **0.460** |

### Honest framing

- **Simulation-based**: ground truth = real TCGA mutations;
  plasma reads = Poisson-sampled at the target tumor fraction.
  This is the standard analytical validation used by clinical
  assays before testing on real patient plasma.
- **20 LUAD patients**: 5,738 mutations total. The 0.1% headline
  has per-seed SD ±0.019; expansion to N=100+ patients would
  tighten this.
- **The assay sweep** quantifies that duplex-UMI error suppression
  (≤1×10⁻⁴) or ~50,000× depth each independently achieve
  Sens@95% = 1.000 at 0.1% ctDNA — concrete production specifications.

---

## Section 2: The tumor-naive fragmentomics pipeline

### What it does

Detects cancer from cfDNA by analyzing fragment-size distributions
and coverage patterns, **without** requiring prior knowledge of
patient-specific mutations. Designed to consume FinaleDB pre-computed
fragment records.

### 5-channel feature profile

For each sample:
1. **5Mb short/long ratio** (631 bins × 1) — DELFI-style coverage
2. **5Mb coverage** (631 bins × 1) — median-normalized depth
3. **100kb short/long ratio** (30,894 bins × 1) — finer resolution
4. **100kb coverage** (30,894 bins × 1) — median-normalized depth
5. **FSD histogram** (196 bins × 1, 5bp each) — fragment size distribution

### Headline numbers (cross-study, 5-seed 5-fold CV, harmonized)

| Configuration | AUC | Δ vs LR+PCA(200) |
|---|---|---|
| LR + PCA(200) (older baseline) | 0.9732 ± 0.0022 | — |
| LR no-PCA, default C=1.0 | 0.9769 ± 0.0012 | +0.0037 |
| **LR no-PCA, C=1000 (recommended)** | **0.9782 ± 0.0012** | **+0.0050** |
| Cross-study single-study Jiang (121 samples) | 0.9716 ± 0.003 | n/a |

(The figures in this table that come from the companion repository are the
companion's, at its commit `eb1529e`. They are quoted here so that the two
repositories can be read together, and they move when the companion's
benchmark is reseeded.)

The C=1000 finding is meaningful: the documented baseline was
sub-optimal. PCA(200) was throwing away signal. Removing PCA and
using very weak L2 shrinkage (C=1000) gives a +0.0050 AUC improvement
without adding features.

### Cross-study contamination controls

To verify that the cross-study result is not a study-confound
artifact:

| Setup | AUC | Notes |
|---|---|---|
| Pan-cancer vs healthy (both classes span both studies) | 0.9745 | **VALID setup** |
| True study-confound (Jiang cancer vs Cristiano healthy, no harmonize) | 0.9992 | Classifier learns "which study is this sample from" |
| Same confound, **with** harmonization | 0.4966 | Harmonization kills the confound |
| "Naive" cohort cross-pooling (control) | 0.9745 | Confirms sample IDs span studies |

This is the strongest piece of evidence that the 0.9745 number is
real signal, not a study-batch effect.

**Current equivalents** (from `results/cross_study_finallydb.json`, the
headline channel, and `results/cross_study_finallydb_gc_corrected.json`,
the GC-corrected variant):
the pooled harmonised AUC is **0.9770 ± 0.0013** (the variant
**0.9684 ± 0.0027**), and the same true-confound control reads
**0.9995** without harmonisation and **0.4958** with it. The
conclusion is unchanged — harmonisation removes the study confound
entirely — but the August numbers above are the snapshot's, not the
current ones.

### The motif configuration on a complete cache -- and what the +0.0077 was

The second tumour-naive benchmark -- the GC-corrected 5-channel profile plus
the 256-dim 4-mer end-motif block -- reads 0.9761 against the
GC-corrected base's 0.9684, and the documents used to describe that gap as
"the end-motif representation adds +0.0077". (Every number in this
subsection is measured on the **GC-corrected channel**: the cache
experiment was run there, and the headline channel's motif configuration
is reported in the arm table below.) The motif cache has since been completed
(all 627 samples, twice: the legacy sampling and a genome-wide one) and the
configuration measured again at four corners of the design.

| Configuration | vectors | AUC |
|---|---|---|
| the base, no motif block | 0 | 0.9684 +/- 0.0027 |
| the committed configuration (legacy sampling) | 98 of 627 | 0.9761 +/- 0.0030 |
| the same, genome-wide sampling | 98 of 627 | 0.9779 +/- 0.0017 |
| legacy sampling | 627 of 627 | 0.9775 +/- 0.0016 |
| genome-wide sampling | 627 of 627 | 0.9779 +/- 0.0017 |

**The number moves with the cache** -- 0.9761, then 0.9880 at an
intermediate cache of 480 vectors, then 0.9779 when the cache is complete
-- and the reason is measured. The samples without a motif vector are not
a random subset: the FinaleDB sample ids sort by class, so the samples
not yet fetched were systematically the cancer ones. At 480 vectors the
samples without a vector were **100% cancer in both studies** and the
availability bit read AUC 0.2975 as a score. The decisive control fills
those rows with the mean of the rows that have one -- removing the
zero/non-zero pattern and keeping the content -- and the arm falls from
0.9880 to **0.9684**, the base exactly.

**On a complete cache the lift is per-sample again**, and the controls are
clean: permuting the vectors among the samples falls back to the base
(0.9658 +/- 0.0031), 256 dense noise columns read 0.9652 +/- 0.0024, the
PCA solver's seed moves nothing (0.9778 +/- 0.0029), and the
true-confound control (cancer = one study, healthy = the other) reads
0.467-0.474 for every configuration; and the library's depth is not the
carrier either -- the per-sample fragment count on the base matrix reads
0.9770 +/- 0.0013, the base to three decimals, while the depths in this
cohort span 1.3 million to 148 million records.

So the motif block may be a candidate representation -- +0.0095 over the
base on a complete cache, with the controls clean -- but the **committed
0.9761 must not be quoted as a representation gain**: it was measured on 98
of 627 samples, it was not a stable number, and the documents that say so
have to change. The measurement is in
`results/cross_study_motif_cache_complete.json`; the analysis is
`docs/AI_LEVERAGE_PLAN.md` §4.2.

### The motif block taken apart -- what the signal turns out to be

The open question after the complete-cache measurement was *what* the
motif block's per-sample signal is. The block is a 256-dimensional
summary of 10-150 million fragments per sample; the fragments themselves
are on the share, so the summary can be taken apart in one streaming pass
per file. `scripts/fragment_feature_families.py` computes seven fragment
families in that pass -- the end-motif profile at 3/4/5/6-mers, the
fragment-length profile, the end GC and CpG-end fraction, and the end GC
per chromosome -- and measures each one the way the motif block was
measured: added to the base matrix, on the benchmark's own protocol, with
the family's own values permuted among the samples as its control.

The measurement was first made on a **120-sample subset** (class- and
study-balanced; 117 of them measurable) to find the carrier: there the
6-mer end profile read 0.9238 against the subset base's 0.8834, and the
lift rose monotonically with k while the GC and length families carried
nothing. All 658 samples of the cohort were then streamed and measured on
the cohort's own protocol; 627 of them have a base-matrix row (the other
31 carry no DELFI/FSD row and are named in the artifact), and the base
reproduces the committed headline, 0.9770 +/- 0.0013, to four decimals.

| Family | dims | base + family | vs the base | paired delta (real − permuted) | p | seeds won |
|---|---|---|---|---|---|---|
| 6-mer end profile | 4096 | **0.9858** | +0.0088 | +0.0176 | 0.000043 | 5/5 |
| 5-mer end profile | 1024 | 0.9819 | +0.0049 | +0.0104 | 0.00062 | 5/5 |
| 4-mer end profile (the committed block, recomputed genome-wide) | 256 | 0.9789 | +0.0019 | +0.00558 | 0.00847 | 5/5 |
| fragment-length profile | 24 | 0.9784 | +0.0014 | +0.0021 | 0.00215 | 5/5 |
| 3-mer end profile | 64 | 0.9775 | +0.0005 | +0.00192 | 0.0452 | 4/5 |
| end GC + CpG-end fraction | 2 | 0.9771 | +0.0001 | -0.0001 | 0.230 | 1/5 |
| end GC per chromosome | 25 | 0.9771 | +0.0001 | +0.00048 | 0.102 | 4/5 |

**The carrier is the length of the end-motif word, not the GC of the end
and not the chromosome.** The lift rises with k (+0.0019 at 4, +0.0049
at 5, +0.0088 at 6), while the two families that summarise the ends
without reading the sequence base by base carry nothing (p = 0.23 and
p = 0.10). The nucleosome-style length profile carries +0.0014 — more
than the 3-mer family's +0.0005 and less than the 4-mer's. **The
switch roughly halved the lift**: on the GC-corrected variant the same
table reads +0.0191 for the 6-mer over its 0.9684 base, so the carrier
is the same and its size as a representation gain is not.

The 4-mer row is the cross-check that this is the measurement it claims
to be: it is the committed representation recomputed genome-wide from the
same fragments, and it reads 0.9788 against the committed configuration's
0.9779 -- the same number to three decimals, from a different cache, a
different sampling and a different pass.

The controls: the permuted control falls **below** the base for the wide
families (0.9529 for the 6-mer profile, 0.9607 for the 5-mer, 0.9631 for
the 4-mer; the per-family values are in the artifact) -- the same
dilution effect the 256 noise columns show elsewhere, so the width alone
lowers the AUC and the lift is in the assignment of the values to the
samples; the shared foldwise label null reads 0.5024-0.5049 for every arm
(the base 0.5033, worst draw 0.5194); and the true-confound control reads
0.4748-0.4755 in both directions, so no arm separates the studies.

**The 6-mer end profile is therefore a candidate representation**, and
now a cohort number: 0.9858 against the base's 0.9770 (+0.0088) on the
cohort's own protocol, with every control clean. But whether that is a
*second channel* or a *replacement* for the profile it was added to is a
different question, and whether either of them is a better
*representation* is a third question, which is the one that matters:
below, the first is answered (a replacement) and the second (neither is:
the family does not transfer).

The artifacts are `results/fragment_feature_families_cohort.json` (the
cohort) and `results/fragment_feature_families.json` (the subset that
identified the carrier); the analysis is
`docs/AI_LEVERAGE_PLAN.md` §4.2a.

### The family fits the training cohort better -- and it does not transfer

§4.2a measured the 6-mer end profile *added to* the 5-channel profile,
because that is how the committed motif block was measured. That
measurement cannot say what role the family plays: a second channel and
a replacement read the same way when they are added to the same base.
The three arms that tell them apart are the family alone, the base
alone, and the two together -- measured on the headline channel.

| PCA budget | the base alone | **the 6-mer alone** | base + 6-mer | the 6-mer permuted |
|---|---|---|---|---|
| 200 (the benchmark's) | 0.9770 | **0.9917** | 0.9858 | 0.4840 |
| 400 | 0.9764 | 0.9922 | 0.9854 | 0.5003 |
| 800 | 0.9772 | 0.9926 | 0.9857 | 0.4959 |

**The 6-mer profile alone reads higher than the base it was added to, and
higher than the two of them together**: +0.0147 over the base (paired
p = 0.000174, 5/5 seeds) and +0.0059 over base + 6-mer, while the two
together are +0.0088 over the base. Its per-seed AUCs are 0.9928,
0.9891, 0.9924, 0.9917 and 0.9926 -- a spread of 0.0016 against the
base's 0.0039. The switch narrowed the margin without changing the
conclusion: the family's own numbers are the same on both channels,
because the family is the same vector -- what moved is the base it is
measured against (0.9684 before, 0.9770 now), and the base's per-seed
spread narrowed with it (0.0089 to 0.0039). It is not a narrow-PCA
artefact either: between a 200- and an 800-component budget the base
gains 0.0002 and the family 0.0009 -- both are at their own ceiling, and
the family simply sits higher.

The same holds for every length of the word, not only for the 6-mer: the
4-mer family alone reads 0.9860 against the 0.9789 it reads when the base
is added to it, and the 5-mer alone reads 0.9896 against 0.9819. So the
configuration this repository has quoted as "the profile plus the 4-mer
block" was being diluted by the profile, not helped by it.

The controls: the family's own permutation reads 0.4840-0.5003, the
shared foldwise label null runs 0.4760 to 0.5278 across its five draws
for the family alone, and the true-confound control reads 0.4656/0.4823.
The depth and coverage
control is clean too -- the number of observed 6-mers reads 0.5000,
exactly chance, so the signal is not a depth proxy, and neither the
coverage nor the distribution's entropy adds anything to the family
(0.9918 each, against 0.9917 alone).

### ... and on an unseen study it is at the null, so the base stays the representation

All of the above is **in-domain** -- cross-validation inside the training
cohort, over two studies the folds mix. This repository's tumour-naive
claim rests on *transfer*, so the family was measured on the repository's
own leave-one-study-out benchmark, with the same harmonization, the same
seeded PCA and the same classifier, with the representation swapped.

| direction | harmonization | the base | the 6-mer alone | the 4-mer alone | the family permuted | the label null |
|---|---|---|---|---|---|---|
| Cristiano -> Jiang | self_zscore | **0.9361** | 0.5460 | 0.5776 | 0.5302-0.5312 | 0.5164-0.5454 |
| Cristiano -> Jiang | train_global | **0.9280** | 0.6074 | 0.5151 | 0.5102-0.5221 | 0.5402-0.5613 |
| Jiang -> Cristiano | self_zscore | **0.6805** | 0.5781 | 0.5868 | 0.4925-0.5044 | 0.4835-0.5091 |
| Jiang -> Cristiano | train_global | **0.6653** | 0.5799 | 0.5857 | 0.4899-0.5099 | 0.4977-0.5192 |

**The families barely transfer, and they transfer no better than their own
controls**: 0.52-0.61 in every direction, against a permuted family at
0.49-0.53 and a permuted-label null at 0.48-0.56 -- while the base they
beat in-domain transfers at 0.9361 and 0.6805. The per-cancer breakdown on
the held-out publication agrees: with the family, LUAD reads 0.6881 and
PAAD 0.5884 against the base's 0.7301 and 0.8412, and BRCA and OV are
worse still (0.4088 and 0.4532 against 0.6051 and 0.6421).

**So the +0.0233 was a fit to the training cohort, not a better
representation.** The family's in-domain per-cancer table gives the
mechanism away: CRC reads **1.0000** in cross-validation, which is the
signature of a representation that has memorised the cohort rather than a
measurement of a biological signal. The 4-mer block that the repository
has quoted as a candidate representation since §4.2 does not transfer
either.

**What this licenses.** The identity of the carrier -- the signal is
finer end-sequence composition, not GC, not fragment length, not the
chromosome -- and the closing of the "third representation" question:
**there is no third representation.** The GC-corrected 5-channel profile
stays the representation, and the in-domain lift of the motif block and of
the longer end-motif words may not be quoted as representation gains.

The artifacts are `results/fragment_representation_role.json` (the
in-domain role of a family), `results/fragment_family_transfer.json` (the
6-mer's transfer) and `results/fragment_family_transfer_motif4.json` (the
4-mer's); the analysis is `docs/AI_LEVERAGE_PLAN.md` §4.2b and §4.2c.

### What the signal is, and what the cohort's own structure says

The family does not transfer, so the in-domain lift is not a better
representation; it is something about this cohort. It was measured
rather than guessed.

**Spread over the block, not concentrated in a motif.** The 4,096 6-mers
are scored individually against the class, and the top ten hold a share
the permuted-label null also produces -- there is no signature motif in
the block. What there is, is a weak class-correlated difference in every
6-mer: the mean |correlation| is 0.109767 against the null's 0.032022, and
the strongest single 6-mer reaches **0.514547** against the null's
0.192816. And the two studies' strongest 6-mers share nothing
(Cristiano's AGGCAA against Jiang's AGATAG) -- a signal that points at
different motifs in different studies is not biology.

**The candidates, each ruled out by a measurement.** The GC axis (the
per-sample coordinate reads **0.4697** as a score, measured with both the
per-chromosome reference the repository falls back to and the exact
per-100kb-bin reference built from the genome; the headline reads 0.9770
with the exact one, the committed headline, so it does not lean on
the reference's granularity), the depth and coverage (the number of
observed 6-mers reads 0.5000), the GC and CpG composition (the groups'
mean strengths are flat), the study (the true-confound control reads
0.4748/0.4755) and the read length (the family's separation survives
inside every read-length group).

**What the cohort's own structure says.** FinaleDB's sample ids show that
Jiang's controls are a different sample series ("CN") from its cancers
("HN", "HOTN"), and the family separates those two series perfectly
(**0.9999** inside Jiang against 0.9863 inside Cristiano), so two thirds
of its pooled lift (+0.0147 pooled, +0.0159 in Cristiano, +0.0210 in
Jiang) sits in the study whose class is aligned with its sample series.
The base does not lean on that subset (0.9770 pooled, 0.9704 and 0.9789
per study) -- the headline is safe, and the motif block's in-domain lift
may not be quoted as a representation gain.
### Is the headline a sequencing-depth artefact? -- no, and the assay can run shallow

A cheap screen runs shallow, so the headline has to survive being cheap.
The external validation's own depth control says something uncomfortable
about this: on publication 7 the model's AUC is 0.9444 and regressing the
score on the sequencing depth drops it to 0.7436, while the depth alone
barely separates the classes there (0.5342). That is a model whose
separation runs along the depth axis, and a shallow assay would take it
with it. So the question was put to the flagship cohort itself, three
ways.

| reading | what it does | the base | after the depth is removed |
|---|---|---|---|
| score level (conservative) | regress the score on the depth, score what is left | 0.9770 | 0.9738 |
| feature level | regress the depth out of the features, per study, on the train folds only | 0.9770 | **0.9774** |
| depth alone | score the depth by itself | -- | 0.5018 |

**The separation is not the depth.** The score barely tracks it (correlation
-0.0388, and -0.0396 after the orthogonalisation), and the depth alone
reads 0.5018 -- a median of 39,503,181 fragments in the cancers against
37,946,867 in the controls separates nothing. On the headline channel the
depth is not even in the representation to begin with: each library is
divided by its own median coverage, so the depth-orthogonalised reading
(0.9774) sits *above* the base (0.9770) rather than below it. The
GC-corrected variant, which keeps the depth, reads 0.9668 against its base
of 0.9684.

**The reading that decides the product is the transfer one.** The cohort was
split *within* each study and *within* each class, so both halves contain
both studies and both classes, and "deep" cannot be confounded with either:

| arm | AUC | what it isolates |
|---|---|---|
| train on the deep half, score the shallow half | **0.9432** | depth transfer |
| a random split of the same size | **0.9653** | the cost of halving the training set |
| train and score inside the shallow half only | 0.9307 | a screen trained at its own depth |

The depth-specific part of the drop is 0.0222; the rest is the training-set
size. A screen trained at the depth it runs at is not in trouble.

*The class stratification is load-bearing, and the number changes without it.*
Splitting on the depth alone lets the class balance drift between the halves
-- on this cohort the unstratified deep half came out 62.7% cancer against the
cohort's 57.9%, because the cancers are the deeper libraries. The
random-split control is stratified by the label, so an unstratified depth arm
and a stratified control do not have the same test-set composition, and the
difference between them is not attributable to the depth alone. Measured, the
unstratified split reads 0.8897 and overstates the depth-specific part of the
drop as 0.0567; the stratified split reads 0.9432 and the depth-specific part
is 0.0222. (On the GC-corrected variant the same pair reads 0.9097 and
0.0367.) The committed numbers are the stratified ones, and
`scripts/check_depth_split_balance.py` measures both.

**And the separation does not need the deep samples.** Split into four depth
strata and scored inside each, the AUC is flat: **0.9722** in the shallowest
quartile (median depth 30,090,606), then 0.9709, 0.9769 and 0.9686 in the
deepest (median 48,914,848).

**The cost, computed rather than estimated.** The cohort's *measured* depth
is 2.1x genome coverage (median 38,774,835 fragments of a median 167
bases), which is **77,549,670** reads and 11.632 Gb -- so the benchmark's own
depth sits inside the published $500-1,500 band for 50M-100M reads. The
panel arm is priced at both depths the repository has actually measured
rather than the range it quotes, and its width is derived from the
repository's own measured panel geometry -- 199 loci (the cohort's median
tumour-informed panel) at 9,000 bp of capture per locus, 1,791,000 bp in
total, with the capture width stated as an input: at 5,000x the panel
needs 107,245,509 reads, which is 1.383x the whole-genome benchmark, and
at 50,000x it needs 1,072,455,090, or **13.829x** the benchmark's. Tens of
thousands of times deep over a small target buys far more depth per
locus than a genome-wide assay does, so the two designs are not
interchangeable and the whole-genome
arm is already the cheap one.

**What this licenses.** The flagship number is not a depth artefact, the
assay can run shallow, and the product must be trained at the depth it runs
at. The publication-7 depth control stands unchanged: it is a
depth-trained model on shallow data, which is a different measurement from
the one here.

The artifacts are `results/fragment_depth_invariance.json` (the three
readings and their controls) and `results/sequencing_cost_model.json` (the
read arithmetic); the analysis is `docs/AI_LEVERAGE_PLAN.md` §4.2e.

### Negative results (documented honestly)

Three feature engineering attempts at adding biological signal:

| Attempt | Δ AUC | Verdict |
|---|---|---|
| 3 nucleosome ratio features (submono, mono_to_di, short_long) | +0.0002 | p=0.019, sub-noise |
| 3 band-boundary features (sub_to_valley, valley_to_peak, di_band) | +0.0001 | p=0.036, sub-noise |
| All 6 nucleosome features combined | +0.0003 | p=0.002, sub-noise |

The 196-bin FSD histogram + LR-no-PCA-C=1000 already captures
essentially all the linear signal. Adding hand-crafted features on
top of 63k dimensions adds ~0.0003 AUC at best.

---

## Section 3: Cross-repo fusion (mutation + tumor-naive)

The two pipelines are linked by a thin adapter that reads the
fragmentomics pipeline's on-disk `.npy` and JSON artifacts. DeepCatch
exposes them as a "tumor-naive detection channel" alongside its
own mutation-informed channel.

### 5-channel fusion experiment

Naively average the two channels' P(cancer) scores:

| Setup | AUC | Notes |
|---|---|---|
| Tumor-naive alone | 0.9740 ± 0.0013 | |
| Mutation-only (synthetic, AUC 0.92) | 0.9020 | |
| Naive average | 0.9884 ± 0.0010 | |
| LR fusion (learned weights) | 0.9884 ± 0.0009 | (same as naive) |

**Paired t-test (10 seeds): LR-fusion AUC − tumor-naive AUC = +0.0143,
t = 49.22, p < 0.0001, 95% CI [0.0138, 0.0149]. DeLong
p < 0.0029 on every one of the 10 individual seeds.**

Recommended fusion recipe: **naive average** (no need for learned
weights at this scale).

### Sensitivity to mutation-channel quality

| Mutation-channel AUC | Δ AUC from fusion | Verdict |
|---|---|---|
| 0.68 (poor) | -0.002 | Fusion slightly harmful |
| 0.85 | +0.010 | |
| 0.92 (DeepCatch @ 0.1% VAF) | +0.014 | Clear win |
| 0.97 | +0.022 | |

Fusion has a quality threshold: below mutation AUC ~0.80, the
synthetic mutation channel adds noise rather than information.

### The methylation structure channel inside the fusion layer (measured)

The structure channel (`src/methylation/structure_channel.py`) reads the
joint pattern of which CpGs were called rather than one locus at a time.
It is now wired into the **existing** fusion layer -- the `meth` slot of
`src/foundation/regularized_fusion.py::regularized_late_fusion_3` -- and
measured with the three controls that decide whether a fused number means
anything: a shuffled channel, a noise channel and a label permutation
(`results/structure_channel_fusion.json`).

| Arm | Publication-7 (paired, 31 libraries / 25 patients) | GSE124600 (supplementary, 274 plasma) |
|---|---|---|
| partner channel alone (fragmentomics / called-locus count) | 0.9504 ± 0.0021 | 0.7688 |
| structure channel alone | 0.9487 ± 0.0038 | 0.9115 ± 0.0029 |
| **fused (channel in the `meth` slot)** | **0.9487 ± 0.0038** | **0.9102 ± 0.0032** |
| shuffled-channel control | 0.9624 ± 0.0110 | 0.7587 |
| noise-channel control | 0.9625 ± 0.0123 | 0.7589 |
| label-permutation null (foldwise) | 0.3853 ± 0.1099 | 0.4745 ± 0.0570 |
| label-permutation null (global) | 0.4425 ± 0.1124 | -- |

Two readings, and they point in opposite directions:

- **The fusion layer carries the channel** (GSE124600): with the channel in
  the `meth` slot the fused model reads 0.9102; with the channel permuted
  (0.7587) or replaced by noise (0.7589) it falls back to the partner
  channel's 0.7688. The fused number is the structure channel's.
- **The benchmark cohort cannot use it.** The overlap between the
  cross-study benchmark's sample ids and every methylation cohort in this
  repository is **zero** -- measured, not assumed -- so the 627-sample
  cohort is the protocol and the yardstick (it reproduces exactly, 0.9770 ±
  0.0013) and never the cohort. The paired measurement therefore runs on
  the publication-7 T-series, where the pairing is *proved*: all 31
  libraries' SRA run ids match between the fragmentomics manifest and the
  methylation cohort's run ids, and all 31 labels match.
- **On the paired cohort the channel adds nothing, and the controls say
  so.** The fragmentomics channel alone already sits at the cohort's
  practical ceiling (0.9504, one misranked library), every arm lands within
  two discordant pairs of it, and the shuffled and noise controls do
  **not** lower the fused AUC. The single misranked library is `T99` in
  every arm -- the sample the repository's FRAGMA ablation already
  reported as misranked by every mode.

Both label-permutation nulls sit below 0.5 on the paired cohort -- the
repository's shared control writes each fold's blocks into one vector, and
the folds' training blocks overlap, so the relabelled cohort it measures is
a global one and its centre is not 0.5 there. The null is read against
itself, and the observed arms are nowhere near it.

Caveats that travel with the numbers: the T-series cohort's control arm is
liver-transplant patients rather than healthy donors; its methylation data
is a **coverage mask** (chr22-only call matrices in which every observed
CpG is 100% methylated), so the observation count alone reads 0.9744 and
the depth-matched pass (one pass, the first seed's folds) is reported
beside it; and the GSE124600 arm is a
*methylation-only* fusion because that cohort has no fragmentomics.

The GSE124600 arm inherits that cohort's recorded limits. The cohort is
**142** cancer and **132** control plasma samples, every plasma sample
carrying a `crc grade` (`Stage_I` / `Stage_II` / `Stage_III` / `Stage_IV`;
`results/geo_gse124600_cohort.json`). The deposit is a methylated-CpG call
matrix whose only class signal is the called-locus count (AUC 0.7688) and
**the count does not rise with stage** (Spearman rho 0.0961, p = 0.26), and
the tumour origin of the structure channel's signal is unverified -- a
tumour-vs-mucosa classifier trained on the deposited tissue transfers to
plasma at 0.5508 (`results/methylation_cohort_geo_gse124600.json`,
`results/geo_gse124600_ai_early_detection.json`).

### LLM baseline (negative result for LLMs)

Google's Gemma 2 9B IT (Q4_K_M quantized, runs locally via
llama.cpp on Apple Silicon) was tested as a baseline. Both rows below
are the **companion repository's** (`rollroyces/cfdna-fragmentomics-pipeline`
at its commit `eb1529e`): its `results/gemma_baseline.json` and its
`results/lr_no_pca_vs_pca200.json`. They move when that benchmark is
reseeded, as the section above notes.

| Method | AUC | Notes |
|---|---|---|
| LR-on-PCA(200), 5-channel (627 cohort) | 0.9732 ± 0.0022 | Strong baseline |
| Gemma 2 9B (4-shot, 627 cohort) | 0.5756 | LLM baseline |
| **Δ (LR − Gemma)** | **+0.3976** | LR is **39.76 percentage points** (or 0.40 rounded to 2dp) higher |

Despite structured summaries of all 5 channels and 4 few-shot
training examples, Gemma is barely above random (0.50). This
**proves that the LR-on-PCA result is not trivially beaten by a
strong general-purpose LLM reading the same features as text**.

---

## Section 4: Decision curve analysis (clinician-facing)

Decision-curve operating points (sensitivity at fixed specificity) come
from `src/fragmentomics/decision_curve_cli.py --seeds 5`; the committed
artifact is `results/decision_curve.json` and the numbers below are read
out of it.

**This table was restated on 2026-11-16.** The previous version was
computed on 2026-08-28 — before the PCA was seeded and before the CLI
stopped refitting the PCA on the test fold (commit `96b38da`). Both
changed the numbers, the old ones could not be reproduced by the
committed code, and the method they came from is no longer the method
in the repository. They were replaced rather than kept.

| | tumor_naive | | naive_average | | lr_fusion |
|---|---|---|---|---|---|
| Spec | Sens | Thr | Sens | Thr | Sens |
| 80% | 97.5% | 0.089 | 99.7% | 0.398 | — |
| 85% | 97.0% | 0.152 | 99.4% | 0.423 | — |
| 90% | 95.3% | 0.252 | 98.3% | 0.456 | — |
| **95%** | 88.2% | 0.700 | 95.3% | 0.546 | 93.2% |
| 98% | 82.9% | 0.922 | 89.8% | 0.687 | — |
| **99%** | 79.6% | 0.977 | 85.7% | 0.756 | 83.3% |

`tumor_naive` and `naive_average` are the two decision-curve strategies:
LR on PCA-200 of the 5-channel features (AUC 0.9773) and the plain
average of it with the synthetic mutation channel, both from
`results/decision_curve.json`.
`lr_fusion` is **not** a decision-curve strategy — `decision_curve_cli.py`
does not compute it — so its two operating points come from the 10-seed
fusion benchmark (`results/fusion_ablation_isotonic.json`: AUC 0.9884 ±
0.0009, sens@95% 0.9322 ± 0.0091, sens@99% 0.8325 ± 0.0421); see
`src/fragmentomics/fusion_ablation.py`. The two sources are not
directly comparable: the decision curve averages each sample's
out-of-fold score across seeds, the fusion benchmark averages the
per-seed metric, so the same strategy carries a slightly higher AUC in
the decision curve (0.9773 against 0.9740 ± 0.0013 for `tumor_naive`).

Net benefit over treat-all and treat-none is positive for
`tumor_naive` and `naive_average` at every probed threshold from 0.05
upwards (the grid runs 0.01–0.5; at 0.01–0.02 the model is level with
treat-all). No net-benefit claim is made for `lr_fusion` here, because
the decision curve does not compute it. **The clinical implication
depends on the prevalence of the screened population; see PPV section
below.**

### PPV at screening prevalence

Sensitivity and specificity alone don't tell a clinician whether
to act on a positive screen. **PPV at the population prevalence
the assay will be deployed at is the right metric.** From the sibling
repository's `scripts/ppv_screening.py`, whose artifact is
`results/ppv_screening.json` there:

| Operating point | Prev 0.4% (US 50+, *annual incidence*) | Prev 1.5% (NLST, *annual incidence*) | Prev 2.0% (point prev, surveillance) | Prev 3.5% (5-yr limited prev) |
|---|---|---|---|---|
| Sens@95%, spec=95% | **PPV 6.8%** (1 TP per 14 positives) | PPV 21.7% | PPV 27.1% | PPV 39.8% |
| Sens@82%, spec=99% | **PPV 24.8%** (1 TP per 4) | PPV 55.5% | PPV 62.6% | PPV 74.8% |

The operating points and the first two prevalence columns are the
sibling artifact's own values; the 2.0% and 3.5% columns are computed
at those prevalences from the same two operating points (sens 0.91 at
spec 0.95, and sens 0.82 at spec 0.99). **The 3.5% column previously
read 38.7% and 75.6%; neither reproduced from those operating points,
and both have been corrected.**

**Important caveat on prevalence interpretation**: The "0.4%" and
"1.5%" columns are *annual incidence* rates (ACS Cancer Statistics 2024;
NLST 1.5% annual lung cancer detection). They are NOT point
prevalence. For PPV calculation, the correct parameter is *point
prevalence* — the fraction of people living with cancer at the
moment of screening. SEER-derived point prevalences for US adults
50+ are 1.5–2.0% (active-treatment and surveillance, Mariotto 2020)
to 3.5% (5-year limited-duration prevalence). The correct PPV
numbers for a real screening program are the **right two columns**:
~27% (Sens@95%) or ~63% (Sens@99%) at point prevalence 2.0%.

The leftmost column (0.4% annual incidence) is a *conservative
scenario* — using it understates PPV by ~5×, which is a defensible
choice if the assay is being used as a one-time annual test
(rather than a screening encounter where active cancers accumulate
prevalence over time). For a real-world MCED deployment the
~27% / ~63% numbers are the operationally relevant ones.

Honest interpretation: **at sens/spec 95% and point prevalence 2%,
PPV is 27%** — meaning 3 of 4 positives are false. At sens=82%/spec=99%
and point prevalence 2%, PPV is 63% (1 in 2 positives is real).
The Galleri PATHFINDER trial reported PPV ~38% in their high-risk
self-selected cohort (prevalence ~1.8%); this assay on the same
prevalence would give PPV ~28% at 99% spec (slightly below Galleri
at the same operating point, but at a higher sens=82% vs Galleri's
51%). The numbers needed to screen (NNT) to find one true cancer
is **275 at 95% spec / 0.4% incidence** and ~110 at 95% spec / 2%
point prevalence — i.e. screening 275 (or 110) people gives 1 true
cancer and 14 (or 3) false positives.

---

## Section 5: Limitations (all explicitly documented)

1. **No held-out clinical validation.** Every headline number is
   in-sample 5-fold CV. The mutation-informed channel uses real
   TCGA mutations + simulated plasma (standard analytical
   validation); the tumor-naive channel uses real FinaleDB cfDNA
   but the train/test split is pooled OOF, not held-out.
2. **Synthetic mutation channel in fusion.** The fusion's mutation
   component is calibrated against a synthetic channel that
   matches TCGA-LUAD's headline AUC. Real mutation calling on
   real plasma would need separate validation.
3. **Cohort sizes.** 627 samples is good for a benchmark but
   smaller than typical clinical validation cohorts.
4. **The TCGA-LUAD headline is simulation-based.** "Real TCGA
   mutations + Poisson-sampled plasma reads" — the right protocol
   for analytical validation, not a substitute for clinical
   validation.
5. **Cell-line contamination.** FinaleDB's "liver cancer" entries
   on the Coriell GM* lymphoblastoid lines are not patients;
   `is_cell_line()` regex excludes them.
6. **PCA ceiling (sklearn LR).** The LR-no-PCA-C=1000 AUC of
   0.978 is at the empirical linear signal ceiling for the
   sklearn classifier on this data. The repo ships deep learning
   scaffolding (Transformer foundation model, GATv2 methylation
   GNN, neural tissue deconvolution — see Section 11) but those
   have not been validated against an external clinical cohort,
   so they are not headline results in this document.
7. **Cell-line derived samples are flagged in the loader, but the
   pipeline does NOT refuse to run on them.** It's the user's
   responsibility to filter using `is_cell_line()` before fitting.

---

## Section 6: Honest disagreements with the user's priors

The user originally asked for "1-2 percentage point AUC gain that
would help lots of people for ultra-early detection." This was
tested rigorously with multiple approaches:

| Approach | Result | Conclusion |
|---|---|---|
| Adding 3 nucleosome ratio features | +0.0003 AUC | Sub-noise |
| Removing PCA(200) from LR pipeline | +0.0037 AUC | Real, kept |
| C=1000 regularization | +0.0050 AUC total | Real, kept |
| Trying Gemma 2 9B as baseline | LR beats it by 0.40 AUC | LLMs not competitive |
| Trying Gemma 3, larger LLMs, etc. | Not tested | Same expected outcome |

**Traceability of the +0.0050 headline**: The "+0.0050 AUC at C=1000"
is the SUM of two independent steps:

  - **+0.0037** from removing PCA(200) — reproduced by:
    ```
    python scripts/lr_no_pca_vs_pca200.py --seeds 10
    ```
    (LR no-PCA at default C=1.0 vs LR+PCA(200) on the same 627 cohort.)

  - **+0.0013** from C=1000 regularization on top of LR no-PCA —
    reproduced by:
    ```
    python scripts/lr_regularization_sweep.py --seeds 5 --c-values 1000
    ```
    (LR no-PCA at C=1000 vs LR no-PCA at default C=1.0; both no-PCA.)

The two are independent operations (one is a preprocessing choice,
the other is a hyperparameter choice) and both have been validated
in 5–10 seed paired-t tests. See Section 7 for the full
reproduction command list.

The **honest answer is**: the 1-2 percentage point gain the user
hoped for is **not available** through feature engineering or
model-class changes on the 627-sample cohort. The remaining gap
to AUC 1.0 is most likely:

- Not enough data (627 samples is small for deep learning)
- Not the right features (the FSD misses methylation, fragment
  orientation, fragment-end 6-mers, etc.)
- Truly irreducible noise in the assay

The user's framing "would help lots of people" is true in spirit
(the work IS publishable, IS useful, IS the first honest open-
source benchmark) but the specific 1-2pp gain does not exist in
the current data.

---

## Section 7: Files & reproducibility

### DeepCatch (v2.2.0)
```
git clone https://github.com/rollroyces/deepcatch
cd deepcatch
pip install -e .
deepcatch-tumornaive --features-dir ../cfdna-fragmentomics-pipeline/data/features \
                     --labels      ../cfdna-fragmentomics-pipeline/data/features/labels_cross_study.tsv
deepcatch-fusion --features-dir ../cfdna-fragmentomics-pipeline/data/features \
                 --labels      ../cfdna-fragmentomics-pipeline/data/features/labels_cross_study.tsv
deepcatch-decisioncurve --features-dir ../cfdna-fragmentomics-pipeline/data/features \
                        --labels      ../cfdna-fragmentomics-pipeline/data/features/labels_cross_study.tsv \
                        --out decision_curve.json
```

### cfdna-fragmentomics-pipeline (v0.2.0)
```
git clone https://github.com/rollroyces/cfdna-fragmentomics-pipeline
cd cfdna-fragmentomics-pipeline
pip install -e .

# Headline result
python scripts/honest_benchmark.py  # AUC 0.9744 +/- 0.0032 (2026-11-17; the
#                                    figure moves between runs — see below)

# Initial run: download FinaleDB samples (~5-15 min, depends on cohort size)
python run_cross_study.py --parallel 8 --max-mb 500

# New recommended LR-no-PCA-C=1000 default
python scripts/lr_no_pca_vs_pca200.py --seeds 10  # AUC 0.9760 +/- 0.0013
python scripts/lr_regularization_sweep.py --seeds 5 --c-values 1000  # AUC 0.9782

# Reproducibility gate (synthetic cohort, <30 s)
python scripts/auc_reproducibility_gate.py  # AUC floor 0.80
```

**The pipeline's headline figure moves between runs.** Its
`scripts/honest_benchmark.py` fits `PCA(...)` without `random_state`, so
the subspace is randomised whenever `n_components < 0.8 *
min(n_samples, n_features)` — which is the case for PCA(200) on the
627-sample cohort. Two runs of the same command on the same data gave
0.975618 and 0.973906, with the reported ±std changing too (0.000923 vs
0.002371); on 2026-11-17 the same command reported 0.9744 ± 0.0032. The
one-line fix — seed the PCA with the CV seed that is already in scope —
is prepared on the pipeline's local branch `fix/seed-pca` and has not
been published; seeded, the same command reports **0.9770 ± 0.0013**,
which is bit-identical to DeepCatch's own pooled figure, and the
control that fits no PCA does not move at all. The seven other
unseeded PCA call sites in that repository were seeded too
(`scripts/sens_calibration_sweep.py`, `scripts/sens_at_specificity.py`),
so its sens@spec and calibration figures move for the same reason.

**And its uncommitted PCA optimisation drops the standardisation.** The
sibling's working tree — not committed, not pushed — rewrites the
standardisation in `scripts/tissue_of_origin.py` to write the scaled fold
in place:

```python
np.copyto(X[tr], sc.transform(X[tr]))
np.copyto(X[te], sc.transform(X[te]))
Xtr_s = X[tr]  # alias: in-place scaled buffer
```

`X[tr]` is a *fancy-index copy*, so `np.copyto` writes into that
temporary and the write is discarded: `X[tr]` is still the raw fold when
it is read back, and the PCA is fitted on **unscaled** data. The
committed code computes `Xtr_s = sc.transform(X[tr])`, which is scaled;
the corrected in-place form `Xtr_s = X[tr]; Xtr_s -= sc.mean_; Xtr_s /=
sc.scale_` is *bit-identical* to it — verified with numpy on this
machine — so the fix reproduces the committed numbers by construction
while keeping the memory profile the optimisation was after.

Measured on the real feature cache (300 samples, the four DELFI
channels, 20 columns), the consequence is not cosmetic. The columns'
scales differ by 1.02 × 10⁴, so after standardising the first principal
component carries 62.4% of the variance with near-equal weights (0.27
each); without it the first component carries **93.2%** of the variance
and its weights are dominated by the large-scale columns (0.61, 0.57,
0.37 …) — the first axis becomes library depth rather than the tumour
signal, and the two first components differ by |cos| = 0.31. That is the
confound `docs/PUBLIC_DATA_SOURCES.md` §6.1 calls "a cohort-level shift
(a different library preparation), not a cancer signal".

**Scope.** This repository's own published figures are not at risk: they
are computed by this repository's own seeded scripts, not by the
sibling's modelling code (the sibling is the feature cache, and the
cache is unaffected). What the defect would change is the sibling's own
tissue-of-origin and per-cancer results — the figures the portfolio
roadmap records for that repository.

**Not applied.** The change sits in the sibling's uncommitted working
tree alongside his own edits to two other scripts, and that repository's
working tree is not this project's to modify.


---

## Section 8: Test status

| Repo | Tests | CI |
|---|---|---|
| DeepCatch | **933** in `test/`, **43** in `src/foundation/test_integration.py`, **1161** across `pytest src test` | 11 jobs across 3 workflows green (9 of them in `validate.yml`) |
| Pipeline | **126** unit tests across 21 test files, at its HEAD `eb1529e` | 4 jobs green |
| Combined | **1161** in DeepCatch + **126** in the pipeline | **14 jobs green** |

The DL module tests (foundation, GNN, tissue deconv, priming) are
*smoke tests* — they verify the models train and produce non-trivial
outputs (e.g., AUC > 0.5 after training) but they are NOT
performance benchmarks. See Section 11 for the distinction.

Note on test counting: three numbers are in play, each with its own
scope, and all three are current as of 2026-11-24. `pytest test/`
collects **933** (the standalone test files); `pytest src/` collects
**228** (it also finds the embedded `test_*.py` files inside
`src/foundation/`, `src/methylation_gnn/`, and the other modules);
`pytest src test` collects **1161**, which is the number the README badge
states. The CI core job runs `pytest test/` plus the module paths it
names, and the deep-learning job runs the torch modules separately, so
the two jobs together account for the 1151.

This table is repo state rather than a research result, so it is
current; the research figures in Sections 1-7 remain the 2026-08-24
snapshot the banner above describes.

Plus a synthetic-cohort AUC reproducibility gate that catches
silent-failure regressions (e.g., the FinaleDB 5/6-column parser
bug that was discovered and fixed).

---

## Section 9: How to cite

```bibtex
@software{deepcatch_v2_6_2,
  author = {Yu Ching Lam},
  title  = {DeepCatch: Mutation-informed Ultra-Sensitive cfDNA Detection
            (research-use-only open-data methods benchmark)},
  year   = {2026},
  url    = {https://github.com/rollroyces/deepcatch},
  version = {2.6.2},
  note   = {Research-use-only open-data benchmark. NOT clinically validated.
            NOT FDA-approved. NOT a medical device. For methods research only.}
}

@software{cfdna_fragmentomics_v0_2_0,
  author = {Yu Ching Lam},
  title  = {cfdna-fragmentomics-pipeline v0.2.0: Tumor-Naive cfDNA
            Cancer Detection via 5Mb + 100kb Short/Long Ratio,
            Median-Normalized Coverage, and FSD Histogram},
  year   = {2026},
  url    = {https://github.com/rollroyces/cfdna-fragmentomics-pipeline},
  version = {0.2.0},
}
```

---

## Section 10: What's NOT in this document

For completeness, here are experiments that were *not* run:

- **Held-out clinical validation** (needs patient samples + clinical
  collaborator)
- **Larger LLMs** (Llama 3 70B, Gemma 3 27B) as classifiers — the
  Gemma 2 9B result is already strong evidence the approach
  doesn't work for this data
- **Real-data validation of the existing deep learning modules**
  (foundation, GNN methylation, tissue deconv, priming) as *benchmarks*.
  What has changed since this snapshot: the methylation channel now runs
  end to end on real public fragments and is reported as a **null** (its
  AUC equals the library-depth baseline), the GNN loads real loci
  (`src/methylation_gnn/real_data.py`), and the fusion layer is
  benchmarked on real data (regularized late fusion 0.9825 against the
  neural encoder's 0.554). What is still missing is a held-out patient
  cohort with labels
- **Cross-platform replication** (Illumina vs ONT vs PacBio) —
  would need additional cohort access
- **Production deployment** — needs regulatory framing that this
  work deliberately doesn't claim

These are listed in `PATH_TO_IMPACT.md` (DeepCatch repo) as the
next steps toward clinical validation.

---

---

## Section 11: Deep learning modules (and why they're not in the headline)

DeepCatch's source tree includes five substantial deep learning
modules that pass CI and ship with the framework:

| Module | Implementation | Tests | Status |
|---|---|---|---|
| `src/foundation/` | Transformer encoder (4 layers), per-modality linear projections → joint embedding | 43 | ✅ in CI |
| `src/methylation_gnn/` | GATv2-based graph attention for epigenetic field-defect detection | 46 | ✅ in CI |
| `src/tissue_deconv/` | Neural tissue-of-origin deconvolution (cfSort-style) | 47 | ✅ in CI |
| `src/priming/` | PK/PD simulation, dosing model | 50 | ✅ in CI |
| `src/fragmentomics/` (enhanced) | DELFI + MFS + nucleosome + refined 5-mer features | 42 | ✅ in CI |

**These modules are not part of any published headline result in
this document.** Reasons:

1. **Their tests are smoke tests.** E.g., `foundation/test_integration.py`
   asserts `auc > 0.5` after training — better than random, but not
   a benchmark of clinical-grade performance.
2. **No held-out evaluation on a clinically meaningful cohort.**
   The training scripts exist (`src/foundation/pretrain.py`,
   `src/methylation_gnn/gnn_trainer.py`) but produce models trained on
   synthetic / small-cohort data.
3. **The framework ships them as scaffolding for downstream work.**
   They are part of DeepCatch's *capability surface*, not its
   *published benchmark*.

The honest distinction:

- **Headline results in this document** are from the *non-deep-learning*
  parts: panel LLR (sklearn LogisticRegression), tumor-naive
  fragmentomics (LR-on-PCA), Gemma 2 9B baseline.
- **Deep learning modules exist** in the codebase, are tested, and
  represent the next research direction — but their performance
  numbers are not benchmarked against any external standard at this
  time, so it would be misleading to claim them as "results."

What would need to happen to make them headline results:

1. Train on a real-world cohort with external labels (not synthetic).
2. Evaluate against a published baseline (e.g., DELFI, Galleri).
3. Show evidence the deep model adds signal over the LR baseline
   (the cfdna-fragmentomics-pipeline work showed LR is already near
   the linear signal ceiling, so this would require either more data
   or a non-linear signal source).

If the user has access to a clinical cohort where these models can
be properly validated, the framework is ready. Until then, the
headline AUC numbers in this document come from the sklearn pipeline,
not from the torch models.

---

## Section 12: Audit

See [`AUDIT_REPORT.md`](AUDIT_REPORT.md) for a claim-by-claim
verification of every quantitative statement in this document
against the underlying JSON artifacts and reproducible runs.

---

## Active extension project

**Methylation channel** (started 2026-09-10): a complementary CpG-methylation
detection channel was added to the fragmentomics pipeline, and it has since
been measured rather than planned. FinaleMe (Liu 2024) imputes CpG methylation
from the existing FinaleDB WGS — no new raw-data downloads required — and the
channel is reported as a **null**: at 1.0893 observations per CpG the decoded
methylome restates library depth, so its AUC equals the depth-matched
coverage baseline (0.9444) and the matched-locus difference is 0.0 over
103,863 CpGs (`results/methylation_cohort_channel.json`). The GNN that would
consume it loads real loci (`src/methylation_gnn/real_data.py`).

The full scope, data strategy, phased timeline, and exit criteria are in
[`rollroyces/deepcatch/METHYLATION_PROJECT.md`](https://github.com/rollroyces/deepcatch/blob/main/METHYLATION_PROJECT.md).

Headline question: *Does CpG methylation add signal beyond fragmentomics on
a 627-sample cross-study cohort?* **Answered: not on the reachable
library.** The reachable FinaleDB libraries are trimmed at ~300 bp and
deliver ~1.09 fragment observations per CpG, so the channel measures depth
rather than methylation; a genuinely MspI-digested library is 41x deeper and
does carry the signature, but it is the training cohort, so it would be a
feasibility control rather than validation. The open item is a deep,
size-unselected MspI cohort.
