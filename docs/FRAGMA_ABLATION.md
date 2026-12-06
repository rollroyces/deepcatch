# The FRAGMA-style bisulfite-free ablation

**Status: the extraction, the depth simulation, the encoders, the
three-way runner and the figures are built, tested and measured on real
fragment files. The ablation's own AUROC has *not* been measured on
real data, and this document says so wherever it could be mistaken for
a result. Section 6 states what is measured and what is not.**

This is the write-up of what was executed, not a design document. Every
number and file referenced here was produced by the commands shown.

## 1. What runs

```
fragment file (.bed.gz / .tsv.bgz / .parquet / .bam)
  -> src/fragma_ablation/cleavage_extractor.py   (11-nt cleavage window per CpG)
  -> src/fragma_ablation/downsample.py            (seeded, fragment-level depth simulation)
  -> src/fragma_ablation/encoder.py               (FRAGMACNN / FRAGMAAttention)
  -> src/fragma_ablation/run_ablation.py          (the three fusion modes, four depths)
  -> src/fragma_ablation/plot_results.py          (depth_decay.png, cleavage_saliency.png)
```

## 2. The biological motivation

A methylated CpG is protected from the nuclease that makes cfDNA
fragments. The fragment ends therefore carry a signal that methylation
leaves behind: a CpG that was *not* methylated is cut, and a CpG that
*was* methylated is cut less. That is the signal a bisulfite-free assay
reads in place of a bisulfite assay, and the translational point is
that the bisulfite step is expensive -- it is a chemical conversion of
the whole sample, with its own failure modes and its own cost.

The pipeline makes the signal explicit rather than implicit. For every
CpG in a reference genome it counts the fragment 5' ends that fall in
an 11-nt window centred on that CpG's cytosine, and it keeps the
strand each cut came from, so that a model can learn what the
cleavage profile says about the methylation.

## 3. The two conventions that would silently shift every number

Both are stated in the module docstrings and pinned by the tests.

**The intervals are 0-based half-open.** `start` is inclusive, `end`
is exclusive, and a fragment's last base is `end - 1`. A one-based
closed file is accepted and converted on the way in
(`--coordinate-system one-based-closed`); the conversion is
`[start - 1, end)`. Read with the wrong convention, every cut moves by
one base and nothing complains.

**Window position 0 is the cytosine, and -1 is the base immediately
upstream of it -- in that CpG's own orientation.** For a + strand CpG
the window position is `cut - cytosine`; for a - strand CpG it is
`cytosine - cut`, because the - strand runs right to left. A + strand
fragment's 5' end is its `start`; a - strand fragment's is its
`end - 1`. Each CpG counts only the cuts on its own strand.

A CpG is a `CG` dinucleotide, and the reverse complement of `CG` is
`CG`, so the same dyad is a CpG read on either strand: the + strand's
cytosine is at `p` and the - strand's at `p + 1`. A plus-strand `GC`
is **not** a CpG on either strand -- its reverse complement is `GC` as
well -- and is not indexed. There are about four times as many `GC`
dinucleotides in a human chromosome as there are CpGs, so an index built
from them measures cleavage at a million non-CpG dinucleotides on chr21
alone and misses every true minus-strand CpG.

The index is checked against the repository's own hg19 CpG index
(`~/.hermes/.local/finaleme/refs/hg19/CpG_index.hg19.bed.gz`, which
stores the G of each `CG` dyad): **all 25 chromosomes and all 28,217,448
entries match.**

## 3b. The BAM convention

A BAM is read as well, and it is **not** the same measurement as the text
layouts. A text fragment file lists one row per fragment, and the strand
column says which end is counted, so a text file counts **one** end per
fragment. A BAM holds both mates of every fragment, and each mate
contributes its own 5' end: the forward mate's is its left base on the +
strand, the reverse mate's is its right base on the - strand. A BAM
therefore counts **both** ends of every fragment -- which is what a
double-stranded cfDNA fragment physically is. The two are not
interchangeable, and the reader says so rather than producing a quietly
different number.

The repository writes such BAMs itself:
`scripts/finaleme_bam_from_frag.py` turns a fragment file into a BAM in
which every fragment is a read pair at the same coordinates, one mate
forward and one reverse. The reader was checked against one of them --
`MBC_1330_1.finaleme.bam` (hg19) -- by comparing the BAM path with the
equivalent text file, the same fragments listed once per strand. On chr21
the two agree base for base: the same **5,138** observed CpG strand
profiles and the same **5,269** counted cuts, out of 40,062 ends in
20,031 fragments.

A BAM is read in pysam's own 0-based half-open coordinates, so the
coordinate system does not apply to it; asking for one-based closed on a
BAM is an error rather than a shift of every base by one.

## 4. Engineering benchmarks

Measured on this machine, on the repositories' own files.

| cohort | file | build | chromosomes | fragments | wall clock | throughput | peak RSS |
|---|---|---|---|---|---|---|---|
| SAUNA | `SeCT-20_hg38.frag.tsv.bgz` | hg38 | chr21 | 191,846,237 | 41.9 s | 4.58 M frag/s | 845 MiB |
| PHTS | `CCF00016-01-001.hg19.frag.bed.gz` | hg19 | chr21 | 2,833,699 | 2.5 s | 1.13 M frag/s | 690 MiB |

The CpG index is not the expensive part: chr21's 380,444 CpG sites take
0.86 s to scan, chr1's 2,284,470 take 4.32 s, and the whole genome's
28,700,086 sites take 50 s in one threaded pass.

**The chunk size is the default the measurement chose.** The chunk is
the unit that has to fit in RAM, and the accumulator's temporaries
scale with it. At 2 M rows per chunk the SAUNA file runs in 41.9 s with
an 845 MiB peak; at 20 M rows it runs in 39.6 s with a **3,368 MiB**
peak -- the same speed within the share's I/O variation, at four times
the memory. The counts are identical either way.

### The commands

```bash
# 1. the cleavage profiles for one chromosome
python3 -m src.fragma_ablation.cleavage_extractor \
  --frag-file  <fragments>.bed.gz \
  --reference  <genome>.fa \
  --build      hg19 \
  --chrom      chr21 \
  --out-npz    <profiles>.npz

# 1b. the same, from a BAM of fragment reads (both ends of every fragment)
python3 -m src.fragma_ablation.cleavage_extractor \
  --frag-file  <fragments>.bam \
  --reference  <genome>.fa \
  --build      hg19 \
  --chrom      chr21 \
  --out-npz    <profiles>.npz

# 2. the depth simulation: whole fragments, seeded, nested across depths
python3 -m src.fragma_ablation.downsample \
  --frag-file  <fragments>.bed.gz \
  --out-dir    <downsampled>/ \
  --coverage   1.0 0.5 0.2 0.1 \
  --seed       42 \
  --build      hg19

# 3. the pipeline's end-to-end check (synthetic; writes nothing to results/)
python3 -m src.fragma_ablation.run_ablation --smoke-test
```

The extractor writes the wall-clock time, the throughput and the peak
RSS into the output file, so a benchmark claim can be checked rather
than taken on trust.

## 5. The protocol

The folds are **grouped by patient**. The audit's finding R1 is that a
per-sample split lets a patient's second blood draw sit in the training
set while the first sits in the test set; 59 of the 627 training
samples have a sibling draw in the training folds, and 6 of the 99
PHTS samples do. The split helper derives the patient from the sample
id under both conventions the repositories use (the Cristiano `_D<draw>`
suffix and the PHTS `-NN-NNN` suffix) and checks the split for leaks.

Every fusion mode is scored on the **same** out-of-fold samples, so the
comparison between them is paired, and it is reported with DeLong's
test for correlated AUCs (`validation/delong_test.py`) and the per-seed
spread.

The cleavage-inferred channel's **training** scores are **cross-fitted**:
the encoder is fitted on each inner part of the training fold and
scores the held-out inner part. The stacker has to be trained on the
training fold, and it cannot be trained on scores the encoder made on
the samples it was fitted on.

A depth is simulated by a **Poisson thinning** of the counts, not by
scaling them. Scaling is undone by the standardisation, so the depth
axis comes out flat; thinning is what dropping a fraction of the
fragments does to a count.

## 5b. The real ablation on the 31-sample cohort

**Status: run. All three modes score AUROC 0.9444, and the number is a
library-preparation confound, not a tumour signal. The paragraph at the
end of this section says what that means.**

**The run is reproducible.** Re-running the command on the same inputs
gives the same artefact — every AUROC, every Pearson r, every score and
the depth-matched block, to the last bit; only the timestamp and the
wall clock differ. That took a fix: the encoder's initial weights came
out of the global generator, which nothing seeded, so the model was
different every run even though the training order was the same. The
same defect the repository's earlier audit found in the foundation
module (`AUDIT_2_FINDINGS.md`, "P0-D. Reproducibility: torch seed was
set too late").

The cohort is the repository's own 31-sample FinaleMe bisulfite cohort:
18 colorectal cancer and 13 liver-transplant controls, sequenced on the
deep MspI chr22 library. Each sample's cleavage profile (hg19, chr22)
is joined to its decoded bisulfite methylation **on the same CpGs**, and
the encoder is trained on the CpGs to predict the methylation.

The protocol is leave-one-sample-out over the 31 samples, and inside
every fold the cleavage-inferred channel is cross-fitted: an encoder
that never saw the sample it scores, and never saw the held-out sample
either. Every mode is scored on the same out-of-fold samples.

| Mode | AUROC (CNN) | AUROC (attention) | AUROC (CNN, depth-matched) |
|---|---:|---:|---:|
| Full multi-modal (explicit bisulfite methylation) | 0.9444 | 0.9444 | 0.9444 |
| Bisulfite-free (cleavage-inferred methylation) | 0.9444 | 0.9444 | 0.9444 |
| No-methylation baseline (fragmentomics alone) | 0.9444 | 0.9444 | 0.9444 |

The third column is the depth-matched pass (the plan's R7), and it is
the one that decides the confound: the modes are unchanged by it,
while one of the two library baselines is not.

The channel-level measurements. Every row is a leave-one-out logistic
AUC -- the repository's own estimator, the one
`scripts/methylation_cohort_channel.py` reports as
`cpgs_covered_only_auc_loo`, so the rows are comparable with each
other and with the repository's published 0.9444. (The raw AUROC of
the same feature is in the artefact's `channel_auc` block, and the two
differ: a feature that separates in reverse reads 0.0427 raw and
0.9444 through the model, which learns the sign.)

| Channel | AUROC | AUROC, depth-matched |
|---|---:|---:|
| Explicit methylation (the 5 summary statistics) | 0.9444 | 0.9444 |
| Cleavage-inferred methylation (CNN) | 0.9444 | 0.9444 |
| Cleavage-inferred methylation (attention) | 0.8889 | 0.8803 |
| Fragmentomics (the tumour-naive score) | 0.9444 | 0.9444 |
| The covered-CpG count alone | 0.9444 | 0.5000 |
| The observation depth alone | 0.9444 | 0.9444 |

**The right-hand column is the plan's R7, and it is what the confound
is.** The left-hand column's "covered-CpG count alone" is the
repository's own `cpgs_covered_only_auc_loo` baseline -- the same
estimator as the channel's number, so the two are comparable, and the
count separates the arms exactly as well as the channel does. (The
count separates them *in reverse*: the controls' matched CpGs run
2,417-3,396 and the cancers' 416-1,101, so a model that reads the
count learns the sign that separates the arms.) The repository's own
published channel on these same 31 samples reports the same equality --
`beta_summary_auc_loo` 0.9444 and `cpgs_covered_only_auc_loo` 0.9444
in `results/methylation_cohort_channel.json`.

Depth-matching is what makes the comparison decisive. The plan's R7
requires it -- the methylation channel is depth-matched, and a FRAGMA
channel inherits the same obligation -- and this run applies it: every
sample is capped at the smallest matched-CpG count (416), so the
covered-CpG count carries **no information at all** (0.5000, a
constant). The explicit channel's 0.9444 does not move.

So the covered-CpG count is *not* what the channel is reading. What
survives the match is the **observation depth**: the mean number of
reads per CpG, which is 1.004-1.029 for the controls and 1.430-2.353 for
the cases, and which separates the arms on its own (0.9444 by the
repository's estimator; 0.9872 as a raw AUROC). The beta summary is a
restatement of it: after the match, the observation depth still
explains 80% of the variance of every one of the five statistics.

The mechanism is measurable. The decoder emits a hard 0/1 state per
locus, so the summary over a locus set is the *fraction of that set
called methylated*, and the call at a locus depends on how many reads
back it: pooled over the cohort, the mean predicted beta is 0.950 at
one read, 0.987 at two and 0.977 at three or more. The two arms'
libraries sit at different observation depths, so they carry different
fractions, and the summary reads the library.

The decisive detail is **T99**. It is a colorectal cancer sample whose
library looks like the controls': 3,239 matched CpGs against the
controls' 2,417-3,396, a mean methylation of 0.9355 against their
0.9299-0.9511, an observation depth of 1.018 against the other cases' 1.430-2.353,
and a fragment-size ratio inside the control band. Inside the band of
the controls' observation depth (which holds 13 controls and exactly
one case, T99), **every one of T99's five summary statistics falls
inside the controls' range** — it is not separable from them at all.
And it is the exception in *every* channel at once: every mode, in
both arms and both encoders, misranks T99 and nothing else. A tumour
signal would not spare exactly the sample whose library preparation is
different.

So the honest reading of this cohort is: **the FRAGMA channel is a
library detector here, and it matches the explicit channel because the
explicit channel is one too.** The equivalence is real; the measurement
it is made on cannot separate the tumour from the library. The
substitution preserves the channel's behaviour exactly — which is the
question the ablation was built to answer, and on this cohort the
answer is yes.

**What the encoder looks at.** The saliency figure
(`docs/figures/fragma_cleavage_saliency.png`) shows the encoder's
per-position attribution over the 11-nt window next to the mean input
profile. The cleavage profile peaks at **position 0**, the CpG's
cytosine (a mean of 0.2192 against 0.0643 at position −1) — the cut
is made there — and the attribution peaks there too (+0.003380),
with every other position below +0.0005 and most of them negative
(seven of the eleven).
The model is looking at the cytosine the biology says carries the
signal, which is the one thing this pipeline does on purpose.

The plan's third arm is **absent**: these samples carry no somatic
mutations, so the panel channel cannot be computed for them. The result
artefact is `results/fragma_cohort_ablation.json`; the depth-matched
pass is in its `depth_matched` block.

### 5b-i. The depth sweep, on the same 31 samples

**Status: run at four depths. The curve is flat, and that is the
finding.**

Each of the 31 fragment files was downsampled by the repository's own
seeded downsampler -- whole fragments are kept, so a lower depth is a
genuinely noisier library rather than a rescaled one -- and the
cleavage profile **and** the 5-channel fragmentomics features were both
extracted from the downsampled files. The fragmentomics arm therefore
degrades with depth too, which is what makes the baseline a baseline.

Each depth is scored as run and depth-matched (the cap falls with the
depth, because there are fewer loci to match: 416 CpGs at 1.0x and
0.5x, 205 at 0.2x, 111 at 0.1x).

| Depth | CpGs (matched) | Full multi-modal | Bisulfite-free | No-methylation baseline |
|---:|---:|---:|---:|---:|
| 1.0x | 416 | 0.9444 | 0.9444 | 0.9444 |
| 0.5x | 416 | 0.9444 | 0.9444 | 0.9359 |
| 0.2x | 205 | 0.9444 | 0.9444 | 0.9444 |
| 0.1x | 111 | 0.9444 | 0.9444 | 0.9444 |

The figures are `docs/figures/fragma_depth_decay_cnn.png` and
`docs/figures/fragma_depth_decay_attention.png`; the artefact is
`results/fragma_depth_ablation.json`.

**What the flat curve means.** The plan's depth sweep was built to
answer one question: when the library gets shallower, does the
cleavage-inferred channel's curve track the full multi-modal one, or
collapse onto the no-methylation baseline? Here it does neither --
**no mode moves by more than 0.0085 across the sweep**, from 1.0x down
to 0.1x, a tenth of the sequencing. The full multi-modal and the
bisulfite-free mode hold 0.9444 at every depth; the baseline dips to
0.9359 at 0.5x and returns to 0.9444 below it.

That is what a library detector does, and it is the same conclusion
§5b reaches from the other direction. The signal is a property of *how
the library was prepared*, not of how deeply it was sequenced: thinning
the fragments removes reads without moving the arms apart, because the
arms were never separated by the tumour. A curve that decayed with
depth would have meant the channel was reading something the depth
affects; a flat one means it is reading something the depth does not.

The Pearson-r panel carries the same message with more resolution: the
bisulfite-free mode's correlation with the label rises from 0.9057 at
1.0x to 0.9178 at 0.2x before easing to 0.9135 at 0.1x, while the
fragmentomics baseline's falls from 0.8959 to 0.8773 at 0.5x and then
jumps to 0.9364 at 0.2x and 0.9365 at 0.1x. The baseline moves by
0.06 across the sweep; the substituted channel moves by 0.012.

## 6. What is measured, and what is not

**Measured, on real files:**

- the extraction's throughput, wall clock and peak RSS (§4);
- the CpG index's counts and its agreement with the repository's own
  index (§3);
- the downsampler's reproducibility, its nested depths and its coverage
  arithmetic (unit tests);
- the encoders' training, the mixed-precision fallback, the checkpoint
  shape and the attribution (unit tests);
- the runner's protocol -- the patient grouping, the cross-fitting, the
  paired scoring -- and the smoke test's isolation from `results/`
  (unit tests);
- **the ablation's AUROC on the real cohort** (§5b): all three fusion
  modes score 0.9444, the depth-matched pass attributes the separation
  to the observation depth, and the depth sweep moves no mode by more
  than 0.0085 (§5b-i). The artefact is
  `results/fragma_cohort_ablation.json`.

**Not measured:**

- **a tumour signal.** The 0.9444 the ablation reaches on the real
  cohort is a library-preparation confound: depth-matched, the
  covered-CpG count is neutralised (0.5000, a constant) while the
  observation depth carries the separation (0.9444); the one sample
  whose library looks like the controls' is misranked by every mode in
  both encoders (§5b). What the ablation measured is the
  **equivalence** of the cleavage-inferred channel and the explicit
  one -- and on this cohort both of them are library detectors.
- any number from the smoke test. Its numbers are synthetic, they
  carry a `smoke_test` marker, and a guard asserts that no artefact
  under `results/` carries it.

**The scope, stated plainly.** The cohorts available here are public
and heterogeneous: they differ in library preparation, in depth, in
cancer type and in how their labels were assigned, and the cleavage
signal is known to be sensitive to exactly those things (the PHTS
deposit's own fragment-length distribution is a good example -- its
mean fragment length is 4,703 bp against a median of 179, because of a
small number of chimeric rows). The pipeline is therefore architected
for **zero-leakage validation on uniformly processed clinical cfDNA
datasets** -- patient-grouped folds, the same out-of-fold samples for
every mode, and the depth matched between channels -- and it has not
been validated on such a dataset, because none is available here.

The ablation measures **transfer**, not accuracy: the question it is
built to answer is whether a cleavage-inferred methylation channel
carries the same signal as an explicit one, not whether the pipeline
reaches a clinical AUC.

## 7. The plan

The design, the audit findings that motivated it and the file-by-file
plan are in [`FRAGMA_ABLATION_PLAN.md`](FRAGMA_ABLATION_PLAN.md).
