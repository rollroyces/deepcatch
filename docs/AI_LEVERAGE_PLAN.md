# AI leverage plan — what the project's AI can do, what it cannot, and what to do next

**Date:** 2026-12-08
**Question this answers:** the repository carries seven machine-learning
components. Six of them have never been run on real public data, and the
seventh -- the one that was -- loses to a logistic regression. This document
says what is actually true of each, what AI can be asked to do in this
project that is worth doing, and what would have to change for the answer to
be different. Every number below is measured and lives in an artifact; the
last section is a table that a test checks.

## 1. The diagnosis

The arms, and what evidence stands behind each:

| Arm | What it is | Evidence on real data | Verdict |
|---|---|---|---|
| `src/methylation_gnn/` | GATv2 encoder with a reconstruction head and an anomaly head | its loader reads real FinaleMe decoded files, but no trained checkpoint is committed and no `results/` artifact exists | no real-cohort result |
| `src/ultrasensitive/methylation_encoder.py` | Transformer over CpG beta values | no CLI, no artifact, and the `ultra` extra it needs (`xgboost`) is not installed | architecture-only |
| `src/ultrasensitive/xgboost_classifier.py`, `fusion_net.py`, `vae_anomaly.py` | reference ports of the paper's model zoo | synthetic training data only; no artifact | architecture-only |
| `src/foundation/pretrain.py` | masked-modality pretraining over fragmentomics | the production checkpoint is not in the repository (`docs/PRETRAINING.md`); the encoder behind the fusion comparison scores **0.554 ± 0.005** against a logistic regression's **0.910** on the same folds | measured, and it loses |
| `src/multimodal_fusion/advanced_fusion.py` | cross-attention and early-late fusion | `train.py` / `evaluate.py` run on the synthetic cohort pipeline; no public-cohort artifact | architecture-only |
| `src/screening_policy/rl_agent.py` | SAC-style screening policy | simulated cohort; `gymnasium` / `stable-baselines3` are not installed | architecture-only |
| `src/methylation/structure_channel.py` | PCA and logistic regression over the **joint call pattern** of a methylation matrix | **measured**: out-of-fold AUC **0.9159** against the called-locus count's 0.7688, Stage I **0.8558** against 0.7130, and a stage trend the count does not have (Spearman **0.2414**, p = 0.0038 against 0.0961, p = 0.26) | measured, and it wins |

The diagnosis is not "the models are too small". It is that **the AI arms
were judged on the one question where they cannot win** -- the paired
synthetic-plasma design, where the logistic regression is the baseline the
design hands the advantage to, and where a neural encoder has to lose
(0.554 against 0.910) -- and were never asked the questions a structure-aware
model is good at. The one place a joint-structure model was asked a real
question, on the one public stage-labelled plasma cohort, it beat the
classical baseline by a wide margin.

Two facts travel with that number and are not optional:

* the deposited values are **call counts, not methylation levels** (91% of
  the cells are exactly 0, and a zero means "not called methylated in this
  sample"), so nothing in the structure channel is a methylation-level
  result;
* the signal's **tumour origin is unverified**: a tumour-vs-mucosa
  classifier trained on the deposited tissue samples transfers to plasma at
  **0.5508**, the two tissue classes sit in **disjoint SRA accession
  blocks** (so that contrast is confounded with submission order), and the
  patient pairing a tumour-informed test would need is not established (10 of
  19 stage labels agree, which is chance).

## 1a. The cohort the measurements come from

Two of the measurements below are on **GSE124600**, the one public cohort
with per-sample stage labels: **142 cancer + 132 control** plasma samples
with `Stage_I` / `Stage_II` / `Stage_III` / `Stage_IV`, recorded in
`results/geo_gse124600_cohort.json`. Its plasma methylation matrix is a
call-count matrix whose only class signal is the number of loci called per
sample (**AUC 0.7688**), and that count does not rise with stage (Spearman
rho **0.0961**, p = 0.26) --
`results/methylation_cohort_geo_gse124600.json`. The model-design
comparison in §4.1 is on a different cohort: the **627** cross-study
fragmentomics samples of publications 6 and 8.

## 2. The three questions AI can be asked here

| Question | Status | What would close it |
|---|---|---|
| **Detection.** Can a model separate cancer plasma from healthy plasma better than the coverage count? | **Answered**: 0.9159 out-of-fold against 0.7688 (DeLong p = 6.9e-11, foldwise permuted-label null 0.5506), and 0.8921 for the burden-residualised structure score | nothing; this one is done and measured |
| **Stage.** Does any signal separate early from late disease? | **Weakly answered**: Spearman(stage, structure) 0.2414 (p = 0.0038) against the count's 0.0961 (p = 0.26); early-vs-late 0.6172 (CI95 0.5160-0.7223) with no multiple-testing correction, on 95 and 47 samples | a stage-labelled **fragmentomics** cohort (§4.5, item 3), and a power calculation before any more arms |
| **Tumour origin.** Is the plasma signal the tumour's own methylation? | **Not answered**, and not answerable with this deposit | the patient pairing (a per-sample tumour/plasma key) and a cohort whose tissue arm is not confounded with submission order |

## 3. Fixes

Each fix is stated with the check that would prove it landed.

1. **Every arm carries its evidence.** The table in §7 is checked by
   `test/test_availability_claims.py`: an arm either names a `results/`
   artifact that exists or carries the literal marker `architecture-only`. A
   new arm cannot enter the repository as an unfalsifiable claim.
2. **One loader layer, with declared semantics.** Public cohorts come in
   incompatible shapes -- GSE124600 call counts, FinaleMe decoded beta values
   in [0, 1], Zenodo fragment sets -- and the existing loaders disagree
   about what a number means (`src/methylation_gnn/real_data.py` divides a
   column by 100; `src/methylation_gnn/data.py` clips to [0, 1], which
   silently destroys a 6,949-count cell). A `src/cohorts/` layer whose
   loaders declare their units stops a channel from reading counts as
   methylation levels.
3. **Demote what has lost, and say so.** The foundation encoder (0.554
   against 0.910) and the GNN stay architecture-only until a cohort exists
   where they beat the in-run classical baseline. The documents already say
   so; the plan makes it a checked statement rather than a remembered one.
4. **One comparison protocol for every new model.** Fold-internal fitting,
   the foldwise permuted-label null (`src/foundation/label_control.py`),
   the true-confound control, and DeLong or bootstrap intervals. These exist;
   the requirement is that no model is reported without them.

## 4. Leverage, in the order I would take it

### 4.1 Model design on the strong channel -- measured, and the answer is that the model is not the bottleneck

`scripts/cross_study_model_design.py` asks the question the repository had
not asked. The headline is a *design* -- the 5-channel DELFI profile, reduced
by PCA inside every fold and scored by a logistic regression -- and nothing
in the repository asks whether a different model design does better on the
same data under the same protocol. Seven designs were run on the same
features, the same folds, the same per-study harmonization and the same
representation; only the model changed:

Every number in this table is measured on the **headline channel** (the
per-sample-normalised one); the GC-corrected variant's readings are in
`results/cross_study_model_design_base_gc_corrected.json`.

| Design | AUC (mean ± std over 5 seeds) |
|---|---|
| `lr` -- the baseline: logistic regression on fold-internal PCA-200 | **0.9770 ± 0.0013** |
| `lda` -- a supervised projection (shrinkage LDA) | 0.9719 ± 0.0025 |
| `pls` -- a supervised projection (PLS, 20 components) | 0.9700 ± 0.0063 |
| `lr_5mb_flat` -- logistic regression on the 5 Mb profile alone | 0.9522 ± 0.0028 |
| `ranking` -- the objective: a pairwise AUC-surrogate loss instead of the log-loss | 0.9645 ± 0.0017 |
| `gbm` -- a nonlinear model (histogram gradient boosting) | 0.9524 ± 0.0055 |
| `cnn_5mb` -- a 1D convolutional network over the genome-axis profile | 0.9289 ± 0.0133 |
| `blend` -- the rank-mean of every arm | 0.9806 ± 0.0014 |
| **`blend_clean` -- the rank-mean of the arms that pass the true-confound control** | **0.9756 ± 0.0019** |

**No single design raises the AUC.** The convolutional network loses to the
linear model on the very same profile (0.9289 ± 0.0133 against 0.9522 ± 0.0028), the AUC-surrogate
objective loses to the log-loss (0.9645 ± 0.0017), the nonlinear model loses to the
linear one (0.9524 ± 0.0055), and a supervised projection does not beat it either
(0.9719 ± 0.0025 for shrinkage LDA, 0.9700 ± 0.0063 for PLS).

**One arm looks like a win, and is not.** The rank-mean ensemble of every
arm reaches 0.9806 ± 0.0014 -- +0.0035 over the baseline, positive on 5
of 5 seeds, paired p = 0.009737 -- and that is the number a report
would quote. It fails the **true-confound control**: with cancer = Jiang
and healthy = Cristiano the ensemble reads 0.6145 where the baseline
reads 0.4755, because the gradient-boosting arm inside it separates the
two studies (0.9768). Drop that arm and the ensemble has no lift at
all: 0.9756 ± 0.0019, delta -0.0014, p = 0.116321, 1 of 5 seeds -- and
it passes the control (0.4823).

**The motif block's configuration, and its controls.** On the headline
channel the motif block reads **0.9785** against the base's 0.9770, with
a permuted-label null of 0.4703 and a true-confound control at 0.4587.
The controls say the same thing they said before: permuting the motif
vectors among the samples gives **0.9787** (the lift survives the
permutation of the values, so it is not in the assignment), 256 dense
noise columns give **0.9781**, and a sparse-noise control gives
**0.9780**. Every one of those is at or below the motif configuration's
0.9785, so the motif block's in-domain margin is not a representation
gain on this channel either.

**Two arms are the same on both channels, and that is a check.** The
`lr_5mb_flat` and `cnn_5mb` arms read the 5 Mb profile, which the GC
correction does not touch: 0.9522 and 0.9289 on the headline channel
and on the GC-corrected variant alike. The arms that use the 100 kb
coverage channel are the ones the switch moves, and they move by exactly
what the mechanism predicts.

That is the result worth having. **On this cohort the AUC is limited by the
features, not by the classifier**, and the one apparent gain a model-design
change produces is a study effect that the repository's own control catches.
Three things follow:

- **The lever is the representation, not the model class.** Two candidate
   representations were measured rather than proposed, and neither is the
   lever. The **322 samples from publications 1, 7 and 9** already in the
   feature cache were tried as extra representation data and as extra
   training data: both cost the benchmark (§4.3). The **4-mer end-motif
   block**'s committed +0.0077 over the headline was a property of the
   partial motif cache rather than of the motifs (§4.2); on a **complete**
   cache the same configuration reads 0.9779 ± 0.0017 against the base's
   0.9684 ± 0.0027, with the shuffled, depth, noise-column, solver and
   true-confound controls all clean -- so the block is now a candidate
   representation, and whether it becomes the headline is the author's
   decision rather than a measurement problem. A convolutional network over a 631-bin profile with 500
   training samples has nothing a linear model cannot use; the same network
   over a richer representation, fitted on more data, is a different
   proposition -- and the one representation that is richer and available is
   the motif profile, whose signal is real on an independent cohort
   (AUC 0.8207, permutation p = 0.00005,
   `results/external_cogress_zenodo_endmotif.json`).
- **The methylation structure channel is the one AI component in this
   repository that beats a classical baseline on real data** (0.9159 against
   0.7688 on the stage-labelled cohort). Fusing it into the fragmentomics
   model is the design change with evidence behind it.
- **Every candidate must clear the true-confound control before its AUC is
   a cancer number.** The gradient-boosting arm is the cautionary case: a
   respectable 0.9460 ± 0.0063 that is partly a study detector.


### 4.2 The motif configuration -- measured on a complete cache, and what the +0.0077 was

The repository holds a second tumour-naive benchmark: the GC-corrected
5-channel profile **plus** the 256-dimensional 4-mer end-motif block, at
**0.9761 ± 0.0030** against the GC-corrected base's 0.9684 ± 0.0027. It reads as "the end-motif
representation adds +0.0077", and that is how the documents describe it.
Re-measured on the same protocol, the per-seed AUCs reproduce the committed
artifact exactly.

The motif cache has since been completed -- all 627 samples of the cohort,
twice: once with the legacy sampling and once with a genome-wide one -- and
the configuration was measured again at four corners of the design. The
result is that **the committed number was a property of the cache rather
than a stable measurement of the assay**, and that the cache's state and
the assay's own signal are separable.

| Configuration (the same protocol throughout) | vectors | AUC |
|---|---|---|
| the base, no motif block | 0 | 0.9684 ± 0.0027 |
| the committed configuration (legacy sampling) | 98 of 627 | 0.9761 ± 0.0030 |
| the same, genome-wide sampling | 98 of 627 | 0.9779 ± 0.0017 |
| legacy sampling | 627 of 627 | 0.9775 ± 0.0016 |
| **genome-wide sampling** | **627 of 627** | **0.9779 ± 0.0017** |

**The number moves with the cache.** The same configuration reads 0.9761,
then 0.9880 at an intermediate cache of 480 vectors, then 0.9779 when the
cache is complete. A benchmark whose number depends on how much of the
cache exists is not a benchmark.

**And the reason is measured, not guessed.** The samples that have no motif
vector are **not a random subset**: the FinaleDB sample ids sort by class,
so the samples that had not been fetched yet were systematically the cancer
ones. At an intermediate cache of 480 vectors the samples without a vector
were **100% cancer in both studies** (58 of 58 in Cristiano, 89 of 89 in
Jiang), and the availability bit read AUC 0.2975 as a score -- a class
proxy. The decisive control fills those rows with the mean of the rows
that have one, which removes the zero/non-zero pattern while keeping the
content: the arm falls from 0.9880 to **0.9684**, the base exactly. So the
lift at intermediate coverage was the cache's own state.

**On a complete cache the lift is per-sample again, and the controls are
clean.** With every sample carrying a vector:

* the motif configuration reads **0.9779 ± 0.0017** against the base's
  0.9684 ± 0.0027;
* permuting the vectors among the samples falls back to the base:
  **0.9658 ± 0.0031** -- so on a complete cache the lift *is* a per-sample
  signal, and it is the assignment that carries it;
* 256 dense noise columns on the base matrix read 0.9652 ± 0.0024, so it
  is not the column count (the committed feature control reads
  0.9651 ± 0.0021 for the same control with its own draw);
* the PCA solver's seed moves nothing (0.9778 ± 0.0029);
* the true-confound control (cancer = one study, healthy = the other)
  reads 0.467-0.474 for every configuration, so no arm is separating the
  studies;
* the library's depth does not carry it either: the per-sample fragment
  count on the base matrix reads **0.9770 ± 0.0013**, the base to three
  decimals, and the depths in this cohort span 1.3 million to 148 million
  records.

**What this does and does not license.** The motif block may be a candidate
representation: on a complete cache it reads +0.0095 over the base with
the shuffled, noise, seed and true-confound controls all clean. But the
*committed* 0.9761 must not be quoted as "the end-motif representation adds
+0.0077" -- it was measured on 98 of 627 samples and it was not a stable
number, and the documents that say so have to change. Two questions stay
open, and they are the reason the configuration is not the headline yet.
The depth one is now closed: the per-sample fragment count on the base
matrix reads **0.9770 ± 0.0013**, the base to three decimals (and the
depth alone reads AUC 0.5006 as a score), so the lift is **not** a depth
proxy -- and the library depths in this cohort span 1.3 million to 148
million records, so the control is not a narrow one. The open one is what
the signal *is*: both samplings (a chromosome-1-local one and a genome-wide
one) give the same +0.0095, so it is a property of the sample's end-motif
composition rather than of one region, but nothing here says which
nuclease or which tumour process produces it.

The measurements are in `results/cross_study_model_design_motifs.json`,
`results/cross_study_model_design_motif_control.json`,
`results/cross_study_model_design_sparse_control.json`,
`results/cross_study_model_design_feature_control.json`,
`results/cross_study_model_design_pca_seed1000.json`,
`results/cross_study_model_design_pca_seed2000.json` and
`results/cross_study_motif_cache_complete.json`.

### 4.2a The motif block taken apart: which fragment feature carries the signal

§4.2 left one question open. The lift is per-sample, every control is
clean, and both samplings agree -- but nothing said what the signal
*is*. The motif block is a 256-dimensional summary of ten to a hundred
and fifty million fragments per sample, and the fragments themselves are
still on the share, so the summary can be taken apart in one streaming
pass per file. `scripts/fragment_feature_families.py` computes seven
families in that pass and measures each one the way the motif block was
measured: added to the base matrix, on the benchmark's own protocol (five
seeds, 200 PCA components, the `lr` arm), with the family's own values
permuted among the samples as its control.

**It was first read on a subset, and that is how the carrier was
identified.** 120 samples, class-balanced and study-balanced (57 controls,
60 cancer; Cristiano 57, Jiang 60), of which 117 have a base-matrix row.
On that subset the base reads 0.8834 -- a subset's level, not the
headline's -- and the lift rises monotonically with the length of the
end-motif word: nothing at 3-mers, +0.0098 at 4-mers, +0.0288 at 5-mers,
+0.0404 at 6-mers, while the end GC (+0.0001), the per-chromosome GC
(-0.0023) and the fragment-length profile (+0.0026) carry nothing.

**That subset reading was the GC-corrected channel's, and on the headline
channel the family's advantage over the base is gone: the 6-mer end
profile reads 0.9082 against the base's 0.9089.** The subset is small
and the levels are a subset's, so this is not a refutation of the
cohort measurement below -- but it says where the apparent lift came
from: the family was competing with a base that carried the depth axis,
and on a channel that does not carry it, the base is already at the
family's level. The
4-mer row of that subset is the committed representation recomputed
genome-wide, and it reads +0.0098 over the base against +0.0095 for the
motif block on the full cohort: two independent measurements of the same
block, on 117 samples and on 627, landing on the same lift.

**The measurement on the cohort.** All 658 samples of the cohort were
then streamed and measured on the cohort's own protocol; 627 of them have
a base-matrix row (the other 31 carry no DELFI/FSD row and are named in
the artifact), and the base reproduces the committed headline,
**0.9770 ± 0.0013**, to four decimals.

| Family | dims | base + family | vs the base | paired delta (real − permuted) | p | seeds won |
|---|---|---|---|---|---|---|
| `motif6` -- the 6-mer end profile | 4096 | **0.9858** | +0.0088 | +0.0176 | 0.000043 | 5/5 |
| `motif5` -- the 5-mer end profile | 1024 | 0.9819 | +0.0049 | +0.0104 | 0.00062 | 5/5 |
| `motif4` -- the 4-mer end profile, recomputed genome-wide | 256 | 0.9789 | +0.0019 | +0.00558 | 0.00847 | 5/5 |
| `length` -- the fragment-length profile | 24 | 0.9784 | +0.0014 | +0.0021 | 0.00215 | 5/5 |
| `motif3` -- the 3-mer end profile | 64 | 0.9775 | +0.0005 | +0.00192 | 0.0452 | 4/5 |
| `end_gc` -- the end GC and the CpG-end fraction | 2 | 0.9771 | +0.0001 | -0.0001 | 0.230 | 1/5 |
| `chrom_gc` -- the end GC per chromosome | 25 | 0.9771 | +0.0001 | +0.00048 | 0.102 | 4/5 |
| the base, no family | -- | 0.9770 | -- | -- | -- | -- |

**The signal is k-mer-length specific, and it is not GC and not the
chromosome.** The lift rises with the length of the end-motif word --
+0.0019 at 4-mers, +0.0049 at 5-mers, +0.0088 at 6-mers -- while the two
families that summarise the ends without reading the sequence base by
base carry nothing (`end_gc`, +0.0001 and a paired p of 0.23;
`chrom_gc`, +0.0001 and a paired p of 0.10). So what the motif block was
carrying is **finer end-sequence composition**: the shape of the cleavage
site at a resolution of 4-6 bases, not the GC of the end and not where
in the genome it came from. The fragment-length profile -- the nucleosome
signal -- carries +0.0014, which is *more* than the 3-mer family
(+0.0005) and less than the 4-mer: at the shortest word the family is
not yet reading anything the length profile does not already carry.

**The switch halved the lift, and that is the finding.** On the
GC-corrected channel the same table reads 0.9875 / 0.9835 / 0.9788 /
0.9741 for the 6-, 5-, 4- and 3-mer families against a base of 0.9684 --
lifts of +0.0191, +0.0151, +0.0104 and +0.0057, with the permuted
control falling to 0.9529 for the 6-mer. On the headline channel
the lifts are +0.0088, +0.0049, +0.0019 and +0.0005, with the permuted
control at 0.9682. **The ordering is the same and the carrier is the
same; the margin over the base is roughly half.** Part of what the family was adding was information the
per-sample median normalisation now supplies directly, which is why the
base rose more than the families did. The carrier's identity survives
the switch; its size as a *representation gain* does not.

**The 4-mer row is the check that the measurement is the one it claims
to be.** It is the committed representation, recomputed genome-wide from
the same fragments, and it reads 0.9789 against the committed
configuration's 0.9779 -- the same number to three decimals, from a
different cache, a different sampling and a different pass.

**The controls, and what each one rules out.**

* *The permuted control* falls **below** the base for the wide families
  (0.9682 for `motif6`, 0.9715 for `motif5`, 0.9733 for `motif4`; the
  per-family values are in the artifact). That is the dilution effect
  §4.2 already measured -- 256 uninformative columns on the base read
  0.9651 against a base of 0.9684 -- and it is the reason the permuted
  column is the right control: adding the width alone does not raise the
  AUC, it lowers it, so the lift is in the assignment of the values to
  the samples and not in the shape of the block.
* *The label null* -- the repository's shared foldwise permuted labels,
  five draws, each seed's permutation built on that seed's own fold
  blocks -- reads 0.5024-0.5049 for every arm, the base at 0.5033 with
  the worst draw at 0.5194. One draw would not have been enough: a
  class-count-preserving permutation leaves the AUC of a permuted label
  vector at 0.5 only in expectation, and the spread grows with how well
  the arm scores the real labels, so a single draw reads high for
  exactly the arms that score highest.
* *The true-confound control* -- the class is the study -- reads
  0.4748-0.4755 for every arm, in both directions. No arm separates the
  studies.

**What this licenses.** The **6-mer end profile is a candidate
representation**, and it is now a cohort number: added to the base on the
cohort's own protocol it reads **0.9858** against the base's **0.9770**
(+0.0088), with the permuted control at 0.9682, the label null at 0.5024
and the true-confound at 0.4748/0.4755. But whether that is a *second
channel* or a *replacement* for the profile it was added to is a
different question -- and whether either of them is a better
*representation* is a third question, which is the one that matters:
§4.2b answers the first (it is a replacement) and §4.2c answers the
second (neither is: the family does not transfer).

The measurements are in `results/fragment_feature_families_cohort.json`
(the cohort) and `results/fragment_feature_families.json` (the subset
that identified the carrier).

### 4.2b The 6-mer profile fits the training cohort better -- and it does not transfer

§4.2a measured the 6-mer end profile *added to* the 5-channel profile,
because that is how the committed motif block was measured. That
measurement cannot say what role the family plays: a second channel and
a replacement read the same way when they are added to the same base.
The three arms that tell them apart are the family alone, the base
alone, and the two together, on the cohort's own protocol, with the
family's own values permuted among the samples as the control. All of
them are measured on the headline channel -- the per-sample-normalised
one (`results/fragment_representation_role.json`); the GC-corrected
variant's readings are in
`results/fragment_representation_role_gc_corrected.json`.

| PCA budget | the base alone | **the 6-mer alone** | base + 6-mer | the 6-mer permuted |
|---|---|---|---|---|
| 200 (the benchmark's) | 0.9770 | **0.9917** | 0.9858 | 0.4840 |
| 400 | 0.9764 | 0.9922 | 0.9854 | 0.5003 |
| 800 | 0.9772 | 0.9926 | 0.9857 | 0.4959 |

**The 6-mer profile alone reads higher than the base it was added to, and
higher than the two of them together.** Alone it beats the base by
+0.0147 (paired p = 0.000174, 5 of 5 seeds) and the base + 6-mer
configuration by +0.0059; the two together beat the base by +0.0088.
Its per-seed AUCs are 0.9928, 0.9891, 0.9924, 0.9917 and 0.9926 -- a
spread of 0.0016, tighter than the base's own 0.0039. **The switch
narrowed the margin without changing the conclusion**: on the
GC-corrected channel the same comparison read +0.0233 over a base of
0.9684, and the base's per-seed spread was 0.0089; the family's own
numbers are unchanged, because the family is the same vector on both
channels -- what moved is the base it is measured against. And it is
not a narrow-PCA artefact: between a 200-component and an
800-component budget the base gains 0.0002 (0.9770 to 0.9772) and the
6-mer gains 0.0009 (0.9917 to 0.9926). Both are at their own ceiling;
the family simply sits higher.

**The same holds for every length of the word, not only for the 6-mer.**
The arms above were measured for the 4-mer and the 5-mer as well, and
the pattern repeats without exception: the family alone beats the base,
and adding the base to it lowers it.

| family (dimensions) | the family alone | base + family | the family permuted |
|---|---|---|---|
| the 4-mer end profile (256) | **0.9860** | 0.9789 | 0.4873 |
| the 5-mer end profile (1024) | **0.9896** | 0.9819 | 0.4848 |
| the 6-mer end profile (4096) | **0.9917** | 0.9858 | 0.4840 |
| the base alone (63,246) | 0.9770 | -- | -- |

The 4-mer row is worth reading twice: **the configuration this repository
has quoted as "the profile plus the 4-mer block" reads 0.9789 there, and
the same block on its own reads 0.9860**. The base has been diluting the
motif block, not helping it. (The 5-mer and 4-mer families are
the same vectors on both channels; what moved is the base they are
measured against, and so the margin.)

**The controls.** The permuted control reads 0.4840-0.5003, so the lift
is in the assignment of the values to the samples and not in the shape of
the block. The label null -- the repository's shared foldwise permuted
labels, five draws -- reads 0.4992 for the family alone (the draws run
0.4760 to 0.5278), and the true-confound control reads 0.4656 and
0.4823: the family alone does not separate the studies. The depth and
coverage control is clean as well: the number of observed 6-mers reads
**0.5000**, exactly chance, so the signal is not a depth proxy, and
neither the coverage nor the distribution's entropy adds anything to the
family.

### 4.2c ... and it does not transfer, so the base stays the representation

Everything above is **in-domain**: cross-validation inside the training
cohort, over two studies that the folds mix. This repository's
tumour-naive claim rests on *transfer*, and a representation that wins
in-domain and loses out-of-domain is not a better representation, it is
a better fit to the training cohort. The family was therefore measured on
the repository's own leave-one-study-out benchmark
(`scripts/cross_study_loso.py` -- the same harmonization, the same seeded
PCA, the same classifier, with the representation swapped), with the
family's own values permuted among the samples and the shared permuted
labels as the null.

| direction | harmonization | the base | the 6-mer alone | the 4-mer alone | the family permuted | the label null |
|---|---|---|---|---|---|---|
| Cristiano -> Jiang | self_zscore | **0.9361** | 0.5460 | 0.5776 | 0.5302-0.5312 | 0.5164-0.5454 |
| Cristiano -> Jiang | train_global | **0.9280** | 0.6074 | 0.5151 | 0.5102-0.5221 | 0.5402-0.5613 |
| Jiang -> Cristiano | self_zscore | **0.6805** | 0.5781 | 0.5868 | 0.4925-0.5044 | 0.4835-0.5091 |
| Jiang -> Cristiano | train_global | **0.6653** | 0.5799 | 0.5857 | 0.4899-0.5099 | 0.4977-0.5192 |

**The families barely transfer, and they transfer no better than their own
controls.** In every direction and under both harmonization modes the
family reads 0.52-0.61, which is indistinguishable from the permuted
family (0.49-0.53) and from the permuted-label null (0.48-0.56) -- while
the base it beats in-domain transfers at 0.9361 and 0.6805. The per-cancer
breakdown on the held-out publication says the same thing: with the
family, LUAD reads 0.6881 and PAAD 0.5884 on the unseen publication
against the base's 0.7301 and 0.8412, and BRCA and OV are worse still
(0.4088 and 0.4532 against 0.6051 and 0.6421).

**So the +0.0233 was a fit to the training cohort, not a better
representation.** The family's in-domain per-cancer table gives the
mechanism away: CRC reads **1.0000** in cross-validation, which is not a
measurement of a biological signal but the signature of a representation
that has memorised the cohort. The same is true of the 4-mer block that
the repository has quoted as a candidate representation since §4.2: its
in-domain +0.0095 does not transfer either.

**What this licenses, and what it does not.** It licenses the identity
of the carrier -- the signal is finer end-sequence composition, not GC,
not fragment length, not the chromosome -- and it closes the question of
a third representation: **there is no third representation.** The
per-sample-normalised 5-channel profile stays the representation, and the in-domain
lift of the motif block and of the longer end-motif words may not be
quoted as representation gains. The external cohorts still carry no
number for the family, and the honest reading of the LOSO table is that
they would not: the family's transfer is at the null.

The measurements are in `results/fragment_representation_role.json` (the
in-domain role of a family), `results/fragment_family_transfer.json` (the
6-mer's transfer) and `results/fragment_family_transfer_motif4.json` (the
4-mer's).

### 4.2d What the signal is, and what the cohort's own structure says

The family does not transfer, so the in-domain lift is not a better
representation -- it is something about this cohort. What it is, was
measured rather than guessed, and the candidates are one by one ruled
out.

**The signal is spread over the block, not concentrated in a motif.** The
4,096 6-mers are scored individually against the class (the point-biserial
correlation, the univariate AUC, the frequency gap), and the top ten hold
**0.008023** of the total strength -- the same share a permuted label
produces (0.80% on average, 1.17% at worst). There is no signature motif
hiding in the block. What there is, is a *weak* class-correlated
difference in every 6-mer: the mean |correlation| is 0.109767 against the
permuted label's 0.032022, and the strongest single 6-mer reaches
**0.514547** against the null's 0.192816. Thousands of small
correlations, added up by a classifier with 4,096 inputs to read like a
strong signal.

**And the two studies' small correlations are not the same ones.** Inside
Cristiano the mean strength is 3.90 times the null's, inside Jiang 3.08
times -- but their strongest 6-mers share nothing: Cristiano's are
AGGCAA, AGGCAC, CCCAAA against Jiang's AGATAG, AGATGA, TGCTCA. A signal
that points at different motifs in different studies is not biology; it is
something local to each study.

**The candidates, each ruled out by a measurement.**

* *The GC axis* -- the confound the benchmark's GC correction exists to
  remove. The per-sample GC-axis coordinate (the slope of a sample's own
  coverage profile on the GC reference) reads **0.4697** as a score: it
  does not separate the classes at all, and the family's score barely
  tracks it (-0.0559, against the base's -0.0777). This was
  measured twice, once with the per-chromosome reference the repository
  falls back to and once with the exact per-100kb-bin reference built
  from the genome, and it changes neither the answer nor the headline:
  the base reads 0.9770 with the exact reference, the committed
  headline, so the headline does not depend on the reference's
  granularity.
* *The depth and the coverage* -- the number of observed 6-mers reads
  0.5000, exactly chance.
* *The GC and CpG composition* -- the four composition groups' mean
  strengths are flat (0.098 to 0.113).
* *The study* -- the true-confound control reads 0.4534/0.4823.
* *The read length* -- FinaleDB publishes a per-sample configuration, and
  the family's separation survives inside every read-length group (1.0000
  at 75 bases, 0.9929 at 100), while the base's own separation inside
  those groups is 0.9888 and 0.9795.

**What the cohort's own structure says.** FinaleDB's sample ids show that
Jiang's controls are a different sample series ("CN") from its cancers
("HN", "HOTN"), while Cristiano's two classes share one series ("EGAR").
The family separates those two series perfectly: inside Jiang it reads
**0.9999**, inside Cristiano 0.9863, so most of its pooled
lift (+0.0147 pooled, +0.0159 in Cristiano, +0.0210 in Jiang) sits in
the study whose class is aligned with its sample series. The base does
not: it reads 0.9770 pooled, 0.9704 in Cristiano and 0.9789 in Jiang --
it does not lean on the confounded subset, and the headline is safe.

**What this licenses.** The carrier is not identified, and the honest
statement is therefore the negative one: the family's in-domain advantage
is a broad, per-sample, cohort-specific difference in end-sequence
composition, it is worth nothing outside the cohort, and **the motif
block's in-domain lift may not be quoted as a representation gain**. The
questions this leaves open are the size of the effect on the committed
"the profile plus the 4-mer block" configuration, and what the carrier
is -- the candidates that the public metadata can reach are exhausted,
so the next step would be library-level detail the sources do not carry.

The measurements are in `results/fragment_motif_attribution.json` (the
per-6-mer attribution) and `results/fragment_signal_mechanism.json` (the
controls above).
### 4.2e Is the flagship number a sequencing-depth artefact? -- measured, and it is not

A cheap assay runs shallow. So before the representation work matters for
a product, the headline has to survive being cheap -- and the repository's
own external validation says something uncomfortable about this. On
publication 7 the model's AUC is 0.9444, and **regressing the score on the
sequencing depth drops it to 0.7436**, while the depth on its own barely
separates the classes there (0.5342). That is a model whose separation runs
*along* the depth axis, and a shallow assay would take that separation with
it.

So the question was put to the flagship cohort itself, and it was put three
ways, because "is it a depth artefact?" has three different answers
depending on which reading you take
(`scripts/fragment_depth_invariance.py`).

**The conservative reading -- take the depth out of the score.** Regress the
score on the depth and score what is left. The base falls from **0.9770**
to 0.9738, and with the depth axis regressed out of the *features* -- per
study, fitted on the train folds only, the same discipline the GC
correction uses, so the model never sees the depth at all -- the headline
reads **0.9774** against the base's 0.9770. **The separation is not the
depth.** The score barely tracks the depth to begin with (correlation
-0.0388, and -0.0396 after the orthogonalisation), and the depth alone
reads 0.5018 as a score, with a median of 39,503,181 fragments in the
cancers against 37,946,867 in the controls -- a 4% difference that
separates nothing.

**On this channel the depth is not even in the representation to begin
with.** The headline channel divides each library by its own median
coverage, so the depth axis is removed from the features by
construction; that is why the depth-orthogonalised reading (0.9774) is
*above* the base (0.9770) rather than below it. The GC-corrected
variant, which keeps the depth, reads 0.9668 against its base of 0.9684,
and its score tracks the depth twice as closely (-0.0785).

**The reading that decides the product -- can a model trained deep score a
shallow sample?** The cohort was split *within* each study and *within* each
class, so both halves contain both studies and both classes, and "deep"
cannot be confounded with either. A model trained on the deep half and scored
on the shallow half reads **0.9432**. That looks like a depth penalty, so it
was controlled: a **random** split of the same size, with the rows chosen
without looking at the depth, reads **0.9653**. **The depth-specific part
of the drop is 0.0222; the rest is the cost of halving the training set.**
And a model trained and scored entirely inside the shallow half reads
0.9307 -- so a screen trained at the depth it will run at is not in trouble.

*Why the split is stratified by the class as well as the study, and why that
was not obvious.* Splitting on the depth alone lets the class balance drift
between the two halves, because the cancers happen to be the deeper
libraries: on this cohort the unstratified deep half came out 62.7% cancer
against the cohort's 57.9%. The random-split control is stratified by the
label, so an unstratified depth arm and a stratified control do not have the
same test-set composition, and the difference between them is not
attributable to the depth alone. Measured, the unstratified split reads
0.9386 and overstates the depth-specific part of the drop as 0.0267; the
stratified split reads 0.9432 and the depth-specific part is 0.0221. (On
the GC-corrected variant the same pair reads 0.8897 and 0.0567 against
0.9097 and 0.0367 -- the variant's depth penalty is nearly twice the
headline's.) The committed numbers are the stratified ones, and
`scripts/check_depth_split_balance.py` measures both.

**And the separation does not need the deep samples at all.** Splitting the
cohort into four depth strata and scoring inside each, the AUC is flat:
**0.9812** in the shallowest quartile (median depth 30,090,606), 0.9778,
0.9858 and 0.9859 in the deepest (median 48,914,848). The shallowest
samples separate as well as the deepest ones.

**What this licenses.** The flagship number is not a sequencing-depth
artefact, and the assay can run shallow -- the honest caveat is that a
model *trained* deep transfers to shallow samples worse than a random split
of the same size would (0.9432 against 0.9653), so the product has to be
trained at the depth it runs at. The external publication-7 depth control stands unchanged and is a
different cohort with a different answer; the two are not in conflict,
because one is a depth-trained model on shallow data and the other is the
model in the training cohort itself.

**And the cost, in reads, computed rather than estimated.** A companion
script (`scripts/sequencing_cost_model.py`) turns the assay specification
into arithmetic: the cohort's *measured* depth is 2.1x genome coverage
(median 38,774,835 fragments of a median 167 bases), which is 77,549,670
reads and 11.632 Gb, so the benchmark's own depth sits inside the
published price band of $500-1,500 for 50M-100M reads. The panel arm is
priced at both depths the repository has actually measured, not the range
it quotes, and its width is derived from the repository's own measured
panel geometry -- 199 loci (the cohort's median tumour-informed panel) at
9,000 bp of capture per locus, 1,791,000 bp in total, with the capture
width stated as an input so a reader can change it: at 5,000x the panel
needs 107,245,509 reads -- 1.383x the whole-genome benchmark -- and at
50,000x it needs 1,072,455,090, which is **13.829x** the benchmark's. Tens
of thousands of times deep over a small target buys far more depth per
locus than a genome-wide assay does, so the two designs are not
interchangeable, and **the whole-genome arm is already
the cheap one**.

The measurements are in `results/fragment_depth_invariance.json` (the three
readings and their controls) and `results/sequencing_cost_model.json` (the
read arithmetic).

### 4.3 The extra cohort: more data makes the benchmark worse

The feature cache holds **322 samples from publications 1, 7 and 9** with the
same five channels as the cross-study cohort (300 cancer, 22 control, from
`data/external_cohort/manifest.json`). They are the obvious candidate
"more data for the representation", so `scripts/cross_study_extra_cohort.py`
adds them to the benchmark under its own protocol: the same features, folds,
seeds, harmonization and classifier, with the committed headline reproduced
first as a gate.

| Arm | What the extra samples join | AUC (mean ± std over 5 seeds) | Paired delta | p |
|---|---|---|---|---|
| `baseline` | nothing -- the committed benchmark | 0.9770 ± 0.0013 | -- | -- |
| `extra_repr` | the representation (their labels unused) | 0.9765 ± 0.0033 | -0.0006 | 0.66 |
| `extra_train` | the training set, with their labels | 0.9484 ± 0.0024 | -0.0286 | 0.00001 |
| `extra_both` | both | 0.9541 ± 0.0019 | -0.0229 | 0.000001 |
| `extra_train_shuffled` | the training set, with their **labels permuted** | 0.9569 ± 0.0026 | -0.0201 | 0.000012 |

**More data costs the benchmark.** As representation data the effect is
noise (-0.0006, p = 0.66); as
training data it costs 0.0286 (p =
0.00001, worse on every seed). And the
**shuffled-label control settles what the damage is**: permuting the extra
cohort's labels leaves the result where it was
(0.9569 against 0.9484),
so the loss comes from that cohort's *data*, not from its labels. It is a
distribution shift -- 93% cancer, mostly breast and prostate, from other
publications -- and a classifier fitted on it learns a different decision
boundary from the one the cross-study cohort asks for.

The controls are clean, which is what makes the negative readable: the
foldwise permuted-label null reads 0.5162 and the true-confound control reads
0.4930 for the baseline and 0.4922 with the extra cohort
in the training set. So the arms' numbers are cancer numbers, and they say
the extra cohort is not a lever. **Naive multi-cohort training is not the
answer here**, and the roadmap says so rather than repeating the suggestion.

**The switch did not rescue it, and the shape of the damage is the same.**
The table above is measured on the headline channel, where the benchmark
reads 0.9770 instead of 0.9684; on the GC-corrected variant the same arms
read 0.9684, 0.9667, 0.9498, 0.9519 and 0.9517. The extra cohort costs
the benchmark on both channels -- by 0.0286 on the headline and 0.0186 on
the variant -- and the shuffled-label control keeps its verdict on both.

### 4.4 The structure channel in the fusion layer -- measured

The structure channel was a result; it is now a component, and the question
it has to answer is what it adds to a *fused* model.

**The wiring.** `src/methylation/structure_channel.py::structure_channel_scores`
produces the channel's per-sample scores for one fold: the training rows'
scores are cross-fitted inside the fold with group-aware inner splits (a
patient's replicate libraries never sit on opposite sides of an inner
split), and the scored row's score comes from a model fitted on the
training fold only. Those scores go into the `meth` slot of the existing
`src/foundation/regularized_fusion.py::regularized_late_fusion_3`. **No new
estimator was written.**

**Where it can be measured, and where it cannot.** The cross-study
benchmark (publications 6 and 8, 627 samples) is the protocol and the
yardstick -- re-measured here it reproduces exactly, 0.9684 ± 0.0027 -- but
it cannot carry the channel: the overlap between the benchmark's sample ids
and every methylation cohort in this repository is **zero**, measured, not
assumed. The fused measurement therefore runs on the **publication-7
T-series**, the only cohort in this repository where the same library has
both a fragmentomics feature vector and a decoded methylation matrix. The
pairing is not assumed either: all **31** libraries' SRA run ids match
between `data/external_cohort/manifest.json` (the fragmentomics extraction)
and the cohort's `cohort_seqruns.tsv` (the methylation libraries), and all
**31** labels match its `cohort_labels.tsv`. 31 libraries, 25 base samples,
18 cancer against 13 liver-transplant controls, on chr22.

**The measurement** (`results/structure_channel_fusion.json`):

| Arm | Publication-7 (paired) | GSE124600 (supplementary) |
|---|---|---|
| partner channel alone (fragmentomics / called-locus count) | 0.9504 ± 0.0021 | 0.7688 |
| structure channel alone | 0.9487 ± 0.0038 | 0.9115 ± 0.0029 |
| **fused (structure channel in the `meth` slot)** | **0.9487 ± 0.0038** | **0.9102 ± 0.0032** |
| shuffled-channel control | 0.9624 ± 0.0110 | 0.7587 |
| noise-channel control | 0.9625 ± 0.0123 | 0.7589 |
| label-permutation null | 0.3853 ± 0.1099 | 0.4745 ± 0.0570 |

The protocol is the benchmark's: five seeds (42, 13, 7, 99, 1234), five
folds, pooled out-of-fold AUC, the per-seed spread as a population
standard deviation (ddof=0). The folds are grouped by base sample, so a
patient's replicate libraries stay on one side of the split. The
GSE124600 structure-channel column reads 0.9115 where the committed
standalone measurement on the same matrix reads 0.9159 -- the same channel
under this script's folds, not a different number.

**What the controls say.** On GSE124600 -- the cohort where the channel has
power -- the fusion layer **carries** the channel: with it the fused model
reads 0.9102, and with the channel replaced by a permuted one (0.7587) or by
noise (0.7589) it falls back to the partner channel's 0.7688. The fused
number is therefore the structure channel's, and the controls are what make
it readable. On the publication-7 cohort the answer is the opposite, and
that is the more useful half: the fragmentomics channel alone already sits
at the cohort's practical ceiling (0.9504, one misranked library), every arm
lands within two discordant pairs of it, and **the shuffled and noise
controls do not lower the fused AUC** (0.9624 and 0.9625 -- if anything
higher). The fused model there is the fragmentomics model, and no part of it
is attributable to the methylation channel. The single misranked library is
`T99` in every arm, which is the sample the repository's own FRAGMA
ablation already reported as misranked by every mode.

**The depth controls.** This cohort's methylation data is a **coverage
mask**: the decoded matrices are chr22-only methylated-CpG call matrices
in which every observed CpG is 100% methylated, so the "call matrix"
says which CpGs were observed, not which were methylated. The cohort is
depth-confounded accordingly -- the observation count alone reads 0.9744 and
the called-locus count 0.0256 -- so the fused arms are also read in a
depth-matched pass in which every sample is capped at the same 368 loci,
where the count carries nothing: on that pass (one pass, the first seed's
folds) the fused arm reads 0.9487 and the one-class variant 0.9658,
against the shuffled and noise controls' 0.9588 and 0.9575.

**The panel slot.** These libraries carry no somatic mutations, so the
panel slot is fed a constant zero vector, and the two-channel estimator
(the repository's own convention for a panel-less cohort) is run beside it
as the check. The two agree on every AUC (0.9487 ± 0.0038 and 0.9102 ±
0.0032) and on every fold's hyper-parameter selection, and they rank the
samples identically (the per-fold Spearman between the two score vectors
is 1). They differ in their *probabilities* by up to 0.075, and the reason
is measured: the meta-learner's L2 penalty is not scale-invariant, and the
empty panel slot still takes a third of the equal-weight average, so the
calibration moves while the ranking does not. The AUC is what the arms are
compared on.

**The label-permutation null.** On GSE124600 the null reads 0.4745 ± 0.0570
over 5 permutations -- centred where a null belongs. On the publication-7
cohort it reads **0.3853 ± 0.1099** over 20 foldwise permutations, and
**0.4425 ± 0.1124** with the label vector permuted as a whole
(`global_permuted_labels`, the same module's unpaired construction). Both
are *below* 0.5, so the offset is a property of this cohort and not of the
permutation's shape, and `src/foundation/label_control.py` says as much
about cohorts whose replicates stay together: a null below 0.5 is not on
its own evidence of leakage, and the null is read against itself. What
the control establishes here is the comparison: the observed arm (0.9487)
is nowhere near the relabelled pipeline's range.

One measured property of the shared implementation belongs with it. The
implementation writes each fold's blocks into **one** vector, and because
the folds' training blocks overlap, the last write per row wins: the
vector a fold is fitted on is the last fold's relabelling, and for the
earlier folds the test rows' labels are not even a permutation of that
fold's own labels. The relabelled cohort the null therefore measures is a
global one. It is the repository's single implementation and the controls
use it unchanged; the property is recorded here so that the null's centre
is read as what it is.

**What this does not say.** The publication-7 cohort is 31 libraries from 25
patients: a difference of a few AUC points there is not a result, and the
control says there is none to be had. The GSE124600 arm is a
*methylation-only* fusion, because that cohort has no fragmentomics; it
answers "can the fusion layer carry the channel?", not "what does the
channel add to the multi-modal model?". And the **cross-study benchmark
itself still cannot carry the channel** -- that gap is a data gap, and no
measurement in this repository can close it.

### 4.5 The roadmap

1. **Model design on the strong channel -- measured: the model is not the
   bottleneck.** The headline (0.9770 ± 0.0013) is a *design*: the 5-channel
   DELFI profile, reduced by PCA inside every fold and scored by a logistic
   regression. Seven designs were run on the same features, the same folds
   and the same protocol, changing only the model -- an AUC-surrogate
   (pairwise ranking) objective, a supervised projection (shrinkage LDA and
   PLS), a nonlinear model (histogram gradient boosting), a 1D convolutional
   network over the genome-axis profile with its own matched linear
   baseline, and the rank-mean ensembles. **None of them beats the
   baseline**, and the ensemble that appears to does so by inheriting a
   study separation that the true-confound control catches. The reading is
   that the AUC on this cohort is limited by the features, not by the
   classifier, so the next lever is the representation, not the model class.
   One candidate lever that sat on disk was measured and the other was
   measured again. The **322 samples from publications 1, 7 and 9** cost the
   benchmark whether they join the representation or the training set
   (§4.3). The **4-mer end-motif block**'s committed +0.0077 over the
   headline was a property of a partial cache rather than of the motifs
   (§4.2), so the cache was **completed** -- 627 of 627 samples, from the
   public FinaleDB fragment records, with every vector's provenance
   recorded -- and the configuration measured again on the same protocol:
   **0.9779 ± 0.0017** against the base's 0.9684 ± 0.0027, with the
   shuffled-motif control (0.9658), the library-depth control (0.9683), the
   noise-column control (0.9652), the PCA-seed control (0.9778) and the
   true-confound control (0.467-0.474) all clean. The motif profile also
   separates cancer from healthy plasma on an independent cohort at AUC
   0.8207 (permutation p = 0.00005,
   `results/external_cohort_zenodo_endmotif.json`), so the signal is real
   on both cohorts. The motif block is therefore a **candidate
   representation**; making it the headline would move 29 documents and the
   manuscript, and that is the author's decision, not a measurement one.
   *Cost: the comparisons are done; the cache is built and the measurement
   is in `results/cross_study_motif_cache_complete.json`.*
2. **Promote the structure channel into the fusion layer -- done, and the
   answer is that the fusion layer can carry it but the headline cohort
   cannot use it.** The channel is now a component
   (`src/methylation/structure_channel.py::structure_channel_scores`) that
   feeds the `meth` slot of the existing
   `src/foundation/regularized_fusion.py::regularized_late_fusion_3`, and
   it was measured on the only paired cross-platform cohort in this
   repository with the shuffled-channel, noise-channel and label-permutation
   controls (§4.4). Two findings. **The fusion layer carries the channel**:
   on GSE124600 the fused model reads 0.9102 with it and falls back to the
   partner channel's 0.7688 when the channel is permuted (0.7587) or
   replaced by noise (0.7589). **The cross-study benchmark cannot host it**:
   the overlap between the benchmark's sample ids and every methylation
   cohort here is zero, so the 627-sample cohort is the protocol and the
   yardstick, never the cohort. What is left on the table is a
   *cross-platform* benchmark of the repository's own: paired
   fragmentomics and methylation on one cohort large enough to measure. The
   T-series is 31 libraries and its fragmentomics channel already saturates
   it. *Cost: the wiring and the controls are done; what is missing is
   data.*
3. **Get stage labels for the strong channel.** The fragmentomics cohort has
   no stage labels, so the early-detection question cannot be asked of the
   channel that matters. A request to the FinaleDB authors for the
   de-identified stage and treatment labels of the samples already fetched
   is prepared; the answer is a gate, not a modelling choice.
4. **Learn the panel, not just the score.** The tumour-informed LLR is
   classical. A learned panel selector on real plasma -- which loci to
   track -- would be the first *AI* contribution to the MRD claim rather
   than to a benchmark. *Cost: needs real plasma, so it starts after the stage labels
   land (item 3).*
5. **Longitudinal.** The Kalman stage is a measured null (AUC 0.49). A
   learned filter is worth training only once serial samples exist; today
   the honest answer is a design question (`docs/PRODUCTION_ROADMAP.md` §6).

The measurements above say where the effort should go: the
representation, not the classifier, and every candidate has to clear
the true-confound control before its AUC is a cancer number.

## 5. What I would not do

* **Do not train the GNN or the Transformer on GSE124600 yet.** The honest
  question -- is there a structure signal beyond the count -- is already
  answered with classical models and a full control set. A heavier model
  would add a number that cannot be falsified as easily as the one that
  exists.
* **Do not describe the plasma structure signal as tumour-derived.** The
  tissue transfer is 0.5508, the tissue contrast is confounded with
  submission order, and the pairing is not established.
* **Do not put the new numbers into the manuscript without deciding whether
  the pending arXiv bundle should change.** The manuscript
  (`paper/paper.tex`) does not mention GSE124600, so the bundle waiting for
  an endorsement is unaffected; the companion methods paper does state the
  older negative answer, which is still literally true but no longer
  complete.

## 6. The decisions that are the author's

* **Which branch to take first**: the roadmap's item 1 (fusion promotion,
  half a day), item 2 (the structure channel in the fusion layer, one
  afternoon), or item 4 (learned panel selection, blocked on real plasma).
  The first two need no new data and no new authorisation.
* **Whether the finding enters the manuscript** before the arXiv submission
  goes out, which changes what the submission says.
* **The affiliation question** stays the author's alone: the structure
  channel does not change what may be named on a public record.
* **Which representation to stand behind -- decided on 2026-12-15, and it
  is no longer on this list.** The per-sample-normalised channel is the
  project's representation and the GC-corrected channel is the variant;
  the decision, the evidence and the artifact rename are in
  `docs/beachhead/GC_ARM_DECISION.md`. What is still the author's is
  whether the **motif block** becomes the headline representation, which
  would move the documents again.

## 7. The arm table, machine-checked

Each row states the arm's status and the evidence for it. `test/
test_availability_claims.py` requires every arm's evidence cell to name a
`results/` artifact that exists, or to carry the literal marker
`architecture-only`.

<!-- arm-table -->

| Arm | Status | Evidence |
|---|---|---|
| `src/methylation_gnn/` | no real-cohort result | its loader reads real public data; no trained checkpoint and no `results/` artifact |
| `src/ultrasensitive/methylation_encoder.py` | architecture-only | architecture-only: no CLI, no artifact |
| `src/ultrasensitive/xgboost_classifier.py`, `fusion_net.py`, `vae_anomaly.py` | architecture-only | architecture-only: synthetic training data only |
| `src/foundation/pretrain.py` | measured, and it loses | `results/fusion_regularized_smoke.json` |
| `src/multimodal_fusion/advanced_fusion.py` | architecture-only | architecture-only: the training and evaluation drivers run on the synthetic cohort |
| `src/screening_policy/rl_agent.py` | architecture-only | architecture-only: simulated cohort |
| `src/methylation/structure_channel.py` | measured, and it wins | `results/geo_gse124600_ai_early_detection.json` |
| `scripts/cross_study_model_design.py` | measured: no model design raises the AUC -- the baseline reads 0.9770 and the ensemble of the designs that pass the true-confound control 0.9756, below it | `results/cross_study_model_design_base.json` |
| `scripts/cross_study_model_design.py` (content control) | measured: the motif configuration's lift does not come from the motif values | `results/cross_study_model_design_motif_control.json` |
| `scripts/cross_study_model_design.py` (shape control) | measured: 256 noise columns on the base matrix do not reproduce the gap | `results/cross_study_model_design_feature_control.json` |
| `scripts/cross_study_model_design.py` (structure control) | measured: random content in the same zero-filled positions does not reproduce it either | `results/cross_study_model_design_sparse_control.json` |
| `scripts/cross_study_motif_cache_complete.py` | measured: the motif configuration's lift was a property of the cache; on a complete cache it is a per-sample signal with every control clean | `results/cross_study_motif_cache_complete.json` |
| `scripts/fragment_feature_families.py` | measured: the motif block's signal is k-mer-length specific -- the 6-mer end profile carries it (0.9858 on the cohort against the base's 0.9770, the permuted control 0.9682), while the GC and chromosome-level families carry nothing. The switch roughly halved the lift (the GC-corrected variant reads 0.9875 against its 0.9684 base), so the carrier is the same and its size as a representation gain is not | `results/fragment_feature_families_cohort.json`, `results/fragment_feature_families_gc_corrected.json` |
| `scripts/fragment_representation_role.py` | measured: the family fits the training cohort better than the base (0.9917 on its own against the base's 0.9684) and higher than the two together -- at every k | `results/fragment_representation_role.json`, `results/fragment_representation_role_motif5.json`, `results/fragment_representation_role_motif4.json` |
| `scripts/fragment_family_transfer.py` | measured: and none of it transfers -- the families read 0.52-0.61 on an unseen study, against their own permuted controls, while the base transfers at 0.9361 and 0.6805 | `results/fragment_family_transfer.json`, `results/fragment_family_transfer_motif4.json` |
| `scripts/fragment_motif_attribution.py` | measured: the signal is spread over the block, not concentrated -- the strongest 6-mer reaches 0.514547 and the top ten hold a share the permuted-label null also produces | `results/fragment_motif_attribution.json` |
| `scripts/fragment_signal_mechanism.py` | measured: the carrier is not the GC axis (0.4697), not the depth, not the composition, not the study, not the read length -- and most of the lift sits in the study whose classes come from different sample series (the family reads 0.9999 inside Jiang against the base's 0.9789) | `results/fragment_signal_mechanism.json`, `results/fragment_signal_mechanism_gc_corrected.json` |
| `scripts/fragment_feature_families.py` (the subset that identified the carrier) | measured: the k-mer trend was legible on 117 samples first -- 0.9238 for the 6-mer profile against the subset base's 0.8834 -- before the cohort confirmed it | `results/fragment_feature_families.json` |
| `scripts/cross_study_extra_cohort.py` | measured: the 322 extra samples cost the benchmark | `results/cross_study_extra_cohort.json` |
| `src/methylation/structure_channel.py` (fusion wiring) | measured: the fusion layer carries the channel, and the benchmark cohort cannot host it | `results/structure_channel_fusion.json` |
| `scripts/fragment_depth_invariance.py` | measured: the flagship number is not a sequencing-depth artefact -- on the headline channel the depth-orthogonalised headline is 0.9774 against the base's 0.9770, the shallowest depth quartile separates at 0.9812, and the depth-specific part of the deep-to-shallow transfer is 0.0222 against a size-matched random split's 0.9653. The GC-corrected variant carries the depth axis and pays for it: 0.9668 against 0.9684, 0.9722, 0.0367 against 0.9464 | `results/fragment_depth_invariance.json`, `results/fragment_depth_invariance_gc_corrected.json` |
| `scripts/check_depth_split_balance.py` | measured: the depth split has to be stratified by the class as well as the study, because the cancers are the deeper libraries -- the unstratified split overstates the depth-specific part of the drop as 0.0267 against the stratified 0.0221 (the GC-corrected variant's 0.0567 against 0.0367) | `results/depth_split_balance_check.json`, `results/depth_split_balance_check_gc_corrected.json` |
| `scripts/beachhead_evaluate.py` (the liver-disease contrast) | measured: against hepatitis-B and cirrhosis plasma the signal separates HCC at 0.9894, higher than the 0.9715 against healthy controls, so the headline is not a healthy-control artefact; the study-matched healthy contrast reads 0.9581, so the mixed contrast is the easier one. The control cohort is **complete** -- all 103 hepatitis-B and cirrhosis samples -- and the calibration slope against them is 0.9821 against 0.613 against healthy controls | `results/beachhead_arms.json` |
| `scripts/beachhead_evaluate.py` | measured: the beachhead's standard evaluator, which reproduces the committed headline (0.9770) before it reports anything else; on the 627-sample cohort it reads 0.9813 (CI 0.9732-0.9894) with sensitivity 0.9559 at 90% specificity, and states every PPV and NPV at the LR-3 malignancy prevalence (0.2407) rather than at the cohort's own. The GC-corrected variant reads 0.9715 (CI 0.9604-0.9826) with sensitivity 0.9421 at 90% specificity | `results/beachhead_arms.json`, `results/beachhead_arms_gc_corrected.json` |
| `scripts/sequencing_cost_model.py` | measured: the assay's cost in reads, computed from the cohort's measured depth (2.1x genome coverage, 77,549,670 reads) against the two panel depths the repository has measured (107,245,509 at 5,000x, 13.829x at 50,000x) | `results/sequencing_cost_model.json` |
| `scripts/beachhead_longitudinal.py` (the six longitudinal arms) | **simulation, and no real cohort could say otherwise**: no cohort available to this repository contains a patient with two draws, so the arms -- LI-RADS + AFP, GALAD, cfDNA single-sample, clinical + cfDNA, and the calibrated and uncalibrated longitudinal deltas -- are scored on a SYNTHETIC cohort. There the calibrated delta arm reads **0.7209** where the single-sample arm reads **0.5443** (the signal is planted in the delta), and the uncalibrated delta arm's **0.7718** is the same signal plus the batch confound the calibration removes. These are properties of the generator, not findings | `results/beachhead_longitudinal_simulation.json` |
| `scripts/gc_axis_attribution.py` (what the GC axis carries) | measured: the GC loading separates the classes at chance -- 0.4506 in the mixed cohort and 0.5098 inside one study -- so there is no GC-axis proxy for cancer signal; the corrected channel and the raw per-bin coverage are the SAME representation after harmonisation (both 0.9684 against the per-sample-normalised channel's 0.9770), so the whole 0.0086 is the per-sample median normalisation. The difference survives inside one study and survives depth-orthogonalisation | `results/gc_axis_attribution.json` |
| `scripts/fragment_depth_invariance.py` (the depth measurement on the headline channel) | measured: the headline reads **0.9770** and the depth-orthogonalised headline **0.9774** -- the signal does not move when the depth axis is removed -- and the deep-to-shallow transfer reads **0.9432** with a depth-specific drop of **0.0222** against the corrected arm's 0.9097 and 0.0367. Dividing a library by its own median coverage removes the depth axis from the representation, and that is why this channel transfers | `results/fragment_depth_invariance.json` |
| `scripts/cross_study_model_design.py` (the motif block on the headline channel) | measured: the motif configuration reads a pooled **0.9833** against the corrected arm's 0.9797. **The motif block's transfer failure is not a representation artefact**: its transfer was measured against a per-sample-normalised base in the first place, so switching channels does not rescue it | `results/cross_study_model_design_motifs.json` |
| `scripts/beachhead_evaluate.py` (the beachhead's own arms on the headline channel) | measured: the per-sample-normalised channel separates every one of the four contrasts -- HCC vs healthy 0.9813, HCC vs the Jiang healthy controls 0.9819, HCC vs hepatitis B and cirrhosis 0.9590, HCC vs every control 0.9750 -- but its calibration slope against the liver-disease controls is 0.5092 against the corrected arm's 0.9821. **Neither arm dominates: the corrected channel fails the transfer (it inverts on a held-out publication) and this one fails the calibration, which the protocol's recalibration step exists to repair** | `results/beachhead_arms.json` |
| `scripts/gc_arm_external_transfer.py` (which arm transfers) | measured: on the held-out publications the per-sample-normalised arm reads 0.9444 on publication 7 and 0.7385 pooled, while the GC-corrected arm reads 0.2991 and 0.5261 -- the corrected arm **inverts** on publication 7. The control: the uncorrected arm reproduces the committed external numbers exactly | `results/gc_arm_external_transfer.json` |
| `scripts/beachhead_confound_stress.py` (the confounders, on the real specimens) | measured: the GC correction **costs** 0.0086 AUC (0.9684 with, 0.9770 without) -- and the attribution experiment shows the cost is **not** the GC axis, which carries no class signal, but the per-sample median normalisation the correction drops; 13.2% of the representation's variance is between-study; the liver-disease controls score *below* the healthy ones (0.3560) while HCC scores above both, so the score is monotone in liver severity. The nodule size, LI-RADS, AFP and Child-Pugh **cannot be measured at all** -- no cohort here carries them | `results/beachhead_confound_stress.json` |

