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
| **Stage.** Does any signal separate early from late disease? | **Weakly answered**: Spearman(stage, structure) 0.2414 (p = 0.0038) against the count's 0.0961 (p = 0.26); early-vs-late 0.6172 (CI95 0.5160-0.7223) with no multiple-testing correction, on 95 and 47 samples | a stage-labelled **fragmentomics** cohort (§4.4, item 3), and a power calculation before any more arms |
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

| Design | AUC (mean ± std over 5 seeds) |
|---|---|
| `lr` -- the baseline: logistic regression on fold-internal PCA-200 | **0.9684 ± 0.0027** |
| `lda` -- a supervised projection (shrinkage LDA) | 0.9664 ± 0.0025 |
| `pls` -- a supervised projection (PLS, 20 components) | 0.9637 ± 0.0024 |
| `lr_5mb_flat` -- logistic regression on the 5 Mb profile alone | 0.9522 ± 0.0028 |
| `ranking` -- the objective: a pairwise AUC-surrogate loss instead of the log-loss | 0.9495 ± 0.0028 |
| `gbm` -- a nonlinear model (histogram gradient boosting) | 0.9460 ± 0.0063 |
| `cnn_5mb` -- a 1D convolutional network over the genome-axis profile | 0.9289 ± 0.0133 |
| **`blend_clean` -- the rank-mean of the arms that pass the true-confound control** | **0.9683 ± 0.0016** |

**No design raises the AUC.** The convolutional network loses to the linear
model on the very same profile (0.9289 ± 0.0133 against 0.9522 ± 0.0028), the AUC-surrogate
objective loses to the log-loss (0.9495 ± 0.0028), the nonlinear model loses to the
linear one (0.9460 ± 0.0063), and a supervised projection does not beat it either
(0.9664 ± 0.0025 for shrinkage LDA, 0.9637 ± 0.0024 for PLS).

**One arm looks like a win, and is not.** The rank-mean ensemble of every
arm reaches 0.9748 ± 0.0011 -- +0.0063 over the baseline, positive on 5
of 5 seeds, paired p = 0.006453 -- and that is the number a report
would quote. It fails the **true-confound control**: with cancer = Jiang and
healthy = Cristiano the ensemble reads 0.6169 where the baseline
reads 0.4747, because the gradient-boosting arm inside it separates the
two studies (0.9724). Drop that arm and the ensemble has no lift at
all: 0.9683 ± 0.0016, delta -0.0001, p = 0.925741, 3 of
5 seeds -- and it passes the control (0.4866).

That is the result worth having. **On this cohort the AUC is limited by the
features, not by the classifier**, and the one apparent gain a model-design
change produces is a study effect that the repository's own control catches.
Three things follow:

- **The lever is the representation, not the model class.** Two candidate
   representations were measured rather than proposed, and neither is the
   lever. The **322 samples from publications 1, 7 and 9** already in the
   feature cache were tried as extra representation data and as extra
   training data: both cost the benchmark (§4.3). The **4-mer end-motif
   block**'s +0.0077 over the headline is a property of the partial motif
   cache rather than of the motifs (§4.2), so it is not a lever until that
   cache is complete. A convolutional network over a 631-bin profile with 500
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


### 4.2 The motif configuration -- and why its lift is not what the documents say

The repository holds a second tumour-naive benchmark: the GC-corrected
5-channel profile **plus** the 256-dimensional 4-mer end-motif block, at
**0.9761 ± 0.0030** against the headline's 0.9684 ± 0.0027. It reads as "the end-motif
representation adds +0.0077", and that is how the documents describe it.
Re-measured on the same protocol, the per-seed AUCs reproduce the committed
artifact exactly, and the gap over the headline is consistent: **+0.0077**,
positive on 5 of 5 seeds (paired t = 10.77, p = 0.00042).

Four controls bound what that gap is and is not.

* **Shuffled motifs.** The motif vectors were permuted among the samples
  that have one -- the availability pattern survives, the content does not.
  The AUC stays where it was: **0.9760 ± 0.0034** (pooled 0.9795) against the
  real block's 0.9761 ± 0.0030 (0.9797). Which sample carries which vector does
  not matter, so the lift is not a per-sample end-motif signal.
* **Random content in the same positions.** 256 columns, zero for exactly the
  same 529 samples and random for the same 98, on the base matrix: **0.9664 ± 0.0034**
  (pooled 0.9704) -- no lift at all, and below the base. So the zero-fill
  *structure* does not carry it either.
* **256 dense noise columns** on the base matrix: **0.9651 ± 0.0021** (pooled
  0.9697). More columns alone do not move the benchmark.
* **The PCA solver's seed** is not the mechanism: the base configuration moves
  only between 0.9685 ± 0.0017 and 0.9678 ± 0.0010 across three solver seeds, against the
  0.0077 the two configurations differ by.

Two further measurements say it is neither a label proxy nor a memorisation
signature: the availability bit alone reads AUC
0.522
as a cancer score, and the out-of-fold AUC inside the 98 samples that carry a
vector (0.9746) is
*lower* than inside the other 529
(0.9811).

So the lift needs the **real 4-mer profiles**, but not their assignment, and
it is not the zero-fill pattern, not the column count and not the solver.
**The mechanism is not identified.** Two consequences follow. The repository
must not describe the motif block as a representation that adds signal, and
the 0.9761 figure must not become the headline on the strength of a
representation argument -- it would move 29 documents and the manuscript for a
reason nobody can name. The deeper cause is a *partial cache*: only 98 of the
627 samples have a motif vector today, and the configuration's advantage
depends on that state, so it is not a stable benchmark. A complete motif cache
is a data-completion task; until it exists, the motif configuration's number
is a property of the cache rather than of the assay.

The measurements are in `results/cross_study_model_design_motifs.json`,
`results/cross_study_model_design_motif_control.json`,
`results/cross_study_model_design_sparse_control.json`,
`results/cross_study_model_design_feature_control.json`,
`results/cross_study_model_design_pca_seed1000.json` and
`results/cross_study_model_design_pca_seed2000.json`.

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
| `baseline` | nothing -- the committed benchmark | 0.9684 | -- | -- |
| `extra_repr` | the representation (their labels unused) | 0.9667 ± 0.0039 | -0.0018 | 0.51 |
| `extra_train` | the training set, with their labels | 0.9498 ± 0.0033 | -0.0186 | 0.00000 |
| `extra_both` | both | 0.9519 ± 0.0031 | -0.0165 | 0.0011 |
| `extra_train_shuffled` | the training set, with their **labels permuted** | 0.9517 ± 0.0053 | -0.0167 | 0.0010 |

**More data costs the benchmark.** As representation data the effect is
noise (-0.0018, p = 0.51); as
training data it costs 0.0186 (p =
0.00000, worse on every seed). And the
**shuffled-label control settles what the damage is**: permuting the extra
cohort's labels leaves the result where it was
(0.9517 against 0.9498),
so the loss comes from that cohort's *data*, not from its labels. It is a
distribution shift -- 93% cancer, mostly breast and prostate, from other
publications -- and a classifier fitted on it learns a different decision
boundary from the one the cross-study cohort asks for.

The controls are clean, which is what makes the negative readable: the
foldwise permuted-label null reads 0.4827 and the true-confound control reads
0.4911 for the baseline and 0.4943 with the extra cohort
in the training set. So the arms' numbers are cancer numbers, and they say
the extra cohort is not a lever. **Naive multi-cohort training is not the
answer here**, and the roadmap says so rather than repeating the suggestion.

### 4.4 The roadmap

1. **Model design on the strong channel -- measured: the model is not the
   bottleneck.** The headline (0.9684 ± 0.0027) is a *design*: the 5-channel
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
   The two candidate levers that sat on disk were both measured and neither
   is one. The **4-mer end-motif block**'s +0.0077 over the headline is a
   property of the partial motif cache rather than of the motifs (§4.2), and
   the **322 samples from publications 1, 7 and 9** cost the benchmark
   whether they join the representation or the training set (§4.3). What
   remains is therefore a data task and not a modelling one: **complete the
   motif cache**. The motif profile separates cancer from healthy plasma on
   an independent cohort at AUC 0.8207 (permutation p = 0.00005,
   `results/external_cohort_zenodo_endmotif.json`), so the signal is real;
   the cross-study configuration's number is confounded by having 98 of 627
   vectors. The fragments are public on FinaleDB's S3 and the repository
   already has the extraction scripts, so the measurement can be repeated on
   a complete cache -- and only then does the motif block become a candidate
   headline. *Cost: the comparisons are done; the fetch and the
   re-measurement are days.*
2. **Promote the structure channel into the fusion layer.** Score it on the
   cohorts where the other channels run and measure what it adds to the
   fused model. This is the only route by which the methylation capability
   enters the repository's headline numbers; until it does, it is a result,
   not a component. *Cost: one afternoon on data already on disk.*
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
| `scripts/cross_study_model_design.py` | measured: no model design raises the AUC | `results/cross_study_model_design_base.json` |
| `scripts/cross_study_model_design.py` (content control) | measured: the motif configuration's lift does not come from the motif values | `results/cross_study_model_design_motif_control.json` |
| `scripts/cross_study_model_design.py` (shape control) | measured: 256 noise columns on the base matrix do not reproduce the gap | `results/cross_study_model_design_feature_control.json` |
| `scripts/cross_study_model_design.py` (structure control) | measured: random content in the same zero-filled positions does not reproduce it either | `results/cross_study_model_design_sparse_control.json` |
| `scripts/cross_study_extra_cohort.py` | measured: the 322 extra samples cost the benchmark | `results/cross_study_extra_cohort.json` |

