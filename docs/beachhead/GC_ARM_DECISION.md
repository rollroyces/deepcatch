# Which representation does this project stand behind: 0.9684 or 0.9770?

**Status: a measurement, and a recommendation that changes the project's
headline. Nothing has been switched yet.** This document records what was
measured, why the question was open, and what has to be re-measured before
the answer can be acted on.

---

## 1. Why the question was open

The repository carries **two** headline configurations of the same
representation, and it has been quoting both:

| configuration | cohort AUC | what it is |
|---|---|---|
| the **GC-corrected** arm | **0.9684** | the coverage channel with the GC-vs-coverage curve subtracted, fitted on the train folds |
| the **uncorrected** arm | **0.9770** | the coverage channel as the DELFI loader builds it: `counts / median(counts)` |

The repository's own explanation for the difference was written down in
`docs/HARMONIZATION.md` and repeated in both READMEs: the uncorrected
number is *"inflated by ~0.009 of GC-axis proxy detection"* — the GC axis
carrying a proxy for cancer signal. **That explanation is now measured to
be wrong**, and the difference turns out to be something else entirely.

## 2. What was measured

Three experiments, all on real specimens, all reproducible from the
committed scripts.

### 2.1 The GC axis carries no class signal (`results/gc_axis_attribution.json`)

The **GC loading** of a sample — the slope of its per-bin coverage
profile against the per-bin GC reference, which is exactly the axis the
correction removes — separates the classes at chance:

| | AUC |
|---|---|
| the GC loading, mixed cohort | **0.4506** |
| the GC loading, **inside Jiang alone** | **0.5098** |
| the GC loading, permuted labels | 0.5184 |

So there is no GC-axis proxy for cancer signal: the axis the correction
exists to remove does not distinguish the classes. (It does correlate
0.63 with the library depth — it is a library axis, not a tumour axis.)

### 2.2 The correction is a no-op after harmonisation (same artifact)

Four channels, all built from the same per-bin coverage, differing only
in the channel:

| arm | cohort AUC |
|---|---|
| `corrected` — the GC correction | **0.9684** |
| `counts` — the raw per-bin coverage, no correction | **0.9684** |
| `corrected + the GC loading` as one extra feature | **0.9684** |
| `raw` — `counts / median(counts)`, the per-sample-normalised channel | **0.9770** |

**The corrected arm and the raw-coverage arm are the same representation.**
The reason is arithmetic: the correction subtracts a *per-bin constant*
(the fitted coverage-vs-GC curve) and divides by one scalar, and the
pipeline's harmonisation z-scores every bin within its study — which
removes a per-bin constant and a global scalar exactly. The correction
therefore cannot change the harmonised representation, and it does not.

What it *does* change is one thing it was never meant to change: the raw
channel divides each library by **its own median coverage**, and the
corrected channel does not. So the 0.0086 between the two shipped
configurations is **the per-sample median normalisation**, not the GC
axis.

The difference is not a study effect and not a library-depth effect:

| | cohort | inside Jiang alone | depth-orthogonalised |
|---|---|---|---|
| the uncorrected arm's advantage | +0.0086 | +0.0135 | +0.0106 |

### 2.3 On a held-out publication, the two arms are not close (`results/gc_arm_external_transfer.json`)

The decisive measurement. The same external protocol, the same seeds, the
same folds, the only difference the coverage channel:

| | publication 1 | publication 7 | pooled (both classes) |
|---|---|---|---|
| **uncorrected** (per-sample-normalised) | 0.708 | **0.9444** | **0.7385** |
| **GC-corrected** | 0.7752 | **0.2991** | 0.5261 |

The uncorrected arm **reproduces the repository's committed external
numbers exactly** (0.708 / 0.9444 / 0.7385), which is what makes this a
controlled comparison rather than a different protocol.

And the corrected arm **inverts on publication 7**: its AUC is 0.2991
with a 95% interval of 0.1108–0.4874, which excludes 0.5. The
representation the repository's headline is measured on ranks that
publication's controls as more cancer-like than its cases.

## 3. What this means

1. **The repository's stated reason for the correction is not supported.**
   There is no GC-axis proxy for cancer signal to remove.
2. **The correction is a no-op on the GC axis** and its only measurable
   effect is to drop the per-sample median normalisation — and that effect
   costs 0.0086 in cohort and breaks the transfer on publication 7.
3. **The repository's headline and its external validation were measured
   on different representations.** The headline (0.9684) is the corrected
   arm; the external validation (0.9444 / 0.708 / 0.7385) is the
   uncorrected one. The external numbers are the ones that belong to the
   representation that transfers.
4. **The likely mechanism of the inversion** is that the corrected
   channel keeps each library's absolute depth scale, so the model's
   depth-linked direction — fitted on a cohort whose cancers are the
   deeper libraries — is applied to a cohort whose library-depth
   distribution differs. This is a hypothesis, not a measurement: what is
   measured is the inversion itself, and that the depth-orthogonalised
   in-cohort arm does not change it.

## 3b. The beachhead's own arms, re-measured on the per-sample-normalised channel

`results/beachhead_arms_per_sample_normalised.json` — the same four
contrasts, the same protocol, the same folds, **both cohorts loaded
through the same channel** (a control set loaded through the other
channel is not a harder control set; it is a different measurement):

| contrast | per-sample-normalised | GC-corrected |
|---|---|---|
| HCC vs healthy | **0.9813** (0.9732–0.9894) | 0.9715 (0.9604–0.9826) |
| HCC vs the Jiang healthy controls | **0.9819** (0.9685–0.9953) | 0.9581 (0.9373–0.9789) |
| HCC vs hepatitis B and cirrhosis | 0.9590 (0.9404–0.9777) | **0.9894** (0.9825–0.9963) |
| HCC vs every control | 0.9750 (0.9654–0.9846) | **0.9765** (0.9671–0.9860) |
| held-out publication 7 | **0.9444** | 0.2991 (inverted) |

**Neither arm dominates, and each fails a different contrast.** That is
the whole finding, and it is why this is a decision with a caveat rather
than a switch:

* the **GC-corrected** channel fails the **transfer** — it inverts on a
  publication it was never trained on, and an inversion is not something a
  recalibration can repair;
* the **per-sample-normalised** channel fails the **calibration** — its
  discrimination is fine on all four contrasts (0.9590–0.9819), but the
  calibration slope against the liver-disease controls is 0.509 against
  the corrected arm's 0.9821, i.e. the scores are far too extreme. A
  calibration defect is repairable, and the beachhead's protocol already
  requires the threshold to be recalibrated in the population it will run
  in (and the slope here is measured at the *cohort's* 58% prevalence, not
  the target's 24%).

So the two channels fail in different places, and the failure the
per-sample-normalised channel has is the one the protocol already has a
remedy for.

## 4. The recommendation

**Stand on the per-sample-normalised channel (the uncorrected arm), and
re-measure the project's artifacts on it.** The argument:

- it reads **higher** in cohort (0.9770 against 0.9684), not lower;
- it is the arm the committed external validation was measured on, and it
  is the arm that transfers (0.9444 against 0.2991 on publication 7,
  0.7385 against 0.5261 pooled);
- the correction it replaces is a no-op on the axis it was built for, so
  nothing is lost by dropping it;
- the per-sample normalisation is the standard DELFI CNV ratio, so the
  feature is the interpretable one — a ratio, not a coverage profile;
- **its failure mode is calibration, and the corrected arm's is an
  inversion.** The per-sample-normalised channel separates every one of
  the beachhead's four contrasts well (0.9590-0.9819) but is
  over-confident (slope 0.5092 against the corrected arm's 0.9821), and
  over-confidence is what the protocol's recalibration step exists to
  fix. The corrected channel's inversion on a held-out publication is not
  fixable that way.

**What has to be re-measured before this can be acted on.** Every artifact
that is currently on the corrected arm and is quoted in a document (the
beachhead's own arms are already done — see §3b):

| artifact | on the corrected arm | on the per-sample-normalised arm |
|---|---|---|
| the headline | 0.9684 | **0.9770** (already committed as `results/cross_study_finallydb.json`) |
| the depth-orthogonalised headline | 0.9668 | **0.9774** — the signal does not move when the depth axis is removed |
| the deep-to-shallow transfer | 0.9097 | **0.9432** |
| the depth-specific part of the drop | 0.0367 | **0.0222** |
| the motif block | 0.9779 | **0.9833** (pooled) |
| the leave-one-study-out transfer | 0.6805 | **already on this arm** ✓ |
| the fragment-family transfer | 0.5460 / 0.5776 | **already on this arm** ✓ |
| the beachhead's liver-disease contrast | 0.9894 | **0.9590** — the discrimination holds, the calibration does not |
| the external validation | 0.9444 / 0.708 / 0.7385 | **already on this arm** ✓ |

**The depth measurement is the one that explains the rest.** On the
per-sample-normalised channel the depth-orthogonalised headline is
0.9774 — the signal does not move when the depth axis is removed at all,
and the depth-specific part of the deep-to-shallow drop falls from 0.0367
to 0.0222. **Dividing a library by its own median coverage removes the
depth axis from the representation**, so the representation that transfers
is the one that is depth-invariant by construction, and the one that
inverts on a held-out publication is the one that carries the depth.

**And the motif block is not rescued.** Its in-domain number is slightly
higher on the per-sample-normalised channel (a pooled 0.9833 against
0.9797), but
its transfer failure was measured against a per-sample-normalised base in
the first place, so the representation was never the cause of it: the
motif family's failure to transfer is a real failure of that family, and
switching channels does not change it.

## 4b. What the switch actually involves

It is not a number replacement, and it is worth knowing the size of it
before it is decided. Measured:

* **35 tracked documents** quote 0.9684, from the README and the Chinese
  README through the manuscripts, the model card, the citation file and
  the site;
* **24 files** name `results/cross_study_finallydb_gc_corrected.json`,
  and the figure guard's registrations are keyed to that file name;
* the canonical artifacts would have to change **names**, not just
  numbers: `cross_study_finallydb.json` (the per-sample-normalised
  headline, 0.9770) would become the headline and the GC-corrected
  artifact the variant, which means every pinned path in
  `scripts/benchmark_numbers.py` and every registration in the guards
  moves with them;
* the arXiv bundle and the submission PDF are built from the
  manuscripts, so they are rebuilt too.

That is a review-sized change, and it belongs in front of a reviewer
rather than in a commit that lands silently. The evidence is in this
document; the switch itself has not been made.

## 4c. The switch runbook

The switch is not a find-and-replace, and pretending otherwise is how a
headline gets quietly wrong. This is what it actually takes, measured
against the tree as it stands.

### The code

| where | what changes |
|---|---|
| `scripts/cross_study_finallydb.py` | `--gc-correction` defaults to **OFF**; the ON branch keeps the corrected channel, the OFF branch the per-sample-normalised one |
| `scripts/cross_study_model_design.py`, `scripts/fragment_depth_invariance.py`, `scripts/beachhead_evaluate.py` | already take `--representation`; the default flips to `per-sample-normalised` |
| `scripts/fragment_feature_families.py`, `scripts/fragment_signal_mechanism.py`, `scripts/cross_study_extra_cohort.py` | call `load5_gc_corrected_cv` directly and need the same `--representation` flag |
| `scripts/load5_with_motifs.py` | already has `load5_per_sample_normalised_with_motifs_cv`; the default picks it |

### The artifacts to regenerate

Every artifact that is currently measured on the corrected channel, on
the per-sample-normalised one, with the numbers each switch would
produce:

| artifact | now | after the switch |
|---|---|---|
| `cross_study_finallydb_gc_corrected.json` (headline) | 0.9684 | becomes the **variant**; `cross_study_finallydb.json` (0.9770) becomes the headline |
| `cross_study_model_design_motifs.json` | 0.9761 in cohort | re-measured against the new base; the per-sample-normalised reading is already committed as `cross_study_model_design_motifs_per_sample_normalised.json` (pooled 0.9833) |
| `fragment_feature_families_cohort.json`, `fragment_representation_role*.json` | the corrected arm | re-measured |
| `fragment_signal_mechanism.json`, `fragment_motif_attribution.json` | the corrected arm | re-measured |
| `fragment_depth_invariance.json` | the corrected arm | re-measured; the per-sample-normalised reading is already committed |
| `beachhead_arms.json` | the corrected arm | re-measured; the per-sample-normalised reading is already committed (0.9813 / 0.9819 / 0.9590 / 0.9750) |
| `cross_study_loso.json`, `fragment_family_transfer.json`, `external_validation_finaledb.json` | **already on the per-sample-normalised arm** | unchanged |

### The documents

35 tracked documents quote 0.9684, and they do not all mean the same
thing by it: the headline, the corrected arm's own reading, the motif
block's base, the depth measurement's base. Each occurrence has to be
read before it is changed, and the ones that are *about* the corrected
arm stay as they are -- that is the point of having measured both arms
separately.

The figure guard's registrations move with the headline: the documents
that quote it are named against `cross_study_finallydb.json` instead of
`cross_study_finallydb_gc_corrected.json`, and the numbers themselves
are already pinned in both places.

### The cost

Roughly two hours of compute (the motif, family, depth and extra-cohort
arms are ten minutes each), plus the document pass, plus the LaTeX, the
arXiv bundle and the submission PDF, plus one full suite. It is a
morning, not an afternoon -- and it is the reason the switch belongs in
a branch with a diff rather than in a commit that lands silently.

## 5. What did not change

- The **external validation artifact** is unchanged: the script now
  reproduces it exactly, and the GC correction is available behind a
  `--gc-corrected` flag for anyone who wants to measure the other arm.
- Nothing about the **beachhead's protocol** changes: the success
  criteria, the LR-4 rule, the repeat window, the primary-control
  definition and the pilot decision are locked and are about the
  *population*, not about the representation.
- The **confounders** measured on the real specimens (the depth, the
  between-study variance share, the liver-severity ordering) are
  statements about the cohort and the controls, and they stand.

## 6. One correction to record

Two of the scripts involved in this measurement had the same silent bug:
the per-bin coverage files were loaded in the **manifest's** order while
`load5` returns its rows in **sorted sample-id** order, so the channel
was written into the matrix against the wrong samples — with matching
shapes and no error. It produced two different, both plausible, answers
for the same experiment.

Both scripts now **recover the row order by matching the matrix's own
copy of the channel against the candidates, and refuse to write if no
candidate matches**. The error was found by a disagreement between two
scripts, and it is the reason the artifacts here carry a control: the
uncorrected arm has to reproduce the committed external numbers, or the
corrected arm's numbers are not comparable with anything and the run
reports that instead of a conclusion.

---

*Every number here is measured on real specimens and reproducible from
`scripts/gc_axis_attribution.py` and `scripts/gc_arm_external_transfer.py`.
No number in this document may be quoted without its n and its arm.*
