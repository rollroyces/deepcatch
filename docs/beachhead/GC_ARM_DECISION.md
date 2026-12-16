# The representation decision: the per-sample-normalised channel (0.9770), not the GC-corrected one (0.9684)

**Status: a decision, taken on 2026-12-15.** The pipeline's default
coverage channel was flipped from the GC-corrected arm to the
per-sample-normalised arm (`cn = c100 / median(c100)`) on 2026-12-15. The
GC-corrected channel is now the **variant**: it is still measured, it is
still published, and it is the arm the documents that are *about* it quote.
This document records what was measured, the decision that was taken on the
strength of it, and what it did and did not change.

---

## 1. Why the question was open

The repository carried **two** headline configurations of the same
representation, and it quoted both:

| configuration | cohort AUC | what it is |
|---|---|---|
| the **GC-corrected** arm | **0.9684** | the coverage channel with the GC-vs-coverage curve subtracted, fitted on the train folds |
| the **per-sample-normalised** arm | **0.9770** | the coverage channel as the DELFI loader builds it: `counts / median(counts)` |

The repository's own explanation for the difference was written down in
`docs/HARMONIZATION.md` and repeated in both READMEs: the per-sample-normalised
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
| the per-sample-normalised arm's advantage | +0.0086 | +0.0135 | +0.0106 |

### 2.3 On a held-out publication, the two arms are not close (`results/gc_arm_external_transfer.json`)

The decisive measurement. The same external protocol, the same seeds, the
same folds, the only difference the coverage channel. The artifact's two
arms are named `uncorrected` (the per-sample-normalised channel) and
`gc_corrected`:

| | publication 1 | publication 7 | pooled (both classes) |
|---|---|---|---|
| **per-sample-normalised** (`uncorrected`) | 0.708 | **0.9444** | **0.7385** |
| **GC-corrected** | 0.7752 | **0.2991** | 0.5261 |

The per-sample-normalised arm **reproduces the repository's committed
external numbers exactly** (0.708 / 0.9444 / 0.7385), which is what makes
this a controlled comparison rather than a different protocol.

And the corrected arm **inverts on publication 7**: its AUC is 0.2991
with a 95% interval of 0.1108–0.4874, which excludes 0.5. The
representation the repository's headline *was* measured on ranks that
publication's controls as more cancer-like than its cases.

## 3. What this means

1. **The repository's stated reason for the correction is not supported.**
   There is no GC-axis proxy for cancer signal to remove.
2. **The correction is a no-op on the GC axis** and its only measurable
   effect is to drop the per-sample median normalisation — and that effect
   costs 0.0086 in cohort and breaks the transfer on publication 7.
3. **The repository's headline and its external validation were measured
   on different representations.** The headline (0.9684) was the
   corrected arm; the external validation (0.9444 / 0.708 / 0.7385) was
   the per-sample-normalised one. **The switch has put them on the same
   representation**, which is the point of making it.
4. **The mechanism is measured, not hypothesised.** Dividing a library by
   its own median coverage removes the depth axis from the representation,
   so the per-sample-normalised channel is depth-invariant by construction
   and the corrected channel carries the depth. On the per-sample-normalised
   channel the depth-orthogonalised headline is 0.9774 against a base of
   0.9770 — the signal does not move when the depth axis is removed at
   all — while on the corrected channel it is 0.9668 against a base of
   0.9684, and the inversion on the held-out publication survives
   depth-orthogonalisation.

## 3b. The beachhead's own arms, on both channels

`results/beachhead_arms.json` — the **headline**, the per-sample-normalised
channel — and `results/beachhead_arms_gc_corrected.json` — the **variant**,
the GC-corrected channel. The same four contrasts, the same protocol, the
same folds, **both cohorts loaded through the same channel** (a control
set loaded through the other channel is not a harder control set; it is a
different measurement):

| contrast | headline: per-sample-normalised | variant: GC-corrected |
|---|---|---|
| HCC vs healthy | **0.9813** (0.9732–0.9894) | 0.9715 (0.9604–0.9826) |
| HCC vs the Jiang healthy controls | **0.9819** (0.9685–0.9953) | 0.9581 (0.9373–0.9789) |
| HCC vs hepatitis B and cirrhosis | 0.9590 (0.9404–0.9777) | **0.9894** (0.9825–0.9963) |
| HCC vs every control | 0.9750 (0.9654–0.9846) | **0.9765** (0.9671–0.9860) |
| held-out publication 7 | **0.9444** | 0.2991 (inverted) |

**Neither arm dominates, and each fails a different contrast.** That is
the whole finding, and it is why this was a decision with a caveat rather
than a clean win:

* the **GC-corrected** channel fails the **transfer** — it inverts on a
  publication it was never trained on, and an inversion is not something a
  recalibration can repair;
* the **per-sample-normalised** channel fails the **calibration** — its
  discrimination is fine on all four contrasts (0.9590–0.9819), but the
  calibration slope against the liver-disease controls is 0.5092 against
  the corrected arm's 0.9821, i.e. the scores are far too extreme. A
  calibration defect is repairable, and the beachhead's protocol already
  requires the threshold to be recalibrated in the population it will run
  in (and the slope here is measured at the *cohort's* 58% prevalence, not
  the target's 24%).

So the two channels fail in different places, and the failure the
per-sample-normalised channel has is the one the protocol already has a
remedy for. **The headline is weaker than the variant on the liver-disease
contrast (0.9590 against 0.9894) and this is stated here rather than
glossed**: the headline was chosen for its transfer, and it pays for it
there.

## 4. The decision

**The pipeline's default representation was flipped on 2026-12-15 to the
per-sample-normalised channel, and the project's artifacts were re-measured
on it.** The argument:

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

**What the switch required.** Every artifact that was on the corrected arm
and is quoted in a document has been re-measured on the per-sample-normalised
arm (the beachhead's own arms were done first — see §3b):

| artifact | on the corrected arm | on the per-sample-normalised arm |
|---|---|---|
| the headline | 0.9684 | **0.9770** (committed as `results/cross_study_finallydb.json`) |
| the depth-orthogonalised headline | 0.9668 | **0.9774** — the signal does not move when the depth axis is removed |
| the deep-to-shallow transfer | 0.9097 | **0.9432** |
| the depth-specific part of the drop | 0.0367 | **0.0222** |
| the motif block | 0.9797 pooled `lr` (0.9761 ± 0.0030) | **0.9833** pooled `lr` (0.9785 ± 0.0020) |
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

## 4b. What the switch involved

It was not a number replacement, and it was worth knowing the size of it
before it was made. Measured against the tree as it stood:

* **35 tracked documents** quoted 0.9684, from the README and the Chinese
  README through the manuscripts, the model card, the citation file and
  the site;
* **24 files** named `results/cross_study_finallydb_gc_corrected.json`,
  and the figure guard's registrations were keyed to that file name;
* the canonical artifacts had to change **names**, not just
  numbers: `cross_study_finallydb.json` (the per-sample-normalised
  headline, 0.9770) became the headline and the GC-corrected
  artifact the variant, which means every pinned path in
  `scripts/benchmark_numbers.py` and every registration in the guards
  moves with them;
* the arXiv bundle and the submission PDF are built from the
  manuscripts, so they are rebuilt too.

That was a review-sized change, and it belonged in front of a reviewer
rather than in a commit that lands silently. The evidence is in this
document; the switch has been made on a branch, in front of a reviewer,
and the document pass that followed it is the one this repository's
remaining documents now carry.

## 4c. The runbook: what the switch took, and how to run either arm

The switch is not a find-and-replace, and pretending otherwise is how a
headline gets quietly wrong. This is what it actually took, measured
against the tree as it stands.

### The code

| where | what changed |
|---|---|
| `scripts/cross_study_finallydb.py` | `--representation {per-sample-normalised, gc-corrected}`, default **per-sample-normalised**; the old `--gc-correction / --no-gc-correction` pair is still there as a **deprecated alias** |
| `scripts/cross_study_model_design.py`, `scripts/fragment_depth_invariance.py`, `scripts/beachhead_evaluate.py` | `--representation` now defaults to `per-sample-normalised` |
| `scripts/fragment_feature_families.py`, `scripts/fragment_signal_mechanism.py`, `scripts/cross_study_extra_cohort.py` | `--representation` added, defaulting to `per-sample-normalised` |
| `scripts/load5_with_motifs.py` | already has `load5_per_sample_normalised_with_motifs_cv`; the default picks it |
| `scripts/representation.py` | **new** -- the two channel names, the default, and the one rule that resolves a request for one of them. Every script that takes `--representation` imports its choices from here, so a third script cannot spell a channel differently |

### 4d. How to measure either arm

The switch is over; what follows is how a reader reproduces either arm.
The command is the same for both -- only the channel differs.

```bash
# The headline: the per-sample-normalised channel (the default).
python3 scripts/cross_study_finallydb.py \
    --out-json results/cross_study_finallydb.json \
    --out-md docs/CROSS_STUDY_BENCHMARK.md

# The variant: the GC-corrected channel.
python3 scripts/cross_study_finallydb.py \
    --representation gc-corrected \
    --out-json results/cross_study_finallydb_gc_corrected.json \
    --out-md docs/CROSS_STUDY_BENCHMARK_GC_CORRECTED.md
```

The deprecated flag still works and means what it always meant:

```bash
python3 scripts/cross_study_finallydb.py --gc-correction      # the variant
python3 scripts/cross_study_finallydb.py --no-gc-correction   # the headline
```

It warns, and **it is an error to give it together with a
`--representation` that says something else** -- a contradiction used to
be a silent one. The channel the run measured on is written into the
artifact (`config.representation`), so an artifact says which arm it is
without the reader having to infer it from the file name.

### The artifacts, and what each one is now

Every artifact that was measured on the corrected channel, and what it is
after the switch:

| artifact | what it is now |
|---|---|
| `results/cross_study_finallydb.json` | the **headline** — the per-sample-normalised channel, pooled harmonised AUC **0.9770 ± 0.0013** |
| `results/cross_study_finallydb_gc_corrected.json` | the **variant** — the GC-corrected channel, 0.9684 ± 0.0027 |
| `results/beachhead_arms.json` | the **headline** — the four contrasts read 0.9813 / 0.9819 / 0.9590 / 0.9750 |
| `results/beachhead_arms_gc_corrected.json` | the **variant** — 0.9715 / 0.9581 / 0.9894 / 0.9765 |
| `results/fragment_depth_invariance.json` | the **headline** — depth-orthogonalised 0.9774, deep-to-shallow transfer 0.9432, depth-specific drop 0.0222 |
| `results/fragment_depth_invariance_gc_corrected.json` | the **variant** — 0.9668 / 0.9097 / 0.0367 |
| `results/cross_study_model_design_motifs.json` | the **headline** motif block — pooled `lr` 0.9833 |
| `results/cross_study_model_design_motifs_gc_corrected.json` | the **variant** motif block — pooled `lr` 0.9797 |
| `results/per_cancer_sens_at_spec.json` | the **headline** per-cancer table, regenerated on the new default |
| `results/fragment_feature_families.json` | the **headline** — regenerated on the per-sample-normalised channel on 2026-12-15 |
| `results/fragment_feature_families_cohort.json`, `results/fragment_representation_role.json`, `results/fragment_signal_mechanism.json`, `results/cross_study_extra_cohort.json` | **still the corrected arm's readings** (base 0.9684) — each has a `_gc_corrected.json` copy of the same run beside it, and none has been re-measured on the new default |
| `results/cross_study_finallydb_with_motifs.json` | **still the corrected arm** (`gc_correction_applied: true`); the per-sample-normalised motif block is `results/cross_study_model_design_motifs.json` |
| `results/beachhead_confound_stress.json` | **still the corrected arm** — it holds 0.9684 with the correction and 0.9770 without, and its liver-severity reading (0.3560) has **not** been re-measured on the new default |
| `results/gc_axis_attribution.json`, `results/gc_arm_external_transfer.json` | the evidence trail for this decision; they measure **both** arms and do not change |
| `results/cross_study_loso.json`, `results/fragment_family_transfer.json`, `results/external_validation_finaledb.json` | unchanged — already on the per-sample-normalised arm |

**One artifact the switch does not yet have.** The variant's own per-cancer
table, `results/per_cancer_sens_at_spec_gc_corrected.json`, is **not
committed**. The variant's per-cancer readings live in
`results/cross_study_finallydb_gc_corrected.json` → `.per_cancer`; the
per-sample-normalised per-cancer table is `results/per_cancer_sens_at_spec.json`.
A document that quotes a variant per-cancer number names the artifact it
read it from.

### The documents

35 tracked documents quoted 0.9684, and they do not all mean the same
thing by it: the headline, the corrected arm's own reading, the motif
block's base, the depth measurement's base. Each occurrence had to be
read before it was changed, and the ones that are *about* the corrected
arm stay as they are -- that is the point of having measured both arms
separately.

The figure guard's registrations moved with the headline: the documents
that quote it are named against `cross_study_finallydb.json` instead of
`cross_study_finallydb_gc_corrected.json`, and the numbers themselves
are pinned in both places.

### The cost

Roughly two hours of compute (the motif, family, depth and extra-cohort
arms are ten minutes each), plus the document pass, plus the LaTeX, the
arXiv bundle and the submission PDF, plus one full suite. It was a
morning, not an afternoon -- and it is the reason the switch belongs in
a branch with a diff rather than in a commit that lands silently.

## 5. What did not change

- The **external validation artifact** is unchanged: the script now
  reproduces it exactly, and the GC correction is available behind
  `--representation gc-corrected` for anyone who wants to measure the
  other arm.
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
per-sample-normalised arm has to reproduce the committed external numbers,
or the corrected arm's numbers are not comparable with anything and the run
reports that instead of a conclusion.

---

*Every number here is measured on real specimens and reproducible from
`scripts/gc_axis_attribution.py` and `scripts/gc_arm_external_transfer.py`.
No number in this document may be quoted without its n and its arm.*
