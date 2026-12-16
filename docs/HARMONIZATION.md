# Per-Cohort Harmonization Check

## Verdict

**`NEUTRAL`** — Δ pooled AUC = `+0.0032`
`(0.9968 → 1.0000)` over
5 seeds × 5-fold stratified CV.

Per-study z-scoring made essentially no difference on this synthetic fixture. The signal in this controlled fixture is uncorrelated with study, so the linear LR handles it without harmonization. On a real cross-study pool where batches are more confounded, expect a larger effect.

## Why this script exists

The panel-LLR pipeline (see `real_tcga_validation.py`) is single-cohort
by default. When pooling patients from multiple studies, two things
happen:

1. **Coverage / library-prep batch effect** shifts the raw panel-LLR
   sum and frag-channel proxy. This is a confound, not a signal.
2. **Study-as-classifier trap**: if cancer labels happen to cluster in
   one study and healthy in another, the model learns the study, not
   the cancer (cfdna-fragmentomics skill: AUC 0.9995 → 0.4958 collapse on
   the only-Jiang-cancer vs only-Cristiano-healthy confound).

Per-study z-scoring (fit on TRAIN fold only, applied to test fold) is
the standard fix for the mild / coverage-driven regime. This script
verifies the code path is correct and quantifies the AUC delta on a
controlled synthetic fixture.

## The fixture

- **4 studies × 20 patients × 2 (cancer/control)
  = 160 samples**
- **Pure numpy synthesis** (no TCGA MAF cache, no network). Cancer panel-LLR
  is drawn from `N(panel_cancer_mean=280.00,
  panel_noise_std=80.00)`, matched controls from
  `N(0, 80.00)` — the standard MRD-style paired
  design (cancer at TF=0.001, control at TF=0).
- The frag channel uses the same paired design with `frag_cancer_mean=
  0.500` and a per-sample jitter of
  ±0.050.
- A **per-study additive bias** is added to BOTH panel and frag channels
  so the studies differ in mean even on the raw data. Cancer/control is
  INDEPENDENT of study (both classes appear in every study), so this is
  the mild regime where harmonization is supposed to help, not the
  only-Jiang-cancer confound.

### Per-study mean of observed panel-LLR score

| study | mean panel | mean frag |
|---|---|---|
| study_A | +143.461 | +0.440 |
| study_B | +134.995 | +0.203 |
| study_C | +146.424 | +0.308 |
| study_D | +142.201 | +0.086 |

### Per-study additive bias injected

| study | panel bias | frag bias |
|---|---|---|
| study_A | +0.40 | +0.20 |
| study_B | +0.10 | -0.05 |
| study_C | -0.10 | +0.05 |
| study_D | -0.30 | -0.15 |

## The pipeline

For each seed in `[42, 123, 456, 789, 1024]`:
1. Stratified 5-fold split on (X, y), preserving the
   cancer/control class balance.
2. **Raw branch**: fit LR on train fold, score test fold.
3. **Harmonized branch**: fit per-study (mean, std) on train fold
   ONLY — never on test, never on pooled. Apply to both train and
   test, then fit LR and predict.
4. Pool OOF (y_true, y_score) across folds, compute pooled AUC. Also
   compute per-study AUC by slicing the OOF arrays by study id.

## Per-study AUC results

| study | raw AUC | harmonized AUC | Δ |
|---|---|---|---|
| study_A | 0.9965 ± 0.0014 | 1.0000 ± 0.0000 | +0.0035 |
| study_B | 1.0000 ± 0.0000 | 1.0000 ± 0.0000 | +0.0000 |
| study_C | 0.9920 ± 0.0048 | 1.0000 ± 0.0000 | +0.0080 |
| study_D | 1.0000 ± 0.0000 | 1.0000 ± 0.0000 | +0.0000 |

## Pooled AUC

| condition | mean ± std (over 5 seeds) | per-seed values |
|---|---|---|
| raw | 0.9968 ± 0.0012 | [0.995, 0.99796875, 0.99734375, 0.99734375, 0.99625] |
| harmonized | 1.0000 ± 0.0000 | [1.0, 1.0, 1.0, 1.0, 1.0] |

## How to reproduce

```bash
.venv/bin/python scripts/harmonization_check.py
```

Outputs `results/harmonization_check.json` (full numbers, every seed
and per-study AUC) and this file.

## Limitations

- The fixture is fully synthetic — pure numpy draws, no real mutations or
  cfDNA simulation. The per-study bias is an injected additive shift, not
  a real coverage/library-prep confound. A NEUTRAL verdict here does NOT
  prove harmonization is useless in practice — only that the synthetic
  regime is too easy for LR + small additive bias that is uncorrelated
  with the cancer label.
- n=160 (80 patients × 2) is small. Per-study n=20 keeps each fold
  small enough that train-only z-score fitting is still well-defined.
- For the REAL cross-study pooling benchmark, use
  `scripts/cross_study_finallydb.py` against FinaleDB data (Cristiano 2019 +
  Jiang 2015). That pipeline measures the same harmonization recipe on real
  data.

---

## 3. GC / mappability bias correction (a separate axis from harmonization)

Per-study z-score harmonization (§1, §2) is a **study-mean shift**
correction. It does NOT correct the per-bin GC bias — the systematic
coverage shift between GC-poor and GC-rich genomic windows that arises
from PCR + WGS-library-prep chemistry. That bias was flagged as the
single biggest biological gap in the 100kb coverage channel by the
biomedical review of the cross-study benchmark: without a correction the
channel carries a study-dependent confound that the classifier can
either use as a confounded proxy for cancer signal (false-positive AUC
inflation) or treat as noise (true-positive AUC deflation). Either way,
batch effects masquerade as biology in this channel.

**That flag is superseded by measurement.** The GC axis carries no class
signal, so the correction buys nothing on the axis it targets; what it
actually changes is that it drops the per-sample median normalisation,
and that is what costs accuracy and transfer. **The GC correction is
therefore the variant, not the default: since 2026-12-15 the pipeline's
default coverage channel is the per-sample-normalised channel
(`cn = c100 / median(c100)`) and the GC-corrected channel is the
variant (`--representation gc-corrected`).**
The reasoning and the artifacts are at the end of this section.

### What `scripts/gc_correction.py` does

The canonical LOESS-style correction from the fragmentomics literature
(Borg 2012, Teasdale 2010 [4], Sun 2019 [14]):

1. **Per-bin GC reference.** For each of the 30894 100kb genomic bins
   (hg38, chr1..chr22 + X + Y), compute the empirical GC fraction
   from the reference. Two flavours available:
   - **Exact (default):** 6-second scan over the local hg38.2bit;
     stored at `data/reference/hg38_100kb_gc_per_bin.npy`.
     Per-bin variation within a single chromosome is real and
     substantial (chr1 ranges 0.328 → 0.627 across bins).
   - **Coarse fallback:** per-chromosome mean GC (the
     `build_per_chrom_gc_table()` helper). The defensible choice when
     no reference is available (Teasdale 2010).
2. **Train-only fit.** Inside every CV fold, fit a polynomial of
   degree 2 (`E[coverage | GC] ≈ α GC² + β GC + γ`) to the **mean
   per-bin coverage across the train rows**. The fit is therefore
   cohort-aware (uses 5-seed × 5-fold OOF) and never informed by the
   test rows.
3. **Subtract the GC axis.** Corrected coverage = `observed - f(GC)`,
   divided by the cohort median residual so it is on the same
   dimensionless scale as the existing `cn = c100 / median(c100)`
   channel. Note what this step does *not* carry over: `cn` divides
   each library by **its own** median coverage, and the corrected
   channel divides by a cohort-level residual instead. The two
   representations therefore differ in the depth axis, not in the GC
   axis, and that difference is what the measured comparison below is
   about.

The cross-study pipeline (`scripts/cross_study_finallydb.py`) exposes
`--representation {per-sample-normalised, gc-corrected}` (default
**per-sample-normalised** since 2026-12-15), which switches the 4th
feature channel from `cn` to `c100_gc_corrected` via
`scripts/load5_gc_corrected.py`. With `--representation gc-corrected` the script
produces the variant's numbers; the default run stays bit-identical to
the pre-GC benchmark, and that pre-GC representation is the one the
project stands behind.

### What this correction does NOT do

- It does NOT correct higher-moment drift (skewness, kurtosis) in
  the coverage distribution that arises from study-specific library
  prep. A `LOWESS` mode is available (`--method lowess`) but the
  default linear (degree 2) is faster and matches the canonical
  fragmentomics literature.
- It does NOT mask low-mappability bins. We do have the
  `wgEncodeDukeMapabilityRegionsExcludable_wgEncodeDacMapabilityConsensusExcludable.hg19.bed`
  file in `finaleme/refs/hg19/`, but masking reduces the per-bin
  count and inflates the per-bin variance. We leave the masking
  decision to a follow-on commit if reviewers ask for it.
- It does NOT fix the cancer-signal confounding with GC. If cancer
  tissue has a different GC distribution than healthy tissue (e.g.
  via aneuploidy-induced GC shifts), the polynomial fit will absorb
  some of that signal. With the per-fold train-only fit this leakage
  is bounded; with the per-chromosome mean fallback it is the most
  pronounced. Documented as a known limitation in §4.3 of the
  methods paper.
- It does NOT restore the per-sample median normalisation that
  `cn = c100 / median(c100)` applies. That is the side effect that
  decides the comparison below: the default channel is depth-invariant
  by construction, and the corrected channel carries the library depth
  instead.

### Validation strategy

- **Synthetic cohort test** (`test/test_gc_correction.py::test_gc_correction_subtracts_bias`):
  build a fake cohort with an injected coverage-vs-GC curve; verify the
  cohort-mean GC-vs-coverage correlation drops from >0.5 to |corr|<0.05
  after the fit/correct step.
- **Loader-contract test**
  (`test/test_gc_correction.py::test_load5_with_gc_correction_produces_different_output`):
  verify `load5_gc_corrected(gc_corrected=True)` returns a different
  array than `load5` on the same cache, while the other 4 channels
  remain bit-identical. Pins the contract that the GC-OFF path is
  bit-identical to load5 (no behavior change for callers that don't
  opt-in).
- **CLI integration**: `--representation`, the deprecated
  `--gc-correction` / `--no-gc-correction` aliases, and the `--help`
  fast-exit all verified.
- **End-to-end**: the cross-study run with `--representation
  gc-corrected` produces
  `results/cross_study_finallydb_gc_corrected.json` — the
  variant's artifact. The default run produces
  `results/cross_study_finallydb.json` — the headline's artifact. The
  JSON's `config.gc_correction` field is the canonical provenance in
  both: `true` means the GC correction was applied, `false` means the
  per-sample-normalised `cn` channel was used.

### ΔAUC, honestly reported

The full 5-seed × 5-fold pipeline was run with and without GC
correction on the same n=627 publications-6+8 cohort (Cristiano 2019
+ Jiang 2015). The two arms are:

| arm | representation | pooled OOF AUC | artifact |
|---|---|---|---|
| **default (headline)** | per-sample-normalised, `cn = c100 / median(c100)` | **0.9770 ± 0.0013** | `results/cross_study_finallydb.json` |
| variant | GC-corrected, `c100_gc_corrected` | 0.9684 ± 0.0027 | `results/cross_study_finallydb_gc_corrected.json` |

The gap is **ΔAUC = −0.0086** for the corrected arm — a small drop,
within the 5-seed ± std. The per-publication rows are tighter around
their own arm's pooled value: Jiang reads 0.9789 ± 0.0027 on the default
arm and 0.9661 ± 0.0031 on the corrected one, Cristiano 0.9704 ± 0.0023
against 0.9698 ± 0.0016.
The true-confound control collapses in both arms: 0.4958 harmonised
against 0.9995 not harmonised on the default arm, 0.4836 against 0.9989
on the corrected one.

**The first reading of that gap was wrong, and the correction is
measured rather than argued** (`docs/beachhead/GC_ARM_DECISION.md`,
`results/gc_axis_attribution.json`,
`results/gc_arm_external_transfer.json`). This section originally read
that removing the GC-vs-coverage axis DROPPED the pooled AUC by ~0.009
because a chunk of the 0.9770 AUC was carried on the GC axis, which
the classifier used as an indirect proxy for cancer signal (via
per-bin CNV shifts). **That mechanism is wrong.** The GC loading — the
slope of a sample's per-bin coverage against the per-bin GC reference,
which is the axis the correction removes — separates the classes at
chance: 0.4506 in the mixed cohort, 0.5098 inside one study, and 0.5184
under permuted labels. And the correction subtracts a *per-bin
constant*, which the pipeline's per-study z-scoring removes by
construction: the corrected channel and the raw per-bin coverage are
the same representation after harmonisation (both 0.9684, against the
per-sample-normalised channel's 0.9770). What the correction really
changes is that it does NOT divide each library by its own median
coverage, and that is where the 0.0086 is. The difference is neither
the study structure (it survives inside one study) nor the library
depth (it survives depth-orthogonalisation: 0.9774 against 0.9668,
`results/gc_axis_attribution.json`).

One fact from the old reading survives and is worth keeping: the
corrected AUC of 0.9684 is closer to the within-publication AUCs (Jiang
0.9661, Cristiano 0.9698) than the pooled 0.9770 was. The old reading
over-read that as evidence of a GC proxy.

**What decides it is the transfer.** On the held-out publications the
per-sample-normalised channel reads 0.9444 on publication 7 and 0.7385
pooled over the publications carrying both classes, while the
GC-corrected channel reads 0.2991 and 0.5261 — the corrected arm
*inverts* on publication 7, with an interval that excludes chance.
Dividing a library by its own median coverage removes the depth axis
from the representation, so the default channel is depth-invariant by
construction and the corrected one carries the depth instead; that is
why the corrected arm does not transfer. The same reading holds inside
the cohort (`results/fragment_depth_invariance.json`,
`results/fragment_depth_invariance_gc_corrected.json`): the deep-to-
shallow transfer is 0.9432 on the default arm against a size-matched
random split's 0.9653 — a depth-specific drop of 0.0222 — while the
corrected arm transfers at 0.9097 against 0.9464, a drop of 0.0367.

**Neither arm dominates, and the switch is not a claim that the old
number was wrong in every way.** The default channel transfers
(0.9444 against 0.2991 on publication 7) but calibrates badly: against
the beachhead's liver-disease controls its calibration slope is
**0.5092**, against the variant's **0.9821**
(`results/beachhead_arms.json`,
`results/beachhead_arms_gc_corrected.json`). The variant calibrates
and inverts. The protocol's recalibration step exists to repair the
default channel's calibration; an inversion is not repairable that
way. The beachhead's four contrasts read 0.9813 (HCC vs healthy),
0.9819 (vs the Jiang healthy controls), 0.9590 (vs hepatitis B and
cirrhosis) and 0.9750 (vs every control) on the default arm, against
the variant's 0.9715 / 0.9581 / 0.9894 / 0.9765.

**The decision, and what it changes.** The project stands behind the
per-sample-normalised channel. The default coverage channel changed on
2026-12-15: `scripts/cross_study_finallydb.py` now defaults to the
per-sample-normalised channel, and the GC-corrected channel is kept as
a reported variant (`--representation gc-corrected`) rather than
deleted. The artifacts that quote a
headline number have to be re-measured on the default channel before
they are quoted again; the artifacts that quote the corrected arm stay,
and are labelled with the artifact they come from. The
`c100_gc_corrected` channel and the `cn` channel carry different
information, so the cleanest reading is to report BOTH versions rather
than swap one for the other. Which one the project *stands behind* is a
separate question from which one is the default, and it is answered by
the transfer rather than by the in-cohort number.
