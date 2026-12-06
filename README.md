> **⚠️ Research software — not a medical test.** DeepCatch is **not** clinically validated, **not** a medical device, **not** FDA-approved and **not** production-ready. For methods research only — not a clinical assay, not for patient use.

---

# 🧬 DeepCatch — Open-Data cfDNA Methods Benchmark

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-green.svg)](https://www.python.org/)
![Tests](https://img.shields.io/badge/Tests-1221%20collected-blue)
[![Real-data CI](https://img.shields.io/badge/Real_data_CI-see%20results%2F-lightgrey)](results/)
[![Model Card](https://img.shields.io/badge/Model_Card-MODEL.md-blue)](MODEL.md)
[![Docs](https://img.shields.io/badge/Docs-rollroyces.github.io-blue)](https://rollroyces.github.io/deepcatch/)
[![Ultra-Early Readiness](https://img.shields.io/badge/Ultra--Early-Status-yellow)](ULTRA_EARLY_READINESS.md)

**DeepCatch is an open-source research framework for multi-cancer early detection (MCED) from cell-free DNA (cfDNA)** — the short fragments of DNA that cells shed into the bloodstream. It reads *how* those fragments are cut and where they land in the genome (fragmentomics), adds a mutation-panel channel and a methylation channel, and tests one question on public data: **does the cancer signal survive when the model is moved to a study it has never seen?**

**The honest answer so far: strong inside studies, partial across them, unproven in the clinic.**

| What was measured | Result (AUC) | In plain words |
|---|---:|---|
| Cancer vs healthy, 627 public plasma samples, cross-validated | **0.9684** | Inside the data it was built on, the model ranks a cancer sample above a healthy one about 97% of the time |
| A whole-genome study it never trained on (n=31) | **0.9444** | The signal does transfer to a new study |
| A second whole-genome study it never trained on (n=52) | **0.708** | …but not evenly |
| Leave-one-study-out: train on the 121-sample study, test on the 506-sample one | **0.6805** | Learning from one small study does not carry to the other. The reverse direction (506 → 121) is far stronger, so this number is about *which* study you learn from — both directions are in [`docs/CROSS_STUDY_LOSO.md`](docs/CROSS_STUDY_LOSO.md) |
| Labels shuffled — the "is there any signal at all?" control | **0.4460** | Scramble the labels and nothing is left, so the 0.9684 is not an artefact of the pipeline |

**What this is not:** a clinical assay, a screening test, or a validated product. Nothing here has been run on clinical plasma — every number comes from public research data (FinaleDB, TCGA, GEO), and each one traces to a committed JSON artifact you can check.

**Manuscripts:** [`paper.md`](paper.md) (JOSS format) · [`paper/METHODS_PAPER.md`](paper/METHODS_PAPER.md) (long-form methods) · [`paper/paper.tex`](paper/paper.tex) (preprint source, compiled by CI) — submission guide in [`paper/README.md`](paper/README.md).

---

## Start here

| You are… | Go to |
|---|---|
| New here, and want the five-minute version | [What it does](#what-it-does) → [What the numbers say](#what-the-numbers-say) → [What has been ruled out](#what-has-been-ruled-out) |
| A reviewer checking whether the claims hold | [Headline results](#headline-results) · [`docs/CROSS_STUDY_BENCHMARK.md`](docs/CROSS_STUDY_BENCHMARK.md) · [`docs/EXTERNAL_VALIDATION.md`](docs/EXTERNAL_VALIDATION.md) · [`MODEL.md`](MODEL.md) · [`REVIEWERS.md`](REVIEWERS.md) |
| Here to run it | [Installation](#installation) → [Quick start](#quick-start) → [`USAGE.md`](USAGE.md) |
| A wet-lab or clinical group with plasma samples | [Help wanted: plasma cohorts](#help-wanted-plasma-cohorts) |
| Looking for the paper or the citation | [`paper.md`](paper.md) · [`CITATION.cff`](CITATION.cff) · [License & citation](#license--citation) |
| Here for the code | [Repository structure](#repository-structure) · [`docs/MODULE_REFERENCE.md`](docs/MODULE_REFERENCE.md) · [Running tests](#running-tests) |

---

## What it does

| Channel | What it measures | What we know |
|---|---|---|
| **Fragmentomics** (the main channel) | How cfDNA fragments are cut and where they sit in the genome: 5 Mb / 100 kb bin ratios and coverage (DELFI), fragment-size distributions (FSD-196), nucleosome positioning, 4-mer end motifs | Pooled **AUC 0.9684** on 627 public samples; **0.9444** and **0.708** on two studies never trained on; **0.6805** leave-one-study-out |
| **Mutation panel** | 5,738 real TCGA-LUAD mutations, top-20 selected by CADD-predicted harmfulness, scored as a log-likelihood ratio | **AUC 0.921** at 0.1% ctDNA — an *in silico* spike-in dilution, not clinical plasma |
| **Methylation** | Per-CpG methylation decoded from public fragment files with FinaleMe | The extraction path runs end to end, and the channel is **measured to be a null** — see [What has been ruled out](#what-has-been-ruled-out) |
| **Fusion** | Combining the channels | A regularized late fusion reaches **0.9825** and a Bayesian model average **0.9650**; the neural encoder does not (0.554 against a 0.910 linear baseline) |
| **Longitudinal tracking** | A Bayesian Kalman filter across serial blood draws — the "Stage 2" of the proposed CET pipeline | Architecture only: synthetic data, and no serial clinical draws to evaluate it on |
| **Tissue of origin** | cfSort-style deconvolution over 29 tissues | Synthetic atlas only |

**The architectural proposal is a two-stage CET pipeline** (Capture → Enhance → Triage): Stage 1 fuses the modalities, Stage 2 tracks a patient across draws, and Triage compares the posterior against a threshold. Stage 1 now runs on real data; Stage 2 does not. Details in [`docs/V3_DESIGN.md`](docs/V3_DESIGN.md).

<details>
<summary>Technical detail: what each channel does, with flags and file paths</summary>

- **Multi-modal fragmentomics** — DELFI (5Mb / 100kb bin ratios), MFS, nucleosome positioning, FSD histograms, THEMIS 4-mer end-motif frequencies — fused into a per-sample ~70-feature vector.
- **Cross-study cancer detection** — pooled 5-seed × 5-fold OOF on open-data cfDNA (FinaleDB pubs 6 + 8, n=627 samples across 8 cancer types + healthy); `scripts/cross_study_finallydb.py` with `--gc-correction` (default) and `--include-motifs` flags.
- **External validation on never-trained public data** — train on FinaleDB pubs 6+8 (n=627), test on pubs 1/7/9 fetched from the public API + S3 (no IRB): **AUC 0.9444** [0.8731, 1.0] on pub 7 (WGS, n=31), 0.708 on pub 1 (WGS, n=52), 0.7385 pooled over the publications carrying both classes; the whole-exome publication transfers only partly (breast 0.6938, prostate 0.7127) — an assay-platform shift on top of a study shift.
- **Honest confound controls** — true-confound control (cancer=study A, healthy=study B) collapses to ~0.50 under per-study z-score harmonization; the permuted-label null is 0.446 and its *measured* null on this paired design is 0.4063 ± 0.1143 (not 0.5), so the control is read against the measured null rather than against chance.
- **Mutation-informed detection panel** — TCGA-derived panel of 5,738 LUAD mutations with CADD-PHRED-scored Top-K=20 selection; AUC 0.92 at 0.1% ctDNA on synthetic cfDNA dilution (spike-in, not clinical plasma).
- **Tumor-naive + mutation fusion** — naive average of fragmentomics + mutation channels reaches AUC 0.988 on the 627 cohort (a what-if pairing — the mutation channel is calibrated to AUC 0.92, not paired).
- **Late fusion that works at this sample size** — the neural encoder scores 0.554 on the honest paired cohort against an LR baseline of 0.910; a regularized late fusion reaches **0.9825 ± 0.0094** and a Bayesian model average **0.9650 ± 0.0089** on the same folds (`src/foundation/regularized_fusion.py`).
- **Longitudinal Bayes Kalman** — architecture-only (synthetic data, not plasma-validated); CET pipeline (Capture → Enhance → Triage) designed for serial quarterly draws.
- **Methylation extraction on real public data — and a measured null** — FinaleMe runs end-to-end on FinaleDB fragment files (frag → BAM → per-CpG matrix → WGBS prior → HMM decode). Scored on 31 real samples (pub 7, 18 colorectal / 13 liver-transplant) the decoded β summary reaches LOO AUC 0.9444 — *exactly* the AUC of the covered-CpG count and of the observations-per-CpG count alone; at the 103,863 loci where both arms have coverage, each tested on the samples that cover it, the median cancer-minus-control difference is exactly 0.0 (permutation p = 1.0). The public libraries are size-selected at ~300 bp and deliver 1.09 observations per CpG, so the digestion signature FinaleMe reads is absent. The extraction path works; **the channel is not a validated feature** — see [`docs/METHYLATION_PIPELINE.md`](docs/METHYLATION_PIPELINE.md).

</details>

---

## What the numbers say

**How to read the numbers below**

- **AUC** — 0.5 is a coin flip, 1.0 is perfect separation. An AUC of 0.9684 means: take one cancer sample and one healthy sample at random, and the model ranks the cancer one higher 96.8% of the time.
- **sens@99% spec** — "sensitivity at 99% specificity": of 100 healthy people, 1 is wrongly flagged; the number is the share of cancers caught at that setting. Screening tests live or die on this, not on AUC.
- **n=627** — 627 plasma samples from two public studies (FinaleDB publications 6 and 8), 8 cancer types plus healthy controls.
- **"Pooled OOF"** — out-of-fold predictions pooled across 5 seeds × 5 folds: every sample is scored by a model that never saw it, but the samples still come from the same two studies.

### Headline results

| Setting | Pooled AUC | Pooled sens@99% spec | Notes |
|---|---:|---:|---|
| **Baseline** (5-channel, no GC, no motifs) | 0.9770 ± 0.0013 | 0.785 | legacy number; GC-noise-inflated |
| **+ GC / mappability correction** (`--gc-correction`, default) | **0.9684 ± 0.0027** | 0.700 | honest baseline; removes known batch proxy |
| **+ 4-mer end motifs** (`--include-motifs`) | **0.9761 ± 0.0030** | — | +0.0077 over the GC-corrected baseline; the lift is larger once the GC-axis proxy is removed |
| **Shuffled-label null control** | **0.4460** | 0.0 | batch-and-fold-identity null floor (<0.55 = pass) |
| **True-confound control** (cancer=A, healthy=B, harmonized) | **0.484** | — | collapses to chance — signal IS cancer-vs-healthy |
| **True-confound, no harmonization** | 0.999 | — | batch-effect ceiling (negative control) |
| **External validation** (train 6+8 → test held-out pub 7, WGS) | **0.9444** [0.8731, 1.0] | 0.8731 | n=31, never trained on — [`docs/EXTERNAL_VALIDATION.md`](docs/EXTERNAL_VALIDATION.md) |
| *External, second WGS publication* (train 6+8 → test pub 1) | *0.708* [0.5148, 0.9012] | 0.5148 | n=52, 43 cancer / 9 controls, 13 tumour types |
| *External, whole-exome publication* (train 6+8 → test pub 9) | *0.6938 / 0.7127* | — | case-only cohort; assay shift (WES≠WGS) blunts the transfer |

All numbers from [`results/cross_study_finallydb*.json`](results/) and reproducible from [`scripts/cross_study_finallydb.py`](scripts/cross_study_finallydb.py). See also: [`docs/CROSS_STUDY_BENCHMARK.md`](docs/CROSS_STUDY_BENCHMARK.md), [`docs/CROSS_STUDY_BENCHMARK_GC_CORRECTED.md`](docs/CROSS_STUDY_BENCHMARK_GC_CORRECTED.md), [`docs/CROSS_STUDY_BENCHMARK_with_motifs.md`](docs/CROSS_STUDY_BENCHMARK_with_motifs.md).

> **Honest scope:** open-data cross-publication OOF on the same cohort that trained the model. **Not** an external validation cohort. **Not** clinical plasma. **Not** for clinical decision-making.

**Three things make this benchmark different from a single-cohort AUC**

- **Two independent confound controls *and* a real external cohort.** [`docs/CROSS_STUDY_BENCHMARK.md`](docs/CROSS_STUDY_BENCHMARK.md) shows the pooled 0.97 AUC survives per-study harmonization (true-confound AUC 0.50 vs no-harmonize AUC 0.999) — the signal is cancer, not batch. [`docs/EXTERNAL_VALIDATION.md`](docs/EXTERNAL_VALIDATION.md) then goes further: the model is trained on publications 6+8 and tested on publications it has never seen, reaching **0.9444** [0.8731, 1.0] on one held-out whole-genome publication and 0.708 [0.5148, 0.9012] on a second — and, just as importantly, *failing* (0.6569 sensitivity at the training threshold) on the held-out whole-exome one, which no internal cross-validation could have shown.
- **A GC-axis discovery (commit c782efc).** Legacy baseline 0.9770 was inflated ~0.009 by GC / mappability noise; adding `--gc-correction` (now default) yields the honest 0.9684 ± 0.003. [`docs/CROSS_STUDY_BENCHMARK_GC_CORRECTED.md`](docs/CROSS_STUDY_BENCHMARK_GC_CORRECTED.md) and `ablation.cast` walk through it.
- **Reproducible from one shell script, and the script checks itself.** `paper/REPRODUCE.sh` regenerates every §3 artifact and then *proves* the regenerated numbers match the committed ones (`scripts/reproduce_check.py` compares number by number, not file by file). Ablation artifacts are already committed as `results/cross_study_finallydb_*.json`. See [`paper/REPRODUCE.md`](paper/REPRODUCE.md) for the data the driver needs and how to point it at your own feature cache.

**Beyond the two main studies.** **Five further public plasma cohorts** have since been scored with this repository's own protocol and a confound control each: a ccRCC cohort (the ranking transfers), a colorectal cohort with a graded tumour fraction (the score tracks it), a hereditary-cancer screening cohort (the null is about the data, not the model), an end-motif cohort (the study structure dominates the class effect) and a treatment-response cohort (the cohort's structure is the collection centre, not the response). See [`docs/PUBLIC_DATA_SOURCES.md`](docs/PUBLIC_DATA_SOURCES.md) §6. Publication-by-publication readiness (FinaleDB API/S3 status) is in [`docs/PUBLICATION_READINESS.md`](docs/PUBLICATION_READINESS.md).

---

## What has been ruled out

A benchmark is only as useful as the things it has tried to break. These are the controls and the failures, in plain words.

| Check | Result | What it means |
|---|---:|---|
| **Shuffled labels** | AUC **0.4460** | Scramble cancer/healthy labels and the score collapses. The pipeline is not manufacturing a signal. |
| **True-confound control** (all cancers from study A, all healthy from study B) | AUC **0.484** after harmonization; **0.999** without | With harmonization the model cannot tell the studies apart, so the 0.9684 is cancer-vs-healthy and not batch. The 0.999 is what batch alone would give you. |
| **Measured null on the paired fusion design** | **0.4063 ± 0.1143** | On this design the null sits below 0.5, so the control is read against the measured null, not against chance. |
| **Held-out whole-exome study** | sensitivity **0.6569** at the training threshold | The transfer fails when the assay changes (WES ≠ WGS). Internal cross-validation could never have shown this. |
| **Methylation channel** | LOO AUC **0.9444** — identical to the coverage baseline; median difference **0.0** at **103,863** loci (p = 1.0) | The channel is measuring library preparation, not cancer. The extraction path works; the feature does not. |
| **Hereditary-cancer screening cohort** (99 plasma samples) | cross-cohort AUC **0.4506**; a model fitted *inside* that cohort reaches **0.5465** | A low-burden screening cohort carries no class signal in these channels at all. That is a statement about the data. |
| **Bisulfite-free (FRAGMA-style) ablation** | all three fusion modes score **0.9444**; depth-matched, the covered-CpG count is **0.5000** while observation depth carries **0.9444** | The cleavage-inferred channel reproduces the explicit one — because on this cohort both are library detectors. |
| **Neural foundation encoder** | **0.554** against a **0.910** logistic-regression baseline | The deep encoder overfits at this sample size. It is not ready; the fusion layer around it is. |

---

## The manuscript's figures

Both figures are the manuscript's, drawn at the size they are printed — 8-pt type at 300 DPI — and read from the committed artifacts. No number in them is drawn by hand, and both can be redrawn without re-running the validation.

**Figure 1 — the mutation panel against ctDNA tumour fraction.** Detection AUC against tumour fraction for 20 real TCGA-LUAD patients (5 seeds, mean ± s.d. over seeds). The panel LLR separates completely at TF ≥ 1% and keeps AUC 0.921 at 0.1%; the variant caller needs 10% to saturate, and the called-variant count on its own stays near chance (0.55–0.73).

![Detection AUC against ctDNA tumour fraction](results/real_tcga_performance.png)

**Figure 2 — the cross-study fragmentomics channel on the open-data cohort** (FinaleDB publications 6+8, n=627 with features, GC-corrected). (a) Pooled out-of-fold AUC per seed: the GC-corrected, per-publication harmonised pipeline (0.9684) against the same run without the per-publication z-score harmonisation (0.9567); points are individual seeds and the bar their mean. The run without the GC correction is the legacy one and gives 0.9770. (b) Pooled sensitivity at three fixed specificity levels. (c) The same for the five largest cancers.

![Cross-study fragmentomics performance on the open-data cohort](docs/figures/paper_crossstudy.png)

```bash
python3 real_tcga_validation.py --plot-only   # → results/real_tcga_performance.png
python3 scripts/plot_figures.py               # → docs/figures/*.png
```

---

## Help wanted: plasma cohorts

**This project has the analysis pipeline; it does not have the clinical plasma.** Everything published here runs on public data (FinaleDB, TCGA, GEO) and therefore cannot say anything about performance as a *clinical assay*. If you run cfDNA sequencing and have a cohort with cancer/control labels, **you are exactly the collaborator this project needs** — and the analysis side is already built, validated and open source.

What is already in place, so a collaboration starts from a working baseline rather than from scratch:

| Piece | State |
|---|---|
| 5-channel DELFI feature extractor (5 Mb / 100 kb ratios + coverage, FSD-196) | ready, self-contained (`src/fragmentomics/finale_features.py`) |
| Cross-study benchmark with per-study harmonization and two confound controls | ready (`scripts/cross_study_finallydb.py`) |
| Leave-one-study-out transfer measurement | ready (`scripts/cross_study_loso.py`) |
| Public external-cohort fetcher (no IRB, no data-use agreement) | ready (`scripts/fetch_external_cohort.py`) |
| Mutation-panel LLR with CADD / AlphaMissense weighting | ready (real TCGA-LUAD, AUC 0.921 @ 0.1% ctDNA) |
| Regularized late fusion / Bayesian model averaging | ready (`src/foundation/regularized_fusion.py`) |

**What a collaborator contributes**: the cohort (plasma + labels + stage), and the clinical interpretation. **What we contribute**: feature extraction, harmonization, the statistical protocol (DeLong CIs, sens@spec grids, PPV at screening prevalence, leave-one-cohort-out), and the code.

**One measured thing that sharpens the ask.** We have now scored a real hereditary-cancer screening cohort (99 plasma samples, Zenodo 10.5281/zenodo.15109495) and found that its cancer/control labels carry **no class signal in these channels at all** (cross-cohort AUC 0.4506, CI95 [0.3343, 0.5669]): a model fitted and cross-validated *inside* that cohort reaches AUC 0.5465, CI95 [0.4319, 0.6612] (`results/external_cohort_zenodo_phts.json`). The effect the depositor published is there, but only in the arm with the highest tumour burden (short/long ratio, AUC 0.6455, CI95 [0.5008, 0.7901]). So a low-burden screening cohort is not what this project needs — a cohort with **graded tumour burden** is, because that is the axis the signal actually follows. Every cohort we score now carries the same control, so a null is readable as "the data has no signal" rather than "the model does not transfer".

Scope that would be useful, in order of what unblocks the most:

1. **Plasma with a tumour-burden axis** — ctDNA concentration / tumour fraction per sample, or stage. This is what makes a cohort informative; a binary label in a low-burden population is not.
2. **Unpaired plasma, cancer + non-cancer** (any tumour type) — enough to run the same external-validation protocol as the public cohort.
3. **Serial draws** (the same patient over time) — this is what the longitudinal Stage-2 tracker cannot be evaluated on at all right now.
4. **Stage I vs late-stage labels** — the stage breakdown is implemented and waiting for data.
5. **Matched tumour tissue** — enables tumour-specific fragmentomics instead of tumour-agnostic ones.

Everything is MIT-licensed and every number in the repository traces to a committed JSON artifact, so a collaborator can audit the analysis end to end before deciding anything. See [`TEAM.md`](TEAM.md) §2 for the contribution model, [`CONTRIBUTING.md`](CONTRIBUTING.md) for how to set the project up, run the tests and bring a cohort in, and [`docs/PRODUCTION_ROADMAP.md`](docs/PRODUCTION_ROADMAP.md) for the validation plan.

**How to reach us**: open a *External cohort validation (collaboration)* issue — the template asks for cohort metadata only, so no patient data ever has to leave your institution. Questions about the analysis itself are better in [Discussions](https://github.com/rollroyces/deepcatch/discussions). Code contributions are governed by [`CONTRIBUTING.md`](CONTRIBUTING.md) and [`CODE_OF_CONDUCT.md`](CODE_OF_CONDUCT.md).

---

## Demo (3 real browser recordings)

Three real GUI demos recorded with browser automation — every frame is a real screenshot taken with `browser_exec` (real Chromium driving the actual public sites, the actual JupyterLab instance, and the actual FastAPI server). No terminal playback needed, no JS dependencies, no fabricated slides. The notebook demo renders the committed `docs/figures/` plots inline; the webapp demo shows the live FastAPI Swagger UI for `POST /predict` and the JSON it returned.

> **Demo invariant:** every number you'll see in the recordings (and in the headline table below) is reproducible from `scripts/` and committed JSON. No fabricated numbers. No clinical interpretation.

| # | Recording | What it shows | Watch |
|---|---|---|---|
| 1 | GitHub + docs site walkthrough (~21s) | Real Chromium driving `github.com/rollroyces/deepcatch` and the deployed docs site | [▶ WebM](docs/demo/install_demo.webm) · [MP4](docs/demo/install_demo.mp4) · [GIF](docs/demo/install_demo.gif) |
| 2 | Notebook analysis with inline plots (~24s) | `notebooks/deepcatch_quickstart.ipynb` running against `src/fragmentomics`, recorded live in JupyterLab | [▶ WebM](docs/demo/notebook_demo.webm) · [MP4](docs/demo/notebook_demo.mp4) · [GIF](docs/demo/notebook_demo.gif) |
| 3 | Web app + Swagger UI (~18s) | A real `uvicorn api.main:app` server: `POST /predict` executed in Swagger UI, with the JSON it returned | [▶ WebM](docs/demo/webapp_demo.webm) · [MP4](docs/demo/webapp_demo.mp4) · [GIF](docs/demo/webapp_demo.gif) |

> **All 3 videos are compilations of real `browser_exec` screenshots** (real Chromium instances) — not fabricated slide-deck mockups. The original terminal asciicasts are preserved under [`docs/demo/terminal/`](docs/demo/terminal/) for reference.

<details>
<summary>What each recording contains, frame by frame</summary>

**1. GitHub + docs site walkthrough (~21s)**

`browser_exec` navigated to `github.com/rollroyces/deepcatch` and to `rollroyces.github.io/deepcatch/` and captured screenshots of the repo landing, README install section, file listing, languages stats, and the deployed docs landing page. Compiled into a WebM.

[![Watch the GitHub + docs walkthrough (~21s)](docs/demo/install_demo_thumb.png)](docs/demo/install_demo.webm)

**2. Notebook analysis with inline plots (~24s)**

The new `notebooks/deepcatch_quickstart.ipynb` runs against the repository's own `src/fragmentomics` package (it puts `../src` on the path itself) — fragment-length synthesis, FSI computation, 5-mer end motif frequencies, plus the four committed benchmark figures. A test executes the notebook's cells, so it cannot quietly stop working. Recorded live in JupyterLab on `127.0.0.1:8889`.

[![Watch the Jupyter notebook walkthrough (~24s)](docs/demo/notebook_demo_thumb.png)](docs/demo/notebook_demo.webm)

**3. Web app + Swagger UI (~18s)**

Real `uvicorn api.main:app` server on `127.0.0.1:8000`. The recording shows Swagger UI's `/predict` operation expanded, "Try it out" → editable JSON body → "Execute" → the actual server response (classical MDS + neural probability + Integrated-Gradients top motifs).

[![Watch the FastAPI Swagger UI walkthrough (~18s)](docs/demo/webapp_demo_thumb.png)](docs/demo/webapp_demo.webm)

</details>

---

## Architecture

The 5-channel fragmentomics pipeline, from sequencing reads to a cross-validated score:

```mermaid
flowchart LR
    BAM[("BAM / FASTQ<br/>(FinaleDB WGS)")]
    subgraph S1["5-channel profile"]
        M1["5Mb ratio<br/>(DELFI 631 bins)"]
        M2["5Mb coverage"]
        M3["100kb ratio"]
        M4["100kb counts"]
        M5["FSD 5bp histogram<br/>(196 bins)"]
    end
    subgraph S2["Optional channels"]
        M6["256-dim 4-mer motifs<br/>(--include-motifs)"]
        M7["GC / mappability correction<br/>(--gc-correction, default)"]
    end
    subgraph S3["Classifier"]
        LR["LogisticRegression<br/>PCA n=200<br/>per-publication z-score harmonization"]
        OOF["5-seed × 5-fold pooled OOF"]
    end
    BAM --> S1
    S1 --> M6
    S1 --> M7
    S1 --> LR
    LR --> OOF
    classDef mod fill:#fff8c5,stroke:#bf8700
    classDef clf fill:#dafbe1,stroke:#1a7f37
    class M1,M2,M3,M4,M5,M6,M7 mod
    class LR,OOF clf
```

**Two-stage CET** (Capture → Enhance → Triage) is the architectural proposal: Stage 1 fuses modalities through a Transformer; Stage 2 applies a Bayesian Kalman filter across serial draws; Triage compares the posterior to τ. The Stage-1 fusion layer now runs on real data (late fusion and Bayesian model averaging, §3.1.1 of the manuscript), and the methylation β values can be imputed from real public fragment files — but the CET Stage-2 tracker in `src/longitudinal/` is still **architecture-only on synthetic data** (see [`docs/V3_DESIGN.md`](docs/V3_DESIGN.md)), and no serial clinical draws are available to evaluate it on.

---

## Installation

DeepCatch is **two repositories and one data step**. The headline
numbers come from a feature cache that lives in the *companion pipeline
repository*, and that cache is in **neither** repository — it is
rebuilt from the public FinaleDB API, so nothing has to be downloaded
by hand and no credentials are needed.

```bash
# 1. The companion pipeline — do this FIRST. DeepCatch's scripts import
#    its feature loader and its per-study harmoniser, and it is where
#    the feature cache is built.
git clone https://github.com/rollroyces/cfdna-fragmentomics-pipeline
cd cfdna-fragmentomics-pipeline
python3.11 -m venv .venv && source .venv/bin/activate   # Windows: use WSL2
pip install -e .

# 2. Materialise the feature cache (~600 MB for 627 samples; the raw
#    downloads are ~100 GB and are deleted as they are processed).
#    This is the one long step.
python run_cross_study.py --parallel 8 --max-mb 500

# 3. DeepCatch itself.
cd ../deepcatch
python3.11 -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"   # editable install + CLI entry points; [dev] adds pytest
```

The `dev` extra adds `pytest` (plus `pytest-cov` and `mypy`); the runtime
on its own is `pip install -e .`. **The test commands below need the
extra** — the base install does not bring `pytest`, so `pytest -q` on a
runtime-only install fails with `No module named pytest`.

With the two repositories cloned side by side, every script and the
reproduction driver find the cache, the labels and the sister pipeline
without any further configuration. [`USAGE.md`](USAGE.md) has the full
sequence with the platform notes; [`paper/REPRODUCE.md`](paper/REPRODUCE.md)
documents the one-command reproduction; and
[`docs/PUBLIC_DATA_SOURCES.md`](docs/PUBLIC_DATA_SOURCES.md) lists the
public archives every number comes from. What each channel needs as input
is tabulated in [`docs/DATA_REQUIREMENTS.md`](docs/DATA_REQUIREMENTS.md).

**Dependencies:** the runtime install brings NumPy, SciPy, scikit-learn,
pandas, matplotlib, seaborn, requests and tqdm — nothing to install by
hand. `statsmodels` is **optional**: it provides the LOWESS smoothing for
the library's GC correction, and without it that correction falls back to
a quadratic regression. The published cross-study numbers do not depend on
it: their GC-corrected channel is a committed artifact
(`scripts/gc_correction.py`), not a smoothing computed at run time.

**Optional** — deep learning (GNN, foundation, tissue deconv), BAM/FASTQ:
```bash
pip install "torch>=2.0.0" torch-geometric pysam
```

**Docker** (runs the bioinformatics validation suite, not the pipeline —
the pipeline runs from the repository):
```bash
docker build -t deepcatch:latest .
# Mount a directory of your own: the suite writes into /app/results, and
# mounting the repository's results/ would replace the published artifacts.
mkdir -p /tmp/deepcatch-docker-results
docker run --rm -v /tmp/deepcatch-docker-results:/app/results deepcatch:latest
```

**Importing the library:** the installed distribution is `deepcatch`, and
its modules are importable under their repository path — `from
src.fragmentomics import ...` — while the CLI entry points
(`deepcatch-tumornaive`, `deepcatch-fusion`, `deepcatch-decisioncurve`)
are installed as commands. Inside the repository the same modules are
usually imported with `src/` on `sys.path`, as `fragmentomics`,
`foundation`, `methylation_gnn` and so on.

Validate the install:
```bash
env -u PYTHONPATH ./.venv/bin/python -m pytest test/test_publication_readiness.py -m "not slow" -q
# → 16 passed
```

---

## Quick start

### A. 5-channel fragmentomics (CPU, <2 min)

```python
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score

# 5-channel feature matrix — see scripts/cross_study_finallydb.py for the loader
X = np.load("features_5channel.npy")           # shape (n_samples, ~63246)
y = np.load("labels.npy")                       # 1 = cancer, 0 = healthy
X = X[:, X.std(0) > 1e-8][:, :200]              # top-200 variance bins

aucs = []
for tr, te in StratifiedKFold(5, shuffle=True, random_state=42).split(X, y):
    sc = StandardScaler().fit(X[tr])
    clf = LogisticRegression(max_iter=2000).fit(sc.transform(X[tr]), y[tr])
    p = clf.predict_proba(sc.transform(X[te]))[:, 1]
    aucs.append(roc_auc_score(y[te], p))
print(f"AUC {np.mean(aucs):.4f} ± {np.std(aucs):.4f}")
```

### B. Cross-study benchmark CLI (the headline number)

Needs the feature cache from Installation step 2.

```bash
# Production run (5 seeds × 5 folds, ~5 min on 627 samples)
env -u PYTHONPATH ./.venv/bin/python scripts/cross_study_finallydb.py \
    --publications 6 8 --seeds 42 13 7 99 1234 \
    --include-motifs \
    --out-json results/cross_study_finallydb.json \
    --out-md    docs/CROSS_STUDY_BENCHMARK.md

# Sanity check (shuffled-label null)
env -u PYTHONPATH ./.venv/bin/python scripts/cross_study_finallydb_shuffled_control.py --seeds 3

# Ablations — cache alternate settings
env -u PYTHONPATH ./.venv/bin/python scripts/cross_study_finallydb.py \
    --publications 6 8 --seeds 5 --gc-correction \
    --out-json results/cross_study_finallydb_gc_corrected.json
```

### C. Foundation model + multi-modal fusion

```python
from src.foundation import FoundationDownstream

modalities = {
    "frag_basic":    np.load("frag_basic.npy"),    # (N, 4)
    "frag_enhanced": np.load("frag_enhanced.npy"), # (N, 44)
    "cnv":           np.load("cnv.npy"),           # (N, 6)
    "sero":          np.load("sero.npy"),          # (N, 4)
    "gnn":           np.load("gnn.npy"),           # (N, 1)
    "tissue":        np.load("tissue.npy"),        # (N, 24)
}
y = np.load("labels.npy")
fusion = FoundationDownstream(pretrained=False)
fusion.fit(modalities, y, n_epochs=50, batch_size=32)
proba = fusion.predict_proba(modalities)   # shape (N, 2)
```

### D. Tumor-naive + mutation-informed fusion

See [`docs/FUSION_ISOTONIC.md`](docs/FUSION_ISOTONIC.md) for the tumor-naive + fusion result and `scripts/cross_study_finallydb.py --include-motifs` to reproduce the cross-study benchmark. Headline: naive average of fragmentomics + a calibrated mutation channel reaches AUC **0.9884 ± 0.0010** on the 627 cohort over 10 seeds (paired-t p < 0.0001). The mutation channel is calibrated, not paired — honest what-if experiment.

### E. Reproduce everything

```bash
bash paper/REPRODUCE.sh    # re-runs every §3 artifact, regenerates all docs/*.md
bash paper/REPRODUCE.sh --quick   # 3 seeds, scratch output, the repo is untouched
```

---

## Research components

Three pieces of work sit alongside the main benchmark. Each is summarised here; the full write-ups are linked.

### Bisulfite-free ablation (FRAGMA-inspired)

**The idea:** a methylated CpG is protected from the nuclease that makes cfDNA fragments, so the fragment ends carry a trace of methylation — which could be read instead of running a bisulfite assay.

**What was measured:** all three fusion modes (full multi-modal, bisulfite-free, no-methylation baseline) score an AUROC of **0.9444** on the repository's own 31-sample FinaleMe cohort, and that number is a library-preparation confound, not a tumour signal. So the ablation measured the **equivalence** of the cleavage-inferred channel and the explicit one — not an accuracy. Full write-up: [`docs/FRAGMA_ABLATION.md`](docs/FRAGMA_ABLATION.md).

<details>
<summary>Full detail: the pipeline, the engineering benchmarks and the limitations</summary>

A methylated CpG is protected from the nuclease that makes cfDNA
fragments, so a CpG that was *not* methylated is cut and one that
*was* is cut less. The fragment ends therefore carry a signal that
methylation leaves behind — and that signal can be read in place of a
bisulfite assay, which is the translational point: the bisulfite step is
a chemical conversion of the whole sample, with its own cost and its
own failure modes, and low-pass WGS is where that cost is felt first.

`src/fragma_ablation/` turns that idea into a pipeline: it counts the
fragment 5' ends in an 11-nt window around every CpG's cytosine,
simulates lower sequencing depths by keeping whole fragments, and
trains a small encoder to predict a CpG's methylation from the cleavage
profile and its local sequence. The runner then scores three fusion
modes against each other — **full multi-modal** (explicit bisulfite
methylation), **bisulfite-free** (cleavage-inferred methylation), and a
**no-methylation baseline** — at four simulated depths with both
encoders, under **patient-grouped** folds, with every mode scored on the
same out-of-fold samples so the comparison between them is paired.

The extractor reads a gzipped BED/TSV fragment file, a Parquet fragment
table or a BAM of fragment reads. A BAM counts **both** ends of every
fragment, where a text file lists one row per fragment and counts the
one end that row records — the two are different measurements, and the
readers are checked against each other rather than assumed to agree
([`docs/FRAGMA_ABLATION.md`](docs/FRAGMA_ABLATION.md) §3b).

**Engineering benchmarks** (measured on this machine, on the
repositories' own files; the wall-clock, the throughput and the peak RSS
are written into the output file so the numbers can be checked):

| cohort | file | build | chrom | fragments | wall clock | throughput | peak RSS |
|---|---|---|---|---|---|---|---|
| SAUNA | `SeCT-20_hg38.frag.tsv.bgz` | hg38 | chr21 | 191,846,237 | 41.9 s | 4.58 M frag/s | 845 MiB |
| PHTS | `CCF00016-01-001.hg19.frag.bed.gz` | hg19 | chr21 | 2,833,699 | 2.5 s | 1.13 M frag/s | 690 MiB |

```bash
# the cleavage profiles for one chromosome (.bed.gz, .parquet or .bam)
python3 -m src.fragma_ablation.cleavage_extractor \
  --frag-file <fragments>.bed.gz --reference <genome>.fa \
  --build hg19 --chrom chr21 --out-npz <profiles>.npz

# the depth simulation: whole fragments, seeded, nested across depths
python3 -m src.fragma_ablation.downsample \
  --frag-file <fragments>.bed.gz --out-dir <downsampled>/ \
  --coverage 1.0 0.5 0.2 0.1 --seed 42 --build hg19

# the pipeline's end-to-end check (synthetic; writes nothing to results/)
python3 -m src.fragma_ablation.run_ablation --smoke-test
```

**Validation scope and limitations.** The ablation *was* run, on this
repository's own 31-sample FinaleMe bisulfite cohort (18 colorectal
cancer, 13 liver-transplant controls), leave-one-out with the
cleavage-inferred channel cross-fitted inside every fold. All three
fusion modes score an AUROC of **0.9444** — and that number is a
library-preparation confound, not a tumour signal. Depth-matched, the
covered-CpG count is neutralised (**0.5000**) while the observation
depth carries the separation (**0.9444**); a depth sweep from 1.0x to
0.1x, with the features re-extracted at every depth, moves no mode by
more than 0.0085; and the one sample whose library looks like the
controls' is misranked by every mode in both encoders. So what the
ablation measured is the **equivalence** of the cleavage-inferred
channel and the explicit one — not an accuracy: the cleavage-inferred
channel reproduces the explicit channel's own score because, on this
cohort, both of them are library detectors.

The cohorts that *are* available are public and heterogeneous —
different library preparations, depths, cancer types and label
assignments — and the cleavage signal is sensitive to exactly those
things. The pipeline is therefore architected for **zero-leakage
validation on uniformly processed clinical cfDNA datasets** —
patient-grouped folds, the same out-of-fold samples for every mode, the
depth matched between channels — and it has **not** been validated on
such a dataset, because none is available here. Clinical validation on
real plasma cfDNA remains the essential next step.

Full write-up, including the two conventions that would silently shift
every number by one base and how the reverse-strand CpG index is
checked against the repository's own: [`docs/FRAGMA_ABLATION.md`](docs/FRAGMA_ABLATION.md).

</details>

### Ultra-early readiness — what's ready today

> **Bottom line:** the **fragmentomics cross-study pipeline is ready** to publish a Stage I vs late-stage honest number on the open-data cohort (n=627, pooled AUC 0.968 ± 0.003 with GC correction, permuted-label null 0.446, true-confound collapse to 0.484) — and it has now been validated externally on publications never used in training (AUC 0.9444 on the held-out WGS publication, 0.708 on a second, [`docs/EXTERNAL_VALIDATION.md`](docs/EXTERNAL_VALIDATION.md)). The **panel-LLR ultra-low-VAF detector is ready** as an *in silico* benchmark at 0.1% ctDNA (AUC 0.921, sens@99% 0.49). The **neural foundation encoder is not** — 0.554 ± 0.005 vs LR baseline 0.910 — but the **fusion layer itself is**: a regularized late fusion reaches 0.9825 ± 0.0094 on the same folds, and the readiness check now reads that artifact rather than a hard-coded number.
>
> **Read the full readiness report:** [`ULTRA_EARLY_READINESS.md`](ULTRA_EARLY_READINESS.md) — every claim ties to a `results/*.json` artifact, no fabricated numbers.

The single-source CLI `python scripts/ultraearly_readiness.py` produces both `results/ultraearly_readiness.json` and `docs/ULTRA_EARLY_READINESS_AUTO.md` from the cached JSON artifacts. It reports per-check verdicts (`ready` / `not_ready` / `gap`) and refuses to invent anything that isn't in the artifacts.

The `scripts/per_cancer_sens_at_spec.py` CLI now emits:
- **Screening-grade grid:** sens@95% / 98% / 99% / **99.5% / 99.9%** spec (the 99.5/99.9 are the NHS-Galleri / CancerSEEK screening specificity targets)
- **Stage I / LATE / UNKNOWN breakdown** under `stage_breakdown` when the input TSV has a `stage` column (or `--include-stage-breakdown` for the synthetic smoke)

The 5-channel + 4-mer pooled fragmentomics benchmark + the per-cancer sens@spec grid are what carries the **open-data + synthetic-fixture** ultra-early signal today. **Real-plasma validation is the binding constraint** and is the first item in [`NEXT_STEPS.md` §3](./NEXT_STEPS.md).

### Low-cost triage layer (research component)

> **Bottom line:** a **gate** in front of the expensive confirmatory test, driven by **one draw of blood** — a CBC ($8 to the lab under the 2026 US Medicare fee schedule; **free** for eligible persons in Hong Kong's public system), with a CMP on the same venipuncture as the optional second draw. It is **not** a replacement for a multi-cancer early detection test, and it does not claim to be: a CBC-based screen reaches AUC 0.77 for colorectal cancer and 0.64 for breast cancer in the published cohorts. It is worth building because it is two orders of magnitude cheaper per case, and because on the one public cohort where the cfDNA channel **fails** (PHTS, transferred AUC 0.4506) a routine-chemistry panel would carry more signal than the expensive test.
>
> **Read the full write-up:** [`docs/TRIAGE_PANEL.md`](docs/TRIAGE_PANEL.md) — architecture, the cost-to-information ranking, the evidence behind the panel choice, and the measured tier-0 baseline; the real-cohort results are in [`docs/NHANES_BLOOD_PANEL.md`](docs/NHANES_BLOOD_PANEL.md).

```bash
# The end-to-end path on a cohort with blood chemistry (one row per sample).
python -m src.triage.cli --cohort data/<your_blood_panel>.tsv --seeds 5 \
    --out results/triage_report.json

# The cost-to-information ranking on its own.
python -c "import json, sys; sys.path.insert(0, '.'); \
from src.triage.cascade import recommend_panel; \
print(json.dumps(recommend_panel()['ranking'], indent=2))"
```

Every prediction carries a calibrated probability, a **confidence score that is checked against outcomes on every fit** (`confidence_gate` — a pass/fail with the per-bin evidence), a conformal prediction set, an out-of-distribution flag, and a `review_required` boolean. An **absent blood panel selects the shallower model** rather than being zero-filled into a deeper one.

**The binding constraint is data, not code:** the repository's cohorts carry sequencing features and clinical annotations but **no blood chemistry**, so the feature-selection step cannot yet be run on this project's own data. The field contract for the missing columns is [`data/TRIAGE_BLOOD_PANEL_REQUEST.md`](data/TRIAGE_BLOOD_PANEL_REQUEST.md).

---

## Running tests

```bash
# Fast-path test gate (matches CI badge)
env -u PYTHONPATH ./.venv/bin/python -m pytest \
    test/ src/foundation/test_integration.py \
    -m "not slow" --tb=line -q
# → 991 passed, 32 skipped, 13 deselected (slow real-data smoke)
#   Without torch -- the runtime + dev install -- the deep-learning
#   module is skipped instead: 901 passed, 81 skipped, 2 deselected.

# Full per-module discovery
env -u PYTHONPATH ./.venv/bin/python -m pytest src/ -m "not slow"
# → 228 collected (217 run, 11 deselected as slow)

# Biomedical-review regression tests
env -u PYTHONPATH ./.venv/bin/python -m pytest test/test_biomedical_review_fixes.py -v

# Real-data foundation smoke (TCGA-LUAD panel-LLR; requires validation/tcga/tcga_cache/)
env -u PYTHONPATH ./.venv/bin/python scripts/foundation_real_smoke.py \
    --out results/foundation_real_smoke.json
```

**Test coverage by suite** (verified at HEAD):

| Module | Tests | Status |
|---|---:|---|
| `test/test_publication_readiness.py` | 16 | ✅ all passing |
| `test/test_biomedical_review_fixes.py` | 37 | ✅ all passing |
| `test/test_foundation_smoke.py` | 8 | ✅ all passing |
| `test/test_label_control.py` | 17 | ✅ all passing |
| `test/test_public_tree_has_no_personal_contact.py` | 3 | ✅ all passing |
| `src/foundation/test_integration.py` | 43 | ✅ all passing |
| `test/test_ultrasensitive/` | 8 | ✅ all passing |
| `test/test_methylation/` | 6 | ✅ all passing |
| `test/test_triage_registry.py` | 12 | ✅ all passing |
| `test/test_triage_features.py` | 14 | ✅ all passing |
| `test/test_triage_model.py` | 19 | ✅ all passing |
| `test/test_triage_cascade.py` | 15 | ✅ all passing |
| Full `src/` discovery | 228 collected | ✅ 217 run, 11 deselected (slow) |
| **Combined fast-path gate** | **1036 collected** | **991 passed + 32 skipped + 13 deselected** |

The 13 deselected tests are the slow real-data foundation smoke and per-study harmonization checks. Eleven of them live in `src/foundation/test_integration.py` and run in the deep-learning job of `validate.yml`, which does not deselect them. The other two — `test/test_cross_study_per_cancer_integration.py` and `test/test_load5_with_motifs.py` — need the companion repository's extracted feature cache, which CI does not have; they are deselected here and run only where that cache is present.

**The biomedical review fixes** behind `test/test_biomedical_review_fixes.py` are listed in [`docs/BIOMEDICAL_REVIEW_FIXES.md`](docs/BIOMEDICAL_REVIEW_FIXES.md).

---

## Repository structure

```
deepcatch/
├── README.md                     # This file
├── LICENSE                       # MIT
├── CITATION.cff                  # Academic citation metadata
├── pyproject.toml                # Editable install + CLI entry points
├── Dockerfile
├── src/                          # Core library
│   ├── fragmentomics/            # DELFI / MFS / nucleosome / THEMIS / FSD
│   ├── methylation_gnn/          # GATv2 graph attention (real beta, synthetic topology)
│   ├── tissue_deconv/            # cfSort-style DNN
│   ├── foundation/               # MultiModalEncoder + FoundationDownstream
│   ├── multimodal_fusion/        # CrossAttention / EarlyLate / GCN (PyTorch)
│   ├── priming/                  # PK/PD priming agents
│   ├── clinical/                 # ClinicalReportGenerator
│   ├── longitudinal/             # Bayesian Kalman (Stage 2)
│   ├── ensemble/                 # MAML meta-learning
│   ├── synthetic_data/           # MultiModalDataGenerator, TissueAtlas
│   ├── variant_calling/          # Bayesian + contrastive DL
│   ├── fragma_ablation/         # CpG cleavage -> methylation (FRAGMA-style)
│   └── preprocessing/            # CHIP filter
├── scripts/                      # CLI entry points (cross_study_finallydb.py, etc.)
├── validation/                   # Statistical validation suite
│   ├── py/                       # Python validation modules (11)
│   ├── tcga/                     # TCGA data loaders + validators
│   └── *.py                      # Bioinformatics-grade modules
├── test/                         # 68 test files (923 fast-path tests)
├── results/                      # Cached JSON + 4 figures + ablation artifacts
├── paper/                        # LaTeX manuscript + REPRODUCE.sh
├── docs/                         # 30+ docs + 4 figures + 3 demo WebM/MP4/GIF (real browser_exec recordings) + terminal asciicasts
└── review/                       # Peer review history
```

What each module under `src/` does, and where its deep documentation lives: [`docs/MODULE_REFERENCE.md`](docs/MODULE_REFERENCE.md).

---

## Documentation

| Document | What it is for |
|---|---|
| [`MODEL.md`](MODEL.md) | Model card: intended use, training data, performance, ethical considerations, limitations |
| [`USAGE.md`](USAGE.md) | 30-second TL;DR, install, common workflows, CLI reference, troubleshooting |
| [`RESULTS.md`](RESULTS.md) | Consolidated research summary (DeepCatch + cfdna-fragmentomics-pipeline sister repo) |
| [`REVIEWERS.md`](REVIEWERS.md) | Review notes for expert reviewers |
| [`TEAM.md`](TEAM.md) | Who's involved, open roles, governance |
| [`ULTRA_EARLY_READINESS.md`](ULTRA_EARLY_READINESS.md) | Single-source readiness doc for ultra-early cancer signaling (every claim ties to a `results/*.json` artifact) |
| [`paper/paper.tex`](paper/paper.tex) | Research paper (preprint source; the compiled PDF is [paper/biorxiv_submission_v2.6.2.pdf](paper/biorxiv_submission_v2.6.2.pdf)) |
| [`paper/REPRODUCE.sh`](paper/REPRODUCE.sh) | One-command reproduction of every §3 artifact |
| [`docs/`](docs/) | 30+ deep-dive docs (CADD / CROSS_PLATFORM_BENCHMARK / CROSS_STUDY_BENCHMARK* / FUSION_ISOTONIC / V3_DESIGN / etc.) |
| [`docs/MODULE_REFERENCE.md`](docs/MODULE_REFERENCE.md) | What each `src/` module does, and its deep docs |
| [`docs/DATA_REQUIREMENTS.md`](docs/DATA_REQUIREMENTS.md) | What data each channel needs, and where it comes from |
| [`docs/BIOMEDICAL_REVIEW_FIXES.md`](docs/BIOMEDICAL_REVIEW_FIXES.md) | The 9 classes of biomedical-review fixes and their 37 regression tests |

---

## Release history

<details>
<summary>Recent additions, commit by commit</summary>

| Commit | What changed |
|---|---|
| **v2.6.2** (2026-12-03) | **The manuscript's figures are drawn at the size they are printed** -- the main figure had an empty left-hand panel under a caption that described curves it had never drawn, and it now shows what the artifact holds: the panel LLR, the variant caller and the called-variant count on its own · every figure was authored at eleven inches and scaled down to three or four in the paper, so a 10-point label printed as a 3-point one; they are now drawn at their printed size with 8-point type at 300 DPI · the cross-study figure is one three-panel image across the text block instead of two side-by-side images, and the specificity levels are one hue in three shades rather than a green next to a red · no number moved: every figure is still read from the same committed artifacts, and the panel figure is redrawn by a new `real_tcga_validation.py --plot-only` mode · |
| **v2.6.1** (2026-12-03) | **The CI caught a torch-free import that the reproducibility fix had broken** -- the repository's stub torch, which stands in for PyTorch on a machine without it, did not carry the `Sampler` that the FRAGMA trainer's sampler subclasses, so the encoder module raised ImportError there and the core-tests job -- the one that installs no PyTorch -- went red · the stub now answers `Sampler[int]` with itself, and the torch-free import test blocks the `torch` import outright, the way the CI's core job is, and asserts that the FRAGMA encoder module imports against that stub · the release this one replaces carried a red CI at its tag, so the archive the preprint cites is this one · |
| **v2.6.0** (2026-12-03) | **The ablation's numbers are reproducible, and the extractor reads a BAM** -- the encoder's initial weights are now seeded, so two runs of the same command give the same numbers (the smoke test used to move by 0.007 of AUROC between two runs of the same code), and the runner draws one permutation per epoch, so its worker count is real rather than decorative · the cleavage extractor reads a gzipped BED/TSV, a Parquet fragment table or a BAM of fragment reads, and the two readers are checked against each other rather than assumed to agree · the documents that describe the release now describe it: the FRAGMA pages report the ablation's actual measurements instead of saying it was never measured, and the Chinese README carries the section it was missing · the package is free of mypy errors under `--disallow-untyped-defs`, and every line in it is within PEP-8's 79 columns · |
| **v2.5.0** (2026-12-01) | **The bisulfite-free (FRAGMA-style) ablation measured on the real 31 samples** -- the cleavage profiles and the five-channel fragmentomics features extracted for all 31 FinaleMe hg19 samples, then a leave-one-out run with the FRAGMA channel cross-fitted inside every fold: all three fusion modes score an AUROC of **0.9444** · the confound re-attributed to the right quantity: depth-matched, the covered-CpG count is neutralised (**0.5000**) while the observation depth carries the separation (**0.9444**), and the cleavage-inferred channel reproduces the explicit channel's own score without moving · a depth sweep from 1.0x to 0.1x leaves every mode flat, with the features re-extracted per depth so the baseline degrades too · the ablation written into **both** manuscripts, so a DOI can cover it · two fragmentomics CLIs now read the labels file through the header-aware resolver, and one of them could not run at all before · |
| **v2.4.0** (2026-11-30) | **The bisulfite-free (FRAGMA-style) ablation engineered end to end** -- the CpG cleavage extractor, the seeded depth downsampler and the patient-disjoint split helper, measured on the real cohorts (192 M fragments in 41.9 s at 4.58 M fragments/s, 845 MiB peak) · the CC BY 4.0 notice on the manuscript's first page · the JOSS length cut and a candidate PLOS abstract · the CANCER-SEEK modules ported, with their fourteen tests actually collected · the screening cohort's null, the sequencing-depth control and the graded tumour-fraction cohort in the manuscript · **Five further public plasma cohorts** scored with this repository's protocol and a confound control each (ccRCC, a graded tumour-fraction cohort, a screening cohort, an end-motif cohort, a treatment-response cohort) · the preprint route moved to arXiv after bioRxiv's affiliation rule · |
| **v2.3.0** (2026-11-23) | **External validation on held-out public publications** (AUC 0.9444 on pub 7 WGS, 0.708 on pub 1, 0.7385 pooled) · leave-one-study-out (0.6805) · regularized late fusion + Bayesian model averaging replace the neural encoder (0.9825 / 0.9650 vs 0.554) · the methylation path runs end to end on real public fragments, and the channel is **measured to be a null** (0.9444 = the coverage baseline; matched-locus difference 0.0, p = 1.0) · CI repaired from 2 red jobs to 8 green |
| **c782efc** | **GC correction + 4-mer motifs + shuffled null** cross-study (`scripts/cross_study_finallydb.py` extended, 3 new docs + 4 cached JSON results) |
| `eb9948a` | Fix: refuse to fabricate cross-platform AUC from `synth_*` files |
| `d9fc205` | hg19 references installed + cross-platform `data_source='both'` (synthetic-fixture) |
| `506e14a` | Update `cross_platform_readiness.json` (fragmentomics-only verdict) |
| `ca1877c` | FinaleMe partial install (2026-09-27): Java 21, v0.58 JAR, pretrained models |
| `64c5aeb`-`d5c62ac` | Biomedical-review fixes (37/37 regression tests passing) |
| `0ce26db` (Audit-2) | Foundation smoke honest 3-seed 20-pair numbers; pair-broken shuffled control |
| `0ad0033` | SensAtSpecLoss, BalancedCE, CalibrationLoss (`src/foundation/losses.py`) |
| `ec16e0d` | REAL AlphaMissense fix (key construction bug, +0.057 AUC at K=200) |

Full history: `git log --oneline`. What changed in v2.6.2: [`CHANGELOG.md`](CHANGELOG.md). Notes per commit: [`docs/`](docs/).

</details>

---

## License & citation

**License:** MIT — see [LICENSE](LICENSE).

**Cite this release:** [10.5281/zenodo.24788275](https://doi.org/10.5281/zenodo.24788275) — v2.6.2, MIT, archived 2026-12-03. GitHub's *Cite this repository* button reads [`CITATION.cff`](CITATION.cff); the preprint is the source in [`paper/`](paper/).

```bibtex
@software{deepcatch2026,
  title        = {{DeepCatch}: Multi-Modal Longitudinal MCED Framework
                   for Early Cancer Detection from cfDNA},
  author       = {Yu Ching Lam and DeepCatch Contributors},
  year         = {2026},
  version      = {2.6.2},
  doi          = {10.5281/zenodo.24788275},
  url          = {https://github.com/rollroyces/deepcatch},
}
```

*Every DeepCatch claim is traceable to computations in `validation/` and `src/`. No numbers are invented. No clinical claims are intended.* 🧬

## Support

DeepCatch is an independent, solo-maintained research project built without institutional support. If the work is useful to your research or pipeline, support it via [GitHub Sponsors](https://github.com/sponsors/rollroyces) — see [`.github/SPONSORS.md`](.github/SPONSORS.md) for tier descriptions. Sponsorship funds compute and data licensing; it is **not** required to use, reproduce, or extend the code (MIT-licensed).
