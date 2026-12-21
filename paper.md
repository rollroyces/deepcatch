---
title: 'DeepCatch: an open-source, artifact-first benchmark for cell-free DNA fragmentomics'
tags:
  - Python
  - bioinformatics
  - reproducibility
  - fragmentomics
  - cancer-detection
authors:
  - name: Yu Ching Lam
    orcid: 0009-0008-9113-769X
    affiliation: 1
affiliations:
  - name: Independent Researcher
    index: 1
date: 18 December 2026
bibliography: paper/METHODS_PAPER_CITATIONS.bib
---

# Summary

DeepCatch is a Python package and benchmark suite for cell-free DNA
(cfDNA) fragmentomics research on public data. It turns the harmonised
public fragment archives (FinaleDB, GDC TCGA, GEO) into one reproducible
pipeline: per-sample fragment features, a tumor-naive cancer-versus-healthy
classifier, a tumor-informed mutation panel detector, a methylation channel
built on FinaleMe, and the validation controls that decide whether a
reported AUC means anything.

The published methods are hard to replicate -- their data and pipelines are
proprietary -- so DeepCatch keeps the artifact layer first: every headline
number is a committed JSON file the code regenerates, and regression tests
enforce that the documents cannot drift away from it.

The measurements below are what the package produces on its own benchmark:
what the software does under its controls; the research findings are in
the methods manuscript. The results are deliberately mixed: the negative
ones carry the same prominence as the positive ones. A tumor-naive
5-channel
fragmentomics classifier reaches 0.9770 ± 0.0013 pooled AUC on 627
open-data samples (per-sample-normalised channel, the default since
2026-12-15) and 0.9444 [0.8731–1.0000] on a publication that
contributes no training data -- but the same classifier collapses to 0.6805
when a single-type training set is held out, a second held-out publication
reaches only 0.708, and a held-out exome study transfers only partly. The
methylation channel, run end-to-end on real public fragment files, is a
**null**: its AUC (0.9444) is exactly the AUC of the library-depth
baseline, and at the 103,863 loci where both arms have coverage the median
difference between cancer and control is 0.0 (permutation p = 1.0) -- with
the mechanism and the control that make it interpretable.

# Statement of need

Fragmentomics-based multi-cancer detection has produced headline-grade
AUCs on discovery cohorts (DELFI reported ≈0.94 for HCC versus healthy on
232 plasma samples), but the training data, feature pipelines and pretrained models are not released. Independent replication is rare,
and negative results about the *architecture* are rarely published.

DeepCatch targets that gap from the direction an independent researcher
can work: no IRB, no data-use agreement, no proprietary cohort, and every
dataset it uses is public and re-fetchable by the scripts that ship with
it. Its contribution is not a new classifier; it is the infrastructure
and the honest measurements.

# State of the field

Fragmentomics-based multi-cancer detection now has headline results: DELFI
reported ≈0.94 AUC for hepatocellular carcinoma against healthy on 232
plasma samples, and CAPP-Seq established ultrasensitive mutation tracking
at 0.1% tumour fraction. What these studies publish is not the pipeline:
the training cohorts, the extraction code and the pretrained models stay with the authors, so their numbers cannot be recomputed. GRAIL
reaches comparable sensitivity, but on a proprietary cohort.

Two developments made an open benchmark possible: the FinaleDB and
FinaleMe ecosystem publishes uniformly pre-processed cfDNA whole-genome
fragments and methylation calls under open DOIs, which makes a harmonised multi-study cohort assemblable without a data-use agreement,
and enough labelled cohorts have been deposited that a *held-out* study
is assemblable at all.

The layer in between is still missing. A published cohort can be fetched, but the extractor, the harmonisation, the protocol and the controls around them are re-implemented per paper -- and the controls themselves are rarely published. DeepCatch is that layer.

# Software design

The design principle is that a number cannot exist without an artifact
behind it. Every headline figure is a committed JSON file, the code regenerates it, and a regression test compares the two;
when a document quotes a figure, a guard finds that document and requires it to carry the artifact's number.

Each layer has one job: `src/` is the library, `scripts/` holds runnable
experiments that refetch their public inputs and write a committed
artifact, `results/` holds those artifacts, `test/` the regression suite,
`docs/` the write-ups that say what each artifact means.

Three choices changed the results. Controls are first-class: a
shuffled-label null, a true-confound control that pairs cancer from one
study with healthy from another, leave-one-study-out transfer in both
directions, and a per-locus baseline for every methylation score are computed with the headline number, because a classifier that survives
them is a different claim from one that does not. Determinism is
structural: the PCA inside every cross-validation fold is seeded from the
fold-split seed, and an AST-based test fails the build if any `PCA(...)`
call is fitted without a `random_state`. Ecosystem integration is by
construction: the extractor is bit-identical to the companion pipeline's.

The cost is a CPU-first, dependency-light package that ships no pretrained
model: NumPy, SciPy, scikit-learn, pandas, matplotlib, seaborn, requests,
tqdm. The deep-learning modules are optional extras whose tests skip
rather than fail when the extras are absent, so the core path stays installable without a deep-learning stack.

# Features

**Fragmentomics features.** A self-contained extractor for the 5-channel
DELFI profile plus the 196-dimensional fragment-size distribution, for both
FinaleDB schemas and bit-identical to the companion pipeline's extractor,
so results are comparable across repositories.

**Tumor-informed panel detection.** A per-locus log-likelihood-ratio
aggregation over a patient's own somatic mutations, benchmarked on real
TCGA-LUAD mutations with real read counts (5,738 across 20 patients, GDC
open access) and a context-aware sequencing-error model.
At 0.1% ctDNA the panel score reaches AUC 0.921 at fixed specificity, and
an assay sweep turns that into production specifications: duplex-UMI
error suppression (≤10⁻⁴) or ≥50,000× depth each reach Sens@95% = 1.000.

**Tumor-naive cross-study benchmark.** A 5-seed × 5-fold pooled
out-of-fold evaluation across FinaleDB publications, with per-study
z-score harmonisation fitted on the training fold only, a
per-sample-normalised 100 kb coverage channel (the default since
2026-12-15), and a true-confound control separating cancer signal from
study identity. A per-bin GC correction is a reported variant
(`--representation gc-corrected`).

**External validation on never-trained publications.** Publications that
contribute no training data are fetched from the public FinaleDB API and
S3 bucket and scored by a model trained only on publications 6 and 8.
Results are reported per publication and per disease, never pooled, and a case-only publication is reported as sensitivity at a training-fixed threshold, not as an AUC.

**Leave-one-study-out transfer.** Training on one publication and testing
on the other, in both directions, with a within-study
leave-one-cancer-type-out control separating "unseen study" from "unseen cancer type".

**Methylation channel.** FinaleMe is executed end-to-end on public
fragment files -- fragments to a coordinate-sorted BAM, per-CpG feature
matrices, a WGBS prior, one HMM trained on the cohort, each sample decoded with it -- so `src/methylation_gnn/` consumes real β values rather than synthetic ones. Every score is paired with its library-depth
baseline, and the per-CpG difference is tested at loci both arms cover.


# Quality and reproducibility

Reproducibility is enforced rather than asserted:

- the PCA inside every cross-validation fold is seeded with the
  fold-split seed, and an AST-based regression test fails the build if any
  `PCA(...)` call is fitted without a `random_state`;
- a second regression test fits the benchmark twice and requires the runs to agree exactly, and separately requires that a different seed still gives a different answer, so the seed cannot be quietly pinning
  everything;
- every test that runs a pipeline writes its outputs to a temporary
  directory, so a test run cannot overwrite a published artifact.

The suite is 1162 tests (`pytest src test -q`), split across two CI jobs so the core fragmentomics path stays installable without a deep-learning stack.

# Documentation

`README.md` covers installation, the quick start and the artifacts;
`MODEL.md` is a model card stating scope; `USAGE.md` is the command
reference; `docs/` holds the per-experiment write-ups;
`paper/METHODS_PAPER.md` is the long-form manuscript.

# Code availability

MIT-licensed, at <https://github.com/rollroyces/deepcatch>;
the archived release of this version is <https://doi.org/10.5281/zenodo.24788275> (v2.6.2, MIT). Install with
`pip install -e .` (Python ≥3.10; the CPU path needs only
NumPy, SciPy, scikit-learn, pandas, matplotlib, seaborn, requests and
tqdm). The test suite needs `pip install -e ".[dev]"`; the deep-learning
extras are `pip install -e ".[api]"`, without which the deep-learning
tests skip rather than fail. The artifacts the experiment scripts produce
are committed.

# Research impact statement

JOSS asks for evidence of research use, stated plainly.

**Developer-led use.** The package's own outputs are the evidence base of
a methods manuscript describing the benchmark, the transfer measurement and
the methylation null. That preprint is in preparation and not yet citable,
so it is not counted as impact.

**Integration with an existing workflow.** The fragmentomics feature cache
is shared with the companion pipeline
(`rollroyces/cfdna-fragmentomics-pipeline`), and the extractor is
bit-identical to that pipeline's, so the results here and the cohort-level
numbers there describe the same features and samples.

**Reusable public artifacts.** Every experiment's input is a public archive
with its own DOI, and every output is a committed artifact with the same
provenance, so a third party can check a number without running the
pipeline.



**What is not claimed.** There is no documented external research use yet,
and future collaboration is not presented as impact. The repository
therefore ships a pathway for outside use -- a local-cohort adapter and a
written data interface (`docs/COLLABORATOR_DATA_INTERFACE.md`) so an
external laboratory can add its own cohort to the same channels, controls
and protocol -- but that pathway has not been exercised by another
group, and it is better to say so.

# Limitations

The benchmark measures separation on public, pre-processed fragment
archives, not clinical plasma: the external cohort's control arm is
liver-transplant patients rather than healthy donors, and the panel
experiment uses simulated plasma reads over real tumour mutations. The
methylation channel does not carry signal on the publicly reachable
libraries: they are size-selected at ~300 bp and deliver about one
fragment observation per CpG; a genuinely MspI-digested library is 41×
deeper and does carry the signature, but the reachable one is the training
cohort, so it is a feasibility control, not a validation.

# AI usage disclosure

**Tools used.** MiniMax-M4, used through its coding assistant, assisted this work. Muse Spark 1.3 assisted with JOSS submission preparation on 18 December 2026.

**Nature and scope of the assistance.** MiniMax-M4 wrote and reviewed parts of
the analysis code, ran the analysis scripts, performed the multi-persona
audits recorded in `AUDIT_2_FINDINGS.md`, and drafted and edited parts of
this manuscript. They did not generate, alter or interpret any primary
data, figure or statistical result: every number reported here is produced
by the committed code from the committed artifact, and every correction is
verified by a test that fails when the defect is reintroduced. Muse Spark 1.3 assisted only with organising the JOSS submission materials and completing the submission form; it did not write the software, generate results, or alter the research claims.

**Confirmation of review.** The author reviewed and edited all
AI-assisted output, made the design decisions -- which channels exist,
which controls run, and what the artifacts may claim -- and takes full responsibility for the content of this paper.

# Conflicts of interest and funding

The author declares no conflicts of interest and received no specific funding for this work.

# Acknowledgements

The author thanks the public data providers whose archives make
replication possible: the FinaleDB and FinaleMe teams (Zenodo
10.5281/zenodo.14013719 and 10.5281/zenodo.6914806), the GDC for TCGA
open-access somatic mutations, and the GEO depositors of GSE317007 and
GSE185307.

# References

- Cristiano S, Leal A, Phallen J, et al. Genome-wide cell-free DNA
  fragmentation in patients with cancer. *Nature*. 2019;570(7761):385–389.
  doi:[10.1038/s41586-019-1272-6](https://doi.org/10.1038/s41586-019-1272-6)
- Jiang P, Chan KCA, Lo YMD. Lengthening and shortening of plasma DNA in
  hepatocellular carcinoma patients. *PNAS*. 2015;112(11):E1317–E1325.
  doi:[10.1073/pnas.1500076112](https://doi.org/10.1073/pnas.1500076112)
- Jiang P, Sun K, Peng W, et al. Plasma DNA end-motif profiling as a
  fragmentomic marker in cancer, pregnancy, and transplantation.
  *Cancer Discovery*. 2020;10(5):664–673.
  doi:[10.1158/2159-8290.CD-19-0622](https://doi.org/10.1158/2159-8290.CD-19-0622)
- Newman AM, Bratman SV, To AT, et al. An ultrasensitive method for
  quantitating circulating tumor DNA with broad patient coverage.
  *Nature Medicine*. 2014;20(4):548–554.
  doi:[10.1038/nm.3519](https://doi.org/10.1038/nm.3519)
- Newman AM, Lovejoy AF, Ahrendt S, et al. Integrated digital error
  suppression for sensitive detection of circulating tumor DNA.
  *Nature Biotechnology*. 2016;34(3):313–320.
  doi:[10.1038/nbt.3520](https://doi.org/10.1038/nbt.3520)
- Liu MC, Oxnard GR, Klein EA, et al. Sensitive and specific multi-cancer
  detection and localization using methylation signatures in cell-free
  DNA. *Annals of Oncology*. 2020;31(6):745–759.
  doi:[10.1016/j.annonc.2020.02.011](https://doi.org/10.1016/j.annonc.2020.02.011)
- Liu X, Liu Z, Zhang Y, et al. FinaleMe: an efficient and accurate method
  for quantifying methylation patterns in cell-free DNA. *bioRxiv*.
  2018. doi:[10.1101/478222](https://doi.org/10.1101/478222)
- Straub J, Mathios D, Foda Z, et al. Finaletoolkit: an end-to-end
  infrastructure for the analysis of cell-free DNA fragmentomics data.
  *bioRxiv*. 2023. The identifier previously recorded for this preprint
  does not resolve, so none is claimed here.
- DeLong ER, DeLong DM, Clarke-Pearson DL. Comparing the areas under two
  or more correlated ROC curves: a nonparametric approach. *Biometrics*.
  1988;44(3):837–845.
  doi:[10.2307/2531595](https://doi.org/10.2307/2531595)
