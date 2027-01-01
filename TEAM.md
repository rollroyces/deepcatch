# Project Team — DeepCatch + cfdna-fragmentomics-pipeline

This document describes the **current team structure**, the **open
collaboration opportunities**, and the **governance model** for the
DeepCatch + cfdna-fragmentomics-pipeline project. It is intentionally
honest: as of August 2026, this is a **single-contributor project**
with explicit open roles. The plan is to grow it into a small
collaborative team as the right people appear.

> **Not affiliated with any institution, company, or grant.** The
> project is independent, MIT-licensed, open-source, and depends on
> volunteer contributors + public data.

---

## 1. Current team (unchanged since 2026-08-28; confirmed 2026-11-27)

### 1.1 Lead — Yu Ching Lam (Independent Researcher)

**Role**: project founder, sole author, sole maintainer, sole
contributor of every commit across both repos as of 2026-08-28.

**Location**: Hong Kong SAR (location only, **not** an institutional affiliation).

**What Yu Ching Lam does**:
- Writes all code (Python, shell, LaTeX)
- Designs the experimental methodology
- Runs the benchmarks
- Writes the documentation (READMEs, RESULTS, AUDIT_REPORT_2, USAGE)
- Maintains the preprint submission package
- Manages the GitHub issues, PRs, releases

**What Yu Ching Lam does NOT have**:
- Wet-lab access (this is a computational-only project)
- Clinical collaborators with patient samples
- Funding or computing cluster (work done on consumer hardware)
- A co-author for clinical-impact journals

**Contact**:
- ORCID: [0009-0008-9113-769X](https://orcid.org/0009-0008-9113-769X)
- ORCID profile: https://orcid.org/0009-0008-9113-769X
- Email: `[your email]` (pending user action before submission)
- GitHub: `@rollroyces`
- Location: Hong Kong SAR

### 1.2 Indirect contributors (acknowledged but not yet authors)

These people / projects have enabled this work but have **not
contributed code, design, or analysis**:

- **Cristiano et al. 2019** (Nature, GSE317007) — 537 of the 627
  headline samples. Their preprocessing pipeline is reused (via
  FinaleDB).
- **Jiang et al. 2015** (PNAS) — 121 of the 627 headline samples
  (HCC + healthy low-pass WGS).
- **FinaleDB team** (CCHMC, Liu lab) — public host of uniformly-
  preprocessed cfDNA WGS data, source of all 627 samples.
- **TCGA-LUAD consortium** (NCI) — source of 20 patients' somatic
  mutations used in the panel LLR demo.
- **OpenAI / Anthropic / Google** — the LLM providers behind the
  AI agents that have been doing 4+ rounds of multi-persona audits.
- **Chen-Yang Su** (ORCID [0000-0001-6071-4660](https://orcid.org/0000-0001-6071-4660),
  Department of Biomedical Data Science, Stanford University, Stanford, CA, USA;
  `@chenyangsu`) — code contribution: header-aware label/study loading in
  `train_tumor_naive` and `fusion_ablation` (#8).

These are credited as data sources and reviewers, not as authors: the
manuscripts name the data in their data-availability statements
(`paper/paper.tex`) and the reviews live in `docs/`. Neither the preprint
(`paper/paper.tex`) nor the long-form methods manuscript
(`paper/METHODS_PAPER.md`) has an acknowledgements section — the journal
checklist lists that as an open item, because whom to name there (and how
to disclose the AI-assisted audits) is the author's call.

---

## 2. Open collaboration roles (the gaps)

The project is at a stage where **specific skills are missing** for it
to grow beyond a single-author benchmark. The roles below are
**what we need**, not what we have. Each role has a one-paragraph
description of the contribution, a time estimate, and a contact
mechanism.

### 2.1 Clinical / wet-lab co-author — **HIGHEST PRIORITY**

> **Update 2026-11-25 — the ask changed, and the reason is measured, not
> assumed.** We have now scored a real hereditary-cancer screening
> cohort (99 plasma samples, Zenodo 10.5281/zenodo.15109495, staged and
> with the depositor's own diagnosis dates), and its cancer/control
> labels carry **no class signal in these channels at all**: a model
> fitted and cross-validated *inside* that cohort reaches AUC 0.5465,
> CI95 [0.4319, 0.6612]
> (`results/external_cohort_zenodo_phts.json`). The depositor's
> published fragmentation effect is there, but only in the arm with the
> highest tumour burden (short/long ratio, AUC 0.6455, CI95
> [0.5008, 0.7901], in the direction their paper reports) and not in the
> cohort as a whole.
>
> So a **low-burden screening cohort is not what this project needs** —
> it would produce an uninterpretable null, and the null would have to
> be reported as being about the data. What the signal follows is
> **tumour burden**, and the sharpest available axis for it is a graded
> one: ctDNA concentration, tumour fraction per sample, or stage.
> A cohort that carries that axis answers the question a binary
> cancer/control label cannot.
>
> Every cohort we score now carries the same control — a model fitted
> inside it — so that a null is readable as "this data has no signal"
> rather than "our model does not transfer". That control is why the
> result above is a finding rather than a disappointment, and it is
> also why we can say precisely what a collaborator's cohort would
> need to look like.
>
> **Update 2026-11-15 — the external-validation machinery is built and
> running on public data:**
> `scripts/fetch_external_cohort.py` pulls never-trained FinaleDB
> publications from the public API + S3 (no IRB, no data-use agreement),
> `src/fragmentomics/finale_features.py` extracts the 5-channel DELFI
> profile, and `scripts/external_validation_finaledb.py` scores the
> held-out cohort. What that *cannot* do is validate a clinical assay:
> open data has no prospective follow-up, no serial draws, no stage
> labels, and a "healthy" arm that is a modelled control rather than a
> real donor. A wet-lab cohort is the only thing that closes that gap,
> and the analysis side is already done and audited.

**What we'd want from you**: real plasma cfDNA data from patients
with confirmed cancer diagnoses (preferably pan-cancer, but any
tumor type useful). The data should be:
- WGS or targeted panel sequencing
- **A tumour-burden axis per sample if you have one** — ctDNA
  concentration, tumour fraction, or stage. This is now the first item
  on the list: it is the axis the signal follows, and a binary
  cancer/control label without it cannot answer the question.
- Matched tumor + plasma (for the fusion story to be honest)
- 30-100 samples (any size is useful; we just need held-out clinical
  data to upgrade from "honest benchmark" to "validated assay")
- Public-accessible OR with patient consent for our re-analysis

**Why this is highest priority**: The round-4 journal reviewer
explicitly said the work needs "real held-out clinical data" before
Nature Medicine / Cancer Discovery will accept it. Single-author
benchmarks on public data are appropriate for *Bioinformatics* or
*PLOS Comp Bio* but not for clinical-impact journals. The public
external cohort (§3.2.2 of the manuscript) answers the *transfer*
question; it does not answer the *assay* question.

**Time commitment**: a one-time data drop + one Skype call to align
on the re-analysis.

**Compensation**: co-authorship on the next published version of the
work. (If we get to a clinical journal, this is a significant
co-authorship.) No financial compensation — this is a volunteer
research project.

**Contact**: open a GitHub Issue tagged `clinical-data` or email the
address in `paper/BIORXIV_SUBMISSION.md`.

### 2.2 Methylation / Galleri-style expert — **HIGH PRIORITY**

**What we'd want from you**: help interpreting where the
fragmentomics-only approach (this work) sits relative to the
methylation-based MCED work (Galleri, PATHFINDER, Liu 2020). The
round-4 statistical reviewer noted that "methylation is the largest
single signal in any MCED context" — and our framework already has
a [`src/methylation_gnn/`](../../deepcatch/src/methylation_gnn/)
module that is smoke-tested but not validated.

**Time commitment**: 2-4 hours per month for 3 months, to:
- Audit the existing methylation GNN scaffolding
- Specify what a head-to-head comparison would require
- Co-author the comparison paper (if/when we do it)

**Contact**: open a GitHub Issue tagged `methylation` or comment on
any of the `src/methylation_gnn/*.py` files.

### 2.3 Statistician / methodological reviewer — **MEDIUM PRIORITY**

**What we'd want from you**: peer-review the statistical methodology
in [`RESULTS.md`](RESULTS.md) and [`AUDIT_REPORT_2.md`](AUDIT_REPORT_2.md),
particularly:
- The 4 round-4 statistical caveats (Q1 Bonferroni, Q2 winner's-curse,
  Q3 fusion calibration, Q5 PPV prevalence interpretation)
- The DeLong CI computation (`deepcatch/validation/delong_test.py`)
- The per-fold NaN imputation in `cfdna-fragmentomics-pipeline/scripts/train_classifier.py`

**Time commitment**: 1-2 hours per quarter, async via GitHub PR
reviews. No required meetings.

**Contact**: comment on any `AUDIT_REPORT_2.md` section or open an
issue tagged `stats-review`.

### 2.4 Software engineer (Python / sklearn / pandas) — **MEDIUM PRIORITY**

**What we'd want from you**: code-review the next 100 PRs. The
project is mostly < 2000 LoC per script but it has accumulated
technical debt from being a one-person project for 8+ months:
- 5 scripts still use the old `argparse` style (no `--help`)
- 2 scripts have hardcoded paths (mostly fixed in round-3 audit)
- Test coverage of script-level integration is 29% (12 of 17 scripts
  in pipeline; 3 of 12 in deepcatch/src/fragmentomics)
- The `model_ablation.py` script in pipeline has a module-level
  execution bug (pre-existing, deferred)

**Time commitment**: 1-2 hours per week, async.

**Contact**: open an issue tagged `code-review` or comment on a PR.

### 2.5 Wet-lab / sequencing collaborator — **LOW PRIORITY (but transformative)**

**What we'd want from you**: real WGS or panel sequencing of cfDNA
samples. This is different from §2.1 (which is about analyzing
existing data); §2.5 is about **producing new data**.

**Why this is transformative**: the project currently relies on
public FinaleDB data. To upgrade the panel LLR demo from
"simulated plasma from TCGA mutations" to "real plasma with
real variant calling," we need real WGS data from at least 5-10
patient samples.

**Time commitment**: a one-time sequencing run (~1-2 weeks of lab
time + ~$5,000-10,000 USD in reagents, depending on platform).

**Compensation**: senior co-authorship on the next paper; you
retain all rights to your raw data and may publish it elsewhere
in parallel.

**Contact**: open an issue tagged `wet-lab` or email the
corresponding-author address.

### 2.6 Documentation / technical writer — **LOW PRIORITY**

**What we'd want from you**: copy-edit the READMEs, USAGE.md, and
preprint submission package for grammar, clarity, and tone. The
project currently has 3500+ lines of user-facing documentation
written by one person (Yu Ching Lam); an outside editor would catch
issues the author is too close to see.

**Time commitment**: 1-2 days of async review.

**Contact**: open a PR against `USAGE.md` or `paper/BIORXIV_SUBMISSION.md`.

### 2.7 Bioinformatician student / postdoc — **LOW PRIORITY**

**What we'd want from you**: a 3-6 month project using this framework
to answer a research question that Yu Ching Lam hasn't had time to address.
Suggested topics:
- Per-cancer-type performance (the §6.1 deferred item)
- Methylation GNN head-to-head vs the fragmentomics baseline
- ComBat / limma-style harmonization comparison
- Held-out validation on a real cohort (requires data access)

**Time commitment**: 3-6 months, part-time or full-time.

**Compensation**: first-author on the resulting paper. (Yu Ching Lam
co-authors; your advisor co-supervises.)

**Contact**: open an issue tagged `student-project` or email the
corresponding-author address with a CV and a 1-page project
proposal.

---

## 3. Contribution model

The project follows a **fork-and-pull-request** model on GitHub:

1. **Fork** the relevant repo (`rollroyces/deepcatch` or
   `rollroyces/cfdna-fragmentomics-pipeline`).
2. **Make your changes** in a topic branch.
3. **Open a Pull Request** with a clear description of:
   - What changed
   - Why it changed
   - How you tested it (commands, expected output, actual output)
4. **CI must pass** (`.github/workflows/*.yml` runs automatically on
   every PR).
5. **A maintainer will review** within 1-2 weeks.
6. **Once approved**, the PR is squash-merged to `main`.

There is no CLA (Contributor License Agreement). All contributions
are MIT-licensed under the same terms as the rest of the project.

### 3.1 What kind of contributions are welcome

- Bug fixes
- Documentation improvements
- New feature extractors
- New model architectures (especially non-linear: RF, LightGBM,
  XGBoost, kernel SVM)
- Held-out validation experiments
- Reproducibility improvements (CI smoke tests, dependency pinning)
- Methylation GNN scaffolding completion
- Cross-platform fixes (Windows, ARM)
- Translations of USAGE.md / README.md

### 3.2 What is **NOT** accepted

- Anything that requires private data the contributor cannot share
  (the project's reproducibility depends on public data only)
- Anything that introduces proprietary dependencies
- Anything that requires GPU/TPU compute (the framework is designed
  to run on CPU; deep-learning code paths are smoke-tested only)
- Rebranding or forking under a different name
- Adding new top-level repositories without discussion

### 3.3 What is **ACCEPTED BUT REQUIRES DISCUSSION**

- Changing the headline numbers (any change to `RESULTS.md` TL;DR)
- Adding new headline claims (e.g., claiming a new best-AUC)
- Changing the license
- Changing the maintainer structure (this document)

These need an issue with the `governance` tag, and 2 weeks of
discussion before any change.

---

## 4. Governance

The project is a **single-maintainer project with a community-input
governance model**. Specifically:

### 4.1 Decision authority

- **Code changes** (anything that doesn't touch the headline
  numbers, license, or maintainer): Yu Ching Lam has final say after
  one round of community review.
- **Headline changes** (changes to `RESULTS.md` TL;DR, `BENCHMARK.md`
  top section, the `paper/paper.tex` abstract, `docs/PREPRINT_ABSTRACT.md`,
  `paper/biorxiv_submission_v2.6.2.pdf`):
  requires Yu Ching Lam approval + 2 weeks of public discussion.
- **License changes**: requires Yu Ching Lam approval + 1 month of
  public discussion + 2 community-member agreement.
- **Maintainer changes**: requires Yu Ching Lam approval + a clear
  handoff plan documented in `TEAM.md`.

### 4.2 What is NOT in the governance

The project is **not**:
- A foundation or non-profit
- A working group or consortium
- Affiliated with any institution
- Bound by any external code-of-conduct (we follow the GitHub
  community guidelines: <https://docs.github.com/en/site-policy/github-terms/github-community-guidelines>)

If the project grows to need any of these, the governance model
will be revisited.

### 4.3 Conflict resolution

If Yu Ching Lam and a contributor disagree on a change:
1. Try to resolve in the PR comments.
2. If unresolved, open a `governance` issue with both positions.
3. After 2 weeks of public discussion, Yu Ching Lam has tiebreaker authority.
4. If the contributor feels Yu Ching Lam is being unreasonable, they
   may fork the project under the MIT license (which they are
   free to do).

---

## 5. Roadmap (6 months)

If the right collaborators appear, here's what could be done
in the next 6 months:

| Quarter | Goal | Required collaboration |
|---|---|---|
| **Q1 (now)** | arXiv preprint — `paper/biorxiv_submission_v2.6.2.pdf` is compiled and current, and the source bundle is built and verified; **the upload needs the author's arXiv account and his own Submit Article click**, and the licence choice is his (CC BY 4.0 recommended) | None — Yu Ching Lam |
| **Q1 (measured)** | **Methylation channel**: FinaleMe runs end-to-end on real public fragments and the channel is a **null** (its AUC equals the library-depth baseline; matched-locus difference 0.0 over 103,863 CpGs, p=1.0). The blocker is a deep, size-unselected MspI cohort that is not publication 6 | §2.2 methylation expert, to review the mechanism and the null |
| Q1 | **Zenodo deposit: done** — v2.6.2 is archived as 10.5281/zenodo.24788275. **ORCID: done 2026-12-02** — the record (0009-0008-9113-769X) now carries the Michigan M.S. (ended 2024-08) and the CUHK MSc (from 2026-09) under Educations, no employment, the release DOI as a work and the GitHub researcher-URL | None — Yu Ching Lam |
| Q2 | ~~Per-cancer-type AUC table~~ **done** — LUAD 0.9825, OV 0.9930, CRC 0.9754, BRCA 0.9738, HCC 0.7221 (`results/per_cancer_sens_at_spec.json`) | — |
| Q2 | Head-to-head vs Galleri (methylation) — a comparator table for DELFI, CancerSEEK, Galleri, CAPP-Seq and FinaleMe is in the methods manuscript §3.5; the open-data Sens@99% comparison is in the sibling's published benchmark | §2.2 methylation expert |
| Q2 (conditional) | Methylation GNN training on real data (Phase 4) | §2.2 methylation expert + GPU access |
| Q3 | Held-out clinical validation | §2.1 clinical co-author |
| Q3 | ComBat / limma harmonization comparison | §2.3 statistician |
| Q4 | Methods-journal submission — venue map in `docs/JOURNAL_SUBMISSION.md` (preprint first, then JOSS or PLOS Computational Biology) | All of the above |
| Q4 (stretch) | Clinical-journal submission | §2.5 wet-lab collaborator |

The roadmap is **aspirational, not committed**. If the
collaborators don't appear, the project will continue as-is
(single-author benchmark on public data) and re-target to
Bioinformatics or PLOS Computational Biology.

---

## 6. How to engage

### 6.1 If you want to ask a question

- **GitHub Issues** (preferred): open an issue on either repo with
  the `question` tag.
- **GitHub Discussions**: enabled on **DeepCatch**
  (<https://github.com/rollroyces/deepcatch/discussions>), for
  open-ended conversation. It is *not* enabled on
  `cfdna-fragmentomics-pipeline`, so a discussion started there has
  nowhere to live.
- **Email**: for sensitive or off-the-record questions, use the
  address in `paper/BIORXIV_SUBMISSION.md` (after you fill in
  the placeholder).

### 6.2 If you want to report a bug

- **GitHub Issues** (preferred): open an issue on the relevant repo
  with the `bug` tag. Include:
  - The command you ran
  - The expected output
  - The actual output
  - The Python version (`python --version`)
  - The OS (e.g., `Darwin 24.0.0`)

### 6.3 If you want to contribute code

- See [§3 Contribution model](#3-contribution-model) above.
- First step: open an issue with the `contribution` tag describing
  what you want to do. This avoids wasted work on a PR that gets
  rejected for design reasons.

### 6.4 If you want to be a co-author (not just a contributor)

- See [§2 Open collaboration roles](#2-open-collaboration-roles)
  above. The 7 roles there are the only paths to co-authorship.
- Co-authorship is granted after substantive contribution (≥ 1
  research-question-level contribution, not just bug fixes).

---

## 7. Current state (v2.6.2, 2026-12-03)

Every figure in this table is quoted from a committed artifact in
`results/`, not from a memory of an earlier run. The audit summary this
section replaces was written in August 2026 and had fallen a generation
behind: it still listed the per-cancer AUC, the methylation channel and
the mutation panel as not done, and quoted a fusion AUC the fusion
artifact no longer holds.

This table had started to fall behind in the same way — it was written
for v2.3.0 (released 2026-11-23) and did not mention the five further
public plasma cohorts scored after it, which is what the collaborator
ask below now rests on.

| Asset | Status | Documented in |
|---|---|---|
| Tumor-naive fragmentomics, cross-study (public FinaleDB) | ✅ pooled AUC 0.9770 ± 0.0013 on the per-sample-normalised channel — the default since 2026-12-15; 0.9684 ± 0.0027 on the GC-corrected variant, kept as a reported variant; 0.9785 with motifs on the default channel | `docs/CROSS_STUDY_BENCHMARK.md`, `docs/CROSS_STUDY_BENCHMARK_GC_CORRECTED.md` |
| **Held-out external validation on public data** | ✅ **0.9444** (pub 7, WGS, n=31), **0.708** (pub 1, WGS, n=52), **0.7385** pooled over the publications carrying both classes; pub 9 (case-only) sensitivity 0.6569 | `docs/EXTERNAL_VALIDATION.md` |
| **Five further public plasma cohorts** (ccRCC, SAUNA, PHTS, end-motif, immunotherapy) | ✅ each scored with a confound control, so a null is readable as "this data has no signal" rather than "our model does not transfer". **ccRCC**: the ranking transfers — 0.9444 [0.8156, 1.0], exact permutation p = 0.0043 — with sequencing depth as a disclosed confound (0.8333 alone; 0.9722 with the depth removed). **SAUNA**: a graded label, so the score tracks tumour fraction (Spearman rho 0.8154 within the CRC samples, p = 0.0355; the short/long ratio carries more, 0.9643). **PHTS**: a screening cohort with no class signal at all (0.4506 [0.3343, 0.5669]; an in-cohort model reaches 0.5465). **End-motif**: 0.8207 on the published statistic (permutation p = 5e-05), but the same features separate two cancer groups from different studies at 0.9996. **Immunotherapy**: a treatment-response endpoint (0.3373), while the same features separate two collection centres at 0.9813 | `docs/PUBLIC_DATA_SOURCES.md` §6.1–§6.5, `results/external_cohort_zenodo_*.json` |
| Leave-one-study-out transfer | ✅ 0.6805 (Jiang→Cristiano) / 0.9361 (Cristiano→Jiang) against in-domain 0.9789 / 0.969 | `docs/CROSS_STUDY_LOSO.md` |
| Cross-repo fusion | ✅ naive average **0.9884 ± 0.0010**, LR fusion 0.9884 ± 0.0009, isotonic 0.9849 ± 0.0014 (10 seeds, n=627; the mutation channel is synthetic, calibrated to AUC 0.92) | `RESULTS.md` §3 |
| Per-cancer-type AUC and sens@spec | ✅ LUAD 0.9825, OV 0.9972, CRC 0.9739, BRCA 0.9756, HCC 0.7484 — **the spread is real, and that is the interesting part**. On the GC-corrected variant the same rows read LUAD 0.9825, OV 0.9930, PAAD 0.9717, BRCA 0.9738, HCC 0.7221 (`results/cross_study_finallydb_gc_corrected.json`) | `results/per_cancer_sens_at_spec.json` |
| Methylation channel | ✅ runs end-to-end on real public fragments (103,863 loci) and is reported as a **null**: AUC 0.9444 is exactly its coverage baseline (difference 0.0, p = 1.0) | `docs/METHYLATION_PIPELINE.md` |
| Mutation-informed panel | ✅ real TCGA-LUAD mutations (5,738) scored with CADD v1.7; the **plasma reads are simulated** at a target ctDNA fraction, not sequenced from a patient | `RESULTS.md` §1 |
| arXiv preprint | ⏳ the source bundle is built and verified, and every form field is prepared; awaiting the author's arXiv account (captcha + email verification) and his own **Submit Article** click | `paper/BIORXIV_SUBMISSION.md`, `docs/JOURNAL_SUBMISSION.md` |
| 1161 tests collected (`pytest src test -q`) | ✅ 975 core + 186 deep-learning, all green | `test/` + the per-module suites |
| CI jobs green (core, deep-learning, paper PDF, docs site) | ✅ | `.github/workflows/` |
| 4 audit rounds completed | ✓ | `~/JOURNAL_REVIEW_*`, `~/ROUND4_*`, repo `AUDIT_REPORT*.md` |
| 3500+ lines of user documentation | ✓ | `USAGE.md` + `README.md` + `RESULTS.md` + audit reports |
| Cross-repo fusion (DeepCatch + pipeline) | ✓ Working | `src/fragmentomics/fusion_ablation.py` |
| Tumor-naive adapter (file-format contract) | ✓ Tested in CI | `src/fragmentomics/tumor_naive_adapter.py` |

### 7.1 What is **NOT** done (the honest list)

- ❌ **Clinical** validation on a real patient plasma cohort — the
  external validation above is on *public* plasma cfDNA, which is not the
  same thing (needs a clinical co-author).
- ❌ ComBat / limma empirical-Bayes harmonization comparison (needs the
  `sva` / `pycombat` dependency).
- ❌ Production deployment (regulatory framing not addressed).
- ❌ Single-source funding.
- ❌ Second author.

---

## 8. History

| Date | Event |
|---|---|
| 2026-04-28 | `data/deepcatch_data.xlsx` removed from repo for privacy (commit 8c812c0) |
| 2026-08-18 | FinaleDB 627-sample feature set extracted (407 MB, gitignored) |
| 2026-08-22 | First bioRxiv submission attempt blocked on user action |
| 2026-08-23 | Round-1 audit (4 reviewers): RESULTS.md caveats |
| 2026-08-25 | Round-2 audit: PPV, 8ch, --help bug, file-handling |
| 2026-08-26 | Round-3 audit: E1 (nuc_ablation dup), E4 (NaN), E6 (Gemma), E8 (paths) |
| 2026-08-28 | Round-4 audit: Q4 (decision-curve), Q5 (PPV prevalence), B3 (README), B5 (traceability), S4 (LICENSE), S7 (workflow) |
| 2026-08-28 | USAGE.md (510-520 lines) added to both repos |
| **2026-08-28** | **This TEAM.md (project team structure documented)** |
| 2026-08-28 | bioRxiv preprint submission: **2 user actions pending (ORCID + email)** |
| 2026-11-23 | **v2.3.0 released** — held-out external validation (0.9444), leave-one-study-out (0.6805), regularized late fusion (0.9825) replacing the neural encoder, the methylation channel measured as a null. Archived by Zenodo as **10.5281/zenodo.24453044** |
| 2026-11-25 | **bioRxiv rejected the manuscript** under its affiliation rule; the preprint route moved to **arXiv** (the author's choice the same day) |
| 2026-11-25 | The **ccRCC** public plasma cohort scored (the ranking transfers, 0.9444, with the depth confound disclosed) and the **PHTS** screening cohort scored (no class signal) |
| 2026-11-25 | The **SAUNA** public plasma cohort scored (a graded tumour-fraction label; the score tracks it) |
| 2026-11-26 | The **end-motif** (0.8207 on the published statistic, but the study structure is larger than any class effect) and **immunotherapy** (a treatment-response endpoint whose structure is the collection centre) public plasma cohorts scored |
| 2026-11-26 | The arXiv source bundle is built and verified (9 pages, standalone), and every field of the submission form is written down. **Awaiting the author's arXiv account and his own Submit Article click** |
| 2026-Q3 (planned) | If collaborators appear: per-cancer-type AUC ~~and held-out validation~~ — both done; a clinical cohort with a **tumour-burden axis** is what is now wanted (§2.1) |
| 2026-Q4 (planned) | Methods-journal submission to Bioinformatics or PLOS Comp Bio |

---

*Last updated: 2026-11-27* (v2.3.0, the five public plasma cohorts, and the
arXiv route)

*See git log for the precise commit.*
