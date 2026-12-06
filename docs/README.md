# DeepCatch documentation

> 📘 **Looking for the project landing page?**
> → [https://rollroyces.github.io/deepcatch/](https://rollroyces.github.io/deepcatch/)
>
> That page is the public-facing entry point. The files below are the source
> documents — Markdown source for the paper, design notes, and reviewer pack.

This directory holds the canonical docs for the DeepCatch project:

## Public-facing docs site (deployed to GitHub Pages)

- **[site/index.html](site/index.html)** — landing page (rendered at
  [https://rollroyces.github.io/deepcatch/](https://rollroyces.github.io/deepcatch/))
- **[site/assets/style.css](site/assets/style.css)** — site stylesheet

## Manuscript + preprints (sources)

- **[paper/paper.tex →](../paper/paper.tex)** — LaTeX source (the current manuscript)
- **[paper/biorxiv_submission_v2.6.2.pdf →](../paper/biorxiv_submission_v2.6.2.pdf)** — pre-compiled PDF (the compiled reference copy — arXiv receives the TeX source bundle, not a PDF; rebuilt from `paper/paper.tex` after the v2.5.0 results landed)
- **[PAPER.md →](../paper/PAPER.md)** — the earlier panel-only manuscript, kept for reference (superseded by `paper/paper.tex`; it predates the external-validation, leave-one-study-out and methylation-channel results)
- **[PREPRINT_ABSTRACT.md](PREPRINT_ABSTRACT.md)** — the paste-ready text of the manuscript's own abstract (2,944 characters, against bioRxiv's 3,000-character limit), generated from `paper/paper.tex`
- **[ARXIV_ABSTRACT.md](ARXIV_ABSTRACT.md)** — the paste-ready abstract for arXiv's metadata field (1,906 characters, against arXiv's 1,920), generated from the same manuscript; the paper itself keeps its full abstract
- **[PATH_TO_IMPACT.md](PATH_TO_IMPACT.md)** — companion-piece narrative

## Low-cost triage layer (research component)

- **[NHANES_BLOOD_PANEL.md](NHANES_BLOOD_PANEL.md)** — the real blood-panel
  cohort the triage layer is scored on (21,659 NHANES participants), its
  provenance, its label caveats, the true-confound controls and the three
  findings the measurements produced
- **[TRIAGE_PANEL.md](TRIAGE_PANEL.md)** — the one-draw triage gate in front of
  the expensive confirmatory test: architecture, the cost-to-information
  ranking, the evidence behind the CBC + CMP panel choice, and the measured
  tier-0 baseline on the PHTS cohort
- **[../data/TRIAGE_BLOOD_PANEL_REQUEST.md](../data/TRIAGE_BLOOD_PANEL_REQUEST.md)**
  — the field contract for the routine chemistry this repository's cohorts do
  not yet carry

## Design + planning

- **[V3_DESIGN.md](V3_DESIGN.md)** — next-generation model design (GPU-accelerated, MPS)
- **[PORTFOLIO_ROADMAP.md](PORTFOLIO_ROADMAP.md)** — unified roadmap covering all 3 repos (supersedes the older NEXT_STEPS.md / PRODUCTION_ROADMAP.md)
- **[PRODUCTION_ROADMAP.md](PRODUCTION_ROADMAP.md)** — productionization plan (historical — superseded by PORTFOLIO_ROADMAP.md §2 Phase D)

## CANCER-SEEK (ported modules, not measured here)

- **[CANCER_SEEK_ARCHITECTURE.md](CANCER_SEEK_ARCHITECTURE.md)** — the
  architecture of the ultra-sensitive modules ported into `src/ultrasensitive/`
  (ported from an archived sibling repository)
- **[ROADMAP_CANCER_SEEK.md](ROADMAP_CANCER_SEEK.md)** — the integration
  roadmap for those modules
- **[ultrasensitive/PHASE0_PLAN.md](ultrasensitive/PHASE0_PLAN.md)** — the
  ported phase-0 plan
- **[legacy/DATA_SCIENCE_ML.md](legacy/DATA_SCIENCE_ML.md)** — historical
  machine-learning notes, kept for reference

**These modules are ported, not validated.** Nothing in this repository has
measured them on real data: the published methylation result is a measured
*null* on real public fragments (§3.2.4 of the methods manuscript), and the
architecture document states a 0.001% ctDNA design goal that no measurement
here supports. Read them as code and design notes, not as results.


## Long-form guides

- **[USER_GUIDE.md](USER_GUIDE.md)** — full user-facing guide (50 KB)
- **[../USAGE.md](../USAGE.md)** — repo-root CLI + API usage reference

---

**Author:** Yu Ching Lam · ORCID [0009-0008-9113-769X](https://orcid.org/0009-0008-9113-769X) ·
Independent Researcher, Hong Kong.

DeepCatch is research-stage software, not for clinical diagnosis. See
[../MODEL.md](../MODEL.md) for the model card.
