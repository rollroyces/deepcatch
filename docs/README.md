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

## The LR-3 / LR-4 beachhead

The project's current direction: longitudinal cfDNA fragmentomics triage
of LI-RADS indeterminate liver nodules. These documents are the audit
that scoped it, and they are the working documents for the protocol.

- **[beachhead/AUDIT_SUMMARY.md](beachhead/AUDIT_SUMMARY.md)** — the
  audit's findings, the decisions it forces, and the hardening backlog
- **[beachhead/COMPETITOR_MATRIX.md](beachhead/COMPETITOR_MATRIX.md)** —
  the competitive field, the LR-3 malignancy prevalence, and why the
  stated success criteria are not jointly satisfiable
- **[beachhead/DATA_AVAILABILITY_AUDIT.md](beachhead/DATA_AVAILABILITY_AUDIT.md)** —
  what data exists, what does not, and the two-tier protocol the
  audit implies

### The first result

### The collaborator package (work package 5)

- **[beachhead/COLLABORATOR_PITCH.md](beachhead/COLLABORATOR_PITCH.md)** — the
  one-page pitch: the clinical question, what we propose, why us, what we
  ask for, and what we will not claim
- **[beachhead/COHORT_INTAKE_CHECKLIST.md](beachhead/COHORT_INTAKE_CHECKLIST.md)** —
  what a cohort has to hand over: the population, the samples, every
  clinical field (no imputation), the governance, and what is *not* needed
- **[beachhead/FEDERATED_EVALUATION_SPEC.md](beachhead/FEDERATED_EVALUATION_SPEC.md)** —
  how a collaborator's cohort is scored so the number is comparable and
  no patient-level data leaves the institution
- **[beachhead/DAY90_DECISION_MEMO.md](beachhead/DAY90_DECISION_MEMO.md)** —
  the 90-day memo: what was measured, the three findings that changed the
  plan, the gap that decides everything, and the go / no-go criteria
  fixed in advance

- **[beachhead/GC_ARM_DECISION.md](beachhead/GC_ARM_DECISION.md)** —
  the representation decision, **taken 2026-12-15**: the project stands
  behind the per-sample-normalised channel (0.9770), not the GC-corrected
  one (0.9684). The GC axis carries no class signal, the correction is a
  no-op after harmonisation, and the arm it produces inverts on a
  held-out publication
- **[beachhead/TIER1.md](beachhead/TIER1.md)** — the
  first three-arm measurement: against hepatitis-B and cirrhosis plasma
  the fragmentomics signal separates HCC at 0.9590, far above the
  pre-registered null, so the headline is not a healthy-control artefact
  — and against healthy controls it reads 0.9813, with the study-matched
  contrast at 0.9819. **The control
  cohort is complete** (all 103 hepatitis-B and cirrhosis samples); what
  it does not settle is the beachhead's own claim, because these
  controls carry no nodule, no LI-RADS category and no 12-month outcome.

### The protocol set (work package 2)

- **[beachhead/protocol/TPP.md](beachhead/protocol/TPP.md)** — the
  target product profile: the problem, the product, the performance
  targets, and what the product is not
- **[beachhead/protocol/RETROSPECTIVE_TIER1.md](beachhead/protocol/RETROSPECTIVE_TIER1.md)** —
  the tier that can be run on public data today
- **[beachhead/protocol/PROSPECTIVE_TIER2.md](beachhead/protocol/PROSPECTIVE_TIER2.md)** —
  the tier that can actually answer the question
- **[beachhead/protocol/SAP.md](beachhead/protocol/SAP.md)** — the
  statistical analysis plan and the sample-size scenarios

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
