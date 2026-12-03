# DeepCatch — Next Steps: From Research Simulation to Clinical Validation

**Status (2026-12-03):** v2.6.2 is released (tag `v2.6.2`; the
previous release is archived at 10.5281/zenodo.24775699) and the CI is green (1120 tests, core +
deep-learning + paper PDF + docs site). The P0 fixes
below were merged in August; section 1 (the Jiang nested CV) is still
open and still blocked on one file. What is left before anything else is
the preprint, and it is ready — section 0 is now that, not a branch push.

Since this plan was written the repo gained: the held-out external
validation (0.9444 on a whole-genome publication that contributes no
training data), the leave-one-study-out transfer measurement (0.6805 /
0.9361), regularized late fusion replacing the neural encoder (0.9825),
the V3 methylation channel measured on 31 real samples (a **null**, with
its mechanism and a control), and a benchmark that is now bit-
reproducible — `test/test_benchmark_reproducibility.py` asserts that two
runs agree exactly, and `test/test_paper_numbers_match_artifacts.py`
asserts that the manuscript quotes the artifacts.

---

## 0. Publish the preprint

The manuscript is compiled and current: **`paper/biorxiv_submission_v2.6.2.pdf`**
(11 pages, 2 figures, all results current), and the file arXiv actually
receives -- the TeX source archive -- is built and verified by
`python3 scripts/make_arxiv_bundle.py --verify`. Every field of the
submission form is written down in `paper/BIORXIV_SUBMISSION.md` §3a, and
each one is now checked against this repository
(`scripts/check_biorxiv_form.py`).

**The arXiv account exists and the ORCID iD is linked to it**
(2026-12-02: account `roycelam`, submission agreement accepted,
licence CC BY 4.0, q-bio.GN selected). **The one thing still missing is
an endorsement**: the form refuses to advance with "You are not endorsed
for this archive", and the Start stage will not save without it, so the
file upload and the metadata stage are both behind it. The request email
went to `roycelam@umich.edu` with the code **`UC9QGI`**; who qualifies,
and who does not, is in `docs/JOURNAL_SUBMISSION.md` §4.

**One decision decides the order**, and it is the licence: the paper's
data-availability statement and the form's Comments field both cite the
release DOI, so the release that is cited has to be the one that
*contains* the manuscript being uploaded.

* **If you keep the manuscript exactly as it is** (the licence dropdown's
  choice is the arXiv perpetual licence, or you take CC BY 4.0 without a
  notice on the first page), the v2.3.0 archive already holds this
  `paper.tex` -- the two are byte-identical -- and the upload can go
  today:

  ```bash
  # 1. Register the arXiv account (two steps, a captcha and an email
  #    verification) -> https://arxiv.org/user/register
  #    username rollroyces, organization "Independent", archives q-bio

  # 2. Download the source archive from the latest "Compile Paper PDF" run
  #    (it holds deepcatch_v2_6_2.tar.gz) -- not a locally built copy
  gh run list --workflow compile-paper.yml --limit 1
  gh run download <run-id> -n deepcatch-arxiv-source

  # 3. Fill in the submission form and press "Submit Article" yourself
  #    (every field is written down in paper/BIORXIV_SUBMISSION.md §3a)
  ```

* **If you want the CC BY 4.0 notice on the first page** (prepared on
  `feat/arxiv-cc-by-notice`: the title block states the licence, the PDF
  is rebuilt, the bundle is re-verified and the PDF's guard now requires
  the notice before the abstract), that changes `paper/paper.tex` -- so
  the v2.3.0 archive no longer contains the manuscript you are
  uploading, and the release has to come first:

  ```bash
  # 4. Cut the release from the tree that carries the manuscript
  #    (ZENODO_SETUP.md §2-4; Zenodo archives a published release by
  #    itself, so this is a tag and a release, not a manual upload)
  git tag -a v2.6.2 -m "DeepCatch v2.6.2: <what changed>"
  git push origin v2.6.2

  # 5. Wire the minted DOI into CITATION.cff, the papers and the
  #    changelog -- test_release_doi_is_consistent.py names every
  #    surface that still disagrees
  ```

  One archive then serves both the preprint and the JOSS submission,
  which needs a release anyway: the v2.3.0 archive's `paper.md` predates
  JOSS's 2025 format change and is missing four of the sections JOSS
  asks for (`docs/JOURNAL_SUBMISSION.md`, the DOI row).

**bioRxiv was the first route and it is closed.** It rejected the
manuscript on 2026-11-25 because it requires an institutional
affiliation, and `Independent Researcher` is not an entity it will open
for. arXiv asks for none -- its own directions say *"If you are
unaffiliated you may enter 'Independent' as your organization"*.

**After the preprint**, in the same session and the same browser: the
ORCID record -- done on 2026-12-02: the open-ended Michigan employment
deleted (the M.S. is an education, ended 2024-08), the CUHK MSc
(Genomics and Bioinformatics, from 2026-09) added under Educations, the
release's DOI added as a work and the GitHub researcher-URL added
(`docs/SCHOLAR_VISIBILITY.md` §3.2), and the Zenodo record's creator
affiliation, whose exact string and its replacement are written out in
`ZENODO_SETUP.md` (a published record's metadata can be edited without
changing its DOI, so it is not a new version).

---

## 1. Re-run Jiang nested-CV (THIS WEEK — 1 hour once data is on disk)

**The single highest-value real-data validation you can do RIGHT NOW.**

What you need: Prof. Jiang's Table S1 xlsx (129 samples × 256 4-mer frequencies,
38 controls, 91 cancer across 6 types). This file was in the repo but removed
for privacy (commit `8c812c0`).

Steps:
```bash
# 1. Put the file at any of these locations
cp /path/to/Table_S1.xlsx ~/deepcatch/data/deepcatch_data.xlsx
# OR set the env var
export DEEPCATCH_DATA_DIR=/path/to/directory/containing/deepcatch_data.xlsx

# 2. Run the nested-CV Jiang pipeline (feature selection inside folds now!)
cd ~/deepcatch
source .venv/bin/activate
python run_jiang_analysis.py \
    -i data/deepcatch_data.xlsx \
    -o results/jiang_nested_cv/ \
    --top-k 50 --seed 42 --nested-cv --report

# 3. Compare with the old AUC (0.9845). Expect 0.96-0.98 with nested CV.
#    The old number had feature selection leakage (MWU top-50 on full data).
#    The new number is HONEST.
```

Expected output: `results/jiang_nested_cv/summary_report.md` with per-cancer-type
AUCs, nested-CV CIs, and selection stability analysis.

If you don't have the xlsx handy, contact the Jiang lab — they already know
about DeepCatch (see `results/prof_jiang_4mer_analysis/summary_for_professor_jiang.md`).

---

## 2. Validate the FLARE dataset longitudinal tracking (2-4 weeks)

We downloaded **GSE317007** (FLARE pipeline, 6 HNSCC patients × 2 time points,
ONT sequencing, 256 4-mer end-motif frequencies). DeepCatch's fragmentomics module
already validates against it (CG-depletion, AT-enrichment pattern confirmed).

**The downloaded copy is gone.** It lived at
`/tmp/GSE317007_motifs.txt.gz`, outside this repository, and has since
been cleared -- there is no copy here or on the NAS. Fetch it again
from GEO (open access; the deposit ships one processed 12×256 motif
matrix under its own name):

```bash
curl -L -o data/GSE317007_normalized_motifs_matrix.txt.gz \
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE317nnn/GSE317007/suppl/GSE317007_normalized_motifs_matrix.txt.gz"
```

`data/README.md` §3 and `docs/CADD_FLARE_VALIDATION.md` say the same
thing.

**What's needed for full validation:**
- Patient-to-timepoint mapping (which QA IDs are the same patient at C1D1 vs C5D1)
- Clinical response labels (RECIST: CR/PR/SD/PD)

**Action:** Email the FLARE authors (contact below) requesting the clinical
metadata. Template at `data/FLARE_CONTACT_TEMPLATE.md`.

Once you have the labels:
```bash
# Build a labels file (response 0/1 per sample)
cat > data/flare_labels.csv << EOF
sample,timepoint,response
QA08,baseline,1
QA14,C5D1,1
...
EOF

# Run fragmentomics monitoring analysis
python -c "
import sys; sys.path.insert(0,'.')
from scripts.run_jiang_pipeline import *
# Load FLARE data + labels → compute pre-post feature shifts
# → validate longitudinal tracking
"
```

---

## 3. Acquire real plasma cfDNA WGS data (2-6 months — start APPLICATIONS NOW)

These datasets have cancer + control labels AND raw cfDNA sequencing reads.
Each requires a Data Access Committee application (2-6 month turnaround).

| Dataset | Samples | Has Controls? | Access | Application |
|---|---|---|---|---|
| **Cristiano 2019 (DELFI)** | 545 (215 cancer, 330 healthy) | ✅ Yes | EGA: EGAS00001003828 | dbGaP: phs0034536 |
| **CAPP-Seq NSCLC MRD** (Newman 2016) | 40 patients, serial draws | N/A (MRD) | EGA | Contact authors |
| **PanSeer / Taizhou** | 123,115 enrolled | ✅ Yes | EGA DAC | Requires DAC approval |
| **Snyder et al. 2016** | Healthy cfDNA nucleosome maps | N/A | GEO: GSE71378 | Open access |
| **FLARE / GSE317007** | 6 pts × 2 time points | ❌ No | GEO | Open access ✅ **not on disk** — re-download (§2) |
| **GSE185307** (cfDNA meth) | 24 samples, cancer + controls? | Possibly | GEO | Check → download if accessible |

**Templates needed:**
- dbGaP Data Access Request (DAR) — use NIH's online system
- EGA Data Access Agreement — per-study, contact DAC
- Letter to dataset authors — see `data/CONTACT_TEMPLATES.md`

---

## 4. IRB + own clinical cohort (3-6 months to first samples)

The data that makes DeepCatch a product rather than a research project.

**Minimum viable clinical study:**
- Retrospective MRD cohort
- 100-300 resected NSCLC/CRC/HCC patients
- Serial post-op plasma draws (q3 months, 2 years follow-up)
- Recurrence outcomes from imaging (CT/MRI, RECIST)
- Matched WBC for CHIP subtraction

**Partners to approach:**
- Prof. Jiang's lab at CUHK (already collaborating) — HCC patients
- IRCSS Istituto Nazionale Tumori, Milan (FLARE authors) — HNSCC
- Any thoracic/GI oncology center with a biobank

**Template:** `data/IRB_STUDY_OUTLINE.md` (draft a 1-page study concept)

---

## 5. Assay development (parallel to clinical, 3-6 months)

The sweep tells you the production specs. Build it:

| Spec | Target | Current benchmark |
|---|---|---|
| Panel size | 100-500 loci (tumor-informed, per-patient) | 199 median (LUAD) ✅ |
| Error rate | ≤ 1e-4 (duplex UMI consensus) | Sim at 1e-4 → AUC 1.0 @ 0.1% |
| Depth | 20k-50k× on panel | Sim at 50k× → AUC 1.0 @ 0.1% |
| Matched WBC | Buffy coat WGS/WES (mandatory for CHIP) | Not yet modeled |
| Blood volume | 2 × 10 mL in Streck/cfDNA BCT tubes | — |
| Processing | ≤ 48h from draw to plasma isolation | — |

**Vendor contacts:** Twist Bioscience (custom panels), IDT (xGen cfDNA), Qiagen
(QIAamp cfDNA), New England Biolabs (NEBNext duplex UMI).

---

## 6. Longitudinal model redesign (Stage 2, 2-4 months)

The current CET honest baseline is AUC 0.49 — the longitudinal model needs
a redesign before it can claim a clinical benefit. The 2026 literature points to:

**Censored-Poisson Bayesian Latent-Growth Change-Point Detector**
("Seeing Below the Limit of Detection", 2026-06-10)
- Models measurements BELOW the assay LoD (flickering detects/non-detects)
- Jointly estimates tumor growth trajectory across serial draws
- Bayesian framework with change-point detection for emerging subclones
- Directly applicable to DeepCatch's Stage 2 — replaces the SPRT-based CET

**Implementation plan:**
1. Port the censored-Poisson model into `src/longitudinal/`
2. Calibrate with real serial cfDNA data (FLARE or own cohort)
3. Benchmark against the current honest baseline (AUC 0.49) — REQUIRE improvement
4. Do NOT make any performance claim until the benchmark is beaten

---

## 7. Papers & preprints

**The condition this section used to carry is met.** It was headed "when
you have at least one real-data result", and there are now several: the
held-out public validation (0.9444 on a publication that contributed no
training data), five further public plasma cohorts each scored with a
confound control, the leave-one-study-out transfer measurement, and the
methylation channel measured as a null on real public fragments.

**The preprint is the paper, and it is compiled.** The unit this section
described -- a spike-in benchmark plus real-plasma fragmentomics
validation -- is `paper/biorxiv_submission_v2.6.2.pdf` (11 pages, 2
figures), with the arXiv source bundle built and verified. What remains
is not writing but §0: the arXiv account, the licence choice, and the
**Submit Article** click. The venue map, the order, and the reasoning
behind it are in `docs/JOURNAL_SUBMISSION.md`: arXiv first, then **JOSS**
if the contribution is the software and **PLOS Computational Biology** (or
**Bioinformatics Advances**) if it is the measurement.

**One real-data item is still missing from it, and it is §1.** The Jiang
4-mer nested cross-validation needs Prof. Jiang's Table S1 file, which
was removed from this repository for privacy and has to come from the
lab. The preprint does not claim it. The figure this repository still
quotes for that cohort (0.9845) carries feature-selection leakage, so
the honest nested-CV number is unmeasured until the file is on disk.

---

## 8. Weekly operating rhythm

| Day | Action |
|---|---|
| Monday | Push branch, check CI, review open issues |
| Tuesday | Code: one improvement from the P1/P2 list |
| Wednesday | Data: contact one dataset author / apply for one access |
| Thursday | Analysis: re-run pipeline with latest data, update README |
| Friday | Review: verify all claims trace to computation; update PRODUCTION_ROADMAP |

---

## Quick reference: files created in this session

| File | Purpose |
|---|---|
| `p0-fixes` branch (5 commits, merged Aug 2026) | All code fixes, panel detection, Fisher/Strand scoring, context-aware sim, CHIP wiring, nested CV |
| `review/agent_review_2026-08-10.md` | Full external review + fix log |
| `docs/PRODUCTION_ROADMAP.md` | Production validation plan with literature references |
| `results/real_tcga_validation.json` | Panel AUC 0.921 verified (20 LUAD patients) |
| `/tmp/GSE317007_motifs.txt.gz` | Real cfDNA fragmentomics data (FLARE) — **downloaded once, since cleared**; re-download from GEO (§2) |

---

*This document is meant to be checked off. Update it as you complete items.*
