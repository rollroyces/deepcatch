# WP1 audit — findings, decisions, and the hardening backlog

**Status:** research use only. This document reports an audit and a set
of decisions it forces. It contains no new DeepCatch performance claim;
every DeepCatch number here is measured and artifact-backed, and every
competitor number is labelled as a published or vendor claim.

**Audit date:** 2026-12-13 · **Scope:** the DeepCatch repository, its
sibling pipeline, the NAS-mounted cohort archives, and the live FinaleDB
public API.

**Companion documents**
- `docs/beachhead/COMPETITOR_MATRIX.md` — the competitive field and what
  it implies for the beachhead
- `docs/beachhead/DATA_AVAILABILITY_AUDIT.md` — what data exists, what
  does not, and what a protocol can honestly be built on
- `scripts/check_beachhead_criteria.py` — the arithmetic that shows the
  success criteria are not jointly satisfiable as written

---

## 1. The headline findings

**1.1 The beachhead is a narrowing of the *question*, not of the code.**
There is **no** LI-RADS, LR-3, LR-4, GALAD, AFP, nodule-size,
Child-Pugh or 12-month-outcome logic anywhere in the repository — zero
data fields, only literature prose. `src/clinical/` is real (3,110 LOC)
but aimed at **gastric** markers (pepsinogen I/II, gastrin-17,
*H. pylori* IgG). `src/longitudinal/` is real (438 LOC) but is a
**simulator** end to end. The clinical layer has to be written, not
narrowed.

**1.2 The benchmark cohort cannot answer the beachhead question, and
this is a design fact rather than a data gap.** The 264 controls are all
`Healthy`. There is not one benign-liver-nodule, FNH, haemangioma,
adenoma or cirrhotic patient in the benchmark cohort. The one liver
contrast in the repository — HCC_J, AUC 0.7238 ± 0.0183 (5-seed pooled
OOF; DeLong 0.7484), sens@95% spec 0.3596 — is the **weakest** of the
cancers in the same table (LUAD 0.98255, OV 0.99716, BRCA 0.97556,
CRC 0.97391, OTHER_C 0.96451, PAAD 0.94356) and it is batch-confounded:
all 89 HCC samples come from one study, against 232 Cristiano + 32
Jiang healthy controls. The numbers are the headline channel's, read from
`results/per_cancer_sens_at_spec.json` and
`results/cross_study_finallydb.json`; the GC-corrected variant reads
0.7043 ± 0.0139 (DeLong 0.7221) for the same contrast
(`results/cross_study_finallydb_gc_corrected.json`).

**1.3 The success criteria as written are not jointly satisfiable.**
Sensitivity ≥90%, specificity ≥75% and NPV ≥97.5% cannot all hold at
the published LR-3 malignancy prevalence of 24.1%: at 90% sensitivity,
NPV ≥97.5% would require a specificity of **1.24**. The achievable NPV
at specificity 95% is 0.968; reaching 0.975 at that prevalence needs
sensitivity ≥92.3%. `scripts/check_beachhead_criteria.py` computes this
and validates the formula against the one published operating point
that carries all three numbers (the CLiMB trial's PPV of 12.6%).

**1.4 The API served a verdict from random weights.** With the
checkpoint absent, the service answered `200 OK` with
`"prediction": "cancer"` and `/health` certified `status="healthy"`,
`model_loaded: true`. It also read **any** file path the process could
read — a FASTA at an arbitrary path was read and turned into a cancer
verdict — and its CORS configuration was `allow_origins=["*"]` **with**
`allow_credentials=True`, so any web page could drive a local instance.
The REST API was also **not installable**: `pip install -e .` left
`import api.main` failing with `ModuleNotFoundError`, because `api/` and
`model/` were not in `[tool.setuptools] packages`.

**1.5 The published evidence carries the author's machine.** 15 committed
`results/*.json` artifacts contain the author's home directory, a
session-UUID path and a NAS mount path. The guard that scans for mount
paths only looks at `.md`, `.py` and `.sh` files, so it never saw them.

**1.6 14 numeric contradictions between documents, 18 stale or
overstated claims, and 14 claims with no artifact behind them.** The
full inventory is in §4. The three that matter most:

- The README's headline table still asserted the **+0.0077 motif
  representation gain** that `RESULTS.md` had already retracted (it was
  measured on a 98-of-627 cache, and the decisive control collapses the
  lift to the base).
- The README's "Pooled sens@99% spec" column held **DeLong CI lower
  bounds**, not sensitivities, for both external-validation rows.
- `paper/paper.tex` and `MODEL.md` publish **different paired-t
  statistics** for the same fusion delta (t = 49.22 vs t = 54.50), and
  neither is in the artifact.

---

## 2. What the audit changed in the repository

Fixed in this work package, each with a check:

| # | defect | fix | how it was checked |
|---|---|---|---|
| 1 | the API served untrained-model verdicts | explicit model state (`trained`/`untrained`/`absent`/`mismatched`/`error`); `/predict` returns **503** when no trained checkpoint is loaded; the classical-only path returns **no verdict** | exercised directly: with the checkpoint removed, ensemble → 503, classical → 200 with `ensemble_verdict: null` |
| 2 | `/health` certified a degraded service as healthy | `/health` now reports `model_state`, the checkpoint path and its **sha256**, and `status: "degraded"` when not trained | exercised: `status=degraded, model_state=absent` with the checkpoint removed |
| 3 | arbitrary server-side file read | the FASTA path is confined to `DEEPCATCH_DATA_ROOT` (default `<cwd>/data`), with a size limit; the request model became one model with one validator so the error names the real problem | exercised: outside-root → 422, missing → 422 (was a 500), traversal → 422, inside-root → 200 |
| 4 | wildcard CORS with credentials | an explicit origin list from `DEEPCATCH_CORS_ORIGINS`, defaulting to localhost only | exercised: `https://evil.example` → 400 with no allow-origin; `http://localhost` → 200 |
| 5 | the API was not installable | `api` and `model` added to `[tool.setuptools] packages`, `src/__init__.py` added, the tokenizer and checkpoint added as package data | built a wheel from a clean copy and installed it into a fresh venv: `import api.main` and `import model.tokenizer` both succeed, and the checkpoint loads |
| 6 | no response carried a version or its limitations | `version`, `limitations` and `model_state` added to `PredictResponse` and `HealthResponse` | asserted in the responses above |
| 7 | CI never installed the project and never tested the API | a new `install-and-api` job installs `".[dev,api]"`, imports the installed API, and runs `pytest api/` — the 11 billing tests that no job ran | the workflow's job count is guarded by `test/test_test_count_consistency.py`, which was updated with it |
| 8 | a collaborator's pull request was never tested | `pull_request` added to the CI trigger | — |
| 9 | the README asserted a retracted claim | the row is marked **superseded** with the reason and the artifact | the number stays in the three guard documents, so the pin still holds |
| 10 | a column of CI lower bounds was labelled a sensitivity | the column now carries `—` and the note says the bracket is the DeLong CI of the AUC | same |
| 11 | the Chinese README mis-described what 0.9567 is | the caption now says the value is the **no-harmonisation** run, which is what the artifact holds | — |
| 12 | the stated criteria were not jointly satisfiable, and nothing said so | `scripts/check_beachhead_criteria.py` computes the requirement and validates its own formula against a published operating point | run |

**Test counts are unchanged: 933 collected in `test/`, 1161 across
`pytest src test`, 11 in `api/`.** The new CI job runs the `api/` tests
explicitly rather than adding them to `testpaths`, so the pinned counts
do not move.

---

## 3. The decisions this audit forces

**D1 — Rewrite the success criteria so they are jointly satisfiable.**
Three coherent alternatives are set out in
`docs/beachhead/COMPETITOR_MATRIX.md` §4 D1. **Recommended: (a)
prevalence-anchored** — state the target at a *named* prevalence and
state NPV at that prevalence — because it is the only version that
cannot be made true by choosing a favourable cohort. (b)
triage-anchored (decision-curve net benefit) is the right *co-primary*
and is the only framing in which "reduce unnecessary MRI/biopsy" is
well defined.

**D2 — Name the primary-control definition before writing the
protocol.** Nodule-bearing, non-HCC, matched on cirrhosis aetiology and
on LR-3 versus LR-4; "HCC within 12 months" defined as histopathology
or follow-up MRI within 12 months (the PSMA study's standard). Without
this the protocol is not writable.

**D3 — Write the protocol as two tiers.** A retrospective tier that
quantifies the healthy-control bias using the 103 hepatitis-B and
cirrhosis plasma samples FinaleDB publication 6 already carries (public,
S3-verified, and the fetch path and label map already exist), and a
prospective tier that is the only thing that can answer the question.
Details in `docs/beachhead/DATA_AVAILABILITY_AUDIT.md` §8.

**D4 — Benchmark the imaging incumbent, not the blood-test incumbents.**
The comparator is LI-RADS (+AFP/GALAD) on the same patients, with the
PSMA PET/MRI LR-3 result (sens 92% / spec 95% / PPV 86% / NPV 97% at
24% prevalence) as the external reference point. Every blood-based
competitor answers a different question.

**D5 — Decide the billing/tiering posture.** 1,135 lines of billing
code are dead (never imported by the API), its 11 tests were never run
by any job, and `.github/SPONSORS.md` advertises metered API access,
"all 7 input modalities" and checkpoint hand-out — none of which the
code implements — beside "Not clinically validated; research use only".
This is the most likely first thing a clinical collaborator's legal
review trips on. **Either** implement the tiering on `/predict` and
make the advertised surface real, **or** remove the commercial
entitlements from the public tree.

**D6 — Decide the `results/*.json` machine-path policy.** The published
evidence carries the author's home directory and a NAS mount path.
Either regenerate the artifacts with the paths redacted, or accept
them and extend the mount-path guard to `.json` so they cannot be
reintroduced silently.

**D7 — Do not archive `src/longitudinal/`.** It is the only longitudinal
code in the repository, so archiving it would remove the beachhead's
spine. It is real, synthetic-only, with zero importers, zero tests and
zero artifacts: mark it **CORE / REBUILD-REQUIRED** and rebuild it
against real fragmentomics features (the BCD and Kalman cores are
reusable; `simulation.py` and the RL reward are not). The same applies
to `src/clinical/`: wrong *domain*, not wrong *code*.

---

## 4. The hardening backlog that is not yet done

Ordered by what blocks a clinical collaborator from evaluating the
beachhead. Items 1–12 are done (see §2), and so are the four that the
later commits closed; the rest are not, and the two that are **decisions
rather than work** are marked as such.

| # | item | effort |
|---|---|---|
| 13 | **P1** — pin the dependencies (every runtime and extra dependency is a `>=` range; no lock file) and add an upper bound to `requires-python` | M |
| ~~13~~ | **DONE** — the ranges now carry upper bounds, `requires-python` is bounded at `<3.15`, and `results/environment_snapshot.json` records the exact versions the committed numbers were produced in. The CI still floats its versions on purpose: a pinned numpy would make the newest Python leg of the matrix uninstallable, so the snapshot is the record and the bounds are the guard | — |
| 14 | **P1** — add auth, a per-key rate limit, a max sequence length and a `Content-Length` cap to the API; it is currently open | M |
| ~~14 (partly)~~ | **PARTLY DONE, and the rest is a decision** — the API now fails closed without a trained model, confines the data root, names an explicit origin list, reports its version and its limitations in every response, and refuses an arbitrary path. **Auth and per-key rate limits are not added**: they are the commercial surface, and D5 was decided by *removing* the commercial claims from the public tree rather than by building the service they would sell | — |
| 15 | **P1** — replace the CI jobs' ad-hoc package lists with `pip install -e ".[dev]"`; the CI environment is not the packaging environment, so a broken `pyproject.toml` could not fail CI | M |
| ~~15~~ | **DONE for the packaging environment** — the "Install the distribution and check the API contract" job installs `-e ".[dev,api]"` and runs the API's own tests, so a broken `pyproject.toml` fails CI. The other jobs still install ad-hoc lists, which is deliberate: they are the fast path and must not pay for torch | — |
| 16 | **P1** — redacted machine paths in the 15 committed `results/*.json`; extend the mount-path guard to `.json`, `.ipynb` and `.cast` | M |
| ~~16~~ | **DONE** — the 15 artifacts carry stable placeholders (`<repo>/`, `<sibling-pipeline>/`, `<nas>/`) and the scrubber refuses to move a number; the guard now reads `.json`, `.ipynb` and `.cast`, and the notebook and the three terminal recordings are scrubbed too | — |
| 17 | **P2** — the Tier-1 archive list: `src/variant_calling/`, `src/tissue_deconv/`, `src/priming/`, `src/synthetic_data/`, `models/` (empty), `build/`, `run_enhanced.sh`, `wiki/`, `validation/node/` — all have zero importers, zero artifacts and zero external referrers. Move, do not delete | S |
| 18 | **P2** — `run_bioinfo_validation.py` imports `validation_framework`, which does not exist in the repository; the Dockerfile copies it and its `CMD` runs a validation suite whose model imports are also dead | S |
| 19 | **P2** — `Dockerfile` label says version 2.3.0 while the project is 2.6.2; the image contains no `src/`, `api/`, `model/` or `results/` | S |
| ~~19 (the label)~~ | **DONE** — the label says 2.6.2. The image's *contents* are still not the project's; that part is not | — |
| 20 | **P2** — `MODEL.md` is titled v2.3.0 while `pyproject.toml` is 2.6.2, and the API's limitations string is sourced from it | S |
| ~~20~~ | **DONE** — the model card is titled v2.6.2, and the API's limitations string is asserted against it | — |
| 21 | **P2** — `include_attention` and `token_vocab_size` are accepted, read and never used; a contract lie | S |
| ~~21~~ | **DONE** — the two parameters are still accepted, because removing them would break a client that sends them, but their descriptions now say, in the generated API documentation, that they are accepted for compatibility, are not used, and do not change the answer. A field that is silently ignored is a field a client will build on | — |
| 22 | **P2** — `api/billing.py` writes its SQLite database inside the package directory, which is read-only in most installs | S |
| ~~22~~ | **DONE** — the store lives in the user's data directory, with `DEEPCATCH_BILLING_DB` to override it | — |

---

## 4a. Two more defects the audit's own work exposed

**Five of the seven modules in `validation/` cannot be imported.**
`validation/calibration.py`, `validation/decision_curve.py`,
`validation/permutation_test.py`, `validation/nested_cv.py` and
`validation/stratified.py` all import `validation_framework`, and that
module is **not in the repository** — the same missing module that
makes `run_bioinfo_validation.py` unrunnable (item 18 below).
`validation/delong_test.py`, `validation/power_analysis.py` and
`validation/confounders.py` do import cleanly. The consequence is that
the statistical toolkit the repository appears to have is partly
unusable, and anything that needed calibration or a decision curve had
to reimplement it. **The beachhead's evaluator implements its own
calibration slope/intercept, Brier, ECE and decision-curve net benefit
for exactly this reason**, and says so in the code.

**A specificity filter that reads the ROC's wrong axis.** The
evaluator's first version filtered the ROC on `fpr <= specificity` and
reported a sensitivity of 1.000 at every target. The ROC's first axis
is the **false positive rate**, so the condition "specificity at least
s" is `fpr <= 1 - s`. The wrong filter was not obviously wrong in
review: the ROC reaches `tpr = 1` while `fpr` is still 0.72, so the
last point passing the filter had a true specificity of 0.28. It was
caught by computing the same quantity by brute force over every
threshold, and the fixed values (0.9559 / 0.9118 / 0.7851 at
specificities 0.90 / 0.95 / 0.99) now agree with that independent
computation to four decimals. Those are the headline channel's readings;
the GC-corrected variant reads 0.9421 / 0.8650 / 0.6997
(`results/beachhead_arms_gc_corrected.json`).

---

## 5. The module inventory

| package | class | one-line reason |
|---|---|---|
| `src/fragmentomics/` | **CORE** | the DELFI feature extraction, the GC correction, the tumour-naive adapter and the decision-curve analysis — the measurement layer the beachhead stands on |
| `src/per_cancer_sens_at_spec.py` | **CORE** | already computes PPV at a stated prevalence, which is exactly what an LR-3-enriched cohort needs |
| `src/longitudinal/` | **CORE / REBUILD-REQUIRED** | the only longitudinal code; real but synthetic-only, zero importers, zero tests, zero artifacts |
| `src/ensemble/decision_threshold.py` | **CORE** | the fixed-specificity operating-point primitive |
| `src/foundation/label_control.py` | **CORE** | the single canonical null control, imported by 9 scripts and 14 tests — the guard for every null finding |
| `src/clinical/` | **EXPERIMENTAL** | real, reusable machinery; gastric/pan-cancer domain; needs AFP/GALAD/LI-RADS substitution, not deletion |
| `src/foundation/` (rest) | EXPERIMENTAL | off-beachhead |
| `src/fragma_ablation/` | EXPERIMENTAL | off-beachhead method, but its 65 tests and three artifacts are null/negative findings to preserve |
| `src/multimodal_fusion/` | EXPERIMENTAL | the natural host for the LI-RADS + AFP + GALAD fusion layer |
| `src/methylation/`, `src/methylation_gnn/` | EXPERIMENTAL | real channels; off-beachhead; heavy optional dependency |
| `src/screening_policy/` | EXPERIMENTAL | conceptually closest to the repeat-interval question; wrong population and entirely synthetic |
| `src/preprocessing/`, `src/ultrasensitive/` | EXPERIMENTAL | somatic-variant channels; `src/ultrasensitive/` is imported only by the test suite |
| `src/priming/`, `src/tissue_deconv/`, `src/synthetic_data/`, `src/variant_calling/` | **ARCHIVE** | zero importers outside their own tests, no artifacts, superseded or unrelated |
| `results/` | **CORE** | the null and negative findings themselves — do not touch |

---

## 6. What was not audited

- The scientific merit of the models (out of scope; a claims audit
  covers what is stated, not whether it is right).
- `docs/` beyond the files read, and `results/` beyond the artifacts
  named.
- Import counts are static-analysis counts: a package reached through
  `importlib` by file path, or through a shell script, would not
  appear. One such case was found and there may be more.
- Which of the 15 artifacts with leaked paths can be regenerated
  without the NAS was not audited.
