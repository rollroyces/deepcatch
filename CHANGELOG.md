# Changelog

All notable changes to DeepCatch are recorded here. The project follows
[semantic versioning](https://semver.org/); the Zenodo DOI for each
release is minted from the corresponding GitHub release.

## [Unreleased]

The work that has not been released yet goes here.

### Added

- **One way to ask for a coverage channel, and the numbers this release
  carries under the channel the project stands behind.** The repository
  carries one pipeline's worth of coverage features in two configurations
  -- the per-sample-normalised channel (`cn = c100 / median(c100)`, the
  standard DELFI ratio) and the GC-corrected one -- and the scripts asked
  for them in two different ways: the headline script took
  `--gc-correction / --no-gc-correction`, and the eight downstream
  scripts took `--representation {gc-corrected, per-sample-normalised}`.
  **Every script now takes `--representation`**, whose default is
  `per-sample-normalised`; the boolean is a **deprecated alias** that
  still works, still means what it always meant, warns when it is used,
  and is an **error** when it contradicts a `--representation` that says
  something else. The channel names, the default and the resolution rule
  live in **one** place now -- `scripts/representation.py` -- so a third
  script cannot spell a channel differently, and the artifacts the
  headline script writes record the channel they were measured on
  (`config.representation`) instead of leaving the reader to infer it from
  the file name.

  **The numbers this release carries are the per-sample-normalised ones**:
  the pooled cross-study AUC is **0.9770** (the GC-corrected variant
  reads 0.9684), and the beachhead's four contrasts read **0.9813** (HCC
  vs healthy), **0.9819** (HCC vs the Jiang healthy controls), **0.9590**
  (HCC vs hepatitis B and cirrhosis) and **0.9750** (HCC vs every
  control). **The bullets below that were written before the switch
  describe the GC-corrected variant**, and say so where the difference
  changes what a reader would conclude. The decision, the measurements
  behind it and the cost of the switch are in
  `docs/beachhead/GC_ARM_DECISION.md`.

- **The first three-arm measurement of the beachhead, and it answers the
  question the audit raised.** The retrospective tier measures whether
  the fragmentomics signal that separates HCC from healthy people also
  separates HCC from liver-disease patients -- the control type the
  LR-3 beachhead actually needs. **The control cohort is complete** --
  all 103 hepatitis-B and cirrhosis samples -- and because every HCC
  sample is Jiang while the healthy controls are 232 Cristiano and 32
  Jiang, the study-matched healthy contrast (HCC against the Jiang
  healthy controls only) is a separate reading from the mixed one.
  **The two channels disagree about which control set the signal is
  easier against, and both are reported.** On the GC-corrected variant
  the AUC is **0.9894** against hepatitis-B and cirrhosis plasma and
  0.9715 against healthy controls, so there the signal is *better*
  against liver-disease patients and the headline was **not** a
  healthy-control artefact; the study-matched contrast reads **0.9581**
  against the mixed 0.9715, so there the mixed contrast is the *easier*
  one. **On the headline channel the ordering is the other way round**:
  **0.9813** against healthy controls against **0.9590** against
  liver-disease plasma, so the beachhead's liver-disease contrast is the
  *weaker* one there, and the study-matched contrast reads 0.9819 against
  the mixed 0.9813, so there the mixed one is the harder. The calibration
  says the same thing: the slope against the liver-disease controls is
  **0.9821** on the variant and **0.5092** on the headline channel, and
  against healthy volunteers it is 0.613 and 0.5871 -- the same model and
  the same folds are over-confident against healthy volunteers and nearly
  calibrated against liver-disease patients on one channel and not on the
  other. What this does NOT establish is the beachhead's claim, because
  these controls are not nodule-bearing: the primary control set still
  does not exist. See `docs/beachhead/TIER1.md`.

- **The GC correction is a no-op on the axis it was built for, and the
  arm it produces inverts on a held-out publication.** The repository has
  been quoting **0.9684** (GC-corrected) beside **0.9770** (uncorrected)
  and explaining the difference as "GC-axis proxy detection". **That
  explanation is now measured to be wrong.** The GC loading -- the slope
  of a sample's per-bin coverage against the per-bin GC reference, which
  is exactly the axis the correction removes -- separates the classes at
  chance: **0.4506** in the mixed cohort and **0.5098** inside one
  study. The correction subtracts a *per-bin constant*, which the
  pipeline's per-study z-scoring removes by construction, so the
  corrected channel and the raw per-bin coverage are the same
  representation (both **0.9684**, against the per-sample-normalised
  channel's **0.9770**): the whole 0.0086 is the **per-sample median
  normalisation** that the correction drops as a side effect, and it
  survives inside one study and survives depth-orthogonalisation.
  **What settles it is the transfer**: on the held-out publications the
  per-sample-normalised arm reads **0.9444** on publication 7 and
  **0.7385** pooled, while the GC-corrected arm reads **0.2991** and
  **0.5261** -- the corrected arm *inverts* on publication 7, with an
  interval (0.1108-0.4874) that excludes chance. The control is the
  per-sample-normalised arm reproducing the committed external numbers
  exactly. **The recommendation is to stand on the per-sample-normalised
  channel** and re-measure the project's artifacts on it; the decision,
  the evidence and the list of artifacts are in
  `docs/beachhead/GC_ARM_DECISION.md`. The external-validation script
  now reproduces its committed artifact exactly and offers the corrected
  arm behind a `--gc-corrected` flag.
  Two of the scripts involved had the same silent bug -- the per-bin
  coverage files loaded in the manifest's order while `load5` returns
  its rows sorted, so the channel was written against the wrong samples
  with matching shapes and no error, producing two plausible answers for
  the same experiment. Both now recover the row order by matching the
  matrix's own copy of the channel and refuse to write if no candidate
  matches.

- **The beachhead's own arms, re-measured on the recommended channel.**
  `scripts/beachhead_evaluate.py` now takes
  `--representation {gc-corrected,per-sample-normalised}`, and each arm is
  checked against the committed artifact that measures it -- the
  uncorrected arm against `results/cross_study_finallydb.json` (0.9770),
  the corrected one against `results/cross_study_finallydb_gc_corrected.json`
  (0.9684), so the evaluator refuses to report a number it cannot
  reconcile with the artifact. **Both cohorts in a contrast are loaded
  through the same channel**: a control set loaded through the other
  channel is not a harder control set, it is a different measurement.
  On the per-sample-normalised channel the beachhead's four contrasts read
  **0.9813** (HCC vs healthy), **0.9819** (HCC vs the Jiang healthy
  controls), **0.9590** (HCC vs hepatitis B and cirrhosis) and **0.9750**
  (HCC vs every control) -- but the calibration slope against the
  liver-disease controls is **0.509**, against the corrected arm's 0.9821.
  **Neither arm dominates: the corrected channel fails the transfer (it
  inverts on a held-out publication, which no recalibration can repair)
  and the per-sample-normalised one fails the calibration, which is
  exactly what the protocol's recalibration step exists to fix.**

- **The depth measurement on the recommended channel, and the motif block
  on it too.** The depth invariance script and the model-design script
  both take `--representation` now, and on the per-sample-normalised
  channel the depth measurement reads a headline of **0.9770** with a
  depth-orthogonalised headline of **0.9774** -- the signal does not move
  when the depth axis is removed -- and a deep-to-shallow transfer of
  **0.9432** with a depth-specific drop of **0.0222**, against the
  corrected arm's 0.9097 and 0.0367. **Dividing a library by its own
  median coverage removes the depth axis from the representation**, so
  the channel that transfers is the one that is depth-invariant by
  construction, and the channel that inverts on a held-out publication is
  the one that carries the depth. The motif configuration reads a pooled
  **0.9833** on the same channel against the corrected arm's 0.9797 -- and its
  transfer failure is **not** a representation artefact, because its
  transfer was measured against a per-sample-normalised base in the first
  place.

- **The environment the numbers were produced in, and the data they were
  produced from.** Two provenance gaps, both closed.
  `results/environment_snapshot.json` records the interpreter, the platform
  and the exact version of every package the analysis imports (numpy
  2.4.4, scipy 1.17.1, scikit-learn 1.8.0, pandas 3.0.2, ...), because a
  number that does not say what produced it is a number a reader has to
  take on trust; and the dependency ranges in `pyproject.toml` and
  `requirements_py.txt` now carry **upper bounds**, so a future major
  release cannot quietly change a committed figure. The CI still floats
  its versions on purpose -- a pinned numpy would make the newest Python
  leg of the matrix uninstallable -- so the snapshot is the record and the
  bounds are the guard. Separately, the liver-disease cohort's manifest
  is committed with the **sha256 of every one of the 103 fragment files**,
  and the two beachhead artifacts record that manifest's digest, so the
  cohort behind the liver-disease contrasts can be checked without the
  NAS and without the machine.

- **The last of the audit's hardening backlog, the mechanical parts.** The
  machine paths in the notebook and in the three terminal recordings are
  gone and the mount-path guard now reads `.ipynb` and `.cast` as well as
  the documents, so they cannot come back silently; the dependency ranges
  carry upper bounds and `requires-python` is bounded at `<3.15`; the
  Dockerfile's label and the model card's title both say 2.6.2 instead of
  2.3.0; and **the billing store's SQLite file no longer lands inside the
  package directory** -- it used to, which is read-only in most installs,
  so the first call to the store would have failed on exactly the
  machines where an installed package is meant to run. It now lives in
  the user's data directory, with `DEEPCATCH_BILLING_DB` to override it.

- **The API's contract, where it lied.** `include_attention` and
  `token_vocab_size` were accepted, read and then dropped: nothing in the
  served path uses them. They are kept -- removing them would break a
  client that sends them -- but their descriptions now say, in the
  generated API documentation, that they are accepted for compatibility,
  are not used, and do not change the answer. A field that is silently
  ignored is a field a client will build on.

- **The beachhead's standard evaluator, and the three defects its first
  version had.** `src/beachhead/evaluator.py` scores every arm the same
  way and reports the AUC with a DeLong CI, the sensitivity at fixed
  specificities, the PPV and NPV **at a stated prevalence**, the
  calibration, the decision curve's net benefit and the subgroup AUCs.
  The prevalence is an input, never an assumption in the code, because
  the same scores give a PPV of 0.12 in a general cirrhosis population
  and 0.53 in an LR-3-enriched one. Every result carries an
  `evidence` label -- `measured` or `simulation` -- so a dilution
  curve's numbers cannot be quoted as a measurement.
  `scripts/beachhead_evaluate.py` **reproduces the committed headline
  of the arm it was asked for -- 0.9770 on the per-sample-normalised
  channel, 0.9684 on the GC-corrected one -- or it refuses to report
  anything else**, which is what makes it usable as a comparator: on the
  headline channel the evaluator reads 0.9813 (CI 0.9732-0.9894) with
  sensitivity 0.9559 at 90% specificity, and its calibration slope is
  **0.5871** -- the scores are over-confident, which matters as much as
  the ranking.
  Two defects were found while building it and are recorded in
  `docs/beachhead/AUDIT_SUMMARY.md` §4a: **five of the seven modules in
  `validation/` cannot be imported** (`calibration`, `decision_curve`,
  `permutation_test`, `nested_cv` and `stratified` all need the
  `validation_framework` module, which is not in the repository), so the
  evaluator implements its own calibration and decision curve; and a
  **specificity filter reading the ROC's wrong axis** -- the ROC's first
  axis is the false positive rate, so "specificity at least s" is
  `fpr <= 1 - s`, and the wrong filter reported a sensitivity of 1.000
  at every target because the ROC reaches `tpr = 1` while `fpr` is still
  0.72. The fixed values (0.9421 / 0.8650 / 0.6997 at specificities
  0.90 / 0.95 / 0.99) agree with a brute-force computation over every
  threshold. The PPV and NPV are stated at the LR-3 malignancy
  prevalence of 0.2407, not at the cohort's own class balance.
  The third defect surfaced while the longitudinal arms were being built:
  **an operating point above every score divided by zero** (the
  threshold predicts nothing, so the PPV's numerator and denominator are
  both zero). The fix guards the denominator and writes an undefined
  quantity as `null` rather than as `NaN`, which is not valid JSON and
  which would read as a number if it did parse.

- **The longitudinal score's schema, its six arms, and the confounders
  measured on the real specimens.** `src/beachhead/longitudinal.py` declares
  what one draw contributes (seven interpretable summary features, because
  a difference taken over 63,246 numbers is neither interpretable nor
  stable), what the clinical layer has to contribute (LI-RADS, AFP,
  AFP-L3%, DCP, age, sex, nodule size, Child-Pugh, aetiology -- none of
  which exists in any cohort this repository can read), and how the two
  draws are compared. **A missing clinical input fails closed**: an arm
  that is given neither AFP-L3% nor DCP raises instead of quietly
  becoming "cfDNA-only" and being reported as GALAD.
  The comparison between two draws is taken in **calibrated** space --
  each draw is z-scored against the reference distribution of its own
  library-prep batch, where the reference is a pooled QC plasma rather
  than the batch's own patients, because a retrospective cohort that runs
  its cases and its controls in different batches would otherwise have the
  calibration take the signal away with the batch.
  **Every longitudinal number in this repository is a simulation**, and the
  artifact says so: no cohort available here contains a patient with two
  draws. In the synthetic cohort, where the signal is planted in the
  delta, the calibrated delta arm reads **0.7209** where the single-sample
  arm reads **0.5443**, and the uncalibrated delta arm's **0.7718** is the
  same signal plus the batch confound the calibration removes.
  `scripts/beachhead_confound_stress.py` measures the confounders that
  *can* be measured on the real specimens, and the GC one has a sign
  nobody expected: **the GC correction costs accuracy rather than gaining
  it -- 0.9684 with the correction against 0.9770 without** -- so part of
  the headline's accuracy sat on the GC-confounded coverage channel, and
  this cohort could not say whether that channel carries biology, a
  library artefact or a label proxy. **The GC attribution answered that
  question**: the GC axis carries no class signal at all (0.4506 in the
  mixed cohort, 0.5098 inside a single study), and what the correction
  actually changed was that it drops the per-sample median normalisation
  along with the GC curve. So the channel the headline now stands on is
  the one that never carried the GC confound to begin with. The
  liver-disease controls score *below* the
  healthy ones (0.3560) while HCC scores above both, so the score is
  monotone in liver severity. **The nodule size, LI-RADS, AFP and
  Child-Pugh cannot be measured at all** -- no cohort here carries them --
  and that is the gap that matters: the comparison the product makes
  against imaging and GALAD is impossible until they arrive with the
  specimens.

- **The project's direction is now the LR-3 / LR-4 indeterminate liver
  nodule beachhead, and it has been audited before it is built.** The
  audit is in `docs/beachhead/`. Three findings set the shape of
  everything that follows.
  **The clinical layer does not exist yet.** There is no LI-RADS,
  LR-3, LR-4, GALAD, AFP, nodule-size, Child-Pugh or 12-month-outcome
  field anywhere in the repository -- only literature prose.
  `src/clinical/` is real (3,110 LOC) but fuses **gastric** markers
  (pepsinogen I/II, gastrin-17, *H. pylori* IgG), and `src/longitudinal/`
  is real but is a simulator end to end. Both are marked
  CORE / REBUILD-REQUIRED rather than archived, because they are the
  only code of their kind here.
  **The benchmark's controls cannot answer the question.** All 264 are
  `Healthy`; there is not one benign liver nodule, FNH, haemangioma,
  adenoma or cirrhotic patient in the cohort. The one liver contrast
  that exists -- HCC_J at 0.7043 +/- 0.0139, sens@95% spec 0.3596 --
  is the weakest of the six cancers in the same table (LUAD 0.9825, OV
  0.9930) and is batch-confounded: all 89 HCC samples come from one
  study.
  **The stated success criteria are not jointly satisfiable.** At the
  published LR-3 malignancy prevalence of 24.1% (13 HCC of 54 LR-3
  observations), sensitivity >=90%, specificity >=75% and NPV >=97.5%
  cannot all hold: at 90% sensitivity, NPV >=97.5% would need a
  specificity of 1.24. `scripts/check_beachhead_criteria.py` computes
  this and validates its own formula against the one published operating
  point carrying all three numbers (the CLiMB trial's PPV of 12.6%).
  The audit also produced a competitor matrix (no blood-based test was
  found that triages LR-3 nodules) and a data-availability audit: the
  **103 hepatitis-B and cirrhosis plasma samples FinaleDB publication 6
  already carries** are public, S3-verified and fetchable today, and
  they are the first liver-disease control set this project could ever
  have used.

### Changed

- **The default representation flipped: the per-sample-normalised channel
  is the headline (0.9770), the GC-corrected channel is the variant
  (0.9684).** `scripts/cross_study_finallydb.py`'s default coverage
  channel is now the per-sample-normalised one -- expressed as
  `--representation`, whose default is `per-sample-normalised` -- and the
  channel the pipeline stands behind is the one the DELFI loader builds:
  `cn = c100 / median(c100)`. The
  decision was recorded in `docs/beachhead/GC_ARM_DECISION.md` and taken
  on 2026-12-15; this entry records what it changed.
  **The reason is transfer, not the in-cohort number.** On the held-out
  publications the per-sample-normalised arm reads **0.9444** on
  publication 7 and **0.7385** pooled over the publications carrying both
  classes, while the GC-corrected arm reads **0.2991** and **0.5261** --
  the variant *inverts* on publication 7, with an interval that excludes
  chance. Mechanistically, dividing a library by its own median coverage
  removes the depth axis from the representation, so the headline channel
  is depth-invariant by construction (depth-orthogonalised headline
  **0.9774** against the base's 0.9770, deep-to-shallow transfer
  **0.9432** against a size-matched random split's **0.9653**, depth-specific
  drop **0.0222**, and the shallowest depth stratum separating at **0.9812**)
  while the variant carries the depth (0.9668 against 0.9684, 0.9097, 0.0367,
  0.9722).
  **What the switch cost, stated plainly.** The GC axis still carries no
  class signal (0.4506 in the mixed cohort, 0.5098 inside one study), so
  the 0.0086 between the two arms was never a GC-axis proxy; it was the
  per-sample median normalisation the correction drops as a side effect.
  And **neither arm dominates**: the headline channel separates the
  beachhead's four contrasts well (HCC vs healthy **0.9813**, vs the
  Jiang healthy controls **0.9819**, vs hepatitis B and cirrhosis
  **0.9590**, vs every control **0.9750**) but its calibration slope
  against the liver-disease controls is **0.5092** against the variant's
  0.9821, and the liver-disease contrast is now the *weaker* of the two
  (0.9590 against 0.9813, where the variant read 0.9894 against 0.9715).
  The headline is the right arm because an inversion on a held-out
  publication is not repairable by a recalibration and an over-confident
  score is; the protocol's recalibration step exists to repair the
  calibration.
  **The artifacts are renamed by the arm they measure.** The canonical
  file name is now the headline channel's measurement and the
  `_gc_corrected` suffix marks the variant:
  `results/cross_study_finallydb.json` (0.9770) beside
  `results/cross_study_finallydb_gc_corrected.json` (0.9684),
  `results/beachhead_arms.json` beside
  `results/beachhead_arms_gc_corrected.json`,
  `results/fragment_depth_invariance.json` beside
  `results/fragment_depth_invariance_gc_corrected.json`, and so on for
  the model-design, feature-family, representation-role, signal-mechanism,
  extra-cohort, split-balance and fusion measurements. The three
  `*_per_sample_normalised.json` files that held the same measurements
  under a suffix are superseded by the canonical names and were removed:
  two sources of truth for one number is the drift this repository's
  guards exist to prevent. Every artifact now records the channel it was
  measured on in a `representation` field.
  **The negative findings are kept.** The motif block's transfer failure
  is still a failure -- and it was never a representation artefact,
  because it was measured against a per-sample-normalised base from the
  start; the 6-mer family's in-domain margin narrows (it fits the
  cohort better than the base, 0.9917 against 0.9770, but the base is
  stronger than it was) and its transfer is still at the null; the
  family's own permutation still reads 0.4840. On the 120-sample
  subset the family's advantage is gone on this channel: the 6-mer end
  profile reads **0.9082** against the base's **0.9089**, where the
  GC-corrected channel read 0.9238 against 0.8834 -- the family's
  apparent lift was partly the per-sample median normalisation it was
  competing with. On the cohort the same reading is +0.0088 for the
  6-mer family over the base (0.9858 against 0.9770), against +0.0191
  on the variant: the carrier is the same and its size as a
  representation gain is not. The permuted family falls to 0.9682 on the
  headline channel (0.9529 on the variant), so the lift is in the
  assignment of the values to the samples and not in the width of the
  block.
  **The model-design comparison, re-measured on the headline channel.**
  The baseline reads **0.9770**, the rank-mean ensemble of the arms
  that pass the true-confound control **0.9756** (below the baseline),
  and the ensemble of every arm **0.9806** -- a lift of +0.0035 that the
  control catches: the ensemble reads 0.6145 against the baseline's
  0.4755 in the study-confounded direction, because the
  gradient-boosting arm inside it separates the two studies (0.9768).
  The 1D convolutional network over the 5 Mb profile reads 0.9289
  against the flat profile's 0.9522, unchanged by the switch -- that arm
  does not touch the 100 kb coverage channel the correction rewrites.
  The motif block's configuration reads **0.9785** with a permuted-label
  null of 0.4703 and a true-confound control at 0.4587; permuting the
  motif vectors among the samples gives 0.9787, and 256 noise columns
  give 0.9781, and a sparse-noise control gives 0.9780 -- so the
  motif block's in-domain margin is not a representation gain on this
  channel either.
  **The depth split's class-balance check, re-measured.** The
  unstratified split reads 0.9386 and overstates the depth-specific
  part of the drop as 0.0267; the label-stratified split reads 0.9432
  and the depth-specific part is **0.0221**.

### Fixed

- **The API served a cancer verdict from random weights.** With the
  checkpoint absent it answered `200 OK` with `"prediction": "cancer"`
  and `/health` certified `status="healthy"`. The model state is now
  explicit (`trained` / `untrained` / `absent` / `mismatched` /
  `error`), `/predict` returns **503** when no trained checkpoint is
  loaded, the classical-only path returns no verdict, and `/health`
  reports the checkpoint's path and sha256 with `status: "degraded"`
  when the service cannot answer.
- **The API read any file path it was given.** A FASTA at an arbitrary
  path was read and turned into a verdict. Paths are now confined to
  `DEEPCATCH_DATA_ROOT` with a size limit, and the request model was
  merged into one so the error names the real problem instead of the
  wrong field.
- **The API's CORS was `allow_origins=["*"]` with credentials**, so any
  web page could drive a local instance. It is now an explicit origin
  list from `DEEPCATCH_CORS_ORIGINS`, defaulting to localhost.
- **The REST API was not installable.** `pip install -e .` left
  `import api.main` failing, because `api/` and `model/` were not
  packaged. Both are now, with the tokenizer and checkpoint as package
  data, and a clean wheel installs and serves the model.
- **Every API response now carries a version and its limitations.**
- **CI never installed the project and never tested the API**, and a
  collaborator's pull request was never tested at all. There is now an
  `install-and-api` job and a `pull_request` trigger.
- **The README still asserted the +0.0077 motif representation gain
  that the repository had already retracted**, and its "Pooled
  sens@99% spec" column held DeLong CI lower bounds rather than
  sensitivities for both external-validation rows. Both rows are fixed
  in the English and the Chinese README, and the Chinese README's
  description of the 0.9567 figure (it is the no-harmonisation run,
  not the no-GC run) is corrected.

### Added

- **The headline is not a sequencing-depth artefact, and the assay can
  run shallow.** The external validation's own depth control says
  something uncomfortable -- on publication 7 the model's AUC is 0.9444
  and regressing the score on the sequencing depth drops it to 0.7436,
  while the depth alone separates at 0.5342 -- so the question was put
  to the flagship cohort itself, three ways, by
  `scripts/fragment_depth_invariance.py`.
  **The conservative reading:** with the depth regressed out of the
  score, the base falls from **0.9684** to 0.9612; with the depth axis
  regressed out of the *features* -- per study, fitted on the train
  folds only, the same discipline the GC correction uses -- it reads
  **0.9668**. The score barely tracks the depth (correlation -0.0785,
  and -0.0408 after the orthogonalisation), and the depth alone reads
  0.5018: a median 39,503,181 fragments in the cancers against
  37,946,867 in the controls separates nothing.
  **The reading that decides the product:** split within each study AND
  within each class, so "deep" cannot be confounded with either, a model
  trained on the deep half and scored on the shallow
  half reads **0.9097** -- but a *random* split of the same size reads
  **0.9464**, so the depth-specific part of the drop is 0.0367 and the
  rest is the cost of halving the training set. A screen trained and
  scored inside the shallow half reads 0.9241. And scored inside four
  depth strata the AUC is flat: **0.9722** in the shallowest quartile
  (median depth 30,090,606) against 0.9686 in the deepest (48,914,848).
  **The class stratification is load-bearing:** splitting on the depth
  alone lets the class balance drift between the halves -- the
  unstratified deep half comes out 62.7% cancer against the cohort's
  57.9%, because the cancers are the deeper libraries -- so the
  unstratified split reads 0.8897 and overstates the depth-specific part
  of the drop as 0.0567, while the stratified split reads 0.9097 and
  0.0367. The committed numbers are the stratified ones
  (`scripts/check_depth_split_balance.py` measures both).
  **What this licenses:** the flagship number is not a depth artefact,
  the assay can run shallow, and the product must be trained at the
  depth it runs at. The publication-7 control stands unchanged -- it is
  a depth-trained model on shallow data, which is a different
  measurement.

- **The assay's cost in reads, computed from the cohort's measured depth
  rather than assumed.** `scripts/sequencing_cost_model.py` turns the
  specification into arithmetic anchored on what is actually in the
  feature cache: the cohort's measured depth is 2.1x genome coverage (a
  median 38,774,835 fragments of a median 167 bases), which is
  **77,549,670** reads and 11.632 Gb -- so the benchmark's own depth
  sits inside the published $500-1,500 band for 50M-100M reads. The panel
  arm is priced at both depths the repository has actually measured
  rather than the range it quotes, and its width is derived from the
  repository's own measured panel geometry -- 199 loci (the cohort's
  median tumour-informed panel) at 9,000 bp of capture per locus,
  1,791,000 bp in total, with the capture width stated as an input:
  107,245,509 reads at 5,000x (1.383x the
  whole-genome benchmark) and 1,072,455,090 at 50,000x, or **13.829x** the
  benchmark's. Tens of thousands of times deep over a small target buys
  far more depth per locus than a genome-wide assay does, so the two
  designs are not interchangeable and the whole-genome arm is already the
  cheap one. The artifacts are
  `results/fragment_depth_invariance.json` and
  `results/sequencing_cost_model.json`; the analysis is
  `docs/AI_LEVERAGE_PLAN.md` §4.2e.
- **The end-motif family's in-domain signal was identified -- and it is not
  biology.** The 6-mer family reads 0.9917 on the cohort's own protocol
  against the GC-corrected 5-channel profile's 0.9684, and the pattern
  repeats for every length of the word, so it looked like a third
  candidate representation. It is not: the family does not transfer
  (0.5460 for the 6-mer and 0.5776 for the 4-mer on an unseen study,
  against their own permuted controls, where the base transfers at
  0.9361), and the in-domain lift was a fit to the training cohort.
  **What carries it was measured rather than guessed.** The signal is
  spread over the 4,096 6-mers, not concentrated in a motif: the top
  ten hold a share the permuted-label null also produces, the strongest
  single 6-mer reaches **0.514547** against the null's 0.192816, and the
  two studies' strongest 6-mers share nothing (Cristiano's AGGCAA against
  Jiang's AGATAG) -- a signal that points at different motifs in
  different studies is not biology.
  The candidates are one by one ruled out: the GC axis (the
  per-sample coordinate reads **0.4697** as a score, measured with both
  the per-chromosome reference the repository falls back to and the exact
  per-100kb-bin reference built from the genome -- and the headline
  reads 0.9683 with the exact one against the committed 0.9684, so it
  does not lean on the reference's granularity), the depth and coverage
  (the number of observed 6-mers reads 0.5000), the GC and CpG
  composition (the groups' mean strengths are flat), the study (the
  true-confound control reads 0.4534/0.4823) and the read length (the
  family's separation survives inside every read-length group).
  **FinaleDB's sample ids also say something about the cohort**: Jiang's
  controls are a different sample series ("CN") from its cancers ("HN",
  "HOTN"), and the family separates those two series perfectly
  (**0.9999** inside Jiang against 0.9863 inside Cristiano), so two
  thirds of its pooled lift sits in the study whose class is aligned
  with its sample series. The base does not lean on that subset
  (0.9683 pooled, 0.9697 and 0.9656 per study), so the headline is
  safe -- but the motif block's in-domain lift may not be quoted as a
  representation gain. The artifacts are
  `results/fragment_motif_attribution.json` and
  `results/fragment_signal_mechanism.json`; the analysis is
  `docs/AI_LEVERAGE_PLAN.md` §4.2d.

- **The in-domain lift of the motif families was a fit to the training
  cohort, not a better representation.** §4.2b measured the 6-mer end
  profile *alone* against the GC-corrected 5-channel profile *alone*:
  **0.9917** against the base's **0.9684** (+0.0233, paired p = 0.0002,
  5/5 seeds), higher than the two of them together (0.9875), because the
  63,246 base dimensions crowd out the family's directions in the same
  200-component PCA. The same holds for every length of the word -- the
  4-mer alone reads 0.9860 against the 0.9788 it reads when the base is
  added to it, and the 5-mer alone 0.9896 against 0.9835.
  **And none of it transfers.** On the repository's own leave-one-study-out
  benchmark, with the same harmonization, the same seeded PCA and the
  same classifier and only the representation swapped, the families read
  **0.5460** (6-mer) and **0.5776** (4-mer) on the held-out publication
  against a permuted family at 0.53 and a permuted-label null at 0.52 --
  indistinguishable from their own controls -- while the base they beat
  in-domain transfers at **0.9361** (and 0.6805 in the other direction,
  where the families read 0.5781 and 0.5857).
  The per-cancer breakdown on the held-out publication agrees (LUAD
  0.6881 and PAAD 0.5884 with the family, against 0.7301 and 0.8412),
  and the family's in-domain per-cancer table even reads CRC **1.0000**,
  the signature of a representation that has memorised the cohort.
  **So there is no third representation.** The GC-corrected 5-channel
  profile stays the one, and the in-domain lift of the motif block and of
  the longer end-motif words may not be quoted as representation gains.
  What survives is the identity of the carrier: the signal is finer
  end-sequence composition, not GC, not fragment length, not the
  chromosome. The artifacts are
  `results/fragment_representation_role.json` (the in-domain role),
  `results/fragment_family_transfer.json` and
  `results/fragment_family_transfer_motif4.json` (the transfer); the
  analysis is `docs/AI_LEVERAGE_PLAN.md` §4.2b and §4.2c.

- **The 6-mer end profile replaces the 5-channel profile -- it does not
  add to it.** §4.2a measured the 6-mer end profile *added to* the
  GC-corrected 5-channel profile, because that is how the committed
  motif block was measured, and that measurement cannot say what role
  the family plays: a second channel and a replacement read the same way
  when they are added to the same base. `scripts/fragment_representation_role.py`
  measures the arms that tell them apart -- the family alone, the base
  alone, and the two together -- at three PCA budgets, with the family's
  own values permuted among the samples as the control.
  **The 6-mer profile alone reads 0.9917**, against the base's **0.9684**
  (+0.0233, paired p = 0.0002, 5/5 seeds): higher than the base *and*
  higher than the two together (0.9875), because the 63,246 base
  dimensions crowd out the family's directions in the same
  200-component PCA. Its per-seed spread is 0.0016 against the base's
  0.0089, and it is not a narrow-PCA artefact: between a 200- and an
  800-component budget the base gains 0.0052 and the family gains
  0.0009.
  The controls: the family's own permutation reads 0.4840, the shared
  foldwise label null 0.4992, the true-confound control 0.4656/0.4823,
  and the depth and coverage control is clean -- the number of observed
  6-mers reads **0.5000**, exactly chance, so the signal is not a depth
  proxy, and neither the coverage nor the distribution's entropy adds
  anything to the family.
  **This is in-domain** (627 samples, cross-validated inside the
  training cohort). The repository's tumour-naive claim rests on
  *transfer*, and the family has no leave-one-study-out or external
  cohort number yet; nor does this settle whether the 5-channel profile
  has anything left to contribute, because the "base + 6-mer" arm is a
  conservative test of addition -- the fair test is a score-level
  fusion, which this repository already has.
  **The pattern holds for every length of the word**, not only for the
  6-mer: the 4-mer family alone reads 0.9860 against the 0.9788 it reads
  when the base is added to it, and the 5-mer alone reads 0.9896 against
  0.9835 -- so the configuration this repository has quoted as "the
  profile plus the 4-mer block" was being diluted by the profile.
  **Superseded in the entry above**: the transfer measurement that
  followed shows that none of this survives leaving the training cohort,
  so "replaces" was too strong a word -- the family replaces the base
  *inside* the cohort and nothing outside it.
  The artifacts are `results/fragment_representation_role.json` (the
  6-mer), `results/fragment_representation_role_motif5.json` and
  `results/fragment_representation_role_motif4.json`; the analysis is
  `docs/AI_LEVERAGE_PLAN.md` §4.2b.

- **The motif block was taken apart, and the signal has a shape: it is the
  length of the end-motif word.** The complete-cache measurement left one
  question open -- the lift is per-sample and every control is clean, but
  what is the signal? The motif block is a 256-dimensional summary of
  10-150 million fragments per sample and the fragments are still on the
  share, so `scripts/fragment_feature_families.py` computes seven
  families in one streaming pass per file (the end-motif profile at
  3/4/5/6-mers, the fragment-length profile, the end GC and CpG-end
  fraction, the end GC per chromosome) and measures each the way the
  motif block was measured: added to the base matrix, on the benchmark's
  own protocol, with the family's own values permuted among the samples
  as its control.
  **The lift rises monotonically with the k-mer length** -- +0.0057 at
  3-mers, +0.0104 at 4-mers, +0.0151 at 5-mers, +0.0191 at 6-mers --
  while the end GC (-0.0001), the per-chromosome GC (-0.0004) and the
  fragment-length profile (+0.0017) carry nothing: the carrier is finer
  end-sequence composition, not GC, not nucleosome length, not
  chromosome.
  The 6-mer end profile reads **0.9875** against the base's **0.9684**
  (the base reproduces the committed headline to four decimals); the
  permuted control falls to **0.9529** (the width alone lowers the AUC,
  the same dilution the 256 noise columns show), the shared foldwise
  label null reads 0.4967-0.5004 for every arm, and the true-confound
  control reads 0.4534-0.4788, so no arm separates the studies. The
  4-mer row is the check that this is the measurement it claims to be:
  the committed representation recomputed genome-wide reads 0.9788
  against the committed configuration's 0.9779.
  The carrier was first identified on a 117-sample subset -- 0.9238 for
  the 6-mer profile against the subset base's 0.8834 -- and then measured
  on the whole cohort.
  **The 6-mer end profile is a third candidate representation and now a
  cohort number**; whether it becomes the headline is the author's
  decision, since it would move every number the repository quotes
  against the base. The artifacts are
  `results/fragment_feature_families_cohort.json` (the cohort) and
  `results/fragment_feature_families.json` (the subset); the analysis is
  `docs/AI_LEVERAGE_PLAN.md` §4.2a.

### Changed

- **The motif configuration's +0.0077 was a property of the cache, and on a
  complete cache it is a different number.** The repository's second
  tumour-naive benchmark -- the GC-corrected 5-channel profile plus the
  256-dim 4-mer end-motif block -- reads 0.9761 against the headline's
  0.9684, and the documents described that gap as "the end-motif
  representation adds +0.0077". The motif cache has now been completed --
  all 627 samples of the cohort, twice: the legacy sampling and a
  genome-wide one -- and the configuration was measured again at the four
  corners of the design (coverage x sampling) with the same protocol and
  the same gates.
  **The number moves with the cache**: 0.9761 at 98 vectors, 0.9880 at
  480, 0.9779 at 627. And the reason is measured rather than guessed: the
  samples without a motif vector are **not a random subset**, because the
  FinaleDB sample ids sort by class, so at an intermediate cache the
  samples still missing were **100% cancer in both studies** (58 of 58 in
  Cristiano, 89 of 89 in Jiang) and the availability bit read AUC 0.2975
  as a score. The decisive control fills those rows with the mean of the
  rows that have one -- removing the zero/non-zero pattern and keeping the
  content -- and the arm falls from 0.9880 to **0.9684**, the base
  exactly. So the lift at intermediate coverage was the cache's own state.
  **On a complete cache the lift is per-sample again**, with every control
  clean: the configuration reads **0.9779 +/- 0.0017** against the base's
  0.9684 +/- 0.0027; permuting the vectors among the samples falls back to
  the base (0.9658 +/- 0.0031); 256 dense noise columns read 0.9652 +/-
  0.0024; the PCA solver's seed moves nothing (0.9778 +/- 0.0029); and the
  true-confound control reads 0.467-0.474 for every configuration; and the
  library's depth is not the carrier either -- the per-sample fragment
  count on the base matrix reads 0.9683 +/- 0.0027, the base to three
  decimals, while the depths in this cohort span 1.3 million to 148
  million records.
  What this does and does not license: the motif block may be a candidate
  representation -- +0.0095 over the base on a complete cache, with the
  controls clean -- but the committed **0.9761 must not be quoted as a
  representation gain**, because it was measured on 98 of 627 samples and it
  was not a stable number. The artifact is
  `results/cross_study_motif_cache_complete.json`; the analysis is
  `docs/AI_LEVERAGE_PLAN.md` §4.2.

- **The motif cache can be completed -- and the committed motif vectors are
  not what they were taken to be.** The repository's second tumour-naive
  benchmark (the GC-corrected profile plus a 256-dim 4-mer end-motif
  block) reads 0.9761 against the headline's 0.9684, and four controls say
  the lift is not a motif signal: permuting the vectors among the samples
  that carry one keeps the number (0.9760), random content in the same
  zero-filled positions does not (0.9664), 256 dense noise columns do not
  (0.9651), and the PCA solver's seed does not. The cause was a partial
  cache -- 98 of 627 samples -- and there is a second cause underneath it.
  Every committed vector carries `n_motifs` of about 4,000,000, which is
  exactly the `--max-frags 2000000` cap of the sibling pipeline's
  extractor, on FinaleDB fragment records that are **sorted by position**:
  the committed vectors are a **chromosome-1-local** 4-mer profile, not a
  genome-wide one. The two confounds -- how many samples carry a vector,
  and how much of the genome a vector covers -- are separable, and nothing
  in the repository had separated them.
  `scripts/fetch_motif_cache.py` builds the cache and records where every
  vector came from (the SRA run id, the source URL, the sha256 of the
  downloaded bytes, the number of records read and the number of fragments
  and ends in each vector). It downloads the public fragment records once
  and computes **two** samples per file in the same pass: the legacy
  prefix (the first two million fragments, which is what the committed
  cache holds) and a genome-wide systematic sample (every sixteenth
  record). The legacy sample **reproduces the repository's own vectors**
  -- `n_ends` 3,999,999 exactly, the frequencies equal to 4.6e-10 -- so
  the extraction here is the extraction the committed cache was built
  with, and the genome-wide sample differs from it by up to 0.0034 per
  bin.
  `scripts/cross_study_motif_cache_complete.py` then measures the four
  corners of the design (coverage x sampling) on the benchmark's own
  protocol, with the controls re-run. It reproduces both committed
  numbers first as gates: the base at 0.9684 +/- 0.0027 and the committed
  motif configuration at 0.9761 +/- 0.0030. The cache is being completed
  on the NAS share (627 samples, about 136 GB of public fragment records);
  the measurement and its conclusion land in the next commit.
  Everything this job produces -- the fragment files, the motif cache and
  the manifest -- is written to the share, not to the local disk.

- **The methylation structure channel is now inside the fusion layer, and the
  controls say exactly what it adds.** The channel that had been a result is
  now a component: `src/methylation/structure_channel.py::structure_channel_scores`
  produces its per-sample scores for one fold -- the training rows' scores
  cross-fitted inside the fold with group-aware inner splits, the scored row's
  score from a model fitted on the training fold only -- and those scores go
  into the `meth` slot of the **existing**
  `src/foundation/regularized_fusion.py::regularized_late_fusion_3`. No new
  estimator was written.
  `scripts/structure_channel_fusion.py` measures it, and the measurement has
  two halves that point in opposite directions.
  **The fusion layer carries the channel.** On GSE124600 -- the cohort where
  the channel has power -- the fused model reads **0.9102 ± 0.0032** against
  the called-locus count's 0.7688, and it falls back to that count when the
  channel is replaced by a permuted one (0.7587) or by iid noise (0.7589):
  the fused number is the structure channel's, and the shuffled-channel and
  noise-channel controls are what make it readable.
  **The cross-study benchmark cannot host the channel at all.** The overlap
  between the benchmark's sample ids and every methylation cohort in this
  repository is **zero**, measured; the 627-sample cohort is the protocol and
  the yardstick (it reproduces exactly, 0.9684 ± 0.0027), never the cohort.
  So the fused measurement runs on the only paired cross-platform cohort here,
  the publication-7 T-series, where the pairing is proved rather than
  assumed: all **31** libraries' SRA run ids match between
  `data/external_cohort/manifest.json` and the cohort's `cohort_seqruns.tsv`,
  and all **31** labels match its `cohort_labels.tsv`. There the answer is
  negative, and the controls are what make it readable: the fused model reads
  **0.9487 ± 0.0038** against the fragmentomics channel's own 0.9504 ±
  0.0021, and the shuffled-channel (0.9624) and noise-channel (0.9625)
  controls do **not** lower it -- the fused model there is the fragmentomics
  model, and no part of it is attributable to the methylation channel. The
  single misranked library is `T99` in every arm, the sample the repository's
  own FRAGMA ablation already reported as misranked by every mode.
  The label-permutation control uses the repository's single implementation
  (`src/foundation/label_control.py`) with the degenerate-permutation guard:
  0.3853 ± 0.1099 on the T-series with the foldwise construction and
  0.4425 ± 0.1124 with the global one (both below 0.5 -- that
  implementation writes each fold's blocks into one vector and the folds'
  training blocks overlap, so the relabelled cohort it measures is a global
  one), and 0.4745 ± 0.0570 on GSE124600.
  The cohort's methylation data is a **coverage mask** -- chr22-only
  methylated-CpG call matrices in which every observed CpG is 100%
  methylated -- so the depth controls are reported with it (the observation
  count alone reads 0.9744), and nothing in the artifact is a
  methylation-level result. The artifact is
  `results/structure_channel_fusion.json`; the analysis is
  `docs/AI_LEVERAGE_PLAN.md` §4.4.


- **More data from another cohort makes the cross-study benchmark worse, and
  the control says why.** The feature cache holds 322 samples from
  publications 1, 7 and 9 with the same five channels as the cross-study
  cohort (300 cancer, 22 control), which looked like the obvious
  "representation lever" the plan pointed at.
  `scripts/cross_study_extra_cohort.py` adds them to the benchmark under its
  own protocol -- same features, folds, seeds, harmonization and classifier,
  with the committed headline reproduced first as a gate -- and they cost the
  benchmark: 0.9667 ± 0.0039 as representation data
  (-0.0018, p = 0.51) and
  0.9498 ± 0.0033 as training data (-0.0186,
  p = 0.00000, worse on every seed). The
  **shuffled-label control** settles what the damage is: permuting the extra
  cohort's labels leaves the result where it was
  (0.9517 ± 0.0053), so the loss comes from that
  cohort's data -- 93% cancer, mostly breast and prostate, from other
  publications -- and not from its labels. The controls are clean
  (permuted-label null 0.4827,
  true-confound 0.4911 and
  0.4943), so the negative is
  readable. The plan's roadmap no longer offers the extra cohort as a lever:
  naive multi-cohort training is not the answer here. The artifact is
  `results/cross_study_extra_cohort.json`.

- **The motif configuration's +0.0077 is not a representation gain, and
  four controls say what it is instead.** The repository holds a second
  tumour-naive benchmark -- the GC-corrected 5-channel profile plus the
  256-dim 4-mer end-motif block -- at **0.9761 ± 0.0030** against the headline's
  0.9684 ± 0.0027. Re-measured on the same protocol it reproduces the committed
  artifact exactly, and the gap is consistent (+0.0077, 5 of 5 seeds,
  paired p = 0.00042). Four controls bound it. **Permuting the motif vectors
  among the samples that have one keeps the number** (0.9760 ± 0.0034), so which
  sample carries which vector does not matter. **Random content in the same
  zero-filled positions does not reproduce it** (0.9664 ± 0.0034), so the
  zero-fill structure does not carry it either. **256 dense noise columns on
  the base matrix do not reproduce it** (0.9651 ± 0.0021). And the **PCA solver's
  seed** moves the base configuration by less than 0.001, so it is not that
  either. The availability bit is not a label proxy (AUC 0.522 as a cancer
  score) and the 98 samples that carry a vector are not memorised (their
  out-of-fold AUC is lower than the other 529's). So the lift needs the real
  4-mer profiles but not their assignment, and **the mechanism is not
  identified**. The repository must therefore stop describing the motif
  block as a representation that adds signal, and the 0.9761 must not
  become the headline on that basis -- it would move 29 documents and the
  manuscript for a reason nobody can name. The cause is a partial cache:
  only 98 of the 627 samples have a motif vector today, so the
  configuration's advantage is a property of the cache, not of the assay.
  The artifacts are `results/cross_study_model_design_motifs.json`,
  `results/cross_study_model_design_motif_control.json`,
  `results/cross_study_model_design_sparse_control.json`,
  `results/cross_study_model_design_feature_control.json`,
  `results/cross_study_model_design_pca_seed1000.json` and
  `results/cross_study_model_design_pca_seed2000.json`.

- **What an AI-driven model design does to the headline AUC -- measured on
  the same protocol, and the answer is that the model is not the bottleneck.**
  `scripts/cross_study_model_design.py` runs seven model designs on the
  cross-study fragmentomics benchmark (627 samples, publications 6+8) with
  the same features, the same folds, the same per-study harmonization and
  the same PCA-200 representation, changing only the model: the logistic
  regression baseline (0.9684 ± 0.0027), a pairwise AUC-surrogate objective
  (0.9495 ± 0.0028), a supervised projection by shrinkage LDA (0.9664 ± 0.0025) and by PLS
  (0.9637 ± 0.0024), histogram gradient boosting (0.9460 ± 0.0063), a 1D convolutional network
  over the genome-axis profile (0.9289 ± 0.0133) with its own matched linear baseline
  (0.9522 ± 0.0028), and the rank-mean ensembles of the arms. **No design raises
  the AUC**: the network loses to the linear model on the same profile, the
  AUC-surrogate objective loses to the log-loss, and the nonlinear model
  loses to the linear one. The ensemble of every arm appears to win
  (0.9748 ± 0.0011, +0.0063, 5/5 seeds, paired p = 0.006453) and it
  **fails the true-confound control**: with cancer = Jiang and healthy =
  Cristiano it reads 0.6169 where the baseline reads 0.4747,
  because the gradient-boosting arm inside it separates the two studies
  (0.9724). The ensemble without that arm has no lift at all
  (0.9683 ± 0.0016, -0.0001, p = 0.925741) and passes the control
  (0.4866). The reading is that on this cohort the AUC is
  limited by the features rather than by the classifier -- so the next
  lever is the representation (the 4-mer motif block, already measured at
  +0.0077; a semi-supervised representation over the unlabelled cached
  samples; the methylation structure channel, which does beat its classical
  baseline at 0.9159 against 0.7688) -- and every candidate has to clear
  the true-confound control before its AUC is a cancer number. The artifact
  is `results/cross_study_model_design_base.json`.

- **The one public stage-labelled plasma cohort now carries a measured answer
  to "can a model find an early-stage signal the burden number misses?"**
  `scripts/geo_gse124600_ai_early_detection.py` runs on the deposited
  GSE124600 matrices -- 205,250 loci x 274 plasma samples, plus the 66 tissue
  samples over the identical loci -- and writes
  `results/geo_gse124600_ai_early_detection.json`. It gates on the committed
  burden numbers in `results/methylation_cohort_geo_gse124600.json` first,
  then measures: out-of-fold detection AUC **0.9159**
  (CI95 0.8821-0.9446) against the called-locus count's 0.7688 (DeLong
  p = 6.9e-11, foldwise permuted-label null 0.5506); Stage I **0.8558** (CI95
  0.7892-0.9187) against the count's 0.7130; and a stage trend the count does
  not have -- Spearman(stage, burden-residualised structure) **0.2414**
  (p = 0.0038) against 0.0961 (p = 0.26). No multiple-testing correction is
  applied across the arms and stages, so the stage trend is suggestive rather
  than confirmed.

  The honest half is as large as the result. The values are call counts, so
  this is not a methylation-level result. The signal's tumour origin is
  **unverified**: the tissue-trained classifier transfers to plasma at 0.5508,
  and the two tissue classes sit in disjoint SRA accession blocks, so the
  class is confounded with submission order and the tissue contrast cannot be
  read as biology. The patient pairing a tumour-informed test would need is
  not established either -- 10 of 19 stage labels agree, which is chance. The
  models are classical (PCA, L2 logistic regression, Welch t-test selection)
  and named as such; the repository's GNN, Transformer, XGBoost, VAE and RL
  arms have no loader for this matrix and were not run.

- **The repository's front page now shows the manuscript's figures, and
  its citation block names the release's DOI.** Two things a reader
  arriving at `github.com/rollroyces/deepcatch` could not do: see what
  the paper's figures look like, and copy a citation that resolves.

  The README had no figure in it at all -- the four committed ones were
  only reachable by following a path into `docs/figures/` -- and its
  BibTeX block carried a `url` but no `doi`, so the one citation the
  README hands out is a link to a moving branch rather than to the
  archive that holds the paper. The README now carries both figures
  that are in the manuscript, the panel AUC against tumour fraction and
  the three-panel cross-study figure, each with the caption the paper
  gives it and each with the command that redraws it from the committed
  artifacts. The citation block names `10.5281/zenodo.24788275`, the
  DOI `CITATION.cff` already declared, so the two now agree.

  The Simplified-Chinese README carries the same section and the same
  DOI. It is a translation of the English one and it has drifted before
  -- a whole release behind once -- so the parity check now has something
  new to hold.

- **The GitHub profile's CUHK line is the degree, not a job.** The profile
  README read *"M.S. Applied Data Science, University of Michigan ·
  currently **bioinformatics** at CUHK"*, which named an institution in the
  present tense -- the one thing the affiliation guidance in
  `docs/SCHOLAR_VISIBILITY.md` §4 exists to prevent -- and it was not
  accurate either: the ORCID record carries CUHK as an **education**
  (MSc in Genomics and Bioinformatics, from 2026-09), not as an
  employment. It now reads *"**MSc in Genomics and Bioinformatics**, CUHK
  (2026–)"* in both places that named it, the About bullet and the
  education row, so the profile's two surfaces say the same thing as each
  other and as the ORCID record.

  The affiliation section records the change, and it corrects a clause of
  its own in the same breath: it described the University of Michigan as
  an open-dated employment on the ORCID record, which it held until that
  employment was deleted on 2026-12-02. The record carries it as an
  education that ended in 2024-08.

- **V3's acceptance criteria and frozen panel rule are re-anchored to what
  this repository can measure.** `docs/V3_DESIGN.md` is the pre-registered
  contract for v3, and §4.2 states that any deviation requires a v3.1 design
  update. Four of its anchors did not survive contact with the committed
  artifacts, so v3's implementation was blocked on numbers nobody could
  reproduce here.

  **Criterion 2's baseline was the companion repository's 0.755, not this
  repository's number.** §2 and §6 both state that the frag-only 0.755 is in
  `results/fusion_ablation_isotonic.json` "with the same value". It is not:
  that artifact's `per_strategy.tumor_naive.sens_at_99` is 0.7421 ± 0.0276
  over 10 seeds, and 0.7548 appears in it only as one seed's value. The 0.755
  the document uses is the companion repository's `fusion_ablation.json` at
  specificity 0.99 — a single operating point on one pooled OOF set, with a
  bootstrap CI of 0.6332–0.8763. Both artifacts run on the same cohort
  (627 / 363 / 264), so the gap is the estimator, not the data. Criterion 2
  now reads v3 ≥ 0.792 (baseline + 0.05). The §2 table's 0.80 is 0.008 above
  that and was already inconsistent with the v3.0 criterion's 0.805; criterion
  2 is the acceptance gate, so 0.792 governs unless 0.80 is restated as +0.058
  over the corrected baseline.

  **Criterion 5's baseline was measured on an architecture v3 forbids.** The
  0.843 fusion figure and this repository's own 0.8405 both come from a
  *calibrated synthetic* mutation channel — the companion's is
  `mutation_only_synthetic`, and its `honest_framing` field says so; this
  repository's isotonic artifact carries the same target (AUC 0.92, Sens@95
  0.77). Constraint S2 drops the synthetic surrogate, so the criterion asked
  v3 to beat a number its own design cannot produce. It now compares against
  v3's own fragmentomics-only Sens@99% instead.

  **The frozen Top-K=200 panel rule excluded almost the whole target cohort.**
  `docs/CADD_GDC_VALIDATION.md` measured it on 150 GDC bulk-WXS patients: the
  CADD match rate is 8.9% there against 86% on the curated 20-patient cohort,
  per-patient matches run min 1 / median 21 / max 264, and only 1 of 150
  patients has ≥200. The default is now Top-K=20 with a {10, 20, 50, 100}
  sweep — the setting that was actually validated (+35pp whole-cohort, +24 to
  +50pp on 7 of 8 subgroups) — and the match-rate budget reports both rates.

  **The frozen channel list is not the benchmark's feature set.** The contract
  freezes short fraction / long fraction / GC ratio / 4-mer end-motif entropy /
  delta-FSD; the committed benchmark uses `5mb_ratio + 5mb_coverage +
  100kb_ratio + c100_gc_corrected + FSD-196` with motifs off by default, and
  the two lists differ in kind, not just in name. §9.4 records the mapping and
  the precondition on channel 4: the only motif-bearing artifact was produced
  in `zero_fill` cohort mode and does not record how many samples had real
  motifs.

  The v3.0 text is left in place as the audit trail, with a banner in each
  affected section naming the superseding subsection.
  `test/test_availability_claims.py` now pins `0.755` for the document, so a
  later rewrite cannot state it without naming the companion repository in the
  same section. `docs/V3_DESIGN.md` is now named for the GC-corrected pooled
  AUC, which §9.5 quotes, so the revision is held to the artifact like every
  other document that names that figure.

  **The two new baselines are pinned.** `scripts/benchmark_numbers.py` now
  carries `per_strategy.tumor_naive.sens_at_99` (0.7421) and
  `per_strategy.naive_average.sens_at_99` (0.8405), so a regeneration of
  `results/fusion_ablation_isotonic.json` that moves either figure fails the
  build. Naming a document is a permanent obligation — the guard fails if a
  named document stops quoting the figure — so each document is named only
  for the figure it actually carries: `MODEL.md` and `docs/FUSION_ISOTONIC.md`
  write `0.742`, `paper/deepcatch_final.tex` writes `0.840`. The `0.841` in
  the first two is a different number (0.840496 renders as `0.840`), so they
  are not named for the second figure. All three documents are now protected,
  the paper included; none is excused.

  A fourth joined them when the portfolio roadmap was refreshed below: it
  quotes the 0.7421 baseline in the V3 target it now states, and a document
  that quotes a pinned figure is a document that has to move with it.

  The legacy pooled AUC 0.9770 that §9.5 quotes is unprotected for a different
  reason: the figure is pinned, but its three-decimal rendering `0.977` is
  shared with another pinned number, so
  `test_every_document_quoting_a_pinned_figure_is_protected` skips that figure
  altogether and never checks `docs/V3_DESIGN.md` against it. The gap is
  recorded rather than closed, because closing it means resolving the
  ambiguous rendering, which changes what every other document quoting 0.977
  is held to.

- **The suite now collects 1123 tests, and every document that states the
  count was updated with it.** Every pinned figure adds one parametrized case
  to `test_quoted_number_is_present_wherever_it_is_cited`, so the suite grew
  from 1120 to 1122 with the two re-anchored baselines below and to 1123 with
  the HCC_J DeLong AUC pinned in §9.6 -- and the count guard
  (`test/test_test_count_consistency.py`) compares what the documents claim
  with what is actually collected, so a stale count would have failed the
  build in three places.

  The numbers were measured, not carried over. `pytest src test` collects
  **1123**; the CI core job's selection
  (`src/fragmentomics src/preprocessing src/clinical src/multimodal_fusion
  test/`) collects **937**, so the two jobs are now 937 core + 186
  deep-learning; `pytest test/` collects **895** (was 892) and the fast-path
  gate collects **938** (was 935) and yields 906 passed + 19 skipped + 13
  deselected (was 903 + 19 + 13). `pytest src/` still collects 228 and
  `src/foundation/test_integration.py` still collects 43.

  Sixteen documents were updated together: `README.md`, `README.zh-CN.md`,
  `NEXT_STEPS.md`, `REVIEWERS.md`, `RESULTS.md`, `TEAM.md`, `paper.md`,
  `docs/JOURNAL_SUBMISSION.md`, `docs/PORTFOLIO_ROADMAP.md`,
  `docs/PATH_TO_IMPACT.md`, `docs/site/index.html`,
  `paper/PAPER.md`, `paper/METHODS_PAPER.md`, `paper/METHODS_PAPER.tex`,
  `paper/METHODS_PAPER_PLOS_ABSTRACT.md` and `paper/paper.tex`. Two files
  outside the guard's list carried the same numbers and were updated with
  them, because leaving them would have let them drift silently:
  `paper/METHODS_PAPER.tex` (the `.tex` twin of the methods manuscript) and
  the `test/` directory count in `README.md`'s repository tree.

  The submission PDF was rebuilt from the edited manuscript
  (`cd paper && tectonic -X compile paper.tex`), so
  `paper/biorxiv_submission_v2.6.2.pdf` states 1122 like the source does.
  The page count is unchanged at 11.

- **The portfolio roadmap's V3 status was three generations stale.** It still
  described the design revision as in progress, pointed at the v3.0 commit
  `8a66d24`, and carried a Sens@99% target of 0.80 -- a target measured
  against a v2.2 frag-only baseline of 0.755 that this repository does not
  reproduce. `docs/PORTFOLIO_ROADMAP.md` now names the v3.1 revision
  (`1a2981f`, 2026-12-05), records Phase B as not started (the design
  revision is complete; the implementation is not), and states the target
  the acceptance gate actually carries: **0.792**, the baseline + 0.05 over
  this repository's own 0.7421 (`docs/V3_DESIGN.md` §9.1).

  The probability estimate that sat beside the old target is carried over
  unchanged and is labelled as such: it was made against 0.80, and the bar
  has since moved down by 0.008, so it is if anything conservative.

  The roadmap's own "clean main branches" item is left open. deepcatch's
  main is clean and in sync with origin, but the portfolio's other two
  repositories are not in this checkout and could not be checked, so the
  item is not marked done on the strength of one repository.

- **Insight #4's headroom claim does not match the per-cancer table this
  repository commits.** `docs/V3_DESIGN.md` §8's Insight #4, and the §2
  bullet that repeats it, say the headroom is in OV (Sens@99% 0.25) and PAAD
  (0.45), with BRCA / CRC / HCC / LUAD clustering at 0.60–0.80. The committed
  per-cancer clinical table (`results/per_cancer_sens_at_spec.json`, quoted in
  `docs/CROSS_STUDY_BENCHMARK_GC_CORRECTED.md` §4) disagrees with all of it:
  HCC_J 0.146, BRCA 0.566, PAAD 0.567, OV 0.821, LUAD 0.861. **OV is the
  strongest cancer in it and HCC_J the weakest** -- the opposite of the
  insight, and the gap against §6's per-cancer floor of 0.50 is 0.35 rather
  than the 0.25 the insight implied.

  The insight was written on 2026-09-17 from in-session numbers that were
  never committed as an artifact. The per-cancer table was first committed six
  days later, and it already put OV first and HCC_J last; the artifact was
  regenerated on 2026-11-16 and the ordering did not change. So the insight's
  OV figure never matched anything this repository can produce.

  §9.6 records the correction, with the caveat that has to travel with it:
  HCC_J is Jiang-only and its per-cancer OvR compares 89 HCC against ALL 264
  healthy controls, while the other four top cancers are Cristiano-only, so
  part of the gap may be a cross-publication structure rather than biology.
  The benchmark's true-confound control does not de-confound that.

  The figures §9.6 quotes are now pinned. HCC_J's Sens@99% and its seed-mean
  AUC were already pinned; its DeLong AUC (0.7221) was quoted by four
  documents and held to the artifact by one table row, but no pin held the
  documents that quote it, so it is pinned now. The two documents that carry
  a coincidentally identical three-decimal rendering -- the methods
  manuscript's PCA-component sweep -- are excused, with the reason stated.

- **The manuscript's numbers were audited against the artifacts they claim to
  come from, and nine of them were wrong or misattributed.** Every figure in
  `paper/paper.tex` was re-measured from the committed artifact that produced
  it, with the rounding rule the manuscript writes at. The findings:

  - The TCGA-LUAD cohort's dispersion was wrong. The manuscript said "median
    199 per patient; range 116--468". Recomputing the 20 per-patient counts
    from the committed MAF cache reproduces the artifact's 5,738 mutations
    exactly -- and gives **median 247, range 127--865**. "199" is one
    patient's count (TCGA-78-7158); neither 116 nor 468 occurs in the
    distribution.
  - The cross-study figure's caption called 0.9567 "the same pipeline
    without the GC correction". It is not: 0.9567 is the **without
    per-publication z-score harmonisation** arm of the GC-corrected run. The
    run genuinely without the GC correction is the legacy one, and it gives
    **0.9770**. The figure's own axis label ("corrected" / "uncorrected")
    repeated the same mislabel and was wrong for the same reason; the figure
    was redrawn.
  - "All 52 of its cancer samples" (publication 1, Stage IV) was a wrong
    count: 52 is the number of **individuals** the GEO extract protocol
    describes, and the cohort this model scores labels 43 of them cancer and
    9 healthy/IBD/SLE controls.
  - "Across thirteen tumour types" was wrong: publication 1's 43 cancer
    samples span **fourteen** types.
  - The breast (0.6938) and prostate (0.7127) AUCs were presented as
    publication 9's, but the artifact pools them over the held-out cohorts
    (125 and 122 samples, against the same 22 controls).
  - "Every mode holds 0.9444 from 1.0x down to 0.1x" was false: the
    fragmentomics-only baseline dips to **0.9359 at 0.5x**, which the
    repository's own protocol already recorded and the manuscript had
    dropped.
  - The graded cohort's "the tumour-naive score tracks the tumour fraction"
    contradicted the artifact's own verdict field: over all nine samples the
    permutation p is 0.0641, which does not reach significance, and only the
    seven colorectal samples (rho 0.8154, p 0.0355) carry the association.
  - The library figures were loose: 0.68x is the **5'-end** enrichment (the
    3'-end is 0.63x), and the "41x deeper" is 40.6x (13,449,528 against
    330,975 fragments).

  The corrections are in `paper/paper.tex` and in the documents that quoted
  the same figures (`README.md`, `RESULTS.md`, `REVIEWERS.md`,
  `NEXT_STEPS.md`, `TEAM.md`, `ULTRA_EARLY_READINESS.md`, `paper.md`,
  `paper/PAPER.md`, `paper/METHODS_PAPER.md`, `paper/METHODS_PAPER.tex`,
  `docs/PUBLIC_DATA_SOURCES.md`, `docs/figures/README.md`,
  `results/README.md`).

  The FLARE figures were checked and are **right**: 0.034 and 0.106 are the
  repository's own AT-pure and CG-pure motif frequency ratios
  (`scripts/run_jiang_pipeline.py::compute_combined_at_cg_ratio`) over the
  deposited GSE317007 5'-end motif matrix, and they reproduce exactly
  (0.033999 and 0.105911). Nothing carried them, so
  `scripts/prepare_flare_motif_matrix.py` now writes
  `results/flare_motif_matrix_summary.json` from that matrix -- the matrix
  is committed under `validation/flare/` with its SHA-256 recorded, so the
  two ratios are now reproducible here.

  **Seventeen of the manuscript's own rows are now held to the artifacts.**
  Each is a row of `paper/paper.tex` pinned to the artifact that produced
  it, so a regeneration that moves one of those numbers fails the build
  instead of leaving the paper wrong. Two path shapes needed resolvers for
  that: the panel-detection table and the assay sweep are lists of rows, so
  `panel_metric` and `sweep_metric` were added. The suite collects **1140**
  tests now (1123 + 17), and every document that states the count moved
  with it: 954 core + 186 deep-learning, `pytest test/` collects 912, and
  the fast-path gate collects 955 and yields 923 passed + 19 skipped + 13
  deselected.

  Two gaps are recorded rather than closed. The FRAGMA per-sample library
  statistics (T99's 3,239 matched CpGs, the observation-depth ranges, the
  mean predicted beta by read count) and the CRAG graded-share table are
  computed by committed code but carried only by `docs/FRAGMA_ABLATION.md`,
  not by a JSON artifact; the inputs to regenerate them (the 31-sample
  cohort's labels and cleavage profiles, the CRAG BH01 library) live on the
  author's NAS and are not in the repository. And the guard's number matcher
  cannot see a CI upper bound written after a LaTeX range dash ("0.8731--
  1.0000" parses as -1.0000) or a p-value written with a single decimal
  ("p=1.0"), so those two figures are not row-pinned.

- **The FRAGMA paragraph's per-sample numbers are now carried by an artifact,
  and three of them were wrong.** The manuscript's FRAGMA paragraph quotes
  T99's 3,239 matched CpGs against the controls' 2,417-3,396, the
  observation-depth ranges, the mean methylation per sample and the mean
  predicted beta by observation depth. `docs/FRAGMA_ABLATION.md` carried
  them, but no JSON artifact did, so nothing held them to the cohort they
  are measured on.

  `scripts/prepare_fragma_per_sample_library_stats.py` now computes them
  from the cohort -- with the repository's own `load_cohort` and
  `summarise_betas`, so the numbers here and the numbers in the ablation
  cannot drift apart -- and writes
  `results/fragma_per_sample_library_stats.json`. Every per-sample figure
  reproduces exactly: the controls' 2,417-3,396 matched CpGs, an
  observation depth of 1.004-1.029 for the controls and 1.430-2.353 for
  the other cases, and T99's 3,239 matched CpGs at an observation depth of
  1.018 and a mean methylation of 0.9355.

  **Three figures did not reproduce and were wrong.** The mean predicted
  beta by observation depth was given as 0.9424 at one read, 0.9853 at two
  and 0.9926 at three or more. No definition of the statistic over the
  cohort reproduces them -- binned by observation depth, by methylated-read
  count or by predicted-read count, over the matched set, the full decoded
  set, the depth-matched set, or either arm alone -- and the reproduced
  values do not even run in the same direction (0.950, 0.987, 0.977). The
  paragraph now carries the reproduced figures.

  Two guard blind spots were closed on the way, because they stood between
  these numbers and the check that is supposed to hold them:

  - A dash between two numbers is a RANGE, not a minus sign. The manuscript
    writes an interval as "0.9299--0.9511" (LaTeX's en dash) and as
    "0.9299-0.9511" (Markdown), and the matcher read the dash as a sign,
    so the upper bound of every range was a negative number and the guard
    could not see it at all.
  - A thousands-separated integer followed by a comma was invisible for the
    same reason: the trailing lookahead treated the comma as part of the
    number, so "3,396, an observation depth" never matched.

  With those fixed, four more of the manuscript's rows are held to the
  artifact that produced them, and the suite collects 1144 tests: 958 core
  + 186 deep-learning, `pytest test/` collects 916, and the fast-path gate
  collects 959 and yields 927 passed + 19 skipped + 13 deselected. The
  reproduction driver gained the step that regenerates the new artifact
  from the cohort cache.

  **One gap remained open when this was written.** The CRAG control's
  graded-share table -- the share of CpGs whose methylation estimate is
  graded, at each observation depth, on the deep MspI library -- is
  produced by FinaleMe's
  window-matrix step (`CpgMultiMetricsStatsV2`) and then by
  `scripts/methylation_channel_diagnosis.py --matrices-dir`. Everything
  that step needs is on the NAS: the BH01 BAM, the `CG_motif` CpG
  bedgraph, the ENCODE mapability exclusion bed, the Jensen WGBS prior
  bigwig and the hg19.2bit. The window matrix itself is not committed and
  was not in the NAS, so the table is carried by
  `docs/METHYLATION_PIPELINE.md` section 5.3, which names the command.
  The companion table in section 5.1 -- the library contrast that gives
  the 41x depth and the 1.43x CpG-end enrichment -- is already carried
  by `results/methylation_library_check.json`.

- **The CRAG depth control is now carried by an artifact, and the window
  matrix it was read from is complete.** The manuscript's methylation
  section quotes a control that holds the library fixed and varies only
  the depth: on one genuinely MspI-digested library (CRAG BH01, Zenodo
  6914806) the share of CpGs whose methylation estimate is graded rises
  with the number of observations per CpG. `docs/METHYLATION_PIPELINE.md`
  §5.3 carried the table, but no JSON artifact did -- and the window
  matrix the table was read from was a *truncated* file. The author's run
  was cut short after the first 44 kb of the window, so none of the
  published figures could be reproduced from any file in the repository or
  on the author's NAS. Three readings of what survives put the
  one-observation share at 0.0058 (the truncated window matrix), 0.0074
  (the truncated whole-chromosome matrix) and 0.008 (the figure as
  published): the table was a number read off a file that no longer
  exists.

  `scripts/prepare_crag_window_matrix.sh` regenerates the window matrix
  from the public CRAG BAM with FinaleMe's own `CpgMultiMetricsStatsV2`,
  and `scripts/prepare_crag_depth_control.py` reads it -- with the
  repository's own `read_matrix` and `depth_ablation`, so the numbers
  here and the numbers in the diagnosis cannot drift apart -- into
  `results/crag_bh01_depth_control.json`. The matrix is committed under
  `validation/crag/` and its SHA-256 is recorded in the artifact, so the
  table regenerates from the repository alone.

  **The window is 500 kb, not 5 Mb, and the figures changed.** FinaleMe's
  window-matrix step costs about 0.8 s per CpG in the ~30x-covered
  region, because it re-reads the whole 16 kb index window for every CpG
  it looks at, and the machine's throughput collapses when more than
  five copies of it run at once: the 5 Mb window was a four-hour run.
  The control is therefore measured on chr22:19,000,005-19,500,005
  (8,173 CpGs covered), and the manuscript, the methods paper and the
  pipeline document now name that window. The claim that the resolution
  "rises monotonically" is now stated as a claim about the depths the
  table quotes: the curve dips at the extreme tail, where only a
  handful of CpGs reach that depth (534 at twenty-five observations, one
  at thirty-four), so those points are noise rather than a reversal.

  The reproduced graded shares are **0.005** at one observation per CpG,
  **0.021** at three, **0.071** at ten and **0.158** at twenty-one, and
  they replace the published ones in four documents. The library contrast
  of §5.2 moves with them: **17.349** observations per CpG (median 18,
  max 34), **8,157** CpGs with at least two observations, of which
  **87.4%** carry a boundary fraction of exactly zero and **12.6%** are
  graded.

  Seven more table rows are held to the artifact: the §5.2 and §5.3 rows
  of `docs/METHYLATION_PIPELINE.md` (four rows), and the paragraph that
  quotes four of the shares, in `paper/paper.tex`, `paper/METHODS_PAPER.md`
  and the LaTeX port generated from it (three). The shares are written as
  fractions with three decimals because the guard cannot see a percentage
  written to one decimal -- "0.8%" does not identify a value, and the
  repository's convention is that a quoted benchmark figure carries at
  least three. The suite collects **1151** tests now (965 core + 186
  deep-learning, `pytest test/` collects 923), and the reproduction
  driver gained the step that regenerates the new artifact from the
  committed matrix. The methods manuscript's own measurements move with
  the sentences that changed: the whole file reads 10,924 words and the
  prose 9,333 (`paper/METHODS_PAPER_STATUS.md`).


- **The v2.6.2 release is on the ORCID record, and the documents that
  tracked it say so.** The record carried one work -- the v2.5.0 release,
  `10.5281/ZENODO.24703803`, added 2026-12-02 -- and the v2.6.2 release
  (`10.5281/ZENODO.24788275`) was the next one to add, which needs the
  author's own ORCID sign-in. It is on the record now: added 2026-12-06
  through **Works -> +Add -> Add work with a DOI**, which pulls the
  metadata in from DataCite and needs no trusted-party grant. The work
  is typed `software`, dated 2026-12-03 (the DOI's issued date), and
  carries the DOI's own title, so the two entries read alike on the
  record and are told apart by their DOI and date. **Read back from the
  public API on 2026-12-06**: the record's work list is a setting, not a
  file, so nothing in this repository can watch it.

  `docs/SCHOLAR_VISIBILITY.md` said the v2.6.2 work was still missing in
  one paragraph and that it had been added on 2026-12-02 in another --
  the second of the two was wrong: 2026-12-02 is the date the v2.5.0
  DOI was added. Both are corrected there now, along with the record's
  other states (`docs/JOURNAL_SUBMISSION.md`, `paper/BIORXIV_SUBMISSION.md`).
  What remains for the ORCID side is the preprint's own DOI, which
  arrives with the submission.

- **The arXiv route's state is recorded again, from the live form.** The
  second attempt at the Start stage (2026-12-06) filled every field the
  submission sheet in `paper/BIORXIV_SUBMISSION.md` §3a names — the
  contact-information certification, the Submission Agreement, the
  authorship selection, the licence (CC BY 4.0), the archive (`q-bio`)
  and the primary class (`q-bio.GN`) — and arXiv answered with the
  same two errors it gave on 2026-12-02: *"You must make an authorship
  selection"* and *"You are not endorsed for this archive"*.

  Two rows of `docs/JOURNAL_SUBMISSION.md` §1 were stale and are now
  correct. The **account** row still described the registration as
  pending; the account was created on 2026-12-02 as `roycelam`, with the
  organization "independent Researcher", the groups `cs` and `q-bio` and
  the ORCID iD linked to it. The **licence** row said the CC BY notice
  sat on `feat/arxiv-cc-by-notice` and *"not on `main`"*; the branch has
  been merged and the notice is in `paper/paper.tex`. The
  **endorsement** row now carries the re-check, arXiv's own criteria
  read fresh from its endorsement help page (an institutional email
  alone no longer qualifies: the account must also have claimed
  ownership of a paper submitted by a co-author, which a first-time
  submitter has none of). The policy text settles the question of
  whether a **different archive** would help: "Endorsement for new
  submitters **in all categories** will now follow two paths", and arXiv
  staff "cannot waive endorsement requirements or provide a personal
  endorsement for authors" — this account has no arXiv paper at all, so
  **no archive is open on the automatic path** and the computer-science
  group it also carries is not a way around q-bio. The row also records
  what would make the request actionable: the request mail goes to the
  account's contact address, which nothing on this machine can read,
  and the **account row's own argument** (the affiliation is
  "Independent Researcher", so the affiliated address should be a
  personal one) makes changing that address the fix rather than a
  workaround. Two facts the form only teaches by failing are recorded
  too: the `is_author` radio group carries a **hidden checked default**
  the server rejects, so the visible "I am submitting as an author of
  this article" radio has to be clicked; and the Start stage is a **POST
  whose session expires**, so an expired session redirects to the login
  page instead of erroring, and the form has to be re-filled after every
  login.

  Nothing about the paper changed: the source archive
  `dist/deepcatch_v2_6_2.tar.gz` was rebuilt and re-verified (11 pages
  standalone), its author block carries the ORCID iD and the
  "Independent Researcher" affiliation, and the abstract field is still
  the 1,906-character generated one. What is still missing is the
  endorsement itself, which is an external person's action.

### Fixed

- **The ported spike-in LOD simulator detects nothing at any VAF, and its
  own power column says otherwise.** The module came across in the
  CANCER-SEEK port verbatim; the repair for it was committed on
  `feat/cancer-seek-integration` (`32bac1e`, 2026-11-24) and never reached
  `main`. The four other defects in that commit were resolved here by
  other routes -- the CNV logger, the UMI variant guard and the test
  layout all landed, and the `deepcatch-lod` console script was never
  registered on `main` at all -- so the simulator was the one still live.

  It drew mutant reads from the molecules physically present in a 100 bp
  window. At 50,000 genome equivalents that window holds 0.0016 molecules,
  so the Poisson mean was ~1e-8 and every hotspot came back undetected, at
  1% VAF as well as at 0.001%. Its power analysis, computed genome-wide,
  reported power 1.0 in the same row. Running the module's own entry point
  printed `Confirmed LOD (>=95% detection): nan`.

  It now samples `sequencing_depth` reads at a target site, so the expected
  mutant count is `depth * VAF` and the modelled power and the simulated
  detector agree: at 1% VAF and 100,000x both read 1.000, and the depth
  that would clear the three-supporting-read threshold at 0.001% is
  reported as ~430,000x rather than being asserted as reached.

  The module docstring documented a `--vaf` flag the CLI does not have;
  the repaired entry point takes `--vaf-range`, `--n-samples` and
  `--sequencing-depth`, and the docstring now says so, and says what the
  simulator is for: the depth an LOD experiment needs, not evidence that
  any LOD was achieved.

  The two existing spike-in tests now carry the regression assertions
  rather than only checking the summary's shape, so the repair has teeth --
  restoring the old simulator fails both of them. The collected count is
  unchanged at 1120.

  **One gap remained in the same output row, and the next entry closes it.**
  `run_lod_validation` called `power_analysis()` at its default
  `allele_frequency=1.0` -- the most generous case, a mutation clonal in the
  tumour -- while the simulation used each hotspot's real allele frequency,
  all below 0.25.

- **The LOD table's power column assumed a mutation clonal in the tumour,
  while the simulation used each hotspot's real allele frequency.** That left
  the same row reading `detection_rate_mean = 0.137` next to
  `single_sample_power = 0.997` at 0.01% VAF, with nothing in the row saying
  why: the two columns described different experiments.

  The power columns are now computed at the 15 hotspots' real frequencies
  (0.02 to 0.25, mean 0.0953), which is what `generate_sample` multiplies the
  target VAF by. `single_sample_power` is the mean of the per-hotspot powers,
  so it is the analytic counterpart of `detection_rate_mean`: across the
  default ladder the two now differ by at most 0.032 at 20 replicates and by
  at most 0.003 at 2,000 replicates (|z| <= 1.6), where the clonal column
  differed by up to 0.86. `mean_allele_frequency` records the basis in the
  row, and `expected_mutant_reads` is the panel mean at a target site -- 0.95
  rather than 10 at 0.01% VAF.

  `depth_for_80pct_power` and `depth_for_95pct_power` solve for that panel
  mean rather than for one allele frequency, so they stay consistent with the
  power column: at 1% VAF, 80% panel-mean power needs 7,470x, where 80% power
  at the mean allele frequency alone would have read 4,489x -- a depth at
  which the panel mean is well short of 80%. A depth column reads -1 when no
  depth up to 50,000,000x reaches the target, which the 1e-6 row of the
  default ladder now does.

  `power_analysis()` itself is unchanged: its default remains the clonal 1.0,
  which its docstring documents as the most generous case. The two existing
  spike-in tests carry the new assertions, so the panel-mean definition has
  teeth; the collected count is unchanged at 1120.

- **The spike-in simulator's fallback line named the wrong end of the VAF
  ladder.** When no VAF level reached 95% detection at the given depth, the
  CLI summary quoted the HIGHEST VAF in the ladder -- the cheapest one to
  detect -- under the label "Lowest VAF tested". At 1,000x depth the summary
  read "Lowest VAF tested: 1.0e-02" while the ladder's lowest rung was
  1.0e-06, so the line named a VAF a reader could not find in the table
  printed above it. The label now reads "Highest VAF tested".

  The row it quotes does not change, and could not: the lowest rung's
  `depth_for_80pct_power` is -1 when even a 50,000,000x depth cannot reach
  that VAF, and a depth of -1 is not a number a reader can act on. The
  choice is now a named function (`fallback_vaf_row`) whose row and whose
  printed string are both pinned by the existing spike-in test, so the
  label cannot drift back. The collected count is unchanged.

- **The spike-in simulator reported the top of the VAF ladder as "the LOD".**
  The LOD is the lowest VAF that can be detected at a given depth, and the
  ladder only ever brackets it: the answer lies above the highest VAF that
  failed to reach the threshold and at or below the lowest VAF that
  reached it. The summary printed the highest achieved VAF instead -- the
  top of the ladder -- so at 1,000,000x depth, where 0.01, 0.001 and
  0.0005 all reached 100% and 0.0001 reached 89.0%, it reported an LOD of
  1.0e-02 when the truth lay between 1.0e-04 and 5.0e-04.

  The summary now reports the bracket, with the detection rate at each
  bound. At 1,000,000x depth it reads "between 1.0e-04 and 5.0e-04", with
  5.0e-04 at 100.0% and the next VAF down, 1.0e-04, at 89.0%. At 100,000x
  depth, where only the top rung reaches the threshold, it reads "between
  1.0e-03 and 1.0e-02" instead of claiming that 1.0e-02 is the LOD. When
  nothing reaches the threshold at all, the summary says the LOD is above
  the highest VAF tested.

  `lod_bracket()` names the two rows, and the existing spike-in test pins
  both the bracket and the printed line. The collected count is unchanged.

## [2.6.2] — 2026-12-03

Everything below is the work that has happened since v2.6.1. It is
released as v2.6.2: the tag points at this section's contents, and the
archive is what the release cites.

### Changed

- **The manuscript's figures are drawn at the size they are printed, and
  the one that was half empty now says something.** Two problems, both
  visible in the PDF and neither visible in the code.

  **The manuscript's main figure had an empty left-hand panel.** The
  runner's plotting function carried a loop whose body was `pass` and a
  comment -- "Per-patient scores needed for ROC" -- and the axis it
  would have drawn stayed on the page as a blank frame. The caption
  above it described "the curves", in the plural, separating completely
  at 1%: the caption was describing a curve the figure had never drawn.
  There is no ROC curve to draw here, because the runner does not keep
  the per-patient scores; what the artifact does hold is the AUC and the
  sensitivity at every fraction, and that is what the figure shows now --
  the panel LLR, the variant caller and the called-variant count on its
  own, which is the honest contrast (the count alone is close to
  chance). The caption and the sentence that pointed at the figure were
  corrected with it.

  **The figures were authored at eleven inches and scaled down to three,
  which is why they read as smudges.** The manuscript's text block is 6.5
  inches wide, so a panel printed at 0.62 of it is four inches wide; a
  figure drawn at eleven inches and scaled to four keeps its pixels but
  loses three quarters of its type size -- a 10-point label becomes a
  3-point one. The figures are now drawn at the size they are printed,
  with 8-point type, and saved at 300 DPI. The cross-study figure is one
  three-panel image at the width of the text block rather than two
  side-by-side images at half of it, and the per-cancer panel's three
  specificity levels are one hue in three shades instead of a green next
  to a red: specificity is an ordered quantity, and green next to red is
  the one pair a deuteranope cannot separate.

  The numbers did not move: every figure is still read from the same
  committed artifacts, and the panel figure is redrawn from
  `results/real_tcga_validation.json` by a new
  `real_tcga_validation.py --plot-only` mode, so a change to the
  plotting code does not need the five-minute validation run behind it.

## [2.6.1] — 2026-12-03

Everything below is the work that has happened since v2.6.0. It is
released as v2.6.1: the tag points at this section's contents, and the
archive is what the release cites.

**This release exists because the CI caught something.** v2.6.0 shipped
the reproducibility fix, and that fix made the trainer's sampler
subclass `Sampler[int]` at module level -- which the repository's stub
torch did not carry. The core-tests job, the one that installs no
PyTorch, went red on the commit that carried it, and v2.6.0 was cut
from a tree whose own CI was failing. A release whose tag is red is not
a release a reviewer can check, so the fix goes into v2.6.1 and the
preprint will cite *that* archive.

### Fixed

- **The repository's stub torch now carries the `Sampler` the FRAGMA
  trainer subclasses.** The reproducibility fix made the trainer's
  sampler subclass `Sampler[int]` at module level, and the stub torch
  that stands in for PyTorch on a machine without it provided
  `DataLoader`, `TensorDataset` and `Dataset` -- but not `Sampler`. So
  on a torch-free machine the FRAGMA encoder module raised ImportError,
  `src.fragma_ablation.real_cohort` could not be imported at all, and
  the CI's **core-tests job went red**: that job installs no PyTorch and
  runs the whole suite over `test/`.

  The stub's `Sampler` has to be *subscriptable*: `object` is not a
  stand-in for it, because `object[int]` is a TypeError, and the class
  statement is at module level. The stub's answer now answers
  `Sampler[int]` with itself.

  **The regression guard is the existing torch-free import test,
  extended.** It now blocks the `torch` import outright -- the way the
  CI's core job is -- so advanced_fusion installs its stub, and then
  asserts that the FRAGMA encoder module imports against that stub.
  Without the fix it fails with the CI's own error.

## [2.6.0] — 2026-12-03

Everything below is the work that has happened since v2.5.0. It is
released as v2.6.0: the tag points at this section's contents, and the
archive is what the release cites.

### Added

- **The cleavage extractor reads a BAM, and the package is typed and
  PEP-8 clean.** The objective named "Parquet/BED/BAM" as the fragment
  inputs; the audit's R6 recorded that only the gzipped TSV/BED layouts
  and a Parquet reader existed. The extractor now also takes a BAM,
  through pysam.

  A BAM is **not** the same measurement as a text file, and the reader
  says so rather than producing a quietly different number. A text
  fragment file lists one row per fragment and its strand column says
  which end is counted, so a text file counts one end per fragment. A
  BAM holds both mates of every fragment and each mate contributes its
  own 5' end -- the forward mate's is its left base on the + strand, the
  reverse mate's is its right base on the - strand -- so a BAM counts
  both ends of every fragment, which is what a double-stranded cfDNA
  fragment physically is.

  The convention was measured on the repositories' own files rather than
  assumed. The FinaleDB fragment files list each fragment once (in the
  first two million rows of `C309.frag.tsv.bgz`, 996,138 rows are `+`
  against 1,003,862 that are `-`, and only 1,239 intervals appear
  twice at all), and `scripts/finaleme_bam_from_frag.py` writes each
  fragment as a read pair at the same coordinates, one mate forward and
  one reverse. Checked on the repository's own BAM
  (`MBC_1330_1.finaleme.bam`, hg19), the BAM path and the equivalent
  text file -- the same fragments listed once per strand -- give the
  same profile on chr21, base for base: the same **5,138** observed CpG
  strand profiles and the same **5,269** counted cuts, out of 40,062
  ends in 20,031 fragments.

  One trap worth recording: a BAM's magic bytes sit *inside* the BGZF
  compression, so the file starts with the gzip magic and `BAM\1`
  appears in the first decompressed block. A reader that looks for the
  magic in the file's first four bytes finds a gzip stream and hands it
  to the text parser.

  The package is now free of mypy errors under
  `--disallow-untyped-defs`, and every line in it is within PEP-8's 79
  columns: the result dicts are typed as `Any` rather than `object`,
  which is what the heterogeneous values inside them need, and the
  DeLong import now names the package it actually lives in instead of a
  relative path that could never resolve. The Phase-1 plan document's
  banner -- "No code has been written for the FRAGMA branch" -- now
  points at the write-up that describes the built branch instead of
  leaving a reader with a wrong status line.

- **Two guards for the way a document drifts away from the release it
  describes.** The v2.5.0 release exposed the class: three documents kept
  naming the v2.3.0 Zenodo DOI as the identifier to use after v2.5.0 had
  been published, and the submission guide stated arXiv's metadata field's
  length as **1,915** for a field the generator measures at **1,906** --
  nine off, in the very sentence that tells the author the field is short.
  Neither had a check, so nothing noticed.

  - **A document that names one of this project's Zenodo DOIs and
    designates it as the one to use has to name the current one.** A
    superseded DOI is still allowed — the v2.3.0 record resolves, and its
    own history is worth a sentence — but a line that calls a DOI the
    citable one, the declared one, the archived release or the archive
    DOI has to carry the current DOI as well. The changelog is exempt: it
    is a record of what each release said.
  - **The character-count guard now sees the form the submission guide
    actually used.** It wanted whitespace between the number and the
    word it qualifies, so a number, a hyphen and that word was the one
    wording it could not read — and that is the wording the guide used.
    The hyphen and the singular are in the pattern now.

  Both were checked against the documents as they stood before this
  change: the first catches the five stale lines across three files, the
  second catches the submission guide's abstract-length row.

### Fixed

- **The bisulfite-free ablation's numbers are reproducible now, and the
  worker count is real.** The encoder's initial weights came out of the
  global generator and nothing seeded it. `fit` seeds the generator for
  the training order, but the model existed before that, so two runs of
  the same command on the same data gave different numbers: the smoke
  test moved by 0.007 of AUROC between two runs of the same code, and
  the real cohort's 0.9444 was one run's number rather than the number
  the pipeline produces. The seed now covers the model as well, inside a
  `fork_rng`, so that seeding a trainer does not disturb the caller's
  global generator.

  This is the same defect the repository's own earlier audit found in
  the foundation module — "P0-D. Reproducibility: torch seed was set too
  late" in `AUDIT_2_FINDINGS.md`, where `nn.Linear` weights were
  initialised at construction time and two runs with identical seeds
  produced different JSONs. The FRAGMA module repeated the pattern, and
  the fix is the same one: seed immediately before the model is built.

  The trainer's `n_workers` was a field nothing read. The batches are
  now drawn by a `DataLoader`, so the worker count is configurable — and
  the order is unchanged. `torch.utils.data.RandomSampler` cannot be
  used for it: in torch 2.11 its `__iter__` draws a *second* permutation
  for the remainder when the length divides evenly, and throws it away,
  and that extra draw comes out of the same generator, so the next
  epoch's order would not be the one the committed artefacts were
  produced with. A small sampler draws exactly one permutation per
  epoch, as the hand-written loop did, and the loss history is
  bit-for-bit the same with zero workers and with two.

  The guard: the smoke test is run twice and the two artefacts compared,
  and the trainer's loss history is compared with zero workers and with
  two. Without the seeding fix the first comparison fails, and the
  failure says what it is.

  **The published numbers do not move.** The real cohort's artefact was
  regenerated from the committed code with the fix in place, and it is
  identical to `results/fragma_cohort_ablation.json` in every field but
  its timestamp and its wall clock — every AUROC, every Pearson r, every
  score and the depth-matched block, to the last bit. The depth sweep
  was regenerated the same way, and `results/fragma_depth_ablation.json`
  comes out identical, and both depth-decay figures come out
  byte-identical (same SHA-256). The separation on this cohort does not
  depend on the encoder's initialisation; what did not hold was that the
  *code* could reproduce its own artefact.

  One number did move: the saliency figure's attribution is a trained
  model's output, and the model is trained on all 31 samples rather
  than cross-fitted, so its attribution peak changed from +0.001823 to
  **+0.003380** (the next largest position is +0.000427, so the
  attribution still peaks only at the cytosine, and seven of the eleven
  positions are still negative). `docs/figures/fragma_cleavage_saliency.png`
  is redrawn, and `docs/FRAGMA_ABLATION.md` §5b quotes the new number.
  The profile beside it is the data, not the model, and is unchanged
  (0.2192 at position 0 against 0.0643 at position −1).

- **Four documents stated the methods abstract's length, or the suite's
  size, as numbers that had moved.** The methods manuscript's abstract
  measures **494** words and the suite collects **1120** tests. The
  candidate abstract's header said 436 words and 136 over PLOS's cap, the
  compilation guide's table said 436 words, and the two abstracts said
  "ships with 1055 regression tests" and "ships with 1040 regression
  tests" respectively. All four were hand-copied numbers with nothing to
  re-measure them.

  The count script now covers the two documents it did not, and it checks
  more than one number per document — the candidate's header states the
  candidate's length, the length it compresses, and how far over the cap
  that is. The test-count guard's pattern reads the word "regression"
  now, which is what let two abstracts keep a count the guard could not
  see, and the candidate abstract is checked against the rest of the
  documents there rather than in the parameterised list: a document added
  to that list would add a collected test, and the suite's size is a
  number every document has to agree on, so it cannot move for a check.

  `paper/METHODS_PAPER.tex` is regenerated from the corrected
  `paper/METHODS_PAPER.md`. The abstract's word count is unchanged at
  494, so the methods manuscript's own measurements do not move.

- **Four documents still described the release as it was before v2.5.0.**
  They were wrong in ways that would have cost a confused turn, and every
  claim was checked against the Zenodo API rather than against memory.

  - `docs/JOURNAL_SUBMISSION.md`'s **DOI** row said the DOI was
    `10.5281/zenodo.24453044` (v2.3.0) and was "declared in
    `CITATION.cff`, `MODEL.md`, both manuscripts and the JOSS paper" —
    it is declared as `10.5281/zenodo.24703803` (v2.5.0) in all of
    them, and the same row said a release still had to be cut to hold
    the submitted paper. **v2.5.0 is that release**, published
    2026-12-01; the archive a JOSS reviewer would check out now holds
    the paper in JOSS's own format.
  - The same file's **Zenodo** section offered two ways to close the
    v2.3.0 record's stale affiliation and said both were still open.
    **Both are done**: the record was edited in place on 2026-12-01
    (DOI unchanged, no new version), and v2.4.0
    (`10.5281/zenodo.24672950`) and v2.5.0 were archived afterwards.
    Read back from the API on 2026-12-02: all three versions of the
    concept carry "Independent Researcher" with the ORCID.
  - `docs/SCHOLAR_VISIBILITY.md` called the v2.3.0 record "the citable
    software identifier" and said its creator affiliation "still reads
    as it stood at that tag". The citable identifier is v2.5.0's, and the
    affiliation was corrected in place.
  - `docs/PORTFOLIO_ROADMAP.md` said "what remains is the arXiv account
    (the captcha and the email verification)". The account exists
    (`roycelam`, ORCID linked, agreement accepted, CC BY 4.0, q-bio.GN);
    what remains is the endorsement.
  - `docs/JOURNAL_SUBMISSION.md` also stated arXiv's metadata field's
    length as **1,915** for a field that measures **1,906**. The number
    the same file's other two rows and `paper/README.md` already gave was
    the right one.
  - The same file's **§6** listed four candidates as "finished and **not
    applied**… branches that are not pushed yet". Three of them are on
    `main` and the branches are pushed: the three candidate paragraphs
    are in `paper/paper.tex` (the PHTS null, the depth control and the
    SAUNA gradient), the JOSS cut is in `paper.md` (1,745 words), and the
    CANCER-SEEK modules were merged as PR #10. Only the PLOS abstract
    candidate is still a candidate. The section now says so, because a
    list of things "waiting for the author's word" that are already
    merged makes the one that really is look optional.

- **The two pages that describe the bisulfite-free ablation no longer say
  it was never run.** `README.md`'s "Validation scope and limitations" and
  `docs/FRAGMA_ABLATION.md` §6 still described the state *before* the
  ablation was measured: the AUROC "has not been measured on real data",
  and 30 of the 31 samples' fragments "have to be re-fetched" before the
  pipeline has "no training signal and no number". Both sentences were
  true when they were written -- the limitations paragraph was written
  for v2.4.0, when the ablation was engineered but not yet run -- and
  both stopped being true when the run finished on 2026-11-30
  (`results/fragma_cohort_ablation.json`,
  `results/fragma_depth_ablation.json`). The v2.5.0 row in this changelog
  and in the README's own commit table already said the ablation was
  measured on the real 31 samples, so the two pages contradicted the
  release that carried them.

  They now report the measurement, in the words the manuscripts already
  use: all three fusion modes score a leave-one-out AUROC of **0.9444**,
  and that number is a **library-preparation confound, not a tumour
  signal** -- depth-matched, the covered-CpG count is neutralised
  (0.5000) while the observation depth carries the separation (0.9444),
  and the one sample whose library looks like the controls' (T99) is
  misranked by every mode in both encoders. What the ablation measured
  is the **equivalence** of the cleavage-inferred channel and the
  explicit one; on this cohort both of them are library detectors. §6's
  list of what is *not* measured no longer claims there is no number --
  it says the number is not a tumour signal.

  A second, smaller correction: `docs/FRAGMA_ABLATION.md` §5b-i said
  "every mode holds 0.9444 from 1.0x down to 0.1x", which the table one
  screen above it contradicts -- the no-methylation baseline dips to
  0.9359 at 0.5x. The sentence now says what the table shows: no mode
  moves by more than 0.0085 across the sweep.

  The Chinese README had drifted a whole generation further behind: it
  carried no FRAGMA section at all, so the ablation that v2.5.0 measured
  existed only in English. `README.zh-CN.md` now has the section -- the
  motivation, the engineering-benchmark table, the three commands and the
  corrected limitations -- and its module table and repository tree
  finally list `src/fragma_ablation/`. The parity guard caught the
  omission: it compares the figures the two READMEs state, and the
  0.0085 above is not one the Chinese file carried.

- **The ORCID record no longer says one thing while the paper says another.** It carried one *employment* — University of Michigan, with no start and no end date, which ORCID therefore rendered as **current** — but that entry is a study, not a job. On 2026-12-02 it was deleted, and the record now carries the same thing where it belongs:

  - **Education:** University of Michigan, M.S. Applied Data Science, Applied Data Science, ended 2024-08
  - **Education:** Chinese University of Hong Kong, MSc, Genomics and Bioinformatics, from 2026-09, no end date (still running)
  - **Work:** the v2.5.0 release, `10.5281/ZENODO.24703803`, pulled in from DataCite through ORCID's "Add work with a DOI" — which needs no trusted-party grant, so nothing was delegated to a registry
  - **Researcher-URL:** `https://github.com/rollroyces`, named "GitHub"

  The record has **no employments** now, so the open-ended entry that rendered it as a current employer is gone, and the release's DOI is linked — so ORCID-based discovery (and Scholar's "publications from ORCID" panel) finds the software at all. Read back from the public API after the edit: employments 0, educations 2, works 1, researcher-URLs 1.

  The documents that describe the record — `docs/SCHOLAR_VISIBILITY.md` §2, §3.2 and §4, `NEXT_STEPS.md`, `TEAM.md` and the submission sheet's §7 — said the record still had zero works, one open-ended employment and no researcher-URLs. All three are corrected here.

- **The v2.3.0 Zenodo record's creator affiliation is corrected, and the
  release guide now says which archive is the current one.** The v2.3.0
  record (10.5281/zenodo.24453044) still carried the affiliation as it
  stood at that tag -- `Independent Researcher (no institutional
  affiliation; verified email domain umich.edu)` -- which names an
  institutional email domain and calls that domain *verified*, in a
  record whose affiliation is "Independent", for an author who has since
  graduated. It was edited **in place on 2026-12-01**: Zenodo allows a
  published record's metadata to change without a new DOI and without a
  new version, so 10.5281/zenodo.24453044 still resolves to the v2.3.0
  record, the concept still has three versions (v2.3.0, v2.4.0,
  v2.5.0), and all three now read "Independent Researcher".

  `ZENODO_SETUP.md` had drifted twice over while that was true: it
  named the v2.3.0 archive as the current one (it is v2.5.0, published
  as 10.5281/zenodo.24703803), and it described the affiliation as
  still stale after it had been fixed.

### Changed

- **v2.6.0 is cut, released and archived.** The tag points at the commit
  that carries this section, the GitHub release attaches
  `paper/biorxiv_submission_v2.6.0.pdf`, and Zenodo archived it on
  2026-12-03 as **10.5281/zenodo.24774266** (record 24774266, MIT,
  creator "Lam, Yu Ching", affiliation "Independent Researcher", with
  the ORCID) -- the fourth published version of the concept
  `10.5281/zenodo.24453043`. The DOI is declared in `CITATION.cff`,
  `MODEL.md`, both manuscripts, the JOSS paper, the release guide, the
  next-steps board, the landing page, the scholar-visibility guide and
  the portfolio roadmap, and
  `test/test_release_doi_is_consistent.py` checks that they agree.

  **This release exists because the previous archive said two things at
  once.** The v2.5.0 archive carries the manuscript that reports the
  bisulfite-free ablation's measurement *and* the README that says the
  ablation was never measured -- the two were written before the
  measurement and the measurement was added to the manuscript alone. A
  reader who downloaded the archive and read its own README was told
  the number did not exist. The archive a reviewer checks out now holds
  a README that agrees with the paper beside it.

- **The arXiv account is created, the ORCID iD is linked to it, and the one thing still standing between it and the upload is now named: an endorsement.** On 2026-12-02 the account (`roycelam`, organization "independent Researcher", country Hong Kong) was created, the submission agreement was accepted, the licence was set to CC BY 4.0, q-bio.GN was selected as the primary class, and the ORCID iD 0009-0008-9113-769X was associated with the account — arXiv's own words: *"Your ORCID iD has been successfully associated with your arXiv account."*

  The form then refused to advance: *"You are not endorsed for this archive"*, and because the Start stage will not save, the file upload and the metadata stage sit behind it. arXiv changed the policy on 2026-01-21 — an institutional email is no longer a qualifier on its own, and the automatic path now needs **both** an institutional email **and** claimed authorship of an existing paper in the endorsement domain. There is no earlier arXiv paper to claim, so the only route left is a personal endorsement, and the request email went to the address registered on the arXiv account (kept in the local, gitignored checklist) with the code **UC9QGI**.

  Who qualifies is arXiv's own list, and it is narrower than it looks: an endorser must have *claimed ownership* of at least two papers in a q-bio subject class submitted between three months and five years ago. Verified on 2026-12-02: Rémi Vaucher qualifies (arXiv:2506.09097, a ctDNA paper in q-bio.QM), and the three names this repository already lists do not — Victor Velculescu has one arXiv paper (2007), Peiyong Jiang and Y. M. Dennis Lo have none.

## [2.5.0]

Everything below is the work that has happened since v2.4.0. It is
released as v2.5.0: the tag points at this section's contents, and
the archive is what the release cites.

### Added

- **The bisulfite-free ablation is now in both manuscripts, so a DOI can
  cover it.** `paper/METHODS_PAPER.md` grew §3.4.1 (the ablation as a
  null/negative ablation, with the depth-matched pass and the depth
  sweep), and `paper/paper.tex` -- the source of the arXiv bundle --
  grew the matching subsection and an abstract sentence. The result
  artefacts are tracked: `results/fragma_cohort_ablation.json` (the
  cohort ablation and its depth-matched pass) and
  `results/fragma_depth_ablation.json` (the depth sweep). The submission
  PDF and the arXiv bundle are rebuilt for them (10 pages).

  **What the manuscripts say.** The substitution is exactly equivalent on
  the same 31 samples -- all three fusion modes score a leave-one-out AUC
  of 0.9444, and the cleavage-inferred channel reproduces the explicit
  channel's own 0.9444 with the CNN encoder (0.8889 with the attention
  one). And the equivalence is between two library detectors: the
  depth-matched pass neutralises the covered-CpG count (0.5000) with the
  channel's score unchanged, the observation depth is what carries the
  separation, and the one colorectal-cancer sample whose library looks
  like the controls' is misranked by every mode in both encoders. A
  depth sweep from 1.0x to 0.1x leaves every mode flat.

  Reporting the substitution as an accuracy result would report a
  confound as a finding, so both manuscripts state the equivalence and
  the null separately.

- **The bisulfite-free ablation has been run on the real 31-sample
  cohort.** `src/fragma_ablation/real_cohort.py` joins each sample's
  cleavage profile to its decoded bisulfite methylation, trains the
  encoder on the CpGs, and scores the three fusion modes
  leave-one-sample-out with the FRAGMA channel cross-fitted inside
  every fold.

  **All three modes score AUROC 0.9444** -- the full multi-modal, the
  bisulfite-free and the no-methylation baseline alike -- and the
  cleavage-inferred channel reproduces the explicit channel's own
  0.9444 exactly with the CNN encoder (0.8889 with the attention
  one). The substitution preserves the channel's behaviour on this
  cohort.

  **And the behaviour it preserves is a confound, which the numbers
  above make visible.** The one colorectal-cancer sample whose library
  looks like the controls' (T99: 3,239 matched CpGs against the
  controls' 2,417-3,396, and a mean methylation of 0.9355 against their
  0.9299-0.9511) is the exception in *every* channel -- the coverage,
  the explicit methylation, the observation depth and the fragmentomics
  channel alike. A tumour signal would not spare exactly the sample
  whose library preparation is different. This cohort therefore measures
  library preparation, not tumour biology, and the honest reading is
  that the FRAGMA channel is a library detector on it: it matches the
  explicit channel because the explicit channel is one too.

  The panel arm of the plan's three-way table is **absent**, and the
  reason is recorded: these samples carry no somatic mutations, so the
  panel channel cannot be computed for them. The result artefact is
  `results/fragma_cohort_ablation.json`.


### Fixed

- **The cohort ablation now applies the plan's R7, and the confound is
  attributed to the right quantity.** R7 requires the FRAGMA channel to
  be depth-matched like the explicit one; the real-cohort run did not do
  it, and it quoted the covered-CpG count's **raw** AUROC (0.0427,
  perfectly separating in reverse) beside channel numbers measured with
  the repository's own leave-one-out logistic estimator -- two
  different estimators in one table.

  `real_cohort.py` grew `depth_match_samples()` and a `--depth-match`
  pass: every sample is capped at the smallest matched-CpG count (416),
  so the count carries no information at all. The result is in the
  artefact's `depth_matched` block.

  **The covered-CpG count is not what the channel reads.** As run, the
  count separates the arms exactly as well as the channel does (0.9444
  by the repository's estimator -- the same equality the repository's own
  published channel reports in
  `results/methylation_cohort_channel.json`). Depth-matched, the count
  drops to 0.5000 and **the explicit channel's 0.9444 does not move**.
  What survives is the **observation depth** (0.9444 by the same
  estimator; 0.9872 as a raw AUROC), which explains 80% of the
  variance of every one of the five beta statistics even after the
  match. The mechanism is measured: the decoder emits a hard 0/1 state
  per locus, so the summary is the fraction of a locus set called
  methylated, and the call at a locus depends on how many reads back
  it (mean predicted beta 0.9424 at one read, 0.9853 at two, 0.9926 at
  three or more).

  The corrected reading is therefore *stronger*, not weaker: inside the
  band of the controls' observation depth -- 13 controls and exactly one
  case, T99 -- **every one of T99's five statistics falls inside the
  controls' range**, and every mode, in both arms and both encoders,
  misranks T99 and nothing else. The substitution preserves the
  channel's behaviour exactly; the behaviour is a library detector.

  The artefact now carries **both estimators** for the two baselines
  (`channel_auc` and `channel_auc_loo_logistic`), because they are not
  interchangeable: the raw AUROC of the covered-CpG count reads
  0.0427 -- it separates in reverse -- while the leave-one-out
  logistic on the same feature reads 0.9444, the same as the channel.
  The table quotes the second, so every row in it is measured the
  same way. A feature with no variance across the samples is reported
  as 0.5000 ("no information") rather than as the degenerate
  estimator's artefact: on a constant feature the logistic learns
  only the class prior, and each fold's intercept then makes the
  score rank the samples by how many cases the training fold held.
  The depth-matched cohort produces exactly that feature, so the
  guard is what keeps the confound table's "no information" row
  honest.

- **The depth sweep, run on the same 31 samples, and its curve is
  flat.** Each fragment file was downsampled by the repository's own
  seeded downsampler -- whole fragments are kept, so a lower depth is a
  genuinely noisier library rather than a rescaled one -- and both the
  cleavage profile and the 5-channel fragmentomics features were
  extracted from the downsampled files, so the fragmentomics arm
  degrades with depth too and the baseline is a baseline.

  **Every mode holds AUROC 0.9444 from 1.0x down to 0.1x**, a tenth of
  the sequencing (the depth-matched cap falls with the depth: 416 CpGs
  at 1.0x and 0.5x, 205 at 0.2x, 111 at 0.1x). The plan's depth
  sweep was built to ask whether the cleavage-inferred channel's curve
  tracks the full multi-modal one or collapses onto the baseline; here
  it does neither, because the arms were never separated by the tumour
  -- thinning the fragments removes reads without moving them apart.

  The Pearson r is where the resolution is: the bisulfite-free mode's
  correlation with the label moves 0.012 across the sweep (0.9057 to
  0.9178 and back to 0.9135), while the fragmentomics baseline's moves
  0.06 (0.8959 to 0.8773 and up to 0.9365). The figures are
  `docs/figures/fragma_depth_decay_cnn.png` and
  `docs/figures/fragma_depth_decay_attention.png`; the artefact is
  `results/fragma_depth_ablation.json`.

- **FinaleDB writes the chromosome names in two conventions, and the
  repository read only one of them.** The hg38 fragment files say
  "chr1" and the hg19 ones say "1", while the UCSC reference says
  "chr1" for both. Both the FRAGMA extractor and the repository's own
  fragmentomics extractor now map the names onto the reference's, so
  an hg19 file is read by the names it uses. Without it, every
  fragment in an hg19 file landed on an unknown contig and the
  features came out **empty** rather than wrong -- the dangerous kind
  of wrong, because nothing fails.

- **Two fragmentomics CLIs read the labels file the wrong way, and one of
  them could not run at all.** On the canonical four-column
  `labels_multiclass.tsv` (`sample / disease_class / label / study`),
  `train_tumor_naive` read the study column *positionally*, so column 2 --
  the label -- became the study: the CLI grouped the cohort by
  `cancer`/`healthy` instead of by study, and a synthetic cohort with a
  clear class signal scored **0.5** where the fixed code scores **1.0**.
  And `python -m src.fragmentomics.fusion_ablation` imported
  `load_labels_tsv` in its package-mode branch while calling
  `load_labels_and_studies`, so it raised `NameError: name
  'load_labels_and_studies' is not defined` before it could do anything.

  Both now go through the header-aware resolver,
  `tumor_naive_adapter.load_labels_and_studies` -- the one
  `decision_curve_cli` already used -- so the study column is found by
  name when the file has a header and by width when it does not. The
  regression checks live in `test/test_decision_curve_labels.py`, inside
  the two tests that already covered the decision curve, so the collected
  test count does not move.

  Measured on that test's own 40-sample cohort (two studies, ten cancer
  and ten healthy each, written in the canonical layout):
  `train_tumor_naive` reports the studies `['studyA', 'studyB']` and an
  AUC of 1.0 (it reported `['cancer', 'healthy']` and 0.5 before), and
  `fusion_ablation` runs to completion with a tumor-naive AUC of 1.0 (it
  crashed with the `NameError` above before). PR #8.


## [2.4.0]

Everything below is the work that has happened since v2.3.0. It is
released as v2.4.0: the tag points at this section's contents, and
the archive is what the release cites.

### Added

- **The fetch script can fetch a named cohort, on a chosen build, and
  keep the fragment files.** `scripts/fetch_external_cohort.py` grew
  three options: `--seqruns-file` (a list of seqrun ids, so a named
  cohort can be fetched instead of a publication-selected one),
  `--build` (the bucket serves both hg19 and hg38 -- the one has to
  match the data the fragments are paired with, because a CpG-anchored
  window is build sensitive), and `--fragments-only` (download the
  fragment files and keep them without extracting features again).
  The FRAGMA channel needs exactly that: the cleavage profile is read
  from the fragment file, and the methylation cohort's features already
  exist as decoded matrices.

- **The README now states what the bisulfite-free ablation is, what it
  measures and what it does not.** The new section gives the biological
  motivation (a methylated CpG is protected from the nuclease that
  makes cfDNA fragments, so the fragment ends carry the signal that
  methylation leaves behind), the translational goal (the bisulfite step
  is a chemical conversion of the whole sample, and low-pass WGS is
  where that cost is felt first), the **measured** engineering
  benchmarks with the commands that reproduce them, and the validation
  scope: the cohorts available here are public and heterogeneous, the
  pipeline is architected for zero-leakage validation on uniformly
  processed clinical cfDNA datasets, and it has **not** been validated
  on such a dataset because none is available here. What it measures is
  transfer, not accuracy. The method write-up is
  `docs/FRAGMA_ABLATION.md`.

- **The cleavage-to-methylation encoders, the three-way fusion ablation
  and the two figures.** `src/fragma_ablation/encoder.py` holds the two
  encoders the plan calls for -- `FRAGMACNN`, the 1-D convolutional
  baseline of the original architecture (Shen et al., *PNAS* 2022), and
  `FRAGMAAttention`, the same input through a lightweight self-attention
  block over the 11 window positions. `run_ablation.py` scores the three
  fusion modes -- full multi-modal, bisulfite-free (FRAGMA-substituted),
  and the no-methylation baseline -- at four simulated depths with both
  encoders, under the **patient-grouped** protocol the audit's R1 needs,
  with every mode scored on the same out-of-fold samples and reported
  with the paired DeLong test and the per-seed spread.
  `plot_results.py` draws `depth_decay.png` and `cleavage_saliency.png`,
  the latter marking positions **0** and **-1** -- the cytosine and the
  base immediately upstream of it.

  Three details are worth stating, because each of them was a way to
  get a plausible but wrong answer:

  - The cleavage-inferred channel's **training** scores are
    **cross-fitted**. The stacker has to be trained on the training
    fold, so it needs a methylation score for the training samples --
    and it cannot be one the encoder made on the samples it was
    trained on, or the stacker learns a weight for a channel that looks
    far more informative on the training rows than it is on the
    held-out ones.
  - A depth is simulated by a **Poisson thinning**, not by scaling the
    counts. Multiplying the counts is undone by the standardisation, so
    the depth axis comes out flat; thinning is what dropping a
    fraction of the fragments does to a count.
  - The three-channel fusion is a **new function**
    (`regularized_late_fusion_3`) beside the two-channel one, which
    keeps its signature and its numbers exactly -- the published
    numbers were measured with it.

  This is also the repository's **first use of `torch.amp`**, so the
  mixed precision falls back cleanly: `float16` with a `GradScaler` on
  CUDA, `bfloat16` without one on CPU, and off on MPS. CI runs the
  suite without a GPU, so the fallback is the normal path. The
  `--smoke-test` flag runs the whole thing on tiny synthetic fixtures;
  its numbers carry a `smoke_test` marker, they are written to a
  scratch directory and never to `results/`, and a guard asserts that
  no artefact under `results/` carries the marker.

- **The FRAGMA cleavage pipeline exists and runs on the real cohorts.**
  `src/fragma_ablation/` is the engineering backbone of the bisulfite-free
  ablation, in modules that are importable without PyTorch so that the
  extraction and the depth arithmetic can be tested on a machine with no
  GPU. `cleavage_extractor.py` turns a fragment file into the number
  of 5' ends in an 11-nt window (-5..+5) around every CpG's cytosine,
  with the two conventions that would silently shift every number by one
  base stated in the module docstring and pinned by the tests: the
  intervals are **0-based half-open**, and window position 0 is **the
  cytosine** with position -1 the base immediately upstream of it *in
  that CpG's own orientation* -- so a - strand CpG's window runs right to
  left and each CpG counts only the cuts on its own strand.
  `downsample.py` is a seeded, fragment-level subsampler to 1.0x /
  0.5x / 0.2x / 0.1x whose depths are **nested** (at one seed the 0.1x
  selection is a subset of the 0.5x one, so the depth-decay curve
  measures depth and not the noise of four independent draws) and whose
  **achieved** coverage is recorded rather than implied. `splits.py` is
  the patient-disjoint split helper the audit's R1 needs: it derives
  the patient from the sample id under both conventions the
  repositories use, and it checks the split for leaks. `formats.py`
  holds the fragment-file layouts, so the extractor and the downsampler
  cannot read the same file two different ways.

- **A CpG is a `CG` dyad, and the reverse-strand index is the
  forward-strand index shifted by one base.** This is the convention
  the whole cleavage channel rests on, so it is stated here rather than
  left in a docstring. The reverse complement of `CG` is `CG`, so the
  *same* dyad is a CpG read on either strand: a `CG` at `(p, p + 1)`
  has a cytosine on the + strand at `p` and one on the - strand at
  `p + 1`, and each is counted from the fragment ends on its own
  strand. A plus-strand `GC` is **not** a CpG on either strand -- its
  reverse complement is `GC` as well -- and there are about four times
  as many `GC` dinucleotides in a human chromosome as there are CpGs,
  so an index built from them would have measured cleavage at a million
  non-CpG dinucleotides on chr21 alone and missed every true
  minus-strand CpG. The index is checked against the repository's own
  hg19 CpG index, which agrees with it on all 380,444 chr21 entries.

- **The extraction is measured on real data, and the chunk size is now
  the default the measurement chose.** On the SAUNA deposit's 192 M
  fragment file (hg38, chr21): **191,846,237 fragments in 41.9 s, at
  4.58 M fragments/s, with an 845 MiB peak RSS**. The same file with
  20 M-row chunks runs in 39.6 s -- the same speed within the share's
  I/O variation -- at a **3,368 MiB** peak, four times the memory, so
  2 M rows is the default. The PHTS screening cohort (hg19) runs at
  1.13 M fragments/s on chr21. The whole-genome CpG index is 28,700,086
  sites in one 50 s threaded pass. The wall-clock, the throughput and
  the peak RSS are written into the output file, so the numbers above
  can be checked rather than taken on trust. One caveat on the depth
  arithmetic: the PHTS deposit contains chimeric rows -- 0.09% of the
  rows, the longest 216 Mb -- which pull its mean fragment length up to
  4,703 bp against a median of 179. The downsampler measures the mean
  from the file rather than assuming it and records the coverage it
  actually achieved, so a depth request on that cohort lands where the
  data puts it and the number says so.

- **The suite is 1118 tests, and every document that says so now says
  1118.** The 63 new tests are `test/test_fragma_ablation.py`. The count
  was measured, not typed: 1118 collected across `pytest src test`, 890
  in `test/`, 933 in the fast-path gate (901 passed + 19 skipped + 13
  deselected), 932 core and 186 deep-learning in CI. The documents were
  updated one explicit replacement at a time, the methods manuscript's
  LaTeX was regenerated from its markdown, and the submission PDF was
  rebuilt (it states the count on its availability page).

- **Four ways this pipeline can be wrong without ever raising an error,
  each of which now has a test.** The reference reader kept the FASTA's
  line terminators, so a chromosome's CpGs were indexed at the right
  dinucleotides and the wrong positions -- every base shifted by the
  number of lines. The chunk reader encoded the strand as a boolean
  while the accumulator compared against -1, so every minus-strand
  fragment was dropped and the minus-strand CpGs came out empty. The
  reverse-strand index took the C of a plus-strand `GC` for a CpG (see
  above). And the coordinate convention could be assumed rather than
  stated, which moves every cut by one base and complains about
  nothing. The tests pin all four, plus the window's indexing on both
  strands and at both edges (-5 and +5), plus a header row written
  without its leading '#' (which is a header, and is skipped by **both**
  the reader and the downsampler, so the file that is measured and the
  file that is copied are read the same way), and the split check
  carries a **negative control** -- a deliberately broken split -- so it
  cannot pass by construction. A fifth case is closed by the same
  principle: a strand column holding neither '+' nor '-' is now dropped
  rather than read as a minus strand.

- **The cleavage profiles load with numpy's defaults.** The `.npz` the
  extractor writes stored the chromosome names and the metadata as
  object arrays, which are written as pickles -- and `numpy.load`
  refuses to unpickle one unless the caller passes
  `allow_pickle=True`. The file the extractor produced therefore could
  not be read back by the default call, which is the call a consumer
  writes. Both are text arrays now, and a test reads the file with
  numpy's defaults and reads the metadata back out of it.

- **The training loops the FRAGMA encoder has to fit into are now
  recorded.** The three that exist set the conventions it should follow
  rather than invent: the pretrainer's standardisation is **fitted on
  the training split** and applied afterwards (so the cleavage
  profile's depth-dependent scale cannot leak the test set into the
  input), the downstream module's checkpoint shape is
  `encoder_state_dict` / `classifier_state_dict` / `config` / ...
  and the graph trainer's device convention is cuda -> mps -> cpu.
  Mixed precision would be **the first in this repository** -- there is
  no `autocast`, no `GradScaler` and no `bfloat16`/`float16` anywhere
  in `src/` or `scripts/` today -- so the FRAGMA trainer has to fall
  back cleanly on a CPU-only machine, because CI runs the suite without
  a GPU.

- **The FRAGMA encoder can only be trained where bisulfite methylation
  exists, and that is a 31-sample cohort.** A cleavage-to-methylation
  encoder is supervised: it needs, for the same samples, both the
  cleavage profile and the explicit methylation it is supposed to
  predict. The only place in this repository where both exist is the
  31-sample FinaleMe cohort the methylation channel is decoded from.
  Its matrices and labels are on disk (through a symlink to the share),
  along with the 23 BAMs they were decoded from and one sample's raw
  fragments; **the other 30 samples' fragments have to be re-fetched**,
  which is a scripted operation rather than an expedition --
  `scripts/fetch_external_cohort.py --publications 9 7 1` fetched them
  in the first place, and those two publications are never trained on.
  The 627-sample training cohort cannot substitute: it has no explicit
  methylation, so there would be nothing to predict the methylation from.
  Two consequences now state themselves in the plan: the encoder's
  training set is at most 31 samples and must be split patient-disjoint
  (the ablation's own no-overlap test applies to the encoder's split as
  much as to the fusion's), and what the ablation can honestly measure
  is **transfer, not absolute accuracy** -- whether the
  cleavage-inferred channel still separates cancer from control at the
  reduced depths on a cohort it never saw, rather than how close its
  methylation estimate is to bisulfite. The README's limitations
  section has to say exactly that.

- **The screening cohort's within-cohort arm has the same leak, and the
  paper's conclusion survives it.** The PHTS sample ids carry the
  patient in their prefix (`CCF03230-01-001`), and measured on the
  deposited metadata that is 99 samples over **96 distinct patients**,
  with **3 patients contributing more than one draw** and **6 samples
  (6.1%) belonging to a patient with another draw**. The cohort's
  headline 0.4506 is a transfer measurement -- the cohort is scored
  once by a model trained on FinaleDB -- and is not affected. Its
  within-cohort cross-validated arm (0.5465) has the same leak as the
  panel arms'. Here the leak runs in the manuscript's favour, so the
  published claim holds a fortiori: a leak can only make the
  within-cohort arm look better than it is, and the claim is that
  **not even a model fitted and cross-validated inside that cohort
  separates it**. The honest number is at or below 0.5465, so the
  conclusion is conservative -- and the plan now says that the FRAGMA
  arm must not inherit the leak.

- **The patient leak in the panel arms is measurable, and it was
  measured.** The audit found that the panel and fusion arms are
  cross-validated per sample while the foundation arms are
  cross-validated per patient, and that the labels file carries no
  patient column -- so the leak could be neither checked nor ruled
  out. It is in fact recoverable from the sample ids themselves: the
  Cristiano ids carry a draw suffix (`CGPLLU13_D28`, `CGPLLU13_D5`,
  `CGPLLU13_D91`, `CGPLLU13_D-2`), so the prefix before `_D` is the
  patient. On the training cohort that gives 493 patients over 537
  Cristiano samples, **15 patients contributing more than one draw,
  and 59 samples (9.4% of the 627) belonging to such a patient**; the
  121 Jiang ids carry no draw suffix and read as one sample per
  patient. Under the per-sample split those 59 samples have another
  draw of the same patient in the training folds -- the same mechanism
  the audit-2 P0-A finding fixed for the foundation arm, never applied
  to the panel arms. The plan now carries the measurement and the
  cheap fix: the patient id is the id prefix, and no new data is
  needed.

- **The suite is 1041 tests, and every document that says so now says
  1041.** Registering the FRAGMA plan in the figure registry -- it quotes
  three headline figures, so it has to be named for them, like every other
  document that carries them -- added one parameterised case to the
  figure-copy guard, and the count guard said so before the documents
  did. The count was measured, not typed: 1041 collected across
  `pytest src test`, 813 in `test/`, 856 in the fast-path gate, 855 core
  and 186 deep-learning in CI. Seventeen documents were updated one
  explicit replacement at a time -- a raw search-and-replace would have
  rewritten the SVG path coordinates in
  `docs/figures/fig5_encoder_architecture.html` and the commit hash
  `8c812c0` that appears in four places. The methods manuscript's LaTeX
  is regenerated from its markdown, the submission PDF is rebuilt (it
  states the count on its availability page), and the arXiv bundle still
  compiles standalone to the same nine pages.

- **A FRAGMA-style bisulfite-free fragmentomics plan, written before any
  code.** `docs/FRAGMA_ABLATION_PLAN.md` is the Phase 1 audit and
  implementation plan for a third, cleavage-inferred methylation channel:
  what the repository does today, eight audit findings with their
  evidence, the exact files that will be added and modified, how the
  channel plugs into the existing per-sample fusion interface, and the
  local paths that exist against the ones that do not. Nothing has been
  implemented and nothing in the pipeline has been changed -- the plan
  is on disk so that it can be argued with before it is built.

  The plan is registered in the figure registry for the three headline
  figures it quotes, so it is protected from drift like every other
  document that carries them; the repository's own depth guard caught a
  stale figure in its first draft (the training cohort is 38,774,835
  fragments per sample, not the 37 M an old source docstring still
  says), and the plan now carries the measured number.

  The audit's headline finding is a protocol asymmetry: the panel and
  fusion arms are cross-validated **per sample**
  (`StratifiedKFold`) while the foundation arms are cross-validated
  **per patient** (`GroupKFold`, the audit-2 P0-A fix), and the labels
  file carries no patient identifier, so the panel arms' patient
  leakage cannot even be checked. Their numbers are quoted side by side
  (0.9884 against 0.9825). A new arm measured under a different
  protocol would not be interpretable, so the plan makes the
  patient-grouped protocol a precondition and lists the missing
  patient mapping as the first thing it needs.
- **The three candidate paragraphs, prepared for the submission manuscript**
  (on a branch, not on `main`). The paragraph that reports the screening
  cohort no longer calls it "the first stage-graded public plasma
  cohort that ships fragment data": the ccRCC cohort was scored earlier
  and carries a pT stage too (all six of its cancer samples are stage
  III). What makes this cohort the one that can answer the Stage I
  question is that its stage labels **span a gradient** (0: 5, 1: 22, 2:
  10, 3: 2), and the ccRCC cohort's do not. Three measurements had been made and
  drafted but not applied: the PHTS screening-cohort null, the
  sequencing-depth control for the held-out publications, and the SAUNA
  tumour-fraction gradient. This branch puts all three into
  `paper/paper.tex`:
  - a new paragraph in the external-validation section for the graded
    cohort, with its own limits (nine samples, one patient sampled
    three times, the cohort's fragment-size shape against the training
    cohort's) and the two correlations the finding rests on (rho 0.8154
    and 0.9643);
  - a depth-control sentence and the graded cohort's limits on
    limitation (6);
  - the screening-cohort measurement on limitation (7) --- the null
    about the data rather than the model, with the within-cohort
    control (0.5465) that rules out the other reading, the depositor's
    published effect visible only in the 22-sample post-SMN arm, and the
    consequence: no public plasma cohort we could measure supports a
    Stage I claim.

  `scripts/check_candidate_paragraph_numbers.py` now checks 43 drafted
  numbers against the artifacts (three more than before: the short/long
  ratio's rho and its p-value, and the post-SMN arm's size), with the
  two p-values compared at the precision they are written in. The
  submission PDF is rebuilt (9 pages, 3 figures) and the arXiv bundle
  still compiles standalone.

  **This branch is local and unpushed, and the paragraphs are prepared,
  not approved.** Whether they belong in the submitted manuscript is the
  author's call.

- **The CANCER-SEEK modules, ported onto current `main` as a branch that
  merges cleanly.** PR #7 (`feat/cancer-seek-integration`) has been open
  since 2026-10-17 and carries the same twelve modules ported from three
  archived sibling repositories, but it can no longer be merged: its head
  is 72 commits behind `main`, and 16 of the files it touches are prose
  `main` has rewritten since. This branch takes only the **additive**
  part, which conflicts with nothing:
  - `src/ultrasensitive/` (UMI correction, CNV analysis, low-VAF variant
    calling, a beta-value methylation processor, a spike-in LOD
    simulator), `src/methylation/` (cfRNA persistence coupling, a
    methylation-array reader) and `src/screening_policy/` (an RL
    screening policy), ported unchanged;
  - the four accompanying documents (`docs/CANCER_SEEK_ARCHITECTURE.md`,
    `docs/ROADMAP_CANCER_SEEK.md`, `docs/ultrasensitive/PHASE0_PLAN.md`,
    `docs/legacy/DATA_SCIENCE_ML.md`);
  - the `ultra` and `ultra-rl` optional-dependency extras, and the
    `ultra` pytest marker, registered in `pyproject.toml`.

  Two defects in the ported tests are fixed, because they had never run:
  they lived in `test/test_methylation/__init__.py` and
  `test/test_ultrasensitive/__init__.py`, and pytest's default
  collection patterns are `test_*.py` and `*_test.py` — a file named
  `__init__.py` matches neither, so all fourteen of them were silently
  never collected. They are now `test_*.py` and they run (14 passed on
  current `main`; the import chain needs only numpy, pandas and scipy,
  all of which the core CI job installs).

  The port raises the suite from **1100 tests to 1114** (928 core + 186
  deep-learning; the fast-path gate from 915 collected to 929), so every
  document that states the count moves with it: the four manuscripts, the
  README badge and its suite table, the Chinese README, the reviewer
  note, the venue map, the portfolio roadmap, the docs site, `RESULTS.md`
  and `TEAM.md`. The submission PDF is rebuilt from the changed
  manuscript (9 pages, 3 figures) and the methods manuscript's LaTeX is
  regenerated from its markdown.

  Whether the CANCER-SEEK stack belongs in a repository whose published
  methylation result is a *measured null* on real public fragments is the
  author's call, not the
  repository's: the architecture document states a 0.001% ctDNA design
  goal that nothing here has measured.

- **Both manuscripts now carry the AI-use disclosure.** bioRxiv expects
  it, arXiv asks for it, and PLOS's Ethical Publishing Practice requires
  it ("must be clearly reported in a dedicated section of the Methods,
  or in the Acknowledgements section") and treats its absence as
  misrepresentation of methods and contributions. The paragraph names
  the tools the repository's own records name -- `TEAM.md` §1.2: the
  OpenAI / Anthropic / Google providers behind the multi-persona audit
  agents -- plus MiniMax, which ran the current audit-and-fix round.
  It says what the tools did (wrote and reviewed analysis code, ran the
  scripts, performed the audits recorded in `AUDIT_2_FINDINGS.md`,
  drafted and edited parts of the manuscript) and what they did not do
  (generate, alter or interpret any primary data, figure or statistical
  result), and that every number is produced by the committed code from
  the committed artifact. The disclosure took the submission PDF from 8
  pages to 9, and every document that states the page count was
  updated with it.

- **The GSE124600 cohort is now measured, not quoted.** The GEO survey
  described GSE124600 from the series description; this measures it.
  `results/geo_gse124600_cohort.json` records what the three deposited
  supplementary files actually contain -- 205,250 CpG loci per matrix,
  **274 plasma sample columns** across the two plasma files (268 + 6) and
  66 tissue columns (33 colorectal cancer tissue + 33 adjacent mucosa) --
  with each file's byte count and sha256, the stage-label distribution
  counted from the GEO sample records, and the series record's own design
  quote and the quality-control arithmetic behind the cohort size.
  `test/test_geo_gse124600_cohort_is_consistent.py` keeps that artifact and
  the documents that quote the cohort honest: it checks the artifact's own
  arithmetic, pins the cohort size and the stage distribution, and finds
  the documents by scanning the tree for the accession, so a document that
  quotes GSE124600 without the artifact's numbers fails.

- **The affiliation is now checked as a string, not only as "is an
  employer named".** The author guard compared the name string and the
  ORCID across six surfaces, and asked whether one of them named an
  employer -- but it never compared the affiliation itself, and the
  surfaces did not agree: the manuscript's author block said
  `Independent Researcher`, `CITATION.cff` said "Independent Researcher
  (no institutional affiliation; verified email domain umich.edu)", the
  generated abstract said `Independent Researcher`, and the submission
  sheet's form values said "Independent Researcher, Hong Kong" -- a
  locality that appears nowhere in the PDF the form uploads. That matters
  because the form's Author field and the paper's title page are read
  side by side, and `docs/SCHOLAR_VISIBILITY.md` §1 says Google Scholar
  matches a paper to a profile by the affiliation string. The guard now
  compares the declared affiliation across the manuscript, the citation
  metadata, the generated abstract, the JOSS paper and the submission
  sheet's two form rows. It ignores a trailing parenthetical -- the
  citation metadata qualifies its value that way, and that qualifier is
  metadata about the declaration rather than a different declaration --
  and nothing else, so a locality added to one surface only is caught.
  The three new checks move the suite from 1024 to 1027 tests, so every
  document that states the count moves with them and the submission PDF
  and the arXiv bundle are rebuilt.

- **Zenodo was searched for the first time, and it holds a second external
  cohort this repository can score.** The goal asked for processed cfDNA
  features that are public and need no IRB, and the survey had covered
  GEO over 99 series but only two known Zenodo records. Eight queries
  against the Zenodo records API (`scripts/zenodo_cfdna_survey.py`,
  artifact `results/zenodo_cfdna_survey.json`) brought back **142
  distinct records** in the first pages, and one of them is exactly what
  the goal names: **10.5281/zenodo.21269430**, per-sample hg38 fragment
  BED files for 12 plasma samples -- 6 clear-cell renal cell carcinoma
  patients and 6 matched healthy controls -- with a sample metadata table
  carrying the pT stage.
  `scripts/external_cohort_zenodo_ccrcc.py` extracts the repository's
  five benchmark channels from those files and scores them with the model
  trained on FinaleDB publications 6 + 8, importing the protocol from
  `scripts/external_validation_finaledb.py` rather than re-implementing
  it -- the same training-derived threshold (0.976602) comes out of both.
  The result is in `results/external_cohort_zenodo_ccrcc.json`: **AUC
  0.9444**, DeLong 95% CI [0.8156, 1.0], **exact permutation p =
  0.0043** over all 924 label assignments, and the ranking is stable
  across the three harmonisations (0.9444 / 0.9722 / 0.9722).
  This is a second external family -- a different cancer type, a
  different laboratory, a different data source -- and three honest
  limits travel with the number: all six patients are **pT3a (stage
  III)** and two have distant metastasis, so it is a late-stage cohort;
  the assay is about 30x shallower than the training cohort's; and the
  **absolute threshold does not travel** (at the training cohort's
  99%-specificity threshold the cohort's specificity is 0.5, because the
  whole cohort sits high on the score axis -- the controls' median score
  is 0.869 against 0.003 for the training cohort's). An AUC is a rank
  statistic, which is why the rank is the honest number to quote for a
  held-out cohort and a probability threshold taken from another cohort
  is not. `test/test_zenodo_cfdna_survey_and_ccrcc_cohort.py` keeps the
  artifacts, the documents and the pins together.
  A fourth limit was measured afterwards and travels with the number:
  **the cohort's depth is a confound**. The two arms were sequenced to
  different depths (median 1,106,290 fragments per patient against
  931,526 per control), and **depth alone separates them at AUC
  0.8333** -- so the question the headline has to answer is whether the
  model's separation IS the depth. It is not: regressing the score on
  the depth and scoring what is left gives **AUC 0.9722** (partial
  Spearman of score against label given depth 0.6777, against 0.7725
  uncontrolled). The confound is real, is disclosed, and the separation
  survives it. The artifact's `depth_control` block holds the numbers.
  Reading the deposited fragments needed one change to the repository's
  own code: the files are standard BED files and carry a header line
  (`#chrom start end name mapq strand`), which `read_fragments` could
  not parse, so it now skips a leading `#` line. The FinaleDB files do
  not have one, so the training cohort's features are unchanged.

- **The stage-labelled cohort's methylation matrix was opened, and the
  answer is measured rather than planned.** `ULTRA_EARLY_READINESS.md`
  §1.3 called the stage breakdown the one readiness gap and said the
  public cohort with stage labels (GSE124600) "would need a methylation
  feature extractor and its own model". The matrices were downloaded and
  opened instead (`scripts/geo_gse124600_methylation_cohort.py`,
  artifact `results/methylation_cohort_geo_gse124600.json`):
  * the matrix is a methylated-CpG **CALL** matrix with normalised
    counts -- 91.1% of the 205,250 x 274 cells are exactly 0 and the
    maximum is 6,949.25, so a zero means "not called methylated in this
    sample", not "0% methylated";
  * the per-locus summaries are **anti-correlated** with cancer (AUC
    0.27-0.41); the only class signal is the number of CpGs called
    methylated per sample (15,637 in the healthy controls against 20,130
    in the cancer plasma, AUC 0.7688, permutation p < 0.0001) -- a
    burden/coverage measure, the same shape as this repository's own
    FinaleMe null, now reproduced on an independent and larger deposit
    that carries stage labels;
  * the stage breakdown is a **negative** answer: the called-CpG count
    does not rise with stage (Spearman rho 0.0961, p = 0.26 over the
    142 cancer samples; the per-stage AUCs against the controls are
    0.7130 / 0.8223 / 0.7188 / 0.8288). The one public cohort with
    per-sample stage labels does not deliver a Stage I result either, so
    the readiness gap is closed with a measurement rather than a plan --
    and it stays open.
  The checks live in `test/test_geo_gse124600_cohort_is_consistent.py`,
  next to the cohort they belong to, and they pin the finding, the stage
  answer, and the rule that a document quoting the finding has to carry
  the negative answer with it.

- **The Zenodo survey now reads the deposits' cohort tables, not just
  their descriptions.** A survey that stops at the record's description
  reports a labelled cohort as unlabelled. SAUNA's deposit
  (10.5281/zenodo.15097509) carries a `metadata.tsv` with each sample's
  group, coverage and **tumour fraction**: 9 samples (7 CRC, 2 benign)
  at 15-33x coverage, one patient sampled three times with the tumour
  fraction rising 0.2903 -> 0.3271 -> 0.4029. That is the closest
  public thing to this repository's early-detection question -- a
  fragmentomics cohort with a GRADED cancer label at more than the
  training cohort's depth, and a longitudinal series in public data. It is not
  extracted here (13.1 GB, about 148 M fragments per sample -- 296 M
  reads, counted from the files) and no
  number from it is quoted yet; it is recorded with its labels, depths
  and tumour fractions in `results/zenodo_cfdna_survey.json` and
  described in `docs/PUBLIC_DATA_SOURCES.md` §6.2. The survey artifact
  now records which deposits are EXPECTED to carry a cohort table, and
  the guard fails when one is declared and not read -- the earlier note
  in the survey that said the labels were not in the record was wrong,
  and the guard is what makes that kind of claim checkable.

- **A third external cohort, the first stage-graded *fragment* cohort, and
  a negative result with a measured cause.** The Cleveland Clinic PHTS
  screening cohort (Zenodo 10.5281/zenodo.15109495; Liu et al., *Cell
  Reports Medicine* 2024) carries 99 plasma samples with the depositor's
  own stage column, its pre/post split and its diagnosis dates. It has
  been unpacked, converted and scored with the same protocol as the ccRCC
  cohort (`scripts/prepare_zenodo_phts_cohort.py`,
  `scripts/external_cohort_zenodo_phts.py`; artifacts
  `results/zenodo_phts_prep.json`, `results/external_cohort_zenodo_phts.json`):
  * the deposit ships **BEDPE**, not fragment BED. The extractor reads
    columns 1-3, which in a BEDPE are the first mate's coordinates, so
    fed as-is it reads a "fragment" one read long (about 146 bp instead
    of 167 bp) and the fragment-size distribution collapses onto the
    read-length peak -- silently, with every channel wrong by the same
    factor. The preparation script converts each member to the fragment
    form and refuses to report success unless every sample shows the
    nucleosome ladder. All 99 pass; 302,801,515 fragments.
  * the deposit is mapped to **hg19** (chr1 runs to 249,239,706; hg38's
    ends at 248,956,422), while the feature grid is hg38 -- the grid the
    training cohort's features use, so it is the right one. The report
    records the cost: 0.433% of the fragments are dropped by it.
  * the "pre-diagnosis" arm is **not** a lead-time arm. The depositor's
    `date_diff` column puts every one of those nine draws 1 to 7 days
    before the diagnosis, so the longest lead time anywhere in the cohort
    is 7 days and the tumour was already there. An arm called
    "pre-diagnosis" is not an early-detection arm.
  * the tumour-naive model does **not** separate the classes: AUC
    **0.4506** [0.3343, 0.5669], sampled permutation p = 0.80, and the
    null survives the harmonisation choice -- three variants that let the
    cohort normalise itself give 0.4506 / 0.4563 / 0.4563, and the
    control that normalises it by the **training** cohort's statistics
    gives 0.5388 [0.4232, 0.6544], still including 0.5. The stage
    breakdown is flat -- the pre-diagnosis arm (n=9) at chance, stage 0
    0.556, stages 0-1 0.4119, stages 2-3 0.575, all staged 0.4621, no
    stage monotonicity (rho 0.172, p 0.297). This is the first
    stage-graded fragment cohort the repository has scored, so the stage
    question now has an answer rather than a plan.
  * and the null is **not about the transfer**: a model fitted and
    cross-validated inside the cohort reaches AUC 0.5465, CI [0.4319,
    0.6612], and read one channel at a time every interval over the whole
    cancer arm includes 0.5 (0.4367-0.5759). This cohort has no class
    signal in these channels to find, so it is not a valid external test
    in either direction -- it shows where the channels stop working
    (mostly subclinical disease in a screening population), not that the
    model fails.
  * the effect the depositor published does show up, in the arm with the
    highest tumour burden: read one channel at a time, the
    second-neoplasm arm separates (the short/long ratio is higher there
    -- AUC **0.6455** [0.5008, 0.7901], in the direction the depositor's
    own paper reports -- the fragments are shorter, and the
    di-nucleosome proportion is lower). Over the whole cancer arm the
    same channel's interval includes 0.5 again (0.5714 [0.4574, 0.6854]):
    the effect is in the highest-burden arm and not in the cohort.
  The checks live in `test/test_zenodo_cfdna_survey_and_ccrcc_cohort.py`,
  next to the cohorts they belong to, and they pin the finding, the null,
  the lead time, and the rule that a document quoting the numbers has to
  carry the limits with them.

- **A cohort with enough tumour burden does separate -- and the model
  reads the burden.** The SAUNA deposit (Zenodo 10.5281/zenodo.15097509)
  is nine colorectal plasma samples at 15-33x, mapped to hg38, with
  the depositor's own per-sample tumour fraction: 0.0049 to 0.4029, and
  one patient sampled three times as it rises 0.2903 -> 0.3271 -> 0.4029.
  It is the closest public thing to this repository's early-detection
  question -- the training cohort's own cancer type, the build the
  feature grid uses, a graded dose rather than a label -- and it has now
  been unpacked, verified and scored with the same protocol as the other
  held-out cohorts (`scripts/prepare_zenodo_sauna_cohort.py`,
  `scripts/external_cohort_zenodo_sauna.py`; artifacts
  `results/zenodo_sauna_prep.json`, `results/external_cohort_zenodo_sauna.json`):
  * the tumour-naive model's score tracks the tumour fraction: Spearman
    rho **0.6611** over the nine (sampled permutation p = 0.0641) and
    **0.8154** within the seven CRC samples (p = **0.0355**);
  * the raw channel carries more of it than the model does -- the
    short/long ratio's rho against the tumour fraction is 0.7333 overall
    (p = 0.0329) and **0.9643** within the CRC samples (p = **0.00305**);
  * all four harmonisation variants agree on the sign and the size
    (rho 0.66-0.75), so this is not an artefact of how the cohort is
    normalised;
  * the one patient sampled three times has a short/long ratio that
    rises monotonically (0.20709 -> 0.23023 -> 0.26068) and a median
    fragment length that falls (297 -> 295 -> 291 bp). The model's own
    score is saturated at 1.000000 on all three, so it cannot be
    monotone -- the channel moves under it, the score is at its ceiling;
  * the binary contrast is thin and is not the readout: CRC vs benign is
    0.7143 [0.3101, 1.0] on seven against two.
  Against the PHTS cohort's null (above), this is the other half of the
  picture: in a cohort with enough tumour burden the channels read it,
  and in a screening population whose malignant samples are mostly
  subclinical there is nothing to read. Nine samples and one patient
  sampled three times is still a small measurement, and the library's
  fragment-size shape differs from the training cohort's (short/long
  ratio 0.0849 against 0.2182), so the gradient is the honest number
  here and the absolute threshold is not.
  The extractor had to change to make the measurement possible at all:
  these files hold up to 307 million fragments each, and reading one
  whole -- with the chromosome column as Python strings -- needs more
  memory than the machine has. It now reads chunk by chunk, which gives
  exactly the same numbers (re-extracting three ccRCC samples with the
  new code reproduces the committed feature files bit for bit).

- **The end-motif tables are scored, and the confound control is
  what they show.** Zenodo 10.5281/zenodo.17253504 publishes per-sample
  4-mer end-motif frequencies for 223 cfDNA samples -- 87 healthy
  controls from two studies and 136 cancer samples (breast 50, NSCLC 56,
  metastatic colorectal 30) in two library preparations. It is the only
  deposit in the survey carrying **the channel the PHTS paper's own
  finding rests on** -- fragment end motifs -- with cancer/healthy
  labels and per-sample values, and it is 2.3 MB rather than gigabytes
  (`scripts/prepare_zenodo_endmotif_cohort.py`,
  `scripts/external_cohort_zenodo_endmotif.py`; artifacts
  `results/zenodo_endmotif_prep.json`,
  `results/external_cohort_zenodo_endmotif.json`).
  * The tables' motif rows are in the same lexicographic ACGT order as
    the repository's own motif index, which the preparation script
    verifies rather than assumes.
  * The numbers look strong: the published claim's statistic (the
    fraction of 4-mer end-motif counts beginning CC or CA) is higher in
    the cancer arm -- median 0.2637 against 0.2466, AUC 0.8207,
    permutation p = 5e-05 -- and a cross-validated model inside the
    cohort separates cancer from healthy at AUC 0.9958 [0.9884, 1.0].
  * And the confound control rules them out as cancer signals. The
    healthy arm comes from two studies and the cancer arm from three
    others, so a library-level difference is not separable from a class
    difference here -- and the control says how large it is: **the same
    256 features separate BC from NSCLC, two cancer groups from
    different studies, at AUC 0.9996**, higher than the
    cancer-versus-healthy separation, and the two healthy studies differ
    on the CC-/CA-end fraction at AUC 0.7057. The per-group medians say
    the same thing (HI25 0.1586, mCRC 0.1407, HI37 0.2477, BC 0.2645,
    NSCLC 0.2678): the three groups that sit high are the ones whose
    libraries sit high.
  * So none of the class AUCs in that artifact can be read as a cancer
    signal. An AUC without that control is not a result, and the
    artifact says so.
  * The repository's own motif model, trained on the 98 training-cohort
    samples that carry a motif vector (48 healthy, 50 hepatocellular
    carcinoma), lands at **AUC 0.3413** here -- inverted. That is what a
    mismatch of definitions looks like: the deposit says the motifs
    come from the 5' fragment boundary but does not say whether both
    strands' ends were counted per fragment, which is what the
    repository's extraction does. The ambiguity is stated in the
    artifact, and the inversion is the evidence for it.

- **The methods manuscript has a LaTeX port, and the port is generated
  rather than transcribed.** `paper/METHODS_PAPER.md` is what the
  repository edits and reviews; the venue submission needs LaTeX, and a
  hand-transcribed copy of a manuscript is two documents that agree until
  somebody edits one of them. `scripts/markdown_to_latex_paper.py` reads
  the markdown and writes `paper/METHODS_PAPER.tex`: every sentence,
  table, list, reference and all six figures come across, with the
  manuscript's own section and figure numbers -- the generator checks
  that LaTeX's counters agree with the numbers the markdown wrote out by
  hand -- and the result compiles to 25 pages under pdfTeX and tectonic.
  `--check` compares the committed `.tex` with a fresh generation **and**
  compares the two documents' texts word for word, so a converter that
  drops a sentence or changes a number is caught; the byte comparison
  alone cannot see that, because a converter that loses a sentence
  produces the same `.tex` every time. CI compiles the manuscript and
  runs both checks. `scripts/markdown_to_latex_paper.py`,
  `paper/METHODS_PAPER.tex`.

- **The release is archived and citable: 10.5281/zenodo.24453044.**
  Zenodo's GitHub integration is enabled for this repository, and the
  v2.3.0 release was archived and published automatically: the record
  is <https://zenodo.org/records/24453044> (v2.3.0, MIT, the source
  archive `rollroyces/deepcatch-v2.3.0.zip`), the DOI is registered
  with DataCite, and the GitHub release carries the submission PDF.
  The DOI is declared in `CITATION.cff`, in `MODEL.md`'s BibTeX entry,
  in the methods paper's availability section and in the preprint's
  data-availability section, and
  `test/test_release_doi_is_consistent.py` checks that all four agree,
  that none of them carries a placeholder, and that no DOI appears in
  an availability statement without being declared. The v2.2.0 release
  predates the integration and still carries no DOI.

### Fixed

- **The "publish the preprint" page did not say which order the release
  and the upload had to come in.** `NEXT_STEPS.md` §0 was written when the
  v2.3.0 archive was the manuscript's own archive, and it still read as a
  three-step browser session. Two facts have changed it. The preprint's
  availability statement and the form's Comments field both cite the
  release DOI, so the release that is cited has to be the one that
  *contains* the manuscript being uploaded -- and the v2.3.0 archive does
  not contain it once anything changes `paper/paper.tex`, such as the
  CC BY 4.0 notice or the candidate paragraphs. And the JOSS submission
  needs a release cut from the tree that carries the JOSS paper whatever
  else happens, because the v2.3.0 archive's `paper.md` predates JOSS's
  format change. The section now gives the two orders, says which
  decision picks between them (the licence, because the notice is the
  only thing in the pair that changes the manuscript), and points at the
  release guide and the ORCID steps that follow.

- **The arXiv bundle's name was named in four places and checked in
  none.** The archive's file name carries the version --
  `deepcatch_v2_3_0.tar.gz` for 2.3.0 -- and it is written by
  `scripts/make_arxiv_bundle.py`, uploaded by the paper workflow, and
  read by the two bundle guards. A version bump that missed one of them
  fails silently on both sides: the workflow's upload step is
  `if-no-files-found: warn`, so it would publish an EMPTY artifact and
  leave the job green, and a guard whose file is not there skips itself
  -- which is exactly the guard that says "no local bundle, nothing to
  check". The upload would then have no archive to submit, and nothing
  would say so. The name is now read out of the builder and checked
  against the version the citation metadata declares, and the workflow
  and the two guards are checked against it.

- **The repository's own description still described the architecture this
  repository replaced.** It reads *"DeepCatch: performance-weighted
  multi-modal fusion for ultra-early cfDNA cancer detection.
  Fragmentomics, methylation, sequence."* -- and "performance-weighted
  multi-modal fusion" is the fusion this repository replaced with a
  regularized late fusion, because the neural encoder it used to weight
  scored 0.554. It also carries none of the "research use only, not
  clinically validated" framing the README leads with, on a repository
  whose headline numbers come from public cohorts and whose published
  methylation result is a measured null. A description is a setting
  rather than a file, so no guard can watch it -- it is a public
  statement of the work, and it is the first line a reader or a
  reviewer sees. `docs/SCHOLAR_VISIBILITY.md` now carries it, what it
  says, what is wrong with it, and the exact command that replaces it;
  which sentence to use is the author's.

- **The reproduction proof skipped three numbers and reported it as a
  note.** The comparison in `scripts/reproduce_check.py` named
  `sens_at_spec_ablation_n20.json` for the foundation encoder's loss
  ablation -- an artifact the pipeline no longer produces, because the
  loss ablation was folded into the CE run that carries the null control
  the manuscripts quote. The three numbers were therefore never
  compared, and the run said so in a line that began with "note:" and
  carried on: a proof that quietly stops proving three numbers is
  indistinguishable from a proof that passes. The comparison now names
  the artifact the pipeline writes, and a number the run produced that
  the committed artifact does not carry **fails** the run rather than
  annotating it -- which is the same failure in the other direction
  (a stale committed artifact) and was equally silent.

- **The committed artifacts were not what the code writes.** The full
  driver (`bash paper/REPRODUCE.sh`, ~40 minutes on the development
  machine) was run end to end against the committed tree: every step
  ran, **all 72 compared numbers reproduced**, the four figures came out
  **byte-identical** to the committed ones, and the pytest gate was
  green. Two things came out of it that no guard had caught. The
  committed methylation artifact carried three-decimal values where the
  script writes four (0.906 against 0.9061), so the artifacts in the
  repository were not what the code produces; they are regenerated and
  committed now, and the documents' generation stamps are current. And
  `results/REPRODUCE_REPORT.md` -- the output of the superseded
  `scripts/reproduce_all.sh`, from a 2026-09-28 run in which every step
  skipped -- was still in the repository, describing a run that
  reproduced nothing next to a claim that every number is reproduced.
  It is removed: the driver the manuscript names is
  `paper/REPRODUCE.sh`, and this is its result.

- **The Zenodo record's creator affiliation was flagged but not
  written out.** `ZENODO_SETUP.md` said the published v2.3.0 record's
  creator affiliation was stale -- it still reads as it stood at that
  tag -- and left the string truncated and the replacement unstated. The
  record was read on 2026-11-28 and the affiliation is exactly
  "Independent Researcher (no institutional affiliation; verified email
  domain umich.edu)". The parenthetical is wrong twice over: it names
  an institutional email domain in a record whose affiliation is
  "Independent", and it calls that domain *verified* when the author
  has since graduated, so it is no longer evidence of anything current.
  The guide now carries the string to find and the string to put in its
  place -- "Independent Researcher", the one every other surface already
  declares -- and the venue map's JOSS row no longer tells him to
  submit against the archive whose paper.md is the old one.

- **The JOSS paper had never been compiled in JOSS's own toolchain.**
  `paper.md` is the file JOSS's build reads (`openjournals/inara` compiles
  `paper.md` from the repository root with pandoc), and nothing in this
  repository ever ran it through that toolchain: the CI compiles the two
  LaTeX manuscripts and ignores the markdown paper that a JOSS reviewer
  reads. It compiles -- `pandoc paper.md --standalone -t latex` and then
  LaTeX gives a six-page PDF with the title, date and Summary intact --
  and its YAML follows the format JOSS documents (`authors` with `name`,
  `affiliation` and `orcid`; `affiliations` with `index` and `name`;
  `date`), including an ORCID that passes the checksum JOSS's own author
  filter applies before it keeps the iD. The venue map records it, so the
  claim that the paper is submittable is now a measurement rather than
  an expectation.

- **The JOSS paper cited a release whose archive does not contain the
  paper.** `paper.md` named **10.5281/zenodo.24453044** -- the v2.3.0
  archive -- as "the release of this version", and JOSS's reviewers read
  the archive the paper points at. That archive's own `paper.md` is the
  older paper: it predates JOSS's late-2025 format change and is
  **missing four of the sections JOSS asks for** ("State of the field",
  "Software design", "Research impact statement", "AI usage
  disclosure"), so the paper a reviewer would have found fails the
  format the same submission claims to meet. The DOI was also the one
  surface of the release that no guard watched: the release-DOI check
  covered `CITATION.cff`, the model card and the two manuscripts, and
  not the JOSS paper. The JOSS paper is now one of the five places the
  check watches, and its DOI is trimmed the way the repository's own
  DOI checker trims one (a DOI that ends a sentence is followed by a
  full stop, and the full stop is not part of it). The venue map now
  records what the check cannot: that the JOSS submission needs a
  release cut from the tree that carries the submitted paper.

- **The submission PDF's page count was quoted in four documents and
  checked in none.** "9 pages, 3 figures" appears in `paper/README.md`,
  `paper/METHODS_PAPER_STATUS.md`, `NEXT_STEPS.md` and
  `docs/JOURNAL_SUBMISSION.md`, and the count has moved before -- the PDF
  was eight pages and became nine, and each document was edited by hand
  to follow. Nothing compared any of them with the PDF: a manuscript that
  grew a page would have left all four stating a length the submission
  does not have, and the reader who downloaded the PDF would find a
  document that does not describe it. The counts are now read out of the
  submission PDF itself and out of the manuscript's figure list, and the
  documents have to agree with them; the methods manuscript's own length
  is a different document's claim and is left alone.

- **The arXiv form's Comments field carried neither the length nor a
  guarantee that what is pasted is ASCII.** arXiv asks for it -- "Indicate
  number of pages and number of figures" -- and the sheet's Comments
  field did not say how long the submission is, so the arXiv page would
  have described the paper without its length. And arXiv's metadata
  fields accept ASCII only ("Our metadata fields only accept ASCII
  input"), whose usual cause of rejection is a curly quote or an em dash
  copied out of a PDF viewer -- a risk this sheet carries in every cell,
  because its prose is full of them. The sheet now states "9 pages, 3
  figures", and the checker resolves those two numbers against the
  committed PDF and the manuscript, and refuses any pasted value that
  holds a character arXiv would reject.

- **The submission form's field values were checked against nothing.** The
  form checker resolved every NUMBER the form quotes against the artifact
  it comes from, but the arXiv sheet's words -- the title, the byline, the
  affiliation, the ORCID, the categories, the DOI in the Comments field,
  the licence and the archive's name -- were only as good as the day they
  were typed. A sheet carrying the v2.0-era title (the one bioRxiv
  rejected on 2026-11-25) or an institutional affiliation would have passed
  every check and put a different paper on the arXiv page than the PDF
  carries. Each of those fields is now read out of the repository and
  compared: the title against `paper/paper.tex` and `CITATION.cff`, the
  byline and the affiliation against the declared ones, the ORCID against
  the citation metadata, the categories against the archive the author
  registers with, the Comments field against the released DOI and the
  repository URL, the licence against arXiv's own options and against the
  licence the manuscript states on its first page, and the archive's name
  against the file the bundle builder writes. Every field was tried
  against a copy of the sheet with that field broken, and every one of
  them is caught.

- **The submission form was checked against six of the numbers it
  quotes.** `paper/BIORXIV_SUBMISSION.md` is gitignored, so the check
  that guards it runs only on the author's machine -- which is where
  the form is filled in, so that is where it matters. But it resolved
  six figures and the form quotes twelve, and the two lengths it
  states -- the arXiv metadata field's 1,915 and the manuscript's own
  2,940 -- were not checked at all.
  All twelve are resolved against the artifact that holds them now
  (the pooled cross-study figure and its spread, the two transfer
  directions, the neural encoder's AUC and the LR baseline it is
  compared with, the external AUCs, the fusion result and the
  methylation null), and both lengths are checked against the text the
  generator produces. The form's claim table is now checked row by
  row: each row names the artifact its figures come from, and every
  figure in it has to be one that artifact holds.
  One rule in the checker was wrong and made it reject a correct
  number: it compared by rounding, and Python rounds 0.6805 down to
  0.68, so the form's "0.681" -- what every document in the repository
  says, and what the artifact rounds to by half-up -- was reported as a
  mismatch. It now uses the same tolerance the number guard uses for
  the documents, so the form and the guard cannot disagree about what
  a written figure means.

- **The cohort write-ups were not held to their cohorts' headline
  figures.** The five public plasma cohorts' artifacts were pinned by
  the cohort check's expected constants — but only on the artifact side.
  A document could state a cohort's figure wrongly and the artifact
  would still match its expectation, because nothing connected the two.
  The two READMEs did it: they name the PHTS cohort and quote its
  in-cohort figure and its short/long ratio, but not the cross-cohort
  AUC — so the headline number, the one a reader checks first, was the
  one the front page did not carry. Both READMEs now carry it
  (0.4506, CI95 [0.3343, 0.5669]).
  Every document that mentions a cohort now has to state that cohort's
  headline figure — the same obligation the cohort's limits already
  had, and the one that makes a wrong number in a write-up fail
  instead of passing unnoticed.

- **The dead-link check stopped running whenever the network blinked.**
  `scripts/check_dois.py` asked the registry once per identifier, and a
  single timeout or DNS failure reported the whole registry as
  unreachable; the script then exits 2, and the test that calls it
  skips rather than fails. The consequence was not visible in a count
  of passes and skips: the same branch, the same commit, measured at
  809 passed / 33 skipped in one run and 810 / 32 in the next, and the
  extra skip was the dead-link check quietly standing down.
  The fetch retries now -- twice more before it gives up -- so a
  transient error stays a transient error and the check runs. A registry
  that is really down still says so, and the check still skips. The
  retry is measured, because "the check was not there" is exactly what
  a pass/skip count cannot show.

- **The results index's Gemma table quoted one seed of the companion's LR
  baseline as its mean.** It said "LR-on-PCA(200), 5-channel (627
  cohort) | 0.9745 ± 0.0022"; 0.9745 is the fifth seed's value in the
  companion's `results/lr_no_pca_vs_pca200.json`, and the mean that same
  file records is 0.9732 ± 0.0022 — which the table *above* it in the
  same document quotes correctly. The delta was computed from the seed,
  so it read +0.3989 where the mean gives +0.3976.
  The table now quotes the mean, the delta follows from it, and the
  section names the companion repository and the commit it reads
  (`eb1529e`). The document named the companion elsewhere, but not in
  the section that quotes it.
  Two checks hold this. A section that states a companion figure has to
  name the companion; and where the companion's figures are a snapshot,
  the section has to state the snapshot's figures *together* — a
  document-level check cannot see a disagreement between two tables in
  the same file, which is exactly what a seed quoted as a mean looks
  like.

- **The ccRCC cohort's table understated the training cohort's depth.** It
  said "about 30 M in the training cohort"; the SAUNA and PHTS
  preparations both record that cohort's median fragment count as
  38,774,835 — 38.8 M — and the SAUNA section of the same document said
  38.8 M. The two statements were 23% apart and in opposite directions
  from each other, and nothing held either: the depth is a property of
  the *training* cohort, not of the cohort being measured, so it is not
  one of the cohorts' own figures and no guard covered it.
  A check holds it now: where a document gives the training cohort's
  depth in millions of fragments, the figure has to be the one the
  artifacts record. It reads sentence by sentence, because the SAUNA
  cohort's own depth (148-307 M fragments per sample) is stated in the
  same paragraph as a comparison with the training cohort's.
  The rest of the five cohort sections was swept while this was found:
  133 of their 134 numbers trace to a committed artifact, and the one
  that did not was this.
  The two manuscripts were swept the same way. Every number in them is
  in a committed artifact, a rounded form of one, or recomputable from
  one -- including the paired t = 54.50 in the preprint's abstract,
  which is stored nowhere and is now recomputed from the artifact's
  per-seed deltas by the check that already held the paired delta
  beside it.

- **Two documents stated the companion repository's numbers as this
  repository's own.** The V3 design's v2.2 baseline table (0.843 fusion
  Sens@99%, 0.970 macro OvR) and the portfolio roadmap's Phase C exit
  criterion (0.9921 cross-channel fusion) are measurements made in the
  public companion repository. This repository's own runs of the same
  measurements give slightly different numbers — 0.8405 and 0.8325 for
  the fusion pairing, 0.9884 for the cross-channel fusion — so a reader
  who looked for 0.843 or 0.9921 here would not find them. Both
  documents now say where the numbers came from, in the section that
  states them.
  A check holds it: the section that states one of the companion's
  figures has to name the companion repository. The documents and the
  figures are named in the check rather than found by value, because
  every one of these numbers coincides with an unrelated value in this
  repository's own artifacts — 0.843 in four of them, 0.992 in
  thirteen, 0.953 in eleven, 0.934 in five, 0.970 in thirteen — so a
  check that asked "does some artifact hold this number?" would find
  all of them and say nothing.

- **A test that checked the network share at collection time could
  silently stop running.** The methylation cohort is reached through a
  symlink to the NAS, and the test that loads the real published cohort
  decided whether to run with a plain directory test on that path, in
  pytest's collection phase. A mount that is present but not answering
  blocks such a test in the kernel for the mount's timeout, and the
  call cannot be interrupted — so the suite's collection could sit
  there, and a share that had dropped off turned the test into a skip
  rather than a run. The same run of the same branch was measured once
  at 809 passed / 33 skipped and once at 810 / 32: the check was
  present or absent according to the share's mood.
  The check now runs in a child process with a deadline, the same
  reasoning `paper/REPRODUCE.sh` uses for its directory check: a path
  that does not answer within five seconds is not there, as far as a
  reader of the result is concerned. A healthy path answers in about
  20 ms.

- **The landing page quoted two cohorts it does not have, and hid two
  measurements.** The multi-cancer row said "236 cancer" — DELFI's
  published cohort size, recorded in the comparison table — beside a
  figure measured on a different cohort entirely: that run is on 281
  cancer samples of a 545-sample cohort. The tissue-of-origin row said
  "336 cancer", which is the six-class run's cohort, beside the
  five-class within-Cristiano figure, which was measured on 247. Both
  rows now state the cohort their figure was measured on and name the
  companion repository the numbers come from, and the page's
  traceability sentence names them among the exceptions.
  The figures were not lost: the runs are in the **public** companion
  repository, where the scripts and the artifacts are committed on its
  `main`, so they cannot be recomputed *here* but can be recomputed
  there — and calling them "an archived experiment whose model is not
  committed" was wrong. The portfolio roadmap said the same about nine
  commits: eight of them are on the companion's `main`, and only one is
  in neither repository. Its multi-cancer entry also named the five
  classes wrongly (colorectal was dropped at 27 samples, and one of the
  five is healthy), and its tissue-of-origin entry did not say how many
  samples the within-Cristiano ablation ran on.
  Two checks now hold the page. A row's sample count and its figure
  have to come from **one** artifact — each number on its own can be
  true of something, which is how two wrong cohorts passed — and the
  published studies' cohort sizes are no longer this repository's to
  quote. The rows measured in the companion repository are pinned to the
  counts and figures read from its public artifacts, so a change to one
  of them has to be re-read there. Three mutations of the page were
  confirmed to fail the checks.

- **Two published documents and one script carried the path of a network
  share.** The cross-platform guides said where the reference files
  "actually are now" and named the share they were moved to; the
  immunotherapy cohort script's usage example named the cohort's path on
  the same share. A path under `/Volumes/` belongs to the machine it was
  mounted on: no reader has that directory, and no person running the
  script has that share. The guides now say what is true for anyone -- the
  files resolve through symlinks, the probe reports them present only
  while the share is mounted, and re-running the download recipe would
  write real files over the symlinks -- and the script's usage example
  takes placeholders.
  The path check now covers this: the published-file scan reads the
  committed tree and rejects a `/Volumes/` path in any markdown, script or
  shell file. The home-relative `~/.hermes/.local/finaleme/` is
  deliberately not caught -- it is the repository's documented default
  cache location and the four FinaleMe tools read it. The path recorded
  in `results/zenodo_immunotherapy_prep.json` is left as it is: it is the
  record of what that run read.

- **The PLOS row of the venue map did not record PLOS's own rules, and
  the row it had mixed two manuscripts.** Three requirements were missing:
  the **Vancouver reference style** and the template's BibTeX style sheet
  (PLOS's LaTeX page), the figure-file naming (`Fig1.tif`, `Fig2.eps`)
  with the **"Figure" → "Fig"** abbreviation, and the rule that figures
  are cited in ascending numeric order on first appearance (PLOS's
  figures page). All three are now quoted from PLOS, with the check date
  refreshed. Recording them made a second problem visible: the row talked
  about "the manuscript" for rules that bind two, and gave the methods
  manuscript's six-figure set to both. Each claim is now attached to the
  manuscript it is about, and the row says what each one still has to do
  -- the methods manuscript cites four of the six figures it indexes, and
  `Fig 1` and `Fig 3` are indexed but never cited, which PLOS's rule does
  not allow.
  The row's claims about the manuscripts are measurable, so the existing
  venue-map check now holds them to the measurements: the reference count
  and its DOI count, the cited-figure list, the indexed files' first and
  last name and their count, that every `\cite{}` in the preprint resolves
  to a `\bibitem` and that none is orphaned, and the size of the two
  `.bib` files. Six mutations of the row were confirmed to fail it.

- **The arXiv account row's quotes were attributed to pages that do not
  carry them.** The row quoted two things from arXiv -- the registration
  form's field list and the password rule -- from the submission overview
  and the metadata page. Both are on a third page, the directions for
  author registration, which the submit page links to; the old
  `/help/register/index.html` now 404s. The row now names the page the
  quotes are on, and every quote itself was re-read against arXiv's live
  pages and is unchanged.

- **The wiki headlined the figure with the leakage, not the one without
  it.** The two wiki pages carried the Jiang 4-mer AUC of 0.985 as their
  key result and noted only that the *nested-CV* figures were not
  committed -- which reads as "the committed one is the rigorous one".
  The committed run is the leaky one: the artifact records its method as
  "Mann-Whitney U per motif → top-50 motifs → Logistic Regression fusion
  → 5-fold stratified CV", so the motif selection is done on all 72
  samples before the split. The protocol that does not leak is the nested
  CV (0.986), and that run's input and output are not in this repository.
  Both pages now say so, next to the figure rather than in a footnote, and
  a check holds it: a block that states the Jiang 0.985 has to say it
  carries feature-selection leakage.

- **The reproduce driver could hang on a stale mount.** The step that
  checks for the cached per-CpG matrices was a plain directory test, and
  a directory test against a mount that is present but not answering
  blocks in the kernel for the mount's timeout -- so a run stopped there
  instead of skipping the channel, which is what it does for every other
  missing input. The check now has a deadline: it runs the test in a
  background process so the blocked call can be given up on, and a path
  that does not answer within ten seconds is treated as absent. The fast
  case is unaffected -- a directory that is there answers in about 300 ms.

- **The results index did not name the stage annotation, and did not
  state the limitation it backs.** `results/README.md` is the index of
  "the artifacts every reported number is read from", and
  `external_cohort_stage_annotation.json` -- the artifact the methods
  manuscript cites for the held-out cohort's stage -- was in neither the
  headline table nor the file index. It is now in the file index, and
  the index's honest-limitations list now says what the artifact
  establishes: the held-out external AUCs are a **late-stage transfer
  result**, because the public records place publication 1's 52 cancer
  samples at Stage IV and publication 9 at metastatic disease, and no
  case in the held-out cohort is placed at Stage I.

- **The v3 design proposal's evidence column pointed at eight files a
  reader cannot open.** The "What didn't work (drop)" table cites the
  artifact behind each finding, and `results/*.json` is git-ignored
  here with none of the eight force-added: six are in the companion
  repository's `results/` and two are in neither. The table now says
  so, and says where the decisions are recorded instead -- the
  8-channel result in `AUDIT_REPORT_2.md`, the optimization rounds in
  the CHANGELOG, and the scripts that produced most of them in the
  companion repository, listed in `USAGE.md` §4.1.

- **The methylation project's plan still said the work had not been
  done.** `METHYLATION_PROJECT.md` was written on 2026-09-10 and its
  §5 "What's already done" table still said the GNN was "smoke-tested
  only" and that its tests were "All synthetic", and it closed with
  "What's missing is **wiring** + **FinaleMe feature extraction** +
  **validation**". All three were done in v2.3.0: the pipeline runs
  end to end on real public fragments and the channel was measured. The
  plan -- its phases, exit criteria and timeline -- is kept as it was
  written; the status table and the closing sentence now say what the
  work found, and the header says which parts are the 2026-09-10 plan.
  The GNN's own test file now also checks that no document still
  describes it as architecture-only. The statements that are still true
  are left alone: the longitudinal CET tracker in `src/longitudinal/`
  *is* still architecture-only on synthetic data, and the mutation
  channel *is* still a synthetic proxy.

- **The Chinese README was a release behind the English one, in content
  and not only in figures.** Its front page was missing the note about
  the five further public plasma cohorts, and its recent-additions
  table had no row for the work after v2.3.0 at all -- so a reader
  working in Chinese saw a repository that looked one release behind,
  with the preprint route still unmentioned. Both are now there, and the
  translation's row no longer labels v2.3.0 as "(HEAD)", which was
  already false.
  The translation guard now checks two more things: the Chinese README
  has to say the preprint route is arXiv when the English one does,
  and **no version row may claim to be HEAD** -- HEAD is a moving
  target, so the label is wrong as soon as anything is committed, and
  the row describes a moment that has passed.

- **Three documents said the FLARE data was already downloaded, and it
  was not.** The motif matrix was fetched once to
  `/tmp/GSE317007_motifs.txt.gz` -- a temporary path outside this
  repository -- and that path has since been cleared, so there is no
  copy here or on the NAS. `data/README.md` still said "Already
  downloaded to ..." and gave a `cp` command to copy it somewhere
  permanent, which would have failed; `NEXT_STEPS.md` said the same in
  its FLARE section, in its dataset table, and in its quick reference.
  The repository already contradicted itself: `docs/CADD_FLARE_VALIDATION.md`
  records the absence correctly. The three now say the file is gone and
  give the fetch command -- GEO's own supplementary file, under its own
  name, which the checked URL serves (12,012 bytes).
  **Nothing stopped a document claiming a file is already there.** A
  statement that something is present now has to name a path, and that
  path has to exist; a claim that names no path is flagged as
  unverifiable. Only the phrases that assert a *completed* presence are
  read, so "once data is on disk" -- a statement about the future -- is
  left alone.

- **The next-steps document's papers section described a condition that
  had already been met.** It was headed "when you have at least one
  real-data result", and there are now several, so the section now says
  so. Its "minimum publishable unit" and its target-journal list were
  also stale: the unit it described is the compiled preprint, and the
  venues it listed were not the ones the venue map chooses. The section
  now points at §0 for what is left to do and at
  `docs/JOURNAL_SUBMISSION.md` for the order, and it names the one
  real-data item the preprint still does not carry -- the Jiang nested
  cross-validation, whose honest number is unmeasured until the lab's
  Table S1 file is on disk.

- **The team document's current-state table had fallen a generation
  behind.** `TEAM.md` §7 was headed "Current state (v2.3.0, 2026-11-16)"
  -- a date before v2.3.0 was even released (2026-11-23) -- and it did
  not mention the five further public plasma cohorts scored after it.
  The section exists precisely because the summary it replaced "had
  fallen a generation behind", and it had started to do the same. The
  table now carries those five cohorts, each with the verdict its
  artifact holds, and the date says what it covers.
  The collaborator ask in §2.1 is the reason this matters: it tells a
  wet-lab group that a low-burden screening cohort "is not what this
  project needs", and the five cohorts are the evidence for that --
  ccRCC transfers with a disclosed depth confound, SAUNA carries a
  graded tumour fraction, PHTS is a screening cohort with no class
  signal, end-motif's class AUC is larger than any study effect, and
  immunotherapy's structure is the collection centre. §7 now says so
  too.

- **The collaborator quickstart pointed at a directory that is not in the
  repository.** Its "Need help" section offered
  `data/synthetic_collaborator_cohort/` as "the exact layout you can
  copy" -- and `data/` is git-ignored, so a collaborator who clones the
  repository finds nothing there. The full spec said the reference
  cohort "ships" at that path, which is the same false claim in a
  different sentence. The quickstart now opens with the step that
  generates it (`python scripts/_synthetic_collaborator_cohort.py`,
  which writes 31 samples in exactly the layout it asks for), and the
  spec says the cohort is generated rather than shipped.

- **Two of those documents understated the reference cohort's size.** It
  has 31 samples -- 20 cancer, 10 healthy, and the one cell-line sample
  the adapter is meant to drop -- and the user guide and the quickstart
  both said 30. The adapter test now counts what the generator writes
  and requires the documents to state that number.

- **Nothing stopped a document from claiming a git-ignored artefact
  ships with the repository.** The check reads each tracked document for
  a "ships" claim about a path the ignore rules exclude, and fails the
  build when it finds one -- the wording a reader acts on.

- **A benchmark row on the landing page carried the wrong cohort size.**
  The row for the cross-channel fusion said 545 samples -- the
  Cristiano-only cohort -- against a figure of 0.9921 that was measured
  on 627. The sibling repository's own documents are unambiguous about
  it ("Cohort: 627 samples", "Pooled AUC: frag-only = 0.9780,
  frag+fusion = 0.9921"), and the artifact behind the figure records
  `n_total: 627` in the commit the roadmap cites. The row now says 627,
  and it says where the figure comes from: it is the companion
  `cfdna-fragmentomics-pipeline` repository's, not an artifact in this
  one.

- **The landing page's traceability claim was false for a second
  figure.** It said "Every number on this page is in a committed JSON
  artifact", and named the five cohort artifacts. The tissue-of-origin
  figures were already declared as an archived run next to themselves;
  the cross-channel fusion figure was not, and it is in the companion
  repository. The claim now names both exceptions.

- **Nothing checked the landing page's figures against the artifacts.**
  Every figure on the page is now compared with the values the committed
  artifacts hold, at the precision the page wrote it, and a figure with
  no artifact has to be declared next to itself -- as an archived run or
  as coming from the companion repository. The sample count in every
  benchmark row is checked too, against the cohort sizes the artifacts
  record: only the keys that count samples are read, because 545 is also
  the tumour depth of a CADD match, and a check that counted every
  integer in every artifact would have accepted it. The figure check
  compares values and not meanings, so it cannot tell two different
  measurements that round to the same figure -- it is a net for figures
  that have no artifact at all, and the sample counts it can check
  exactly.

- **The methods manuscript cited an artifact that was not in the
  repository.** It gave `results/external_cohort_stage_annotation.json`
  as the source of the held-out cohort's stage annotation -- the
  evidence for the statement that no case in that cohort is Stage I,
  which is what makes the external AUCs a late-stage transfer result.
  The file was never committed: `results/*.json` is gitignored and that
  one was not force-added, so a reviewer who follows the citation finds
  nothing, on the manuscript whose whole argument is that its evidence
  can be checked. It is committed now, with its sources, quotes, URLs
  and retrieval dates, so the stage claim can be read rather than
  taken on trust.

- **The model card cited an artifact that never existed in this
  repository.** `MODEL.md` gave six `results/*.json` artifacts as the
  sources of its figures -- all committed -- and a seventh,
  `results/foundation_real_smoke.json`, which was never committed at
  all. It now says where the numbers come from (the script, as it
  stood at the audited commit), that the run writes that file, and
  that it is not committed.

- **Nothing checked that a cited artifact can be opened.** The check
  covers the manuscripts and the model card -- the surfaces that make
  the reproducibility claim. A `results/...` path there must be a
  tracked file, or the document must say in words that the run writes
  it and that it is not committed. Elsewhere a `results/...` path is
  often the output a command writes, and a reproduce guide that lists
  the files a run produces is describing what to expect rather than
  what is already there, so those are out of scope.

- **The release guide read as though the release had not happened yet.**
  `ZENODO_SETUP.md` opened with "Current release to tag: `v2.3.0`" and
  gave the tagging commands under a heading called "What needs to happen
  (one-time, ~5 minutes)" -- but v2.3.0 was tagged, released and archived
  on 2026-11-23, as 10.5281/zenodo.24453044. Following the file as it
  stood would have failed on "tag already exists", and the "one-time"
  heading hid that steps 2 to 5 are repeated with the version bumped at
  every release. The guide now says which release it is, marks step 1
  as done, marks the rest as per-release, and shows the recipe with the
  version to change rather than a version to type.

- **Nothing checked that a release is one version across every surface.**
  The version travels further than the DOI does -- the citation
  metadata, the changelog's newest heading, the release guide, the
  README's citation block, the landing page's badge, and the name of
  the release artefact itself -- and a release cut could leave the
  changelog naming one version, the README another and the uploaded PDF
  a third, with each file internally consistent and no check anywhere.
  The release guard now requires all of them to say the same version and
  requires the artefact named after that version to exist. The tag is
  deliberately not consulted: CI's checkout fetches a single commit
  without the tags, so a check that ran `git tag` would pass there for
  the wrong reason.

- **The methods manuscript's length was hand-counted, and the hand count
  was wrong in both of its forms.** `paper/METHODS_PAPER_STATUS.md` gave
  the whole file as 9,780 words and the prose as ~7,800; the file
  actually reads **9,870** words (what `wc -w` reads) and its prose is
  **8,389** (the same count with the fenced code blocks and the table
  rows removed -- what a reviewer reads). A hand count of a document
  that grows is a number that is wrong the moment the document is
  edited, and this one was deciding whether the manuscript fits.
  `scripts/count_methods_paper_words.py` now measures it by one rule
  every time, prints both counts, and `--check` fails the build if the
  status document stops agreeing with them. The count follows `wc -w`'s
  own rule, so the number the document prints is the number the command
  it tells the reader to run produces.

- **Three documents pointed at a section that does not exist.** A link to
  a file that exists is only half the promise: the reference usually
  names a SECTION of it, and a section that was renumbered -- or that
  never existed -- sends the reader to the wrong place with nothing to
  signal that the citation was already stale. `USAGE.md` pointed twice
  at a subsection of `RESULTS.md` that RESULTS.md does not have: its
  decision-curve and PPV material is the file's Section 4. And
  `ULTRA_EARLY_READINESS.md` pointed at a subsection of
  `PRODUCTION_ROADMAP.md` that has no subsections at all -- the material
  it meant is the roadmap's Section 6, item 3. The internal-link check
  now reads the section number as well as the file, and both heading
  styles the tree uses ("## 6. ..." and "## Section 4: ...").

- **A published document carried a path only one person could follow.**
  `docs/PUBLICATION_READINESS.md` named the labels and features
  directories of the sibling repository as
  `/Users/hermes/cfdna-fragmentomics-pipeline/...` -- an absolute path
  under one person's home directory, in a document the repository
  publishes. A reader who downloads the repository has no such
  directory and no way to guess where it was. The document now gives
  the paths relative to the sibling repository and says what they are,
  and the survey script that writes it writes the same thing, so
  regenerating the file does not restore the machine-specific form.
  The check that keeps it that way lives in the existing arXiv-bundle
  path test, which now also scans the repository's published markdown
  for home-directory paths; the dated audit reports, the dated
  reproduce report, the reference-file install note, the CHANGELOG and
  the dated external code review are exempt, each for a recorded
  reason -- the code review's subject IS the hardcoded paths it found.

- **The cross-platform guide said the FinaleMe reference files were
  missing, and they have not been missing since the download
  succeeded.** `docs/CROSS_PLATFORM_FINALEME.md` quoted the readiness
  probe's checklist as it stood on 2026-09-27, when the UCSC and Zenodo
  fetches had failed and the 1.4 GB reference set was genuinely absent
  -- and it never moved. The probe now reports all five reference files
  present, so the guide was contradicting the tool it documents. It
  also said that installing them would move the verdict to
  `data_source: both`, which is no longer the whole story: the
  methylation channel has since been measured on public data, and the
  measurement is a negative one **about the data rather than about the
  model**. The deposited GSE124600 plasma matrix is a normalised
  call-count matrix (0.911 of its cells are exactly 0, meaning "not
  called methylated", not "0% methylated"), so the per-locus summaries
  run the wrong way (AUC 0.3661, permutation p = 1.0) and the only class
  signal is the **coverage** of the matrix rather than its methylation
  (AUC 0.7688); the called-CpG count does not rise with stage either
  (Spearman rho = 0.0961). The cross-platform AUC is therefore still
  not printed, but for a measured reason rather than an absent file.
  The readiness document now says where the reference files actually
  live (the NAS, reached through symlinks), and the probe test extends
  to check the guide against the probe's own verdict and against the
  artifact's numbers, so the copy cannot drift again.

- **The screening cohort's superlative was not exact.** Two documents
  called the Cleveland Clinic PHTS cohort "the first stage-graded
  fragment cohort" -- but the ccRCC cohort was scored earlier and
  carries a pT stage too (all six of its cancer samples are stage III).
  What makes the PHTS cohort the one that can answer a Stage I question
  is that its stage labels **span a gradient** (0: 5, 1: 22, 2: 10, 3: 2)
  and the ccRCC cohort's do not. The two documents, and the candidate
  paragraph that repeats the claim, now say exactly that.

- **The landing page's traceability claim was false.** It said "Every
  number on this page is in a committed JSON artifact", and the
  tissue-of-origin figures were not: the macro AUC 0.9533, the
  within-Cristiano 0.9338, Top-1 79.4% and Top-2 90.7% come from an
  archived experiment (commit `91a95b0`) that is **not in this
  repository's history**, and the deconvolution model that produced them
  is not committed either -- so they can be read but not recomputed here.
  They are real results, and they are now marked as an archived run in
  both the landing page and the portfolio roadmap, which is what the
  wiki already does for the Jiang figures. The page's claim is now true,
  and a guard keeps the exception next to the figures: if the page states
  one of them without saying where it comes from, the check fails.
  The roadmap needed the same note for a wider reason: nine of the ten
  commit hashes in its "what we have shipped" section belong to archived
  branches and are not in this repository's history at all, so a reader
  who followed them found nothing. The section now says so, and points at
  `results/` for the figures the committed code regenerates.

- **The README's front page did not mention the five public plasma
  cohorts.** The status block named the held-out FinaleDB publications
  and stopped there, and the "recent additions" table's newest row was
  still `v2.3.0` with a stale "(HEAD)" marker -- so the repository's
  largest body of new evidence (a ccRCC cohort whose ranking transfers, a
  colorectal cohort with a graded tumour fraction, a screening cohort
  whose null is about the data rather than the model, an end-motif cohort
  where the study structure dominates the class effect, and a
  treatment-response cohort whose structure is the collection centre) was
  absent from the page a reader lands on first, and the table did not
  show that anything had happened since the release. Both are fixed.

- **The venue map did not say that four candidates were ready.** The
  prepared work -- the three candidate paragraphs, the PLOS abstract, the
  JOSS length cut and the CANCER-SEEK port -- existed as branches and as
  a private working sheet, and the document that tracks "what is still
  missing" did not mention any of it. It now has a section that says what
  each candidate holds and what it still waits for, and it marks the one
  with a deadline attached: the paragraphs are decided *before* the
  upload, because a changed manuscript means a changed PDF and a changed
  source bundle.
  The ORCID account is on the same list, and the visibility document now
  says what the record actually holds: read from the public API on
  2026-11-27, it carries one open-ended University of Michigan
  employment (no start date and no end date), no educations, no works and
  no researcher-URLs -- so the GitHub link is not there either, which is
  one more click in the account.

- **The number of cohorts was not checked anywhere.** The landing page
  said "Four more external cohorts" and described four after the
  immunotherapy cohort had been scored, while the repository has
  **five** -- and nothing caught it, because the cohort-limits guard
  looked at the cohorts a document *mentioned*, and a count is not a
  cohort. The pin now covers the count: every document that states how
  many cohorts there are must say five, with the changelog and the dated
  audit reports exempt because they record what was said when. The check
  was verified by putting "Four" back on the page: it fails, and it
  names the file and the phrase.
- **The JOSS paper, cut to the length JOSS asks for.** Its prose was
  2,334 words against JOSS's 750-1,750 guidance -- a request rather than
  a rejection, but one that costs a revision round on a review that
  takes 1-3 months. The cut brings the prose to **1,742 words**, inside
  the range, without removing substance: the Features intro and its
  validation-controls bullet repeated what Software design and the
  Quality section already said, the research-impact statement repeated
  Code availability, and the rest was sentence tightening. Every section
  JOSS requires, every number the registry pins to `paper.md`, and the AI
  disclosure's content survived it unchanged. The venue map states the
  figure the script measures, and the JOSS-format guard now checks both
  that the row matches the paper and that the paper is within the limit,
  so it cannot quietly grow back over the line.

- **The JOSS paper's length was hand-counted, and the hand-count was
  wrong.** The venue map said the paper is **2,509 words** and **759
  over** JOSS's 1,750-word guidance; its prose measures **2,334 words**
  and is **584 over** (2,562 words with the reference list, which JOSS's
  own format builds separately from the .bib file), on exactly the same
  text -- the paper has not changed since the figures were recorded, so
  this was never a drift but a bad count. The per-section weights were
  hand-counted as well, and each was off by a few words.
  `scripts/count_joss_paper_words.py` now measures it by one rule (the
  front matter and the markdown markup excluded, everything a reader sees
  in a section counted) and prints the per-section numbers, because that
  is where a cut has to be decided. The venue map's row is held to the
  measurement by the JOSS-format guard in
  `test/test_author_affiliation_is_consistent.py`, so the figure cannot
  drift from the paper again. The check was verified by putting the old
  number back: it fails, and it says which number the paper measures.

- **The public landing page counted four external cohorts, and the guard
  did not reach it.** The site described the ccRCC, SAUNA, PHTS and
  immunotherapy cohorts and called them "Four more external cohorts",
  while the repository has **five**: the end-motif cohort (223 samples,
  Zenodo 10.5281/zenodo.17253504) was missing from the page entirely,
  even though the reviewer note already said five and listed it. Two
  gaps in one place:
  - the page's ccRCC row quoted AUC 0.9444 without the cohort's stage
    limit -- all six patients are pT3a, two with distant metastasis, so
    the ranking transfers and the absolute threshold does not;
  - the cohort-limits guard scanned only `*.md`, so the landing page --
    the document a reader lands on first -- was the one place a
    cohort's number could travel without its limits. Nothing on the
    public page was guarded by that rule at all.
  The page now carries all five cohorts with their limits, names the
  artifact behind every cohort row it quotes (and links the per-cohort
  write-ups), and the guard scans the HTML as well as the markdown. The
  check was verified by removing the stage limit from the page: it
  fails, and it names the file and the missing limit.

- **The methods manuscript's abstract length was measured wrong, and nothing
  re-measured it.** Three documents -- this one, the venue map and the
  methods manuscript's status note -- said the abstract is **414 words**,
  and the number was wrong when it was written: the abstract measures
  **494 words** (the gap to PLOS's 300-word cap is **194 words**, not 114),
  and it has not changed since. The figure had been counted by hand, so
  nothing could notice it being wrong; the row it sits in is the one that
  says the manuscript "would come back for revision", which makes a wrong
  number there worse than a wrong number anywhere else.
  `scripts/count_manuscript_abstract.py` now measures it by one rule --
  the `## Abstract` section of `paper/METHODS_PAPER.md`, the source the
  LaTeX is generated from, counted as the text a reader sees -- and
  `--check` fails if any of the three documents states a different number,
  or states none. The count guard in
  `test/test_paper_numbers_match_artifacts.py` runs it, so the number is
  measured rather than remembered from now on.

- **The venue map's summary contradicted its own detail: it still presented
  bioRxiv as the route, after the same document had recorded that bioRxiv
  rejected this manuscript.** `docs/JOURNAL_SUBMISSION.md` §1's sequence
  diagram, §1's prose ("bioRxiv assigns the DOI and the priority"), §2's
  venue table ("Fits this work? yes — priority + DOI"), §2's
  Recommendation ("Submit the preprint to bioRxiv now") and §3's own
  heading ("bioRxiv — ready except for the upload") all still sent the
  author to the server that had already refused the paper — while the rows
  below recorded the rejection in bioRxiv's own words: *"your manuscript is
  inappropriate for bioRxiv because bioRxiv requires authors to add an
  institutional affiliation"* (2026-11-25). The live route is arXiv, whose
  registration asks for no institutional affiliation and offers "Independent"
  by name. §1 and §2 now name arXiv, §3 leads with the arXiv readiness
  table and keeps the bioRxiv one as the record of the closed attempt, and
  §4 was rewritten: the Zenodo DOI is already minted
  (10.5281/zenodo.24453044) and the open item is the archive's creator
  metadata, which still carries the affiliation as it stood at that tag.
  Two things the route change costs are stated rather than glossed:
  bioRxiv's direct transfer to a partner journal is gone (arXiv's
  submission workflow ends at "Submit Article"), and the preprint's DOI is
  a **DataCite** DOI, not a Crossref one. The same sweep reached
  `NEXT_STEPS.md` (§0, the "TODAY" action list), `docs/PATH_TO_IMPACT.md`,
  `docs/PORTFOLIO_ROADMAP.md`, `ZENODO_SETUP.md` and
  `docs/SCHOLAR_VISIBILITY.md`, all of which still named bioRxiv as the
  server to submit to. A guard now holds it: the preprint-document test
  checks that no document in the route set instructs a submission to
  bioRxiv, that each of them names arXiv, and that the venue map's
  sequence and recommendation name it too — the same drift the character
  count had already been caught in, caught in the same place.

- **Two claims about Zenodo and about arXiv's abstract limit were wrong.**
  The repository said the published v2.3.0 archive was immutable, so a
  changed declaration could only reach it as a new release with a new
  DOI: Zenodo's own help says the opposite — "You can edit the metadata
  (title, creators, etc) of a published record at any time… This does not
  affect your DOI" — so the stale creator affiliation is a two-minute
  edit and a new tag is an option, not a requirement. And the local
  submission sheet said arXiv's 1,920-character limit would force the
  manuscript's own abstract to be abridged: the limit is on the metadata
  field, and the manuscript keeps its abstract unchanged.

- **The venue table had JOSS's length rule wrong, and the JOSS paper is
  over it.** The table recorded "~2,500 words", which was neither
  JOSS's current guidance nor its older one: the current author
  documentation (https://joss.readthedocs.io/en/latest/paper.html,
  checked 2026-11-26) says "The paper should be between 750-1750
  words. Authors submitting papers significantly longer than 1750 words
  may be asked to reduce the length of their paper." `paper.md` measures
  **2,509 words** — front matter, tables and markup excluded — which is
  **759 over** the upper bound. The table now carries the real rule, and
  the JOSS readiness section carries a row with the measurement and
  where the weight sits (Features 399, Software design 351, Summary
  340, Research impact statement 265, State of the field 236,
  References 235), because a request to shorten is a revision round on
  a 1–3 month review. Which 759 words go is the author's.

- **The venue table did not record PLOS's abstract limit, and the methods
  manuscript's abstract is over it.** PLOS Computational Biology's own
  submission guidelines (checked 2026-11-26) say two different things
  that the repository's table had merged into one: "Manuscripts can be
  any length. There are no restrictions on word count, number of
  figures, or amount of supporting information" — so the table's "no
  limit" for the manuscript was right — but "The Abstract should be
  succinct; **it must not exceed 300 words**". The methods manuscript's
  abstract measures **494 words**, so on that ground alone it would come
  back for revision. The table now carries the abstract rule as its own
  row, the methods manuscript's status note records the gap with the
  other two PLOS requirements (their template, and the figure legends
  as paragraphs with the figures uploaded separately), and the
  abridgement is queued with the PLOS variant rather than done
  silently: which words to cut is the author's.

- **The methods manuscript still described a world in which only two
  kinds of cohort had ever been scored.** Its limitation (3) said "No
  real plasma in downstream validation", its limitation (5) said what
  was missing was "a cohort with early-stage labels", and its §4.2
  bullet on real plasma fragmentomics enumerated the downstream
  validation cohorts as "either synthetic-plasma ... or Open-Data
  FinaleDB". All three predate the five public plasma cohorts this
  repository has since measured with the same protocol and a confound
  control each (ccRCC, SAUNA, PHTS, the end-motif cohort and the
  treatment-response cohort), and the Stage I question limitation (5)
  called missing has in fact been asked of the stage-labelled public
  plasma cohorts, both answers negative (the PHTS fragments, where
  nothing separates the cancer arm and not even a model fitted inside
  the cohort separates it -- 0.4506 and 0.5465 -- and the GSE124600
  methylation matrices, where the called-CpG count does not rise with
  stage, rho 0.0961, p 0.26). The claims are now the measured ones,
  and they point at `docs/PUBLIC_DATA_SOURCES.md` §6.1-§6.5 for the
  cohorts themselves.

- **The methods manuscript's abstract quoted the suite's size from three
  releases ago.** It said 998 regression tests where the suite has 1040
  -- the number §2.5 states correctly, two paragraphs further on. The
  count guard did not see it, because the pattern it looks for reads a
  digit and the word "tests" next to each other, and "998 regression
  tests" has a word in between. The abstract now states the same number
  as the other thirteen documents.

- **The DOI scanner did not read LaTeX.** A DOI inside a LaTeX
  `\href{https://doi.org/10.1038/nrc.2017.7}{10.1038/nrc.2017.7}` was read as one long
  identifier running through the "}{", and the identifier it reported
  resolved to nothing -- so a registered DOI reported as unregistered.
  The braces are now characters a DOI may not contain, which is the
  same reason the full-width brackets were excluded before them.

- **A generated document is now protected by its source rather than by a
  second copy of its source's list.** The methods manuscript's LaTeX is
  generated from its markdown, and the generator's check compares the
  two texts word for word, so the LaTeX cannot drift from the markdown
  the figure guards already name. `scripts/benchmark_numbers.py` knows
  the copy and its source, and names the copy wherever the source is
  named -- one line, instead of a second protection list that would have
  to be edited together with the first for ever.

- **A public cohort whose endpoint is a treatment response does not
  reproduce its own published claim on the deposited data, and the
  control says why.** Zenodo 10.5281/zenodo.15738112 is the only
  public cfDNA deposit the survey found whose readout is clinical in
  the treatment-response sense: 185 longitudinal plasma samples from 68
  head-and-neck patients who received pembrolizumab, across six
  academic centres (Bandaru et al., medRxiv
  10.64898/2026.03.24.26348354; JCI 10.1172/JCI196284).
  **The labels are not in the deposit** -- the Zenodo record carries no
  description and no notes, and the archive holds fragment files only.
  They are in the study's own analysis repository
  (`github.com/epifluidlab/headneck`, `Supplementary_Tables/ST1`), and
  the derived 185-row table is committed at
  `data/external_cohort/immunotherapy_sample_metadata.tsv`; the label
  is checked against the study's own response grade before anything is
  scored.
  What the numbers say: the study's own unsupervised statistic finds
  **0 of 5,527** bins differential between responders and non-responders
  at FDR < 0.1 -- before or after the study's own batch correction --
  where the paper reports 1,080. The classifier reaches **AUC 0.3373**
  [0.2585, 0.4161] on the rMDS bins, 0.4162 with the study's
  correction applied, and 0.4539 on the 256 motifs. **And the control
  is what decides how that reads**: the same features separate two
  collection centres that *share* a response label at up to **AUC
  0.9813**, the response separation inside a single centre is nothing
  (0.06 to 0.40), the centres' responder fractions run from 0.35 to
  0.79, and the depth does not do the separating either (depth alone
  0.4530; with the depth regressed out, 0.3356).
  So the cohort's structure is the collection centre, and the response
  is not separable inside one. That is a statement about the cohort and
  the deposit rather than about the biology -- and it is worth having
  precisely because it is the first public cohort in this repository
  whose endpoint is a treatment response and the first one where the
  published claim itself does not come out.
  `scripts/prepare_zenodo_immunotherapy_cohort.py`,
  `scripts/external_cohort_zenodo_immunotherapy.py`,
  `results/external_cohort_zenodo_immunotherapy.json`,
  `docs/PUBLIC_DATA_SOURCES.md` §6.5.

- **The repository's evidence that bioRxiv's affiliation rule "is not
  enforced in practice" was measuring the wrong thing.** The rule was read
  off a statistic -- 115 of 5,480 January-2026 preprints are
  single-authored -- and taken to show that a submission without an
  institutional affiliation would get through. It does not: a
  single-authored preprint can perfectly well carry an institutional
  affiliation (one PhD student is a single author), so the statistic never
  measured affiliation-less submissions at all. A submission without one
  was rejected on 2026-11-25 with exactly that reason -- *"bioRxiv
  requires authors to add an institutional affiliation ... an organization
  that can provide oversight of research activities"* (manuscript ID
  BIORXIV/2026/725086; nothing was posted, no DOI was minted, and the
  record does not appear in bioRxiv's API). The row that recorded the weak
  evidence now records the rejection instead, and the local submission
  checklist states the consequence: the affiliation is mandatory for the
  bioRxiv path, so the open question is no longer *whether* to declare one
  but *which* organisation, and only if the one declared is true. The
  arXiv fallback, which asks for no institutional affiliation, is no
  longer a formality.

- **The rejected submission was also the wrong manuscript.** Its title was
  the v2.0-era "DeepCatch: Performance-Weighted Multi-Modal Fusion with
  Cumulative Evidence Tracking for Pan-Cancer Detection from Cell-Free
  DNA", not the current title, so the next attempt has to upload the
  committed `paper/biorxiv_submission_v2.3.0.pdf` and use the current
  title in the form. `docs/JOURNAL_SUBMISSION.md` now says so next to
  the file it names.

- **The arXiv fallback was documented as if arXiv had no rules of its
  own.** arXiv is the only venue that asks for no institutional
  affiliation, so after the bioRxiv rejection it is the route that does
  not depend on the affiliation being settled -- but it has three
  requirements that would have stopped the submission, and none of them
  was written down. Its metadata rules say "abstracts longer than 1920
  characters will not be accepted" and the manuscript's abstract is
  2,940, which bioRxiv accepts and arXiv will not; the submission guide
  says "Authors are expected to self-submit" and that a third-party
  submission "without prior authorization will be removed", so on arXiv
  the author presses "Submit Article"; and the same guide warns that a
  new submitter "may be required to find endorsements", which is a real
  risk for a first submission. The authors-field policy adds the sharpest
  one: a claimed affiliation "should be current in the conventional
  sense" and misrepresentation is "possible grounds for immediate and
  permanent suspension" -- so choosing arXiv defers the affiliation
  question rather than removing it. `docs/JOURNAL_SUBMISSION.md` gains
  an arXiv section that states each requirement in arXiv's own words,
  and `docs/SCHOLAR_VISIBILITY.md` section 3.2 records that an arXiv
  preprint's DOI is deposited to **DataCite** (the `10.48550` prefix), not
  Crossref, so the registry to pick when the work is added to the ORCID
  record depends on which server posted it. The DOI checker learned the
  same thing: it sent every identifier to Crossref except a Zenodo one,
  so a real arXiv DOI -- which arXiv deposits to DataCite -- would have
  been reported as unregistered the first time one entered the tree.
  `docs/SCHOLAR_VISIBILITY.md` §3.2 also records the cheaper route for
  the works list: ORCID's **Add DOI** fills the record in from the
  registry, needs no trusted-party grant, and if the ORCID iD is given
  at submission the publisher passes it on and the work arrives by
  itself.

- **The JOSS paper was in the format JOSS stopped accepting.** JOSS
  changed its submission format in late 2025, and its own review bot now
  checks the paper file for a *State of the field*, a *Software design*, a
  *Research impact statement* and an *AI usage disclosure* section: a
  paper in the old format is rejected in pre-review, and this
  repository's guard was still listing the old eight-section format. The
  manuscript now carries all twelve sections. The four new ones are
  written from the repository's own facts -- the open-data landscape and
  what is still missing from it, the design principle that a number
  cannot exist without an artifact behind it, the impact stated honestly
  (developer-led use, the companion-pipeline integration, public
  artifacts with DOIs on both ends, and no documented external use yet),
  and the AI disclosure with the three elements JOSS's policy asks for.
  The guard requires the twelve headings, and it now checks that the
  disclosure is a real disclosure: it must name a model provider and
  confirm the human review, because JOSS treats an incomplete disclosure
  as a research-integrity matter rather than a formatting one. Both
  failure modes are negative-tested.

- **The JOSS pre-review gates were never written down.** JOSS screens a
  submission against four gates before review -- public development
  history of more than six months, demonstrated research impact,
  open-source practices for a single-author project, and iterative
  development over time -- and a paper that fails any one of them is
  desk-rejected with a note saying what is missing.
  `docs/JOURNAL_SUBMISSION.md` now records each gate with the evidence
  for this repository: the repository was created on 2026-04-28, so the
  six-month threshold was cleared on 2026-10-28, and the commit history
  spans six months of 2026; the impact gate is marked partly met and
  names the preprint as the thing that moves it, because a preprint
  server is explicitly not a previous publication and the bioRxiv
  preprint can therefore be posted before, during or after the JOSS
  review; the open-source-practices gate needed a stated support and
  governance expectation, which `CONTRIBUTING.md` now has. The scope
  rule that the paper must not focus on new research results is
  addressed by a sentence in the Summary that says what the measurements
  are and where the findings themselves are discussed.

- **The bioRxiv upload was blocked on an account, not on the ORCID.** The
  ORCID authorization *did* succeed -- the callback returned to
  `submit.biorxiv.org/?orcidcode=0003&orcidid=0009-0008-9113-769X` -- and
  the page then refused the author: *"No account is associated with
  orcid, please login and associate orcid via the edit personal
  information page."* The ORCID side can succeed while the bioRxiv side
  still refuses, because the iD has to be associated with an existing
  bioRxiv account from that account's Personal Info area. The working
  order is email -> "Check for Account" -> create or sign in ->
  associate the iD -> submit, and the registration form's first field is
  the one thing only the author can type. `docs/JOURNAL_SUBMISSION.md`
  and `docs/SCHOLAR_VISIBILITY.md` section 3.1 now carry that sequence,
  so the next attempt starts from the email field instead of from the
  ORCID button.

- **The affiliation decision was documented twice, and the two documents
  lettered the same two options in OPPOSITE order.**
  `docs/JOURNAL_SUBMISSION.md` called "(a)" the stale ORCID entry and
  "(b)" the current one; §7 of the local submission checklist called
  "(a)" the current employment and "(b)" the stale one. A reader who had
  read one and then consulted the other would have applied the wrong
  ending -- and the wrong ending is the difference between declaring an
  institution and not declaring it. Both now use the same letters, each
  option names the exact string it ends with ("University of Michigan,
  Ann Arbor, Michigan, USA" or "Independent Researcher"), and neither is
  presented as a default: which of the two is true is the author's fact,
  not the repository's. The evidence behind the decision was re-checked
  against the ORCID public API on 2026-11-24 -- one open-ended
  University of Michigan employment, no start date, no end date, and zero
  works -- unchanged since 2026-11-17.

- **Two of the surfaces that declare the affiliation were not guarded.**
  `test/test_author_affiliation_is_consistent.py` compared the manuscript,
  `CITATION.cff`, the generated abstract, the JOSS paper, the model card
  and the submission sheet's two form rows -- but `paper/METHODS_PAPER.md`
  and `paper/PAPER.md` declare the affiliation in prose on their author's
  footnote line and were not compared at all. The affiliation decision
  moves them, so a partial edit could have left one of them naming a
  different institution than the paper it accompanies. The guard now
  requires the declared string to appear in both author blocks (the prose
  is searched rather than parsed: a manuscript that names another
  employer, or a truncated one, does not contain it), and both cases are
  negative-tested. `docs/SCHOLAR_VISIBILITY.md` §4 now lists every
  surface that declares the affiliation and every surface that describes
  the author's situation, marking the ones the guard compares, so the
  change is a checklist rather than a search.

- **The GEO survey was too broad, and it had missed the category the
  goal asked about.** `docs/PUBLIC_DATA_SOURCES.md` §4 listed four
  accessions and concluded that GEO hosts "bigWig coverage tracks or
  5hmC/ATAC peaks, not per-sample fragment files". Re-run over **99
  cfDNA-related GEO series** (2026-11-24), that is true for fragments
  and false for methylation: GEO hosts per-sample **methylation
  matrices**, and for plasma cfDNA cohorts it hosts them **with
  per-sample stage labels**. GSE124600 (blood-based colorectal cancer
  detection) carries 142 cancer and 132 control plasma samples (274 in
  total) with `crc grade: Stage_I`, `Stage_II`, `Stage_III` and
  `Stage_IV` on the cancer plasma, plus per-sample
  methylation matrices -- the first public cohort carrying the stage
  labels the readiness document says the open-data cohort lacks. It is
  a *methylation* cohort, so it cannot be scored with this repository's
  fragmentomics model; it would need a methylation feature extractor
  and its own model. GEO still holds no fragment-length matrix for a
  cfDNA cancer cohort (the one recent fragment study deposits coverage
  tracks and uses serum), which is why the held-out cohort comes from
  FinaleDB, whose fragment files are served directly.

- **The GEO survey's cohort size was wrong, and the matrices turned out to
  be complete.** The entry above gave the wrong number of control plasma
  samples for GSE124600. The series record says plasma from 147 CRC
  patients and 134 controls, of which 5 patients and 2 controls failed
  quality control, so the deposited cohort is **142 cancer + 132 control =
  274 plasma samples**; the survey had also left `Stage_IV` (5 samples) out
  of the stage set it listed. Downloading the three deposited files and
  counting their columns shows **205,250 CpG
  loci** in every matrix and **274 plasma sample columns** in total -- 268
  in `sumP_..._dup1.5_...` and 6 in `sumP_..._nodup1.5_...` -- which
  covers every plasma sample in the series, plus 66 tissue columns (33
  colorectal cancer tissue + 33 adjacent mucosa). The measurements, the
  file hashes and the provenance are in
  `results/geo_gse124600_cohort.json`, and
  `test/test_geo_gse124600_cohort_is_consistent.py` keeps the documents and
  the artifact from drifting apart again.
  *(The earlier note that the 1.9 MB supplementary file was a truncated
  download was wrong too: macOS `zcat` cannot read a `.gz` file and fails
  with `can't stat`, which looks exactly like a truncated transfer.
  `gzip -dc` reads the file, and its byte count matches the FTP
  `Content-Length` exactly.)*

- **The submission sheet's form values and the Scholar document described
  an affiliation the paper does not carry.** The bioRxiv and arXiv sheets
  told the author to paste "Yu Ching Lam (Independent Researcher, Hong
  Kong)" into the Author field while the uploaded manuscript declares
  `Independent Researcher` -- so the record and the PDF it describes would
  have carried two different affiliations for the same author. And
  `docs/SCHOLAR_VISIBILITY.md` §4 said the repository says
  "Independent Researcher" "in the manuscripts and in `CITATION.cff`, and
  the Zenodo record archived that same string", which was wrong about the
  citation metadata and about the Zenodo record: both carry the longer
  qualified string. That document's whole purpose is to make every
  surface an index reads say the same affiliation, so describing the
  strings wrongly was the worst kind of error for it to contain. The
  form values now carry the manuscript's string, §4 now lists what each
  surface declares -- including the docs bylines' locality, which is
  contact information rather than a declared affiliation -- and the
  locality stays where it belongs.

- **The count guard had a blind spot, and a stale count was sitting in
  it.** `RESULTS.md` states the standalone test directory's size twice:
  in the Section 8 status row, and in the paragraph under it ("`pytest
  test/` collects **N** (the standalone test files)"). The guard checked
  the row, so the sentence below it stayed at 790 while the row above it
  said 796 -- a reader who took the number from the paragraph got a
  count nine tests behind the one in the table above. The guard now
  checks both places, and the sentence says 799 with the date it was
  measured.

- **The docs site stopped deploying because the Pages action looked for
  the artifact before the artifact list had caught up.** The deploy step
  finds the artifact by NAME through the artifact list API, and that
  list can lag a second or two behind the upload's own success
  message: on 2026-11-23 the upload finalised the artifact and printed
  its ID, and the lookup ran 19 ms later and reported "Found 0
  artifact(s)" for an artifact that existed in the same run. The
  workflow now waits for the artifact to become visible before it
  deploys it, and the deploys are serialised so that two pushes cannot
  deploy at once.

- **Two manuscripts carried no ORCID, and the author identity was only
  checked in three of the six places it appears.** Google Scholar
  matches a paper to a profile by the NAME string, the affiliation and
  the email -- it does not read an ORCID to find an author -- and it
  follows the ORCID to link the work to the profile afterwards. So a
  name that differs by a hyphen or an initial splits the author's works
  across two profiles, invisibly. `paper/PAPER.md` and
  `paper/METHODS_PAPER.md` carried no ORCID at all, and the guard only
  compared three author blocks. Both manuscripts now carry the ORCID,
  and the guard compares the name string and the ORCID across all six
  surfaces an index reads (the LaTeX manuscript, the JOSS paper, both
  markdown manuscripts, `CITATION.cff` and `AUTHORS`).

- **`docs/SCHOLAR_VISIBILITY.md`: what the three indexes need, and
  what only the author can do.** It records the measured state of each
  source (the ORCID name matches every surface, its works list is
  empty, the Zenodo record is complete with the ORCID, the preprint
  does not exist yet) and the ordered steps: post the preprint, add the
  two DOIs to the ORCID record with Search & Link against DataCite,
  and claim exactly one Scholar profile with the same affiliation the
  preprint carries.

- **Three documents described the submission PDF with a figure count the
  PDF does not have.** The PDF embeds three figures -- the panel-LLR
  performance figure, the pooled ROC and the sensitivity-at-specificity
  panel -- and the venue map said "2 figures embedded"; the paper
  README hedged with "2 figures - 3 embedded images"; the next-steps
  note said "2 figures". A count in prose about a binary artefact is
  exactly what drifts: nothing regenerates it. `docs/JOURNAL_SUBMISSION.md`,
  `paper/README.md` and `NEXT_STEPS.md` now state 8 pages and 3 figures,
  and `test/test_submission_description_matches_the_pdf.py` reads the
  page count from the committed PDF and the figure count from the
  manuscript's own `\includegraphics` calls, so a prose count that
  stops matching the artefact fails the build.

- **The external AUCs were quoted without saying what stage the held-out
  cohort was at.** 0.9444, 0.708 and the pooled 0.7385 are the
  project's headline generalisation number, and nothing in the
  repository said what stage those samples were at -- so a reader could
  take them for an early-detection result. FinaleDB's sample record
  carries no stage field, so the stage was read from the records that
  describe each publication: **publication 1's GEO extract protocol
  states that all 52 of its cancer samples come from individuals with a
  clinical diagnosis of Stage IV cancer**, and **publication 9 is a
  metastatic cohort** by its paper's own title ("high concordance with
  metastatic tumors"). Publication 7's per-sample annotation lives in
  its supplementary tables, which PMC serves behind a proof-of-work and
  reCAPTCHA gate; that row is recorded as unresolved rather than
  guessed, and a collaborator with journal access can finish it. The
  consequence is stated wherever the numbers are read -- the
  external-validation document, the preprint (results and
  limitations), the methods paper (§3.2.2 and a new limitation), the
  readiness document and the public-data survey: the external AUCs
  measure **late-stage discrimination** and carry no statement about
  Stage I detection. The characterisation lives in
  `results/external_cohort_stage_annotation.json`, with the record it
  came from, the sentence it says and the date it was read, and
  `test/test_external_cohort_stage_is_stated_where_it_matters.py`
  keeps the documents and the artifact from drifting apart.

- **The model card pointed at a commit 134 commits behind the release.**
  `MODEL.md` said "DeepCatch v2.3.0 (commit `7f9613b` on `main`)", and
  `7f9613b` is the 2026-11-16 paper commit -- the release is the tag
  `v2.3.0` at `170a46a`. A commit hash in a version pointer is a
  promise that cannot be kept: `main` moves, the hash stays, and a
  reader who checks it out gets a tree whose numbers are not the
  numbers the card states. The version is named by its release tag
  (and its DOI) now, which cannot drift, and a new guard fails if a
  current-facing document points at a version with a commit hash. The
  changelog and the dated audit reports are exempt: naming the old
  commit is the point of those files.

- **The DOI check reported the release's own DOI as unregistered.**
  `scripts/check_dois.py` trims the trailing punctuation of a captured
  DOI but not markdown emphasis, so a DOI written in bold
  (**10.5281/zenodo.24453044**) was read as an identifier ending in
  asterisks -- one that resolves to nothing -- and the check that exists
  to catch dead links failed on the DOI the release had just minted.
  The trimming drops the emphasis markers now, the extraction is a
  function of its own so that it can be tested, and seven forms are
  pinned: bare, bold, bold with a full stop, italic, a trailing full
  stop, a markdown link and a LaTeX `\url{}`.

### Changed

- **The manuscript states its licence on the first page.** arXiv removes a
  copyright notice from the metadata field -- "Copyright notices should not
  be included in the separate metadata and will be removed" -- so a notice
  that belongs to the work belongs on the first page of the text.
  `paper/paper.tex` now carries "© 2026 Yu Ching Lam. This work is
  licensed under CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/)"
  in the title block, the submission PDF is rebuilt (still 9 pages, three
  figures) and the arXiv bundle still compiles standalone to the same nine
  pages. The line states the paper's own licence, so it has to agree with
  the licence chosen on the arXiv form: it is prepared on
  `feat/arxiv-cc-by-notice` and stays off `main` until the author picks
  the licence it names. The submission PDF's guard now requires the notice
  and requires it before the abstract, because "on the first page" is the
  part that matters.

- **The changelog now separates a release's notes from the work that came
  after it.** `## [2.3.0]` had grown entries that were written after the
  tag -- the release's own archiving and its DOI among them -- so the
  section described a release that contained work it never contained, and
  the next release's notes would have had to be cut out of a section that
  also described the previous one. The work since the tag now lives under
  `## [Unreleased]`, and `## [2.3.0]` holds what the v2.3.0 tag holds:
  the same entries, and nothing else. The heading reads `[Unreleased]`
  rather than `[2.4.0]` because
  `test/test_release_doi_is_consistent.py` reads the changelog's first
  numeric heading and requires it to equal the version `CITATION.cff`
  declares, and the version after 2.3.0 is not decided yet.

---
## [2.3.0] — 2026-11-23

The release that turns the internal benchmark into an externally validated
one, and replaces the neural fusion layer with an estimator that fits the
cohort size.

### Added
- **The methylation GNN can run on real public data.**
  `src/methylation_gnn/` was architecture-only: the graph builder filled
  the node set with randomly generated regions when none were loaded, and
  the data module filled the beta matrix with random values, so the
  "methylation" the GNN consumed had no relationship to any real sample.
  `src/methylation_gnn/real_data.py` reads the same FinaleMe decoded
  output the channel was measured on and returns the structure the graph
  builder expects, with the **real CpG coordinates** as the graph's nodes.
  On the published cohort it loads the 31 real samples over the same
  1,550 most widely covered loci the channel used, applying the same
  selection rule and recording which rule it used. Region-level
  annotations the FinaleMe output does not carry (GC content, CpG
  density) are left absent rather than filled with random numbers, and a
  run pointed at real loci can no longer fall back to synthetic regions.
  `src/methylation_gnn/real_data.py`,
  `test/test_methylation_gnn_real_data.py`.
- **External validation on held-out public cohorts.** FinaleDB publications 1
  (Snyder 2016), 7 (Sun 2019) and 9 (Adalsteinsson 2017) are fetched from the
  public API + S3 — no IRB, no data-use agreement — and scored by a model
  trained only on publications 6 + 8. External AUC **0.9444** [0.8731, 1.0]
  on publication 7 (WGS, n=31); **0.708** [0.5148, 0.9012] on publication 1
  (WGS, n=52); **0.7385** [0.6281, 0.8488] pooled over the publications
  carrying both classes. `scripts/fetch_external_cohort.py`,
  `scripts/external_validation_finaledb.py`.
- **Leave-one-study-out transfer measurement.** Train on one publication, test
  on the other: 0.6805 (Jiang → Cristiano) and 0.9361 (Cristiano → Jiang)
  against in-domain 0.9789 / 0.969, with a within-study leave-one-cancer-type
  control showing that an unseen cancer type transfers at 0.857–1.000.
  `scripts/cross_study_loso.py`.
- **Regularized late fusion and Bayesian model averaging** for the Stage-1
  multi-modal layer: 0.9825 ± 0.0094 and 0.9650 ± 0.0089 on the honest
  paired TCGA-LUAD protocol, against the neural encoder's 0.554 and an LR
  baseline re-computed in-run at 0.9042.
  `src/foundation/regularized_fusion.py`,
  `scripts/fusion_regularized_smoke.py`.
- **Self-contained FinaleDB feature extraction** — the 5-channel DELFI + FSD
  profile, bit-identical to the sibling pipeline's extractor, accepting both
  FinaleDB fragment schemas. `src/fragmentomics/finale_features.py`.
- **The methylation path runs on real public data**: fragment file → BAM →
  per-CpG matrix → WGBS prior → HMM decode → `src/methylation_gnn`.
  `scripts/finaleme_bam_from_frag.py`, `scripts/finaleme_decoder_input.py`,
  `scripts/methylation_real_smoke.py`, `docs/METHYLATION_PIPELINE.md`.
- **A methylation-channel diagnosis that reports a null.** The channel was
  measured on 31 real samples (FinaleDB publication 7; 18 colorectal cancer,
  13 liver-transplant controls) and it separates the arms with leave-one-out
  AUC **0.9444** — exactly the AUC of the covered-CpG count alone and of the
  observations-per-CpG count alone. At the 103,863 loci where both arms have
  coverage, each tested on the samples that cover it, the median
  cancer-minus-control difference in decoded β is exactly **0.0** (permutation
  p = 1.0), and only 0.035% of the
  decoder's calls carry a value strictly between 0 and 1. The cause is in the
  libraries: they are size-selected at ~300 bp (0.000% of fragments longer)
  and deliver 1.09 observations per CpG, so the digestion signature FinaleMe
  reads is absent. `scripts/methylation_channel_diagnosis.py`,
  `scripts/methylation_library_check.py`,
  `scripts/methylation_cohort_channel.py` (depth instrumentation),
  `docs/METHYLATION_PIPELINE.md` §5.
- **A reproduction driver that checks itself.** `paper/REPRODUCE.sh` now
  regenerates *every* artifact the manuscript quotes — the two cross-study
  sweeps, the shuffled-label null, the LOSO transfer, the external
  validation, the fusion ablation, the methylation channel and the figures —
  not just the two cross-study sweeps it covered before. It then compares
  the regenerated numbers against the committed ones, number by number
  (`scripts/reproduce_check.py`), so a run that succeeds but writes a
  different number fails instead of passing quietly. `--quick` runs the
  same pipeline with fewer seeds into a scratch directory and leaves the
  repository untouched. The data paths are environment-overridable
  (`DEEPCATCH_FEATURES_DIR`, `DEEPCATCH_LABELS`, `DEEPCATCH_EXTERNAL_DIR`,
  `DEEPCATCH_METHYLATION_DIR`). `paper/REPRODUCE.sh`,
  `scripts/reproduce_check.py`, `paper/REPRODUCE.md`.
  The driver's pytest gate now runs on macOS's bash 3.2 as well (expanding
  an empty array under `set -u` raised "unbound variable" there), and the
  `--timeout` flag is only passed when the `pytest-timeout` plugin is
  actually installed — it was never declared as a dependency, so on a
  clean checkout pytest rejected the unknown argument and the gate
  failed.
### Added
- **The files a software-engineering journal asks for.** The JOSS
  checklist wants a contribution guide, an author list and a code of
  conduct; none of the three was in the repository. `CONTRIBUTING.md`
  leads with the rule that is unusual here — every number must be
  traceable to a committed artifact, and the artifact must be the one
  the code actually produced — and then gives the setup, the two CI
  test commands, the dataset-intake procedure and the release policy.
  `AUTHORS` records the lead author with the ORCID iD already public
  in `CITATION.cff`; `CODE_OF_CONDUCT.md` is plain-language and scoped
  to the contribution (be accurate, keep patient data out, do not
  present a simulation result as a clinical one). None of the three
  adds a personal contact detail to the repository.
### Fixed
- **The list of documents a quoted figure must appear in was a dict
  literal, and a repeated key silently dropped half of it.** The guard
  reads `EXTRA_DOCS` to learn which documents quote which figure, and
  seven keys in it were written twice -- the second time for a document
  added later. A Python dict keeps the LAST value for a repeated key,
  so the earlier list was gone: **31 document/figure protections were
  lost**, including the documents the superseded-figure guard is scoped
  to, so a superseded number could have come back into them unnoticed.
  The entries are now PAIRS merged by union, so a repeated key adds to
  the protection instead of replacing it, and
  `test/test_every_figure_copy_is_protected.py` fails on any dict
  literal with a duplicate key anywhere in the repository -- the
  duplicate is silently lossy and nothing about it looks like a
  mistake when reading the source.
- **The guard checked that named documents quote a figure, never that
  unnamed ones do.** A document that quotes a figure but was never
  named is a copy that can drift silently: the artifact is regenerated,
  the named documents are updated, and this one keeps the old number.
  That gap is now mechanical: the same test walks every tracked
  document, and a document that quotes a pinned figure must be named
  for it or carry an excuse that says what its number is instead. The
  excuses are checked in both directions -- one that stops being needed,
  stops quoting the figure, or loses its reason fails.
- **Three documents were named for a figure they do not quote.**
  `USAGE.md`, `docs/ALPHAGENOME_PROXY_RESULTS.md` and
  `docs/CADD_PER_SUBGROUP_LLR.md` were named for the ovarian
  per-cancer AUC because they contain the digits `0.989` -- in a stale
  fusion rendering, an AlphaGenome proxy AUC and a subgroup AUC
  respectively. The name was satisfied by the wrong number, which hid
  the first of them: `USAGE.md` carried **0.989** for the cross-repo
  fusion, the older run's value, while the artifact holds 0.9884.
  `USAGE.md` and `METHYLATION_PROJECT.md` now quote the artifact's
  value, and the two documents that quote something else are excused
  instead of named.
- **A document quoted the companion repository's figures without naming
  the commit it read them from.** `METHYLATION_PROJECT.md` states the
  companion pipeline's cross-study AUC (0.974-0.978) as a range; every
  other document that quotes the companion now names its commit, and a
  range is a copy that goes wrong the moment the other repository's
  numbers move. It names `eb1529e` now.
- **The guards read the suite's size with a three-digit pattern, and the
  suite passed a thousand tests.** `(\d{3})` matches "998" and not
  "1002", so the moment the count crossed four digits the README badge
  looked as if it stated no count at all -- the count guard failed with
  "the README no longer states the suite's test count", and the arXiv
  bundle and submission-PDF checks were matching counts that were no
  longer there. The patterns read three or four digits now, in the four
  places that read a count. The suite is **1002 tests** (816 core + 186
  deep-learning), and every document that states it has been updated
  together -- the counts are moved by an anchored replacement, never by
  a raw find-and-replace, which is how a research figure was corrupted
  once already.
- **The documented command for rebuilding the held-out cohort selected
  nothing.** `scripts/fetch_external_cohort.py` caps how many samples each
  publication contributes, and its quota defaulted to empty while
  `--max-per-publication` defaulted to 0 -- so the command the
  reproduction driver tells a reader to run selected no samples and
  stopped with "nothing selected". The `--help` example
  (`9=240,7=31,1=12`) was worse: it ran, and it selected a cohort that
  is not the published one (publication 1 contributed 12 samples where
  the committed cohort has 52). The default is now the quota that
  reproduces the committed cohort, and a guard compares it with the
  per-publication counts in the published artifact -- offline, so it needs
  neither the API nor the S3 bucket.
- **The FinaleDB API is up, and the repository said it was down.**
  `docs/PRETRAINING.md`, `paper/REPRODUCE.md` and `paper/REPRODUCE.sh`
  all stated that the API had been degraded since 2026-09-21. The
  repository's own probe (`scripts/_verify_publication_readiness.py`)
  reports the verdict `ok` as of 2026-11-22 -- every endpoint answers
  200 and `/seqrun` enumerates 2,579 runs -- and a real fetch downloaded
  and extracted samples from the public S3 bucket. The S3 probe reports
  `partial`: the fragment objects it checks are reachable, some other
  keys answer 403. The claims are corrected, with the date they were
  measured.
- **Three documents quoted the headline figures without being pinned to
  them.** `paper/METHODS_PAPER_STATUS.md` restates the methods paper's
  §3.2 rows, `wiki/Jiang-4mer-Validation.md` quotes the Jiang
  publication's per-publication AUC, and `docs/V3_DESIGN.md` quotes the
  panel LLR anchor -- and none of the three was named in the list of
  documents a quoted number must appear in. A regenerated artifact could
  have moved them without anything noticing. They are named now, each pin
  read in its document first: a document that merely ROUNDS to the same
  number (a range's endpoint, or a threshold written as a target) is
  not named, because the quote test matches at three decimals and such a
  document would pass the check without ever quoting the figure.
- **The submission PDF was never checked for the things a preprint
  server rejects.** There is a guard for whether the PDF is the
  manuscript (the figures, the numbers); there was none for whether the
  file is one a server can process. `test/test_submission_pdf_is_submittable.py`
  now requires every font in the PDF to be embedded -- an unembedded one
  is substituted when the PDF is rendered, so the paper comes out in the
  wrong typeface -- the PDF not to be encrypted (bioRxiv's submission
  help lists locked or encrypted PDFs among the formats it does not
  support), its text to be extractable (a scanned page cannot be
  proof-read or indexed), and its size to be inside arXiv's 10 MB limit.
  The PDF this repository builds is 8 pages, 265 KB, with all sixteen
  fonts embedded.
- **The arXiv source bundle was never checked against arXiv's own rules.**
  arXiv does not compile a submission with the author's toolchain: it
  unpacks the archive and compiles it with its own TeX Live, with no
  shell escape and no external programs. A bundle that works locally can
  still come back as "no output produced", and the author learns it from
  an error screen rather than from a check. The bundle this repository
  builds is deliberately plain -- `article`, `hyperref`, `geometry`,
  `amsmath`, `booktabs`, `graphicx`, and the bibliography written inline
  -- and `test/test_arxiv_bundle_is_submittable.py` now keeps it that
  way: no package arXiv cannot run, no shell escape, no absolute path,
  every figure it names a member of the bundle, no build leftovers, no
  file above arXiv's 10 MB limit, and a compiled `.bbl` whenever the
  manuscript reads its references from a bibliography file.
- **A broken arXiv bundle would have been uploaded as if it were fine.**
  The paper workflow verified the bundle with `continue-on-error: true`,
  so the job stayed green and the broken archive was uploaded anyway --
  the one outcome the step's own comment said it was there to prevent.
  The step now fails the job (the submission PDF is uploaded before it,
  so the PDF artefact is unaffected), and the paper job runs the bundle
  guards, which it did not: the bundle exists only in that job, so the
  checks had no job to run in.
- **The three demo scripts were one directory short of the repository
  root.** Each derives the root from its own location -- `docs/demo/terminal`
  is three levels down, so the path needs three `..` -- and each used two.
  `docs/demo/terminal/../..` is `docs/`, so the install demo installed the
  package inside `docs/`, ran the venv's python against `docs/test/...`, and
  printed its success anyway: the install failure was swallowed by `|| true`.
  A script that cannot find the repository root is now a guard failure, and
  the check is mechanical -- it runs the same `cd` the script runs and
  compares the result with the root.
- **The install demo's entry-point step found nothing, every time.** It
  filtered the console scripts by their *value*
  (`src.fragmentomics.train_tumor_naive:main`) while the name is what
  carries `deepcatch`, so the step printed "CLI entry points (0)" on every
  run while the three scripts `pyproject.toml` declares went unmentioned. A
  guard now runs the demo's own filter against the declared entry points and
  fails if it does not find them.
- **A CPU-only install could not collect the suite at all.** `torch` is an
  optional dependency -- the `api` extra provides it -- and four modules
  needed it at import time: `src/foundation/test_integration.py` imported
  it outright, and `src/tissue_deconv/model.py` and
  `src/priming/response_predictor.py` set the name to `None` and then
  subclassed `nn.Module`, so they raised `AttributeError` at import. A
  collection error is not a skip: pytest interrupted the whole run, so a
  reader who installed the runtime and ran the documented test command got
  no test results at all, not even the CPU ones. The modules now skip
  (`pytest.importorskip`) or raise a clear ImportError that the packages'
  `__init__` catches, so the packages import without torch and the CPU
  tests still run. A guard collects the suite with `import torch` blocked
  and fails if anything errors.
- **The JOSS paper told a reviewer to install the runtime and then run
  the suite.** `paper.md` -- the file a JOSS reviewer reads -- said "install
  with `pip install -e .`" and, a few lines later, "the suite is 978
  tests". The base install has no pytest, so the reviewer who follows the
  instruction and runs the suite gets "No module named pytest", on the
  very claim the paper makes about reproducibility. The paragraph now
  names the dev extra for the test suite and the api extra for the
  deep-learning modules, and lists the dependencies the runtime install
  actually brings (it also said "the CPU fragmentomics path needs only
  NumPy, SciPy, scikit-learn, pandas and statsmodels": `statsmodels` is
  in no dependency set at all, and `matplotlib`, `seaborn`, `requests` and
  `tqdm` are). A document that quotes the suite's size must now also say
  how to get a test runner.
- **The repository's stub torch made every "is torch installed?" probe
  lie.** `src/multimodal_fusion/advanced_fusion.py` installs a placeholder
  torch in `sys.modules` when the real one is missing, so that the CPU
  fusion path can import -- but from then on `import torch` succeeded for
  the whole process, in every module. A probe that only asked "is torch
  importable?" therefore believed torch was installed, and the deep
  learning tests ran against a placeholder instead of skipping. The stub
  now carries a marker, the probes honour it, and the stub also provides
  `torch.utils.data` (without it, `from torch.utils.data import ...` failed
  with "No module named 'torch.utils'; 'torch' is not a package"). A CPU
  install now runs the gate as 685 passed + 54 skipped + 2 deselected, and
  the README states that outcome next to the one with torch.
- **The stub torch leaked into the session and broke the real torch's own
  imports.** The stub installs `torch`, `torch.nn`, `torch.nn.functional`
  and `torch.nn.utils` into `sys.modules` when torch is missing.
  `test/test_biomedical_review_fixes.py` simulates a torch-free
  environment by putting a fake torch there and restoring the real one
  afterwards -- but it restored only three of the keys, so the stub's
  `torch.nn.utils` survived the test. When the stub was extended with
  `torch.utils` (so that `from torch.utils.data import ...` can work in
  a CPU-only install), the leak grew into a crash: the real torch's
  `torch.save` does `from torch.utils.serialization import config`, and
  with the stub's `torch.utils` in `sys.modules` -- which is not a
  package -- that raised "No module named 'torch.utils'; 'torch' is not
  a package", and two checkpoint tests failed in the reproduction
  driver's gate. The stub now lists every key it installs, the test
  restores all of them, and the deep-learning CI job runs the
  reproduction driver's gate set in one session: the DL job ran the
  foundation module on its own and the core job ran those tests on their
  own, so the interaction was covered by nothing.
- **Every quickstart installed the package without a test runner, then ran
  the test suite.** `pytest` is a development dependency: `pyproject.toml`
  puts it in the `dev` extra, not in the runtime `dependencies`. The
  README's install block, the Chinese README, `CONTRIBUTING.md`,
  `docs/USER_GUIDE.md`, `docs/REPRODUCE.md`, `USAGE.md`, the docs site's
  quickstart and the install demo script all installed the base
  distribution and then ran `pytest`, which fails on a clean virtualenv
  with `No module named pytest` before a single test runs. The demo was
  worse twice over: it installed with the ambient `pip` rather than the
  venv's own, and then ran the venv's python. `paper/REPRODUCE.sh` and
  `scripts/reproduce_all.sh` now check that pytest is importable and say
  what to install.
  `test/test_documented_install_provides_what_it_runs.py` requires that a
  documented pytest run is preceded by an install that provides pytest
  (or by a check that says how to get it), that `pytest` really is a
  development dependency, that a document's "installed automatically by
  `pip install -e .`" list is the runtime dependency list, that a
  documented command's claimed outcome is what the command selects, and
  that the two READMEs state the same test numbers. Red-green verified:
  six of its tests fail against the documents as they were.
- **The wiki promised packages the base install does not bring.**
  `wiki/Getting-Started.md` listed `torch` and `statsmodels` under "Core
  Python dependencies (installed automatically by `pip install -e .`)".
  Neither is a runtime dependency -- `torch` is in the `api` extra and
  `statsmodels` is in no extra at all -- while the list omitted
  `requests` and `tqdm`, which are. The list is the runtime list now, and
  the optional packages are listed separately with the extra that provides
  each. The READMEs made the same claim as "Minimum dependencies" and
  told the reader to install by hand the packages the runtime install
  already brings, including `statsmodels` -- which is optional (the GC
  correction falls back to a quadratic regression without it, and the
  published cross-study numbers use the committed GC artifact rather than
  a smoothing computed at run time). A list that claims to be what the
  install provides can now only name packages that the install provides.
- **Three test counts in the READMEs had drifted.** The English README
  claimed "15 passed" for the publication-readiness suite, which collects
  16, and "702 passed, 19 skipped, 13 deselected" for the fast-path gate,
  which adds up to 734 while the gate collects 768. The Chinese README
  had drifted further: its badge said 919 where the English one said
  953, its table said the gate collects 734 where the English one said
  768, and its tree said 46 test files where the English one said 57. The
  count guard compared the documents with each other, so it could not see
  a drift inside one of them -- and the Chinese README was not in its
  list at all. It is now, and a documented command's claimed outcome is
  compared with what the command actually selects.
- **The methods paper's per-cancer sensitivity columns were not pinned to
  the artifact that holds them.** Section 3.3 quotes each cancer's
  sens@95/98/99 from `results/per_cancer_sens_at_spec.json`, and the
  artifact carries all three for all five cancers -- but no guard required
  the rows to quote it. A blanket search-and-replace of the suite's test
  count rewrote OV's sens@95 from 0.964 to 0.967 in the table and in the
  paragraph under it, and every guard stayed green. The five rows are
  pinned now, and the paragraph's number is checked at the place it sits
  (the paragraph is one long line, so a per-line presence check cannot
  tell which of its numbers was meant). The rows' AUC column and
  bootstrap CI are still outside the guard: they come from the paper's
  5-seed run, and the committed artifact holds a single-seed AUC and its
  own bootstrap draw, so pinning them there would fail on numbers that
  are not wrong.
- **Five modules documented their maths in docstrings Python mangled.**
  The LaTeX was written in ordinary strings, so `\frac` was read as a form
  feed followed by "rac", and `\mid`, `\sum` and `\epsilon` produced
  invalid-escape warnings on every import; Python has said for years that
  such sequences "will not work in the future". The docstrings are raw
  strings now, so the rendered text is the LaTeX that was written.
  `test/test_no_invalid_escape_sequences.py` compiles every tracked module
  and fails on an invalid escape sequence, so the mangling cannot come
  back. It was found by installing the repository from a fresh clone --
  the first time the warnings were visible, because the working copy had
  been importing them long before.
- **The top-level runner's own artifact was four months stale.**
  `results/final_cross_validated_results.json` was written on 2026-04-30 by
  a quick-mode run of the script as it stood then, so running the
  documented command today produced a different set of numbers from the
  artifact the repository carries. The artifact is now the one the current
  code produces (a full-mode run, 5 seeds), and its own metadata says so.
  Nothing quoted it -- the paper's figures come from the cross-study
  artifacts that `paper/REPRODUCE.sh` regenerates -- but a reader who ran
  `bash RUN_ALL.sh` and compared the output with the committed file had no
  way to tell which was which.
- **The guide's runtime claim was stale and named a flag that does not
  exist.** It said the full pipeline takes "~20-30 minutes" on a MacBook
  Pro and that "the `--demo` mode runs in under 2 minutes" -- `--demo` is
  not a flag the runner accepts (it now errors on an unknown flag), and
  the measured full run takes 7.7 minutes on an Apple M4, with the
  reduced-scale run at 3.2 minutes. The sentence now gives the measured
  number, the machine and the date.
- **Three DOIs in the repository resolved to nothing.** A DOI that does not
  resolve is a dead link in a document a reader follows, and two of them
  looked exactly like working DOIs: the Mathios 2021 lung-cancer
  fragmentome paper had two digits transposed (`...-21394-w` for
  `...-24994-w`), the JOSS manuscript still quoted the PNAS paper whose
  identifier is unregistered (the other manuscripts describe the Cancer
  Discovery paper, whose identifier resolves), and the Finaletoolkit
  preprint's identifier could not be located. The JOSS manuscript also gave
  the Newman 2014 paper another paper's pages.
  `scripts/check_dois.py` now extracts every DOI from the tracked tree and
  asks the registry that issued it -- Crossref for the journal literature,
  DataCite for the Zenodo records, because a Zenodo DOI is not in Crossref
  -- and `test/test_dois_in_the_tree_are_registered.py` runs it, skipping
  when a registry is unreachable rather than failing. All 42 identifiers in
  the tree resolve.
- **The LaTeX manuscript gave a paper the wrong pages.** Its inline
  bibliography gave the Jiang 2020 end-motif paper the pages "692-681" --
  reversed, and not the published range; the methods manuscript's
  bibliography file had the correct "664-673". Two manuscripts, two
  versions of the same paper. Checked against the DOI registry, the other
  eleven entries agree with the registry. The citation guard now compares
  the two bibliographies for every work they share, so a page range (or a
  volume, or an article number) cannot drift apart again.
- **The methods manuscript cited numbered references and listed none.** The
  numbers it used were also inconsistent with each other: FinaleMe was
  `[8]` in one sentence and `[11]` in four others, and the held-out
  publications were `[18]`, `[19]`, `[20]` against a bibliography file
  that ordered them differently. A reader of a candidate PLOS or
  Bioinformatics manuscript saw numbers pointing at nothing.
  `paper/METHODS_PAPER.md` now carries a reference section, numbered by
  first appearance, and every citation points at the right work (the
  Galleri row also said "Klein 2021" for a paper by Liu and colleagues).
  The works the manuscript cited but the bibliography file did not carry
  were added to it.
- **Three DOIs in the bibliography resolved to nothing.** Checked against
  the DOI registry: the Heitzer review's identifier was unassigned (now
  `10.1038/s41576-018-0071-5`), the Jiang 2020 entry named the PNAS paper
  with an identifier that does not resolve (the manuscript describes the
  Cancer Discovery paper -- the 222-patient cohort -- whose identifier
  does), and the Finaletoolkit preprint's identifier could not be located
  at all (its DOI is now dropped rather than kept as a link to nothing).
  `test/test_manuscript_citations_resolve.py` checks that every numbered
  citation resolves to a listed reference, that every listed reference is
  cited, that the LaTeX manuscript's `\\cite{}` keys resolve against its
  own inline bibliography, and that the compiled PDF carries no `[?]`
  marker. `paper/README.md` no longer claims the orphan
  `references_final.bib` is the manuscript's bibliography, and the upload
  checklist no longer tells the author to upload it.
- **A release could cite its DOI in one place and not in another.**
  `ZENODO_SETUP.md` says the minted DOI goes into four places: the
  citation metadata, the model card's BibTeX entry, the manuscript's
  data and code availability section and the methods manuscript's
  availability section. Four files, one hand -- and nothing checked that
  they agreed. A half-done release is worse than no release: a reader
  who follows the citation metadata and a reader who follows the
  manuscript get different answers, and one of them is a link to
  nothing.
  `test/test_release_doi_is_consistent.py` now requires a declared DOI
  to appear in all four, forbids a placeholder DOI in any of them (the
  repository once carried
  `10.5281/zenodo.to-be-assigned-on-first-release`), and flags a DOI
  that appears in an availability statement but in neither the citation
  metadata nor the two public archives this repository cites. Red-green
  verified for all three cases -- and the red-green check is what caught
  a bug in the guard itself: its DOI pattern had a stray bracket, so it
  never matched anything. A guard that cannot fire is worse than no
  guard, because it looks like a check.
- **The quickstart notebook did not run.** The README's second demo is a
  recording of `notebooks/deepcatch_quickstart.ipynb`, and its histogram
  cell wrote to a relative path -- `figures/fsi_hist.png` -- while no
  directory of that name exists in the repository, so the cell failed
  with a FileNotFoundError wherever the notebook was run from. The
  committed outputs came from a machine where the directory happened to
  exist, so nothing could see it: the notebook is not a test file, and no
  test ran it. The cell now writes to a scratch directory (never into the
  repository), and `test/test_quickstart_notebook_runs.py` executes every
  computing cell of the notebook with the working directory the notebook
  assumes, so the demo cannot rot again unnoticed. Red-green verified:
  with the old path restored, the test fails on cell 5 with exactly the
  FileNotFoundError a reader would have seen.
- **The guide's table of API response fields was checked against nothing.**
  The user guide tells a reader what `POST /predict` returns --
  `classical.mds_simpson`, `neural.probability`, `explanation.top_motifs`
  and the three accepted method names -- and the API's schema declares them
  by hand, so renaming a field in `api/schemas.py` changed the API
  without changing the sentence that describes it.
  `test/test_api_contract_matches_the_guide.py` now reads the field list
  out of the guide itself (so it cannot drift into a second copy) and
  requires every component to be a declared field of the schema, and every
  method the guide shows to be a member of `PredictionMethod`. The field
  lookup matches the *declaration*, not the name anywhere in the file: the
  schema's docstrings carry JSON examples with the same names, and a
  looser search passed even after the field had been renamed -- which the
  red-green check caught.
- **The collaborator intake template was outside every guard.** The issue
  template a potential collaborator opens names the files they are asked to
  look at (`src/fragmentomics/finale_features.py`,
  `scripts/external_validation_finaledb.py`,
  `scripts/cross_study_loso.py`), and it was the one user-facing document
  no guard read. It is now in the documented-commands guard's scope.
- **The LaTeX manuscript carried no ORCID, while the checklist said it did.**
  `docs/JOURNAL_SUBMISSION.md` lists the ORCID as present in the manuscript
  and in `CITATION.cff`; the LaTeX author block had neither, so a reviewer
  reading the paper and the citation metadata saw two different author
  records. The author block now carries the same ORCID the repository
  already publishes, and `test/test_author_affiliation_is_consistent.py`
  keeps the three author blocks -- the LaTeX manuscript, the JOSS paper and
  `CITATION.cff` -- from drifting apart: the JOSS manuscript keeps the
  sections JOSS asks for, the three declare the same affiliation (an
  employer named in one has to be named in all three), and the ORCID is the
  same in each. It does not decide whether an institutional affiliation is
  correct -- that is the author's fact, and `docs/JOURNAL_SUBMISSION.md`
  keeps the question open -- it only makes sure the three statements agree
  whichever way it is settled. Red-green verified: a removed JOSS section,
  an employer in one author block and a missing ORCID each fail the test
  that should catch them.
- **Two paper builds at once are not two independent jobs.** The TeX Live
  install in the paper workflow holds the apt lock, so a second build waits
  behind the first for tens of minutes -- one run sat in "Install LaTeX"
  for 45 minutes while the next one finished that step in two seconds,
  because by then the packages were installed. The workflow now runs one
  paper build per branch and the newer commit's build cancels the
  superseded one: the PDF that matters is the one built from the commit
  that is still the head.
- **The public docs site's quickstart could not be run.** The site (GitHub
  Pages — the first thing a reader sees) promised "256 tests, all pass" for
  a suite that collects 934, and its second command was
  `python scripts/real_tcga_validation.py --report`: the script is at the
  repository root, not under `scripts/`, and it has no `--report` flag. Both
  are fixed, and two guards now cover the site: the test-count guard reads
  it as one of the documents that state the suite's size, and the
  documented-commands guard reads its `<pre>` blocks as commands a reader
  runs. Red-green verified: with the old text restored, one guard names
  the missing script and the other names the disagreement between the
  site's 256 and the suite's 934.
- **The public docs site still advertised 256 tests.** The quickstart's
  comment was corrected, but the header's statistic — the number a reader
  sees first, on the site GitHub Pages serves — was still the one from
  several generations ago. It is corrected now, and the test-count guard
  reads the site's markup (the number and the word "tests" are separate
  elements, so a stale number could hide behind its own markup). The link
  guard now covers the site as well: a link there that names a file of
  this repository, whether written relatively or as an absolute
  `github.com/rollroyces/deepcatch/blob/main/...` URL, has to resolve.
  Both are red-green verified — with the old text restored, the guards
  name the site's 256 and the dead link.
- **The citation file still declared a DOI that does not exist.**
  `CITATION.cff` had been cleaned of its placeholder `doi:` key — a DOI that
  resolved to nothing, which rendered in GitHub's "Cite this repository" box
  as a link to a record that does not exist — but the same defect survived
  in another form: an `identifiers:` entry with `type: doi` whose value was
  the string "to be assigned (preprint)". Not a DOI, but sitting in a
  machine-readable field that says `type: doi`, so a citation tool would
  record it as one. The entry is removed, the reason is written into the
  file, and `test/test_citation_metadata_is_real.py` now requires every DOI
  the file declares to look like one: a `doi:` key or an `identifiers:`
  entry of type `doi` must carry a DOI-shaped value, while declaring no
  identifier at all is the honest state until a release carries one.
- **Seven of the model card's links led nowhere.** `MODEL.md` names the
  documents it points at — `docs/PRETRAINING.md`, `docs/PRETRAIN_BUG.md`,
  `docs/CROSS_STUDY_BENCHMARK.md`, `docs/FUSION_ISOTONIC.md`,
  `docs/SENS_AT_SPEC_ABLATION.md`, `docs/SPARSE_AWARE_ABLATION.md`,
  `docs/HARMONIZATION.md` — but the link *targets* were the bare file names,
  which resolve to the repository root, where those files do not live. Every
  one of them was written correctly in the link text and incorrectly in the
  target, which is why the source read fine. The model card is what a
  reviewer opens before the paper, and in a repository whose argument is
  that the evidence can be checked, its links are the argument. `wiki/Home.md`
  had the same defect in the other direction: a licence badge pointing at
  `LICENSE`, which is the repository's file, not a wiki page. Both are fixed,
  and `test/test_internal_doc_links_resolve.py` now checks every relative
  link in every tracked markdown file — resolving a wiki page the way the
  wiki resolves it, and skipping a link that is an example inside a code
  block.
- **The Docker instruction replaced the published artifacts.** The README
  mounted the repository's own `results/` directory into the container,
  whose entry point runs the validation suite and writes its output there:
  following the instruction overwrote the artifacts the repository cites.
  The mount now points at a directory of the reader's own, and a guard
  checks that no documented command bind-mounts a tracked directory of this
  repository. Adding the two guards moved the suite from 926 to 930 tests,
  so the documents that quote the count were updated together and the
  submission PDF and the arXiv bundle were rebuilt.
- **The arXiv source archive was stale, and nothing would have said so.**
  `dist/deepcatch_v2_3_0.tar.gz` is a build product, not a tracked file, so
  nothing kept it honest: the copy on this machine still carried a manuscript
  that said "883 tests", long after the committed manuscript said 919 and then
  924. A stale bundle is not obviously stale — it compiles, it produces the
  same eight pages and it embeds every figure — so it is only visible by
  comparing it with the manuscript it was built from. The paper workflow now
  uploads the bundle as the `deepcatch-arxiv-source` artifact, which means
  the archive that gets submitted is the one built from the committed
  manuscript rather than a local copy that can be stale, and
  `test/test_arxiv_bundle_is_current.py` fails when a local bundle disagrees
  with a fresh build of the same kind. Adding it moved the suite from 924 to
  926 tests, so the documents that quote the count were updated together and
  both the submission PDF and the bundle were rebuilt.
- **The user guide documented a command line that does not exist.**
  `docs/USER_GUIDE.md` told the reader to run `evaluate.py`,
  `agent2-multimodal-fusion/evaluate.py`,
  `agent3-longitudinal/run_final_fixed.py` and
  `validation_framework_tests.py`, with flags, sample outputs and clinical
  verdicts that no file in the repository backed; the README linked to
  `docs/TUMOR_NAIVE.md`, which was never written; the wiki's install step
  ran `pip install -r requirements.txt`, a file the repository does not
  have. A reader who followed the guide got a usage error on the first
  command, and nothing in CI could see it: the unit tests call functions,
  not command lines, and the documentation guards check numbers, not
  paths. Section 2 now describes the three interfaces the release
  actually ships — the REST API (`uvicorn api.main:app`, `POST /predict`),
  the cohort adapter (`scripts/adapter_local_cohort.py`) and the modules
  under `src/` — and the sections around it were corrected against the
  code: where a run writes its output, how the ctDNA levels and the
  sequencing depth are configured, which error the cohort adapter
  raises, and how the test suite is run.
- **`RUN_ALL.sh` could replace the published artifacts and report success
  after a failure.** The runner wrote straight into `results/`, so a
  validation run overwrote the repository's published artifacts; its
  dependency step installed a `requirements.txt` that does not exist; and
  `set -e` swallowed the exit code of the cross-validation, so a failed
  run still ended in "VALIDATION PIPELINE COMPLETE". It also passed
  `--quick` to `real_tcga_validation.py`, which has no such flag, so the
  TCGA step could never run, and it ran the Jiang step without the
  `--input` that script requires, so that step could never run either.
  The runner now writes to a scratch directory (`RUN_ALL_OUTPUT` overrides
  it) and the repository's published artifacts are untouched; it installs
  the package (`pip install -e .`); the cross-validation's exit code is
  captured; the TCGA step receives a path it can write to and a reduced
  scale it understands; the Jiang step runs against a copy the user
  supplies (`JIANG_INPUT`) and says so plainly when there is none; and an
  unknown flag is an error instead of a silent full run.
- **A documented command can no longer name a file that is not there.**
  `test/test_documented_commands_exist.py` checks every script path in the
  user-facing documents against the tree: a path a reader is told to run
  has to resolve exactly, and a name quoted in a comment only has to
  exist somewhere. It is red-green verified — against the previous guide
  it reports the twenty-four fictional paths it found there, against the
  corrected guide it passes. Adding it moved the suite from 919 to 924
  tests, so every
  document that quotes the count was updated together (919 → 924, the CI
  split 733 + 186 → 738 + 186, the fast-path gate 734 → 739) and the
  submission PDF was rebuilt.
- **Three documents cited artifacts that do not hold their figures.**
  A row-level audit — every table row that names an artifact, checked
  against that artifact's own numbers — found three groups of rows
  naming the wrong source. (1) The Fragmentomics row of the
  cross-platform table quoted the HCC_J OvR AUC as **0.7532**; that is
  the value `results/per_cancer_sens_at_spec.json` held on 2026-09-23.
  The artifact was regenerated on 2026-11-16 and the row's own source
  now reads **0.7221** (CI 0.653–0.792). Nothing caught it because
  that row was not in the number guard. (2) The n=5 claim table of the
  sens-at-spec ablation document cited
  `results/sens_at_spec_ablation.json` for its paired deltas, but that
  file was overwritten by the n=20 run — its `n_seeds` is 20 and its
  paired Δ is now −0.0005, CI [−0.0015, +0.0005], not the n=5
  +0.0075 the table quotes. The n=5 figures are real, but they are
  derived from the two n=5 per-run arrays, so the table now names
  those arrays and says which run they are. (3) Four documents (the
  bioRxiv checklist, the methods paper's limitation table,
  `paper/README.md` and the portfolio roadmap) cited
  `results/methylation_channel_diagnosis.json` for the methylation
  null's figures — 0.9444, 103,863 CpGs, p=1.0, median difference 0.0
  — but that artifact does not hold them; they are in
  `results/methylation_cohort_channel.json`. The diagnosis artifact
  holds the MECHANISM (the depth figures, the coverage baselines, the
  decoder degeneracy), so each citation now names the artifact that
  actually holds what it is cited for.
  All three are guarded now: the cross-platform row by a pin that
  requires the current figure and **forbids** the superseded 0.688 CI
  bound; the methylation figures by pins that name the documents that
  quote them; and the n=5 derived figures by a recomputation test
  instead of a pin, because they are derived, no artifact stores them,
  and the n=5 per-run artifacts are the historical leaky-CV record —
  the leaky `StratifiedKFold` they were produced with is gone from the
  code, so the driver cannot regenerate them and must not be asked to.
- **The number guard could not see a count written with a thousands
  separator.** Its parser matched only DECIMAL numbers, so a figure the
  documents write as "103,863" was invisible to it: it could drift
  freely while the guard stayed green — the same blind spot as a figure
  re-rendered at a coarser precision, a rendering the guard cannot
  parse. The parser now matches a separated integer and matches it
  **exactly** (a count like that is written exactly, so an off-by-one
  must not pass). A plain unseparated integer stays invisible: the
  convention is three decimals or an exact separated count, nothing
  looser.
- **The pooled null the documents quote was the wrong seed's, at a
  precision the guard could not see.** Six documents stated the
  paired-cohort null as "0.42 ± 0.12". Those are the HIGHEST seed's
  mean and standard deviation (0.4176 and 0.1187) rounded to two
  decimals; the cohort's pooled null over all 150 permutations is
  **0.4063 ± 0.1143**. The per-seed nulls (0.3997, 0.4017, 0.4176) sit
  within a rounding unit of each other, so nothing flagged it — and at
  two decimals the number guard could not see it at all, because it
  requires at least three decimals to identify a value. A figure
  quoted at two decimals can drift freely while the guard stays green.
  The fusion artifact now carries the pooled figure at
  `protocol.measured_null` (mean, std, and the per-seed values it
  pools), the documents quote it at four decimals, and two new pins
  hold them to it. The pins are red-green checked in both directions:
  writing the old two-decimal rendering back into a document now
  FAILS the guard, where before it passed.
- **The shuffled-label control was a no-op, and now it is a control.**
  `scripts/foundation_real_smoke.py` built its "pair-broken shuffle" by
  permuting the positive index set among itself and the negative index
  set among itself, then writing 1s back to the permuted positive
  positions and 0s to the permuted negative positions. A permutation of
  a set has the same set as its image, so that reproduces `y_true`
  exactly: `y_shuf == y_true` for every seed, and the "shuffled" AUCs
  the script reported were the **honest** AUCs rather than a null. The
  fingerprint was in the committed artifact, where
  `shuffled_lr_baseline_auc_mean` was byte-identical to
  `lr_baseline_auc_mean` (both 0.904) and
  `shuffled_naive_avg_auc_mean` was byte-identical to
  `naive_avg_auc_mean` (both 0.9174) — a control that reproduces the
  real number exactly is not a control.
  The control is now a genuine label permutation, and it lives in one
  place: `src/foundation/label_control.py`. That module is the single
  implementation used by `foundation_real_smoke.py`,
  `fusion_regularized_smoke.py` and `cross_study_finallydb.py`,
  because a control implemented three times is a control that drifts —
  and this one had already drifted into a no-op in one of them.
  The honest run and the control run also went through **different**
  code paths (the control trained the frozen-encoder variant alone
  while the honest score was the 0.7/0.3 blend), so the reported
  difference mixed a change of estimator with a change of labels; both
  now go through the same function, with the same folds and the same
  model seeds, so the two numbers differ only in the label assignment.
  On the current 20-seed paired cohort the foundation scores **0.5635**
  on the true labels against **0.3464** on the permuted-label null (gap
  **+0.2171**), and the LR baseline **0.9040** against **0.3903**. The
  honest numbers are unchanged to the last digit — the defect was
  confined to the control. A new artifact field
  `foundation_auc_minus_null` carries the interpretable gap, because
  `delta_auc_normalized` divides by `real − 0.5` and so assumes a null
  at 0.5, whereas on this paired design the measured null is **0.42 ±
  0.12** (below chance, because a model fitted to permuted labels still
  recovers the within-pair axis) — a control below 0.5 has to be read
  against that measured null, not against 0.5.
  `test/test_label_control.py` guards the property structurally rather
  than by number: the control must differ from the honest number, the
  permutation must preserve the class balance, and no script may
  re-implement the permutation or restore the no-op construction.
- **The sparse-aware ablation's artifacts were four months stale, and
  the control fix exposed it.** `results/sparse_aware_linear.json`,
  `results/sparse_aware_panel.json` and `results/sparse_aware_ablation.json`
  were generated by the **pre-audit-2** code (leaky `StratifiedKFold`)
  and had never been regenerated since; their `lr_baseline_auc_mean` was
  0.9725, while the post-audit-2 code gives **0.9100** on the same
  cohort. Their per-seed arrays are the first five entries of the
  pre-audit-2 n=20 array, which is how the staleness can be seen
  directly. Because the control was broken in exactly those artifacts
  (`shuffled_lr_baseline_auc_mean` byte-identical to
  `lr_baseline_auc_mean`), they could not simply be left alone.
  Regenerating them moves the sparse-aware projection from a *marginal*
  negative to a clearly significant one: Δ AUC **−0.0440**
  [−0.0593, −0.0287], p=**0.0013**, 5/5 seeds negative, against the
  previously reported −0.0155, p=0.055. The direction is unchanged and
  the recommendation (keep `LinearProjection` as the default) is
  unchanged, but the margin is larger than the document claimed.
  `docs/SPARSE_AWARE_ABLATION.md` now carries the regenerated figures,
  and its per-seed tables were updated with them.
- **What the audit of the paired-cohort work found.** An independent
  audit of the four commits around it found three real defects, all now
  fixed. (1) The control the table called a "label-permuted control" is
  not a permutation: `scripts/foundation_real_smoke.py` writes 1 back to
  the same indices, so `y_shuf == y_true` — as
  `scripts/fusion_regularized_smoke.py` already recorded. The row is
  renamed the pair-broken control it is, and the paragraph that leaned
  on it now says what the control actually breaks and that the LR and
  naive-average channels reproduce their real AUC under it. (2) The
  driver's new fourteenth step regenerated an artifact that nothing
  compared: `scripts/reproduce_check.py` collected the quotable list and
  the extra numbers, and the table-row pins were in neither. The
  paired-cohort figures are now in the comparison (69 numbers instead of
  57), and a perturbed artifact fails it. (3) `paper/REPRODUCE.md` still
  quoted the pre-regeneration value. The audit also found the methods
  paper's abstract, the ablation document's prose and the README's
  test-file line describing the old run; they now carry the measured
  figures. The two artifacts disagreed on the standard deviation
  (population versus sample) for the same per-seed array, so the smoke
  script now uses ddof=1 and the two documents quote one number.
  One correction to the previous entry: the coverage test caught the
  missing driver step only once the table's rows were pinned to the
  artifact — it was the audit that found the table did not match the
  artifact at all.
- **The methods paper's paired-cohort table was a record, not a
  reproduction — now it is one.** Section 3.1's seven rows cited
  `results/sens_at_spec_ce_n20.json` and six of them did not match it:
  that artifact was an older run of the same protocol, and the numbers
  in the table came from an audit-2 run whose output was never
  committed. Re-running the documented commands against the current code
  (`scripts/foundation_real_smoke.py --seeds 20 --loss ce`, the
  `sens_at_spec` variant, and `scripts/sens_at_spec_ablation.py`) gives
  the current figures — panel-only 0.9175 ± 0.0135, frag-only 0.6229 ±
  0.0141, foundation 0.5635 ± 0.0111, LR baseline 0.9040 ± 0.0121,
  naive average 0.9174 ± 0.0136, permuted-label control 0.7421, delta
  −2.813 — and the three artifacts are committed in that state. (Those two
  control figures were not a null: the permutation was a no-op, so they
  were the honest numbers; the control has since been fixed and
  re-measured — see the first entry in this section.) The
  table carries them and names the artifact, seven row pins hold it
  there, and `docs/SENS_AT_SPEC_ABLATION.md`'s n=20 comparison
  follows. The driver has a fourteenth step that re-measures the
  paired-cohort baseline with the documented command, so §3.1's figures
  are compared like the rest (it skips itself, with the reason, when
  the GDC cache is absent). The guard's number parser also learned to
  read a typographic minus (U+2212): a negative figure written the way
  the manuscripts write it parsed as its positive magnitude, so it
  could never match the artifact it came from.
- **The readiness document's panel table still carried the wrong
  sensitivity, and the guard could not see it.** The document's table
  said **0.490** where the artifact says **0.460** — while another
  table in the same file already said 0.460, so the document
  contradicted itself and the document-level guard stayed green (it
  asks whether the value appears *somewhere* in the file). Two row
  pins now ask the ROW to quote the artifact's value; the guard was
  red-green checked, and the panel AUC's standard deviation was
  truncated (0.018) where the artifact says 0.0188.
- **The methods paper's §3.1 cited an artifact that does not hold its
  numbers.** Seven of its rows named `results/sens_at_spec_ce_n20.json`;
  six of them did not match it (0.915 vs 0.9869, 0.620 vs 0.7238,
  0.910 vs 0.9663, 0.915 vs 0.9869, 0.741 vs 0.6452, −3.45 vs −1.47).
  That artifact is an EARLIER run of the same protocol: its
  permuted-label entries for the LR and naive-average channels still
  repeat the unpermuted values, which the audit-2 fix in
  `scripts/foundation_real_smoke.py` says they must not. The table now
  names the artifact behind each figure — the foundation, LR-baseline
  and naive-average figures are in committed artifacts — and says
  plainly that the panel-only, frag-only and permuted-label figures
  come from an audit-2 run whose output artifact is not committed, so
  they are a record rather than a reproduction.
- **The README named a workflow that does not exist.** It said the 13
  deselected slow tests "run in dedicated GitHub Actions workflows
  (`foundation-real-smoke`, `validate.yml`)"; no such workflow has
  ever existed in this repository. Eleven of the thirteen live in
  `src/foundation/test_integration.py` and do run in the deep-learning
  job of `validate.yml`, which does not deselect them; the other two
  need the companion repository's feature cache and run only where it
  is present. The PDF guard's figure list is now read out of
  `paper.tex` rather than written out, so a new `\includegraphics` is
  pixel-compared instead of merely counted.
- **The last pointers to the earlier manuscript are gone, and the
  acknowledgements the team page promises do not exist.** The project
  metadata's "Paper" URL, the README's research-paper link, the methods
  paper's BibTeX note and the CI trigger list still pointed at
  `paper/PAPER.md` — the earlier panel-only revision — and the
  compilation workflow rebuilt the submission PDF whenever that file
  changed. They now point at `paper/paper.tex`, the manuscript the PDF
  is compiled from. `TEAM.md` claimed the data providers and the
  reviewers "are acknowledged in paper/PAPER.md and BENCHMARK.md
  citations"; neither document has an acknowledgements section, so the
  claim was false. It now says what is true — the data are named in the
  manuscripts' data-availability statements — and the journal checklist
  carries the missing section as an open item, because whom to name
  there, and how to disclose the AI-assisted audits, is the author's
  call.
- **The readiness document quoted the panel's sensitivity at two
  decimals, and the guard could not see it.**
  `ULTRA_EARLY_READINESS.md` said "AUC 0.921 / sens@99% = 0.49" where
  the artifact says **0.460** — the figure every other document
  quotes. The number guard requires at least three decimals, because
  "0.49" cannot identify a value, so the figure was invisible to it.
  It is written as 0.460 now and named in the quotable list, so a later
  rewrite of that document fails the build; the readiness document had
  never been named for the panel's AUC either, and now it is.
- **The long-form manuscript still carried a September status line.**
  `paper/METHODS_PAPER.md` described itself as a 2026-09-23 draft whose
  §3 came from the legacy sweep (`results/cross_study_finallydb.json`),
  while its numbers come from the GC-corrected one; it now names the
  artifacts its figures actually come from, and records that the author
  line is a placeholder to settle before submission. `paper/README.md`
  called that manuscript "the JOSS / PLOS-style article" while the
  venue map sends JOSS to the root `paper.md`; it also quoted the
  submission PDF's byte size, which changes on every rebuild.
- **Nothing compared the submission PDF with the manuscript.**
  `paper/biorxiv_submission_v2.3.0.pdf` is the file bioRxiv receives,
  and it is a committed binary: a PDF that was not rebuilt after the
  manuscript changed would carry every figure the manuscript has since
  changed, and the drift guard — which checks the .tex against the
  artifacts — would not see it. This repository has already had a
  submission PDF whose Figure 1 plotted a different curve from the one
  the text described (v2.2.0). The new guard reads the PDF's own text
  and requires every figure *and* count the manuscript states to be in
  it, and compares the embedded images against the committed figure
  files pixel for pixel, so a figure regenerated without rebuilding the
  PDF fails the build. The list is derived from `paper/paper.tex`, so
  the guard cannot drift from the manuscript. `pypdf` is a test-only
  dependency; the CI job installs it.
  `test/test_submission_pdf_matches_the_manuscript.py`.
- **The upload package listed a supplementary that belongs to a different
  paper.** `paper/supplementary.tex` is the deprecated v1.0 draft's
  supplementary: it describes figures S1–S10 and tables S1–S5 for the
  multi-modal product framing the project moved away from (CTC/miRNA
  detectors, contrastive variant calling, MAML, longitudinal CET
  monitoring), and it ships no image files. The bioRxiv upload list put
  it next to `paper.tex`, so the upload would have described experiments
  the manuscript does not contain. The form no longer lists it, and
  `paper/README.md` says what it actually is.
  `paper/README.md`, `paper/BIORXIV_SUBMISSION.md`.
- **Five documents still called the earlier manuscript the current one.**
  The labelling pass covered `docs/README.md` and the docs site, but
  `docs/PORTFOLIO_ROADMAP.md`, `paper/METHODS_PAPER.md` (twice),
  `docs/JOURNAL_SUBMISSION.md` and `MODEL.md` still sent a reader to
  `paper/PAPER.md` — the earlier panel-only revision — as the bioRxiv
  manuscript, and `MODEL.md` quoted line counts ("242 lines", "177
  lines") that had already drifted and that no test guards. They now
  name `paper/paper.tex` as the manuscript, and the unguarded line
  counts are gone.
- **The sibling pipeline's drifting headline was measured rather than
  assumed.** `ZENODO_SETUP.md` told the author to seed the PCA in
  `cfdna-fragmentomics-pipeline` before tagging it, because that
  repository's headline moved on every run. Two runs on an isolated
  worktree at its HEAD (its uncommitted work untouched) put the
  mechanism to it: scikit-learn's PCA picks the randomised SVD when
  `n_components < 0.8 * min(n_samples, n_features)`, and with PCA(200)
  on the 627-sample cohort that is 200 < 400, so the subspace was
  random. The unseeded run gave 0.9744 ± 0.0032 and raised an lbfgs
  "failed to converge" warning; the seeded run gives 0.9770 ± 0.0013
  with no warning — identical to DeepCatch's own legacy pooled number.
  The one-line fix and the sibling's document updates are prepared on
  its local branch `fix/seed-pca` (not pushed), and the seven further
  unseeded PCA calls in that repository were seeded too: the sens@spec
  and calibration figures now give a pooled OOF AUC of 0.977018 ±
  0.0013, bit-identical to the cross-study headline, while the control
  that fits no PCA does not move at all. Two findings came out of it —
  channel reweighting is now exactly the baseline (Δ +0.0000), so the
  "-0.0331" the sibling's report used to print was unseeded noise, and
  that report had been carrying hardcoded numbers that had already
  drifted out of step with the table above them.
  `ZENODO_SETUP.md`.
- **The panel-LLR headline — the abstract's first figure — was not
  regenerated by anything.** The readiness verdict depends on it and
  the driver never re-ran it, so a regression there would have been
  invisible. Re-running it against the committed inputs reproduces the
  artifact exactly (820 numeric fields; only the elapsed time
  differs), so it is now step 11 of the driver, compared like the rest,
  and the panel AUC is part of the quotable-number list.
  `paper/REPRODUCE.sh`, `scripts/benchmark_numbers.py`.
- **The drift guard named fewer documents than quote the numbers.** The
  audit walked every quoted figure and every current-facing document and
  found the copies the guard did not name: `CITATION.cff` — the file
  GitHub's "Cite this repository" button hands a reader — quoted seven
  headline figures and was named by none of them, and the LOSO transfer
  directions, the in-domain pair and the per-cancer rows were quoted by
  a dozen documents the guard never looked at. Every document that
  quotes a guarded figure is now named, so a copy of one cannot drift
  unnoticed.
  `scripts/benchmark_numbers.py`.
- **The with-motifs benchmark never applied the GC correction, and the
  paper compared it against a GC-corrected headline anyway.** The
  loader chain took the `--include-motifs` branch first, so
  `--gc-correction` was silently unapplied on that path — the run was
  legacy-footed underneath while its artifact recorded
  `gc_correction: true` and a `c100_gc_corrected` feature set. The
  methods paper therefore reported "+0.0101 over the GC-corrected
  baseline", which was mostly the GC correction and not the motif
  block: the like-for-like lift on the legacy set was +0.0015. The GC
  correction and the motif block are independent feature blocks, so the
  corrected matrix with the motif block appended IS that configuration;
  it is now what the code runs, and the measured lift on the
  GC-corrected set is **+0.0077** (0.9684 → 0.9761). The artifact
  records the EFFECTIVE configuration (`gc_correction_applied`), and
  `--motif-cohort-mode strict` now refuses to run with the correction
  instead of silently ignoring it.
  `scripts/load5_with_motifs.py`, `scripts/cross_study_finallydb.py`,
  `results/cross_study_finallydb_with_motifs.json`, `paper/METHODS_PAPER.md`.
- **Four readers of a labels file did not agree.** The vocabulary now
  lives in one module (`src/fragmentomics/labels.py`) and every reader
  resolves the label AND the column layout the same way: by the header
  when there is one, by the width when there is not. They used to
  disagree on the same file — the package's reader took the disease
  class for a headerless four-column file, the two script readers
  skipped a three-column file and returned an empty cohort, and the
  package kept a private copy of the vocabulary the commit claimed was
  shared. A test now reads the same file through all four readers and
  requires one answer, and another test walks the collaborator's merge
  path end to end.
  `src/fragmentomics/labels.py`, `src/fragmentomics/tumor_naive_adapter.py`,
  `scripts/cross_study_finallydb.py`,
  `scripts/external_validation_finaledb.py`,
  `scripts/adapter_local_cohort.py`, `test/test_label_vocabulary.py`.
- **A superseded figure was banned globally although a current figure
  renders the same digits.** 0.9915 is the old publication-7 external
  AUC *and* the decision curve's naive-average AUC; 0.9670 is the OV
  per-cancer DeLong CI upper bound; 0.9701 one of the pooled per-seed
  AUCs; 0.9753 the OTHER_C per-cancer AUC. A global literal ban on
  those would forbid a correct document, so each is now banned only
  where it would be a regression — the documents that quote the
  quantity it replaced.
  `scripts/benchmark_numbers.py`,
  `test/test_paper_numbers_match_artifacts.py`.
- **Four stale figures in a status document, and a false requirement
  that held it in place.** `paper/METHODS_PAPER_STATUS.md` quoted
  Jiang 0.9791, Cristiano 0.9693, pooled 0.9738 and no-harmonize 0.9650
  where the artifact holds 0.9789, 0.9704, 0.9770 and 0.9678. It also
  satisfied a guard requirement for the Bayesian model average (0.9650)
  only by that same stale number, so correcting it turned the guard red;
  the requirement was dropped instead. `NEXT_STEPS.md`'s panel AUC
  0.9215 became 0.921, and that headline — the first figure in the
  preprint's abstract — is now pinned to every document that quotes it.
  `paper/METHODS_PAPER_STATUS.md`, `NEXT_STEPS.md`,
  `scripts/benchmark_numbers.py`.
- **The with-motifs step could not be reproduced off this machine.** The
  cached 4-mer motif features are tracked in neither repository, so
  without them the step writes a *different* benchmark; it is now
  skipped with an explanation, `paper/REPRODUCE.md` carries the twelve
  steps and names the two that need inputs the repository does not
  contain, and the readiness verdict is compared rather than merely
  regenerated.
  `paper/REPRODUCE.sh`, `paper/REPRODUCE.md`,
  `scripts/reproduce_check.py`.
- **The collaborator adapter could read a header row as data.** It
  detected a header only when the first column was spelled `sample_id`,
  so the canonical FinaleDB header (`sample`, `disease_class`, `label`,
  `study`) fell through to the data branch and became a phantom sample:
  `sample_id` "sample", `disease_class` "disease_class", `label`
  "label" — which the cross-study loader then counts as a non-cancer
  control. The header is now recognised by its column names rather than
  by one exact first-column spelling, and a test covers both layouts
  plus the headerless one.
  `scripts/adapter_local_cohort.py`, `test/test_adapter_local_cohort.py`.
- **The preprint mis-stated the methylation cohort split.** Six
  documents said the 31 real samples were "17 colorectal cancer and 14
  liver-transplant controls"; the artifact holds **18 colorectal cancer
  and 13 liver-transplant controls** (and the manuscript contradicted
  itself two paragraphs earlier, where it had the right numbers). The
  composition was never pinned, so no check could catch it.
  `paper/paper.tex`, `paper/METHODS_PAPER.md`, `README.md`,
  `README.zh-CN.md`, `ULTRA_EARLY_READINESS.md`,
  `docs/METHYLATION_PIPELINE.md`.
- **Two headline readers turned any label that was not literally
  "cancer" into a healthy control.** `scripts/cross_study_finallydb.py`
  and `scripts/external_validation_finaledb.py` resolved the label cell
  by exact string equality, so "Cancer", "tumor" or "control" became
  controls — silently, in the scripts that write the headline
  cross-study AUC and the external validation. The package's own
  resolver read the same file differently, which is what exposed it. The
  vocabulary now lives in one place (`src/fragmentomics/labels.py`), an
  unrecognised label is an error rather than an invented control, and
  the collaborator adapter raises the schema error its interface
  promises. 24 tests cover it. The fix is behaviour-preserving on the
  real data: re-running the GC-corrected sweep reproduces all 483
  numeric fields of the committed artifact (pooled AUC
  0.9684259954921112) and all 329 of the per-cancer artifact, so only a
  label that WAS mis-filed changes behaviour.
  `src/fragmentomics/labels.py`, `scripts/cross_study_finallydb.py`,
  `scripts/external_validation_finaledb.py`,
  `scripts/adapter_local_cohort.py`, `test/test_label_vocabulary.py`.
- **The bioRxiv form checker did not check anything.** It reported
  which artifact-backed numbers the form contained, against pairs that
  still named the superseded external AUCs (0.9915, 0.8819) and the
  wrong artifact for the methylation null — so a stale form would have
  passed. Every number the form quotes is now resolved against the
  artifact it claims to come from, and a figure the v2.3.0 regeneration
  superseded is refused outright. The list of superseded figures moved
  to `scripts/benchmark_numbers.py` so the form and the drift guard
  cannot disagree about what is stale.
  `scripts/check_biorxiv_form.py`, `scripts/benchmark_numbers.py`.
- **The release's central claim was unguarded and unreproducible.**
  The regularized late fusion (0.9825) and the Bayesian model average
  (0.9650) are the goal-2 headline, quoted by ten documents, pinned by
  none, and regenerated by no driver step. They are now pinned, and the
  driver regenerates the artifact. The with-motifs benchmark and the
  shuffled-label null (0.4460) are pinned too, and the driver runs the
  with-motifs sweep; `quoted_artifacts()` now counts the table-row pins,
  so an artifact pinned only by a row is no longer invisible to the
  driver's coverage test. Both new steps were executed against the
  committed artifacts: the with-motifs sweep reproduces all 483 numeric
  fields of `cross_study_finallydb_with_motifs.json` exactly, and the
  late-fusion smoke reproduces all 218 of
  `fusion_regularized_smoke.json`.
  `scripts/benchmark_numbers.py`, `paper/REPRODUCE.sh`.
- **The readiness verdict was regenerated after the proof step and
  never compared.** It is derived from the artifacts the run just
  regenerated, and ~20 documents quote it. It now runs before the
  proof step and its numbers are compared like the rest.
  `paper/REPRODUCE.sh`, `scripts/reproduce_check.py`.
- **The driver could not run on a clean machine.** The cross-study,
  LOSO and external-validation steps import the sibling pipeline's
  loader, so a reproducer without that checkout died with "No module
  named 'honest_benchmark'". The prerequisite is now documented and
  pre-flighted with a message that says what to clone.
  `paper/REPRODUCE.sh`.
- **Stale claims in source docstrings and one wrong citation.** The
  adapter's docstring still quoted the sibling pipeline's superseded
  0.9753, two modules named output files they do not write, and
  RESULTS.md attributed the methylation null to an artifact that does
  not contain it. `RESULTS.md` §2 also stated the true-confound pair
  from the August snapshot without saying so; it now carries the
  current pair as well.
- **A committed generator could not run from a clean checkout.** The
  CADD GDC cohort builder resolved its paths from a hard-coded
  `/Users/hermes/deepcatch`, so it only worked on the machine that
  produced the report. Its paths are now derived from the repository
  and overridable, and its report says plainly what is still missing
  (the 400-file MAF cache and the CADD matching TSV).
  `scripts/build_gdc_validation_cohort.py`,
  `scripts/cadd_alphamissense_combined.py`,
  `docs/CADD_GDC_VALIDATION.md`.
- **The drift guard covered fewer documents than quote the numbers.**
  An audit that walks every quoted number and finds every document
  quoting it showed that the legacy (no-GC) benchmark's pooled AUC was
  quoted by nine documents while the guard named four, and that the
  leave-one-study-out in-domain pair and both transfer directions, and
  the true-confound control, were quoted by the team page, the model
  card, the results index and the Simplified-Chinese README without
  being named at all — so those copies could drift with nothing
  failing. The legacy and GC-corrected pooled AUCs, the true-confound
  control and the LOSO in-domain pair are now required of every
  document that quotes them, and the per-cancer sens@99 row is required
  of the readiness documents that print it.
  `scripts/benchmark_numbers.py`.
- **A cohort count mixed two different numbers.** The readiness
  document said "n=627 samples with 364 cancer + 263 healthy"; 627 is
  363 + 264, and 364 + 294 is the *candidate* count the labels file
  holds before 31 samples are dropped for missing features. Both numbers
  are now stated, and each in its place.
  `ULTRA_EARLY_READINESS.md`.
- **The results directory's index described the v1 simulation
  benchmark.** `results/README.md` was last updated on 2026-04-28: its
  headline table was the old simulation sweep (AUC 0.9610 at 1% ctDNA
  against re-implemented Bie/CAPP-Seq/iDES), its file index named three
  files that are not in the repository, and its honest-limitations list
  said there was no tissue-of-origin prediction — the module exists and
  is wired into the fusion, though its 29-tissue reference atlas is
  synthetic because the real cfSort atlas is not here, and no
  tissue-of-origin artifact is committed. It is now a v2.3.0 index: the
  real-data headline results, each figure naming the artifact it comes
  from, the honest limitations as they now stand, and the file index
  that matches what is actually committed.
  `results/README.md`.
- **The model card's tumor-naive table quoted numbers no artifact
  holds.** Its two rows carried 0.9716 (Jiang, 121 samples) and 0.9746
  (cross-study, 627 samples), taken from the sibling repository's
  `scripts/honest_benchmark.py` before its PCA was seeded — and 0.9746
  is one seed's value out of the legacy artifact's five, not the pooled
  mean, so it did not describe the run it was labelled with. The table
  is now written from this repository's own artifacts (0.9661 ± 0.0031
  for Jiang, 0.9684 ± 0.0027 GC-corrected pooled, 0.9770 ± 0.0013
  legacy pooled), the two cross-study rows are kept apart because they
  are different benchmarks, and the per-publication row's sensitivity
  cells are left empty rather than filled from another run. Each row is
  pinned to its artifact by the drift guard.
  `MODEL.md`, `scripts/benchmark_numbers.py`.
- **A validation document named three artifacts that are not in the
  repository.** `docs/CADD_GDC_VALIDATION.md` is a dated one-off report
  (2026-09-17) whose per-subgroup table came from a 150-patient GDC run
  whose cohort, CADD-match and results JSONs are gitignored and
  uncommitted, and whose builder resolves its cache directory from an
  absolute path — so the run cannot be repeated from a clean checkout
  and a reader cannot verify a single figure in it. The document now
  says so at the top, and points at the committed, reproducible
  20-patient counterpart (`results/cadd_per_subgroup_llr.json`).
  `docs/CADD_GDC_VALIDATION.md`.
- **The decision-curve CLI read the study column positionally.** It
  resolved the *label* with the header-aware resolver but took the
  *study* from column 2 of each line. In the canonical FinaleDB layout
  (`sample  disease_class  label  study`) column 2 is the label, so the
  study became "cancer"/"healthy", the per-study harmonisation
  z-scored each class separately, and the run reported a chance-level
  AUC (0.4841 against 0.9773) instead of failing. The adapter's own
  docstring warns about exactly this, and the bug stayed invisible
  because the only labels file the CLI was ever run against was the
  headerless `labels_cross_study.tsv`, where the positional read
  happens to be right. Both the label and the study now come from the
  header-aware resolver, and a regression test builds a synthetic
  cohort with a class signal, runs the CLI against the canonical
  layout, and requires the signal to survive.
  `src/fragmentomics/decision_curve_cli.py`,
  `test/test_decision_curve_labels.py`.
- **The decision-curve table in RESULTS.md predated the seeded PCA.**
  Section 4's operating points were computed on 2026-08-28, before the
  PCA was seeded and before the CLI stopped refitting the PCA on the
  test fold (commit `96b38da`). They could not be reproduced by the
  committed code, and the method they came from is no longer the method
  in the repository. The table is now read out of a committed
  artifact, `results/decision_curve.json`, which the reproduction
  driver regenerates; the run is deterministic (two runs are
  byte-identical) and the operating points are pinned by the drift
  guard.
  `results/decision_curve.json`, `RESULTS.md`, `paper/REPRODUCE.sh`.
- **RESULTS.md's TL;DR quoted a superseded generation.** Its
  tumor-naive row carried the legacy 0.978 rather than the GC-corrected
  headline, its fusion row carried 0.989 where the fusion artifact holds
  0.9884, and its harmonization row carried a "0.499 (control) → 0.500
  (harmonized on true confound)" pair that no artifact backs — the
  true-confound control is 0.9989 without harmonization and 0.4836
  with it. The precision note also told readers that ±0.002 AUC
  between runs is convergence noise, which was true while the PCA was
  unseeded and is no longer true at all. All four are corrected, and
  RESULTS.md — the repository's headline results document — was covered
  by no check whatsoever, so it is now in the drift guard's document
  list, with its TL;DR rows pinned to one run each.
  `RESULTS.md`, `scripts/benchmark_numbers.py`.
- **Two PPV figures did not reproduce.** The 3.5%-prevalence column of
  the screening table read 38.7% and 75.6%; recomputed from the
  operating points the sibling repository's `results/ppv_screening.json`
  actually holds (sens 0.91 at spec 0.95, and sens 0.82 at spec 0.99),
  they are 39.8% and 74.8%. The table now names the repository the
  script and artifact live in, and says which columns are the
  artifact's own values and which are computed at the stated
  prevalences.
  `RESULTS.md`.
- **The project-team state table was a generation behind.** `TEAM.md` §7
  — the document a wet-lab lab reads first — still listed the
  per-cancer AUC, the methylation channel and the mutation panel as not
  done, quoted a fusion AUC the fusion artifact no longer holds, and
  said the hold-out validation was missing (the public hold-out
  validation exists; the *clinical* one does not). It is now written
  from the committed artifacts, and the honest list says what is
  genuinely not done.
  `TEAM.md`.
- **A committed generated document could drift from its generator.** The
  same hole that let the readiness report call the held-out cohort
  unusable was open for every other generated document, because nothing
  compared a document with the generator that writes it. A new test
  regenerates each offline generator's document *and* its artifact into
  a temporary directory and asserts the committed copies are exactly what
  the generator produces. The audit that motivated it found the others
  clean: the leave-one-study-out report, the external-validation report
  and the readiness report all regenerate byte-identically (modulo the
  generation timestamp and the commit stamp). A hand edit to a generated
  file now fails the build.
  `test/test_generated_docs_match_their_generators.py`.
- **The ORCID/affiliation flag now states the verified public record.**
  `docs/JOURNAL_SUBMISSION.md` flagged that the declared "Independent
  Researcher" affiliation and the ORCID record disagree, without saying
  what the record contains. It does now: one public employment
  (University of Michigan), no start date, no end date, no department and
  no role title — so ORCID renders it as a *current* employment — and no
  other employment, education, work or affiliation of any kind. Both
  resolutions are spelled out, with the files to change for each; which
  one is true is the author's fact, not the repository's.
  `docs/JOURNAL_SUBMISSION.md`.
- **The readiness report called the external cohort unusable.** The
  publication-readiness diagnostic only sees the *training* labels file
  and the *training* feature cache, so the held-out publications come
  out as `labels-missing` — and the document's "Honest reading" then
  called them "**BLOCKED** ... blocked on **FinaleDB infrastructure** ...
  the API/S3 are not reachable to fetch them", while the same document's
  own API verdict read `ok` and its S3 verdict read `partial`. They are
  not unusable: publications 1, 7 and 9 **are** the external test set,
  fetched from the public API/S3 and scored by
  `scripts/external_validation_finaledb.py`. The correcting note had also
  been hand-edited into a *generated* file, so the next run of the
  generator would have deleted it. The generator now reads the held-out
  cohort from the external-validation artifact, emits the note itself,
  separates "held out" from "blocked", and a test writes a deliberately
  different cohort into a fixture artifact and asserts the document
  follows it.
  `scripts/_verify_publication_readiness.py`,
  `docs/PUBLICATION_READINESS.md`.
- **The Chinese README stated the fast-path gate from an older run.** Its
  table carried the gate's collected/passed/skipped/deselected split and
  its file tree the fast-path test count, while the English original
  carried different ones — the translation was a test behind and
  nothing compared the two. Both READMEs now state what the gate
  actually produces, and the suite-table guard checks the English one
  against a real collection.
  `README.md`, `README.zh-CN.md`.
- **A stated limitation was not true.** The repository said twice that the
  cross-study benchmark's healthy arm was "FinaleDB TF=0 arms (modeled
  cancer-at-TF=0 read depth), not real healthy-donor plasma". Checked
  against FinaleDB's own metadata (2026-11-16), every one of the 294
  training-cohort control samples is recorded as `disease: Healthy`,
  `tissue: blood plasma` — 262 Cristiano donors and 32 Jiang donors. The
  control arm is real donor plasma, and the limitation has been replaced
  with the one that IS true: the per-study z-score uses a class-mixed
  per-study mean, and the two training studies have very different case
  mixes (Jiang is ~70% HCC, Cristiano mostly healthy), so a study's mean
  partly encodes its case mix.
  `MODEL.md`, `docs/PUBLIC_DATA_SOURCES.md`.
- **Three more stale numbers in the methods paper, caught by widening the
  drift guard.** The §3.2 honest-framing paragraph still quoted the
  pooled harmonised AUC as 0.9738 and the per-cohort rows as Jiang 0.9791
  / Cristiano 0.9693 — all from an unseeded run; the current values are
  0.9684, 0.9661 and 0.9698. The true-confound table also MIXED two
  artifacts: one row from the GC-corrected artifact (0.484) and one from
  the legacy (0.496). All now come from the GC-corrected artifact, at the
  artifact's own precision, and the guard covers the per-cohort rows, the
  true-confound value and the top-5 per-cancer AUCs and sens@99 as well,
  so they cannot drift again. `paper/METHODS_PAPER.md`,
  `docs/HARMONIZATION.md`, `scripts/benchmark_numbers.py`.
- **The readiness report carried a number no artifact contained.**
  `scripts/ultraearly_readiness.py` wrote the literal `0.499` into the
  true-confound note of the generated report, while the artifact it
  describes says 0.4836 — the 0.499 was the value of an older,
  unseeded run. So `docs/ULTRA_EARLY_READINESS_AUTO.md` and
  `results/ultraearly_readiness.json` contradicted the artifact they
  report on, and nothing noticed, because the generator wrote the
  number itself rather than reading it. It is now read from the
  artifact, and a test writes an artifact with a distinctive value and
  asserts the report follows it.
- **The methods paper's summary table still quoted the external
  validation as it was BEFORE the v2.3.0 correction** — 0.986 (WGS),
  0.87 pooled, 0.42 sensitivity (WES) — the figures from the 9-sample
  publication-1 cohort and the single-pooled harmonisation. The row now
  quotes the corrected 0.9444 / 0.708 / 0.7385 / 0.6569. The README
  carried the old publication-7 AUC 0.9915 in the same way.
- **A "~80× shift" claim with no artifact behind it.** The methods
  paper described the true-confound collapse as a drop "from 1.000 to
  0.49 (~80× shift across the operating-point flip)". No committed
  artifact contains a sensitivity for the true-confound control — it
  has only ever carried AUC fields — so the ratio was not derived from
  anything. The sentence now states the collapse the artifact does
  support: 0.9989 → 0.4836, near-perfect study separation to chance.
- **The drift guard could not see a table row that mixed two runs.**
  Every number in a row can exist somewhere in the repository while the
  row itself quotes two different artifacts, and the document-level
  check stays green because each number is present somewhere. The
  methods paper's harmonization row did exactly that — the legacy
  pooled AUC beside the GC-corrected true-confound value, citing the
  legacy artifact. The guard now pins the rows that carry the headline
  numbers: each must quote the right values, must not quote the same
  quantity from another run, and must name that run's artifact. It
  matches numbers at the precision they are written at, so "0.970"
  no longer stands in for both the GC-corrected 0.9698 and the legacy
  0.9704.
- **The fusion table had drifted to a mix of two runs.** MODEL.md and
  RESULTS.md carried a pre-regeneration copy of it: a stale tumor-naive
  AUC (0.9743), a stale mutation-only AUC (0.9242) and a stale LR-fusion
  AUC (0.9887) beside the current naive-average figure, with the paired
  t-statistic from the older run (t = 31.96 instead of 49.22), the CI
  from it, and "5 individual seeds" for a 10-seed benchmark. Every place
  that quotes the table now quotes the artifact's own numbers, and each
  row of it is pinned by the drift guard. `docs/FUSION_ISOTONIC.md`
  already had the right ones, which is how the drift was spotted.
- **The readiness document's per-cancer sensitivity row was a whole
  generation out of date.** It quoted pooled sens@99% = 0.669 with LUAD
  0.71, OV 0.90, PAAD 0.69, CRC 0.83, HCC 0.78, BRCA 0.30 and OTHER_C
  0.61 — figures from an older run of the per-cancer table, some of them
  (HCC 0.78, BRCA 0.30) far from the current values. It now quotes
  0.700 and the artifact's per-cancer figures.
- **The citation metadata was not checked at all.** `CITATION.cff` is
  what GitHub's "Cite this repository" button hands a reader, and no
  guard covered a `.cff` file. It still quoted the superseded pooled
  AUC (0.9670) and a title the manuscript does not use. It now quotes
  the manuscript's own title, the current pooled AUC, and the
  affiliation the manuscript declares, and a test holds the three in
  agreement.
- **The Simplified-Chinese README carried the same stale generation as
  the English one.** Its fusion table still quoted a pre-regeneration
  run (tumor-naive 0.9734, naive average 0.9882, LR fusion 0.9883, and
  the older t-statistic 31.96), its test badge said "70/70 passing"
  when the suite has 720 tests, and it still described the neural
  foundation encoder as the fusion layer — it is a v2.2 document that
  predates the whole v2.3.0 release, and nothing checked it. The fusion
  table and the badge now carry the current figures, and a banner says
  plainly which parts of the translation lag the English original
  rather than leaving the reader to find the discrepancy.
- **A test-count update corrupted a benchmark figure, twice.** The stated
  test count is updated by replacing a string across the documents, and
  a raw replacement rewrites any longer number that contains it: the
  external-validation figure 0.7097 became 0.7207 in one update and
  0.7237 in the next, so the methods paper said "0.7237 for the naive
  pooled figure" where the artifact says **0.7097**. The count updates
  now match only standalone integers, the figure is quoted explicitly
  in the guard's list so its exact rendering is checked, and a new test
  compares the count the documents state against the count the suite
  actually collects — so a count that drifts from reality fails the
  build instead of being agreed upon unanimously.
- **The English README's own test-coverage table was a generation out of
  date.** It said the biomedical-review suite had 24 tests (it has 37)
  and that the fast-path gate collects 233 (it collects 540, running 504
  with 23 skipped and 13 deselected). A front-page claim that
  contradicts the suite it describes. The table now carries the
  measured numbers, and a test collects each suite and the gate and
  compares — so the table cannot drift from the repository again.
- **The Simplified-Chinese README was retranslated.** It had been a v2.2
  document for several releases: it described the neural foundation
  encoder as the fusion layer, omitted the external validation, the
  leave-one-study-out measurement and the methylation null entirely, and
  carried a pre-regeneration fusion table. It is now a faithful
  translation of the current English README — the same figures, the same
  tables, the same links — and a test requires it to carry every figure
  the English original states, so a figure added to one cannot be
  forgotten in the other. The English original remains authoritative.
- **The English README contradicted itself on one figure.** The
  "What it does" bullet gave the tumor-naive + mutation fusion AUC as
  0.989 while the quick-start section gave 0.9884 ± 0.0010 for the
  same quantity; the artifact's mean rounds to 0.988, so the bullet was
  quoting the older run's 0.9886. Both are now 0.988.
- **The external validation was measured on a cohort that was too small,
  and on a harmonisation the code did not implement.** Two independent
  problems, both of which moved the headline numbers down, and both now
  corrected:
  - *The cohort.* The first fetch applied a per-publication download
    budget that took only 9 of publication 1's 60 plasma samples (8 cancer
    and 1 control) and reported that publication's external AUC as
    **0.875** from those nine. The cohort now carries all 52 of
    publication 1's labelled plasma samples, and its AUC is **0.708**
    [0.5148, 0.9012]. The held-out cohort is 322 samples (300 cancer, 22
    controls), and the fetcher gained a `--skip-existing` flag so a
    re-run only pays for the samples it is missing.
  - *The harmonisation.* `scripts/external_validation_finaledb.py`
    documents "per-study z-score harmonization, each publication
    normalized by its own feature statistics" and claims to be
    "identical to the LOSO benchmark" -- but it z-scored the held-out
    cohort as a **single pool**. With 239 case-only publication-9 samples
    in that pool, publications 1 and 7 were scored against publication 9's
    mean and variance. The harmonisation is now per study on the training
    side and per publication on the held-out side, as documented, and the
    artifact records all three harmonisations under
    `harmonization_sensitivity` because the difference is not small.
  The corrected numbers: publication 7 (Sun 2019, whole-genome) **0.9444**
  [0.8731, 1.0000], publication 1 (Snyder 2016, whole-genome) **0.708**
  [0.5148, 0.9012], pooled over the publications carrying both classes
  **0.7385** [0.6281, 0.8488] on n=83, and the case-only publication 9
  as sensitivity **0.6569** at the training-derived threshold 0.9766. The
  previous 0.9915 / 0.8819 are gone, and with them the claim that the
  assay platform was the only binding constraint: transfer between
  whole-genome studies is real but far from uniform (0.9444 against
  0.708), and the whole-exome publication transfers only partly rather
  than not at all. The manuscript, the abstract, the README, MODEL.md,
  CITATION.cff, the landing page and the readiness documents have been
  updated to the corrected numbers, and the drift guard now covers the
  per-publication and pooled external figures.
  The held-out cohort is also now demonstrably the **complete set**: of
  the eight studies FinaleDB publishes, the three that are not plasma
  cancer studies are excluded for properties of the data (publication 3 is
  urine, publication 4 has no disease labels, publication 5 has no
  plasma seqruns at all), so publications 1, 7 and 9 are every plasma
  cfDNA study FinaleDB serves that the model never trained on.
- **`import src.methylation_gnn` needed torch, which silenced the whole
  "Core tests" CI job.** The package imported the model, the trainer and
  the inference module eagerly, and those subclass `torch.nn.Module` at
  import time — so the package raised in any environment without torch.
  The "Core tests" job installs only numpy/scipy/scikit-learn/pandas/
  matplotlib/seaborn/pytest, so a test file that imported the package
  failed at **collection**, and pytest aborted the run: zero tests ran.
  This is the same class of defect `src/foundation` had. The
  torch-dependent names are now resolved lazily (PEP 562), the
  torch-free modules (`graph_builder`, `config`, `integration`, `data`,
  `real_data`) import eagerly as before, and asking for a torch-dependent
  name without torch raises an ImportError that names the dependency
  instead of "'NoneType' object has no attribute 'Module'".
  `src/methylation_gnn/__init__.py`, `src/methylation_gnn/integration.py`,
  `src/methylation_gnn/gnn_model.py`,
  `test/test_methylation_gnn_real_data.py`.
- **The manuscript conflated two different locus sets.** "At the 1,550
  CpGs that both arms cover ... over 103,863 CpGs" mixed two numbers that
  come from two different tests. The 1,550 are the *most widely covered*
  loci — the pool the sample-level shared-locus AUC is computed on, and
  the pool the channel script falls back to when too few loci reach its
  80% coverage threshold (only 16 do). The 103,863 are the loci where
  *both* arms have coverage, each tested on the samples that cover it,
  and they are what the per-CpG median difference of exactly 0.0 is
  measured over. The two sets are not the same, and the 1,550 loci are
  not all covered by both arms. Corrected in the preprint, the methods
  paper, the markdown twin, README, MODEL, REVIEWERS, the readiness doc,
  the landing page and the changelog.
- **The submission PDF's metadata was stale.** The PDF is 8 pages, not
  the 7 three documents claimed, and 264 KB, not 261 KB — the
  dataset-naming edit pushed the references onto an eighth page. The
  PDF has been rebuilt from the corrected `paper.tex`.
- **The bioRxiv upload form quoted a stale abstract length** (2905
  against the manuscript's 2897). `scripts/check_biorxiv_form.py` now
  fails if the form and the manuscript disagree, and a test asserts the
  changelog states the current length.
- **The methylation channel's shared-locus number is not reproducible, and
  the cause is upstream.** FinaleMe's HMM training is not deterministic: on
  byte-identical decoder inputs the trained model differs between runs,
  which flips 16–20 of ~51,000 CpG calls per sample, and the shared-locus
  ("common CpG set") AUC moves with it — 0.8034 / 0.8120 / 0.812 /
  0.8162 / 0.8291 over five runs of the same cohort. Every headline
  number was unaffected: the decoded-β AUC (0.9444), the covered-CpG
  baseline (0.9444), the observations-per-CpG baseline (0.9444), the
  depth-matched pair (0.9444 / 0.8034) and the per-CpG median difference
  (exactly 0.0 over 103,863 CpGs, permutation p = 1.0) were identical on
  every run. The shared-locus row is now reported as a range in the
  documents that quote it, and the artifact carries a
  `reproducibility_note` saying so. A secondary order-dependence in the
  scoring code — the shared loci were read straight out of a `set`, so the
  float summation behind `np.mean` depended on `PYTHONHASHSEED` — was
  fixed at the same time: the loci are now read in sorted order, and two
  hash seeds on the same decoded files return the same value.
  `scripts/methylation_cohort_channel.py`,
  `test/test_methylation_hashseed_stability.py`.
- **The external-validation artifact predated the PCA-seeding fix.**
  `results/external_validation_finaledb.json` was generated before the
  PCA was seeded and was never regenerated, so the training-derived
  99%-specificity threshold it recorded (0.9887) came from an unseeded
  run. The seeded pipeline gives **0.9766**. The artifact, the narrative
  and the two numbers in `paper/METHODS_PAPER.md` §3.2.2 have been
  corrected, the threshold is now quoted in `docs/EXTERNAL_VALIDATION.md`,
  and both numbers are on the quotable-number list so the drift guard
  covers them. (The external AUCs themselves were superseded later the
  same day, when the held-out cohort was enlarged and the harmonisation
  was corrected -- see the entry above.)
- **`--include-screening` crashed the per-cancer writer.** `SCREENING_SPEC_GRID`
  was defined with a trailing comma, which made it a one-element tuple
  *containing* the grid rather than the grid. The per-cancer standalone
  writer then passed that tuple where a float specificity was expected and
  died with `TypeError: unsupported operand type(s) for -: 'float' and
  'tuple'` — an error naming neither the flag nor the grid. It broke exactly
  the combination the reproduction driver needs (`--include-screening` +
  `--out-per-cancer-json`). The grid is flat again, the normaliser now
  rejects a nested grid with a message that names both, and the artifact's
  own `provenance.specificities` reports the grid that was actually used
  instead of always claiming the legacy three.
  `scripts/cross_study_finallydb.py`, `test/test_screening_spec_grid.py`.
- **The reproduction driver could overwrite a published artifact.**
  `cross_study_finallydb.py` defaults `--out-per-cancer-json` to
  `results/per_cancer_sens_at_spec.json`, which belongs to the GC-corrected
  run. The driver ran the legacy (no-GC) sweep without naming that flag, so
  the legacy run overwrote the committed GC-corrected artifact with legacy
  numbers (BRCA 0.9738 → 0.9794) — a silent drift of a number the paper
  quotes. Every published-path output flag is now named explicitly on every
  invocation, and a test walks each script's argparse defaults and fails if
  the driver leaves one unset.
  `paper/REPRODUCE.sh`, `test/test_paper_reproduce_driver.py`.
- **The benchmark is now reproducible.** The cross-study benchmark fitted PCA
  without `random_state`. sklearn picks the randomised solver when
  `n_components < 0.8 * min(n_samples, n_features)` — true for every fold
  here — and that solver is seeded from `random_state`, so re-running the
  benchmark produced a slightly different number every time (one
  publication's AUC moved 0.9789 → 0.9821 between two runs of the same
  command). Four call sites are now seeded:
  `scripts/cross_study_finallydb.py`, `src/fragmentomics/decision_curve_cli.py`
  (which also fitted the PCA twice per fold), `src/fragmentomics/train_tumor_naive.py`
  and `src/fragmentomics/fusion_ablation.py`.
  `test/test_benchmark_reproducibility.py` installs an AST guard that fails
  on any unseeded `PCA(...)` in `scripts/` or `src/`, plus a behavioural test
  that requires two runs of the fold fit to agree exactly and a different
  seed to still give a different answer.
- The FinaleDB readiness probe reported the S3 bucket as "private" because it
  probed a single inaccessible key; the bucket is partially public and the
  fragment objects are reachable.
- The foundation smoke's label-permutation control was a no-op — it permuted
  index sets and reassigned the same values, so it reproduced `y_true`
  exactly. The corrected control's null on the paired design is 0.4063 ± 0.1143,
  not 0.5, and is now measured rather than assumed.
- `scripts/finaleme_pipeline.py` invoked a FinaleMe class and CLI flags that
  do not exist in the released tool.
- `scripts/ultraearly_readiness.py` never put the repo root on `sys.path`, so
  the stage-breakdown check failed with "No module named 'src'" and the
  readiness CI job had been red since October.
- `src/foundation/__init__.py` eagerly imported torch, so a collection error
  in any test file aborted the whole "Core tests" job — zero tests ran.
- **Neither manuscript had an acknowledgements section, and both target
  journals expect one.** PLOS Computational Biology and Bioinformatics
  Advances ask for it, so its absence was a submission blocker that the
  repository's own journal checklist had carried as open for months.
  Both manuscripts now have one — `paper/paper.tex` and
  `paper/METHODS_PAPER.md` — thanking the public data providers in the
  wording the JOSS manuscript already used (`paper.md`). What stays the
  author's decision is whether to add a disclosure of the AI-assisted
  audits: PLOS's Ethical Publishing Practice requires AI contributions
  to be reported with the tool names, how they were used, how their
  output was validated and which parts of the work they touched, and
  bioRxiv's FAQ says such use "should be detailed in manuscripts". Two
  ready-to-paste variants sit in the local, gitignored checklist.
- **`CITATION.cff` carried a DOI that resolves to nothing.** The
  placeholder `10.5281/zenodo.to-be-assigned-on-first-release` was
  rendered by GitHub's "Cite this repository" box as a link to a
  record that does not exist, and its "on-first-release" wording had
  become false — the v2.2.0 release was a release and got no DOI
  either. The `doi:` key is now absent until a real one is minted, and
  `ZENODO_SETUP.md` says to add it rather than substitute it.
- **The Zenodo integration was never enabled, and the repository did not
  say so.** The Zenodo API returns zero records for this repository, so
  the v2.2.0 release (2026-08-11) was never archived and carries no
  DOI. A release published with the integration off gets a GitHub
  release and no DOI, so `ZENODO_SETUP.md` now states the verified
  state, gives the one-line query that proves it, and puts "enable the
  toggle, verify, then publish" in front of the tag step.
- **bioRxiv's affiliation requirement is a registration gate, not a
  formality.** Its submission guide asks authors to "supply an
  affiliation so there is an entity providing oversight we can
  contact", and openRxiv's 2026-10-20 statement repeats it. The
  manuscript and `CITATION.cff` declare "Independent Researcher", which
  is not an entity — so the ORCID/affiliation inconsistency the
  checklist already flagged sits on the critical path of the upload,
  and is now documented with its primary sources.
- **The author's email address was in the public tree.** The April 2026
  v1.0 draft (`paper/deepcatch_final.tex`, deprecated since and marked
  "do not use") carried it in the author block and the abstract's
  contact line. The current tree no longer carries it — the history
  still does, and a public history cannot be taken back. A new guard,
  `test/test_public_tree_has_no_personal_contact.py`, keeps it out: the
  rule is about the *kind* of address (a consumer mailbox provider is
  a personal mailbox) rather than the address itself, because writing
  the address into the test would put it back into the tree the test
  exists to protect. Institutional contacts are left alone — the FLARE
  provider's address is how a collaborator requests the data, and
  `deepcatch+sponsors@` is a role alias.
- **The suite's size was stated four different ways, and none of them
  was right.** The English README said "685 collected" next to a
  breakdown that summed to 659, the Chinese README said "659
  collected" and "599 passed", and the two tree comments said 43 and
  42 test files holding 646 and 622 tests. Measured at HEAD on 2026-11-17 (commit `2f8f68b`): **873
  tests** (687 core + 186 deep-learning), the fast-path gate collects
  **688** and runs **652 passed + 23 skipped + 13 deselected**, `test/`
  holds 45 test files and 645 tests, `src/` discovery still collects
  228. Every document that states a count now states the measured one.
  `docs/PORTFOLIO_ROADMAP.md` also claimed "4 CI workflows green";
  there are three workflow files and ten jobs.
- **The methods manuscript offered two checkpoint files the repository does
  not contain.** Its Availability section listed
  `checkpoints/foundation_pretrained_finaledb_PRODUCTION.pt` and
  `checkpoints/foundation_pretrained_SYNTHETIC_v0.pt` under
  "**Pretrained checkpoints:**" as though they shipped with the
  repository. There is no `checkpoints/` directory at all — the only model
  file the repository carries is `model/motif_model_checkpoint.pt` — so a
  reviewer following the Availability section found nothing there, which
  is the same defect as the Zenodo placeholder DOI this repository has
  already removed. The checkpoints are regenerated by
  `scripts/pretrain_production_finaledb.py`, and **no reported number
  depends on them**: the encoder behind the §3.1 fusion comparison is
  trained in-run with `pretrained=False`, so §3 reproduces from a clean
  checkout. The Availability section now says exactly that, and
  `test/test_manuscript_availability_claims.py` keeps it that way.
- **RESULTS.md's test-status table was three generations stale.** It said
  "28 tests in `test/`" while the suite collected 645, "6/6 jobs green"
  when there are ten, and the note beneath it described a README badge
  reading "228/228" that no longer existed. The table now states the
  measured numbers — **650** in `test/`, **43** in
  `src/foundation/test_integration.py`, **878** across `pytest src test`,
  **10** jobs across 3 workflows, and the pipeline repository's **126**
  tests measured in an isolated worktree at its HEAD `eb1529e` — and is
  marked as repo state rather than a research result, because the
  research figures in Sections 1-7 remain the 2026-08-24 snapshot the
  banner describes. The citation block pointed at v2.2.0 under the old
  title and now matches `MODEL.md`'s entry at v2.3.0. Two claims that
  had become false were corrected: the deep-learning modules are no
  longer "smoke-tested only" (the methylation channel runs end to end on
  real public fragments and is reported as a null, the GNN loads real
  loci, and the fusion layer is benchmarked on real data), and the
  methylation channel is no longer an "active extension project" whose
  answer was expected in Q1 2027 — it has been measured, and the answer
  is that the reachable library measures depth rather than methylation.
  Sections 11 and 12 were also out of order.
- **Two more count claims were unguarded and are now pinned.** The
  README's "Full `src/` discovery" row and RESULTS.md's test-status row
  stated numbers that no check covered, so either could drift silently.
  Both are now compared against a real collection, and the CI job count
  in RESULTS.md against the workflow files.
- **Twenty-seven scripts hardcoded one machine's home directory.** Every
  script that needs the FinaleDB feature cache, the multi-class labels, the
  pre-trained checkpoints or the FinaleMe installation pointed at
  `/Users/hermes/...`. Those paths do not exist for a reader, and several
  had stopped existing for the author too: the repository had moved, so
  `ROOT = Path("/Users/hermes/deepcatch")` in six CADD scripts, the two
  `validation/cfdna/` scripts and a handful of defaults were pointing at a
  directory that was not there — broken for everyone, not just for a
  reader. All of them now resolve through one module,
  `scripts/_paths.py`, which looks the sibling pipeline up next to this
  repository, then in the home directory, with the environment variables
  overriding both. Every resolved path is byte-for-byte the path that
  worked before, except the repository root, which now points at the
  repository. The seven test files that carried the same paths — the
  skip-guards that decide whether the sibling-dependent tests run or skip
  — were migrated the same way, so a reader who clones the sibling
  repository into their home directory gets those tests to run rather
  than skip.
- **The reproduction driver and the demo scripts had the same problem.**
  `paper/REPRODUCE.sh` defaulted its feature, labels and sister-pipeline
  paths to `/Users/hermes/...`, so a reader who followed the driver's own
  instruction — clone the sibling repository *next to* this one — and ran
  it hit paths that do not exist on their machine. The defaults are now
  derived from the repository's own location. The same goes for the three
  recorded demo scripts under `docs/demo/terminal/` and for
  `scripts/reproduce_all.sh`.
- **The driver never said where the missing feature cache comes from.**
  The extracted FinaleDB features are in *neither* repository: the
  pipeline repository gitignores `data/features/` (~600 MB for 627
  samples) and `data/raw/` (~100 GB), because both are rebuilt from the
  public FinaleDB API. So "set DEEPCATCH_FEATURES_DIR to the extracted
  FinaleDB features" left the reader hunting for them. The preflight now
  says which repository does not have them, how to build them (`python
  run_cross_study.py --parallel 8 --max-mb 500` in the pipeline
  checkout) and where to point the variable; the methods manuscript's
  Availability section says the same, and `paper/REPRODUCE.md` documents
  the sibling-relative defaults and the one command that produces the
  cache.
- **The paths a reader is told to use are now guarded.**
  `test/test_availability_claims.py` requires that a named checkpoint
  either exists or sits in a paragraph that says it is not distributed,
  that **no tracked script** points at a home directory (a container's
  `/home/node` is not one — it is part of the image), and that the
  missing-cache message names the remedy rather than only the environment
  variable.
- **Twenty documents handed the reader another machine's path.** The
  copy-paste commands in the documentation invoked one machine's
  virtualenv by absolute path — `env -u PYTHONPATH
  /Users/hermes/deepcatch/.venv/bin/python` — including
  `docs/COLLABORATOR_QUICKSTART.md` and
  `docs/COLLABORATOR_DATA_INTERFACE.md`, which are the entry points for
  the wet-lab collaborators this project is recruiting. A reader who
  pasted one got "no such file or directory" and no clue what to do
  instead. The commands are now relative to the repository, the sibling
  pipeline is written as `../cfdna-fragmentomics-pipeline`, and the
  local caches as `~/.cache/…`. Dated records are left alone: the
  changelog, the audit reports and the generated run reports name the
  machine they were produced on, which is the point of a record.
  `test/test_availability_claims.py` checks the documents as well as the
  scripts.
- **The README's quick start could not work, because it never said where
  the data comes from.** It told the reader to run the cross-study
  benchmark — the headline number — and to validate the install with
  `./.venv/bin/python`, but its installation section created neither the
  virtualenv nor the companion repository, and never mentioned that the
  feature cache is in *neither* repository. `USAGE.md` had the correct
  sequence; the README, which is the front door, did not. Both READMEs
  now install the companion pipeline first, build the cache with
  `run_cross_study.py`, create the virtualenv, and say which artifacts
  come from where. A fresh clone of the public repository was checked
  against this: every file the instructions name is present in it.
- **The arXiv route had no source bundle, and a bundle made by hand would
  have compiled with three missing figures.** arXiv takes a LaTeX source
  archive, not a PDF, and the manuscript reaches outside the repository
  for three figures — so copying `paper/paper.tex` alone produces an
  archive whose `\includegraphics` paths do not resolve, and the
  missing figures are invisible until a reader complains.
  `scripts/make_arxiv_bundle.py` flattens the figures next to the
  manuscript, writes `dist/deepcatch_v2_3_0.tar.gz`, and with
  `--verify` compiles the archive standalone and compares it with the
  committed PDF — 8 pages, the same. This is also the fallback that
  needs no institutional affiliation, which is the field bioRxiv's
  registration asks for. A guard now checks that every figure the
  manuscript includes is in the repository.
- **The collaborator path did not work, and nothing had ever run it.**
  The quick-start's optional third step — merge with the open-data
  labels and run the cross-study benchmark — failed with "Found array
  with 0 sample(s)", and three separate defects sat behind that:
  * The adapter passed the *labels'* directory as the benchmark's
    features directory. The pipeline repository keeps its labels at the
    top level and its feature cache under `data/features/`, so the
    loader found no feature files at all.
  * The benchmark reads the FSD channel from `<sample>.fsd.json`, while
    the collaborator interface asks for `<sample>.fsd_histogram.npy` — so
    a cohort that followed the documentation exactly was invisible to the
    benchmark, which drops any sample whose FSD it cannot read. The
    adapter now derives the `.json` from the `.npy`, so the converted
    cohort is directly consumable.
  * The run wrote the benchmark document and the per-cancer artifact to
    their **published** paths, so a collaborator's optional run replaced
    the manuscript's numbers with a single-publication result. Both
    outputs now go to the adapter's own directory.
  The step also had no test at all — the test module's docstring
  claimed it was "smoke-tested with `--quick` synthetic data" and
  nothing exercised it. There is now one, and it runs the whole step on
  a synthetic cohort and asserts that the repository's published files
  come out byte-identical.
  The merged run covers the open-data publications only: the benchmark
  selects publications from the FinaleDB registry, so a study with no
  FinaleDB publication id is dropped from it. The adapter says so in
  its report and the quick-start now says it too, instead of implying
  that the local cohort joins the benchmark.
  `results/local_cohort/` is now gitignored: the adapter's output
  symlinks into a collaborator's own data files and its manifest names
  their lab, contact and IRB number.
  A fourth defect surfaced in CI, where the sibling checkout is absent:
  the GC-corrected path of the cross-study benchmark imported the
  sibling's loader at module level, so the whole path died with a
  `ModuleNotFoundError` naming a module the reader has never heard of.
  It now falls back to the repo-local implementation, which is
  line-for-line identical to the sibling's — verified bit-for-bit on
  the same cohort. The per-study harmoniser still comes from the
  sibling, which is a documented prerequisite, and the adapter now says
  so plainly instead of letting it fail with a traceback.
- **The JOSS manuscript quoted two figures that no guard pinned.**
  `paper.md` is the paper a JOSS reviewer reads, and it quotes 0.708 (the
  second held-out publication) and 0.8731 (the lower bound of the first
  one's DeLong interval). Both are pinned for the methods paper and for
  the READMEs — but not for `paper.md`, and the interval's lower bound
  was pinned nowhere at all, so a document could carry a stale interval
  and nothing would notice. Every document that quotes either figure is
  now named, `paper.md` included.
- **The GC-corrected pooled row's standard deviation was unpinned.** The
  row quotes "0.9684 ± 0.0027" and only the AUC was pinned, so the std
  could drift. The two runs' stds render differently (0.0027 vs
  0.0013), so the row check now requires the GC pair and forbids the
  legacy pair, and a row that mixed the two runs fails. Verified by
  breaking it: a row with the GC AUC and the legacy std turns the
  guard red.
- **Twenty-one documents quoted a pinned figure without being named for
  it.** The quotable-number list names the documents that must quote each
  figure, and the guard checks those documents — so a document that
  quotes a figure but is not named is a copy that can drift silently.
  An audit that scanned every tracked document with the guard's own
  matcher found 21 of them, among them the preprint's own abstract
  (0.7385), the JOSS manuscript, the landing page and the reproduce
  guide. All are named now: 26 numeric entries gained their missing
  documents and 32 label-addressed entries gained rows, so every copy of
  a benchmark figure is checked.
  One collision needed the mechanism that already exists for it:
  `docs/ALPHAMISSENSE_REAL_LLR.md` quotes 0.9785 as the CADD Top-K=200
  AUC while also quoting the with-motifs pooled AUC, so it is allowed to
  carry that scoped value, exactly as `results/README.md` is allowed to
  carry 0.9915.
- **The installation instructions had three small mismatches.** The
  Dockerfile's version label still read `1.0.0` while the repository is
  at 2.3.0; the Dockerfile's header told the reader to build an image
  called `deepcatch-validation:latest` while the README said
  `deepcatch:latest`; and the README presented the image as "Docker:"
  without saying that it runs the bioinformatics validation suite rather
  than the pipeline. It also never said how to import the library: the
  installed distribution is `deepcatch`, its modules are importable as
  `src.fragmentomics`, and the CLI entry points are installed as
  commands. Checked by building the wheel and installing it into a
  clean virtual environment: the wheel carries `src/` and `validation`,
  `import src.fragmentomics` works, and all three console scripts are
  present.
- **The API advertised a version the repository had left behind.** The
  OpenAPI metadata and the service's root response both carried a
  hardcoded `2.1.0` while the repository was at 2.3.0, and the clinical
  report carried the same stale string. A reader who runs the API —
  which the demo recording does — sees that version in `/openapi.json`
  and `/`, so it contradicts the code serving the request. The version is
  now read from the installed distribution's metadata, or from
  `pyproject.toml` in a source checkout (`src/fragmentomics/version.py`),
  and a guard fails the build if it is hardcoded again.
### Changed

- **The benchmark artifacts were regenerated from the seeded pipeline**, and every
  document now quotes that one run. The committed set was internally
  inconsistent before this: `results/cross_study_finallydb.json` came from a
  PCA-200 run (pooled 0.9747) while `docs/CROSS_STUDY_BENCHMARK.md` and
  `results/per_cancer_sens_at_spec.json` came from a PCA-20 run (pooled
  0.9225), and the paper quoted numbers from both. The canonical numbers are
  now: **pooled harmonized 0.9684 ± 0.0027** with GC correction (the
  headline) and **0.9770 ± 0.0013** legacy without it — a GC-axis effect of
  −0.0086, the same finding as before, now measured on one reproducible
  footing. Per-cancer, sens@spec, the true-confound control and the
  shuffled-label null were regenerated from the same runs
  (`scripts/benchmark_numbers.py` prints all of them).
- **The fusion ablation was re-run from this repository, with the labels/study
  columns resolved from the header.** It had never run here before: the labels
  loader raised on the canonical 4-column `labels_multiclass.tsv`, and behind
  that lay a second bug — the study column was read positionally, so every
  sample was assigned to a "study" called cancer or control, the per-study
  harmonisation removed the signal it was meant to isolate, and the pooled
  tumor-naive AUC came out at 0.4915 (chance). The corrected, seeded run
  reproduces the published numbers: tumor-naive **0.9740 ± 0.0013**, naive
  average **0.9884 ± 0.0010** (paired over 10 seeds: +0.0144, t = 54.50,
  positive on every seed), LR fusion 0.9884 ± 0.0009, isotonic variant
  0.9849 ± 0.0014 (it regresses on every seed, as before). The preprint
  abstract now quotes these and states that the fused mutation channel is a
  calibrated synthetic proxy rather than the real panel LLR.
  Artifact: `results/fusion_ablation_isotonic.json`.
- **The leave-one-study-out artifact was regenerated and reproduced itself.**
  Re-running `scripts/cross_study_loso.py` against the seeded benchmark
  changed nothing but the timestamp and a stale note (the note said the
  headline benchmark's PCA "is unseeded"; it was not any more) -- every
  transfer number came back identical: jiang -> cristiano 0.6805,
  cristiano -> jiang 0.9361, in-domain 0.9789 / 0.9690. That is the
  cleanest available evidence that the pipeline is now deterministic.
- **A test now keeps the manuscript and the artifacts in step.**
  `test/test_paper_numbers_match_artifacts.py` reads the headline
  numbers out of the committed JSON and requires the documents that cite
  them to contain them, so regenerating an artifact without updating the
  prose fails the build. It caught one gap immediately: the preprint
  quoted the single-type transfer direction (0.6805) but not the reverse
  (0.9361), which the abstract now states. A second check fails if a
  *superseded* figure reappears in a current-facing document. The
  quotable-number list lives once, in `scripts/benchmark_numbers.py`,
  which prints every quoted figure with its artifact and which the test
  imports, so the test and the printer cannot disagree.
- **The figures were showing the legacy benchmark.** `scripts/plot_figures.py`
  read `results/cross_study_finallydb.json` (the no-GC artifact, pooled AUC
  0.9770) while the manuscript quotes the GC-corrected 0.9684 -- so Figure 1
  in the submission PDF plotted a different curve from the one the text
  describes. The script now reads the headline artifact and falls back to
  the legacy one only when it is absent; the three affected figures were
  regenerated and the PDF rebuilt. The paper-number guard now also
  asserts which artifact the figure script reads, so the same drift
  cannot come back through the images.
- **The text submitted to bioRxiv was not the paper.**
  `docs/PREPRINT_ABSTRACT.md` — the document `docs/PATH_TO_IMPACT.md`
  tells the author to submit — was written separately and had drifted:
  it quoted an older abstract (panel AUC 0.922 instead of 0.921,
  Sens@95% 0.600 instead of 0.770, the Fisher score 0.849 instead of
  0.834), carried none of the external-validation or
  leave-one-study-out results, had an older title, and named
  "Royce et al." on a single-author paper. The abstract and the PDF
  would have been different papers. The document is now generated from
  `paper/paper.tex` by `scripts/generate_preprint_abstract.py`, with the
  LaTeX rendered to the plain text bioRxiv's field accepts, and the
  generator's vocabulary is closed: an unknown command raises rather
  than silently dropping a symbol. A test fails the build if the
  committed document is not what the generator produces.
  `scripts/generate_preprint_abstract.py`,
  `test/test_preprint_abstract_generator.py`,
  `docs/PREPRINT_ABSTRACT.md`.
- **The abstract fitted bioRxiv's character limit again.** It grew with the
  v2.3.0 results to 3119 plain-text characters against bioRxiv's 3000
  limit, so the upload would have been refused; it is now 2944 with every
  number intact. A test fails the build if the abstract exceeds 3000
  characters, or creeps within 50 of the limit, and
  `scripts/check_biorxiv_form.py` fails if the upload form quotes a
  different length than the manuscript actually has. The length is
  measured on the text that is actually pasted — the abstract rendered
  out of its LaTeX, paragraph breaks included — rather than on a
  normalisation that deleted the mathematics and so counted a string
  nobody would submit.
- **Eight tests that no workflow ever ran now run in CI.**
  `test/test_foundation_smoke.py` needs torch, so the core job skipped
  every test in it, and the deep-learning job does not collect `test/`
  -- so its checks (the LR baseline must beat the naive average, the
  foundation must stay inside the LR band, and the pipeline must not
  fall back to synthetic data when no cache is present) were never
  executed anywhere. The deep-learning job now runs that file, and the
  seven of its tests that use the default invocation share one smoke
  run through a module-scoped fixture instead of each repeating the
  ~27 s training run -- so the file costs 37 s rather than 3.5 minutes.
- **The drift guard now covers the collaborator-facing documents.** It
  checked the manuscript but not README.md, MODEL.md,
  ULTRA_EARLY_READINESS.md or the per-experiment write-ups -- the files a
  wet-lab collaborator reads before deciding whether to send us data.
  Those now have to quote the committed artifacts too, and the
  superseded-value sweep covers them as well.
- **The preprint's data-availability statement named the wrong datasets.**
  It listed TCGA-LUAD and FLARE but not FinaleDB -- which is where the
  cross-study benchmark (n=627) and the held-out external cohort
  (publications 1, 7, 9) come from, i.e. the paper's headline numbers.
  It now names every source, states that no patient-identifiable data is
  redistributed, and records that the external cohort needs no IRB. The
  manuscript also gains the standard author-contributions, funding and
  competing-interests sections that life-sciences journals require.
- The readiness gate is artifact-driven and now passes; all eight CI jobs are
  green.
- README, MODEL.md and the manuscript state the external and leave-one-study-out
  numbers alongside the pooled one, and describe the methylation channel as
  *extraction on real data, not yet a validated feature*.
- `USAGE.md` pointed at `scripts/honest_benchmark.py`, which does not exist in
  this repository; it now gives this repo's benchmark command and its expected
  output.

## [2.2.0] — 2026-08-21

Panel-based ultra-sensitive ctDNA detection benchmark; tumor-naive
fragmentomics channel; DeLong CIs; decision curve; AUC gate; MODEL.md.
