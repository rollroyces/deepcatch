# Federated evaluation specification

How a collaborator's cohort is scored so that the number is comparable
with every other number in this repository, and so that no patient-level
data has to leave the institution.

---

## 1. The principle

**The analysis runs on the collaborator's side.** The repository is a
versioned pipeline, not a data transfer: the collaborator checks out a
pinned commit, runs the same scripts on the same specification, and
returns **aggregate artifacts** — the same JSON schemas this repository
already commits. No patient-level data, no linkage table, and no specimen
identifier crosses the institution boundary.

That is what makes the study possible: a nodule-bearing cohort with a
12-month outcome is exactly the kind of material an institution will not
send to a stranger, and the analysis does not require it to.

## 2. The pinned commit

Run the commit named in the study agreement, and record it in the artifact
— not "latest", not "the current branch". A number without a commit is
not a number this repository can audit.

```
git checkout <the pinned commit>
git rev-parse HEAD          # goes into the artifact
```

## 3. What to run, in order

| step | command | what it produces |
|---|---|---|
| 1 | `python3 scripts/extract_features.py` (or the pipeline's own extractor) | the per-sample five-channel features |
| 2 | `python3 scripts/beachhead_evaluate.py --cohort <name> --out results/beachhead_arms.json` | the standard evaluator's output for every arm |
| 3 | `python3 scripts/beachhead_confound_stress.py --out results/beachhead_confound_stress.json` | the confounder arms on the same cohort |
| 4 | `python3 scripts/check_beachhead_criteria.py` | the decision criteria's arithmetic at the stated prevalence |
| 5 | `python3 scripts/verify_quoted_numbers.py` | the artifact's own numbers against the documents |

**Step 2 refuses to report anything** unless it first reproduces this
repository's committed headline on this repository's own cohort. That is
not ceremony: an evaluator that cannot reproduce the number it is being
compared with cannot be used to compare anything. If the check fails at
the collaborator's site, **stop and report that** — it means the
installation or the features differ, and every downstream number would be
worthless.

## 4. The controls that must accompany every run

A number without its controls is a claim, not a measurement.

| control | what it is | what a bad value means |
|---|---|---|
| **label permutation** (`src/foundation/label_control.py`) | the fold-wise permuted-label null | the score is a label proxy, not a signal |
| **shuffled cohort control** | the same pipeline with the classes swapped | the score separates the two *studies*, not the two *classes* |
| **QC-reference calibration** | each draw calibrated against the pooled QC plasma of its own batch | the delta carries the batch, not the patient |
| **depth** | the depth recorded per draw, and the depth-orthogonalised arm | the score is a library-depth artefact |

The label control is the repository's **single** null-control
implementation, and it is used by every arm in every artifact. It is not
re-implemented per cohort: a second implementation is a second definition
of "no signal".

## 5. The pre-registration — before the labels are read

Four things are fixed before the outcome labels are opened, and they are
written down with a date:

1. **the decision rule** — what the score is used for (the three-way
   management choice), and the operating point;
2. **the prevalence** the PPV and NPV are stated at. Not the cohort's own
   class balance: the cohort's balance is a property of the cohort and
   not of the population the product runs in;
3. **the threshold**, and the fact that it was chosen on the training
   folds and then applied to the held-out folds;
4. **the missing-data rule** — no imputation of a clinical input is
   allowed, because an arm with a missing input is refused rather than
   built.

The imaging and outcome calls are locked before any score is computed.
A study that reads the cfDNA result and then adjudicates the imaging has
measured the reader's expectation.

## 6. The artifact to return

The collaborator returns the two JSON files above, plus a small manifest:

```json
{
  "schema_version": "1.0",
  "commit": "<the pinned commit's sha>",
  "cohort": "<the cohort's name>",
  "n_patients": 0, "n_cases": 0, "n_controls": 0,
  "prevalence_stated_at": 0.2407,
  "evidence": "measured",
  "labels_locked_at": "<the date the outcome calls were locked>",
  "qc_reference_per_batch": ["batchA", "batchB"],
  "notes": "anything that deviates from the protocol, stated plainly"
}
```

The `evidence` field is not optional and is not decorative. It says
whether the numbers came from real specimens (`measured`) or from a
diluted or spiked mixture (`simulation`), so that a simulation cannot be
quoted as a measurement by anyone downstream. This repository's own
dilution and spike-in results carry that label for exactly this reason.

## 7. Size, and what a small cohort can and cannot support

The precision table in [`protocol/SAP.md`](protocol/SAP.md) gives the
half-width of the AUC's interval for a given number of cases and
controls. Two rules:

- **A pilot reports an interval, not a verdict.** The pilot's purpose is
  to establish feasibility, the specimen pipeline and the data quality.
- **The escalation rule is written down before the pilot is read out**,
  because a pilot that is read and then resized is no longer a pilot.

## 8. What comes back to the collaborator

- the arm-by-arm results, with the controls beside them;
- the calibration and the decision curve at the stated prevalence;
- the subgroup readouts (aetiology, Child-Pugh) with their intervals;
- **the negative results**, in full. A null is readable as "the data has
  no signal" rather than "the model does not transfer", and that
  distinction is worth more than a favourable headline.

Nothing here transfers patient-level data, and nothing here asks the
collaborator to trust the analysis: the pipeline, the protocol and every
number behind it are committed and open.
