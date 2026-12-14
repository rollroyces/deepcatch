# The Stage-Stratified Evaluation Gate

**Module:** `src/stage_benchmark.py` · **CLI:** `scripts/stage_benchmark.py`
**Tests:** `test/test_stage_benchmark.py` (45 collected)
**Schema:** `deepcatch.stage_benchmark.v1`

---

## 1. Why this exists

An ultra-early detection claim rests on one number: **sensitivity for
Stage I disease at a specificity a screening programme can tolerate.**
Before this gate, that number was not available in one place. It was
spread across four readiness documents, each measuring a different
cohort with a different bucket convention:

| Document | Cohort | Stage convention | Result |
|---|---|---|---|
| `ULTRA_EARLY_READINESS.md` §1.3 | FinaleDB 6+8 | none | no stage labels at all |
| `results/methylation_cohort_geo_gse124600.json` | GSE124600 (142 cancer / 132 control plasma samples, recorded in `results/geo_gse124600_cohort.json`) | `Stage_I`, `Stage_II`, `Stage_III`, `Stage_IV` | count signal, no stage trend |
| `results/external_cohort_zenodo_phts.json` | PHTS | stage 0-3 | flat, at chance |
| `results/external_cohort_zenodo_sauna.json` | SAUNA | tumour fraction | gradient, n=9 |

A reviewer could not see "what is DeepCatch's Stage I sensitivity at 99%
specificity" without reading all four and reconciling the conventions
themselves. This gate puts every cohort on one axis and produces one
artifact per cohort plus one aggregate.

It does **not** replace the existing `stage_breakdown` block in
`per_cancer_sens_at_spec.py`. That block answers a narrower question —
Stage I vs everything-else — and is preserved for backward
compatibility. This gate reports the full ordinal breakdown.

---

## 2. What it measures

For every cohort, one JSON artifact containing:

1. **Per-stage rows** — Stage 0, I, II, III, IV and UNKNOWN. Each row
   evaluates that stage's cancers against the **cohort's full healthy
   arm**, so sens@spec is comparable across rows. Every row carries an
   AUC with a DeLong 95% CI and a **verdict derived from that CI**, not
   from the point estimate.
2. **`stage_label_coverage`** — the mandatory honesty field: how many
   cancer samples actually carry a resolvable stage, per-bucket counts,
   and the raw tokens that failed to parse. A cohort that is 30%
   annotated cannot support a Stage I claim, and the artifact says so
   numerically.
3. **`monotonicity`** — Spearman rho of score against ordinal stage
   within the cancer arm. A positive rho means the score rises with
   stage, i.e. the model is reading **tumour burden**. That is a
   limitation for early detection, not a virtue: a burden reader can
   look strong on advanced disease and sit at chance on Stage I.
4. **`headline`** — the one number a collaborator asks for: Stage I
   sensitivity at the canonical specificity, with its CI, n, AUC and
   verdict.

### Verdicts

| Verdict | Meaning |
|---|---|
| `separated` | AUC CI excludes 0.5; score rises with cancer |
| `separated_inverse` | AUC CI excludes 0.5; score falls with cancer |
| `null` | AUC CI includes 0.5 — no separation from controls |
| `insufficient_data` | fewer than `MIN_POSITIVES_FOR_CI` (5) positives |

CI-based classification is deliberate. A point estimate of 0.62 with a
CI of [0.45, 0.79] is not evidence of detection, and a benchmark that
reports it as one is how nulls become headlines.

---

## 3. Coercion rules

Raw stage strings are normalised (upper-cased, separators stripped,
`STAGE` dropped, anything after the last `:` kept) and then matched
against an **exact token set**:

| Bucket | Example tokens |
|---|---|
| `0` | `0`, `0A`, `Tis`, `CIS`, `in situ` |
| `I` | `I`, `1`, `IA`, `IB`, `T1`, `T1b` |
| `II` | `II`, `2`, `IIA`, `2B`, `T2` |
| `III` | `III`, `3`, `IIIA`, `IIIB`, `T3` |
| `IV` | `IV`, `4`, `IVA`, `4B`, `T4` |
| `UNKNOWN` | `NA`, `?`, empty, `None`, and any unparseable token |

Matching is exact rather than prefix-based on purpose: a prefix parser
reads `III` as `II`, and stage misclassification in the early bucket is
the one error this gate cannot tolerate.

Stage 0 is kept as its own bucket rather than collapsed into Stage I.
In-situ disease is the earliest signal a screening assay can hope to
see, and folding it into Stage I hides exactly the distinction the
gate exists to measure.

**Unrecognised tokens are recorded, not silently re-labelled.** This is
stricter than `_coerce_stage` in `per_cancer_sens_at_spec.py`, which
maps anything unrecognised to `LATE` so that a parsing failure can never
inflate an early-detection claim. Both behaviours are defensible for
their purpose; this gate reports `unrecognised_tokens` and a coverage
fraction so the cost of the strict reading is visible rather than
implied.

---

## 4. Usage

### Score one cohort

The TSV needs `sample_id`, `score`, `y` and `stage`. `cancer_label` and
`study` are accepted and ignored. A TSV without a `stage` column is
rejected — a cohort that cannot be staged cannot enter the stage gate.

```bash
python scripts/stage_benchmark.py \
    --scores-tsv results/gse124600_scores.tsv \
    --cohort-name gse124600 \
    --out results/stage_benchmark_gse124600.json
```

The console summary prints one line per stage plus the headline. This is
the shape of that output, captured from the synthetic smoke run (not a
cohort result — see §6):

```
cohort=synthetic  n=315  cancer=115  healthy=200  stage coverage=91.3%
   stage     n    AUC  sens@99           95% CI  verdict
       0    10  0.475    0.000   [0.000, 0.308]  null
       I    30  0.581    0.067   [0.000, 0.139]  null
      II    30  0.693    0.133   [0.021, 0.245]  separated
     III    20  0.811    0.150   [0.010, 0.290]  separated
      IV    15  0.806    0.200   [0.017, 0.383]  separated
 UNKNOWN    10  0.854    0.200   [0.000, 0.409]  separated

Stage I sens@99.0% = 6.7% (n=30, verdict=null)
unrecognised stage tokens (mapped to UNKNOWN): 'GRADE 3'
```

Note the shape: a burden reader separates on advanced stages and sits at
chance on Stage I. That is what the gate is for.

### Smoke test without data

```bash
python scripts/stage_benchmark.py --synthetic --n 400
```

The fixture is a deliberate **burden reader**: stage means decay from
IV down to 0, so at the default effect scale Stage I sits at chance
while advanced stages separate. That is the failure mode the gate is
built to expose, and the smoke run demonstrates it.

### Aggregate across cohorts

```bash
python scripts/stage_benchmark.py \
    --aggregate results/stage_benchmark_*.json \
    --out results/stage_benchmark_summary.json \
    --out-md results/stage_benchmark_summary.md
```

The aggregate produces one table and one sentence:

The sentence has this form (values illustrated, not measured):

> Across N stage-annotated cohorts (M Stage I cancers in total), Stage I
> sensitivity at 99.0% specificity ranges X% to Y%; A cohorts show a CI
> excluding 0.5 and B show no separation from controls.

**It does not pool sensitivity across cohorts.** Cohorts differ in
class balance, stage mix and assay; a sample-weighted pooled mean would
look precise while being uninterpretable. The aggregate reports the
range and the per-cohort verdicts instead.

---

## 5. Artifact contract

The shape below is the schema; the values are illustrative and are not a
cohort result.

```jsonc
{
  "schema": "deepcatch.stage_benchmark.v1",
  "cohort": "example_cohort",
  "n_samples": 300, "n_cancer": 140, "n_healthy": 160,
  "stage_label_coverage": {
    "n_cancer": 140,
    "n_stage_annotated": 140,
    "covered_fraction": 1.0,
    "per_stage_counts": {"0": 0, "I": 40, "II": 50, "III": 40, "IV": 10, "UNKNOWN": 0},
    "unrecognised_tokens": [],
    "is_usable_for_stage_claim": true
  },
  "monotonicity": {"rho": 0.24, "p_value": 0.004, "n": 140, "available": true},
  "headline": {
    "stage": "I", "specificity": 0.99,
    "sensitivity": 0.10, "sensitivity_ci": [0.0, 0.231],
    "n_stage_i": 40, "auc": 0.713, "auc_ci": [0.58, 0.85],
    "verdict": "separated", "coverage": 1.0,
    "is_usable_for_stage_claim": true
  },
  "per_stage": {
    "I": {
      "stage": "I", "n": 200, "n_pos": 40, "n_neg": 160,
      "auc_mean": 0.713, "auc_ci": [0.58, 0.85],
      "sens_at_spec": {
        "0.99": {"sensitivity": 0.1, "ci_lo": 0.0, "ci_hi": 0.231,
                  "se": 0.055, "n_pos": 40, "n_neg": 160,
                  "ci_method": "delong_placement"}
      },
      "ppv_at_prevalence": {"prev_0.001": 0.02, ...},
      "verdict": "separated", "skipped": false
    }
  },
  "config": {"specificities": [...], "headline_specificity": 0.99, ...}
}
```

Every `sens_at_spec` block carries a **`ci_method`** field naming the
interval's provenance:

- `delong_placement` — the shared DeLong placement-value CI.
- `clopper_pearson_exact_degenerate_placement` — the placement variance
  collapsed to zero because every positive fell on one side of the
  threshold (sensitivity exactly 0 or 1). A zero-width interval would
  read as certainty about a proportion estimated from a handful of
  samples, so the exact binomial interval is substituted.

---

## 6. Current status

No cohort has been scored through this gate yet. The artifact for each
cohort is the next action, and the aggregate should replace the
scattered stage numbers in `ULTRA_EARLY_READINESS.md` §1.3 once it
exists.

The gate is deliberately data-free: it needs only a scores TSV with a
`stage` column, so any cohort that can be scored by
`per_cancer_sens_at_spec.py` can be scored here by adding that column.
