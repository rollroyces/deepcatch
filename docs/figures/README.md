# DeepCatch validation figures

Four standard cfDNA validation figures, generated from existing JSON
artifacts. Pure plotting (no model re-runs, no recomputation of metrics).
Matplotlib only — no seaborn, no heavy deps.

Two further figures are **schematics** rather than plots: the
multi-modal encoder architecture and the validation protocol. Each is a
self-contained HTML file with an inline SVG, plus the PNG beside it for
the manuscript. They are drawn, not computed — every constant on them
is read out of the code they describe, and the HTML is the source of
truth (the PNG is its export).

## Files

| File | Description | Source JSON |
|---|---|---|
| `fig1_pooled_roc.png` | Pooled cross-study per-seed AUC strip plot + pooled sens@spec operating points (harmonized vs no_harmonize). No fabricated smooth ROC curve — the JSON stores per-seed AUC + sens@spec only, not the underlying `(y_true, y_score)` pair. | `results/cross_study_finallydb.json` (`pooled.harmonized`, `pooled.no_harmonize`, `cohort`) |
| `fig2_per_cancer_roc.png` | Per-cancer per-seed AUC distribution for the top-5 cancers by sample count (LUAD, BRCA, OV, PAAD, HCC_J). Mean ± std annotated; per-seed points jittered. | `results/cross_study_finallydb.json:per_cancer.{LUAD,BRCA,OV,PAAD,HCC_J}` |
| `fig3_calibration.png` | Operating-point curve (sens vs 1−spec) at the three stored spec points (0.95, 0.98, 0.99), with the chance diagonal for reference. **Not** a probability calibration curve — the LR scores are not calibrated probabilities; this is the same sens@spec grid as fig 1b plotted in ROC space. | `results/cross_study_finallydb.json:pooled.{harmonized,no_harmonize}.sens_at_spec_*` |
| `fig4_sens_operating_points.png` | Grouped bar chart of per-cancer sensitivity at spec ∈ {0.95, 0.98, 0.99} for the top-5 cancers. The three specificity levels are one hue in three shades, because specificity is an ordered quantity — the old palette put a green next to a red, the one pair a deuteranope cannot separate. | `results/per_cancer_sens_at_spec.json:per_cancer.{LUAD,BRCA,OV,PAAD,HCC_J}.sens_at_{95,98,99}` |
| `paper_crossstudy.png` | **The manuscript's cross-study figure, drawn at the size it is printed** (6.2 in wide, 300 DPI, 8-point type): (a) the pooled out-of-fold AUC per seed with and without the per-publication z-score harmonisation, (b) the pooled sensitivity at three fixed specificity levels, (c) the same for the five largest cancers. The web figures above carry the same numbers at screen size; this one is the one the paper prints. | `results/cross_study_finallydb_gc_corrected.json`, `results/per_cancer_sens_at_spec.json` |
| `fig5_encoder_architecture.html` / `.png` | **Schematic**: the multi-modal encoder — six modality slots → per-modality `LinearProjection` → `[CLS]` token + 4-layer transformer → the two pre-training phases → the PRODUCTION checkpoint → the 0.7 / 0.3 blend → the loss → the cancer score. Drawn from `src/foundation/config.py`, `src/foundation/model.py` and `scripts/pretrain_production_finaledb.py`. | — (drawn from the code) |
| `fig6_validation_protocol.html` / `.png` | **Schematic**: the validation protocol — paired cohort → per-patient 5-seed × 5-fold GroupKFold → out-of-fold scores → reported metrics, with the three controls (true-confound, shuffled-label, bit-identical sanity) running alongside. Drawn from §2.4 of `paper/METHODS_PAPER.md`. | — (drawn from the paper) |
| `fragma_depth_decay_cnn.png` / `fragma_depth_decay_attention.png` | The FRAGMA bisulfite-free ablation's depth decay on the real 31-sample FinaleMe cohort: AUROC and Pearson r against the simulated depth (1.0x, 0.5x, 0.2x, 0.1x) for the three fusion modes. The depths are real — the fragment files were downsampled by keeping whole fragments, and the cleavage profile and the fragmentomics features were both re-extracted from the downsampled files. Drawn from the depth-matched rows (the plan's R7). | `results/fragma_depth_ablation.json` (`results`) |
| `fragma_cleavage_saliency.png` | The encoder's per-position attribution over the 11-nt cleavage window, next to the mean input profile, with positions 0 (the CpG's cytosine) and −1 marked. Drawn from an encoder trained on the real cohort's CpGs. | — (drawn from the trained encoder) |

## Reproducibility

Regenerate every figure with one command:

```bash
env -u PYTHONPATH ./.venv/bin/python \
    ./scripts/plot_figures.py
```

This writes the four PNGs into `docs/figures/`. Each of those four is
≤85 KB (verified — total <300 KB for all 4), well below the 500 KB
disk-pressure cap on this Mac mini. The two schematics are exported
separately (2x device scale, 2432 px wide, 150 KB and 137 KB) and their
HTML is the source of truth; re-export with:

```bash
python3 scripts/export_diagram_png.py \
    docs/figures/fig5_encoder_architecture.html \
    docs/figures/fig5_encoder_architecture.png 2
python3 scripts/export_diagram_png.py \
    docs/figures/fig6_validation_protocol.html \
    docs/figures/fig6_validation_protocol.png 2
```

(The helper renders the HTML and screenshots the `<svg>` element only,
so the editorial header and footer are dropped by design. It needs
Playwright with Chromium.)

Validate-only (no files written, used by `test/test_plot_figures.py`):

```bash
env -u PYTHONPATH ./.venv/bin/python \
    ./scripts/plot_figures.py --validate-only
```

## Honesty contract

These figures do **not** invent metrics. Per the
`cfdna-early-detection-validation` skill (per-seed-mean, never single-
seed AUC, and the standard "no synthetic ROC curve" rule), the pooled
OOF predictions are stored only as summary statistics in the JSON.
Re-running the pooled OOF to recover `(y_true, y_score)` would take
~5 minutes; we deliberately avoid that cost and instead plot the
honest summary:

- **Fig 1**: per-seed AUC distribution + the published sens@spec grid.
- **Fig 2**: per-cancer per-seed AUC distribution (top-5 cancers).
- **Fig 3**: sens vs 1−spec at the three stored spec points (NOT a
  probability calibration; LR scores are uncalibrated).
- **Fig 4**: per-cancer sens@spec operating points, straight from the
  JSON sens_at_spec block.

Every caption makes the data source explicit so the reader can trace
each number back to its JSON file.

## Disk budget

| Figure | Size |
|---|---:|
| fig1_pooled_roc.png | ~65 KB |
| fig2_per_cancer_roc.png | ~72 KB |
| fig3_calibration.png | ~82 KB |
| fig4_sens_operating_points.png | ~31 KB |
| paper_crossstudy.png | ~95 KB |
| fragma_depth_decay_cnn.png | ~111 KB |
| fragma_depth_decay_attention.png | ~113 KB |
| fragma_cleavage_saliency.png | ~68 KB |
| **Total** | **~565 KB** |

Each PNG stays well under the 500 KB cap from the brief.
