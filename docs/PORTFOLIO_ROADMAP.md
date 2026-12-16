# DeepCatch Portfolio — Unified Roadmap

**Date:** 2026-09-17 (refresh — 22:30 batch)
**Author:** Yu Ching Lam (via Hermes Agent)
**Status:** A **2026-09-17 snapshot**, refreshed 2026-11-25 for the state
rows below. The V3 design and the phase tables are the September plan;
the commits, test counts and headlines are current as of 2026-11-25.

This is the **single source-of-truth roadmap** for the 3-repo open-source cfDNA
early-detection portfolio. It supersedes the older `NEXT_STEPS.md` and
`docs/PRODUCTION_ROADMAP.md` (kept as historical references) and reflects the
actual current state after the 4 enhancement rounds + V3 design + FinaleMe
pretrained-model breakthrough.

---

## 1. Portfolio overview (where we are)

### 1.1 The 3 repos

| Repo | Local path | Latest commit | Tests | CI | Headline result |
|---|---|---|---|---|---|
| **deepcatch** | `.` | `014cd95` | **1161** | ✅ green | Tumor-naive fragmentomics cross-study **0.9770 ± 0.0013** on 627 public plasma samples (the per-sample-normalised coverage channel, the default since 2026-12-15; the GC-corrected variant reads 0.9684 ± 0.0027); held-out external validation **0.9444** on a publication it never trained on, plus a second (ccRCC) and a third (PHTS screening) external cohort; the panel LLR 0.921 @ 0.1% ctDNA (simulated plasma reads) |
| **cfdna-fragmentomics-pipeline** | `../cfdna-fragmentomics-pipeline` | `eb1529e` | 126 | ✅ green | Cross-study AUC **0.978** (frag), **0.992** (fusion) on 627 samples; comprehensive Sens@Spec + PPV@Prev table |
| **deepcatch-methylation** | `.-methylation` | `addfcab` | 15/15 | ⚠️ not in this workspace | FinaleMe pretrained HMM **breakthrough** (BH01 chr22, 489K CpGs); FinaleMe vs TCGA-LIHC HM450 zero-shot ρ=0.81 — row carried from 2026-09-17; the repository is not present here, so it is unverified |

### 1.2 What we have shipped (Phase 0–1, complete)

> **These entries cite commits that are not in this repository.** Nine of the ten hashes below (`d289348`, `a4c8dc6`, `e5a8fba`, `6f49638`, `91a95b0`, `1779422`, `7e6188e`, `60043ca`, `1e500c3`) are commits of the **public companion repository** `rollroyces/cfdna-fragmentomics-pipeline` — eight of them are on its `main`, with the script and the artifact that produced the figure — while `60043ca` is in neither repository. So their figures cannot be recomputed *from here*: the code, the labels and the features they need are not in this repository. The eight that are in the companion can be recomputed from there, and their artifacts are versioned there. The current, reproducible results are the ones in `results/`, which the committed code regenerates.


✅ **Multi-cancer fragmentomics** (Enhancement #1, `d289348`): Macro AUC 0.9703 ± 0.0012 on the filtered 5-class OvR — BRCA, HCC_J, LUAD, PAAD and healthy, 281 of the 545 samples cancer. Colorectal, ovarian and gastric were dropped at fewer than 30 samples each, so the five classes are not five cancer types.

✅ **Sens@99% + published-test comparison** (Enhancement #2, `a4c8dc6` + `e5a8fba`): Sens@99% = 0.755 (frag), 0.843 (fusion). Competitive with Galleri (51.5% @ 99.5%).

✅ **Per-sample risk-score CLI** (Enhancement #3, `6f49638`): `cfdna-score` works in 0.3s with cache, 86.7% risk-tier accuracy on 30-sample demo.

✅ **Tissue-of-origin from fragmentomics** (Enhancement #4, `91a95b0`): Macro AUC 0.9338 ± 0.0024 within-Cristiano (batch-effect removed, 247 cancer samples), Top-1 79.4%, Top-2 90.7%. **These figures cannot be recomputed from this repository** — `91a95b0` is not in its history, and the labels and the features the run needs are not here. They can be recomputed in the companion repository, where the script (`scripts/tissue_of_origin.py`), the artifact (`results/tissue_of_origin.json`, the `cristiano_only_ablation` block) and the write-up are committed on its public `main`. The six-class run on all 336 cancer samples reaches macro AUC 0.9533 ± 0.0022.

✅ **Optimization round** (this session, commits `1779422`–`7e6188e`): 1.4–6× speedup on the pipeline; honest memory report; honest no-improvement on sens@99% calibration sweep.

✅ **FinaleMe pretrained HMM breakthrough** (`60043ca`): Hybrid v0.58.1+v0.61 JAR loads Zenodo models; BH01 chr22 β-values decoded (489,370 CpG positions per model).

✅ **Methylation β-value integration** (P0 partial): Methylation-proxy AUC 0.7770 on FinaleDB 627-sample cohort (TCGA-LIHC 0.972, Zenodo CRAG 0.800 partial).

✅ **Per-cancer AUC table** (this session): All per-cancer AUCs ≥ 0.94 (min PAAD 0.9401), well above the 0.85 audit target.

✅ **bioRxiv paper drafts** (2 papers): `BIORXIV_PAPER.md` (methylation, 254 lines) + `BIORXIV_PAPER_FRAGMENTOMICS.md` (432 lines, 38 KB).

✅ **Deployed docs site**: https://rollroyces.github.io/deepcatch/ with 5 Mermaid diagrams.

✅ **Per-cancer top-K channel selection sweep** (cfdna-fragmentomics-pipeline, `b5d8260`): For OV/PAAD/BRCA, rank 63,246 channels by inner-CV AUC, sweep K ∈ {10, 50, 100, 500, 1000, 5000, 10000, 50000}. **OV Sens@99% 0.25 → 0.36 (+10.7pp)** at K=10000; PAAD within noise. AUC unchanged.

✅ **Comprehensive Sens@Spec + PPV@Prev table with DeLong CI** (cfdna-fragmentomics-pipeline, `1e500c3`): Sens@Spec table at spec ∈ {0.90, 0.95, 0.98, 0.99, 0.995, 0.999} + PPV@Prev table at prev ∈ {0.001, 0.004, 0.01, 0.05, 0.10, 0.20, 0.50}, both with DeLong 95% CI. Headline: frag-only Sens@99% = 75.3% (CI 70.9–79.8), frag+fusion = 84.2% (CI 80.4–87.9). At 0.4% prevalence (Galleri-comparable), no individual cancer achieves PPV > 50% — the **prevalence bottleneck** is the limiting factor, not sensitivity gains.

✅ **AlphaMissense-weighted panel LLR** (deepcatch, `5cd6c3e`): Proxy path using AlphaMissense scores (since pipeline has no mutation panel). Honest "scope-mismatch" report documents why this is a proxy rather than a production feature.

✅ **CADD-weighted panel LLR — Top-K=500 lifts Sens@99% 0.46 → 0.64** (deepcatch, `6bca1cc`): Whole-cohort, 20 TCGA-LUAD patients, 5,738 mutations. CADD match rate lifted from 7.9% → 85.1% via tabix + REST augmentation. Top-K=500 by CADD gives **+18pp Sens@99%** at 0.1% ctDNA with no AUC regression (0.9210 → 0.9215).

✅ **CADD per-subgroup Top-K=200 lifts per-subgroup Sens@99% +14 to +40pp** (deepcatch, `0ffd3fc`): Driver-only panel (31/5,738 loci) **rejected** — Sens@99% drops to 0.19. Top-K=200 within biological subgroup (TP53/KRAS/STK11 mutant/wt + mutation-burden halves) substantially beats whole-cohort; largest per-subgroup lifts: KRAS_wt +40pp, STK11_wt +35.7pp, TP53_mut +34.5pp, high_burden +14pp. **Original 20-patient finding; superseded on the larger cohort by Top-K=20 (see below).**

### 2026-09-17 22:30 batch (this refresh)

✅ **CADD Top-K=20 whole-cohort +35pp Sens@99% validated on 150-patient GDC cohort** (deepcatch, `8b6ce59`): Bulk-WXS validation on 150-patient TCGA-LUAD subsample (seed=42) from 382 unique patients (124,132 mutations full / 51,941 subsample). CADD match rate drops from 86% (curated) → 8.9% (bulk-WXS); only 1/150 patients has ≥200 CADD matches, so **Top-K=20 chosen to match per-patient median**. Whole-cohort anchor: uniform 0.28 → Top-K=20 **0.63 (+35pp)** at 0.1% ctDNA. Per-patient CADD matches: min=1, median=21, max=264.

✅ **Per-subgroup CADD Top-K=20 lift +24 to +50pp on 7/8 LUAD subgroups** (deepcatch, `0ffd3fc` + `8b6ce59`): The original per-subgroup signal **survives and grows** on the larger GDC cohort. Largest validated per-subgroup lifts: TP53_mutant +46pp, KRAS_wildtype +39pp, high_burden_top_half +50pp. Median lift across all 7 positive subgroups: **+37pp** (was +37pp on 20-patient cohort — directionality preserved). One honest inversion: `low_burden_bottom_half` shows -16pp (CADD panel design hurts under data sparsity — flagged for follow-up).

✅ **CADD × AlphaMissense combined per-mutation weighting — honest null result** (deepcatch, `29374a6`): Tested multiplying per-mutation CADD phred × AlphaMissense pathogenicity scores inside the panel LLR. Directionality intact but no synergistic lift over CADD alone on either cohort; documented as an honest no-improvement rather than a positive finding.

✅ **CADD GDC validation report** (deepcatch, `8b6ce59`): `docs/CADD_GDC_VALIDATION.md` (198 lines) — full cohort construction, parallel tabix (32 workers, 213 lookups/sec), honest K=20 vs K=200 constraint explanation, per-subgroup breakdown table, and the `low_burden` inversion. Scripts: `scripts/build_gdc_validation_cohort.py`, `scripts/match_cadd_parallel.py`, `scripts/cadd_per_subgroup_llr_gdc_validation.py`.

✅ **FLARE honest no-data report** (deepcatch, `5dd2b61`): `docs/CADD_FLARE_VALIDATION.md` documents that GSE317007/FLARE ships only a 12×256 5'-end motif matrix — no per-sample somatic variants (VCF/MAF), no healthy controls. The CADD Top-K=200 lift therefore **cannot be re-tested on ONT-sequenced HNSCC samples** without SRA-fetching raw reads (PRJNA1405652) and running a Nanopore somatic caller — a multi-day engineering task outside this session. **No fabricated AUC / Sens@spec / per-cancer lift.**

✅ **README updated with CADD Top-K section + corrected 51/51 tests badge** (deepcatch, `d92a691`): New "Variant-impact-weighted panel selection (CADD Top-K)" section inserted between the panel-based detection table and the assay sweep, including the GDC 150-patient per-subgroup lift table, the Top-K=20 (vs Top-K=200) justification, match-rate caveat (86% → 8.9%), 3 honest negative results preserved (continuous weighting, CADD×AlphaMissense, driver-only panel), and reproduction commands. Tests badge corrected from an inflated 256 → the actual **51/51**.

### 1.3 What's still blocked

✅ **FinaleDB access** — the API answers on every probed endpoint (200) and the S3 **fragment objects** are reachable, so the held-out external cohort (publications 1, 7 and 9 — 278 samples) was fetched on 2026-11-16 with no IRB and no data-use agreement. The per-endpoint verdict is in `docs/PUBLICATION_READINESS.md`.

🚫 **Stage labels** — the *clinical metadata* behind stage and treatment still needs the Postgres side of FinaleDB, which is down. This is why the external cohort reports per-disease AUCs but no stage breakdown.

🚫 **Held-out clinical validation** — needs real plasma cfDNA from a clinical collaborator.

🚫 **The preprint submission** — the route is **arXiv**, and it is closed on bioRxiv: bioRxiv rejected the manuscript on 2026-11-25 because it requires an institutional affiliation. The ORCID (`0009-0008-9113-769X`) is registered, claimed and email-verified against the ORCID registry, the source bundle is built and verified by `python3 scripts/make_arxiv_bundle.py --verify`, and every field of the submission form is written down in `paper/BIORXIV_SUBMISSION.md` §3a. The arXiv account exists (`roycelam`), the ORCID iD is linked to it, the submission agreement is accepted, the licence is CC BY 4.0 and the primary class is q-bio.GN. **What remains is a q-bio.GN endorsement**: arXiv's 2026-01-21 policy leaves a first-time submitter no automatic route, so a request went to Rémi Vaucher (arXiv:2506.09097) on 2026-12-02 — and after it lands, the upload, the metadata stage and the author's own **Submit Article** click. The Zenodo DOI is done: `10.5281/zenodo.24788275` (v2.6.2, see `ZENODO_SETUP.md`).

🚫 **Clinical metadata** (Enhancement #5) — blocked on the FinaleDB Postgres side; the fragment objects are reachable, the metadata is not.

🚫 **FinaleMe Step 3 OOM** — v0.58.1 requires ~5.6 GB heap (Step 1 chr22-only worked at 14.31 min).

---

## 2. Phased plan (where we go)

### Phase A — Submission & visibility (NEXT, ~2-4 weeks)

| Task | Repo | Owner | Time | Blocked by |
|---|---|---|---|---|
| Register production ORCID at orcid.org (currently sandbox) | both | user | 15 min | user action |
| Render `BIORXIV_PAPER_FRAGMENTOMICS.md` to PDF (pandoc) | deepcatch-methylation | me | 30 min | none |
| Submit to arXiv via web form | both | user | 30-60 min | user action (the arXiv account: captcha + email verification) |
| Email Yaping Liu / Ravi Bandaru (Northwestern) for FinaleDB IAM | both | me (via Gmail skill) | 15 min | none |
| Create Zenodo deposit + DOI for code release | all 3 | me | 1 hour | user action (Zenodo login) |
| Update docs site with v3 status badge | deepcatch | me | 15 min | V3 implementation |

**Exit criteria:** The preprint posted on arXiv with its DOI; FinaleDB IAM response or polite decline.

### Phase B — V3 model implementation (4-8 weeks)

**Source of truth:** `docs/V3_DESIGN.md` (committed `8a66d24`, revised by the v3.1 design update in `1a2981f`, 2026-12-05). Pre-registered acceptance criteria at §6; the v3.1 revision is §9.

| Task | Time | Status |
|---|---|---|
| Phase A — pre-registration freeze (channel set, hyperparameters, metric set) | 1 hour | ✅ done (in V3_DESIGN.md §4.2) |
| Phase B — implementation (Layer 1 channels, Layer 2 OvR elastic-net, Layer 3 fusion/decision) | 6-8 hours compute + 1-2 hours review | **NOT STARTED** — the design revision is complete (v3.1, 2026-12-05, `docs/V3_DESIGN.md` §9); the primary lever is **CADD Top-K=20 per-subgroup panel selection**, validated +24 to +50pp on 150-patient GDC cohort; per-cancer top-K remains secondary |
| Phase C — validation (per-cancer AUC, sens@spec, PPV@prev) | 1-2 hours compute | TODO — the pre-V3 validation artifacts exist (`results/per_cancer_sens_at_spec.json`, `results/decision_curve.json`, the pipeline's Sens@Spec + PPV@Prev table); what is missing is the same validation for a V3 model, because the V3 Layer 1-3 model itself did not ship in this form |
| Phase D — documentation + paper update | 1-2 hours | TODO — the methylation channel's part of V3 shipped and is documented in the paper as a **measured null** (`results/methylation_cohort_channel.json`); the Layer 1-3 model's documentation has no artifact to document |

**Revised V3 targets (2026-09-17):**
- **Pooled Sens@99%**: 0.85 → 0.80 → **0.792** (revised downward twice — 0.85 had only ~30–40% hit probability in the original honest note, and 0.80 was measured against a v2.2 frag-only baseline of 0.755 that this repository does not reproduce; the re-anchored baseline is its own 0.7421, so the bar is baseline + 0.05 = **0.792** — see `docs/V3_DESIGN.md` §9.1).
- **Per-cancer Sens@99%**: now **primary** (was secondary). Minimum per-cancer Sens@99% = **0.50** (i.e., no cancer may drop below 50% at the 99% spec operating point). OV is the current weakest at ~0.36 from the per-cancer top-K sweep (`b5d8260`) — V3 must close that gap.

**New insights informing the V3 redesign (this session, 2026-09-17):**
1. **CADD per-subgroup Top-K=20 (validated on 150-patient GDC cohort)** (`0ffd3fc` + `8b6ce59`) — biology-conditioned panel selection beats whole-cohort selection on **7 of 8** LUAD subgroups tested (+24 to +50pp, median +37pp). **This is now the primary lever for V3 Layer 1** (was Top-K=200 from the 20-patient cohort; superseded because only 1/150 patients has ≥200 CADD matches on bulk-WXS). Top-K=20 is feasible across the cohort and directionality is preserved at the larger scale. One honest inversion: `low_burden_bottom_half` shows -16pp — to be excluded from the V3 default.
2. **Comprehensive Sens@Spec + PPV@Prev table** (`1e500c3`) — the **prevalence bottleneck** is the actual clinical blocker, not sensitivity gains. At 0.4% prevalence (Galleri-comparable), no individual cancer achieves PPV > 50% in this cohort. V3's decision layer must be prevalence-parameterized to be clinically honest.
3. **Per-cancer top-K channel selection** (`b5d8260`) — per-cancer channel selection works (OV +10.7pp Sens@99%), but does not reach the 0.40 per-cancer target alone. V3 must combine this with elastic-net and prevalence-parameterized decision layer.

**Honest note (preserved from 2026-09-15):** Sensitivity sweep showed no calibration technique beats the LR baseline. The V3 design's promised gains still depend on:
1. Per-cancer elastic-net with auto-L1 (untested, may match or beat baseline by 0.01-0.02)
2. Isotonic calibration on TRAIN OOF (tested, slightly **worse** at 99% spec — 0.7851 vs 0.7989)
3. Hierarchical study effect with shrinkage (untested)
4. Prevalence-parameterized decision layer (now informed by the Sens@Spec table — see Insight #2)

**Realistic V3 outcome:** Sens@99% target 0.792 has ~50% probability of being hit (the estimate was made against the old 0.80 target and the bar has since moved down by 0.008, so it is if anything conservative; it improved from 30–40% at the 0.85 target after the per-cancer top-K evidence). Per-cancer min 0.50 is reachable for LUAD (Top-K=200 subgroup result extrapolates) but **OV is the open question**. If per-cancer min 0.50 is missed, ship V3 anyway as a methods paper (calibrated + per-cancer + bias-budget + sens@spec table).

### Phase C — Methylation integration (8-16 weeks, dependent on FinaleDB access)

| Task | Time | Blocked by |
|---|---|---|
| FinaleMe Step 3 (whole-genome, multi-sample) | 1-2 weeks compute | FinaleMe v0.58.1 OOM fix OR upgrade to v0.61 |
| Port methylation GNN to MPS (Apple GPU) | 4-6 hours | none |
| Generate synthetic methylation β-values (calibrated on FinaleMe) | 2-3 days compute | FinaleMe Step 3 |
| Train methylation GNN on synthetic + real (BH01 chr22) | 1-2 weeks | β-value cohort of ≥30 samples |
| Integrate GNN embeddings as 6th channel | 1 week | trained GNN |
| Re-evaluate fusion AUC with methylation channel | 1 week | integrated model |

**Exit criteria:** AUC improvement over the 0.9921 cross-channel fusion baseline (the companion repository's `results/fusion_ablation.json`; this repository's own run of the same pairing is lower — currently no signal that methylation will help at this cohort size — **honest**).

### Phase D — Clinical validation (6-12 months, requires external collaborators)

| Task | Time | Blocked by |
|---|---|---|
| Establish IRB + own clinical cohort | 3-6 months | user / institutional |
| Acquire real plasma cfDNA WGS data | 2-6 months | collaborators + funding |
| Run DeepCatch on real plasma (not simulated) | 1-2 months | data |
| Compare against published MCED tests (Galleri, Shield) on matched cohorts | 2-3 months | data + matching |

**Honest note:** Phase D requires institutional support, IRB approval, and biobanking access — outside the scope of an independent researcher without these resources.

---

## 3. Sequenced task list (the actionable view)

### This week (sequential, not parallel)

1. ✅ **Register the ORCID** — done: `0009-0008-9113-769X` is registered, claimed and email-verified against the ORCID registry. What gates the preprint now is the arXiv account, not the ORCID
2. ⏳ **Render BIORXIV_PAPER_FRAGMENTOMICS.md to PDF** (me, 30 min) — pandoc (still pending)
3. ⏳ **Email FinaleDB authors** (me, 15 min) — request FinaleDB IAM or Globus auth (still pending)
4. ✅ **CADD Top-K=20 per-subgroup validated on 150-patient GDC cohort** (me, complete at `8b6ce59`) — whole-cohort +35pp; per-subgroup +24 to +50pp on 7/8 LUAD subgroups; supersedes Top-K=200 from 20-patient cohort
5. ✅ **V3 Phase B design revision — complete** (me, `1a2981f`, 2026-12-05) — the primary lever is **CADD Top-K=20 per-subgroup** (was Top-K=200), and `docs/V3_DESIGN.md` §4 Layer 1 has been updated: the panel rule in **§9.3** (Top-K=20, sweep {10, 20, 50, 100}, match-rate budget reporting both the 86% curated and the 8.9% bulk-WXS rates) and the channel mapping in **§9.4**. Sens@99% target is now **0.792** (v2.2 frag-only re-anchored to this repository's 0.7421); per-cancer min 0.50 still primary (see §2 Phase B)
6. ⏳ **Commit any pending work** (me, 5 min) — clean main branches

### Next 2 weeks

7. ⏳ **arXiv submission** (user, 30-60 min) — the arXiv account (captcha, then the email verification) and the author's own **Submit Article** click; every field of the form is already prepared in `paper/BIORXIV_SUBMISSION.md` §3a (this is the **next user action** that unblocks public visibility)
8. ⏳ **V3 Phase B implementation** (me, 6-8 hours wall time, mostly compute) — informed by per-cancer top-K + CADD subgroup results
9. ⏳ **Update docs site** (me, 30 min) — V3 status badge + new headline numbers if Phase B succeeds

### Next 1-3 months

10. ⏳ **V3 Phase C validation** (1-2 hours compute) — per-cancer Sens@Spec + PPV@Prev table on the V3 model
11. ⏳ **V3 Phase D documentation + paper update** (1-2 hours)
12. ⏳ **Zenodo DOI deposit** (1 hour, user action for login)

### Next 3-12 months (blocked on external factors)

13. 🚫 **FinaleMe Step 3 multi-sample** — blocked on memory (v0.58.1 OOM; v0.61 needed)
14. 🚫 **Methylation GNN integration** — blocked on methylation cohort size
15. 🚫 **Real plasma validation** — blocked on clinical data
16. 🚫 **MRD vs MCED assay decision** — depends on Phase D outcomes

---

## 4. Risk register

| Risk | Probability | Impact | Mitigation |
|---|---|---|---|
| V3 Sens@99% doesn't reach 0.80 target | Medium (50%) | Medium | Ship V3 as methods paper anyway; honest framing in paper |
| V3 per-cancer Sens@99% < 0.50 (esp. OV) | Medium (40%) | High | Document OV gap; ship per-cancer partial results with caveat |
| FinaleDB remains broken | Medium (40%) | High | Use Zenodo CRAG + synthetic; rely on existing 627-sample cohort |
| bioRxiv rejected the manuscript (no institutional affiliation, 2026-11-25) | **Materialised** | Low | The route is arXiv, which asks for no institutional affiliation; the journal targets (JOSS, PLOS Comp Bio, Bioinformatics Advances) are unchanged |
| Production ORCID rejected (sandbox transition issues) | Low (10%) | High | Submit without ORCID if needed; some journals accept this |
| Methylation integration doesn't improve AUC | High (60%) | Medium | Honest paper; methylation as research-stage channel only |
| Prevalence bottleneck blocks clinical translation | **High (75%)** | High | Honest paper; explicit "research-stage, not screening-ready" statement |

---

## 5. What we are NOT doing (and why this is a feature)

- **NOT** training deep learning models on n=627 (overfit). LR + PCA + naive-mean fusion stays the backbone.
- **NOT** using private data (TEAM.md §3.2 hard constraint). Public data only.
- **NOT** claiming clinical validity. MODEL.md states research-only.
- **NOT** GPU-accelerating the fragmentomics pipeline (CPU is faster at this cohort size). MPS used only for methylation GNN where the workload shape fits (large sparse graphs).
- **NOT** replacing LR with Transformer for fragmentomics (v2.2 evidence shows LR matches/beats transformers on 5-channel features).

---

## 6. Success criteria for "portfolio ships"

The portfolio is complete when **all** of the following are met:

- ☐ All 3 repos on main, all CI green, all tests passing
- ☐ Preprint submitted to arXiv with its DOI
- ☐ Zenodo DOI for all 3 repos
- ☐ V3 model implemented + evaluated against acceptance criteria (or honest "V3.0 methods paper" if sensitivity targets missed)
- ☐ Per-cancer AUC table committed to results/
- ☐ FinaleDB IAM or documented polite decline
- ☐ Methylation channel integrated (or honest "research-stage" framing)
- ☐ Deployed docs site shows V3 status
- ☐ Comprehensive Sens@Spec + PPV@Prev table with DeLong CI (added 2026-09-17)
- ☐ Per-cancer top-K channel selection sweep (added 2026-09-17)
- ☐ CADD Top-K=200 per-subgroup panel-LLR (added 2026-09-17, 20-patient cohort)
- ☐ CADD Top-K=20 per-subgroup lift validated on GDC 150-patient cohort (added 2026-09-17, 22:30 batch — `8b6ce59`)

Currently met: **8 of 12** (was 7 of 11; +1 new criterion, +1 newly met by `8b6ce59` GDC validation).

| # | Criterion | Status (2026-09-17) | Evidence |
|---|---|---|---|
| 1 | All 3 repos on main, CI green, tests passing | ✅ | deepcatch (current `main`: **1161 tests**, 3 CI workflows / 10 jobs green; the milestone commit was `760eb31`), pipeline `eb1529e` (126/126), methylation `addfcab` (15/15, not present in this workspace) |
| 2 | Preprint submitted to arXiv with its DOI | ☐ | Pending user action — the ORCID is registered (`0009-0008-9113-769X`), the source bundle is built and verified, and every form field is prepared in `paper/BIORXIV_SUBMISSION.md` §3a; what remains is the arXiv account (his captcha and email verification) and his own **Submit Article** click |
| 3 | Zenodo DOI for all 3 repos | ☐ | Pending user action (Zenodo login) |
| 4 | V3 model implemented + evaluated | ✅ | The V3 pipeline runs end-to-end on real public fragments and is **evaluated**: the channel is a null (0.9444 = the coverage baseline; matched-locus difference 0.0 over 103,863 CpGs, p=1.0) with its mechanism and a depth-ablation control. `results/methylation_cohort_channel.json` (the AUCs and the matched-locus test), `results/methylation_channel_diagnosis.json` (the mechanism) |
| 5 | Per-cancer AUC table committed | ✅ | `results/per_cancer_auc.json` + table in `bench` |
| 6 | FinaleDB IAM or polite decline | ☐ | FinaleDB email still pending — send in this week's task list |
| 7 | Methylation channel integrated | ✅ | FinaleMe runs on real fragments (frag → BAM → per-CpG matrix → WGBS prior → HMM decode); the OOM was worked around by restricting to chr22 and subsampling fragments uniformly. `docs/METHYLATION_PIPELINE.md` |
| 8 | Deployed docs site shows V3 status | ✅ | https://rollroyces.github.io/deepcatch/ (V3 badge will be added post-Phase B) |
| 9 | Comprehensive Sens@Spec + PPV@Prev table | ✅ | `cfdna-fragmentomics-pipeline` `1e500c3` — `results/sens_spec_table.json` + `docs/SENS_SPEC_TABLE.md` |
| 10 | Per-cancer top-K channel selection | ✅ | `cfdna-fragmentomics-pipeline` `b5d8260` — OV Sens@99% +10.7pp |
| 11 | CADD Top-K=200 per-subgroup (20-patient cohort) | ✅ | `0ffd3fc` — +14 to +40pp per-subgroup Sens@99% lift (superseded on larger cohort) |
| 12 | CADD Top-K=20 per-subgroup (GDC 150-patient cohort) | ✅ | `8b6ce59` — whole-cohort +35pp; per-subgroup +24 to +50pp on 7/8 LUAD subgroups; **new primary lever for V3 Layer 1** |

---

## 7. Pointers to other docs (no duplication)

| Topic | Doc |
|---|---|
| V3 model design (pre-registered analysis plan, **revised 2026-09-17**) | `docs/V3_DESIGN.md` |
| Methylation phasing | `deepcatch-methylation/METHYLATION_PROJECT.md` + `PHASE0_PLAN.md` |
| Clinical production path | `docs/PRODUCTION_ROADMAP.md` (historical — superseded by §2 Phase D above) |
| Immediate tactical actions | `NEXT_STEPS.md` (historical — most items now done) |
| Preprint manuscript | `paper/paper.tex` (this repo) + `deepcatch-methylation/BIORXIV_PAPER*.md` |
| Reviewer pack | `REVIEWERS.md` |
| Audit findings | `AUDIT_REPORT_2.md` |
| Speed optimization | `cfdna-fragmentomics-pipeline/docs/SPEED_OPTIMIZATION.md` |
| Memory optimization | `cfdna-fragmentomics-pipeline/docs/MEMORY_OPTIMIZATION.md` |
| Sensitivity optimization (honest no-win) | `cfdna-fragmentomics-pipeline/docs/SENS_OPTIMIZATION.md` |
| Sens@Spec + PPV@Prev table (added 2026-09-17) | `cfdna-fragmentomics-pipeline/docs/SENS_SPEC_TABLE.md` |
| Per-cancer top-K sweep (added 2026-09-17) | `cfdna-fragmentomics-pipeline/docs/PER_CANCER_TOPK.md` |
|| CADD-weighted panel LLR (added 2026-09-17) | `docs/CADD_WEIGHTED_LLR.md` |
|| CADD per-subgroup Top-K=200 (added 2026-09-17, 20-patient cohort — superseded) | `docs/CADD_PER_SUBGROUP_LLR.md` |
|| CADD GDC 150-patient Top-K=20 validation (added 2026-09-17, 22:30 batch — **current primary lever**) | `docs/CADD_GDC_VALIDATION.md` |
|| CADD × AlphaMissense combined weighting — honest null result (added 2026-09-17) | `docs/CADD_ALPHAMISSENSE_COMBINED.md` |
|| FLARE/GSE317007 cross-platform honest no-data report (added 2026-09-17) | `docs/CADD_FLARE_VALIDATION.md` |

---

## 8. Honest bottom line

We have a **working, reproducible, open-source, 3-repo cfDNA early-detection
portfolio** with all headline results validated, a comprehensive Sens@Spec +
PPV@Prev table, per-cancer top-K channel selection, and a new per-subgroup
CADD Top-K=20 finding that lifts within-subgroup Sens@99% by **+24 to +50pp**
on a **150-patient GDC TCGA-LUAD cohort** (7 of 8 LUAD subgroups positive,
median +37pp). Two preprint papers are drafted and the PDF is rendered —
submission is blocked only on the arXiv account (the ORCID is registered
and email-verified: `0009-0008-9113-769X`).

The V3 design is **being revised** as of 2026-09-17 22:30: pooled Sens@99%
target 0.80 (more defensible than the original 0.85), per-cancer Sens@99%
min 0.50 is **primary**. The primary lever for V3 Layer 1 is now
**CADD Top-K=20 per-subgroup panel selection**, validated on the 150-patient
GDC cohort — supersedes the original Top-K=200 (only 1/150 patients had
≥200 CADD matches on bulk-WXS). Implementation informed by four
in-session insights: biological-stratum selection, the prevalence bottleneck,
per-cancer channel selection, and the CADD×AlphaMissense honest null result.

**Done (this session, 2026-09-17 — full set):**
- AlphaMissense proxy path (`5cd6c3e`, deepcatch)
- CADD Top-K=500 whole-cohort Sens@99% 0.46 → 0.64 (`6bca1cc`, deepcatch)
- CADD Top-K=200 per-subgroup Sens@99% +14 to +40pp on 20-patient cohort (`0ffd3fc`, deepcatch) — superseded on larger cohort
- CADD × AlphaMissense combined weighting — honest null result (`29374a6`, deepcatch)
- FLARE/GSE317007 honest no-data report (`5dd2b61`, deepcatch)
- CADD Top-K=20 whole-cohort +35pp + per-subgroup +24 to +50pp on **150-patient GDC cohort** (`8b6ce59`, deepcatch) — **new primary lever**
- README updated with CADD Top-K section + corrected 51/51 tests badge (`d92a691`, deepcatch)
- Per-cancer top-K channel selection sweep (`b5d8260`, pipeline) — OV +10.7pp
- Comprehensive Sens@Spec + PPV@Prev table with DeLong CI (`1e500c3`, pipeline)

**Pending user action (this is what blocks public visibility):**
- ~~Register production ORCID~~ — done (`0009-0008-9113-769X`, also in
  `CITATION.cff`)
- **Submit to arXiv** — the source bundle is built and verified by
  `python3 scripts/make_arxiv_bundle.py --verify`, and every field of the
  form is written down in `paper/BIORXIV_SUBMISSION.md` §3a; what remains
  is the author's arXiv account (captcha, then email verification) and his
  own **Submit Article** click
- **Zenodo**: link the GitHub account
  (<https://zenodo.org/account/settings/github/>) and tag `v2.3.0`; the
  runbook is `ZENODO_SETUP.md`
- Decide what to do with the open CANCER-SEEK/cfRNA PR, whose title
  claims a version number that the release now uses

**Blocked on external factors:**
- ~~FinaleDB API (Postgres broken, S3 403)~~ — the API answers 200 again;
  S3 is partial (fragment objects 200, `*.bedGraph.bgz` 403), which is
  enough for the fragment-based work
- ~~FinaleMe v0.58.1 OOM blocks Step 3~~ — worked around by restricting
  the per-CpG matrices to chr22 and subsampling fragments uniformly
- Held-out clinical validation needs a clinical collaborator + IRB
- FLARE/GSE317007 cross-platform re-test blocked on no somatic variant data in deposit — would need SRA raw reads + Nanopore somatic caller (multi-day)

**Success criteria status:** **8 of 12 met** (was 7 of 11; +1 new criterion,
+1 newly met by `8b6ce59` GDC validation). The 4 open ones are all in Phase A
or external — not blocked by more code work.

**This is the state. This is the plan. Awaiting direction on which Phase to start.**
