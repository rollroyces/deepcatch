# DeepCatch Results — v2.3.0

This directory holds the artifacts every reported number is read from.
Each figure below names the file it comes from; `paper/REPRODUCE.sh`
regenerates them and compares the regenerated numbers against the
committed ones.

---

## Headline results

| Result | Figure | Artifact |
|---|---|---|
| Tumor-naive fragmentomics, cross-study (real public FinaleDB plasma, 627 samples) | **0.9684 ± 0.0027** | `cross_study_finallydb_gc_corrected.json` |
| **Held-out external validation** (publications never trained on) | **0.9444** [0.8731, 1.0] on publication 7 (WGS, n=31); **0.708** [0.5148, 0.9012] on publication 1 (WGS, n=52); **0.7385** pooled over the publications carrying both classes; publication 9 is case-only and reported as sensitivity 0.6569 at the training threshold. Depth alone separates neither publication above chance (0.5342 / 0.5271), so the transfer is not a library-depth artefact | `external_validation_finaledb.json` |
| Leave-one-study-out transfer | 0.6805 (Jiang→Cristiano) / 0.9361 (Cristiano→Jiang) against in-domain 0.9789 / 0.969 | `cross_study_loso.json` |
| Cross-repo fusion (10 seeds) | naive average **0.9884 ± 0.0010**; LR fusion 0.9884 ± 0.0009; isotonic 0.9849 ± 0.0014 | `fusion_ablation_isotonic.json` |
| Per-cancer-type AUC | LUAD 0.9825 · OV 0.9930 · CRC 0.9754 · BRCA 0.9738 · HCC 0.7221 — the spread is real, and that is the interesting part | `per_cancer_sens_at_spec.json` |
| Decision-curve operating points | tumor-naive AUC 0.9773; naive average 0.9915 | `decision_curve.json` |
| Methylation channel on real public fragments | **a null**: 103,863 loci, decoded-β AUC 0.9444 = its coverage baseline (difference 0.0, p = 1.0) | `methylation_cohort_channel.json` |
| **Model-design comparison on the same protocol** (what an AI-driven design does to the headline) | no single design beats the baseline (0.9684 ± 0.0027); the **ensemble** of the designs that pass the true-confound control has no lift either (0.9683 ± 0.0016, -0.0001, p = 0.925741); the ensemble that appears to win (0.9748 ± 0.0011) fails the control (0.6169) because it inherits the gradient-boosting arm's study separation (0.9724) | `cross_study_model_design_base.json` |
| **The motif configuration, and what the controls say about it** (the GC-corrected profile plus the 256-dim 4-mer end-motif block) | **0.9761 ± 0.0030** against the headline's 0.9684 ± 0.0027 (+0.0077, 5/5 seeds, paired p = 0.00042) -- but the lift is **not** a representation gain: permuting the motif vectors among the samples that have one keeps it (0.9760 ± 0.0034), random content in the same zero-filled positions does not (0.9664 ± 0.0034), and 256 noise columns on the base matrix do not (0.9651 ± 0.0021). The mechanism is not identified, and the cause is a partial cache: 98 of 627 samples have a motif vector today | `cross_study_model_design_motifs.json`, `cross_study_model_design_motif_control.json`, `cross_study_model_design_sparse_control.json`, `cross_study_model_design_feature_control.json` |
| **Does more data from another cohort raise the AUC?** (the 322 samples from publications 1/7/9, added to the cross-study benchmark under its own protocol) | no -- as representation data 0.9667 ± 0.0039 (-0.0018, p = 0.51) and as training data 0.9498 ± 0.0033 (-0.0186, p = 0.00000); the shuffled-label control gives the same loss (0.9517 ± 0.0053), so the damage is the extra cohort's data, not its labels. Null 0.4827, true-confound 0.4911 / 0.4943 | `cross_study_extra_cohort.json` |
| Mutation-informed panel (real TCGA-LUAD mutations, 5,738, + CADD v1.7) | LLR AUC 0.921 at 0.1% ctDNA, Sens@95% 0.770 — **the plasma reads are simulated** | `real_tcga_validation.json` |
| **The motif configuration on a complete cache** (the GC-corrected profile plus the 256-dim 4-mer end-motif block) | the committed **0.9761** was a property of a 98-of-627 cache, not of the assay: the samples without a vector are the cancer ones (the FinaleDB ids sort by class), so the number moved to 0.9880 at 480 vectors and settled at **0.9779 +/- 0.0017** on a complete cache -- where the lift *is* per-sample (the shuffled control falls back to the base at 0.9658, the library depth at 0.9683, the noise columns at 0.9652, the PCA seed moves nothing, the true-confound control reads 0.467-0.474). The base is 0.9684 +/- 0.0027 | `cross_study_motif_cache_complete.json` |
| **What the motif block's signal actually is** (seven fragment families computed in one streaming pass over the fragment cache, measured on the cohort) | **the carrier is the length of the end-motif word**: the lift rises monotonically with k -- +0.0057 at 3-mers, +0.0104 at 4-mers (the committed block, recomputed genome-wide, reads 0.9788 against the committed configuration's 0.9779), +0.0151 at 5-mers and +0.0191 at 6-mers, where the 6-mer end profile reads **0.9875** against the base's **0.9684** (the base reproduces the committed headline to four decimals). The end GC (-0.0001), the CpG-end fraction, the per-chromosome GC (-0.0004) and the fragment-length profile (+0.0017) carry nothing. Controls: the permuted family falls to 0.9529 (the width alone lowers the AUC), the shared foldwise label null reads 0.4967-0.5004 for every arm, the true-confound control reads 0.4534-0.4788. The carrier was first identified on a 117-sample subset (0.9238 for the 6-mer profile against the subset base's 0.8834) and then confirmed on the cohort | `fragment_feature_families_cohort.json`, `fragment_feature_families.json` |
| **What role does the 6-mer profile play?** (the family alone, the base alone, and the two together, at three PCA budgets) | **in-domain it fits the cohort better than the base**: on its own the 6-mer end profile reads **0.9917** against the base's **0.9684** (+0.0233, paired p = 0.0002, 5/5 seeds) -- higher than the base *and* higher than the two together (0.9875), because the 63,246 base dimensions crowd out the family's directions in the same 200-component PCA. Its spread is tighter than the base's (0.0016 against 0.0089) and it barely moves with a wider budget (0.9917 to 0.9926 against the base's 0.9684 to 0.9736). The same holds for the shorter families: the 4-mer alone reads 0.9860 (against 0.9788 when the base is added) and the 5-mer alone 0.9896 (against 0.9835) -- so the configuration this repository has quoted as "the profile plus the 4-mer block" was being diluted by the profile. Controls: the family's own permutation reads 0.4840, the shared label null 0.4992, the true-confound 0.4656/0.4823, and the depth and coverage control is clean -- the number of observed 6-mers reads 0.5000, exactly chance, and neither it nor the distribution's entropy adds anything to the family | `fragment_representation_role.json`, `fragment_representation_role_motif5.json`, `fragment_representation_role_motif4.json` |
| **Does any of it transfer?** (the repository's own leave-one-study-out benchmark, with the representation swapped) | **no** -- the families read 0.5460 (6-mer) and 0.5776 (4-mer) on an unseen study, against a permuted family at 0.53 and a permuted-label null at 0.52, while the base they beat in-domain transfers at **0.9361**; in the other direction 0.5781 and 0.5857 against the base's 0.6805. The per-cancer breakdown on the held-out publication agrees (LUAD 0.6881 and PAAD 0.5884 with the family, against 0.7301 and 0.8412 for the base). **The in-domain lift was a fit to the training cohort, not a better representation**: the family's in-domain per-cancer table even reads CRC 1.0000, the signature of a representation that has memorised the cohort. So there is no third representation -- the GC-corrected 5-channel profile stays the one, and the motif block's in-domain lift may not be quoted as a representation gain | `fragment_family_transfer.json`, `fragment_family_transfer_motif4.json` |
| **The methylation structure channel inside the fusion layer** | the channel is wired into the existing `regularized_late_fusion_3`'s `meth` slot and measured with the shuffled-channel, noise-channel and label-permutation controls. On the only paired cross-platform cohort in this repository (publication 7: 31 libraries, 25 patients, all 31 SRA run ids matched) the fused model reads **0.9487 ± 0.0038** -- and the shuffled-channel (0.9624) and noise-channel (0.9625) controls do **not** lower it, so no part of that number is attributable to the methylation channel. On GSE124600, where the channel has power, the fused model reads **0.9102 ± 0.0032** against the called-locus count's 0.7688, and falls back to that count when the channel is permuted (0.7587) or replaced by noise (0.7589). The cross-study benchmark cannot host the channel at all: the id overlap between the 627-sample cohort and every methylation cohort here is **zero** | `structure_channel_fusion.json` |
| **Is the headline a sequencing-depth artefact?** (the flagship cohort, measured three ways with controls) | **no** -- with the depth axis regressed out of the features (per study, on the train folds only) the headline reads **0.9668** against the base's 0.9684; with the depth regressed out of the score it reads 0.9612; and the depth alone reads 0.5018, with a median 39,503,181 fragments in the cancers against 37,946,867 in the controls. A model trained on the deep half and scored on the shallow half reads **0.9097**, but a size-matched *random* split reads **0.9464**, so the depth-specific part of the drop is 0.0367 and the rest is the cost of halving the training set; trained inside the shallow half it reads 0.9241. Scored inside four depth strata the AUC is flat -- **0.9722** in the shallowest quartile (median depth 30,090,606) against 0.9686 in the deepest. So the assay can run shallow, provided the screen is trained at the depth it runs at | `fragment_depth_invariance.json` |
| **Does the HCC signal survive a liver-disease control?** (the retrospective tier: HCC against hepatitis B and cirrhosis plasma, scored by the benchmark's own fold models) | **yes, and more** -- against the liver-disease controls the AUC is **0.9894** (CI 0.9825-0.9963) against **0.9715** for the healthy controls, so the headline is not a healthy-control artefact; the study-matched healthy contrast (HCC against the 32 Jiang healthy controls, both arms in one study) reads **0.9581**, so the mixed contrast is the easier one. **The control cohort is complete** -- all 103 hepatitis-B and cirrhosis samples -- and the calibration slope against them is **0.9821**, against 0.613 against healthy controls: the same model, the same folds, over-confident against healthy volunteers and nearly calibrated against liver-disease patients | `beachhead_arms.json` |
| **Do the beachhead's arms separate the classes, and by how much?** (the standard evaluator: AUC with a DeLong CI, sensitivity at fixed specificities, PPV/NPV at a stated prevalence, calibration, the decision curve) | the evaluator **reproduces the committed headline exactly** -- 0.9684 -- or it refuses to report anything else, which is what makes it usable as a comparator. On the 627-sample cohort the pooled AUC is 0.9715 (CI 0.9604-0.9826) with sensitivity 0.9421 at 90% specificity, and the PPV and NPV are stated at the LR-3 malignancy prevalence of 0.2407 rather than at the cohort's own prevalence. The calibration slope is **0.613**, i.e. the scores are over-confident, which the repository's own literature on decision-curve analysis says matters as much as the ranking | `beachhead_arms.json` |
| **What does the assay cost in reads?** (the specification, turned into arithmetic from the cohort's measured depth) | the cohort's *measured* depth is 2.1x genome coverage -- a median 38,774,835 fragments of a median 167 bases -- which is **77,549,670** reads and 11.632 Gb, so the benchmark's own depth sits inside the published $500-1,500 band for 50M-100M reads. The panel arm is priced at both depths the repository has actually measured rather than the range it quotes, and its width is derived from the repository's own measured panel geometry -- 199 loci (the cohort's median tumour-informed panel) at 9,000 bp of capture per locus, 1,791,000 bp in total, with the capture width stated as an input: 107,245,509 reads at 5,000x (1.383x the whole-genome benchmark) and 1,072,455,090 at 50,000x, i.e. **13.829x** the benchmark's. Tens of thousands of times deep over a small target buys far more depth per locus than a genome-wide assay does, so the two designs are not interchangeable and the whole-genome arm is already the cheap one | `beachhead_arms.json` | The beachhead's **standard evaluator** run on the benchmark cohort: the AUC with a DeLong CI (0.9715, CI 0.9604-0.9826), sensitivity at fixed specificities (0.9421 at 90%), the operating points with their PPV and NPV at the LR-3 malignancy prevalence of 0.2407, the calibration slope (0.613 -- the scores are over-confident), the decision curve's net benefit, and the reproduction of the committed headline (0.9684) as the precondition for reporting anything at all |
| **What do the confounders do to the score?** (the beachhead's confounders, one arm per confounder, measured on the real specimens) | the GC correction **costs** accuracy rather than gaining it -- **0.9684** with the correction against **0.9770** without -- and the attribution experiment says what the cost actually is: **not** the GC axis (which carries no class signal at all, 0.4506 mixed and 0.5098 inside one study) but the per-sample median normalisation the correction drops. **13.2%** of the representation's variance sits between the two studies. The liver-disease controls score *below* the healthy ones (**0.3560**) while HCC scores above both, so the score is monotone in liver severity -- which is why a score in an LR-3 population has to be read against the patient's liver disease rather than on its own. The nodule size, LI-RADS, AFP and Child-Pugh **cannot be measured at all**: no cohort here carries them | `beachhead_confound_stress.json` |
| **The beachhead's own arms on the recommended channel** (the same four contrasts, both cohorts loaded through the same channel) | the per-sample-normalised channel separates every contrast well -- HCC vs healthy **0.9813**, HCC vs the Jiang healthy controls **0.9819**, HCC vs hepatitis B and cirrhosis **0.9590**, HCC vs every control **0.9750** -- but its calibration slope against the liver-disease controls is **0.509** against the corrected arm's 0.9821. So the two channels fail in different places: the corrected one fails the transfer (inverted on a held-out publication), this one fails the calibration, which is what the protocol's recalibration step is for | `beachhead_arms_per_sample_normalised.json` |
| **Which representation does this project stand behind?** (the 0.9684 against the 0.9770 question, measured) | **the per-sample-normalised channel**, and the reason is transfer, not the in-cohort number: on the held-out publications the per-sample-normalised arm reads **0.9444** on publication 7 and **0.7385** pooled, while the GC-corrected arm reads **0.2991** and **0.5261** -- the corrected arm *inverts* on publication 7 (CI 0.1108-0.4874, excluding chance). The control: the per-sample-normalised arm reproduces the committed external numbers exactly. The decision, the evidence and the list of artifacts to re-measure are in [`docs/beachhead/GC_ARM_DECISION.md`](../docs/beachhead/GC_ARM_DECISION.md) | `gc_arm_external_transfer.json`, `gc_axis_attribution.json` |
| **Do the longitudinal arms work, and what is the calibration worth?** (six arms on a **synthetic** cohort, because no cohort available to this repository contains a patient with two draws) | in the scenario where the signal is planted in the delta, the calibrated delta arm reads **0.7209** where the single-sample arm reads **0.5443**; the uncalibrated delta arm's **0.7718** is the same signal plus the batch confound that the per-batch calibration removes. Every number here is a property of the generator -- the artifact's `evidence` field says `simulation` | `beachhead_longitudinal_simulation.json` |
| `sequencing_cost_model.json` |

Three tumor-naive benchmarks exist, each in its own artifact and not
interchangeable: 0.9684 GC-corrected (the headline), 0.9770 legacy
no-GC, and 0.9761 GC-corrected with the 4-mer motif block.

---

## Honest limitations

- ❌ **No clinical validation on a real patient plasma cohort.** The
  external validation above is on *public* plasma cfDNA from FinaleDB —
  a different kind of evidence. A wet-lab cohort is the missing piece,
  and it is what the collaboration notice in the top-level `README.md`
  asks for.
- ❌ **The held-out external AUCs are a late-stage transfer result.**
  The public records place publication 1's 52 cancer samples at Stage IV
  and publication 9 at metastatic disease, and no case in the held-out
  cohort is placed at Stage I by the records that were read
  (`external_cohort_stage_annotation.json`). So those AUCs say nothing
  about early detection; the stage breakdown the repository wants
  remains a gap, and the one cohort with a stage gradient — the PHTS
  screening cohort — has no class signal at all.
- ❌ **The mutation-informed channel's plasma reads are simulated**
  (Poisson-sampled at a target ctDNA fraction); only the mutations
  themselves are real. The tumor-naive channel runs on real plasma.
- ❌ **No validated tissue-of-origin result.** The module
  (`src/tissue_deconv/`) exists and is wired into the fusion, but its
  29-tissue reference atlas is synthetic because the real cfSort atlas
  is not in this repository, and no tissue-of-origin artifact is
  committed.
- ❌ **No head-to-head against Guardant360 or Grail** on the same blood
  draws.
- ❌ **No ComBat / limma empirical-Bayes harmonization comparison** (the
  `sva` / `pycombat` dependency is not taken).
- ❌ Production and regulatory framing; single-source funding; no second
  author.

What *is* reproducible: every figure in the table above, from the
artifacts named in it.

---

## How to reproduce

```bash
# The paper's reproduction driver: regenerates every quoted artifact and
# compares the regenerated numbers with the committed ones.
cd /path/to/deepcatch
bash paper/REPRODUCE.sh

# Quick variant (fewer seeds, looser tolerances)
bash paper/REPRODUCE.sh --quick

# The older end-to-end pipeline
bash RUN_ALL.sh
```

`paper/REPRODUCE.sh` needs the extracted FinaleDB feature cache
(`DEEPCATCH_FEATURES_DIR`) and the labels file (`DEEPCATCH_LABELS`); see
`paper/REPRODUCE.md`.

---

## File index

| File | Description |
|---|---|
| `cross_study_finallydb_gc_corrected.json` | **Headline** tumor-naive cross-study benchmark (GC-corrected) |
| `cross_study_finallydb.json` | Legacy tumor-naive benchmark, no GC correction |
| `cross_study_finallydb_with_motifs.json` | The same benchmark with 4-mer end motifs |
| `cross_study_finallydb_shuffled_control.json` | Shuffled-label null control |
| `cross_study_loso.json` | Leave-one-study-out transfer |
| `external_validation_finaledb.json` | Held-out external validation on publications 1 / 7 / 9 |
| `external_cohort_stage_annotation.json` | The **stage** of that held-out cohort, read from the public records that describe each publication: publication 1's GEO extract protocol says the plasma came from 52 individuals diagnosed with Stage IV, of whom the model scores 43 as cancer and 9 as controls, publication 9 is metastatic by its paper's title, and publication 7's per-sample annotation was not reachable from here. Each entry carries the record it came from, the sentence it says, and the date it was read — which is what makes "no case in the held-out cohort is Stage I" checkable rather than asserted |
| `external_cohort_zenodo_ccrcc.json` | A **second external family**: ccRCC plasma from Zenodo 10.5281/zenodo.21269430 (AUC 0.9444, exact permutation p = 0.0043; all six patients are pT3a, the absolute threshold does not travel, and the cohort's depth confound is measured: depth alone separates the arms at AUC 0.8333, the model's separation survives it at 0.9722) |
| `zenodo_cfdna_survey.json` | The Zenodo-side public-data survey: the queries, their hit counts and the candidate records that were read |
| `zenodo_endmotif_prep.json` | The end-motif tables unpacked: 223 samples (87 healthy, 136 cancer across breast, NSCLC and metastatic colorectal) with their per-sample 4-mer frequencies in the repository's own motif order |
| `external_cohort_zenodo_endmotif.json` | The end-motif cohort, scored **with its confound control**: the class AUCs look strong (0.8207 on the published CC-/CA-end statistic, 0.9958 within the cohort) and the same 256 features separate two CANCER groups from different studies at 0.9996, so the study structure is larger than any class effect and none of the class AUCs can be read as a cancer signal |
| `zenodo_sauna_prep.json` | The SAUNA cohort's **preparation**: nine colorectal plasma files at 15-33x, hg38, 148-307 M fragments each, every one showing the nucleosome ladder (these libraries are not size-selected, so in four of the nine the di-nucleosome peak is the taller one) |
| `external_cohort_zenodo_sauna.json` | The cohort with a **graded** cancer label: the tumour-naive model's score tracks the tumour fraction within the seven CRC samples (Spearman rho **0.8154**, p = **0.0355**); over all nine it is 0.6611 with p = 0.0641, which does not reach significance, the short/long ratio carries more of it still (rho **0.9643** within the CRC samples, p = **0.00305**), and the one patient sampled three times has a short/long ratio that rises monotonically with the tumour fraction. The binary contrast (7 CRC vs 2 benign, 0.7143) is far too thin to quote alone -- the gradient is the readout |
| `zenodo_phts_prep.json` | The Cleveland Clinic PHTS cohort's **preparation**: the deposit's files are BEDPE and had to be converted to fragment form, the deposit is mapped to **hg19** while the feature grid is hg38 (0.433% of fragments dropped), and every sample shows the nucleosome ladder |
| `zenodo_immunotherapy_prep.json` | The immunotherapy cohort's **preparation**: 184 of the deposit's 185 longitudinal plasma samples (68 patients, six academic centres, pembrolizumab), their 256 4-mer end-motif frequencies in the repository's motif order, the study's own rMDS per 500 kb bin, and the DELFI channel -- with the study's filters (50-350 bp, MAPQ >= 30) applied, because the deposited files carry every length and every MAPQ, and the ENCODE blacklist exclusion not applied, because the track is not in the deposit |
| `external_cohort_zenodo_immunotherapy.json` | The treatment-response cohort, scored **with its confound control**: the study's own metric finds **0 of 5,527** bins differential between immunotherapy responders and non-responders at FDR < 0.1 (the paper reports 1,080), and the classifier is at AUC **0.3373** -- 0.4162 with the study's own batch correction -- while the same features separate two collection centres that **share** a response label at **0.9813**, and the centres' responder fractions run from 0.35 to 0.79. The cohort's structure is the centre; the depth is not what does the separating either (depth alone 0.4530, and with the depth regressed out 0.3356) |
| `external_cohort_zenodo_phts.json` | A **third external family**, and the only fragment cohort scored whose stage labels span a gradient: 99 PHTS screening plasmas from Zenodo 10.5281/zenodo.15109495. The tumour-naive model does **not** separate them (AUC 0.4506, CI95 [0.3343, 0.5669], sampled permutation p = 0.80) and a model fitted inside the cohort does not separate either (AUC 0.5465, CI95 [0.4319, 0.6612]) — so this cohort has no class signal to find and is not a valid external test in either direction. The depositor's published effect shows up in the highest-burden arm only (short/long ratio AUC 0.6455, CI95 [0.5008, 0.7901]) The "pre-diagnosis" arm (n=9) was drawn 1-7 days before the diagnosis, so the cohort's longest lead time is 7 days: it is not a lead-time arm |
| `geo_gse124600_cohort.json` | The GEO survey's GSE124600 record, **measured** from the deposited files: 142 cancer + 132 control = 274 plasma samples with `crc grade: Stage_I` / `Stage_II` / `Stage_III` / `Stage_IV`, and the methylation matrices' coverage |
| `methylation_cohort_geo_gse124600.json` | What the GSE124600 methylation matrix **contains**: a methylated-CpG call matrix, the only class signal being the called-CpG count (AUC 0.7688), and the negative answer on the stage breakdown (the count does not rise with stage, rho 0.0961) |
| `structure_channel_fusion.json` | The **structure channel inside the fusion layer**, with the controls that qualify it: the paired publication-7 cohort (31 libraries, 25 base samples; every SRA run id matched between the fragmentomics manifest and the methylation cohort, so the two channels describe the same samples), the same fusion measured on GSE124600 where the channel has power (fused 0.9102 against the called-locus count's 0.7688, with the shuffled-channel control at 0.7587 and the noise-channel control at 0.7589), the label-permutation null from the repository's single implementation, the depth controls (this cohort's methylation data is a coverage mask), and the measured zero overlap between the cross-study benchmark's ids and every methylation cohort in this repository |
| `cross_study_motif_cache_complete.json` | The **motif configuration measured on a complete cache** (627 of 627 vectors, twice: the legacy sampling and a genome-wide one), with the design that separates the two confounds -- how many samples carry a vector and how much of the genome a vector covers. It carries the answer to the question the plan had left open: the committed +0.0077 was the **cache's own state** (the samples not yet fetched were systematically the cancer ones, because the FinaleDB sample ids sort by class), and on a complete cache the configuration reads 0.9779 +/- 0.0017 against the base's 0.9684, with the shuffled-motif (0.9658), library-depth (0.9683), noise-column (0.9652), PCA-seed (0.9778) and true-confound (0.467-0.474) controls all clean |
| `geo_gse124600_ai_early_detection.json` | What a **model** reads from the same matrix: out-of-fold detection AUC **0.9159** (CI95 0.8821-0.9446) against the called-locus count's 0.7688 (DeLong p = 6.9e-11, foldwise permuted-label null 0.5506), Stage I **0.8558** (CI95 0.7892-0.9187) against the count's 0.7130, and a stage trend the count does not have (Spearman **0.2414**, p = 0.0038, against 0.0961, p = 0.26). The tumour origin is unverified: the tissue-trained classifier transfers to plasma at 0.5508, the two tissue classes sit in disjoint SRA accession blocks, and the patient pairing is not established (10 of 19 stage labels agree) |
| `fragment_depth_invariance.json` | Is the **flagship number a sequencing-depth artefact**? The three readings and their controls: the score-level reading (the score regressed on the depth: 0.9612), the feature-level reading (the depth regressed out of the features per study, on the train folds only: **0.9668** against the base's 0.9684), the depth alone (0.5018), the deep-to-shallow transfer with its size-matched random-split control (**0.9097** against **0.9464**), the shallow-to-shallow arm (0.9241), and the depth-stratified AUCs (flat: **0.9722** in the shallowest quartile against 0.9686 in the deepest) |
| `depth_split_balance_check.json` | The **class-balance check** on the depth split: the depth arm and the random-split control are only comparable if they have the same test-set composition, and splitting on the depth alone does not guarantee that (the cancers are the deeper libraries -- the unstratified deep half is 62.7% cancer against the cohort's 57.9%). The unstratified split reads 0.8897 and overstates the depth-specific part of the drop as 0.0567; the label-stratified split reads 0.9097 and the depth-specific part is **0.0367** |
| `sequencing_cost_model.json` | The assay's **cost in reads**, computed from the cohort's measured depth rather than assumed: 2.1x genome coverage, a median 38,774,835 fragments of a median 167 bases, **77,549,670** reads and 11.632 Gb for the benchmark arm ($775.50-$1,163.25), against 107,245,509 reads for the 5,000x panel the repository has measured and 1,072,455,090 (**13.829x** the benchmark) for the 50,000x one -- with the panel's width derived from the repository's own measured panel geometry (199 loci x 9,000 bp) rather than assumed |
| `per_cancer_sens_at_spec.json` | Per-cancer-type AUC, sens@spec and PPV |
| `fusion_ablation_isotonic.json` | Cross-repo fusion ablation (10 seeds) |
| `decision_curve.json` | Decision-curve operating points |
| `methylation_cohort_channel.json` | Methylation channel measured on real public fragments (a null) |
| `methylation_channel_diagnosis.json` | The depth/coverage diagnostics the null rests on |
| `cross_platform_readiness_probe.json` | The **measured** cross-platform readiness: which of FinaleMe's components are on this machine and which are not, so the state in `docs/CROSS_PLATFORM_READINESS.md` is a number rather than prose |
| `harmonization_check.json` | Harmonisation and true-confound controls |
| `real_tcga_validation.json` | Mutation-informed panel validation |
| `cadd_*.json` | CADD scoring and per-subgroup panel results |
| `publication_readiness.json` | FinaleDB infrastructure and per-publication readiness |
| `*.png`, `ensemble_waterfall.png` | Figures |
| `REPRODUCE_REPORT.md` | The last run of the **older** `scripts/reproduce_all.sh` benchmark pipeline (2026-09-28). The numbers the manuscript quotes are proven by `paper/REPRODUCE.sh`, which re-runs every quoted script and then compares the regenerated numbers against the committed ones — a report from the older pipeline is not evidence that anything was reproduced |

`*.json` artifacts are gitignored by default and the ones this project
quotes are force-added; the raw validation JSONs are regenerated by the
scripts.

---

*Last updated: 2026-11-24 (v2.3.0). Every figure above is quoted from
the artifact named beside it.*
