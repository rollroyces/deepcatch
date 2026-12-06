# Data requirements

> Moved here from `README.md` on 2026-12-06 so the front page can stay short.
> Nothing was deleted — this is the same table the README carried.

| Channel | Required data | Source |
|---|---|---|
| **Feature cache (the input to every headline number)** | `cfdna-fragmentomics-pipeline/data/features/` — 627 samples × 5 channels | **built by `run_cross_study.py` from the public FinaleDB API; in *neither* repository** (Installation step 2) |
| Fragmentomics 5-channel | BAM / FASTQ (WGS) | FinaleDB (pubs 6 + 8), TCGA WXS |
| GC / mappability correction | Reference GC track (hg19/hg38) | ENCODE, UCSC goldenPath |
| 4-mer end motifs (`--include-motifs`) | End 5-mer counts from .bam | derived from BAM |
| Mutation panel (`scripts/cadd_*`) | TCGA-LUAD per-aliquot masked MAFs (5,738 mutations) | GDC open-access |
| CADD scoring | CADD v1.7 PHRED TSV | [Kircher 2014](https://doi.org/10.1038/ng.2892), CC BY-NC-SA 4.0 |
| GNN methylation | per-CpG β values | FinaleMe-imputed from FinaleDB fragments (real); TCGA/GEO arrays not yet wired |
| Tissue deconvolution | `cfSort` tissue atlas | [stephenrcraig/cfSort](https://github.com/stephenrcraig/cfSort) |

If you don't have real cfDNA data, `MultiModalDataGenerator` (foundation) and `TissueAtlas` (deconv) ship synthetic fallbacks so the whole pipeline runs offline. **Cancer-vs-healthy AUC numbers from synthetic data are NOT comparable to the open-data cross-study numbers in the README — see "What is NOT in this repo" in [`MODEL.md`](../MODEL.md).**

---

Back to the front page: [`README.md`](../README.md) · Chinese front page: [`README.zh-CN.md`](../README.zh-CN.md)
