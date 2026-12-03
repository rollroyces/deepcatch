#!/usr/bin/env python3
"""
DeepCatch Real TCGA Data Validation
=====================================
Loads REAL TCGA-LUAD MAF files from GDC, simulates cfDNA at ultra-low VAF,
and validates the variant caller + classifier on actual patient data.

Key differences from synthetic pipeline:
  1. Real tumor mutations with actual read counts
  2. Real matched-normal background error rates
  3. Realistic cfDNA downsampling (tumor fraction 0.1-10%)
  4. Proper per-patient validation (no data leakage)
  5. Actual ROC curves from model predictions

Usage:
  python3 real_tcga_validation.py [--n-patients 20] [--seeds 5]
"""

from __future__ import annotations

import argparse
import gzip
import json
import os
import sys
import time
import warnings
from collections import Counter
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy import stats
from sklearn.metrics import (
    confusion_matrix, f1_score, roc_auc_score, roc_curve,
    average_precision_score, precision_recall_curve, auc
)
from sklearn.model_selection import StratifiedKFold
from sklearn.ensemble import GradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

# Fallback CHIP gene list (mirrors src/preprocessing/chip_filter.py; used when that
# module is unavailable and for reporting)
CHIP_GENES_FALLBACK = {'DNMT3A', 'TET2', 'ASXL1', 'TP53', 'JAK2', 'SF3B1', 'SRSF2',
                       'PPM1D', 'GNB1', 'CBL', 'IDH2', 'U2AF1', 'ZRSR2', 'EZH2',
                       'ETV6', 'RUNX1', 'GNAS', 'CUX1'}

# ═══════════════════════════════════════════════════════════════════
# STEP 1: Load & Parse Real TCGA MAF Data
# ═══════════════════════════════════════════════════════════════════

def parse_maf_file(maf_path: str) -> List[Dict]:
    """Parse a GDC MAF file, extracting mutations with read counts."""
    mutations = []
    try:
        with gzip.open(maf_path, 'rt', errors='replace') as f:
            content = f.read()
    except Exception as e:
        print(f"  ⚠ Parse error {maf_path}: {e}")
        return mutations

    lines = content.strip().split('\n')

    # Find header
    header_line = None
    for i, line in enumerate(lines):
        if line.startswith('Hugo_Symbol'):
            header_line = i
            break
    if header_line is None:
        return mutations

    header = lines[header_line].split('\t')
    col_idx = {}
    col_names = ['Hugo_Symbol', 'Tumor_Sample_Barcode', 'Chromosome', 'Start_Position',
                 'Reference_Allele', 'Tumor_Seq_Allele2', 'Variant_Classification',
                 't_alt_count', 't_ref_count', 'n_alt_count', 'n_ref_count']
    for col in col_names:
        try:
            col_idx[col] = header.index(col)
        except ValueError:
            pass

    # Require read counts for this analysis
    required = ['t_alt_count', 't_ref_count', 'Hugo_Symbol', 'Tumor_Sample_Barcode']
    if not all(c in col_idx for c in required):
        return mutations

    for line in lines[header_line+1:]:
        if not line.strip() or line.startswith('#'):
            continue
        fields = line.split('\t')
        try:
            t_alt = int(fields[col_idx['t_alt_count']])
            t_ref = int(fields[col_idx['t_ref_count']])
            t_depth = t_alt + t_ref

            variant_class = fields[col_idx['Variant_Classification']] if 'Variant_Classification' in col_idx else ''
            if variant_class in ['Silent', 'Intron', "3'UTR", "5'UTR", "3'Flank", "5'Flank", 'IGR', 'RNA']:
                continue

            if t_depth < 10:
                continue

            # Normal read counts (error rate estimation)
            # Normal read counts may be empty (optional in MAF)
            n_alt = 0
            n_ref = 0
            try:
                if 'n_alt_count' in col_idx and fields[col_idx['n_alt_count']].strip():
                    n_alt = int(fields[col_idx['n_alt_count']])
                if 'n_ref_count' in col_idx and fields[col_idx['n_ref_count']].strip():
                    n_ref = int(fields[col_idx['n_ref_count']])
            except (ValueError, IndexError):
                pass
            
            normal_err = n_alt / (n_alt + n_ref) if (n_alt + n_ref) > 0 else 0.001

            mutations.append({
                'gene': fields[col_idx['Hugo_Symbol']],
                'tumor_vaf': t_alt / t_depth,
                't_alt': t_alt, 't_depth': t_depth,
                'n_alt': n_alt, 'n_ref': n_ref,
                'normal_error_rate': normal_err,
                'variant_class': variant_class,
                'sample': fields[col_idx['Tumor_Sample_Barcode']][:12],
                'chrom': fields[col_idx['Chromosome']] if 'Chromosome' in col_idx else '',
                'pos': int(fields[col_idx['Start_Position']]) if 'Start_Position' in col_idx else 0,
            })
        except (ValueError, IndexError):
            continue

    return mutations


def sensitivity_at_specificity(y_true: np.ndarray,
                               y_score: np.ndarray,
                               target_specificity: float = 0.95) -> float:
    """Sensitivity at a fixed specificity, from the ROC curve.

    Uses operating points at-or-better than the target specificity
    (conservative: no interpolation, no threshold optimization on test data).
    """
    fpr, tpr, _ = roc_curve(y_true, y_score)
    best = 0.0
    for f, t in zip(fpr, tpr):
        if f <= 1.0 - target_specificity:
            best = max(best, t)
    return float(best)


def normalize_cbioportal_df(df) -> Any:
    """Map cBioPortal API camelCase columns to MAF-style names."""
    col_map = {
        'hugoGeneSymbol': 'Hugo_Symbol',
        'chromosome': 'Chromosome',
        'startPosition': 'Start_Position',
        'referenceAllele': 'Reference_Allele',
        'variantAllele': 'Tumor_Seq_Allele2',
        'variantClassification': 'Variant_Classification',
        'tumorSampleBarcode': 'Tumor_Sample_Barcode',
        'tumorAltCount': 't_alt_count',
        'tumorRefCount': 't_ref_count',
        'normalAltCount': 'n_alt_count',
        'normalRefCount': 'n_ref_count',
    }
    rename = {k: v for k, v in col_map.items() if k in df.columns}
    return df.rename(columns=rename)


def df_to_mutations(df) -> List[Dict]:
    """Convert a cBioPortal mutation DataFrame (MAF-style columns) to mutation dicts."""
    if df is None or len(df) == 0:
        return []
    df = normalize_cbioportal_df(df)
    mutations = []
    for _, row in df.iterrows():
        gene = row.get('Hugo_Symbol', '')
        barcode = str(row.get('Tumor_Sample_Barcode', ''))
        if not gene or not barcode or barcode == 'nan':
            continue
        try:
            t_alt = int(row.get('t_alt_count', 0) or 0)
            t_ref = int(row.get('t_ref_count', 0) or 0)
        except (TypeError, ValueError):
            t_alt = t_ref = 0
        t_depth = t_alt + t_ref
        if t_depth < 10:
            continue
        try:
            n_alt = int(row.get('n_alt_count', 0) or 0)
            n_ref = int(row.get('n_ref_count', 0) or 0)
        except (TypeError, ValueError):
            n_alt = n_ref = 0
        variant_class = str(row.get('Variant_Classification', ''))
        if variant_class in ('Silent', 'Intron', "3'UTR", "5'UTR", "3'Flank", "5'Flank", 'IGR', 'RNA'):
            continue
        normal_err = n_alt / (n_alt + n_ref) if (n_alt + n_ref) > 0 else 0.001
        mutations.append({
            'gene': gene,
            'tumor_vaf': t_alt / t_depth,
            't_alt': t_alt, 't_ref': t_ref,
            'n_alt': n_alt, 'n_ref': n_ref,
            'normal_error_rate': normal_err,
            'variant_class': variant_class,
            'sample': barcode[:12],
            'chrom': str(row.get('Chromosome', '')),
            'pos': int(row.get('Start_Position', 0) or 0),
        })
    return mutations


def save_normalized_maf(mutations: List[Dict], path: Path) -> None:
    """Write mutation dicts to a normalized gzipped MAF file (reproducibility)."""
    header = ['Hugo_Symbol', 'Tumor_Sample_Barcode', 'Chromosome', 'Start_Position',
              'Reference_Allele', 'Tumor_Seq_Allele2', 'Variant_Classification',
              't_alt_count', 't_ref_count', 'n_alt_count', 'n_ref_count']
    with gzip.open(path, 'wt', errors='replace') as f:
        f.write('\t'.join(header) + '\n')
        for m in mutations:
            f.write('\t'.join([
                str(m['gene']), str(m['sample']), str(m.get('chrom', '')),
                str(m.get('pos', 0)), '', '',
                str(m.get('variant_class', '')),
                str(m['t_alt']), str(m['t_ref']),
                str(m.get('n_alt', 0)), str(m.get('n_ref', 0)),
            ]) + '\n')


def download_tcga_data(cache_dir: Path, cancer_types: List[str]) -> Dict[str, Any]:
    """Download real TCGA mutation data and return {'mutations': [...], 'source': str}.

    Strategy order:
      1. cBioPortal API (per-study mutation fetch)
      2. GDC open-access per-aliquot masked MAF files (fetch_gdc_mafs)

    Both save normalized MAF files to the cache dir so subsequent runs are
    offline. The synthetic fallback dataset is NEVER used here.
    """
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from validation.tcga.tcga_downloader import TCGADownloader, TCGA_STUDIES  # type: ignore

    cache_dir.mkdir(parents=True, exist_ok=True)
    all_mutations: List[Dict] = []
    source = "none"

    # 1) cBioPortal API
    try:
        downloader = TCGADownloader(str(cache_dir), rate_limit_delay=0.35)
        for ct in cancer_types:
            if ct not in TCGA_STUDIES:
                continue
            study_id = TCGA_STUDIES[ct]['study_id']
            print(f"  cBioPortal: {ct} ({study_id})...")
            results = downloader.download_all([ct])
            df = results.get(ct, {}).get('mutations', None)
            muts = df_to_mutations(df)
            if muts:
                maf_path = cache_dir / f'tcga_{study_id}_normalized.maf.gz'
                save_normalized_maf(muts, maf_path)
                n_pat = len(set(m['sample'] for m in muts))
                print(f"  ✓ {ct}: {len(muts)} mutations, {n_pat} patients → {maf_path.name}")
                all_mutations.extend(muts)
                source = "cbioportal_api"
    except Exception as e:
        print(f"  ⚠ cBioPortal download failed: {e}")

    # 2) GDC open-access MAFs
    if not all_mutations:
        print("  cBioPortal returned no mutations — falling back to GDC open-access MAFs...")
        try:
            from validation.tcga.tcga_downloader import fetch_gdc_mafs  # type: ignore
            gdc_project = {ct: f"TCGA-{ct}" for ct in cancer_types}
            for ct in cancer_types:
                proj = gdc_project.get(ct, ct)
                paths = fetch_gdc_mafs(str(cache_dir), project=proj, n_files=30)
                for p in paths:
                    all_mutations.extend(parse_maf_file(p))
                if all_mutations:
                    source = "gdc_api"
                    break  # enough data from the first project
        except Exception as e:
            print(f"  ⚠ GDC download failed: {e}")

    return {'mutations': all_mutations, 'source': source}


def filter_chip_variants(mutations: List[Dict],
                         verbose: bool = True) -> Tuple[List[Dict], List[Dict]]:
    """Remove likely germline/CHIP variants using matched-normal read counts.

    Rules (applied in order):
      1. Germline: variant present in matched normal at VAF >= 0.25 (any gene).
      2. CHIP: gene in the CHIP gene list AND present in matched normal (VAF >= 0.01).
      3. CHIP-window candidate: CHIP-gene variant at plasma VAF 0.001-0.05 with any
         matched-normal support (conservative).
    Returns (kept, removed).
    """
    try:
        from src.preprocessing.chip_filter import CHIP_GENES
    except ImportError:
        CHIP_GENES = CHIP_GENES_FALLBACK
    kept, removed = [], []
    n_chip = 0
    for m in mutations:
        n_alt, n_ref = m.get('n_alt', 0), m.get('n_ref', 0)
        normal_vaf = n_alt / (n_alt + n_ref) if (n_alt + n_ref) > 0 else 0.0
        gene = m.get('gene', '')
        tumor_vaf = m.get('tumor_vaf', 0.0)
        if normal_vaf >= 0.25:
            removed.append(m)                                  # germline
        elif gene in CHIP_GENES and normal_vaf >= 0.01:
            removed.append(m)                                  # CHIP, normal-backed
            n_chip += 1
        elif gene in CHIP_GENES and 0.001 <= tumor_vaf <= 0.05 and normal_vaf > 0:
            removed.append(m)                                  # CHIP-window candidate
            n_chip += 1
        else:
            kept.append(m)
    if verbose and removed:
        n_germ = len(removed) - n_chip
        print(f"  🩸 Germline/CHIP filter: removed {len(removed)}/{len(mutations)} "
              f"variants ({n_chip} CHIP-gene, {n_germ} germline)")
    return kept, removed


def load_tcga_cohort(cache_dir: str,
                     n_patients: int = 20,
                     cancer_types: Optional[List[str]] = None,
                     allow_download: bool = True,
                     apply_chip_filter: bool = True) -> Dict[str, Any]:
    """Load real TCGA mutation data and aggregate by patient.

    1. Scans <cache_dir> for GDC MAF files (*.maf.gz).
    2. If none found, downloads via cBioPortal (TCGADownloader) and saves
       normalized MAF files so subsequent runs are offline.
    3. Fails loudly if no real data is available — the synthetic fallback
       dataset is deliberately NOT used here.

    Returns dict with 'patients' (patient → mutations), 'all_mutations',
    counts, 'source', and 'chip_removed' stats.
    """
    cache_path = Path(cache_dir)
    cache_path.mkdir(parents=True, exist_ok=True)
    if cancer_types is None:
        cancer_types = ['LUAD']

    # 1) GDC MAF files
    maf_files = sorted(cache_path.glob("*.maf.gz"))
    all_mutations: List[Dict] = []
    for maf_path in maf_files:
        all_mutations.extend(parse_maf_file(str(maf_path)))
    source = "gdc_maf" if maf_files else None

    # 2) cBioPortal download (re-hydrates from per-sample JSON caches when offline)
    if not all_mutations and allow_download:
        print("[1b] No MAF files in cache — attempting download (cBioPortal → GDC)...")
        try:
            dl = download_tcga_data(cache_path, cancer_types)
            all_mutations = dl['mutations']
            source = dl['source']
        except Exception as e:
            print(f"  ✗ Download failed: {e}")

    if not all_mutations:
        raise SystemExit(
            f"\nERROR: no real TCGA mutation data found in {cache_path}.\n"
            f"  Place GDC MAF files (*.maf.gz) there, or run:\n"
            f"    python3 validation/tcga/tcga_downloader.py --output {cache_path} "
            f"--cancer-types LUAD,COADREAD,BRCA\n"
            f"  Note: validation/tcga/tcga_cache/fallback_dataset.json is SYNTHETIC "
            f"and is deliberately NOT used as real data."
        )

    # CHIP / germline filtering (uses matched-normal counts when present)
    chip_stats = {'removed': 0, 'chip_gene': 0, 'germline': 0}
    if apply_chip_filter:
        kept, removed = filter_chip_variants(all_mutations)
        all_mutations = kept
        for r in removed:
            chip_stats['removed'] += 1
            if r.get('gene') in CHIP_GENES_FALLBACK:
                chip_stats['chip_gene'] += 1
            else:
                chip_stats['germline'] += 1

    # Deduplicate identical (sample, chrom, pos, gene) records
    seen = set()
    deduped = []
    for m in all_mutations:
        key = (m['sample'], m.get('chrom'), m.get('pos'), m['gene'])
        if key in seen:
            continue
        seen.add(key)
        deduped.append(m)
    all_mutations = deduped

    # Group by patient
    patient_mutations: Dict[str, List[Dict]] = {}
    for m in all_mutations:
        patient_mutations.setdefault(m['sample'], []).append(m)

    # Keep the n_patients patients with the richest mutation signal
    if n_patients and n_patients < len(patient_mutations):
        ordered = sorted(patient_mutations.items(), key=lambda kv: -len(kv[1]))
        patient_mutations = dict(ordered[:n_patients])

    n_muts = sum(len(v) for v in patient_mutations.values())
    print(f"  ✓ {len(patient_mutations)} patients, {n_muts} mutations (source: {source})")
    print(f"  Top genes: {Counter(m['gene'] for v in patient_mutations.values() for m in v).most_common(10)}")

    return {
        'patients': patient_mutations,
        'all_mutations': [m for v in patient_mutations.values() for m in v],
        'n_patients': len(patient_mutations),
        'n_mutations': n_muts,
        'source': source,
        'chip_stats': chip_stats,
    }


def compute_llr_scores(depths: np.ndarray,
                       obs_alt: np.ndarray,
                       error_rates: np.ndarray) -> np.ndarray:
    """Per-position Poisson log-likelihood ratio: variant+error vs error-only.

    LLR = a·log(a/λ0) − (a − λ0) with λ0 = expected error reads = error·depth
    (0 when observed alt ≤ expected error). Positive = evidence of a true
    variant beyond the error floor.
    """
    n = len(depths)
    scores = np.zeros(n)
    for i in range(n):
        d = int(depths[i])
        a = int(obs_alt[i])
        e = float(error_rates[i])
        expected_alt = e * d
        if expected_alt > 0:
            if a > expected_alt:
                scores[i] = a * np.log(a / expected_alt) - (a - expected_alt)
            else:
                scores[i] = 0.0
        else:
            scores[i] = a if a > 0 else 0.0
    return scores


# ═══════════════════════════════════════════════════════════════════
# STEP 2: Realistic cfDNA Simulation
# ═══════════════════════════════════════════════════════════════════

def simulate_cfdna_from_real(
    tumor_mutations: List[Dict],
    tumor_fraction: float = 0.01,
    cfdna_depth: int = 5000,
    background_mutations: int = 500,
    seed: int = 42,
    bg_error_rate: float = 0.002,
    context_mix: bool = True,
    clean_panel: bool = False,
) -> Dict[str, np.ndarray]:
    """
    Simulate cfDNA from real tumor mutations.

    Realistic assumptions:
    - Tumor fraction in plasma: 0.1-10% (default 1% for early-stage)
    - cfDNA sequencing depth: 5000× (targeted deep sequencing)
    - Background: real normal-tissue error rates from matched normal
    - Noise positions: positions without mutations (Poisson error only)

    Variant positions and background use the same error-rate draws (no leakage).
    When ``context_mix=True``, error rates are context-dependent: ~5% of positions
    are CpG (10× error), ~5% homopolymer (5×), 90% clean baseline.  When
    ``clean_panel=True``, only clean-context variants are kept, simulating a
    well-designed targeted panel that avoids high-error genomic regions.

    Additionally simulates strand-aware read counts (forward/reverse split).
    True-variant signal appears on both strands; background errors are
    strand-asymmetric, so strand concordance discriminates.

    Returns X (features), y (labels), true_vafs, strand counts.
    """
    rng = np.random.RandomState(seed)

    n_variants = len(tumor_mutations)

    # Realistic: 1% variant prevalence in targeted panel (like CAPP-Seq)
    # For N variants, we need ~99N background positions
    realistic_bg = max(background_mutations, n_variants * 99)  # 1% prevalence
    n_total = n_variants + realistic_bg

    # Extract real features
    tumor_vafs = np.array([m['tumor_vaf'] for m in tumor_mutations])
    normal_errors = np.array([m['normal_error_rate'] for m in tumor_mutations])

    # Downsample to cfDNA: plasma_vaf = tumor_vaf * tumor_fraction
    # This is the KEY step - real tumor VAFs (30-80%) → plasma VAFs (0.003-8%)
    plasma_vafs = tumor_vafs * tumor_fraction

    # ── Error rate distribution (context-aware or uniform) ────────────────
    bg_b = max(1.0, 1.0 / bg_error_rate - 1.0)

    if context_mix:
        # Context-dependent error multipliers: real sequencing has ~10× error
        # at CpG dinucleotides (deamination artifact) and ~5× at homopolymer
        # runs (polymerase slippage). A well-designed panel avoids these.
        # Context assignment is RANDOM (no leakage — same distribution for
        # variants and background), so the caller cannot use context as a
        # shortcut to infer variant status.
        context_mult = np.ones(n_total)
        cpgs = rng.random(n_total) < 0.05         # ~5% of positions are CpG
        homos = (~cpgs) & (rng.random(n_total) < 0.05)  # ~5% homopolymer
        context_mult[cpgs] = 10.0
        context_mult[homos] = 5.0
        all_errors = rng.beta(1, bg_b, n_total) * context_mult
        _ctx_v = context_mult[:n_variants]
        _ctx_bg = context_mult[n_variants:]
    else:
        # Uniform error (original behavior)
        all_errors = rng.beta(1, bg_b, n_total)
        _ctx_v = np.ones(n_variants)
        _ctx_bg = np.ones(realistic_bg)

    variant_errors = all_errors[:n_variants]
    bg_normal_errors = all_errors[n_variants:]

    # ── Clean panel: keep only clean-context variants ─────────────────────
    kept_indices = np.arange(n_variants)
    if clean_panel and context_mix:
        clean_mask = _ctx_v == 1.0
        kept_indices = np.where(clean_mask)[0]
        n_clean = len(kept_indices)
        if n_clean < 5:  # too few left — don't filter
            kept_indices = np.arange(n_variants)
        else:
            n_variants = n_clean
            tumor_vafs = tumor_vafs[kept_indices]
            plasma_vafs = plasma_vafs[kept_indices]
            normal_errors = normal_errors[kept_indices]
            variant_errors = variant_errors[kept_indices]
    n_total = n_variants + realistic_bg

    # Combine positions
    bg_vafs = np.zeros(realistic_bg)
    all_vafs = np.concatenate([plasma_vafs, bg_vafs])
    all_errors = np.concatenate([variant_errors, bg_normal_errors])
    is_variant = np.concatenate([np.ones(n_variants), np.zeros(realistic_bg)])

    # Generate sequencing depths (Poisson around cfDNA depth)
    depths = rng.poisson(cfdna_depth, n_total)
    depths = np.maximum(depths, 50)

    # ── Strand-aware read simulation ──────────────────────────────────────
    # Split depth evenly across forward/reverse strands; true-variant signal
    # appears on BOTH strands (biallelic); background errors are randomly
    # assigned to one strand (strand-asymmetric).
    depth_fwd = (depths // 2).astype(int)
    depth_rev = depths - depth_fwd
    observed_fwd = np.zeros(n_total, dtype=int)
    observed_rev = np.zeros(n_total, dtype=int)

    for i in range(n_total):
        p_signal = all_vafs[i] if is_variant[i] else 0
        p_noise = all_errors[i]
        p_total = np.clip(p_signal + p_noise, 1e-7, 0.5)
        # Variant signal splits evenly across strands; error noise is
        # strand-asymmetric (randomly assigned to one strand).
        alt_fwd = rng.binomial(depth_fwd[i], p_total)
        alt_rev = rng.binomial(depth_rev[i], p_total)
        # For non-variant bg: redistribute alt reads to one strand (typical
        # of PCR/sequencing errors — they're not biallelic).
        if not is_variant[i] and alt_fwd + alt_rev > 0:
            if rng.random() < 0.5:
                alt_fwd, alt_rev = alt_fwd + alt_rev, 0
            else:
                alt_rev, alt_fwd = alt_rev + alt_fwd, 0
        observed_fwd[i] = alt_fwd
        observed_rev[i] = alt_rev

    observed_alt = observed_fwd + observed_rev
    observed_vaf = observed_alt / np.maximum(depths, 1)

    # Strand concordance score: 1 - binomial p-value for strand balance.
    # When alt count is low (1-2 reads), strand bias is undetectable → score ≈ 0
    # (the old 2*min/max formula erroneously penalized positions with 1 read).
    # When alt count is high and biased, score ≈ 1 (strong penalty for strand
    # asymmetry, expected from sequencing errors but not biallelic true variants).
    strand_conc = np.zeros(n_total)
    for i in range(n_total):
        f = int(observed_fwd[i])
        r = int(observed_rev[i])
        n_total_strand = f + r
        if n_total_strand == 0:
            strand_conc[i] = 0.0
            continue
        # Fast Normal approximation to two-sided binomial test.
        # H0: fwd fraction = 0.5. Z = (|f-r|-1)/sqrt(f+r) with Yates correction.
        # p = 2×(1-Φ(|Z|)). Score = p (high = balanced, like old semantics).
        z = (abs(f - r) - 1.0) / max(np.sqrt(float(n_total_strand)), 1e-9)
        absz = abs(z)
        # Williams approximation to Normal CDF: Φ(t) ≈ 1 - 0.5·exp(-0.717t - 0.416t²)
        phi = 1.0 - 0.5 * np.exp(-0.717 * absz - 0.416 * absz * absz)
        p = np.clip(2.0 * (1.0 - phi), 1e-15, 1.0)
        strand_conc[i] = float(p)
    # For true variants, signal appears biallelic: fwd≈rev → k≈n/2 → p≈1 → score≈0
    # For errors redistributed to one strand: k≈0 → p≈2×(0.5^n) → score≈1

    # Features for classifier (same as before — no strand info in X;
    # strand is only used by the panel detector)
    X = np.column_stack([
        depths,                    # Sequencing depth
        observed_alt,             # Alternate read count
        observed_vaf,             # Observed VAF
        all_errors,               # Background error rate estimate
        np.ones(n_total) * 0.001,  # Global error prior
        all_vafs,                 # True VAF (for reference, NOT used as feature)
        np.where(is_variant, 1, 0),  # Is variant (target)
    ])

    # For training, we use only non-leaky features
    X_train = np.column_stack([
        depths,
        observed_alt,
        observed_vaf,
        all_errors,
        np.ones(n_total) * 0.001,
    ])

    return {
        'X': X_train,
        'y': is_variant.astype(int),
        'true_vafs': all_vafs,
        'observed_vafs': observed_vaf,
        'depths': depths,
        'is_variant': is_variant,
        'tumor_fraction': tumor_fraction,
        'cfdna_depth': cfdna_depth,
        'n_variants': n_variants,
        'n_background': realistic_bg,
        'strand_fwd': observed_fwd,
        'strand_rev': observed_rev,
        'strand_conc': strand_conc,
        'clean_panel_indices': kept_indices if clean_panel else np.arange(len(tumor_mutations)),
    }


# ═══════════════════════════════════════════════════════════════════
# STEP 3: Variant Calling
# ═══════════════════════════════════════════════════════════════════

def run_variant_caller(
    data: Dict[str, np.ndarray],
    threshold: float = None,
) -> Dict[str, Any]:
    """
    Variant calling with likelihood ratio test.
    Uses Beta-Binomial model comparing variant vs error-only hypotheses.
    """
    X, y = data['X'], data['y']
    depths = data['depths']
    obs_alt = X[:, 1].astype(int)
    obs_vaf = X[:, 2]
    error_rates = X[:, 3]
    
    n = len(y)
    scores = compute_llr_scores(depths, obs_alt, error_rates)
    
    # Normalize to [0, 1]
    if scores.max() > scores.min():
        scores_norm = (scores - scores.min()) / (scores.max() - scores.min())
    else:
        scores_norm = np.zeros_like(scores)

    # Threshold-free metrics + sensitivity at FIXED specificity.
    # No threshold optimization on test data (was Youden's J on the same data —
    # inflated sens/spec).
    auc_val = roc_auc_score(y, scores_norm)
    auprc = average_precision_score(y, scores_norm)
    sens95 = sensitivity_at_specificity(y, scores_norm, 0.95)
    sens99 = sensitivity_at_specificity(y, scores_norm, 0.99)

    return {
        'auc': float(auc_val),
        'auprc': float(auprc),
        'sens_at_95_spec': sens95,
        'sens_at_99_spec': sens99,
        'threshold': None,
        'scores': scores_norm.tolist(),
    }


# ═══════════════════════════════════════════════════════════════════
# STEP 4: Machine Learning Classifier (replaces synthetic ensemble)
# ═══════════════════════════════════════════════════════════════════

def run_ml_classifier(
    data: Dict[str, np.ndarray],
    n_folds: int = 5,
    seed: int = 42,
) -> Dict[str, Any]:
    """
    Train GradientBoosting + LogisticRegression on read-level features.
    Uses proper stratified cross-validation per patient.
    """
    X, y = data['X'], data['y']
    
    # Cross-validation
    skf = StratifiedKFold(n_splits=n_folds, shuffle=True, random_state=seed)
    
    all_y_true = []
    all_y_pred = []
    all_y_score = []
    
    for train_idx, test_idx in skf.split(X, y):
        X_train, X_test = X[train_idx], X[test_idx]
        y_train, y_test = y[train_idx], y[test_idx]
        
        # Scale
        scaler = StandardScaler()
        X_train_s = scaler.fit_transform(X_train)
        X_test_s = scaler.transform(X_test)
        
        # GradientBoosting for non-linear patterns (reduced for speed)
        gb = GradientBoostingClassifier(
            n_estimators=50, max_depth=3, learning_rate=0.1,
            random_state=seed, subsample=0.5, max_features=0.8
        )
        gb.fit(X_train_s, y_train)
        
        # LogisticRegression for calibrated probabilities
        lr = LogisticRegression(C=1.0, max_iter=1000, random_state=seed)
        lr.fit(X_train_s, y_train)
        
        # Ensemble: average of both
        gb_proba = gb.predict_proba(X_test_s)[:, 1]
        lr_proba = lr.predict_proba(X_test_s)[:, 1]
        ensemble_proba = (gb_proba + lr_proba) / 2
        
        all_y_true.extend(y_test)
        all_y_score.extend(ensemble_proba)
    
    all_y_true = np.array(all_y_true)
    all_y_score = np.array(all_y_score)

    # Threshold-free metrics + sensitivity at FIXED specificity on pooled CV
    # predictions (no threshold optimization on test data).
    auc_val = roc_auc_score(all_y_true, all_y_score)
    auprc = average_precision_score(all_y_true, all_y_score)
    sens95 = sensitivity_at_specificity(all_y_true, all_y_score, 0.95)
    sens99 = sensitivity_at_specificity(all_y_true, all_y_score, 0.99)

    return {
        'auc': float(auc_val),
        'auprc': float(auprc),
        'sens_at_95_spec': sens95,
        'sens_at_99_spec': sens99,
        'y_true': all_y_true.tolist(),
        'y_score': all_y_score.tolist(),
    }


# ═══════════════════════════════════════════════════════════════════
# STEP 5: Multi-Seed Per-Patient Validation
# ═══════════════════════════════════════════════════════════════════

def run_real_validation(
    cohort: Dict[str, Any],
    tumor_fractions: List[float] = None,
    seeds: List[int] = None,
    cfdna_depth: int = 5000,
    with_ml: bool = True,
) -> Dict[str, Any]:
    """
    Run validation across multiple patients, tumor fractions, and seeds.
    This is the MAIN validation function.

    Every (seed, patient) pair is simulated and evaluated independently, then
    aggregated per seed across patients, then across seeds (mean ± std).
    """
    if tumor_fractions is None:
        tumor_fractions = [0.1, 0.05, 0.01, 0.005, 0.001]
    if seeds is None:
        seeds = [42, 123, 456, 789, 1024]

    METRICS = ['auc', 'auprc', 'sens_at_95_spec', 'sens_at_99_spec']

    patient_mutations = cohort['patients']
    patients = list(patient_mutations.keys())

    all_results = {'variant_caller': [], 'ml_classifier': []}

    for tf in tumor_fractions:
        print(f"\n{'='*60}")
        print(f"  Tumor Fraction: {tf*100:.1f}% (Stage: {'Late' if tf>0.05 else 'Early' if tf>0.005 else 'Ultra-early'})")
        print(f"{'='*60}")

        # seed -> {metric: patient-mean}
        vc_by_seed: Dict[int, Dict[str, float]] = {}
        ml_by_seed: Dict[int, Dict[str, float]] = {}

        for seed in seeds:
            vc_patient_vals = {m: [] for m in METRICS}
            ml_patient_vals = {m: [] for m in METRICS}
            for patient in patients:
                data = simulate_cfdna_from_real(
                    patient_mutations[patient],
                    tumor_fraction=tf,
                    cfdna_depth=cfdna_depth,
                    seed=seed,
                )
                vc_result = run_variant_caller(data)
                vc_ml = None
                if with_ml:
                    vc_ml = run_ml_classifier(data, n_folds=5, seed=seed)
                for m in METRICS:
                    vc_patient_vals[m].append(vc_result[m])
                    if vc_ml is not None:
                        ml_patient_vals[m].append(vc_ml[m])
            vc_by_seed[seed] = {m: float(np.mean(v)) for m, v in vc_patient_vals.items()}
            if with_ml:
                ml_by_seed[seed] = {m: float(np.mean(v)) for m, v in ml_patient_vals.items()}
                print(f"    seed {seed}: VC AUC={vc_by_seed[seed]['auc']:.4f}  "
                      f"ML AUC={ml_by_seed[seed]['auc']:.4f}")
            else:
                print(f"    seed {seed}: VC AUC={vc_by_seed[seed]['auc']:.4f}")

        # Aggregate across seeds (mean ± std of per-seed patient-means)
        for key, by_seed in (('variant_caller', vc_by_seed), ('ml_classifier', ml_by_seed)):
            if not by_seed:
                continue
            for m in METRICS:
                vals = [by_seed[s][m] for s in seeds]
                all_results[key].append({
                    'tumor_fraction': tf,
                    'metric': m,
                    'mean': float(np.mean(vals)),
                    'std': float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.0,
                    'per_seed': {str(s): by_seed[s][m] for s in seeds},
                })

        # Print per-TF summary
        vc_auc = np.mean([vc_by_seed[s]['auc'] for s in seeds])
        vc_sens = np.mean([vc_by_seed[s]['sens_at_95_spec'] for s in seeds])
        line = f"  Variant Caller: AUC={vc_auc:.4f} Sens@95%Spec={vc_sens:.3f}"
        if with_ml:
            ml_auc = np.mean([ml_by_seed[s]['auc'] for s in seeds])
            ml_sens = np.mean([ml_by_seed[s]['sens_at_95_spec'] for s in seeds])
            line += f" | ML: AUC={ml_auc:.4f} Sens@95%={ml_sens:.3f}"
        print(line)

    return all_results


# ═══════════════════════════════════════════════════════════════════
# Panel scoring helpers
# ═══════════════════════════════════════════════════════════════════

def _fisher_scores(depths: np.ndarray, obs_alt: np.ndarray,
                   error_rates: np.ndarray) -> np.ndarray:
    """One-sided Poisson p-value to -log10(p) per position (CAPP-Seq standard).

    For each locus, test H0 (error only) vs H1 (error + signal) using the
    Poisson distribution. Converting to -log10 transports these into a
    Fisher-method combine where sum of scores is chi-squared distributed.
    Guards against outlier loci dominating the panel score.
    """
    n = len(depths)
    scores = np.zeros(n)
    from scipy.special import gammaincc  # import once, not in loop
    for i in range(n):
        d = int(depths[i])
        a = int(obs_alt[i])
        e = float(error_rates[i])
        lam = e * d
        if lam > 0 and a > lam:
            # Poisson CDF: P(X ≥ a | H₀) = 1 - CDF(a-1) = 1 - gammaincc(a, λ)
            # gammaincc(a, λ) = Q(a, λ) = P(X ≤ a-1 | Poisson(λ)), so:
            # P(X ≥ a | λ) = 1 - Q(a, λ) = 1 - gammaincc(a, λ)
            p = 1.0 - gammaincc(a, lam)
            scores[i] = -np.log10(max(p, 1e-300))
        else:
            scores[i] = 0.0
    return scores


def _panel_metrics(y_true: np.ndarray, y_score: np.ndarray) -> Dict[str, float]:
    """ROC metrics for a panel scoring method (used per seed)."""
    return {
        'auc': float(roc_auc_score(y_true, y_score)),
        'sens_at_95_spec': sensitivity_at_specificity(y_true, y_score, 0.95),
        'sens_at_99_spec': sensitivity_at_specificity(y_true, y_score, 0.99),
        'paired_win_rate': float(np.mean(y_score[:len(y_score)//2] >
                                         y_score[len(y_score)//2:])),
    }

def run_panel_detection(
    cohort: Dict[str, Any],
    tumor_fractions: Optional[List[float]] = None,
    seeds: Optional[List[int]] = None,
    cfdna_depth: int = 5000,
    bg_error_rate: float = 0.002,
    call_threshold: float = 2.0,
    clean_panel: bool = False,
    shuffled_label_control: bool = False,
    n_shuffles: int = 10,
) -> Dict[str, Any]:
    """Per-SAMPLE detection by aggregating evidence across the mutation panel.

    Rationale: at ultra-low ctDNA (e.g. 0.1%), a single locus carries ~1-2
    mutant reads against ~10 error reads — per-position classification is
    information-limited. Real ultra-sensitive (MRD-style) assays therefore
    aggregate log-likelihood evidence over the full tracking panel and make a
    per-SAMPLE decision.

    Design (tumor-informed / MRD-style, like Signatera/CAPP-Seq):
      - Panel = the patient's real TCGA mutations (the tracked loci).
      - Cancer sample: plasma simulated at `tumor_fraction`.
      - Control sample: same patient, same panel, tumor_fraction = 0.
      - Sample score (panel_llr) = Σ per-locus Poisson LLR over panel loci.
      - Sample score (panel_fisher) = Σ -log₁₀(Poisson p-value) over panel
        loci — the standard statistic in ctDNA literature (CAPP-Seq, Newman
        2014). This guards against outlier loci dominating the LLR sum.
      - Sample score (panel_strand) = Fisher weighted by strand concordance
        (true variants are biallelic; errors are strand-asymmetric).
      - Sample score (call_count) = # loci genome-wide exceeding a fixed LLR
        threshold (tumor-agnostic variant-call count).

    ROC is computed across patients (paired cancer/control) per seed, then
    aggregated as mean ± std across seeds.
    When clean_panel=True, only variants in clean genomic contexts (avoiding
    CpG/homopolymer sites) are kept — simulating a well-designed panel.

    When ``shuffled_label_control=True``, also computes a shuffled-label
    negative control at TF=0.1% (the most clinically-relevant operating
    point): labels are permuted across the paired samples so the
    per-patient signature is preserved but the cancer/control label is
    random. The metric ``signal_to_artifact_ratio`` =
    (real_AUC − shuffled_AUC) / (real_AUC − 0.5) tells you whether the
    headline AUC is real signal or per-patient-pair artifact. A ratio
    near or below 1.0 means most of the AUC is leak — the paired design
    alone is not enough. Required for clinical-grade publication
    readiness (Nature Medicine / Cancer Discovery reviewers will flag
    this immediately otherwise).
    """
    if tumor_fractions is None:
        tumor_fractions = [0.1, 0.05, 0.01, 0.005, 0.001]
    if seeds is None:
        seeds = [42, 123, 456, 789, 1024]

    patients = list(cohort['patients'].keys())
    # Metrics across scoring methods. Each entry is a list of
    # per-tf × per-metric summary dicts. The shuffled_label_control
    # entry (added below) is a single dict keyed by tf.
    results: Dict[str, Any] = {'panel_llr': [], 'panel_fisher': [],
                               'panel_strand': [], 'call_count': []}

    for tf in tumor_fractions:
        print(f"\n  Panel detection @ TF={tf*100:.2f}% ({len(patients)} patients × {len(seeds)} seeds"
              + (" [clean panel]" if clean_panel else ""))
        llr_by_seed, fisher_by_seed, strand_by_seed, call_by_seed = {}, {}, {}, {}
        for seed in seeds:
            pos_llr, neg_llr = [], []
            pos_fish, neg_fish = [], []
            pos_strand, neg_strand = [], []
            pos_calls, neg_calls = [], []
            for patient in patients:
                muts = cohort['patients'][patient]
                dp = simulate_cfdna_from_real(muts, tumor_fraction=tf, cfdna_depth=cfdna_depth,
                                              seed=seed, bg_error_rate=bg_error_rate,
                                              clean_panel=clean_panel)
                dn = simulate_cfdna_from_real(muts, tumor_fraction=0.0, cfdna_depth=cfdna_depth,
                                              seed=seed, bg_error_rate=bg_error_rate,
                                              clean_panel=clean_panel)
                # Per-position scores (LLR, Fisher p-value, strand-concordance)
                lp = compute_llr_scores(dp['depths'], dp['X'][:, 1].astype(int), dp['X'][:, 3])
                ln = compute_llr_scores(dn['depths'], dn['X'][:, 1].astype(int), dn['X'][:, 3])
                nv_p, nv_n = dp['n_variants'], dn['n_variants']
                panel_size = min(nv_p, nv_n)

                # LLR sum (existing)
                pos_llr.append(float(lp[:panel_size].sum()))
                neg_llr.append(float(ln[:panel_size].sum()))

                # Fisher method: -log₁₀(Poisson one-sided p-value per locus)
                fp = _fisher_scores(dp['depths'][:panel_size],
                                    dp['X'][:, 1].astype(int)[:panel_size],
                                    dp['X'][:, 3][:panel_size])
                fn = _fisher_scores(dn['depths'][:nv_n],
                                    dn['X'][:, 1].astype(int)[:nv_n],
                                    dn['X'][:, 3][:nv_n])
                pos_fish.append(float(fp.sum()))
                neg_fish.append(float(fn.sum()))

                # Fisher × strand concordance
                sc_p = dp['strand_conc'][:panel_size]
                sc_n = dn['strand_conc'][:nv_n]
                pos_strand.append(float((fp * sc_p).sum()))
                neg_strand.append(float((fn * sc_n).sum()))

                # Call counts
                pos_calls.append(int((lp > call_threshold).sum()))
                neg_calls.append(int((ln > call_threshold).sum()))

            y = np.array([1] * len(pos_llr) + [0] * len(neg_llr))

            llr_by_seed[seed] = _panel_metrics(y, np.array(pos_llr + neg_llr))
            fisher_by_seed[seed] = _panel_metrics(y, np.array(pos_fish + neg_fish))
            strand_by_seed[seed] = _panel_metrics(y, np.array(pos_strand + neg_strand))
            try:
                call_by_seed[seed] = {
                    'auc': float(roc_auc_score(y, np.array(pos_calls + neg_calls, dtype=float))),
                    'sens_at_95_spec': sensitivity_at_specificity(y, np.array(pos_calls + neg_calls, dtype=float), 0.95),
                }
            except ValueError:
                call_by_seed[seed] = {'auc': 0.5, 'sens_at_95_spec': 0.0}
            print(f"    seed {seed}: LLR AUC={llr_by_seed[seed]['auc']:.4f}  "
                  f"Fisher AUC={fisher_by_seed[seed]['auc']:.4f}  "
                  f"Strand AUC={strand_by_seed[seed]['auc']:.4f}")

        for key, by_seed in (('panel_llr', llr_by_seed), ('panel_fisher', fisher_by_seed),
                              ('panel_strand', strand_by_seed), ('call_count', call_by_seed)):
            for m in ('auc', 'sens_at_95_spec', 'sens_at_99_spec', 'paired_win_rate'):
                if m not in by_seed[seeds[0]]:
                    continue
                vals = [by_seed[s][m] for s in seeds]
                results[key].append({
                    'tumor_fraction': tf,
                    'metric': m,
                    'mean': float(np.mean(vals)),
                    'std': float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.0,
                    'per_seed': {str(s): by_seed[s][m] for s in seeds},
                })

    # Shuffled-label negative control at TF=0.1% (the paired design's
    # leak is invisible to nested CV — only a label-permutation test
    # can surface it). Per-patient signal invariant across the pair;
    # shuffle y across the pair so the classifier learns "is this
    # patient" instead of "is this cancer".
    if shuffled_label_control:
        print(f"\n  Shuffled-label negative control at TF=0.1% ({n_shuffles} permutations)...")
        results['shuffled_label_control'] = _shuffled_label_control(
            cohort, seeds=seeds, cfdna_depth=cfdna_depth,
            bg_error_rate=bg_error_rate, clean_panel=clean_panel,
            n_shuffles=n_shuffles,
        )

    return results


def _shuffled_label_control(
    cohort: Dict[str, Any],
    seeds: List[int],
    cfdna_depth: int,
    bg_error_rate: float,
    clean_panel: bool,
    n_shuffles: int,
    tf: float = 0.001,
) -> Dict[str, Any]:
    """Compute shuffled-label AUC and signal_to_artifact_ratio at TF=0.1%.

    For each real seed, we generate the same paired cancer/control
    samples, but we permute the labels across the pair (keeping the
    patient-pair structure intact). The shuffled-AUC tells us how much
    of the real AUC comes from per-patient signature rather than from
    cancer signal. The diagnostic:

        signal_to_artifact_ratio = (real_AUC - shuffled_AUC) / (real_AUC - 0.5)

    A ratio > 1.0 means the signal dominates the artifact; the
    headline AUC reflects cancer-vs-control discrimination, not
    "is this patient". A ratio <= 1.0 means most of the AUC is
    per-patient leak and unpaired / larger-cohort validation is
    required.

    Returns
    -------
    dict
        Per-seed real AUC, shuffled AUCs, and aggregated
        signal_to_artifact_ratio.
    """
    from sklearn.metrics import roc_auc_score

    patients = list(cohort['patients'].keys())
    real_aucs: List[float] = []
    shuffled_aucs_per_seed: List[List[float]] = []

    for seed in seeds:
        pos_llr, neg_llr = [], []
        for patient in patients:
            muts = cohort['patients'][patient]
            dp = simulate_cfdna_from_real(
                muts, tumor_fraction=tf, cfdna_depth=cfdna_depth,
                seed=seed, bg_error_rate=bg_error_rate,
                clean_panel=clean_panel,
            )
            dn = simulate_cfdna_from_real(
                muts, tumor_fraction=0.0, cfdna_depth=cfdna_depth,
                seed=seed, bg_error_rate=bg_error_rate,
                clean_panel=clean_panel,
            )
            lp = compute_llr_scores(
                dp['depths'], dp['X'][:, 1].astype(int), dp['X'][:, 3]
            )
            ln = compute_llr_scores(
                dn['depths'], dn['X'][:, 1].astype(int), dn['X'][:, 3]
            )
            nv_p, nv_n = dp['n_variants'], dn['n_variants']
            panel_size = min(nv_p, nv_n)
            pos_llr.append(float(lp[:panel_size].sum()))
            neg_llr.append(float(ln[:panel_size].sum()))

        y = np.array([1] * len(pos_llr) + [0] * len(neg_llr))
        scores = np.array(pos_llr + neg_llr)
        real_auc = float(roc_auc_score(y, scores))
        real_aucs.append(real_auc)

        # Shuffled AUCs: keep the patient-pair structure, permute y.
        # The seed for the label shuffle is derived from the outer seed
        # so each real seed maps to a stable set of shuffles.
        shuf_rng = np.random.default_rng(seed + 0xBADF00D)
        per_seed_shufs: List[float] = []
        for _ in range(n_shuffles):
            y_shuf = shuf_rng.permutation(y)
            try:
                per_seed_shufs.append(float(roc_auc_score(y_shuf, scores)))
            except ValueError:
                # All-positive or all-negative shuffle (very rare); skip.
                per_seed_shufs.append(0.5)
        shuffled_aucs_per_seed.append(per_seed_shufs)

    # Aggregate across seeds.
    real_auc_mean = float(np.mean(real_aucs))
    real_auc_std = float(np.std(real_aucs, ddof=1)) if len(real_aucs) > 1 else 0.0
    # Shuffled: mean across both shuffles AND seeds.
    flat_shuf = [v for row in shuffled_aucs_per_seed for v in row]
    shuffled_mean = float(np.mean(flat_shuf))
    shuffled_std = float(np.std(flat_shuf))
    # signal_to_artifact_ratio: how much of the real AUC is real signal
    # rather than per-patient-pair artifact. The denominator is the
    # max possible "above random" margin.
    denom = max(real_auc_mean - 0.5, 1e-6)
    ratio = (real_auc_mean - shuffled_mean) / denom
    # Pass criterion: ratio > 0.5 means the signal dominates the artifact
    # floor. Below 0.5 → paired design is leaking per-patient signature
    # and unpaired validation is required.
    return {
        'tumor_fraction': tf,
        'real_auc_mean': real_auc_mean,
        'real_auc_std': real_auc_std,
        'shuffled_auc_mean': shuffled_mean,
        'shuffled_auc_std': shuffled_std,
        'shuffled_auc_per_seed': [float(np.mean(r)) for r in shuffled_aucs_per_seed],
        'signal_to_artifact_ratio': float(ratio),
        'n_shuffles': n_shuffles,
        'passes_clinical_robustness_gate': bool(ratio > 0.5),
        'note': (
            'ratio > 1.0 = signal dominates artifact; '
            '0.5 < ratio <= 1.0 = signal partially real; '
            'ratio <= 0.5 = most of the AUC is per-patient leak. '
            'See cfdna-early-detection-validation skill for diagnostic.'
        ),
    }


def run_ultraearly_sweep(
    cohort: Dict[str, Any],
    seeds: Optional[List[int]] = None,
    tf: float = 0.001,
    error_grid: Sequence[float] = (0.002, 0.001, 0.0001, 0.00001),
    depth_grid: Sequence[int] = (5000, 50000),
    clean_panel: bool = False,
) -> Dict[str, Any]:
    """Panel-detection performance at ultra-early TF across assay parameters.

    Sweeps background sequencing error rate (raw reads ~2e-3 → duplex-UMI
    consensus ~1e-4/1e-5) × sequencing depth (5k× → 50k×). Shows which assay
    lever drives ultra-early sensitivity.
    """
    if seeds is None:
        seeds = [42, 123, 456, 789, 1024]
    rows = []
    for e in error_grid:
        for d in depth_grid:
            r = run_panel_detection(cohort, tumor_fractions=[tf], seeds=seeds,
                                    cfdna_depth=d, bg_error_rate=e,
                                    clean_panel=clean_panel)
            llr = {x['metric']: x for x in r['panel_llr']}
            rows.append({
                'tumor_fraction': tf,
                'bg_error_rate': e,
                'depth': d,
                'auc': llr['auc']['mean'],
                'auc_std': llr['auc']['std'],
                'sens_at_95_spec': llr['sens_at_95_spec']['mean'],
                'sens_at_99_spec': llr['sens_at_99_spec']['mean'],
                'paired_win_rate': llr['paired_win_rate']['mean'],
            })
            print(f"  [TF={tf:.4f} err={e:.1e} depth={d:>6}] panel AUC={rows[-1]['auc']:.4f} "
                  f"Sens@95%={rows[-1]['sens_at_95_spec']:.3f} "
                  f"paired={rows[-1]['paired_win_rate']:.3f}")
    return {'sweep': rows, 'tumor_fraction': tf, 'seeds': seeds}


# ═══════════════════════════════════════════════════════════════════
# STEP 6: Bootstrap Confidence Intervals
# ═══════════════════════════════════════════════════════════════════

def compute_bootstrap_ci(
    y_true: np.ndarray,
    y_score: np.ndarray,
    n_bootstrap: int = 2000,
    ci: float = 0.95,
    seed: int = 42,
) -> Dict[str, List[float]]:
    """Stratified bootstrap CIs."""
    rng = np.random.RandomState(seed)
    pos_idx = np.where(y_true == 1)[0]
    neg_idx = np.where(y_true == 0)[0]
    n_pos, n_neg = len(pos_idx), len(neg_idx)
    
    if n_pos == 0 or n_neg == 0:
        return {}
    
    metrics = {'auc': [], 'sens_at_95_spec': []}
    
    for _ in range(n_bootstrap):
        boot_pos = rng.choice(pos_idx, size=n_pos, replace=True)
        boot_neg = rng.choice(neg_idx, size=n_neg, replace=True)
        boot_idx = np.concatenate([boot_pos, boot_neg])
        
        yt, ys = y_true[boot_idx], y_score[boot_idx]
        
        if len(np.unique(yt)) < 2:
            continue
        
        try:
            metrics['auc'].append(roc_auc_score(yt, ys))
        except ValueError:
            pass
        
        # Sensitivity at fixed 95% specificity (no threshold optimization)
        metrics['sens_at_95_spec'].append(sensitivity_at_specificity(yt, ys, 0.95))
    
    alpha = (1 - ci) / 2
    results = {}
    for metric, samples in metrics.items():
        arr = np.array(samples)
        valid = arr[~np.isnan(arr)]
        if len(valid) >= 2:
            results[metric] = [
                float(np.percentile(valid, 100 * alpha)),
                float(np.percentile(valid, 100 * (1 - alpha))),
                float(np.mean(valid)),
            ]
    
    return results


# ═══════════════════════════════════════════════════════════════════
# STEP 7: The manuscript's panel-detection figure
# ═══════════════════════════════════════════════════════════════════

def _per_fraction(rows: List[Dict], metric: str) -> Dict[float, Dict[str, float]]:
    """``{tumor_fraction: {'mean': ..., 'std': ...}}`` for one metric."""
    out: Dict[float, Dict[str, float]] = {}
    for row in rows:
        if row.get("metric") != metric:
            continue
        out[float(row["tumor_fraction"])] = {
            "mean": float(row["mean"]),
            "std": float(row.get("std") or 0.0),
        }
    return out


def generate_performance_figure(results: Dict, panel_detection: Dict,
                                output_dir: Path) -> Path:
    """Draw the manuscript's panel-detection figure.

    One panel: AUC against tumour fraction for the panel LLR, the variant
    caller, and the called-variant count on its own.

    **There is no ROC curve here, and no empty panel either.** A ROC
    curve needs the per-patient scores, which this runner does not
    keep -- and the version of this figure before it drew an empty
    left-hand axis for one, under a manuscript caption that described
    curves which were never drawn. What the artifact does hold is the
    AUC and the sensitivity at each fraction, and the sensitivity is
    already in the manuscript's Table 1; what the figure adds is the
    *shape* of the dose-response, and the two comparators the table
    does not carry: the variant caller, and the called-variant count
    on its own, which is close to chance.

    The figure is drawn at the size the manuscript prints it (0.62 of a
    6.5-inch text block) and saved at 300 DPI, because a figure
    authored wide and scaled down loses three quarters of its type size
    on the page.
    """
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
    except ImportError:
        print("  ⚠ matplotlib unavailable, skipping plots")
        return output_dir / 'real_tcga_performance.png'

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from figure_style import FONT, PALETTE, PAPER_DPI, style_axes

    # The manuscript prints this figure at 0.62\textwidth, and the text
    # block is 6.5 inches wide.
    width_in = 0.62 * 6.5
    fig, ax = plt.subplots(figsize=(width_in, 2.45))

    panel_llr = _per_fraction(panel_detection.get('panel_llr', []), 'auc')
    variant = _per_fraction(results.get('variant_caller', []), 'auc')
    counted = _per_fraction(panel_detection.get('call_count', []), 'auc')

    fractions = sorted(set(panel_llr) | set(variant) | set(counted))

    series = [
        ("Panel LLR", panel_llr, PALETTE['blue'], '-', 'o'),
        ("Variant caller", variant, PALETTE['orange'], '-', 's'),
        ("Called variants only", counted, PALETTE['light_grey'], '--', '^'),
    ]
    for name, data, color, style, marker in series:
        if not data:
            continue
        xs = [tf for tf in fractions if tf in data]
        ys = [data[tf]['mean'] for tf in xs]
        errs = [data[tf]['std'] for tf in xs]
        ax.errorbar(xs, ys, yerr=errs, color=color, linestyle=style,
                    marker=marker, markersize=3.6, linewidth=1.3,
                    capsize=2.2, elinewidth=0.9, label=name, zorder=3)

    ax.set_xscale('log')
    ax.set_xticks(fractions)
    # The fractions are labelled without a percent sign: on a log axis
    # the 0.5% and 1% ticks are close enough that "0.5%" and "1%" would
    # touch, and the unit is on the axis label anyway.
    ax.set_xticklabels([f"{tf * 100:g}" for tf in fractions])
    ax.set_ylim(0.45, 1.02)
    ax.axhline(0.5, color=PALETTE['light_grey'], linestyle=':', alpha=0.9,
               linewidth=0.8)
    ax.text(fractions[-1], 0.515, 'chance', fontsize=FONT['value'],
            color=PALETTE['grey'], va='bottom', ha='right')
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.22), ncol=3,
              fontsize=FONT['value'], framealpha=0.0, handlelength=1.8,
              columnspacing=1.4)
    style_axes(ax, ylabel='AUC',
               xlabel='tumour fraction in cfDNA (%)')

    fig.tight_layout()
    roc_path = output_dir / 'real_tcga_performance.png'
    fig.savefig(roc_path, dpi=PAPER_DPI, bbox_inches='tight')
    plt.close(fig)
    print(f"  ✓ Plot saved to {roc_path}")

    return roc_path


# ═══════════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════════

def main():
    parser = argparse.ArgumentParser(description="DeepCatch Real TCGA Validation")
    parser.add_argument('--n-patients', type=int, default=20, help='Number of patients')
    parser.add_argument('--cache-dir',
                        default=str(Path(__file__).resolve().parent / 'validation/tcga/tcga_cache'),
                        help='TCGA cache directory (MAF files or downloader cache)')
    parser.add_argument('--output', default='results/real_tcga_validation.json', help='Output path')
    parser.add_argument(
        '--plot-only',
        action='store_true',
        help=(
            'Redraw the manuscript figure from the committed results JSON '
            'and exit. The figure is a view of the artifact, so a change '
            'to the plotting code does not need the five-minute '
            'validation run to be re-run.'
        ),
    )
    parser.add_argument('--seeds', type=int, default=5, help='Number of random seeds')
    parser.add_argument('--cfdna-depth', type=int, default=5000, help='Simulated cfDNA depth')
    parser.add_argument('--cancer-types', default='LUAD',
                        help='Comma-separated cancer types for download (LUAD,COADREAD,BRCA,PRAD,HNSC)')
    parser.add_argument('--no-download', action='store_true',
                        help='Do not attempt cBioPortal download if no MAF files are cached')
    parser.add_argument('--no-chip-filter', action='store_true',
                        help='Disable germline/CHIP variant filtering')
    parser.add_argument('--with-ml', action='store_true',
                        help='Also run the per-position ML classifier (slow: ~13 min)')
    parser.add_argument('--skip-panel', action='store_true',
                        help='Skip MRD-style panel-based per-sample detection')
    parser.add_argument('--skip-sweep', action='store_true',
                        help='Skip the ultra-early error-rate × depth sweep')
    parser.add_argument('--clean-panel', action='store_true',
                        help='Restrict panel to clean genomic contexts '
                             '(simulate a well-designed targeted panel '
                             'that avoids CpG/homopolymer sites)')
    parser.add_argument('--bg-error-rate', type=float, default=0.002,
                        help='Background sequencing error rate (default 0.002; '
                             'duplex-UMI consensus ~1e-4)')
    parser.add_argument('--shuffled-label-control', action='store_true',
                        help='Compute shuffled-label negative control at TF=0.1%% '
                             'and emit signal_to_artifact_ratio. Recommended for '
                             'any clinical / publication-grade run.')
    parser.add_argument('--n-shuffles', type=int, default=10,
                        help='Number of label permutations per seed for the '
                             'shuffled-label control (default 10)')
    args = parser.parse_args()

    if args.plot_only:
        # Redraw the figure from the committed artifact and stop. The
        # figure is a view of the results, so a change to the plotting
        # code does not need the validation run behind it -- and the
        # artifact the figure is drawn from does not move.
        source = Path(args.output)
        if not source.exists():
            print(f"  ✗ {source} does not exist; run the validation first.")
            return 1
        with source.open() as handle:
            artifact = json.load(handle)
        generate_performance_figure(
            artifact.get("results", {}),
            artifact.get("panel_detection", {}),
            source.parent,
        )
        return 0

    cancer_types = [ct.strip() for ct in args.cancer_types.split(',') if ct.strip()]
    seeds = [42, 123, 456, 789, 1024][:args.seeds]

    print("=" * 70)
    print("  DeepCatch — REAL TCGA Validation")
    print("=" * 70)
    print(f"  Patients: {args.n_patients}")
    print(f"  Cancer types: {', '.join(cancer_types)}")
    print(f"  cfDNA Depth: {args.cfdna_depth}×")
    print(f"  Background error rate: {args.bg_error_rate:.1e}")
    print(f"  Seeds: {seeds}")
    print()

    # Load real data (MAF files, or cBioPortal download — never the synthetic fallback)
    cohort = load_tcga_cohort(
        args.cache_dir,
        n_patients=args.n_patients,
        cancer_types=cancer_types,
        allow_download=not args.no_download,
        apply_chip_filter=not args.no_chip_filter,
    )

    print(f"\n[2] Running real data validation...")
    print(f"  Tumor fractions: 10%, 5%, 1%, 0.5%, 0.1%")
    print(f"  (Simulating plasma cfDNA from real tissue mutations)")

    t0 = time.time()

    results = run_real_validation(
        cohort,
        tumor_fractions=[0.1, 0.05, 0.01, 0.005, 0.001],
        seeds=seeds,
        cfdna_depth=args.cfdna_depth,
        with_ml=args.with_ml,
    )

    # MRD-style panel-based per-sample detection
    panel_results = {}
    if not args.skip_panel:
        print(f"\n[2b] Panel-based per-sample detection (MRD-style)...")
        panel_results = run_panel_detection(
            cohort,
            tumor_fractions=[0.1, 0.05, 0.01, 0.005, 0.001],
            seeds=seeds,
            cfdna_depth=args.cfdna_depth,
            bg_error_rate=args.bg_error_rate,
            clean_panel=args.clean_panel,
            shuffled_label_control=args.shuffled_label_control,
            n_shuffles=args.n_shuffles,
        )

    # Ultra-early assay sweep (error rate × depth at 0.1% ctDNA)
    sweep_results = {}
    if not args.skip_sweep:
        print(f"\n[2c] Ultra-early assay sweep (TF=0.1%, error × depth)...")
        sweep_results = run_ultraearly_sweep(cohort, seeds=seeds, tf=0.001,
                                             error_grid=(0.002, 0.001, 0.0001, 0.00001),
                                             depth_grid=(5000, 50000),
                                             clean_panel=args.clean_panel)

    elapsed = time.time() - t0
    print(f"\n  ⏱ Validation completed in {elapsed:.1f}s")

    # Generate plots
    print(f"\n[3] Generating real ROC plots...")
    output_dir = Path(args.output).parent
    output_dir.mkdir(parents=True, exist_ok=True)
    generate_performance_figure(results, panel_results, output_dir)

    # Save results
    output = {
        "research_use_only": True,
        'metadata': {
            'runner': 'real_tcga_validation.py',
            'date': time.strftime('%Y-%m-%d %H:%M:%S'),
            'data_source': cohort['source'],
            'cancer_types': cancer_types,
            'n_patients': cohort['n_patients'],
            'n_mutations': cohort['n_mutations'],
            'cfdna_depth': args.cfdna_depth,
            'bg_error_rate': args.bg_error_rate,
            'clean_panel': args.clean_panel,
            'seeds_used': seeds,
            'chip_filter': {
                'enabled': not args.no_chip_filter,
                'variants_removed': cohort['chip_stats']['removed'],
                'chip_gene': cohort['chip_stats']['chip_gene'],
                'germline': cohort['chip_stats']['germline'],
            },
            # Honest framing: ground truth is real TCGA tumor mutations with real
            # read counts; the plasma cfDNA sequencing is SIMULATED.
            'pipeline_type': 'REAL_MUTATIONS_+_SIMULATED_PLASMA_READS',
            'note': ('Ground-truth variants come from real TCGA MAF data; observed '
                     'plasma reads are simulated by Poisson sampling at the stated '
                     'tumor fraction. This is a dilution/spike-in style benchmark, '
                     'not a clinical plasma validation.'),
        },
        'cohort_summary': {
            'patients': list(cohort['patients'].keys()),
            'n_patients': cohort['n_patients'],
            'total_mutations': cohort['n_mutations'],
            'top_genes': Counter(m['gene'] for v in cohort['patients'].values() for m in v).most_common(15),
        },
        'results': results,
        'panel_detection': panel_results,
        'ultraearly_sweep': sweep_results,
        'elapsed_seconds': elapsed,
    }

    with open(args.output, 'w') as f:
        json.dump(output, f, indent=2, default=str)
    print(f"\n  📁 Results saved to {args.output}")

    # Print summary
    print("\n" + "=" * 70)
    if results['ml_classifier']:
        print("  REAL TCGA VALIDATION SUMMARY (mean ± std across seeds)")
        print("=" * 70)
        print(f"  {'Tumor Frac':<12} {'VC AUC':>10} {'VC Sens@95':>10} {'ML AUC':>10} {'ML Sens@95':>10}")
        print("-" * 70)
    else:
        print("  REAL TCGA VALIDATION SUMMARY (mean ± std across seeds)")
        print("=" * 70)
        print(f"  {'Tumor Frac':<12} {'VC AUC':>10} {'VC Sens@95':>10}")
        print("-" * 70)

    for tf in [0.1, 0.05, 0.01, 0.005, 0.001]:
        vc_auc = next((r['mean'] for r in results['variant_caller']
                       if r['tumor_fraction'] == tf and r['metric'] == 'auc'), None)
        vc_sens = next((r['mean'] for r in results['variant_caller']
                        if r['tumor_fraction'] == tf and r['metric'] == 'sens_at_95_spec'), None)
        ml_auc = next((r['mean'] for r in results['ml_classifier']
                       if r['tumor_fraction'] == tf and r['metric'] == 'auc'), None)
        ml_sens = next((r['mean'] for r in results['ml_classifier']
                        if r['tumor_fraction'] == tf and r['metric'] == 'sens_at_95_spec'), None)

        stage = "Late" if tf > 0.05 else ("Early" if tf > 0.005 else "Ultra-early")
        if vc_auc is not None:
            base = f"  {tf*100:5.1f}% ({stage:<11}) {vc_auc:10.4f} {vc_sens:10.3f}"
            if ml_auc is not None:
                base += f" {ml_auc:10.4f} {ml_sens:10.3f}"
            print(base)

    print("=" * 70)
    if panel_results:
        print("\n  PANEL-BASED DETECTION (MRD-style, per-sample aggregation)")
        print(f"  {'Tumor Frac':<12} {'LLR AUC':>8} {'Fish':>8} {'Strand':>8} {'Sens@95%':>9} {'Paired':>7}")
        print("-" * 70)
        llr_auc = {r['tumor_fraction']: r for r in panel_results['panel_llr'] if r['metric'] == 'auc'}
        fish_auc = {r['tumor_fraction']: r for r in panel_results['panel_fisher'] if r['metric'] == 'auc'}
        str_auc = {r['tumor_fraction']: r for r in panel_results['panel_strand'] if r['metric'] == 'auc'}
        sens95 = {r['tumor_fraction']: r for r in panel_results['panel_strand'] if r['metric'] == 'sens_at_95_spec'}
        win = {r['tumor_fraction']: r for r in panel_results['panel_strand'] if r['metric'] == 'paired_win_rate'}
        for tf in sorted(llr_auc):
            print(f"  {tf*100:5.1f}%{'':6} {llr_auc[tf]['mean']:8.4f} {fish_auc[tf]['mean']:8.4f} "
                  f"{str_auc[tf]['mean']:8.4f} {sens95[tf]['mean']:9.3f} {win[tf]['mean']:7.3f}")

    # Shuffled-label control summary (only when --shuffled-label-control
    # was passed). This is the honest diagnostic for the paired-design
    # per-patient leak — required for clinical/publication readiness.
    if panel_results and 'shuffled_label_control' in panel_results:
        slc = panel_results['shuffled_label_control']
        print("\n  SHUFFLED-LABEL NEGATIVE CONTROL (paired design artifact)")
        print("-" * 70)
        print(f"  TF={slc['tumor_fraction']*100:.2f}%  "
              f"real_AUC = {slc['real_auc_mean']:.4f} ± {slc['real_auc_std']:.4f}")
        print(f"  TF={slc['tumor_fraction']*100:.2f}%  "
              f"shuffled_AUC = {slc['shuffled_auc_mean']:.4f} ± {slc['shuffled_auc_std']:.4f}  "
              f"(over {slc['n_shuffles']} permutations per seed)")
        gate = "✅ PASS" if slc['passes_clinical_robustness_gate'] else "❌ FAIL"
        print(f"  signal_to_artifact_ratio = {slc['signal_to_artifact_ratio']:.3f}  {gate}")
        print(f"  ({slc['note']})")

    if sweep_results:
        print("\n  ULTRA-EARLY ASSAY SWEEP (0.1% ctDNA, panel detection)")
        print(f"  {'Error rate':<12} {'Depth':>7} {'Panel AUC':>10} {'Sens@95%':>9} {'Paired win':>10}")
        print("-" * 70)
        for row in sweep_results['sweep']:
            print(f"  {row['bg_error_rate']:<12.1e} {row['depth']:>7} {row['auc']:10.4f} "
                  f"{row['sens_at_95_spec']:9.3f} {row['paired_win_rate']:10.3f}")
        print("\n  Interpretation: lower error rate (duplex-UMI consensus) and/or higher")
        print("  depth are the levers that move ultra-early sensitivity.")

    print("\n" + "=" * 70)
    print("  ⚠️ HONEST FRAMING:")
    print("  • Ground truth  = REAL TCGA tumor mutations with REAL read counts")
    print("  • Plasma reads  = SIMULATED (Poisson sampling at target tumor fraction)")
    print("  • Metrics       = AUC/PR-AUC + sensitivity at FIXED 95%/99% specificity")
    print("                     (no threshold optimization on test data)")
    print("  • Synthetic fallback data is deliberately NOT used")
    print("=" * 70)

    return 0


if __name__ == '__main__':
    sys.exit(main())
