#!/usr/bin/env python3
"""GSE124600, asked of a model: is there an early-stage signal the burden number misses?

Why this exists
---------------
`scripts/geo_gse124600_methylation_cohort.py` measured what the one public
stage-labelled plasma cohort contains, and the answer was narrow: the matrix
is a methylated-CpG CALL matrix whose only class signal is the number of loci
called per sample (AUC 0.7688), and that count does not rise with stage
(Spearman rho 0.096). Per-locus summaries are anti-correlated with cancer.

A per-locus summary cannot read the JOINT structure of which loci are called,
and a machine-learning model can. This script asks the question that leaves
the measurement open: does a model that reads the joint call structure find
anything the burden number does not -- and does any of it separate Stage I?

What is measured here
---------------------
1. **The gate.** Every burden number in
   `results/methylation_cohort_geo_gse124600.json` is recomputed first and
   compared. A mismatch stops the run: an experiment that cannot reproduce
   the baseline cannot be read against it.
2. **One-class structure.** PCA is fitted on the HEALTHY plasma only, and the
   reconstruction error of every sample is its anomaly score. The score is
   then residualised on log burden (fitted on healthy only), because a score
   that only re-reads coverage is not a structure result.
3. **Supervised detection and stage discrimination.** Out-of-fold scores from
   L2 logistic regression on fold-internal principal components: cancer vs
   healthy, each stage vs healthy, early (I+II) vs late (III+IV), and I vs IV.
4. **Tissue-to-plasma transfer.** The deposit also carries 33 colorectal
   cancer tissues and 33 adjacent mucosa samples over the SAME 205,250 loci,
   so a tumour-vs-mucosa classifier trained on tissue can be applied to
   plasma. Two controls: a depth-only classifier trained the same way, and a
   burden-matched plasma subset.
5. **Tumour-informed detection.** The tissue samples carry the same patient
   numbering as the plasma samples (`Tcrc1`/`Tnm1` beside `Pcrc1`). The
   pairing is not documented, so it is MEASURED: the stage label of every
   `Tcrc{k}` is compared with `Pcrc{k}`. Only when they agree for every pair
   is the patient-specific signature run -- each patient's own tumour-minus-
   mucosa signature scored on their own plasma, against every healthy plasma,
   and against the other patients' plasma.

What this is not
----------------
The values are call counts, not methylation levels, so nothing here is a
methylation-level result. The models are classical (PCA, L2 logistic
regression, Welch t-test selection); the repository's GNN, Transformer
encoder, XGBoost and VAE arms were NOT run -- none of them has a real-data
loader for this matrix, and the question this script answers is whether the
cohort carries a stage signal at all, which has to be measured before a
heavier model is worth training on it.

Usage:
    python scripts/geo_gse124600_ai_early_detection.py \\
        --matrix-dir <dir with the three deposited .txt.gz matrices> \\
        --geo-records <gse124600_gsm.txt> \\
        --out-json results/geo_gse124600_ai_early_detection.json
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import os
import re
import sys
from datetime import datetime, timezone

import numpy as np
from scipy.stats import rankdata, spearmanr

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(_HERE)
# Repo root on sys.path so ``validation`` and ``src`` import whether this is
# run as ``python scripts/geo_gse124600_ai_early_detection.py`` or as a module.
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)

TISSUE_MATRIX = "GSE124600_MePM_of_tissues_v1.txt.gz"
BASELINE_ARTIFACT = "results/methylation_cohort_geo_gse124600.json"
STAGE_CODES = {"Stage_I": 1, "Stage_II": 2, "Stage_III": 3, "Stage_IV": 4}


def _load_cohort_module():
    """The committed reader/label helpers, imported rather than re-implemented."""
    path = os.path.join(_HERE, "geo_gse124600_methylation_cohort.py")
    spec = importlib.util.spec_from_file_location("gse124600_cohort", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


COHORT = _load_cohort_module()

# The channel itself lives in the package: the measurement is a result,
# and the component is what a later fusion layer can call.
from src.methylation.structure_channel import (  # noqa: E402
    call_indicators,
    called_loci_count,
    residualise_on_burden,
    structure_scores,
    supervised_scores,
    welch_t,
)


# ---------------------------------------------------------------- statistics

def auc_rank(y, scores) -> float:
    """The rank AUC with ties averaged -- the same statistic the cohort
    script's ``auc`` computes, expressed through scipy's ranks."""
    y = np.asarray(y)
    scores = np.asarray(scores, dtype=float)
    pos = y == 1
    n_pos, n_neg = int(pos.sum()), int((~pos).sum())
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    ranks = rankdata(scores)
    return float((ranks[pos].sum() - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg))


def permutation_p(y, scores, trials: int = 20000, seed: int = 20261208):
    """A label-permutation p-value for the rank AUC.

    Vectorised: the ranks are fixed across permutations, so each trial is one
    matrix product. ``--verify-permutation`` checks it against the committed
    ``permutation_p`` helper on the burden baseline.
    """
    y = np.asarray(y)
    scores = np.asarray(scores, dtype=float)
    pos = y == 1
    n_pos, n_neg = int(pos.sum()), int((~pos).sum())
    if n_pos == 0 or n_neg == 0:
        return float("nan"), float("nan")
    ranks = rankdata(scores).astype(np.float32)
    observed = (ranks[pos].sum() - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg)
    rng = np.random.default_rng(seed)
    perms = np.empty((trials, len(y)), dtype=np.float32)
    for i in range(trials):
        perms[i] = rng.permutation(y)
    sums = perms @ ranks
    aucs = (sums - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg)
    hits = int((aucs >= observed - 1e-12).sum())
    return round(float(observed), 4), round((hits + 1) / (trials + 1), 6)


def bootstrap_auc_ci(y, scores, n_boot: int = 2000, seed: int = 20261208,
                     alpha: float = 0.05):
    """Percentile bootstrap CI for the rank AUC, resampling samples."""
    y = np.asarray(y)
    scores = np.asarray(scores, dtype=float)
    rng = np.random.default_rng(seed)
    n = len(y)
    values = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        yy = y[idx]
        if yy.min() == yy.max():
            continue
        values.append(auc_rank(yy, scores[idx]))
    if not values:
        return float("nan"), float("nan")
    lo, hi = np.percentile(values, [100 * alpha / 2, 100 * (1 - alpha / 2)])
    return round(float(lo), 4), round(float(hi), 4)


def matched_burden_subset(burden: np.ndarray, group: np.ndarray,
                          target: np.ndarray, seed: int) -> np.ndarray:
    """Indices of healthy samples whose burden sits inside the target group's
    observed range -- the burden-matched control subset."""
    lo, hi = np.percentile(burden[target], [5, 95])
    return np.where((burden >= lo) & (burden <= hi) & group)[0]


# ------------------------------------------------------------------ loading

def read_tissue_kinds(path: str) -> dict[str, str]:
    """sample title -> tissue kind. The cohort helper reads disease state and
    stage; the tissue arm also needs the tissue kind."""
    records: dict[str, str] = {}
    text = open(path, encoding="utf-8", errors="replace").read()
    for block in text.split("^SAMPLE = ")[1:]:
        title = re.search(r"!Sample_title = (.+)", block)
        tissue = re.search(r"!Sample_characteristics_ch1 = tissue: (.+)", block)
        if title and tissue:
            records[title.group(1).strip()] = tissue.group(1).strip()
    return records


def read_accessions(path: str) -> dict[str, int]:
    """sample title -> SRA experiment accession number.

    The accession number is a submission-order proxy, which is the only handle
    this deposit offers on processing order.
    """
    records: dict[str, int] = {}
    text = open(path, encoding="utf-8", errors="replace").read()
    for block in text.split("^SAMPLE = ")[1:]:
        title = re.search(r"!Sample_title = (.+)", block)
        srx = re.search(r"SRX(\d+)", block)
        if title and srx:
            records[title.group(1).strip()] = int(srx.group(1))
    return records


def resolve_accession(name: str, records: dict[str, int]):
    for candidate in (name, re.sub(r"(_dup1\.5|_m)$", "", name)):
        if candidate in records:
            return records[candidate]
    return None


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--matrix-dir", required=True)
    ap.add_argument("--geo-records", required=True)
    ap.add_argument("--out-json",
                    default="results/geo_gse124600_ai_early_detection.json")
    ap.add_argument("--components", type=int, default=20)
    ap.add_argument("--supervised-components", type=int, default=50)
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--permutations", type=int, default=20000)
    ap.add_argument("--bootstrap", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=20261208)
    ap.add_argument("--verify-permutation", action="store_true",
                    help="check the vectorised permutation p against the "
                         "committed helper on the burden baseline")
    args = ap.parse_args()

    # ---------------------------------------------------------------- load
    names: list[str] = []
    blocks: list[np.ndarray] = []
    for name in COHORT.PLASMA_MATRICES:
        sample_names, matrix = COHORT.read_matrix(os.path.join(args.matrix_dir, name))
        names += sample_names
        blocks.append(matrix)
    plasma = np.concatenate(blocks, axis=1)
    tissue_names, tissue = COHORT.read_matrix(os.path.join(args.matrix_dir, TISSUE_MATRIX))
    print(f"plasma {plasma.shape[0]:,} loci x {plasma.shape[1]} samples; "
          f"tissue {tissue.shape[0]:,} loci x {tissue.shape[1]} samples")

    records = COHORT.read_geo_records(args.geo_records)
    labels, stages = [], []
    for name in names:
        disease, stage = COHORT.match_sample(name, records)
        labels.append(1 if "cancer" in disease.lower() else 0)
        stages.append(stage)
    labels = np.asarray(labels)
    stages = np.asarray(stages)

    kinds = read_tissue_kinds(args.geo_records)
    tissue_labels = np.asarray([
        1 if kinds.get(name, "").lower().startswith("colorectal") else 0
        for name in tissue_names])
    tissue_stages = np.asarray([COHORT.match_sample(name, records)[1]
                                for name in tissue_names])

    calls = call_indicators(plasma)
    burden = called_loci_count(calls)
    healthy = labels == 0
    cancer = labels == 1

    # ---------------------------------------------------------------- gate
    gate = {}
    baseline_path = os.path.join(_REPO, BASELINE_ARTIFACT)
    if os.path.exists(baseline_path):
        baseline = json.load(open(baseline_path))
        expected_overall = baseline["summaries"]["shared_loci_at_50pct"][
            "called_loci_count"]["auc"]
        observed_overall = round(COHORT.auc(labels, burden), 4)
        gate["burden_auc_overall"] = {
            "expected": expected_overall, "observed": observed_overall}
        for stage, block in baseline["per_stage_called_loci"].items():
            mask = cancer & (stages == stage)
            y = np.concatenate([np.ones(int(mask.sum())), np.zeros(int(healthy.sum()))])
            s = np.concatenate([burden[mask], burden[healthy]])
            gate[f"burden_auc_{stage}"] = {
                "expected": block["auc_vs_healthy"],
                "observed": round(COHORT.auc(y, s), 4)}
        gate["matches"] = all(abs(v["expected"] - v["observed"]) <= 1e-4
                              for v in gate.values() if isinstance(v, dict))
        print(f"gate: burden AUCs reproduce the committed artifact -> "
              f"{gate['matches']}")
        if not gate["matches"]:
            print("  the baseline does not reproduce; stopping")
            return 1
    else:
        gate["matches"] = None
        print("gate: no committed baseline artifact found; continuing without it")

    if args.verify_permutation:
        slow = COHORT.permutation_p(labels, burden, trials=2000, seed=args.seed)
        fast = permutation_p(labels, burden, trials=2000, seed=args.seed)
        print(f"permutation helper check: committed {slow} vs vectorised {fast} "
              f"(same statistic; the two p-values differ only by Monte Carlo "
              f"error because the RNG paths differ)")

    # ------------------------------------------------- one-class structure
    print("one-class structure (PCA fitted on healthy plasma only, scored "
          "out of fold) ...")
    structure = structure_scores(calls, healthy, args.components,
                                 args.folds, args.seed)
    structure_resid = residualise_on_burden(structure, burden, healthy)

    def stage_table(score: np.ndarray) -> dict:
        table = {}
        lo, hi = bootstrap_auc_ci(labels, score, args.bootstrap, args.seed)
        obs, p = permutation_p(labels, score, args.permutations, args.seed)
        table["all_cancer_vs_healthy"] = {
            "auc": obs, "permutation_p": p, "ci95": [lo, hi]}
        for stage in sorted(set(stages[cancer].tolist())):
            mask = cancer & (stages == stage)
            y = np.concatenate([np.ones(int(mask.sum())), np.zeros(int(healthy.sum()))])
            s = np.concatenate([score[mask], score[healthy]])
            lo, hi = bootstrap_auc_ci(y, s, args.bootstrap, args.seed)
            obs, p = permutation_p(y, s, args.permutations, args.seed)
            table[stage] = {"n": int(mask.sum()), "auc": obs,
                            "permutation_p": p, "ci95": [lo, hi]}
        return table

    one_class = {
        "n_components": args.components,
        "fitted_on": "healthy plasma only",
        "raw_reconstruction_error": stage_table(structure),
        "burden_residualised": stage_table(structure_resid),
    }
    print("  raw       all-cancer AUC",
          one_class["raw_reconstruction_error"]["all_cancer_vs_healthy"]["auc"],
          "| Stage_I",
          one_class["raw_reconstruction_error"].get("Stage_I", {}).get("auc"))
    print("  residual  all-cancer AUC",
          one_class["burden_residualised"]["all_cancer_vs_healthy"]["auc"],
          "| Stage_I",
          one_class["burden_residualised"].get("Stage_I", {}).get("auc"))

    # ------------------------------------------------ supervised detection
    print("supervised out-of-fold scores (fold-internal PCA + L2 LR) ...")
    supervised, splits = supervised_scores(
        calls, labels, args.supervised_components, args.folds, args.seed)
    supervised_table = stage_table(supervised)

    from validation.delong_test import delong_test
    delong = delong_test(labels, supervised, burden)
    print(f"  out-of-fold AUC {supervised_table['all_cancer_vs_healthy']['auc']} "
          f"vs burden {delong['auc_b']} (DeLong p={delong['p_value']:.4g})")

    # foldwise permuted-label null
    from src.foundation.label_control import (assert_not_degenerate,
                                              foldwise_permuted_labels)
    y_perm = foldwise_permuted_labels(labels, splits, args.seed)
    assert_not_degenerate(labels, y_perm)
    null_scores, _ = supervised_scores(
        calls, y_perm, args.supervised_components, args.folds, args.seed)
    null_auc = round(auc_rank(y_perm, null_scores), 4)

    # ------------------------------------------------ stage discrimination
    print("stage discrimination inside the cancer arm ...")
    codes = np.array([STAGE_CODES.get(s, 0) for s in stages])
    stage_arms = {}
    contrasts = (
        ("early_I_II_vs_late_III_IV", codes >= 1, 2,
         "Stage I+II against Stage III+IV"),
        ("stage_I_vs_stage_IV", (codes == 1) | (codes == 4), 1,
         "Stage I against Stage IV"),
    )
    for label, mask, threshold, description in contrasts:
        y = (codes[mask] > threshold).astype(int)
        entry = {"contrast": description,
                 "n_group0": int((y == 0).sum()), "n_group1": int((y == 1).sum())}
        for feature, values in (("burden", burden), ("structure", structure),
                                ("structure_residualised", structure_resid),
                                ("supervised_out_of_fold", supervised)):
            s = values[mask]
            lo, hi = bootstrap_auc_ci(y, s, args.bootstrap, args.seed)
            obs, p = permutation_p(y, s, args.permutations, args.seed)
            entry[feature] = {"auc": obs, "permutation_p": p, "ci95": [lo, hi]}
        stage_arms[label] = entry
        print(f"  {label} (n={entry['n_group0']} vs {entry['n_group1']}): "
              f"burden {entry['burden']['auc']}, "
              f"structure {entry['structure']['auc']}, "
              f"supervised {entry['supervised_out_of_fold']['auc']}")

    rho = spearmanr(codes[cancer], burden[cancer])
    rho_structure = spearmanr(codes[cancer], structure_resid[cancer])

    # ------------------------------------------------ tissue transfer
    print("tissue-to-plasma transfer ...")
    tissue_calls = call_indicators(tissue)
    tissue_rate = tissue_calls.mean(axis=0, keepdims=True)
    plasma_rate = calls.mean(axis=0, keepdims=True)
    tissue_norm = tissue_calls / np.maximum(tissue_rate, 1e-12)
    plasma_norm = calls / np.maximum(plasma_rate, 1e-12)

    t_stat = welch_t(tissue_norm[:, tissue_labels == 1],
                     tissue_norm[:, tissue_labels == 0])
    top = np.argsort(np.abs(t_stat))[::-1][:2000]
    from sklearn.linear_model import LogisticRegression
    transfer_model = LogisticRegression(C=1.0, max_iter=5000)
    transfer_model.fit(tissue_norm[top].T, tissue_labels)
    transfer_score = transfer_model.decision_function(plasma_norm[top].T)
    transfer_table = stage_table(transfer_score)

    depth_model = LogisticRegression(C=1.0, max_iter=5000)
    tissue_burden = (tissue > 0).sum(axis=0).astype(float).reshape(-1, 1)
    depth_model.fit(np.log(tissue_burden), tissue_labels)
    depth_score = depth_model.decision_function(np.log(burden.reshape(-1, 1)))
    depth_table = stage_table(depth_score)

    delong_transfer = delong_test(labels, transfer_score, depth_score)
    print(f"  transfer AUC {transfer_table['all_cancer_vs_healthy']['auc']} "
          f"vs depth-only {depth_table['all_cancer_vs_healthy']['auc']} "
          f"(DeLong p={delong_transfer['p_value']:.4g})")

    # Does the tissue classifier work at all, and does the direction reverse?
    from sklearn.model_selection import StratifiedKFold
    tissue_cv = np.zeros(len(tissue_labels))
    for train, test in StratifiedKFold(
            n_splits=args.folds, shuffle=True, random_state=args.seed).split(
            np.zeros(len(tissue_labels)), tissue_labels):
        fold_t = welch_t(tissue_norm[:, train][:, tissue_labels[train] == 1],
                         tissue_norm[:, train][:, tissue_labels[train] == 0])
        fold_top = np.argsort(np.abs(fold_t))[::-1][:2000]
        fold_model = LogisticRegression(C=1.0, max_iter=5000)
        fold_model.fit(tissue_norm[fold_top][:, train].T, tissue_labels[train])
        tissue_cv[test] = fold_model.decision_function(
            tissue_norm[fold_top][:, test].T)
    tissue_cv_auc = round(auc_rank(tissue_labels, tissue_cv), 4)

    plasma_t = welch_t(plasma_norm[:, cancer], plasma_norm[:, healthy])
    plasma_top = np.argsort(np.abs(plasma_t))[::-1][:2000]
    reverse_model = LogisticRegression(C=1.0, max_iter=5000)
    reverse_model.fit(plasma_norm[plasma_top].T, labels)
    reverse_score = reverse_model.decision_function(tissue_norm[plasma_top].T)
    rev_lo, rev_hi = bootstrap_auc_ci(tissue_labels, reverse_score,
                                      args.bootstrap, args.seed)
    rev_obs, rev_p = permutation_p(tissue_labels, reverse_score,
                                   args.permutations, args.seed)
    reverse = {"auc_tumour_vs_mucosa": rev_obs, "permutation_p": rev_p,
               "ci95": [rev_lo, rev_hi]}
    print(f"  tissue 5-fold CV AUC {tissue_cv_auc}; plasma-trained model "
          f"scored on tissue AUC {rev_obs}")

    # Submission-order confound: the only processing-order handle the deposit
    # offers is the SRA accession number.
    accessions = read_accessions(args.geo_records)
    plasma_srx = np.array([resolve_accession(n, accessions) or -1
                           for n in names])
    tissue_srx = np.array([resolve_accession(n, accessions) or -1
                           for n in tissue_names])

    def block(values, mask):
        v = values[mask & (values > 0)]
        if len(v) == 0:
            return None
        return {"n": int(len(v)), "min": int(v.min()), "max": int(v.max()),
                "median": float(np.median(v))}

    def overlaps(a, b):
        a, b = a[a > 0], b[b > 0]
        if len(a) == 0 or len(b) == 0:
            return None
        return bool(a.min() <= b.max() and b.min() <= a.max())

    accession_order = {
        "plasma_cancer": block(plasma_srx, cancer),
        "plasma_healthy": block(plasma_srx, healthy),
        "tissue_tumour": block(tissue_srx, tissue_labels == 1),
        "tissue_adjacent_mucosa": block(tissue_srx, tissue_labels == 0),
        "plasma_class_ranges_overlap": overlaps(plasma_srx[cancer],
                                                plasma_srx[healthy]),
        "tissue_class_ranges_overlap": overlaps(
            tissue_srx[tissue_labels == 1], tissue_srx[tissue_labels == 0]),
    }
    print("  accession blocks overlap: plasma",
          accession_order["plasma_class_ranges_overlap"], "| tissue",
          accession_order["tissue_class_ranges_overlap"])

    technical_gradient = {}
    for feature, values in (("burden", burden), ("structure", structure),
                            ("supervised_out_of_fold", supervised)):
        row = {}
        for cls, mask in (("cancer", cancer), ("healthy", healthy)):
            ok = mask & (plasma_srx > 0)
            r = spearmanr(plasma_srx[ok], values[ok])
            row[cls] = {"rho": round(float(r.statistic), 4),
                        "p": round(float(r.pvalue), 4)}
        technical_gradient[feature] = row

    matched = matched_burden_subset(burden, healthy, cancer, args.seed)
    matched_table = {}
    if len(matched) >= 20:
        y = np.concatenate([np.ones(int(cancer.sum())), np.zeros(len(matched))])
        for feature, values in (("burden", burden), ("transfer", transfer_score),
                                ("structure_residualised", structure_resid)):
            s = np.concatenate([values[cancer], values[matched]])
            lo, hi = bootstrap_auc_ci(y, s, args.bootstrap, args.seed)
            obs, p = permutation_p(y, s, args.permutations, args.seed)
            matched_table[feature] = {"auc": obs, "permutation_p": p,
                                      "ci95": [lo, hi]}
        print("  burden-matched healthy subset n =", len(matched),
              "| transfer AUC", matched_table["transfer"]["auc"])

    # ------------------------------------------------ tumour-informed (paired)
    print("tumour-informed pairing check ...")
    tissue_index = {name: i for i, name in enumerate(tissue_names)}
    plasma_index = {}
    for i, name in enumerate(names):
        base = re.sub(r"(_dup1\.5|_m)$", "", name)
        plasma_index.setdefault(base, i)
    pairs = []
    for k in range(1, 34):
        tumour, mucosa, plasma_name = f"Tcrc{k}", f"Tnm{k}", f"Pcrc{k}"
        if (tumour in tissue_index and mucosa in tissue_index
                and plasma_name in plasma_index):
            pairs.append({
                "k": k,
                "tumour": tissue_index[tumour],
                "mucosa": tissue_index[mucosa],
                "plasma": plasma_index[plasma_name],
                "tissue_stage": tissue_stages[tissue_index[tumour]],
                "plasma_stage": stages[plasma_index[plasma_name]],
            })
    agree = sum(1 for p in pairs if p["tissue_stage"] == p["plasma_stage"])
    pairing = {"n_pairs_with_all_three_samples": len(pairs),
               "n_stage_agreements": agree,
               "documented_in_geo": False,
               "reading": "The pairing is an inference from the sample "
                          "numbering; the stage labels are the measurement "
                          "that supports it."}

    tumour_informed = None
    if pairs and agree == len(pairs):
        print(f"  {len(pairs)} pairs, stage labels agree for all of them")
        tissue_bool = tissue > 0
        plasma_bool = plasma > 0
        matched_aucs, mismatched_aucs, stages_of_pairs = [], [], []
        per_stage_matched: dict[str, list] = {}
        for p in pairs:
            up = tissue_bool[:, p["tumour"]] & ~tissue_bool[:, p["mucosa"]]
            down = tissue_bool[:, p["mucosa"]] & ~tissue_bool[:, p["tumour"]]
            n_up, n_down = int(up.sum()), int(down.sum())
            if n_up < 50 or n_down < 50:
                continue
            score = (plasma_bool[up].sum(axis=0) / n_up
                     - plasma_bool[down].sum(axis=0) / n_down)
            healthy_scores = score[healthy]
            own = score[p["plasma"]]
            matched_aucs.append(float((healthy_scores < own).mean()
                                      + 0.5 * (healthy_scores == own).mean()))
            others = [score[q["plasma"]] for q in pairs if q["k"] != p["k"]]
            mismatched_aucs.append(float(np.mean([
                (healthy_scores < o).mean() + 0.5 * (healthy_scores == o).mean()
                for o in others])))
            stages_of_pairs.append(p["plasma_stage"])
            per_stage_matched.setdefault(p["plasma_stage"], []).append(
                matched_aucs[-1])
        if matched_aucs:
            rng = np.random.default_rng(args.seed)
            boot = []
            for _ in range(args.bootstrap):
                idx = rng.integers(0, len(matched_aucs), len(matched_aucs))
                boot.append(float(np.mean(np.asarray(matched_aucs)[idx])))
            lo, hi = np.percentile(boot, [2.5, 97.5])
            diff = np.asarray(matched_aucs) - np.asarray(mismatched_aucs)
            tumour_informed = {
                "n_patients_scored": len(matched_aucs),
                "mean_auc_own_plasma_vs_healthy": round(float(np.mean(matched_aucs)), 4),
                "ci95": [round(float(lo), 4), round(float(hi), 4)],
                "mean_auc_other_patients_plasma_vs_healthy":
                    round(float(np.mean(mismatched_aucs)), 4),
                "mean_own_minus_other": round(float(diff.mean()), 4),
                "per_stage_mean_auc": {
                    stage: {"n": len(v), "auc": round(float(np.mean(v)), 4)}
                    for stage, v in sorted(per_stage_matched.items())},
                "reading": "A patient-specific tumour-minus-mucosa signature "
                           "scored on that patient's own plasma against every "
                           "healthy plasma. The other patients' plasma is the "
                           "specificity control.",
            }
            print("  own-plasma mean AUC",
                  tumour_informed["mean_auc_own_plasma_vs_healthy"],
                  "| other patients' plasma",
                  tumour_informed["mean_auc_other_patients_plasma_vs_healthy"])
    else:
        print(f"  pairing not established ({agree}/{len(pairs)} stage "
              f"agreements); the tumour-informed arm is not run")

    payload = {
        "schema_version": "1.0",
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "accession": "GSE124600",
        "question": "Does a model that reads the joint call structure of the "
                    "GSE124600 matrices find an early-stage signal that the "
                    "called-locus count misses?",
        "cohort": {
            "n_plasma": int(plasma.shape[1]),
            "n_cancer": int(cancer.sum()),
            "n_healthy": int(healthy.sum()),
            "n_loci": int(plasma.shape[0]),
            "stage_distribution": {
                stage: int((cancer & (stages == stage)).sum())
                for stage in sorted(set(stages[cancer].tolist()))},
            "tissue_samples": int(tissue.shape[1]),
            "tissue_tumour": int((tissue_labels == 1).sum()),
            "tissue_adjacent_mucosa": int((tissue_labels == 0).sum()),
        },
        "matrix_semantics": {
            "plasma_zero_fraction": round(float((plasma == 0).mean()), 4),
            "plasma_max_value": float(plasma.max()),
            "tissue_zero_fraction": round(float((tissue == 0).mean()), 4),
            "tissue_max_value": float(tissue.max()),
            "median_called_loci_plasma": float(np.median(burden)),
            "median_called_loci_tissue": float(np.median(
                (tissue > 0).sum(axis=0))),
            "reading": "Both matrices are methylated-CpG CALL matrices, not "
                       "fractional methylomes, and the tissue arm is far "
                       "deeper than the plasma arm. Nothing measured here is "
                       "a methylation-level result.",
            "duplicate_loci_note": "4,520 rows share a (chr,start) position "
                                   "because a position can sit in two "
                                   "overlapping CpG islands; rows are kept as "
                                   "deposited and never deduplicated on "
                                   "(chr,start).",
        },
        "gate": gate,
        "one_class_structure": one_class,
        "supervised": {
            "model": "L2 logistic regression on fold-internal principal "
                     "components of the binary call matrix",
            "n_components": args.supervised_components,
            "folds": args.folds,
            "out_of_fold": supervised_table,
            "foldwise_permuted_label_null_auc": null_auc,
            "delong_vs_burden": {
                "auc_model": round(float(delong["auc_a"]), 4),
                "auc_burden": round(float(delong["auc_b"]), 4),
                "delta_burden_minus_model": round(float(delong["delta_auc"]), 4),
                "p_value": float(f"{float(delong['p_value']):.3g}"),
            },
        },
        "stage_discrimination": {
            "arms": stage_arms,
            "spearman_stage_vs_burden": {
                "rho": round(float(rho.statistic), 4),
                "p": round(float(rho.pvalue), 4)},
            "spearman_stage_vs_structure_residual": {
                "rho": round(float(rho_structure.statistic), 4),
                "p": round(float(rho_structure.pvalue), 4)},
        },
        "tissue_transfer": {
            "trained_on": "33 colorectal cancer tissues vs 33 adjacent mucosa",
            "features": "sample-normalised binary calls, top 2,000 loci by "
                        "Welch t",
            "plasma_scores": transfer_table,
            "depth_only_control": depth_table,
            "delong_transfer_vs_depth_only": {
                "auc_transfer": round(float(delong_transfer["auc_a"]), 4),
                "auc_depth_only": round(float(delong_transfer["auc_b"]), 4),
                "delta_depth_only_minus_transfer":
                    round(float(delong_transfer["delta_auc"]), 4),
                "p_value": round(float(delong_transfer["p_value"]), 6),
            },
            "tissue_5fold_cv_auc": tissue_cv_auc,
            "reverse_plasma_to_tissue": reverse,
            "burden_matched_healthy_subset": matched_table,
        },
        "accession_order": {
            **accession_order,
            "within_class_score_vs_accession": technical_gradient,
            "reading": "The SRA accession number is the only processing-order "
                       "handle the deposit offers. Where the two classes sit "
                       "in disjoint accession blocks, the class is confounded "
                       "with submission order and a classifier trained on that "
                       "contrast cannot be read as biology.",
        },
        "pairing": pairing,
        "tumour_informed": tumour_informed,
        "models_not_run": ["methylation_gnn", "ultrasensitive transformer "
                          "encoder", "xgboost_classifier", "vae_anomaly",
                          "screening_policy rl_agent"],
        "controls": ["committed-baseline gate", "foldwise permuted labels",
                     "label-permutation p", "percentile bootstrap CI",
                     "DeLong comparison against the burden baseline",
                     "depth-only classifier", "burden-matched healthy subset"],
    }

    os.makedirs(os.path.dirname(args.out_json) or ".", exist_ok=True)
    with open(args.out_json, "w") as handle:
        json.dump(payload, handle, indent=2)
        handle.write("\n")
    print(f"\n  wrote {args.out_json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
