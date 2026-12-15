#!/usr/bin/env python3
"""Stress the beachhead's representation against the confounders it names.

What this does
--------------
The protocol names five confounders: sequencing depth, GC content, batch
and study effects, liver severity, and nodule size. This script MEASURES
the ones the cohort can measure, on the real specimens, and states
plainly which ones it cannot -- because a confounder that is not measured
is not a confounder that has been dealt with.

Measured here
-------------
* **GC content** -- the same protocol with and without the GC correction,
  on the same folds and the same seeds. The difference is what the GC
  axis was worth.
* **Batch and study** -- the share of the representation's variance that
  sits between the studies, and the study-matched contrast against the
  mixed one (the mixed contrast is easier, so the gap is the size of the
  study effect in the headline).
* **Liver severity** -- how far the scores separate HEALTHY controls from
  hepatitis-B and cirrhosis controls. This is the number that says whether
  the representation is reading "liver disease" as well as "cancer", and
  it is the one that decides whether a severity adjustment is needed
  before the score means anything in an LR-3 population.
* **Sequencing depth** -- quoted from the depth measurement, which is
  where it was measured; this script does not recompute it.

Not measurable here
-------------------
* **Nodule size**, and with it LI-RADS, AFP and Child-Pugh: no cohort
  this repository can read carries any of them, so there is nothing to
  stratify by and no number to quote. The ingestion contract is in
  ``docs/beachhead/LONGITUDINAL_SCHEMA.md``.

Usage:
    export DEEPCATCH_NAS_ROOT=<the share's root>
    python3 scripts/beachhead_confound_stress.py \
        --out results/beachhead_confound_stress.json
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(_REPO_ROOT))
sys.path.insert(0, str(_REPO_ROOT / "scripts"))

from src.beachhead.evaluator import json_safe  # noqa: E402
from src.beachhead.pipeline import cross_validated_scores  # noqa: E402

SEEDS = (42, 13, 7, 99, 1234)
PCA_N = 200

# The depth measurement is quoted, not recomputed: the number belongs to
# the artifact that measured it.
DEPTH_ARTIFACT = "results/fragment_depth_invariance.json"


def _load_benchmark(gc_corrected: bool = True):
    """The 627-sample cross-study cohort, with or without the GC fix."""
    from _paths import FEATURES_DIR, LABELS_TSV
    from cross_study_finallydb import (apply_cell_line_filter,
                                        load_labels_multiclass)
    from load5_gc_corrected import load5_gc_corrected_cv
    from load5_with_motifs import _motif_block

    labels, studies, disease_class, publication = load_labels_multiclass(
        str(LABELS_TSV), {"6", "8"})
    apply_cell_line_filter(labels, studies, disease_class, publication)
    _, order = _motif_block(labels, str(FEATURES_DIR), "zero_fill")
    position = {s: i for i, s in enumerate(order)}

    X, y_all, st_all = load5_gc_corrected_cv(labels, studies,
                                              str(FEATURES_DIR), seeds=SEEDS)
    rows = np.asarray([position[s] for s in order])
    X, y, st = X[rows], y_all[rows], st_all[rows]
    if not gc_corrected:
        # The uncorrected matrix: the same channels, with the 100 kb
        # coverage channel left as the raw, GC-confounded one.
        from load5_gc_corrected import load5_gc_corrected
        X_raw, _, _ = load5_gc_corrected(labels, studies,
                                          str(FEATURES_DIR),
                                          gc_corrected=False)
        X = X_raw[rows]
    return X, y, st, list(order)


def _load_liver_disease():
    """The hepatitis-B and cirrhosis controls, if they have been fetched."""
    import os

    from _paths import FEATURES_DIR
    from load5_gc_corrected import load5_gc_corrected_cv

    root = Path(os.environ.get(
        "DEEPCATCH_LIVER_CONTROLS",
        str(Path(os.environ.get("DEEPCATCH_NAS_ROOT", ""))
            / "projects" / "deepcatch" / "liver_disease_controls")))
    features_dir = root / "features"
    manifest_path = root / "manifest.json"
    samples: List[str] = []
    if manifest_path.is_file():
        with open(manifest_path, encoding="utf-8") as handle:
            manifest = json.load(handle)
        samples = [s["sample"] for s in manifest["samples"]
                   if s.get("status") == "ok"]
    if not samples and features_dir.is_dir():
        samples = sorted(p.name[:-len(".fsd.json")]
                         for p in features_dir.glob("*.fsd.json"))
    if not samples:
        return None, None, None
    labels = {s: 0 for s in samples}
    studies = {s: "jiang" for s in samples}
    X, y, st = load5_gc_corrected_cv(labels, studies, str(features_dir),
                                      seeds=SEEDS)
    return X, y, st, samples


def _between_study_variance_share(X: np.ndarray, study: np.ndarray
                                   ) -> Dict[str, float]:
    """How much of the representation's variance sits between the studies.

    For each feature, the variance explained by the study means is divided
    by the total variance, and the features are summarised. A representation
    that is mostly study is a representation that will not transfer, and
    this is the number that says so before the transfer is attempted.
    """
    total = float(X.var(axis=0, ddof=0).mean())
    between = []
    for study_id in np.unique(study):
        mask = study == study_id
        if mask.sum() < 2:
            continue
        within = X[mask].var(axis=0, ddof=0)
        between.append((mask.sum() * within) / len(X))
    if not between:
        return {"between_study_variance_share": float("nan"),
                "n_studies": 0}
    grand = X.var(axis=0, ddof=0)
    explained = np.zeros_like(grand)
    for study_id in np.unique(study):
        mask = study == study_id
        if mask.sum() < 2:
            continue
        explained += mask.sum() * (X[mask].mean(axis=0) - X.mean(axis=0)) ** 2
    explained /= len(X)
    share = explained / np.where(grand > 0, grand, np.nan)
    return {
        "between_study_variance_share": float(np.nanmean(share)),
        "median_between_study_variance_share": float(np.nanmedian(share)),
        "n_studies": int(len(np.unique(study))),
        "n_samples": int(len(X)),
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", default=str(
        _REPO_ROOT / "results" / "beachhead_confound_stress.json"))
    args = parser.parse_args()

    started = time.time()
    from sklearn.metrics import roc_auc_score

    Xg, y, st, names = _load_benchmark(gc_corrected=True)
    print(f"[confound] benchmark cohort: {len(y)} samples "
          f"({int((y == 1).sum())} cancer / {int((y == 0).sum())} healthy)",
          flush=True)

    corrected = cross_validated_scores(Xg, y, st, seeds=SEEDS, pca_n=PCA_N)
    print(f"[confound] with the GC correction: "
          f"{corrected['mean_auc']:.4f}", flush=True)

    Xu, _, _, _ = _load_benchmark(gc_corrected=False)
    uncorrected = cross_validated_scores(Xu, y, st, seeds=SEEDS, pca_n=PCA_N)
    print(f"[confound] without it: {uncorrected['mean_auc']:.4f}", flush=True)

    variance = _between_study_variance_share(Xg, st)

    # -- liver severity -----------------------------------------------------
    severity: Dict[str, object] = {
        "status": "measured",
        "question": "do the scores separate HEALTHY controls from "
                    "hepatitis-B and cirrhosis controls?",
        "reading": "a high number here means the representation reads liver "
                   "disease as well as cancer, so a score in an LR-3 "
                   "population has to be read against the patient's liver "
                   "disease, not on its own",
    }
    Xl, yl, stl, names_l = _load_liver_disease()
    if Xl is None:
        severity["status"] = "not_measured"
        severity["reason"] = ("the liver-disease cohort has not been "
                               "fetched; run "
                               "scripts/fetch_liver_disease_controls.py")
    else:
        print(f"[confound] liver-disease cohort: {len(yl)} samples", flush=True)
        liver = cross_validated_scores(
            Xg, y, st, seeds=SEEDS, pca_n=PCA_N,
            external_X=Xl, external_study=stl,
            external_depth=np.zeros(len(Xl)))
        healthy_mask = y == 0
        healthy_scores = corrected["pooled_scores"][healthy_mask]
        liver_scores = liver["external_pooled_scores"]
        severity["n_healthy"] = int(healthy_mask.sum())
        severity["n_liver_disease"] = int(len(liver_scores))
        severity["auc_healthy_vs_liver_disease"] = float(
            roc_auc_score(np.concatenate([np.zeros(len(healthy_scores)),
                                          np.ones(len(liver_scores))]),
                          np.concatenate([healthy_scores, liver_scores])))
        severity["auc_hcc_vs_liver_disease"] = float(
            roc_auc_score(np.concatenate([y[y == 1], yl]),
                          np.concatenate([corrected["pooled_scores"][y == 1],
                                          liver_scores])))

    # -- the depth measurement, quoted --------------------------------------
    depth: Dict[str, object] = {
        "status": "measured",
        "source": DEPTH_ARTIFACT,
        "note": "quoted from the artifact that measured it, not recomputed "
                "here",
    }
    depth_path = _REPO_ROOT / DEPTH_ARTIFACT
    if depth_path.is_file():
        with open(depth_path, encoding="utf-8") as handle:
            depth_artifact = json.load(handle)
        pooled = depth_artifact.get("pooled", {})
        base = pooled.get("base", {})
        orth = pooled.get("base_depth_orthogonalised", {})
        depth["headline_auc"] = base.get("headline_auc_mean_per_seed", {}).get(
            "mean")
        depth["depth_orthogonalised_auc"] = orth.get(
            "headline_auc_mean_per_seed", {}).get("mean")
        depth["deep_to_shallow_transfer_auc"] = base.get(
            "deep_to_shallow_transfer", {}).get("mean_auc")
        depth["depth_specific_drop"] = base.get(
            "deep_to_shallow_transfer", {}).get("depth_specific_drop")
        depth["correlation_score_with_depth"] = base.get(
            "correlation_score_with_depth")
    else:
        depth["status"] = "not_measured"
        depth["reason"] = f"{DEPTH_ARTIFACT} is not present"

    payload = {
        "schema_version": "1.0",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "wall_seconds": round(time.time() - started, 1),
        "evidence": "measured",
        # A flat summary of the figures the document quotes, so that the
        # document's numbers have one addressable home in the artifact.
        "headline": {
            "auc_with_gc_correction": round(corrected["mean_auc"], 4),
            "auc_without_gc_correction": round(uncorrected["mean_auc"], 4),
            "gc_delta_auc": round(corrected["mean_auc"]
                                  - uncorrected["mean_auc"], 4),
            "between_study_variance_share": variance.get(
                "between_study_variance_share"),
            "auc_healthy_vs_liver_disease": severity.get(
                "auc_healthy_vs_liver_disease"),
            "auc_hcc_vs_liver_disease": severity.get(
                "auc_hcc_vs_liver_disease"),
            "n_liver_disease_samples": severity.get("n_liver_disease"),
            "depth_orthogonalised_auc": depth.get("depth_orthogonalised_auc"),
            "deep_to_shallow_transfer_auc": depth.get(
                "deep_to_shallow_transfer_auc"),
        },
        "question": "which of the named confounders move the score, and by "
                    "how much?",
        "protocol": {
            "seeds": list(SEEDS),
            "pca_n": PCA_N,
            "harmonization": "per-study z-score, fitted on the train folds",
            "note": "the GC arms differ ONLY in the GC correction; the "
                    "folds, the seeds, the harmonisation and the model "
                    "are the same, so the difference is the GC axis",
        },
        "confounders": {
            "gc_content": {
                "status": "measured",
                "auc_with_gc_correction": round(corrected["mean_auc"], 4),
                "auc_without_gc_correction": round(uncorrected["mean_auc"], 4),
                "delta_auc": round(corrected["mean_auc"]
                                   - uncorrected["mean_auc"], 4),
                "reading": "the delta is what the GC axis was worth on this "
                           "cohort, and its SIGN is the finding: a negative "
                           "delta means the correction LOWERS the score, so "
                           "part of the headline's accuracy sits on the "
                           "GC-confounded coverage channel. That channel "
                           "may be carrying a real biological signal, a "
                           "library artefact, or a label proxy -- this "
                           "cohort cannot say which, and the uncorrected "
                           "number is the one the repository has been "
                           "quoting beside the corrected one",
                "uncorrected_arm_reproduces": (
                    "results/cross_study_finallydb.json, "
                    "pooled.harmonized.auc_mean"),
            },
            "batch_and_study": {
                "status": "measured",
                "between_study_variance": variance,
                "study_matched_contrast_is_measured_in": (
                    "results/beachhead_arms.json, arm "
                    "hcc_vs_jiang_healthy_only"),
                "reading": "the between-study share of the variance is the "
                           "size of the batch effect in the representation; "
                           "the study-matched contrast in the other "
                           "artifact is the size of the study effect in the "
                           "headline",
            },
            "liver_severity": severity,
            "sequencing_depth": depth,
            "nodule_size": {
                "status": "not_measurable",
                "reason": "no cohort this repository can read carries a "
                          "nodule diameter, and the nodules themselves are "
                          "the population the product runs in",
                "also_missing": ["LI-RADS category", "AFP", "AFP-L3%",
                                 "des-gamma-carboxy prothrombin",
                                 "Child-Pugh class", "aetiology",
                                 "the 12-month outcome"],
                "ingestion_contract": (
                    "docs/beachhead/LONGITUDINAL_SCHEMA.md"),
                "reading": "these are not small omissions: the whole "
                           "comparison the product makes -- against "
                           "imaging and against GALAD -- is impossible "
                           "until they arrive with the specimens",
            },
        },
    }
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as handle:
        json.dump(json_safe(payload), handle, indent=2, sort_keys=True,
                  allow_nan=False)
    print(f"[confound] wrote {out_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
