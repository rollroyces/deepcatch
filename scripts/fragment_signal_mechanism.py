#!/usr/bin/env python3
"""What the end-motif family's in-domain signal is not.

The question
------------
The family was measured on the cohort's own protocol, where it reads
0.9917 against the 5-channel profile's 0.9770 -- and then
it was measured on the leave-one-study-out benchmark, where it reads
0.55-0.61 against the base's 0.9361 and 0.6805, indistinguishable
from its own permuted control. So the in-domain lift is not a better
representation; it is something about this cohort.

This script asks what that something is, by ruling the candidates out
one at a time and by measuring how much of the lift sits in the part
of the cohort whose classes come from different sample series:

* **the GC axis** -- the coverage profile's GC axis is the confound the
  benchmark's GC correction exists to remove. It is measured twice: once
  with the per-chromosome reference the repository falls back to when
  its own reference file is missing, and once with the exact
  per-100kb-bin reference built from the genome. The per-sample GC-axis
  coordinate is the least-squares slope of a sample's own coverage
  profile on the GC reference, and the question is whether it separates
  the classes at all.
* **the read length** -- FinaleDB publishes a per-sample ``seqConfig``
  with the read length and the instrument. The read length sets the
  insert-size distribution, which sets where the fragment ends sit, so
  it is a natural fingerprint of the end-motif profile.
* **the sample series** -- FinaleDB's sample ids show that Jiang's
  controls are a different series ("CN") from its cancers ("HN",
  "HOTN"), while Cristiano's two classes share one series ("EGAR").
  The arms are therefore measured per study, so that "how much of the
  family's in-domain lift sits in the study whose class is aligned with
  its sample series" has a number.

Usage:
    export DEEPCATCH_NAS_ROOT=<the share's root>
    python3 scripts/fragment_signal_mechanism.py
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
import urllib.request
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import numpy as np

_HERE = Path(__file__).resolve().parent
_REPO = _HERE.parent
if str(_REPO) not in sys.path:
    sys.path.insert(0, str(_REPO))
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

from representation import (  # noqa: E402
    DEFAULT_REPRESENTATION,
    REPRESENTATIONS,
)

from _paths import NAS_ROOT  # noqa: E402

#: The benchmark's protocol.
SEEDS = (42, 13, 7, 99, 1234)
PCA_N = 200
#: FinaleDB's public API.
API = "http://finaledb.research.cchmc.org/api/v1/seqrun"
#: How many samples the family cache holds.
FAMILY = "motif6"


def _correlation(a: np.ndarray, b: np.ndarray) -> float:
    a = a - a.mean()
    b = b - b.mean()
    return float(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b)))


def _gc_axis(features_dir: Path, samples: Sequence[str],
             gc_ref: np.ndarray) -> np.ndarray:
    """The per-sample GC-axis coordinate.

    The least-squares slope of the sample's own coverage profile on the
    GC reference: how much of the sample's coverage sits where the
    genome is GC-rich, relative to the cohort. It is the axis the
    benchmark's GC correction removes, so if the family carries it, the
    family's in-domain lift is the confound.
    """
    gc_centered = gc_ref - gc_ref.mean()
    denom = float(np.dot(gc_centered, gc_centered))
    out = np.zeros(len(samples))
    for index, sample in enumerate(samples):
        counts = np.load(
            features_dir / f"{sample}.delfi_100kb_counts.npy").astype(float)
        centered = counts - counts.mean()
        out[index] = float(np.dot(centered, gc_centered)) / denom
    return out


def _seqrun_configs(cache: Path) -> Dict[str, Dict[str, object]]:
    """Every sample's library configuration, from FinaleDB's API."""
    if cache.is_file():
        rows = json.loads(cache.read_text(encoding="utf-8"))
    else:
        rows = []
        offset = 0
        while True:
            with urllib.request.urlopen(
                    f"{API}?page_size=50&offset={offset}", timeout=60) as h:
                page = json.load(h)
            results = page.get("results", [])
            rows.extend(results)
            offset += len(results)
            if offset >= page.get("total", 0) or not results:
                break
        cache.write_text(json.dumps(rows), encoding="utf-8")
    out: Dict[str, Dict[str, object]] = {}
    for row in rows:
        name = (row.get("sample") or {}).get("name")
        if not name:
            continue
        out[name] = {
            "readlen": (row.get("seqConfig") or {}).get("readlen"),
            "instrument": (row.get("seqConfig") or {}).get("instrument"),
            "alt_id": (row.get("altId") or {}).get("original"),
        }
    return out


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--nas-root", default=(str(NAS_ROOT)
                                              if NAS_ROOT else None))
    parser.add_argument("--representation",
                        choices=REPRESENTATIONS,
                        default=DEFAULT_REPRESENTATION,
                        help="which coverage channel the arm is fitted on "
                             "(docs/beachhead/GC_ARM_DECISION.md)")
    parser.add_argument("--feature-dir", default=None,
                        help="the family cache (default: <nas>/projects/"
                             "deepcatch/fragment_features)")
    parser.add_argument("--gc-reference", default=None,
                        help="an exact per-100kb-bin GC reference .npy; "
                             "without it the repository's per-chromosome "
                             "fallback is used")
    parser.add_argument("--out", default=str(
        _REPO / "results" / "fragment_signal_mechanism.json"))
    args = parser.parse_args(argv)

    if args.nas_root is None:
        raise SystemExit("no NAS share: pass --nas-root or set "
                         "DEEPCATCH_NAS_ROOT")
    nas = Path(args.nas_root)
    feature_dir = Path(args.feature_dir) if args.feature_dir else \
        nas / "projects" / "deepcatch" / "fragment_features"

    started = time.time()
    from _paths import FEATURES_DIR, LABELS_TSV
    from cross_study_finallydb import (apply_cell_line_filter,
                                        load_labels_multiclass)
    from cross_study_model_design import run_protocol
    from fragment_family_transfer import _family_matrix
    from load5_gc_corrected import (load5_gc_corrected,
                                     load5_gc_corrected_cv)
    from load5_with_motifs import _motif_block
    from sklearn.metrics import roc_auc_score

    labels, studies, disease_class, publication = load_labels_multiclass(
        str(LABELS_TSV), {"6", "8"})
    apply_cell_line_filter(labels, studies, disease_class, publication)

    _, order = _motif_block(labels, str(FEATURES_DIR), "zero_fill")
    position = {s: i for i, s in enumerate(order)}
    samples = [s for s in order if (feature_dir / f"{s}.{FAMILY}.npy").is_file()]
    rows = np.asarray([position[s] for s in samples])
    family = _family_matrix(feature_dir, samples, FAMILY)

    configs = _seqrun_configs(Path("/tmp/finaledb_seqruns.json"))
    with_config = [s for s in samples if s in configs]
    rows = np.asarray([position[s] for s in with_config])
    family = family[[s in configs for s in samples]]
    samples = with_config

    if args.representation == "per-sample-normalised":
        X_fine, y_all, st_all = load5_gc_corrected(
            labels, studies, str(FEATURES_DIR), gc_corrected=False)
    else:
        X_fine, y_all, st_all = load5_gc_corrected_cv(
            labels, studies, str(FEATURES_DIR), seeds=SEEDS,
            gc_npy=args.gc_reference)
    X_fine, y, st = X_fine[rows], y_all[rows], st_all[rows]

    import importlib
    honest = importlib.import_module("honest_benchmark")
    X_legacy, _, _ = honest.load5(labels, studies, feat_dir=str(FEATURES_DIR))
    X_legacy = X_legacy[rows]

    def scores(matrix, target=None, study=None):
        target = y if target is None else target
        study = st if study is None else study
        oof, per_seed, _, _ = run_protocol(matrix, target, study,
                                           list(SEEDS), PCA_N, ["lr"])
        return (np.asarray(oof["lr"], dtype=float),
                [round(float(a), 4) for a in per_seed["lr"]],
                round(float(np.mean(per_seed["lr"])), 4))

    legacy_scores, _, legacy_auc = scores(X_legacy)
    fine_scores, fine_seeds, fine_auc = scores(X_fine)
    family_scores, family_seeds, family_auc = scores(family)

    # ---- the GC axis, on the reference the run used -------------------
    # The repository's own re-export: the sibling pipeline has a
    # gc_correction too, and it is not the one this repository corrects
    # with.
    from load5_gc_corrected import load_gc_reference
    gc_ref = load_gc_reference(gc_npy=args.gc_reference)
    coordinate = _gc_axis(Path(FEATURES_DIR), samples, gc_ref)
    auc_coordinate = float(roc_auc_score(y, coordinate))

    # ---- the read length ----------------------------------------------
    readlen = np.asarray([configs[s]["readlen"] for s in samples])
    readlen_groups = {}
    for value in sorted(set(readlen.tolist())):
        mask = readlen == value
        if len(set(y[mask].tolist())) < 2:
            continue
        readlen_groups[str(value)] = {
            "n_samples": int(mask.sum()),
            "n_cancer": int((y[mask] == 1).sum()),
            "n_control": int((y[mask] == 0).sum()),
            "family_auc_within": round(
                float(roc_auc_score(y[mask], family_scores[mask])), 4),
            "base_auc_within": round(
                float(roc_auc_score(y[mask], fine_scores[mask])), 4),
        }

    # ---- the per-study decomposition ---------------------------------
    subsets = {"pooled": np.ones(len(y), dtype=bool)}
    for study in sorted(set(st.tolist())):
        subsets[study] = st == study
    per_study = {}
    for name, mask in subsets.items():
        row = {}
        for label, matrix in (("base", X_fine), ("legacy_base", X_legacy),
                              ("family", family)):
            _, _, auc = scores(matrix[mask], y[mask], st[mask])
            row[label] = auc
        row["family_minus_base"] = round(row["family"] - row["base"], 4)
        per_study[name] = row

    payload = {
        "schema_version": "1.0",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "wall_seconds": round(time.time() - started, 1),
        "representation": args.representation,
        "question": "What is the end-motif family's in-domain signal, and "
                    "how much of it sits in the cohort's confounded "
                    "subset?",
        "config": {
            "family": FAMILY,
            "n_samples": len(samples),
            "seeds": list(SEEDS),
            "pca_n": PCA_N,
            "gc_reference": (args.gc_reference or
                             "the repository's per-chromosome fallback"),
            "gc_reference_bins": int(gc_ref.shape[0]),
            "gc_reference_distinct_values": int(len(np.unique(
                np.round(gc_ref, 6)))),
        },
        "gc_axis": {
            "coordinate_auc_as_a_score": round(auc_coordinate, 4),
            "corr_with_legacy_base_score": round(
                _correlation(legacy_scores, coordinate), 4),
            "corr_with_corrected_base_score": round(
                _correlation(fine_scores, coordinate), 4),
            "corr_with_family_score": round(
                _correlation(family_scores, coordinate), 4),
        },
        "read_length": {
            "groups": readlen_groups,
            "instruments": sorted({str(configs[s]["instrument"])
                                   for s in samples}),
        },
        "per_study": per_study,
        "arms": {
            "base": {"mean_auc": fine_auc, "per_seed_auc": fine_seeds},
            "legacy_base": {"mean_auc": legacy_auc},
            "family": {"mean_auc": family_auc, "per_seed_auc": family_seeds},
        },
    }
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2, sort_keys=True),
                        encoding="utf-8")
    print(f"[mech] wrote {out_path}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
