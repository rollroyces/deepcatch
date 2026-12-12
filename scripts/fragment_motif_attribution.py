#!/usr/bin/env python3
"""Which 6-mers carry the family's in-domain signal?

The question
------------
The end-motif families were measured, the carrier was identified (the
lift rises with the length of the end word), and the carrier was then
shown not to transfer. What is left is the mechanism question: the 6-mer
block is 4,096 numbers per sample, and the in-domain signal sits
somewhere inside it. Two very different things could be true:

* a handful of specific 6-mers carry the signal -- a recognition site, a
  cleavage signature, something with a name;
* the signal is spread over the block -- a property of the *distribution*
  rather than of any particular motif.

This script tells the two apart, and it does it against a null: the same
statistic is computed on label-permuted labels, because with 4,096
features every one of them picks up a little spurious separation, and
"the top 6-mer is informative" only means something if it beats what a
permuted label produces.

The statistics, per 6-mer, over the samples the benchmark measures:

* the **univariate AUC** of that 6-mer's frequency as a score;
* the **point-biserial correlation** between the frequency and the class;
* the **frequency gap** (cancer minus control, in pooled standard
  deviations).

The concentration is then the share of the total |correlation| the top
1 / 10 / 100 6-mers hold -- against the same statistic under the
permuted-label null -- and the 6-mers are grouped by what they contain
(a CpG dinucleotide, their GC content), so a CpG-driven signature is
distinguishable from a GC-driven one.

Note on the statistics: the features are continuous frequencies, so the
mutual information between a feature and the label is not defined without
binning it first, and a naive formula silently returns the label's own
entropy for every feature. The AUC and the point-biserial correlation
are used here because they need no binning and because the null says
plainly what "informative" is worth.

Usage:
    export DEEPCATCH_NAS_ROOT=<the share's root>
    python3 scripts/fragment_motif_attribution.py --family motif6
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import numpy as np

_HERE = Path(__file__).resolve().parent
_REPO = _HERE.parent
if str(_REPO) not in sys.path:
    sys.path.insert(0, str(_REPO))
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

from _paths import NAS_ROOT  # noqa: E402

#: How many label permutations the null is built from.
NULL_PERMUTATIONS = 200
#: The top-k cuts the concentration is reported at.
TOP_KS = (1, 10, 100)


def _k_of(family: str) -> int:
    """The word length of a family: ``motif6`` is a 6-mer."""
    digits = "".join(ch for ch in family if ch.isdigit())
    if not digits:
        raise ValueError(f"the family name {family!r} carries no word length")
    return int(digits)


def _letters(index: int, k: int) -> str:
    """The k-mer whose code is ``index`` (A=0, C=1, G=2, T=3, first base
    most significant -- the convention the extractor uses)."""
    out = []
    code = index
    for _ in range(k):
        out.append("ACGT"[code & 3])
        code >>= 2
    return "".join(reversed(out))


def _univariate_auc(scores: np.ndarray, y: np.ndarray) -> np.ndarray:
    """The AUC of each column as a score, vectorised over the columns.

    The AUC is the Mann-Whitney statistic: P(s_pos > s_neg) + 0.5
    P(s_pos == s_neg), averaged over the positive/negative pairs.
    """
    pos = scores[y == 1]
    neg = scores[y == 0]
    out = np.zeros(scores.shape[1], dtype=float)
    chunk = 64
    for start in range(0, scores.shape[1], chunk):
        block = scores[:, start:start + chunk]
        pos_block = block[y == 1]
        neg_block = block[y == 0]
        greater = (pos_block[:, None, :] >
                   neg_block[None, :, :]).sum(axis=(0, 1))
        equal = (pos_block[:, None, :] ==
                 neg_block[None, :, :]).sum(axis=(0, 1))
        out[start:start + block.shape[1]] = (greater + 0.5 * equal) / (
            pos_block.shape[0] * neg_block.shape[0])
    return out


def _point_biserial(frequencies: np.ndarray, y: np.ndarray) -> np.ndarray:
    """The correlation between each column and the label, per column."""
    yv = (y == 1).astype(float)
    xc = frequencies - frequencies.mean(axis=0)
    yc = (yv - yv.mean()).reshape(-1, 1)
    denom = (np.sqrt((xc ** 2).sum(axis=0)) *
             np.sqrt((yc ** 2).sum()))
    numerator = (xc * yc).sum(axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(denom > 0,
                       numerator / np.where(denom > 0, denom, 1.0), 0.0)


def _concentration(strength: np.ndarray, top_ks: Sequence[int]
                   ) -> Dict[str, float]:
    """The share of the total strength the top k features hold."""
    order = np.argsort(strength)[::-1]
    total = float(strength.sum())
    out: Dict[str, float] = {}
    for k in top_ks:
        out[f"share_top_{k}"] = (float(strength[order[:k]].sum()) / total
                                 if total > 0 else float("nan"))
    out["max"] = round(float(strength.max()), 6)
    out["total"] = round(total, 6)
    return out


def _groups(motifs: Sequence[str], k: int) -> Dict[str, List[int]]:
    """Which features belong to which group, by what they contain."""
    groups: Dict[str, List[int]] = {"cpg": [], "gc_low": [], "gc_mid": [],
                                    "gc_high": []}
    for index, motif in enumerate(motifs):
        if "CG" in motif:
            groups["cpg"].append(index)
        gc = (motif.count("G") + motif.count("C")) / k
        key = "gc_low" if gc < 0.34 else ("gc_mid" if gc < 0.67 else "gc_high")
        groups[key].append(index)
    return groups


def _group_breakdown(strength: np.ndarray, motifs: Sequence[str], k: int,
                     threshold: float) -> Dict[str, object]:
    """The signal by what the 6-mers contain."""
    out: Dict[str, object] = {}
    for name, members in _groups(motifs, k).items():
        if not members:
            out[name] = {"n_features": 0}
            continue
        selected = np.asarray(members)
        block = strength[selected]
        out[name] = {
            "n_features": len(members),
            "mean_strength": round(float(block.mean()), 6),
            "max_strength": round(float(block.max()), 6),
            "n_above_threshold": int((block > threshold).sum()),
        }
    return out


def _per_study(matrix: np.ndarray, y: np.ndarray, study: np.ndarray,
               permutations: int, motifs: Sequence[str],
               top_n: int = 10) -> Dict[str, object]:
    """The same statistics inside each study separately.

    The pooled statistics say that every 6-mer separates the classes a
    little. This says where: if the separation is present inside both
    studies, it is a systematic within-study difference (which the
    leave-one-study-out measurement says does not carry across studies),
    and if it is present in one study only, it is that study's own
    library or batch structure lining up with the class split.
    """
    out: Dict[str, object] = {}
    rng = np.random.default_rng(20261211)
    for name in sorted(set(study.tolist())):
        mask = study == name
        block = matrix[mask]
        labels = y[mask]
        if len(set(labels.tolist())) < 2 or len(labels) < 40:
            out[str(name)] = {"n_samples": int(mask.sum()), "skipped": True}
            continue
        observed = np.abs(_point_biserial(block, labels))
        null_max = np.zeros(permutations)
        null_mean = np.zeros(permutations)
        for draw in range(permutations):
            permuted = rng.permutation(labels)
            null = np.abs(_point_biserial(block, permuted))
            null_max[draw] = float(null.max())
            null_mean[draw] = float(null.mean())
        signed = _point_biserial(block, labels)
        order = np.argsort(np.abs(signed))[::-1][:top_n]
        out[str(name)] = {
            "n_samples": int(mask.sum()),
            "n_cancer": int((labels == 1).sum()),
            "observed_mean_strength": round(float(observed.mean()), 8),
            "observed_max_strength": round(float(observed.max()), 6),
            "null_mean_strength": round(float(null_mean.mean()), 8),
            "null_max_strength": round(float(null_max.max()), 6),
            "mean_strength_over_null": round(
                float(observed.mean() / max(null_mean.mean(), 1e-12)), 3),
            "top_features": [
                {"motif": motifs[int(index)],
                 "point_biserial": round(float(signed[int(index)]), 5)}
                for index in order
            ],
        }
    return out


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--nas-root", default=(str(NAS_ROOT)
                                              if NAS_ROOT else None))
    parser.add_argument("--family", default="motif6")
    parser.add_argument("--feature-dir", default=None,
                        help="the family cache (default: <nas>/projects/"
                             "deepcatch/fragment_features)")
    parser.add_argument("--out", default=str(
        _REPO / "results" / "fragment_motif_attribution.json"))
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
    from fragment_family_transfer import PCA_N, SEEDS, _family_matrix
    from fragment_feature_families import load_family
    from load5_with_motifs import _motif_block

    labels, studies, disease_class, publication = \
        load_labels_multiclass(str(LABELS_TSV), {"6", "8"})
    apply_cell_line_filter(labels, studies, disease_class, publication)
    _, order = _motif_block(labels, str(FEATURES_DIR), "zero_fill")
    position = {sample: index for index, sample in enumerate(order)}
    samples = [s for s in order
               if load_family(feature_dir, s, args.family) is not None]
    matrix = _family_matrix(feature_dir, samples, args.family)
    y_all = np.asarray([labels.get(s, 0) for s in order], dtype=int)
    y = np.asarray([y_all[position[s]] for s in samples], dtype=int)
    st_all = np.asarray([studies.get(s, "") for s in order], dtype=object)
    study = np.asarray([st_all[position[s]] for s in samples], dtype=object)
    k = _k_of(args.family)
    print(f"[attr] {len(samples)} samples, {matrix.shape[1]} features, k={k}",
          file=sys.stderr, flush=True)

    motifs = [_letters(index, k) for index in range(matrix.shape[1])]
    auc = _univariate_auc(matrix, y)
    corr = _point_biserial(matrix, y)
    strength = np.abs(corr)
    gap = ((matrix[y == 1].mean(axis=0) - matrix[y == 0].mean(axis=0))
           / np.maximum(matrix.std(axis=0), 1e-12))

    rng = np.random.default_rng(20261211)
    null_max = np.zeros(NULL_PERMUTATIONS)
    null_share = np.zeros(NULL_PERMUTATIONS)
    null_strength_mean = np.zeros(NULL_PERMUTATIONS)
    for draw in range(NULL_PERMUTATIONS):
        permuted = rng.permutation(y)
        null_corr = _point_biserial(matrix, permuted)
        null_strength = np.abs(null_corr)
        null_max[draw] = float(null_strength.max())
        null_share[draw] = _concentration(null_strength, TOP_KS)["share_top_10"]
        null_strength_mean[draw] = float(null_strength.mean())
        if (draw + 1) % 25 == 0:
            print(f"[attr] null {draw + 1}/{NULL_PERMUTATIONS}",
                  file=sys.stderr, flush=True)

    observed = _concentration(strength, TOP_KS)
    # The threshold the group breakdown uses: the null's strongest
    # feature, so "above threshold" means "stronger than anything a
    # permuted label produced".
    threshold = float(null_max.max())
    order_strength = np.argsort(strength)[::-1]

    top = []
    for index in order_strength[:20]:
        top.append({
            "motif": motifs[index],
            "point_biserial": round(float(corr[index]), 5),
            "univariate_auc": round(float(auc[index]), 4),
            "frequency_gap_sd": round(float(gap[index]), 4),
            "mean_frequency_cancer": float(
                f"{matrix[y == 1, index].mean():.8f}"),
            "mean_frequency_control": float(
                f"{matrix[y == 0, index].mean():.8f}"),
        })

    payload = {
        "schema_version": "1.0",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "wall_seconds": round(time.time() - started, 1),
        "question": "Which 6-mers carry the end-motif family's in-domain "
                    "signal, and is the signal concentrated in a few of "
                    "them or spread over the block?",
        "config": {
            "family": args.family,
            "k": k,
            "n_samples": len(samples),
            "n_features": int(matrix.shape[1]),
            "null_permutations": NULL_PERMUTATIONS,
            "null_seed": 20261211,
            "statistics": "per feature: the univariate AUC of the "
                          "frequency as a score, the point-biserial "
                          "correlation with the class, and the frequency "
                          "gap in pooled standard deviations",
            "pca_n": PCA_N,
            "seeds": list(SEEDS),
        },
        "observed": {
            "concentration": observed,
            "null_max_strength": {
                "mean": round(float(null_max.mean()), 6),
                "std": round(float(null_max.std()), 6),
                "max": round(float(null_max.max()), 6),
            },
            "null_share_top_10": {
                "mean": round(float(null_share.mean()), 6),
                "std": round(float(null_share.std()), 6),
                "max": round(float(null_share.max()), 6),
            },
            "null_mean_strength": {
                "mean": round(float(null_strength_mean.mean()), 6),
                "std": round(float(null_strength_mean.std()), 6),
            },
            "observed_mean_strength": round(float(strength.mean()), 6),
            "group_breakdown": _group_breakdown(strength, motifs, k, threshold),
            "threshold_for_above": round(threshold, 6),
            "per_study": _per_study(matrix, y, study, NULL_PERMUTATIONS,
                                    motifs),
        },
        "top_features": top,
    }
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2, sort_keys=True),
                        encoding="utf-8")
    print(f"[attr] wrote {out_path}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
