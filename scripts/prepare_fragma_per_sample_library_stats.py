#!/usr/bin/env python3
"""The per-sample library statistics the FRAGMA section of the manuscript quotes.

What this is
------------
The manuscript's FRAGMA paragraph rests on a handful of per-sample numbers:
T99's 3,239 matched CpGs against the controls' 2,417-3,396, the
observation-depth ranges (1.00-1.03 for the controls, 1.43-2.35 for the
cases), the mean methylation per sample, and the pooled mean predicted beta
by observation depth (0.9424 at one read, 0.9853 at two, 0.9926 at three or
more). `docs/FRAGMA_ABLATION.md` carries them, but no JSON artifact did, so
nothing held them to the cohort they are measured on: a regeneration could
have moved every one of them and the manuscript would have kept the old
numbers.

This script computes them from the cohort itself and writes them to
`results/fragma_per_sample_library_stats.json`, so the figures are
reproducible and quotable.

The computation is the repository's own: the cohort is loaded with
``src/fragma_ablation/real_cohort.py::load_cohort`` and the per-sample
summaries with that module's ``summarise_betas``, so the numbers here and
the numbers in the ablation cannot drift apart.

The cohort's inputs -- its labels, its cleavage profiles and its decoded
methylation -- are the same ones the FRAGMA ablation reads. They are a
local sibling directory by default (``../methylation_cohort``), which may
be a symlink to a NAS share.

Run from the repository root:

    python3 scripts/prepare_fragma_per_sample_library_stats.py
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.fragma_ablation import real_cohort  # noqa: E402

DEFAULT_COHORT_DIR = os.environ.get(
    "DEEPCATCH_METHYLATION_DIR", str(ROOT.parent / "methylation_cohort"))
DEFAULT_PROFILES_DIR = os.path.join(DEFAULT_COHORT_DIR, "fragma", "profiles")
DEFAULT_OUT = ROOT / "results" / "fragma_per_sample_library_stats.json"


def _read_counts(observations: np.ndarray, betas: np.ndarray) -> dict:
    """The pooled mean predicted beta by observation depth."""
    out = {}
    for label, mask in (("1", observations == 1),
                         ("2", observations == 2),
                         ("3_or_more", observations >= 3)):
        if not mask.any():
            out[label] = None
            continue
        out[label] = float(betas[mask].mean())
    return out


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=("The per-sample library statistics of the 31-sample "
                     "FinaleMe cohort."))
    parser.add_argument("--cohort-dir", default=DEFAULT_COHORT_DIR,
                        help="the cohort directory (cohort_labels.tsv, final_work/)")
    parser.add_argument("--profiles-dir", default=DEFAULT_PROFILES_DIR,
                        help="the directory of *.chr22.npz cleavage profiles")
    parser.add_argument("--profile-suffix", default=".chr22.npz")
    parser.add_argument("--out", default=str(DEFAULT_OUT))
    args = parser.parse_args(argv)

    cohort_dir = args.cohort_dir
    if not os.path.isdir(cohort_dir):
        print(f"[FRAGMA] {cohort_dir} is missing; the cohort cache is a "
              f"local sibling directory (a symlink to the NAS share by "
              f"default)")
        return 1
    if not os.path.isdir(args.profiles_dir):
        print(f"[FRAGMA] {args.profiles_dir} is missing; the cleavage "
              f"profiles live beside the cohort")
        return 1

    samples = real_cohort.load_cohort(
        cohort_dir, args.profiles_dir, profile_suffix=args.profile_suffix)
    if not samples:
        print("[FRAGMA] no sample carried both a cleavage profile and a "
              "decoded methylation")
        return 1

    per_sample = {}
    for s in samples:
        stats = real_cohort.summarise_betas(s.beta)
        per_sample[s.name] = {
            "sample": s.name,
            "label": int(s.label),
            "disease": s.disease,
            "n_matched_cpgs": int(s.beta.size),
            "mean_obs_per_cpg": float(s.n_observations.mean()),
            "max_obs_per_cpg": int(s.n_observations.max()),
            "mean_methylation": float(stats[0]),
            "median_methylation": float(stats[1]),
            "std_methylation": float(stats[2]),
            "fraction_above_half": float(stats[3]),
            "fraction_at_one": float(stats[4]),
        }

    def _arm(label: int) -> list:
        return [row for row in per_sample.values() if row["label"] == label]

    controls, cases = _arm(0), _arm(1)
    # T99 is the exception the manuscript is about: its library sits in the
    # control band, so the cases' range is reported with and without it.
    cases_without_t99 = [row for row in cases if row["sample"] != "T99"]

    def _range(rows: list, key: str) -> dict:
        vals = [row[key] for row in rows]
        return {"min": min(vals), "max": max(vals)}

    obs = np.concatenate([s.n_observations for s in samples])
    betas = np.concatenate([s.beta for s in samples])
    matched = real_cohort.depth_match_samples(samples)
    m_obs = np.concatenate([s.n_observations for s in matched])
    m_betas = np.concatenate([s.beta for s in matched])

    payload = {
        "cohort": {
            "name": "finaleme 31-sample bisulfite cohort (hg19, chr22)",
            "n_samples": len(samples),
            "n_controls": len(controls),
            "n_cases": len(cases),
            "source": ("the cohort cache: labels, cleavage profiles and "
                       "decoded methylation, read by "
                       "src/fragma_ablation/real_cohort.py::load_cohort"),
            "note": ("the matched-CpG count is the number of CpGs where the "
                     "cleavage profile and the decoded methylation overlap; "
                     "the observation depth is the mean reads per matched "
                     "CpG"),
        },
        "per_sample": per_sample,
        "arms": {
            "controls": {
                "n_matched_cpgs": _range(controls, "n_matched_cpgs"),
                "mean_obs_per_cpg": _range(controls, "mean_obs_per_cpg"),
                "mean_methylation": _range(controls, "mean_methylation"),
            },
            "cases": {
                "n_matched_cpgs": _range(cases, "n_matched_cpgs"),
                "mean_obs_per_cpg": _range(cases, "mean_obs_per_cpg"),
                "mean_methylation": _range(cases, "mean_methylation"),
            },
            "cases_excluding_T99": {
                "n_matched_cpgs": _range(cases_without_t99, "n_matched_cpgs"),
                "mean_obs_per_cpg": _range(cases_without_t99, "mean_obs_per_cpg"),
                "mean_methylation": _range(cases_without_t99, "mean_methylation"),
            },
        },
        "mean_predicted_beta_by_observation_depth": {
            "as_run": _read_counts(obs, betas),
            "depth_matched": _read_counts(m_obs, m_betas),
            "note": ("pooled over the cohort: the decoder emits a hard 0/1 "
                     "state per locus, so the call at a locus depends on how "
                     "many reads back it"),
        },
    }

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"[FRAGMA] wrote {out}")
    print(f"[FRAGMA] {len(samples)} samples "
          f"({len(controls)} controls, {len(cases)} cases)")
    for arm in ("controls", "cases"):
        a = payload["arms"][arm]
        print(f"[FRAGMA] {arm:9s} matched CpGs "
              f"{a['n_matched_cpgs']['min']}-{a['n_matched_cpgs']['max']}, "
              f"obs/CpG {a['mean_obs_per_cpg']['min']:.2f}-"
              f"{a['mean_obs_per_cpg']['max']:.2f}")
    t99 = per_sample.get("T99")
    if t99:
        print(f"[FRAGMA] T99: {t99['n_matched_cpgs']} matched CpGs, "
              f"obs/CpG {t99['mean_obs_per_cpg']:.2f}, "
              f"mean methylation {t99['mean_methylation']:.4f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
