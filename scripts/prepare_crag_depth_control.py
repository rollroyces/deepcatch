#!/usr/bin/env python3
"""The CRAG BH01 depth control the methylation section quotes.

What this is
------------
The methylation section of the manuscript rests on a control that holds
the library fixed and varies only the depth: on one genuinely
MspI-digested library -- CRAG BH01 (Zenodo 6914806), a healthy donor,
chr22 -- the share of CpGs whose methylation estimate is *graded* (the
boundary fraction is not a constant zero) rises with the number of
observations per CpG. ``docs/METHYLATION_PIPELINE.md`` §5.3 carries the
table, but no JSON artifact did.

That is not only a missing artifact. The window matrix the table was
read from was a *truncated* file: the author's run was cut short after
the first 44 kb of the window, so the figures in the table could
not be reproduced from any file in the repository or on the author's
NAS. The table is therefore read from the complete window matrix, which
``scripts/prepare_crag_window_matrix.sh`` regenerates from the public
CRAG BAM and which this repository commits under ``validation/crag/``.

The computation is the repository's own: the matrix is read with
``scripts/methylation_channel_diagnosis.py``'s ``read_matrix`` and
scored with its ``depth_ablation``, so the numbers here and the numbers
in the diagnosis cannot drift apart. The library-contrast row of §5.2
(the same table's companion) is computed from the same per-CpG
boundary fractions.

Usage
-----
    python3 scripts/prepare_crag_depth_control.py

    # or, to point it at a freshly regenerated window matrix:
    python3 scripts/prepare_crag_depth_control.py \
        --matrix /path/to/BH01.chr22_matrix.txt.gz
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent

DEFAULT_MATRIX = ROOT / "validation" / "crag" / "BH01.chr22_matrix.txt.gz"
DEFAULT_OUT = ROOT / "results" / "crag_bh01_depth_control.json"

# The 500 kb window of chr22 the control is measured on. It sits inside
# the region where the CRAG BAM is ~30x covered, so a CpG is observed
# repeatedly there -- which is the point of the control.
WINDOW_CHROM = "chr22"
WINDOW_START = 19000005
WINDOW_END = 19500005
WINDOW_N_CPGS = 8197

# A CpG needs repeated observations before its methylation state is
# identified. The same threshold the diagnosis script uses.
MIN_OBS = 2


def _load(name: str):
    """Import a sibling script by path (the repo has no scripts package)."""
    spec = importlib.util.spec_from_file_location(
        name, ROOT / "scripts" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


diag = _load("methylation_channel_diagnosis")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def library_control(per_cpg: dict, min_obs: int = MIN_OBS) -> dict:
    """The library-contrast row: how deep the library is and how much
    of it is resolved.

    A CpG is *graded* when its boundary fraction -- the share of its
    observations that sit at a fragment end -- is not a constant zero.
    The row answers: how many observations does a CpG get, how many
    CpGs get enough of them to be scored at all, and of those, how many
    are resolved rather than degenerate.
    """
    counts = np.array([len(v) for v in per_cpg.values()], dtype=float)
    scored = [v for v in per_cpg.values() if len(v) >= min_obs]
    fractions = np.array(
        [sum(1 for d in v if d == 0) / len(v) for v in scored],
        dtype=float)
    graded = fractions[fractions > 0.0]
    return {
        "observations_per_cpg": {
            "mean": round(float(counts.mean()), 4),
            "median": int(np.median(counts)),
            "max": int(counts.max()),
        },
        "n_cpgs": int(counts.size),
        "n_cpgs_with_at_least_2_observations": int(len(scored)),
        "of_those_boundary_fraction_exactly_zero": {
            "n": int((fractions == 0.0).sum()),
            "share": round(float((fractions == 0.0).mean()), 5),
        },
        "of_those_graded": {
            "n": int(graded.size),
            "share": round(float((fractions > 0.0).mean()), 5),
            "boundary_fraction_min": (round(float(graded.min()), 5)
                                      if graded.size else None),
            "boundary_fraction_max": (round(float(graded.max()), 5)
                                      if graded.size else None),
        },
        "note": ("graded means the CpG's boundary fraction is not a "
                 "constant zero, i.e. the estimate carries information "
                 "about whether that CpG was cut out of the library"),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=("The graded-share depth control of the deep CRAG "
                     "BH01 library."))
    parser.add_argument("--matrix", default=str(DEFAULT_MATRIX),
                        help="the BH01 chr22 window matrix "
                             "(*.chr22_matrix.txt.gz)")
    parser.add_argument("--out", default=str(DEFAULT_OUT))
    args = parser.parse_args(argv)

    matrix = Path(args.matrix)
    if not matrix.is_file():
        print(f"[CRAG] {matrix} is missing; the window matrix is committed "
              f"under validation/crag/ and is regenerated by "
              f"scripts/prepare_crag_window_matrix.sh")
        return 1

    info = diag.read_matrix(str(matrix))
    if info.get("truncated"):
        print(f"[CRAG] {matrix} is truncated; the table can only be read "
              f"from the complete window matrix", file=sys.stderr)
        return 1
    per_cpg = info.pop("_per_cpg")

    # The matrix has to be the window this artifact claims: a matrix
    # from another region would give a different table with the same
    # name, and nothing downstream would notice.
    positions = sorted(k[1] for k in per_cpg)
    if not positions:
        print(f"[CRAG] {matrix} carries no CpG", file=sys.stderr)
        return 1
    first, last = positions[0], positions[-1]
    if first < WINDOW_START or last >= WINDOW_END:
        print(f"[CRAG] {matrix} spans chr22:{first}-{last}, outside the "
              f"declared window chr22:{WINDOW_START}-{WINDOW_END}",
              file=sys.stderr)
        return 1
    if len(per_cpg) > WINDOW_N_CPGS:
        print(f"[CRAG] {matrix} covers {len(per_cpg)} CpGs, more than the "
              f"{WINDOW_N_CPGS} the window holds", file=sys.stderr)
        return 1

    depth_ablation = diag.depth_ablation(per_cpg)
    graded_share = {d: row["fraction_graded"]
                    for d, row in depth_ablation.items()}

    payload = {
        "sample": "BH01",
        "library": {
            "name": "CRAG BH01 (Zenodo 6914806), a healthy donor",
            "assay": "MspI-digested (deep, untrimmed) cfDNA library",
            "note": ("the deep CRAG samples are publication 6, i.e. the "
                     "DeepCatch training cohort, so this is a feasibility "
                     "control and not an independent validation"),
        },
        "window": {
            "chrom": WINDOW_CHROM,
            "start": WINDOW_START,
            "end": WINDOW_END,
            "n_cpgs_in_window": WINDOW_N_CPGS,
            "n_cpgs_covered": int(len(per_cpg)),
            "first_cpg": int(first),
            "last_cpg": int(last),
        },
        "matrix": {
            "path": os.path.relpath(matrix, ROOT),
            "sha256": sha256(matrix),
            "n_observations": int(info["n_observations"]),
            "n_cpgs": int(info["n_cpgs"]),
            "truncated": bool(info["truncated"]),
        },
        "graded_share_by_depth": graded_share,
        "depth_ablation": depth_ablation,
        "library_control": library_control(per_cpg),
        "method": ("read_matrix and depth_ablation from "
                   "scripts/methylation_channel_diagnosis.py; the matrix "
                   "is regenerated by scripts/prepare_crag_window_matrix.sh "
                   "from the public CRAG BAM with FinaleMe's "
                   "CpgMultiMetricsStatsV2"),
    }

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"[CRAG] wrote {out}")
    print(f"[CRAG] {info['n_cpgs']} CpGs, {info['n_observations']} "
          f"observations")
    for d in sorted(graded_share, key=int):
        print(f"[CRAG]   depth {d:>3s}: graded share {graded_share[d]:.5f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
