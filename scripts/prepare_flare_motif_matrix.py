#!/usr/bin/env python3
"""Summarise the FLARE / GSE317007 public 5'-end motif matrix.

What this is
------------
The manuscript cross-validates the fragmentomics channel against the
FLARE cohort (GSE317007). The deposit ships exactly one processed file --
a 12-sample x 256-motif normalised 5'-end matrix -- and nothing else: no
per-sample somatic calls, no VCF, no MAF. That matrix is public, so the
numbers the manuscript quotes from it can be recomputed here and pinned to
an artifact, which is what this script writes.

The matrix lives in the repository (it is 12 KB) so the summary can be
rebuilt without a network call. It is the deposited file, byte for byte:
the GEO series supplementary file
``GSE317007_normalized_motifs_matrix.txt.gz``. Its SHA-256 is recorded in
the summary, so a reader can check that the input is the deposited one.

The ratios
----------
The manuscript quotes a "CG ratio" and an "AT ratio". They are the
repository's own AT-pure and CG-pure motif frequency ratios: the summed
motif mass over the 4-mers built only from {A, T} and over the 4-mers
built only from {C, G}, as ``scripts/run_jiang_pipeline.py`` computes
them. This script calls that function rather than restating its rule, so
the artifact and the module cannot drift apart.

Run from the repository root:

    python3 scripts/prepare_flare_motif_matrix.py
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent

DEFAULT_INPUT = (ROOT / "validation" / "flare" /
                 "gse317007_normalized_motifs_matrix.txt.gz")
DEFAULT_OUT = ROOT / "results" / "flare_motif_matrix_summary.json"
_RATIO_MODULE = ROOT / "scripts" / "run_jiang_pipeline.py"

SOURCE_URL = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE317nnn/"
              "GSE317007/suppl/GSE317007_normalized_motifs_matrix.txt.gz")
SOURCE_ACCESSION = "GSE317007"


def _ratio_function():
    """The repository's own AT/CG ratio function, loaded by path."""
    spec = importlib.util.spec_from_file_location("run_jiang_pipeline",
                                                  _RATIO_MODULE)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.compute_combined_at_cg_ratio


def _read_matrix(path: Path) -> tuple[list[str], dict[str, list[float]]]:
    """(sample ids, {motif: [value per sample]}) from the deposited file."""
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        header = handle.readline().rstrip("\n").split("\t")[1:]
        motifs: dict[str, list[float]] = {}
        for line in handle:
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            motifs[parts[0]] = [float(x) for x in parts[1:]]
    return header, motifs


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Summarise the FLARE GSE317007 5'-end motif matrix.")
    parser.add_argument("--input", default=str(DEFAULT_INPUT),
                        help="the deposited matrix (gzip or plain text)")
    parser.add_argument("--out", default=str(DEFAULT_OUT),
                        help="where to write the summary JSON")
    args = parser.parse_args(argv)

    source = Path(args.input)
    if not source.exists():
        print(f"[FLARE] {source} is missing; fetch it from\n"
              f"        {SOURCE_URL}")
        return 1

    samples, motifs = _read_matrix(source)
    names = sorted(motifs)
    n = len(samples)
    X = np.array([motifs[m] for m in names]).T

    at_ratio, cg_ratio, cpg_ratio = _ratio_function()(X, names)
    totals = X.sum(axis=1)

    ranked = sorted(names, key=lambda m: -sum(motifs[m]))
    payload = {
        "source": {
            "accession": SOURCE_ACCESSION,
            "file": source.name,
            "url": SOURCE_URL,
            "sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
            "description": ("the deposited 12 x 256 normalised 5'-end motif "
                            "matrix; the FLARE deposit ships no other "
                            "processed file and no per-sample somatic calls"),
            "ratio_definition": ("scripts/run_jiang_pipeline.py::"
                                 "compute_combined_at_cg_ratio -- the summed "
                                 "motif mass over the AT-pure 4-mers and "
                                 "over the CG-pure 4-mers"),
        },
        "cohort": {
            "n_samples": n,
            "sample_ids": samples,
            "n_motifs": len(names),
            "per_sample_total": totals.tolist(),
            "platform": "ONT (Oxford Nanopore), per the GSE317007 record",
            "note": ("all 12 samples are HNSCC (6 patients x baseline + "
                     "on-treatment); the deposit carries no healthy controls"),
        },
        "ratios": {
            "at_ratio_mean": float(at_ratio.mean()),
            "cg_ratio_mean": float(cg_ratio.mean()),
            "cpg_ratio_mean": float(cpg_ratio.mean()),
            "at_ratio_per_sample": at_ratio.tolist(),
            "cg_ratio_per_sample": cg_ratio.tolist(),
            "n_at_pure_motifs": int(sum(1 for m in names
                                        if set(m) <= {"A", "T"})),
            "n_cg_pure_motifs": int(sum(1 for m in names
                                        if set(m) <= {"C", "G"})),
        },
        "ranked_motifs": [
            {"motif": m, "mass": sum(motifs[m]) / n} for m in ranked[:10]
        ],
        "most_abundant_motif": ranked[0],
    }

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"[FLARE] wrote {out}")
    print(f"[FLARE] {n} samples x {len(names)} motifs")
    print(f"[FLARE] at_ratio mean {at_ratio.mean():.6f}  "
          f"cg_ratio mean {cg_ratio.mean():.6f}  "
          f"cpg_ratio mean {cpg_ratio.mean():.6f}")
    print(f"[FLARE] most abundant motif: {ranked[0]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
