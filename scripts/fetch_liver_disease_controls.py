#!/usr/bin/env python3
"""Fetch the liver-disease control cohort the benchmark never had.

Why this script exists
----------------------
The cross-study benchmark's 264 controls are all `Healthy`. The
beachhead -- the longitudinal triage of LI-RADS LR-3 / LR-4
indeterminate liver nodules -- needs a different control: other patients
who also carry a liver lesion, or at least a liver disease, and who do
not have HCC. `docs/beachhead/DATA_AVAILABILITY_AUDIT.md` measured what
exists and found that the cohort is public, labelled, plasma, and
fetchable today:

    FinaleDB publication 6 is 225 plasma samples --
        90 liver cancer, 67 hepatitis B, 36 cirrhosis, 32 healthy

and the benchmark uses only 121 of them (89 liver cancer + 32 healthy).
**The 103 hepatitis-B and cirrhosis samples were left out**, and they
are the first liver-disease control set this project could ever have
used.

This script fetches them and extracts the benchmark's own five
channels, so that the question "does the tumour-naive fragmentomics
signal that separates HCC from healthy still separate HCC from
liver-disease patients?" can be answered with the same representation,
the same protocol and the same controls.

What it does NOT do
-------------------
It does not make the cohort nodule-bearing. These patients have no
imaging characterisation, so they are a *better* control set, not the
*required* one. The primary-control design for the beachhead -- other
patients with an indeterminate nodule -- still needs a new cohort.

Provenance
----------
Every sample is recorded with its FinaleDB seqrun id, its diagnosis, the
fragment file's size and a sha256, so the cohort can be rebuilt. The
script is idempotent: a sample whose features already exist is not
downloaded again.

Usage:
    export DEEPCATCH_NAS_ROOT=<the share's root>
    python3 scripts/fetch_liver_disease_controls.py
    python3 scripts/fetch_liver_disease_controls.py --dry-run
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
import urllib.request
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Dict, List, Optional, Sequence

_REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, _REPO_ROOT)
sys.path.insert(0, os.path.join(_REPO_ROOT, "scripts"))

from src.fragmentomics.finale_features import extract_sample  # noqa: E402

# The pieces of the existing external-cohort fetcher are reused rather
# than reimplemented: the API client, the S3 URL builder, the size
# probe and the label mapping. A second copy of those would be a second
# thing to keep in step.
#
# A TRAP worth knowing about, because it silently halves a cohort: the
# FinaleDB seqrun endpoint caps its page size at 50 REGARDLESS of the
# `page_size` parameter -- asking for 1000 returns 50. Code that
# advances the offset by the requested page size instead of by the
# number of rows returned therefore skips every other page. The
# repository's `fetch_seqruns` advances by `len(results)` and stops
# against the response's `total`, which is why it sees all 2,579
# records; a query that advanced by `page_size` sees 1,300 and finds
# only 56 hepatitis-B and cirrhosis samples instead of 103.
from fetch_external_cohort import (  # noqa: E402
    API,
    S3,
    fetch_seqruns,
    frag_size_mb,
    frag_url,
)

# Publication 6 is a TRAINING publication for the cross-study benchmark
# (publications 6 and 8), which is why `fetch_external_cohort.py`
# refuses to fetch it. This script fetches the part of it the benchmark
# does not use, as a control set.
PUBLICATION = 6

# The diagnoses that are controls for the liver question. "Hepatitis B"
# and "Cirrhosis" are the two publication-6 buckets the benchmark
# leaves out; "Healthy" is already in the benchmark and is excluded
# here so that the two sets cannot overlap.
CONTROL_DISEASES = ("Hepatitis B", "Cirrhosis")

# The diagnoses that are the cases. Publication 6's liver-cancer
# samples are already in the benchmark, so they are only listed here to
# be EXCLUDED, and the count is recorded in the manifest.
CASE_DISEASE = "Liver cancer"


def _sha256(path: str) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _benchmark_sample_names() -> set:
    """The sample names already in the benchmark, so nothing overlaps."""
    from _paths import LABELS_TSV

    names = set()
    path = Path(LABELS_TSV)
    if not path.is_file():
        return names
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if parts and parts[0] not in ("sample", ""):
                names.add(parts[0])
    return names


def select(rows: Sequence[dict], exclude: set) -> List[dict]:
    """The publication-6 control samples the benchmark does not use."""
    jobs = []
    seen = set()
    for row in rows:
        if (row.get("publication") or {}).get("id") != PUBLICATION:
            continue
        sample = row.get("sample") or {}
        if sample.get("tissue") != "blood plasma":
            continue
        disease = (sample.get("disease") or "").strip()
        if disease not in CONTROL_DISEASES:
            continue
        name = sample.get("name") or f"EE{row['id']}"
        if name in exclude or name in seen:
            continue
        seen.add(name)
        jobs.append({
            "seqrun_id": row["id"],
            "sample": name,
            "publication": PUBLICATION,
            "disease": disease,
            "label": 0,
            "tissue": sample.get("tissue"),
            "frag_num": (row.get("fragNum") or {}).get("hg38"),
        })
    jobs.sort(key=lambda j: j["seqrun_id"])
    return jobs


def fetch_one(job: dict, raw_dir: str, features_dir: str,
              max_mb: float, build: str) -> dict:
    """Download one sample and extract its five channels."""
    sid = job["seqrun_id"]
    sample = job["sample"]
    raw = os.path.join(raw_dir, f"{sample}.{build}.frag.tsv.bgz")
    t0 = time.time()
    try:
        size_mb = frag_size_mb(sid, build)
        if size_mb is None:
            return {**job, "status": "s3-unavailable"}
        if size_mb > max_mb:
            return {**job, "status": "too-large", "size_mb": round(size_mb, 1)}
        expected = os.path.join(features_dir, f"{sample}.fsd.json")
        if os.path.exists(expected):
            return {**job, "status": "ok", "size_mb": round(size_mb, 1),
                    "seconds": 0.0, "reused_existing_features": True}
        urllib.request.urlretrieve(frag_url(sid, build), raw)
        stats = extract_sample(raw, features_dir, sample)
        digest = _sha256(raw)
        # The fragment file is kept: the NAS share is where the rest of
        # the fragment cache lives, and the family features are derived
        # from it later without another download.
        return {**job, "status": "ok", "size_mb": round(size_mb, 1),
                "sha256": digest, "build": build,
                "seconds": round(time.time() - t0, 1), **stats}
    except Exception as exc:  # a network failure must not kill the run
        if os.path.exists(raw):
            os.remove(raw)
        return {**job, "status": "error",
                "error": f"{type(exc).__name__}: {exc}"}


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--nas-root", default=os.environ.get(
        "DEEPCATCH_NAS_ROOT"),
        help="the NAS share's root (or set DEEPCATCH_NAS_ROOT)")
    parser.add_argument("--out-dir", default=None,
                        help="where the manifest and features go "
                             "(default: the NAS share's deepcatch project)")
    parser.add_argument("--max-mb", type=float, default=600.0)
    parser.add_argument("--build", default="hg38")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--dry-run", action="store_true",
                        help="list the cohort and exit without fetching")
    args = parser.parse_args()

    if not args.nas_root:
        raise SystemExit("no NAS share: pass --nas-root or set "
                         "DEEPCATCH_NAS_ROOT")
    project = os.path.join(args.nas_root, "projects", "deepcatch")
    out_dir = args.out_dir or os.path.join(project, "liver_disease_controls")
    raw_dir = os.path.join(out_dir, "raw")
    features_dir = os.path.join(out_dir, "features")
    os.makedirs(raw_dir, exist_ok=True)
    os.makedirs(features_dir, exist_ok=True)

    print("[1/3] querying FinaleDB seqruns ...", flush=True)
    rows = fetch_seqruns()
    print(f"      {len(rows)} seqruns", flush=True)

    exclude = _benchmark_sample_names()
    print(f"      {len(exclude)} sample names are already in the benchmark",
          flush=True)

    jobs = select(rows, exclude)
    counts = Counter(j["disease"] for j in jobs)
    print(f"[2/3] publication {PUBLICATION} control samples not in the "
          f"benchmark: {len(jobs)} {dict(counts)}", flush=True)

    if args.dry_run:
        for job in jobs:
            size = frag_size_mb(job["seqrun_id"], args.build)
            print(f"      {job['sample']:14s} {job['disease']:14s} "
                  f"{size if size is not None else '?'} Mb")
        return 0

    print(f"[3/3] fetching and extracting into {features_dir} ...", flush=True)
    results = []
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(fetch_one, job, raw_dir, features_dir,
                               args.max_mb, args.build) for job in jobs]
        for n, future in enumerate(futures, 1):
            result = future.result()
            results.append(result)
            print(f"      [{n}/{len(jobs)}] {result['sample']:14s} "
                  f"{result['status']}", flush=True)

    ok = [r for r in results if r["status"] == "ok"]
    manifest = {
        "schema_version": "1.0",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "purpose": ("the liver-disease CONTROL cohort the cross-study "
                    "benchmark does not have: publication 6's hepatitis B "
                    "and cirrhosis plasma samples"),
        "not_a_benchmark_cohort": (
            "These samples are NOT nodule-bearing and carry no LI-RADS, "
            "AFP or 12-month outcome. They are a better control set for "
            "the liver question, not the beachhead's primary control set. "
            "See docs/beachhead/DATA_AVAILABILITY_AUDIT.md."),
        "publication": PUBLICATION,
        "build": args.build,
        "diagnoses": dict(counts),
        "n_selected": len(jobs),
        "n_ok": len(ok),
        "n_by_status": dict(Counter(r["status"] for r in results)),
        "excluded_from_the_benchmark": len(exclude),
        "source": f"{API} (FinaleDB seqrun records) and the FinaleDB S3 "
                  f"bucket at {S3}",
        "samples": results,
    }
    mpath = os.path.join(out_dir, "manifest.json")
    with open(mpath, "w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2)
    print(f"wrote {mpath}", flush=True)
    print(f"      {len(ok)}/{len(jobs)} ok", flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
