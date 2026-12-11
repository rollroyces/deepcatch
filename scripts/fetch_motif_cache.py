#!/usr/bin/env python3
"""Complete the 4-mer end-motif cache, and record where every vector came from.

Why this script exists
----------------------
The repository's second tumour-naive benchmark -- the GC-corrected
5-channel profile plus a 256-dim 4-mer end-motif block -- reads 0.9761
against the headline's 0.9684, and four controls say that lift is **not**
a motif signal: permuting the motif vectors among the samples that have
one keeps the number (0.9760), random content in the same zero-filled
positions does not (0.9664), and 256 dense noise columns do not (0.9651).
The mechanism is unidentified, and the cause is a partial cache: only 98
of the 627 samples carry a motif vector today.

This script completes that cache, and while it does it it measures the
thing the controls could not see: **where the existing 98 vectors came
from**. Every one of them has ``n_motifs`` of about 4,000,000 -- two
million fragments, each contributing two 5' ends -- which is exactly the
``--max-frags 2000000`` cap of the sibling pipeline's
``extract_motifs_frag.py``. The FinaleDB fragment records are **sorted by
position**, so a two-million-fragment cap keeps the *first* two million
rows: chromosome 1 and a little of chromosome 2. The committed motif
vectors are therefore a chr1-local 4-mer profile, not a genome-wide one.

That is a second confound on top of the partial cache, and it is the
reason a plain "fetch the other 529" would not settle the question: it
would leave 98 chr1-truncated vectors beside 529 genome-wide ones and
call the result a cache.

What this script does
----------------------
For every sample of the cross-study cohort it downloads the public
FinaleDB fragment file once and, in the same pass, computes **two**
motif vectors:

``prefix``
    The first two million fragments that pass the length filter -- the
    legacy sample, reproduced exactly. It is the vector the committed
    cache holds, so this script can *prove* it reproduces the repository's
    own implementation: the 98 existing vectors are compared with the
    ones computed here, and the comparison is in the artifact.

``genome``
    Every sixteenth fragment record, so the sample spans the genome
    instead of its first chromosome, at a comparable number of ends.

Both are written as ``<sample>.motifs.npy`` (the loader's contract) plus
a ``<sample>.motifs.json`` carrying the provenance: the SRA run id, the
source URL, the sha256 of the downloaded bytes, the number of records
read, and the number of fragments and ends that went into each vector.
The fragment file itself is kept next to them, so an extraction can be
re-run without downloading it again.

Everything lands on the NAS share, not on the local disk: the fragment
files, the motif cache and the manifest. The local disk keeps nothing
but the repository.

Three things about the extraction were measured rather than assumed,
because each of them is a way to produce a cache that looks complete and
is not:

* the fragment records are position-sorted, so a two-million-record cap
  is a chromosome-1 sample, not a genome sample;
* a resumed run must not reuse a half-downloaded file, so a cached file
  is only used when its size matches the server's Content-Length;
* the reference has to be read once, not once per sample. The genome is
  3.27 GB on the network share, and reading a chromosome per sample cost
  more than the download did (330 seconds for one extraction), so the
  parent loads the whole genome into memory and the workers inherit it.

Usage:
    export DEEPCATCH_NAS_ROOT=<the share's root>   # a mount path is not
                                                    # written into the
                                                    # repository
    python3 scripts/fetch_motif_cache.py --limit 4          # a pilot
    python3 scripts/fetch_motif_cache.py                     # the whole cohort
    python3 scripts/fetch_motif_cache.py --validate-only     # compare, fetch nothing
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import sys
import time
import urllib.request
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

_HERE = Path(__file__).resolve().parent
_REPO = _HERE.parent
if str(_REPO) not in sys.path:
    sys.path.insert(0, str(_REPO))
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

from _paths import NAS_ROOT  # noqa: E402

#: FinaleDB's public S3 bucket: per-sample fragment records.
S3 = "https://s3.us-east-2.amazonaws.com/finaledb.epifluidlab.cchmc.org"
#: FinaleDB's public API: the sample -> SRA run id map.
API = "http://finaledb.research.cchmc.org/api/v1/seqrun"

#: The fragment-length window the sibling pipeline's extractor uses.
MIN_FRAG_LEN = 100
MAX_FRAG_LEN = 220
#: The legacy cap: two million fragments, which on position-sorted records
#: is the first two million rows.
PREFIX_FRAGS = 2_000_000
#: The genome-wide systematic sample: every sixteenth record.
GENOME_STEP = 16

_COMP = str.maketrans("ACGT", "TGCA")
_BASE_CODE = {"A": 0, "C": 1, "G": 2, "T": 3}


def _revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def _kmer_index(kmer: str) -> int:
    """The 4-mer's index, in the sibling pipeline's order (AAAA = 0)."""
    code = 0
    for i, base in enumerate(kmer):
        value = _BASE_CODE.get(base, -1)
        if value < 0:
            return -1
        code |= value << (2 * (3 - i))
    return code


def frag_url(seqrun_id: int) -> str:
    return f"{S3}/entries/EE{seqrun_id}/hg38/EE{seqrun_id}.hg38.frag.tsv.bgz"


def build_seqrun_map(publications: Optional[Sequence[str]] = None,
                     cache_path: Optional[Path] = None) -> Dict[str, int]:
    """The sample name -> SRA run id map, from FinaleDB's public API.

    Cached on the NAS: the API is public but paginated and slow, and the
    map must not change between the fetch and the re-measurement.
    """
    if cache_path is not None and cache_path.is_file():
        payload = json.loads(cache_path.read_text(encoding="utf-8"))
        return {k: int(v) for k, v in payload["seqruns"].items()}
    wanted = {str(p) for p in publications} if publications else None
    mapping: Dict[str, int] = {}
    offset = 0
    while True:
        with urllib.request.urlopen(f"{API}?page_size=50&offset={offset}",
                                    timeout=60) as handle:
            page = json.load(handle)
        results = page.get("results", [])
        total = page.get("total", 0)
        for row in results:
            name = (row.get("sample") or {}).get("name")
            run = row.get("seqrun_id") or row.get("id")
            publication = row.get("publication")
            publication_id = (publication.get("id")
                              if isinstance(publication, dict) else publication)
            if not name or not run:
                continue
            if wanted is not None and str(publication_id) not in wanted:
                continue
            mapping[str(name)] = int(run)
        offset += 50
        if not results or offset >= total:
            break
    if cache_path is not None:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(json.dumps(
            {"source": API, "publications": sorted(wanted) if wanted else None,
             "seqruns": mapping}, indent=2, sort_keys=True), encoding="utf-8")
    return mapping


class _Genome:
    """The hg38 reference, read through its own index and the page cache.

    The reference is 3.27 GB and it lives on the network share. Reading a
    chromosome per sample with pysam cost more than the download did --
    one extraction took 330 seconds -- so the file is mapped instead and
    the sequence of the chromosome being walked is held as one bytes
    object. The mapped pages are shared by every worker through the
    page cache, so the genome is read from the share once.

    The genome is NOT copied into this process's heap: a heap copy of
    3.27 GB that is then forked into eight workers is 26 GB of virtual
    memory, and the kernel kills the children.
    """

    def __init__(self, path: str):
        import mmap

        self._handle = open(path, "rb")
        self._map = mmap.mmap(self._handle.fileno(), 0,
                              access=mmap.ACCESS_READ)
        self._index: Dict[str, Tuple[int, int, int, int]] = {}
        with open(path + ".fai", encoding="utf-8") as fai:
            for line in fai:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 5:
                    continue
                self._index[parts[0]] = (int(parts[1]), int(parts[2]),
                                         int(parts[3]), int(parts[4]))
        self._chrom: Optional[str] = None
        self._seq = b""

    @property
    def chroms(self) -> set:
        return set(self._index)

    def _chrom_sequence(self, chrom: str) -> bytes:
        length, offset, linebases, linewidth = self._index[chrom]
        begin = offset
        end = offset + length + (length // linebases + 1) * (linewidth - linebases)
        raw = self._map[begin:end]
        if linewidth != linebases:
            raw = raw.replace(b"\r", b"").replace(b"\n", b"")
        return raw[:length]

    def chromosome_bytes(self, chrom: str) -> bytes:
        """The chromosome's bases, without the line breaks.

        The counting loop wants the bases as bytes: it reads six of them
        per fragment end, and decoding them to a string for every one of
        the hundred million ends in a sample is the single most expensive
        thing the extractor does.
        """
        return self._chrom_sequence(chrom)

    def sequence(self, chrom: str, start: int, end: int) -> str:
        if chrom != self._chrom:
            self._seq = self._chrom_sequence(chrom)
            self._chrom = chrom
        length = self._index[chrom][0]
        if start < 0 or end > length or end <= start:
            return ""
        return self._seq[start:end].decode("ascii", "ignore")

    def close(self) -> None:
        self._seq = b""
        self._map.close()
        self._handle.close()


#: The reference, loaded once in the parent and inherited by the workers.
_GENOME: Optional[_Genome] = None


class _Counts:
    """The two motif samples, counted while the bytes arrive.

    A fragment file is about 210 MB compressed and 900 MB of records. It
    used to be downloaded to the share, read back for the counting, and
    read back again for the checksum -- three passes over the network
    share per sample, and the share is the slowest link here. So the
    counting is done on the way past: the same bytes are written to the
    file and counted, and a resumed run counts the file it already has.
    """

    def __init__(self, genome: _Genome, prefix_frags: int, genome_step: int):
        self._genome = genome
        self._prefix_frags = prefix_frags
        self._genome_step = genome_step
        self.prefix = np.zeros(256, dtype=np.int64)
        self.genome = np.zeros(256, dtype=np.int64)
        self.n_records = 0
        self.n_frags_prefix = 0
        self.n_frags_genome = 0
        self.n_ends_prefix = 0
        self.n_ends_genome = 0
        self._prefix_done = False
        self._tail = b""

    def feed(self, chunk: bytes) -> None:
        """Consume a block of decompressed bytes."""
        data = self._tail + chunk
        cut = data.rfind(b"\n")
        if cut < 0:
            self._tail = data
            return
        block = data[: cut + 1]
        self._tail = data[cut + 1:]
        buf = np.frombuffer(block, dtype=np.uint8)
        ends = np.flatnonzero(buf == 10)
        n_lines = int(ends.size)
        if not n_lines:
            return
        starts = np.empty(n_lines, dtype=np.int64)
        starts[0] = 0
        starts[1:] = ends[:-1] + 1
        indexes = np.arange(self.n_records, self.n_records + n_lines)
        wanted = indexes % self._genome_step == 0
        if not self._prefix_done:
            wanted[:] = True
        for position in np.flatnonzero(wanted):
            line = block[starts[position]: ends[position]]
            parts = line.split(b"\t")
            if len(parts) < 3:
                continue
            try:
                chrom = parts[0].decode("ascii")
                start = int(parts[1])
                end = int(parts[2])
            except (ValueError, UnicodeDecodeError):
                continue
            if chrom not in self._genome.chroms:
                continue
            if not (MIN_FRAG_LEN <= end - start <= MAX_FRAG_LEN):
                continue
            try:
                m1 = self._genome.sequence(chrom, start, start + 4).upper()
                m2 = _revcomp(
                    self._genome.sequence(chrom, end - 4, end).upper())
            except Exception:
                continue
            if not self._prefix_done:
                self.n_frags_prefix += 1
                for motif in (m1, m2):
                    if len(motif) != 4 or "N" in motif:
                        continue
                    index = _kmer_index(motif)
                    if index >= 0:
                        self.prefix[index] += 1
                        self.n_ends_prefix += 1
                if self.n_frags_prefix >= self._prefix_frags:
                    self._prefix_done = True
            if indexes[position] % self._genome_step == 0:
                self.n_frags_genome += 1
                for motif in (m1, m2):
                    if len(motif) != 4 or "N" in motif:
                        continue
                    index = _kmer_index(motif)
                    if index >= 0:
                        self.genome[index] += 1
                        self.n_ends_genome += 1
        self.n_records += n_lines

    def result(self) -> Dict[str, object]:
        return {
            "prefix": {"counts": self.prefix,
                       "n_records_read": self.n_records,
                       "n_fragments": self.n_frags_prefix,
                       "n_ends": self.n_ends_prefix},
            "genome": {"counts": self.genome,
                       "n_records_read": self.n_records,
                       "n_fragments": self.n_frags_genome,
                       "n_ends": self.n_ends_genome},
        }


def _counts_from_file(path: Path, genome: _Genome, prefix_frags: int,
                      genome_step: int) -> Dict[str, object]:
    """Count a fragment file that is already on the share."""
    counters = _Counts(genome, prefix_frags, genome_step)
    with gzip.open(path, "rb") as handle:
        while True:
            chunk = handle.read(1 << 22)
            if not chunk:
                break
            counters.feed(chunk)
    return counters.result()


def _download_and_count(url: str, destination: Path, genome: _Genome,
                        prefix_frags: int, genome_step: int
                        ) -> Tuple[Dict[str, object], int, str]:
    """Stream a file to the share and count its motifs on the way past."""
    counters = _Counts(genome, prefix_frags, genome_step)
    digest = hashlib.sha256()
    total = 0
    destination.parent.mkdir(parents=True, exist_ok=True)
    with urllib.request.urlopen(url, timeout=120) as response, \
            gzip.GzipFile(fileobj=response) as stream, \
            open(destination, "wb") as handle:
        while True:
            chunk = stream.read(1 << 22)
            if not chunk:
                break
            handle.write(chunk)
            digest.update(chunk)
            total += len(chunk)
            counters.feed(chunk)
    return counters.result(), total, digest.hexdigest()


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        while True:
            chunk = handle.read(1 << 20)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest()


def _remote_size(url: str) -> Optional[int]:
    """The size of the remote object, or None if the server will not say."""
    request = urllib.request.Request(url, method="HEAD")
    try:
        with urllib.request.urlopen(request, timeout=60) as response:
            length = response.headers.get("Content-Length")
        return int(length) if length is not None else None
    except Exception:
        return None


def _write_vector(directory: Path, sample: str, vector: np.ndarray,
                  provenance: Dict[str, object]) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    np.save(directory / f"{sample}.motifs.npy", vector.astype(np.float32))
    freqs = {}
    for index in range(256):
        code = "".join("ACGT"[(index >> (2 * (3 - i))) & 3] for i in range(4))
        freqs[code] = float(vector[index])
    payload = dict(provenance)
    payload["sample"] = sample
    payload["n_motifs"] = int(provenance.get("n_ends", 0))
    payload["freqs"] = freqs
    (directory / f"{sample}.motifs.json").write_text(
        json.dumps(payload, indent=1, sort_keys=True), encoding="utf-8")


def _reference(path: str) -> _Genome:
    """One mapped reference per worker process.

    The mapping is not thread-safe and not fork-safe, so each worker
    opens its own; the pages themselves are shared by the page cache.
    """
    global _GENOME
    if _GENOME is None:
        _GENOME = _Genome(path)
    return _GENOME


def process_sample(sample: str, seqrun_id: int, args) -> Dict[str, object]:
    """One sample: download, count both samples, write them out."""
    started = time.time()
    url = frag_url(seqrun_id)
    frag_path = args.frag_dir / f"EE{seqrun_id}.hg38.frag.tsv.bgz"
    record: Dict[str, object] = {
        "sample": sample,
        "seqrun_id": seqrun_id,
        "url": url,
        "status": "ok",
    }
    try:
        # A cached file is only reused when it is COMPLETE: an
        # interrupted download leaves a short file behind, and taking it
        # at face value would silently count a fraction of the
        # fragments. The remote size is the check.
        expected = _remote_size(url)
        local = frag_path.stat().st_size if frag_path.is_file() else -1
        genome = _reference(args.ref_path)
        if (not args.force and local > 0
                and (expected is None or local == expected)):
            record["downloaded"] = False
            record["bytes"] = local
            extracted = _counts_from_file(frag_path, genome,
                                          args.prefix_frags, args.genome_step)
        else:
            extracted, size, digest = _download_and_count(
                url, frag_path, genome, args.prefix_frags, args.genome_step)
            record["downloaded"] = True
            record["bytes"] = size
            record["sha256"] = digest
            if expected is not None and size != expected:
                record["warning"] = (f"downloaded {size} bytes, the server "
                                     f"advertises {expected}")
        for kind, target in (("prefix", args.prefix_dir),
                             ("genome", args.genome_dir)):
            block = extracted[kind]  # type: ignore[index]
            total = max(int(block["n_ends"]), 1)
            vector = np.asarray(block["counts"], dtype=np.float64) / total
            _write_vector(target, sample, vector, {
                "source": url,
                "seqrun_id": seqrun_id,
                "sampling": ("legacy prefix: the first "
                             f"{args.prefix_frags} fragments" if kind == "prefix"
                             else f"every {args.genome_step}th record"),
                "n_records_read": int(block["n_records_read"]),
                "n_fragments": int(block["n_fragments"]),
                "n_ends": int(block["n_ends"]),
                "frag_sha256": record.get("sha256"),
            })
        record["n_fragments_prefix"] = extracted["prefix"]["n_fragments"]  # type: ignore[index]
        record["n_ends_prefix"] = extracted["prefix"]["n_ends"]  # type: ignore[index]
        record["n_fragments_genome"] = extracted["genome"]["n_fragments"]  # type: ignore[index]
        record["n_ends_genome"] = extracted["genome"]["n_ends"]  # type: ignore[index]
    except Exception as error:  # pragma: no cover - a fetch can fail
        record["status"] = "error"
        record["error"] = f"{type(error).__name__}: {error}"
    record["seconds"] = round(time.time() - started, 1)
    return record


def validate_against_existing(existing_dir: Path, prefix_dir: Path,
                               samples: Sequence[str]) -> Dict[str, object]:
    """Does the prefix sample reproduce the repository's own vectors?

    The 98 committed motif vectors were produced by the sibling
    pipeline's extractor with a two-million-fragment cap. This script
    computes the same thing from the same bytes, so the two must agree.
    A disagreement would mean the extraction here is not the extraction
    the committed cache was built with, and the comparison is the check.
    """
    compared = 0
    identical = 0
    worst = 0.0
    worst_sample = None
    details = []
    for sample in samples:
        old = existing_dir / f"{sample}.motifs.npy"
        new = prefix_dir / f"{sample}.motifs.npy"
        if not old.is_file() or not new.is_file():
            continue
        a = np.load(old).astype(np.float64)
        b = np.load(new).astype(np.float64)
        diff = float(np.max(np.abs(a - b)))
        compared += 1
        if diff == 0.0:
            identical += 1
        if diff > worst:
            worst, worst_sample = diff, sample
        details.append({"sample": sample, "max_abs_difference": diff})
    return {
        "compared": compared,
        "bitwise_identical": identical,
        "worst_max_abs_difference": worst,
        "worst_sample": worst_sample,
        "per_sample": details,
    }


def _backfill_sha256(cache_dir: Path, frag_dir: Path) -> int:
    """Hash the fragment files the manifest has no sha256 for.

    The first runs of the fetch recorded the checksum only for the files
    they downloaded, so the files that were already on the share when a
    later run started carry none. Every cached byte should be verifiable,
    so the missing checksums are computed here and written back into the
    manifest.
    """
    # The manifest holds only the last run's records; the per-sample
    # provenance files are the complete record, so the checksums go
    # there.
    provenance_dir = cache_dir / "genome"
    files = sorted(provenance_dir.glob("*.motifs.json"))
    missing = []
    for path in files:
        payload = json.loads(path.read_text(encoding="utf-8"))
        if not payload.get("frag_sha256"):
            missing.append((path, payload))
    print(f"[motif] {len(missing)} of {len(files)} cached vectors have no "
          f"sha256 of their fragment file; hashing them", file=sys.stderr)
    for index, (path, payload) in enumerate(missing):
        seqrun = payload.get("seqrun_id")
        frag = frag_dir / f"EE{seqrun}.hg38.frag.tsv.bgz"
        if not frag.is_file():
            payload["frag_sha256_missing_file"] = True
        else:
            payload["frag_sha256"] = _sha256_file(frag)
            payload["frag_bytes"] = frag.stat().st_size
        path.write_text(json.dumps(payload, indent=1, sort_keys=True),
                        encoding="utf-8")
        if (index + 1) % 50 == 0:
            print(f"[motif] hashed {index + 1}/{len(missing)}", file=sys.stderr,
                  flush=True)
    print(f"[motif] the per-sample provenance in {provenance_dir} is complete",
          file=sys.stderr)
    return 0


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--publications", nargs="+", default=["6", "8"],
                         help="the FinaleDB publications of the cohort")
    parser.add_argument("--nas-root", default=(str(NAS_ROOT)
                                              if NAS_ROOT else None),
                         help="the NAS share that holds the inputs and the "
                              "cache")
    parser.add_argument("--out-dir", default=None,
                         help="the motif cache directory (default: "
                              "<nas>/projects/deepcatch/motif_cache)")
    parser.add_argument("--frag-dir", default=None,
                         help="the fragment cache directory (default: "
                              "<nas>/projects/deepcatch/frag_cache)")
    parser.add_argument("--ref", default=None,
                         help="the hg38 FASTA (default: <nas>/projects/"
                              "deepcatch/inputs/hg38/hg38.fa)")
    parser.add_argument("--existing-motifs", default=None,
                         help="the sibling pipeline's motif cache, for the "
                              "reproduction check")
    parser.add_argument("--features-dir", default=None,
                         help="the DELFI feature cache; samples with no "
                              "5-channel vector are not part of the "
                              "benchmark cohort and are not fetched")
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--limit", type=int, default=0,
                         help="stop after N samples (0 = all)")
    parser.add_argument("--samples", nargs="+", default=None,
                         help="process only these sample ids (a pilot)")
    parser.add_argument("--prefix-frags", type=int, default=PREFIX_FRAGS)
    parser.add_argument("--genome-step", type=int, default=GENOME_STEP)
    parser.add_argument("--force", action="store_true",
                         help="re-download and re-extract samples already "
                              "in the cache")
    parser.add_argument("--backfill-sha256", action="store_true",
                         help="hash the fragment files that were fetched "
                              "before the manifest recorded their sha256, "
                              "so every cached byte is verifiable")
    parser.add_argument("--validate-only", action="store_true",
                         help="compare the prefix sample with the existing "
                              "cache and fetch nothing")
    parser.add_argument("--manifest", default=None,
                         help="the manifest to write (default: "
                              "<out-dir>/fetch_manifest.json)")
    args = parser.parse_args(argv)

    nas = Path(args.nas_root) if args.nas_root else None
    if nas is None and not (args.out_dir and args.frag_dir and args.ref):
        raise SystemExit(
            "no NAS share: pass --out-dir, --frag-dir and --ref, or set "
            "DEEPCATCH_NAS_ROOT to the share's root")
    out_dir = Path(args.out_dir) if args.out_dir else \
        nas / "projects" / "deepcatch" / "motif_cache"
    frag_dir = Path(args.frag_dir) if args.frag_dir else \
        nas / "projects" / "deepcatch" / "frag_cache"
    ref_path = Path(args.ref) if args.ref else \
        nas / "projects" / "deepcatch" / "inputs" / "hg38" / "hg38.fa"
    prefix_dir = out_dir / "prefix"
    genome_dir = out_dir / "genome"
    manifest_path = Path(args.manifest) if args.manifest else \
        out_dir / "fetch_manifest.json"
    args.out_dir, args.frag_dir = out_dir, frag_dir
    args.prefix_dir, args.genome_dir = prefix_dir, genome_dir
    args.prefix_frags, args.genome_step = args.prefix_frags, args.genome_step
    args.ref_path = str(ref_path)

    if not ref_path.is_file():
        raise SystemExit(f"the reference is not there: {ref_path}")

    # The cohort and its run ids.
    from _paths import FEATURES_DIR, LABELS_TSV
    from cross_study_finallydb import (apply_cell_line_filter,
                                        load_labels_multiclass)

    labels, studies, disease_class, publication = \
        load_labels_multiclass(str(LABELS_TSV), set(args.publications))
    apply_cell_line_filter(labels, studies, disease_class, publication)
    seqruns = build_seqrun_map(args.publications, out_dir / "seqrun_map.json")
    # The benchmark cohort is the samples that carry a 5-channel DELFI
    # vector: the loader drops the others, so their motif vectors could
    # never enter the measurement, and fetching them would cost the share
    # tens of gigabytes for nothing.
    features_dir = Path(args.features_dir) if args.features_dir else \
        Path(str(FEATURES_DIR))
    in_cohort = [s for s in sorted(labels) if s in seqruns]
    if features_dir.is_dir():
        wanted = [s for s in in_cohort
                  if all((features_dir / f"{s}{suffix}").is_file()
                         for suffix in (".delfi_5mb_ratio.npy",
                                        ".delfi_5mb_coverage.npy",
                                        ".delfi_100kb_ratio.npy",
                                        ".delfi_100kb_counts.npy"))]
        skipped = len(in_cohort) - len(wanted)
        print(f"[motif] {skipped} samples have no 5-channel vector and are "
              f"not part of the benchmark cohort; they are not fetched",
              file=sys.stderr)
    else:
        wanted = list(in_cohort)
    missing = [s for s in sorted(labels) if s not in seqruns]
    print(f"[motif] cohort {len(labels)} samples; {len(wanted)} resolve to a "
          f"FinaleDB run id; {len(missing)} do not", file=sys.stderr)
    if missing:
        print(f"[motif] unresolved (first 10): {missing[:10]}", file=sys.stderr)

    if args.backfill_sha256:
        return _backfill_sha256(out_dir, frag_dir)

    if args.validate_only:
        existing = Path(args.existing_motifs) if args.existing_motifs else \
            Path.home() / "cfdna-fragmentomics-pipeline" / "data" / "features"
        report = validate_against_existing(existing, prefix_dir, wanted)
        print(json.dumps({k: v for k, v in report.items()
                          if k != "per_sample"}, indent=2))
        return 0

    todo = [s for s in wanted
            if args.force or not (genome_dir / f"{s}.motifs.npy").is_file()]
    if args.samples:
        todo = [s for s in args.samples if s in seqruns
                and (args.force
                     or not (genome_dir / f"{s}.motifs.npy").is_file())]
    if args.limit:
        todo = todo[: args.limit]
    print(f"[motif] {len(todo)} samples to process, {args.workers} workers, "
          f"cache on {out_dir}", file=sys.stderr)

    started = time.time()
    records: List[Dict[str, object]] = []

    def _write_manifest() -> Dict[str, object]:
        manifest = {
            "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
            "wall_seconds": round(time.time() - started, 1),
            "nas_root": str(nas),
            "reference": str(ref_path),
            "sampling": {"prefix_frags": args.prefix_frags,
                         "genome_step": args.genome_step},
            "n_requested": len(todo),
            "n_done": len(records),
            "n_ok": sum(1 for r in records if r["status"] == "ok"),
            "n_error": sum(1 for r in records if r["status"] != "ok"),
            "bytes_downloaded": sum(int(r.get("bytes", 0)) for r in records
                                    if r.get("downloaded")),
            "records": records,
        }
        manifest_path.parent.mkdir(parents=True, exist_ok=True)
        manifest_path.write_text(json.dumps(manifest, indent=1, sort_keys=True),
                                 encoding="utf-8")
        return manifest

    # The workers are started with the platform's default method (spawn
    # on macOS), NOT with fork: the Objective-C runtime refuses to run in
    # a fork child when another thread was mid-initialisation, and it
    # crashes the child instead ("We cannot safely call it or ignore it
    # in the fork() child process"). Each worker maps the reference
    # itself, and the mapped pages are shared through the page cache.

    # Processes, not threads: the extraction is Python-bound (the line
    # parsing and the reference lookups), and threads would serialise it
    # behind the GIL while the download waited.
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(process_sample, sample, seqruns[sample], args)
                   for sample in todo]
        for index, future in enumerate(as_completed(futures)):
            record = future.result()
            records.append(record)
            # The manifest is written after every sample: this job runs for
            # hours, and a record that only exists in memory until the end
            # is a record that a crash erases.
            _write_manifest()
            print(f"[motif] {index + 1}/{len(todo)} {record['sample']} "
                  f"{record['status']} "
                  f"prefix_ends={record.get('n_ends_prefix')} "
                  f"genome_ends={record.get('n_ends_genome')} "
                  f"{record['seconds']}s", file=sys.stderr, flush=True)

    manifest = _write_manifest()
    print(f"[motif] wrote {manifest_path}", file=sys.stderr)
    return 0 if manifest["n_error"] == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
