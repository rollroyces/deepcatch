"""CpG cleavage profiles from cfDNA fragment files.

What this module computes
-------------------------
For every CpG in a reference genome, the number of fragment **5' ends**
that fall in an 11-nt window centred on that CpG's cytosine: positions
**-5 to +5**, with position **0** at the cytosine and position **-1** at
the base immediately upstream of it *in that CpG's own orientation*.

A methylated CpG is protected from the nuclease that makes these
fragments, so a methylated site is depleted of cleavage events. That is
the signal this module makes explicit, and it is what a
cleavage-to-methylation encoder (see `encoder.py`) learns from.

Two conventions are stated explicitly, because getting either wrong
silently shifts every position by one:

**Fragment coordinates are 0-based half-open** (`[start, end)`), the BED
convention, which is what FinaleDB's fragment files and the deposits
this repository reads use. A fragment's last base is therefore
`end - 1`. One-based closed input is accepted as well and is converted
on the way in (`--coordinate-system one-based-closed`); the conversion
is in `normalise_coordinates`, and the tests cover both.

**The strand column says which strand the fragment's 5' end lies on.**
A `+` fragment's 5' end is its left base (`start`); a `-` fragment's 5'
end is its right base (`end - 1`). A CpG on the + strand is counted
from the 5' ends of the `+` fragments, and a CpG on the - strand from
the 5' ends of the `-` fragments -- so each CpG counts the cuts on its
own strand.

The two CpG orientations
-----------------------
In + strand coordinates a `CG` dinucleotide at `(p, p+1)` is a CpG whose
**cytosine is on the + strand**, at `p`. A `GC` dinucleotide at
`(p, p+1)` is the same CpG seen from the other strand: its cytosine is
on the **- strand**, at `p + 1`.

For a + strand CpG at `c`, a cut at `x` sits at window position
`k = x - c`. For a - strand CpG at `c`, the same cut sits at
`k = c - x`, because the - strand runs right to left: the window is
measured in the CpG's own orientation, so position `+5` is to the
*left* on the + strand. Position 0 is the cytosine and position -1 its
immediately upstream base in both cases, which is the property the
tests pin down.

Memory
------
The fragment file is read in chunks and the counts are accumulated per
chunk, so a multi-gigabyte file never lands in memory at once. The
counts matrix is dense over the CpGs of the selected chromosomes; for a
single chromosome (the `--chrom` case) that is a few hundred thousand
rows, and for the whole genome it is the one allocation that does
scale with the reference rather than with the file. It is allocated
once per chromosome and accumulated into across every chunk, not
re-allocated per chunk.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import resource
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from typing import Iterator, Sequence

import numpy as np

__all__ = [
    "CHUNK_ROWS",
    "COORDINATE_SYSTEMS",
    "CoordinateSystemError",
    "CpGIndex",
    "N_WINDOW_POSITIONS",
    "ONE_BASED_CLOSED",
    "WINDOW_RADIUS",
    "ZERO_BASED_HALF_OPEN",
    "build_cpg_index",
    "clearance_profiles",
    "extract_profiles",
    "iter_fragment_chunks",
    "normalise_coordinates",
    "peak_rss_bytes",
    "write_profiles",
]

#: Half-width of the cleavage window: positions -5 .. +5.
WINDOW_RADIUS = 5

#: Number of positions in the window (11).
N_WINDOW_POSITIONS = 2 * WINDOW_RADIUS + 1

#: Rows per chunk when reading a fragment file. The chunk is the unit
#: that has to fit in RAM, and it is also the unit the accumulator's
#: temporaries scale with. Measured on the SAUNA deposit's 192 M
#: fragment file (hg38, chr21): 2 M rows per chunk ran in 41.0 s with
#: an 815 MiB peak, and 20 M rows per chunk ran in 46.4 s with a
#: 2,462 MiB peak. The smaller chunk was both faster and three times
#: smaller, so it is the default; the counts are identical either way.
CHUNK_ROWS = 2_000_000

ZERO_BASED_HALF_OPEN = "zero-based-half-open"
ONE_BASED_CLOSED = "one-based-closed"
COORDINATE_SYSTEMS = (ZERO_BASED_HALF_OPEN, ONE_BASED_CLOSED)


class CoordinateSystemError(ValueError):
    """The fragment file's coordinate convention is not one we know."""


def normalise_coordinates(
    start: np.ndarray,
    end: np.ndarray,
    coordinate_system: str = ZERO_BASED_HALF_OPEN,
) -> tuple[np.ndarray, np.ndarray]:
    """Return the fragment intervals as 0-based half-open ``[start, end)``.

    ``zero-based-half-open`` is the BED convention and needs no change.
    ``one-based-closed`` is the SAM/BAM convention: the first base is
    ``start`` counted from 1 and the last is ``end``, so the 0-based
    half-open interval is ``[start - 1, end)``.

    Raising on an unknown convention matters here: a file read with the
    wrong convention is not obviously wrong, it is wrong by one base
    everywhere, and every number it produces would be quietly shifted.
    """
    if coordinate_system == ZERO_BASED_HALF_OPEN:
        return start, end
    if coordinate_system == ONE_BASED_CLOSED:
        return start - 1, end
    raise CoordinateSystemError(
        f"unknown coordinate system {coordinate_system!r}; expected one of "
        f"{', '.join(COORDINATE_SYSTEMS)}"
    )


def peak_rss_bytes() -> int:
    """The peak resident set size of this process, in bytes.

    ``ru_maxrss`` is in bytes on macOS and in kilobytes on Linux, so
    the unit is platform-dependent and has to be corrected rather than
    reported raw.
    """
    raw = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return int(raw) if sys.platform == "darwin" else int(raw) * 1024


@dataclass(frozen=True)
class CpGIndex:
    """The CpG cytosines of a reference, per chromosome and per strand.

    ``plus`` holds the 0-based positions of the cytosines of the + strand
    CpGs; ``minus`` holds the 0-based positions of the cytosines of the
    - strand CpGs (in + strand coordinates). Both arrays are sorted
    ascending, which is what the vectorised join needs.
    """

    reference: str
    build: str
    chromosomes: tuple[str, ...]
    plus: dict[str, np.ndarray]
    minus: dict[str, np.ndarray]

    def n_cpgs(self, chrom: str) -> int:
        """How many CpGs the index holds for one chromosome."""
        return int(self.plus.get(chrom, np.empty(0)).size
                   + self.minus.get(chrom, np.empty(0)).size)


def _read_fai(faidx: str) -> dict[str, tuple[int, int, int]]:
    """Parse a `.fai` into ``{chrom: (length, offset, line_bases)}``."""
    entries: dict[str, tuple[int, int, int]] = {}
    with open(faidx, encoding="utf-8") as handle:
        for line in handle:
            if not line.strip():
                continue
            fields = line.split("\t")[:5]
            name, length, offset, line_bases = (
                fields[0], fields[1], fields[2], fields[3])
            entries[name] = (int(length), int(offset), int(line_bases))
    return entries


def _scan_chromosome(
    reference: str,
    offset: int,
    length: int,
    line_bases: int,
) -> tuple[np.ndarray, np.ndarray]:
    """The + and - strand CpG cytosines of one chromosome.

    The chromosome's bases are read from the FASTA through its `.fai`
    index and scanned for the two dinucleotides: ``CG`` (a CpG whose
    cytosine is on the + strand) and ``GC`` (the same CpG from the
    other side, whose cytosine is on the - strand).

    The line terminators have to be removed before the scan. A `.fai`
    records the chromosome's length in *bases*, but the file stores those
    bases one per line with a newline after every ``line_bases`` of
    them, so reading ``length`` bytes from the chromosome's offset
    reads that many bases *and* the newlines between them -- which
    shifts every position by the number of lines and puts the CpGs in
    the wrong places. Reading a little more than the base count and
    dropping the terminators is what keeps a CpG at base 10 at base 10.
    """
    with open(reference, "rb") as handle:
        handle.seek(offset)
        extra = length // max(line_bases, 1) + 2
        data = handle.read(length + extra)
    arr = np.frombuffer(data, dtype=np.uint8)
    is_terminator = (arr == 0x0A) | (arr == 0x0D)
    bases = arr[~is_terminator][:length]
    is_c = (bases == 0x43) | (bases == 0x63)  # "C" / "c"
    is_g = (bases == 0x47) | (bases == 0x67)  # "G" / "g"
    # A + strand CpG: "CG" at (i, i+1) -> cytosine at i.
    plus = np.flatnonzero(is_c[:-1] & is_g[1:]).astype(np.int64)
    # A - strand CpG: "GC" at (i, i+1) -> cytosine at i+1.
    minus = (np.flatnonzero(is_g[:-1] & is_c[1:]) + 1).astype(np.int64)
    return plus, minus


def build_cpg_index(
    reference: str,
    *,
    build: str = "unknown",
    chromosomes: Sequence[str] | None = None,
    threads: int = 1,
) -> CpGIndex:
    """Index the CpGs of a reference FASTA.

    A whole-genome scan is one pass over the reference and takes
    seconds; a single chromosome takes a fraction of a second.

    ``chromosomes`` restricts the scan (the ``--chrom`` case). The
    chromosomes are returned in the order given, so that the caller's
    output order is stable.

    ``threads`` parallelises the scan across chromosomes. The scan is
    I/O-bound on the reference, so this is where threads pay: each
    thread opens its own handle and seeks to its own chromosome. The
    *fragment* file is not threaded, because a gzip stream cannot be
    split into independently readable ranges.
    """
    faidx = str(reference) + ".fai"
    if not os.path.isfile(faidx):
        raise FileNotFoundError(
            f"{faidx} not found: the reference needs its .fai index (samtools "
            "faidx <reference.fa>)"
        )
    entries = _read_fai(faidx)
    if chromosomes:
        missing = [c for c in chromosomes if c not in entries]
        if missing:
            raise KeyError(
                f"{reference} has no {', '.join(missing)}; its .fai lists "
                f"{len(entries)} sequences"
            )
        wanted = list(chromosomes)
    else:
        wanted = list(entries)

    plus: dict[str, np.ndarray] = {}
    minus: dict[str, np.ndarray] = {}
    if threads > 1 and len(wanted) > 1:
        with ThreadPoolExecutor(max_workers=threads) as pool:
            futures = {
                pool.submit(_scan_chromosome, reference, entries[c][1],
                            entries[c][0], entries[c][2]): c
                for c in wanted
            }
            for future, chrom in futures.items():
                p, m = future.result()
                plus[chrom] = p
                minus[chrom] = m
    else:
        for chrom in wanted:
            p, m = _scan_chromosome(reference, entries[chrom][1],
                                    entries[chrom][0], entries[chrom][2])
            plus[chrom] = p
            minus[chrom] = m
    return CpGIndex(
        reference=str(reference),
        build=build,
        chromosomes=tuple(wanted),
        plus=plus,
        minus=minus,
    )


@dataclass(frozen=True)
class _ReaderSpec:
    """How one fragment file is laid out on disk."""

    path: str
    compression: str | None
    skiprows: int
    usecols: tuple[int, ...]
    names: tuple[str, ...]


def _is_gzip(path: str) -> bool:
    """Is the file gzip-compressed?

    The magic bytes are checked rather than the file name, because the
    repositories disagree about the extension: the FinaleDB deposits
    use ``.bed.gz`` and the SAUNA deposit uses ``.bgz`` (bgzip, which is
    gzip-compatible but does not end in ``.gz``).
    """
    with open(path, "rb") as handle:
        return handle.read(2) == b"\x1f\x8b"


def _is_parquet(path: str) -> bool:
    """Is the file a Parquet file?

    Parquet's magic bytes are ``PAR1`` at both ends of the file, so a
    four-byte read is enough to tell one from a text file.
    """
    with open(path, "rb") as handle:
        return handle.read(4) == b"PAR1"


def _parquet_columns(path: str) -> tuple[str, str, str, str, str]:
    """The (chrom, start, end, strand, mapq) column names of a Parquet file.

    The column names are matched case-insensitively, and a Parquet file
    that carries no mapq column gets an empty name for it -- the same
    convention the text layouts use.
    """
    import pyarrow.parquet as pq

    schema = pq.ParquetFile(path).schema_arrow
    names = [name.lower() for name in schema.names]
    resolved = []
    for wanted in ("chrom", "start", "end", "strand"):
        if wanted not in names:
            raise ValueError(
                f"{path}: the Parquet file has columns {schema.names!r}, "
                f"which is missing a {wanted!r} column"
            )
        resolved.append(schema.names[names.index(wanted)])
    mapq = (schema.names[names.index("mapq")] if "mapq" in names else "")
    return resolved[0], resolved[1], resolved[2], resolved[3], mapq


def _first_line(path: str, compression: str | None) -> str:
    """The first line of a (possibly compressed) text file."""
    if compression == "gzip":
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            return handle.readline()
    with open(path, "rt", encoding="utf-8") as handle:
        return handle.readline()


def _looks_like_header(fields: Sequence[str]) -> bool:
    """Does this row name the columns rather than hold a fragment?

    A header row's second and third columns are ``start`` and ``end``,
    which do not parse as integers; a data row's do. The test is on the
    values rather than on the leading '#', because a file can be a
    header without one.
    """
    try:
        int(fields[1])
        int(fields[2])
    except (ValueError, IndexError):
        return True
    return False


def _detect_reader(path: str) -> _ReaderSpec:
    """Work out the file's compression, header and column layout.

    Two layouts are in the repositories this reads, and they are told
    apart by the number of columns:

    - five columns, no header: ``chrom start end mapq strand``
      (the FinaleDB and SAUNA deposits),
    - six columns, with a header: ``#chrom start end name mapq strand``
      (the immunotherapy deposit).

    A header is recognised by its leading '#' *or* by its columns not
    parsing as numbers, so a headerless file with an unusual name column
    is still read as data rather than as a header.
    """
    compression = "gzip" if _is_gzip(path) else None
    skiprows = 1 if _first_line(path, compression).startswith("#") else 0

    import pandas as pd

    head = pd.read_csv(path, sep="\t", header=None, nrows=1,
                       compression=compression, engine="c", skiprows=skiprows)
    if head.shape[0] == 0:
        raise ValueError(f"{path}: the fragment file is empty")
    fields = [str(value).strip() for value in head.iloc[0]]

    if _looks_like_header(fields):
        lowered = [f.lstrip("#").strip().lower() for f in fields]
        try:
            chrom_col = lowered.index("chrom")
            start_col = lowered.index("start")
            end_col = lowered.index("end")
            strand_col = lowered.index("strand")
        except ValueError as exc:
            raise ValueError(
                f"{path}: the header names {lowered!r}, which is missing a "
                "chrom, start, end or strand column"
            ) from exc
        mapq_col = lowered.index("mapq") if "mapq" in lowered else -1
        if mapq_col < 0:
            raise ValueError(
                f"{path}: the header names {lowered!r} but no mapq column; "
                "the mapq filter needs one"
            )
    else:
        n_fields = len(fields)
        if n_fields == 4:
            # chrom start end strand -- but only if the fourth column
            # really holds a strand. A file whose fourth column is a
            # mapq has no strand column at all, and reading the mapq as
            # a strand would turn every fragment into an unusable one.
            if fields[3] in ("+", "-"):
                chrom_col, start_col, end_col = 0, 1, 2
                mapq_col, strand_col = -1, 3
            else:
                raise ValueError(
                    f"{path}: a fragment file needs a strand column; this "
                    f"one has {n_fields} columns and its last column is "
                    f"{fields[3]!r}, not '+' or '-'"
                )
        elif n_fields == 5:
            chrom_col, start_col, end_col = 0, 1, 2
            mapq_col, strand_col = 3, 4
        elif n_fields >= 6:
            # bedtools bamtobed -bedpe: chrom start end name mapq strand
            chrom_col, start_col, end_col = 0, 1, 2
            mapq_col, strand_col = 4, 5
        else:
            raise ValueError(
                f"{path}: a fragment file needs at least chrom, start, end "
                f"and strand; this one has {n_fields} columns"
            )

    usecols = [chrom_col, start_col, end_col]
    names = ["chrom", "start", "end"]
    if mapq_col >= 0:
        usecols.append(mapq_col)
        names.append("mapq")
    usecols.append(strand_col)
    names.append("strand")
    return _ReaderSpec(
        path=path,
        compression=compression,
        skiprows=skiprows,
        usecols=tuple(usecols),
        names=tuple(names),
    )


def iter_fragment_chunks(
    path: str,
    *,
    coordinate_system: str = ZERO_BASED_HALF_OPEN,
    chunk_rows: int = CHUNK_ROWS,
    mapq_threshold: int = 0,
) -> Iterator[dict[str, np.ndarray]]:
    """Yield a fragment file in chunks.

    Each chunk is a dict with the chromosome codes, the 0-based half-open
    intervals and the strand of the fragments it holds. The chromosome
    column is categorised into integer codes rather than kept as
    strings, which is the difference between a few hundred megabytes and
    a few gigabytes for a whole-genome file.

    A Parquet file is read through pyarrow's batch iterator, so a
    multi-gigabyte Parquet file is also read in bounded memory. The
    audit's R6 records that there is no Parquet on disk today and no
    Parquet reader in the repository; the reader exists here so that a
    fragment table in that format needs no new code path.
    """
    import pandas as pd

    if _is_parquet(path):
        yield from _iter_parquet_chunks(
            path,
            coordinate_system=coordinate_system,
            chunk_rows=chunk_rows,
            mapq_threshold=mapq_threshold,
        )
        return

    spec = _detect_reader(path)
    # The strand column is read as a category rather than as strings:
    # on a whole-genome file the string column is one of the largest
    # allocations in the pass, and the categories are the same two
    # symbols for every chunk.
    dtype = {"strand": "category"} if "strand" in spec.names else None
    for chunk in pd.read_csv(spec.path, sep="\t", header=None,
                             usecols=list(spec.usecols),
                             compression=spec.compression, engine="c",
                             skiprows=spec.skiprows, names=list(spec.names),
                             dtype=dtype, chunksize=chunk_rows):
        codes, uniques = pd.factorize(chunk["chrom"], sort=False)
        start, end = normalise_coordinates(
            chunk["start"].to_numpy(dtype=np.int64),
            chunk["end"].to_numpy(dtype=np.int64),
            coordinate_system,
        )
        # The strand is kept as +1 / -1 rather than as a boolean: the
        # accumulator has to tell the two orientations apart, and a
        # boolean encoding would make every minus-strand fragment look
        # like a plus-strand one.
        categories = [str(value).strip().upper()
                      for value in chunk["strand"].cat.categories]
        lookup = np.zeros(len(categories), dtype=np.int8)
        for position, category in enumerate(categories):
            if category == "+":
                lookup[position] = 1
            elif category == "-":
                lookup[position] = -1
        strand_codes = chunk["strand"].cat.codes.to_numpy()
        strand_sign = np.zeros(strand_codes.size, dtype=np.int8)
        known = strand_codes >= 0
        strand_sign[known] = lookup[strand_codes[known]]
        keep = strand_sign != 0
        if "mapq" in chunk.columns:
            keep &= chunk["mapq"].to_numpy(dtype=np.int64) >= mapq_threshold
        yield {
            "codes": codes[keep].astype(np.int64),
            "uniques": list(uniques),
            "start": start[keep],
            "end": end[keep],
            "strand": strand_sign[keep],
        }


def _iter_parquet_chunks(
    path: str,
    *,
    coordinate_system: str,
    chunk_rows: int,
    mapq_threshold: int,
) -> Iterator[dict[str, np.ndarray]]:
    """Yield a Parquet fragment file in chunks."""
    import pandas as pd
    import pyarrow.parquet as pq

    chrom_col, start_col, end_col, strand_col, mapq_col = _parquet_columns(
        path)
    wanted = [chrom_col, start_col, end_col, strand_col]
    if mapq_col:
        wanted.append(mapq_col)
    parquet = pq.ParquetFile(path)
    for batch in parquet.iter_batches(batch_size=chunk_rows,
                                      columns=wanted):
        chunk = batch.to_pandas()
        codes, uniques = pd.factorize(chunk[chrom_col].astype(str),
                                      sort=False)
        start, end = normalise_coordinates(
            chunk[start_col].to_numpy(dtype=np.int64),
            chunk[end_col].to_numpy(dtype=np.int64),
            coordinate_system,
        )
        strand = chunk[strand_col].astype(str).str.strip().str.upper()
        # An unrecognised strand is dropped rather than guessed at: the
        # text path maps anything that is neither "+" nor "-" to zero,
        # and the two paths have to agree.
        strand_sign = np.where(strand == "+", 1,
                               np.where(strand == "-", -1, 0)).astype(np.int8)
        keep = strand_sign != 0
        if mapq_col:
            keep &= chunk[mapq_col].to_numpy(dtype=np.int64) >= mapq_threshold
        yield {
            "codes": codes[keep].astype(np.int64),
            "uniques": list(uniques),
            "start": start[keep],
            "end": end[keep],
            "strand": strand_sign[keep],
        }


def _count_into(
    counts: np.ndarray,
    positions: np.ndarray,
    cpg_positions: np.ndarray,
    *,
    reverse: bool,
) -> None:
    """Accumulate cleavage events into a CpG x window count matrix.

    A cut at `x` falls in the window of every CpG whose cytosine lies
    within five bases of it, so the CpGs are found with two searches in
    the sorted array and the pairs are then expanded and accumulated
    with `np.add.at` -- no Python loop over cuts or CpGs.

    `reverse` is True for the - strand, where the window position is
    `c - x` rather than `x - c` (the - strand runs right to left).
    """
    if cpg_positions.size == 0 or positions.size == 0:
        return
    order = np.argsort(positions, kind="stable")
    xs = positions[order]
    left = np.searchsorted(cpg_positions, xs - WINDOW_RADIUS, side="left")
    right = np.searchsorted(cpg_positions, xs + WINDOW_RADIUS, side="right")
    n_hits = right - left
    if not n_hits.any():
        return
    which = np.repeat(np.arange(xs.size), n_hits)
    # the CpG indices covered by each cut, in order
    offsets = np.arange(int(n_hits.sum())) - np.repeat(
        np.cumsum(n_hits) - n_hits, n_hits
    )
    cpg_idx = np.repeat(left, n_hits) + offsets
    cpg_coord = cpg_positions[cpg_idx]
    cut_coord = xs[which]
    window = (cpg_coord - cut_coord) if reverse else (cut_coord - cpg_coord)
    np.add.at(counts, (cpg_idx, window + WINDOW_RADIUS), 1)


def clearance_profiles(
    fragments: Iterator[dict[str, np.ndarray]],
    index: CpGIndex,
    *,
    chromosomes: Sequence[str] | None = None,
) -> dict[str, object]:
    """Turn a stream of fragment chunks into cleavage profiles.

    The result holds, per chromosome, the CpG positions that were
    observed, their strand, and an ``(n_cpgs, 11)`` matrix of cleavage
    counts. A CpG with no cleavage at all is absent rather than zero:
    keeping every CpG of the genome would mean tens of millions of rows
    for a signal that is zero almost everywhere, and the density of
    observed CpGs is reported alongside so a reader can see how much of
    the reference was covered.

    The dense matrix of a chromosome is allocated once and accumulated
    into across every chunk, so a file with many chunks does not pay
    for one allocation per chunk.
    """
    wanted = set(chromosomes) if chromosomes else None
    # {chromosome: {strand: counts matrix}} -- allocated on first sight.
    accumulators: dict[str, dict[int, np.ndarray]] = {}
    n_fragments = 0

    for chunk in fragments:
        n_fragments += int(chunk["codes"].size)
        uniques = chunk["uniques"]
        codes = chunk["codes"]
        for code, chrom in enumerate(uniques):
            if wanted is not None and chrom not in wanted:
                continue
            if chrom not in index.plus and chrom not in index.minus:
                continue
            sel = codes == code
            starts = chunk["start"][sel]
            ends = chunk["end"][sel]
            strands = chunk["strand"][sel]

            plus_5p = starts[strands == 1]
            minus_5p = ends[strands == -1] - 1

            accumulator = accumulators.setdefault(chrom, {})
            for strand_value, positions, reverse in (
                (1, plus_5p, False),
                (-1, minus_5p, True),
            ):
                cpg_positions = (index.plus if strand_value == 1
                                 else index.minus).get(chrom)
                if cpg_positions is None or cpg_positions.size == 0:
                    continue
                counts = accumulator.get(strand_value)
                if counts is None:
                    counts = np.zeros((cpg_positions.size, N_WINDOW_POSITIONS),
                                      dtype=np.int64)
                    accumulator[strand_value] = counts
                _count_into(counts, positions, cpg_positions, reverse=reverse)

    chromosome_index: list[np.ndarray] = []
    position: list[np.ndarray] = []
    strand: list[np.ndarray] = []
    counts_out: list[np.ndarray] = []
    for chrom in index.chromosomes:
        accumulator = accumulators.get(chrom)
        if not accumulator:
            continue
        chrom_id = index.chromosomes.index(chrom)
        for strand_value, key in ((1, "plus"), (-1, "minus")):
            counts = accumulator.get(strand_value)
            if counts is None:
                continue
            cpg_positions = index.plus[chrom] if strand_value == 1 \
                else index.minus[chrom]
            observed = counts.sum(axis=1) > 0
            if not observed.any():
                continue
            kept = cpg_positions[observed]
            chromosome_index.append(
                np.full(kept.size, chrom_id, dtype=np.int64))
            position.append(kept)
            strand.append(np.full(kept.size, strand_value, dtype=np.int8))
            counts_out.append(counts[observed])

    return {
        "chromosome_index": (np.concatenate(chromosome_index)
                             if chromosome_index
                             else np.empty(0, dtype=np.int64)),
        "position": (np.concatenate(position) if position
                     else np.empty(0, dtype=np.int64)),
        "strand": (np.concatenate(strand) if strand
                   else np.empty(0, dtype=np.int8)),
        "counts": (np.concatenate(counts_out, axis=0) if counts_out
                   else np.empty((0, N_WINDOW_POSITIONS), dtype=np.int64)),
        "chromosomes": list(index.chromosomes),
        "n_fragments": n_fragments,
    }


def extract_profiles(
    fragment_path: str,
    reference: str,
    *,
    build: str = "unknown",
    chromosome: str | None = None,
    coordinate_system: str = ZERO_BASED_HALF_OPEN,
    mapq_threshold: int = 0,
    chunk_rows: int = CHUNK_ROWS,
    threads: int = 1,
) -> dict[str, object]:
    """Extract the cleavage profiles of one fragment file.

    The returned dict holds the arrays above plus the measurements the
    extractor promises to log: the wall-clock time, the throughput in
    fragments per second, the peak resident memory, and the counts that
    make the numbers checkable (fragments read, CpGs observed, CpGs in
    the reference).
    """
    started = time.perf_counter()
    index = build_cpg_index(
        reference,
        build=build,
        chromosomes=[chromosome] if chromosome else None,
        threads=threads,
    )
    fragments = iter_fragment_chunks(
        fragment_path,
        coordinate_system=coordinate_system,
        chunk_rows=chunk_rows,
        mapq_threshold=mapq_threshold,
    )
    profiles = clearance_profiles(
        fragments,
        index,
        chromosomes=[chromosome] if chromosome else None,
    )
    elapsed = time.perf_counter() - started
    n_fragments = int(profiles["n_fragments"])
    profiles["metadata"] = {
        "fragment_file": os.path.basename(str(fragment_path)),
        "reference": os.path.basename(str(reference)),
        "build": build,
        "coordinate_system": coordinate_system,
        "window_radius": WINDOW_RADIUS,
        "window_positions": N_WINDOW_POSITIONS,
        "chromosome": chromosome or "all",
        "n_fragments": n_fragments,
        "n_cpgs_observed": int(profiles["position"].size),
        "n_cpgs_in_reference": sum(index.n_cpgs(c) for c in index.chromosomes),
        "wall_seconds": round(elapsed, 3),
        "fragments_per_second": (round(n_fragments / elapsed, 1)
                                 if elapsed > 0 else None),
        "peak_rss_bytes": peak_rss_bytes(),
    }
    return profiles


def write_profiles(path: str, profiles: dict[str, object]) -> None:
    """Write the profiles and their metadata to one ``.npz``.

    The chromosome names and the metadata are stored as text arrays
    rather than as object arrays. An object array is written as a
    pickle, and ``numpy.load`` refuses to unpickle unless the caller
    passes ``allow_pickle=True`` -- so a file written that way cannot be
    read back by the default call, which is the call a consumer writes.
    """
    metadata = json.dumps(profiles["metadata"], indent=2, sort_keys=True)
    np.savez_compressed(
        path,
        chromosome_index=profiles["chromosome_index"],
        position=profiles["position"],
        strand=profiles["strand"],
        counts=profiles["counts"],
        chromosomes=np.asarray(profiles["chromosomes"], dtype=np.str_),
        metadata=np.asarray(metadata, dtype=np.str_),
    )


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--frag-file", required=True,
                        help="fragment file (gzipped BED/TSV with a strand "
                             "column)")
    parser.add_argument("--reference", required=True,
                        help="reference FASTA (its .fai must be beside it)")
    parser.add_argument("--build", default="unknown",
                        help="the reference's genome build, recorded in the "
                             "output (hg19, hg38, ...)")
    parser.add_argument("--chrom", default=None,
                        help="restrict to one chromosome (chr21, chr22, ...)")
    parser.add_argument("--coordinate-system", default=ZERO_BASED_HALF_OPEN,
                        choices=list(COORDINATE_SYSTEMS),
                        help="how the fragment file counts its bases")
    parser.add_argument("--mapq", type=int, default=0,
                        help="drop fragments below this mapping quality")
    parser.add_argument("--chunk-rows", type=int, default=CHUNK_ROWS,
                        help="fragment rows read per chunk")
    parser.add_argument("--threads", type=int, default=1,
                        help="threads for the reference scan; the fragment "
                             "file itself is read in one stream, because a "
                             "gzip file cannot be split")
    parser.add_argument("--out-npz", required=True,
                        help="where to write the profiles")
    args = parser.parse_args(argv)

    profiles = extract_profiles(
        args.frag_file,
        args.reference,
        build=args.build,
        chromosome=args.chrom,
        coordinate_system=args.coordinate_system,
        mapq_threshold=args.mapq,
        chunk_rows=args.chunk_rows,
        threads=args.threads,
    )
    write_profiles(args.out_npz, profiles)
    meta = profiles["metadata"]
    print(
        f"[FRAGMA] {meta['n_fragments']:,} fragments -> "
        f"{meta['n_cpgs_observed']:,} observed CpGs "
        f"({meta['n_cpgs_in_reference']:,} in the reference) in "
        f"{meta['wall_seconds']}s "
        f"({meta['fragments_per_second']:,} fragments/s, peak RSS "
        f"{meta['peak_rss_bytes'] / (1024 ** 2):.0f} MiB)",
        file=sys.stderr,
    )
    print(f"[FRAGMA] wrote {args.out_npz}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
