"""Deterministic, seeded fragment-level downsampling to a target depth.

What this module does
---------------------
It answers one question: *if this sample had been sequenced at 0.1x
instead of 30x, what would its fragment file have looked like?* The
answer is a **fragment-level** subsample -- whole fragments are kept or
dropped, never a fragment is truncated -- because a fragment is the unit
the downstream features are computed from.

Three properties make the result usable as an experiment rather than as
a random number generator:

**It is reproducible.** The same seed, on the same sample and the same
depth, returns exactly the same set of fragments, on any machine. The
random draws come from a `numpy.random.Generator` (PCG64) consumed in a
fixed order, so the set does not depend on how the file was chunked.

**The depths are nested.** With one seed for a sample, the 0.1x
selection is a subset of the 0.5x selection, which is a subset of the
1.0x selection. The draws are the same at every depth and only the
threshold moves, so the depth-decay curve compares nested samples
rather than four independent ones -- the curve then measures the effect
of depth and not the noise of four different draws.

**The achieved coverage is recorded, not implied.** A requested 0.1x
lands at 0.0996x or 0.1004x, because a uniform random subset of a
finite number of fragments cannot be exactly the requested size. The
result carries the number that was actually achieved, so a reader never
has to infer it.

Coverage arithmetic
-------------------
Coverage is *effective* coverage: the total number of base pairs in the
kept fragments divided by the effective genome size of the build. The
effective genome size is the number of non-N bases in the primary
assembly; the conventional constants are about 3.10 Gbp for hg19 and
3.09 Gbp for hg38. The constant is a choice, and it shifts every
coverage number by well under one percent -- which is why the
achieved coverage is always reported next to the target.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import sys
from dataclasses import asdict, dataclass
from typing import Iterator, Sequence, TextIO

import numpy as np

from .cleavage_extractor import (
    ONE_BASED_CLOSED,
    ZERO_BASED_HALF_OPEN,
    _ReaderSpec,
    _detect_reader,
    _is_gzip,
    _is_parquet,
    _parquet_columns,
)

__all__ = [
    "DEFAULT_COVERAGES",
    "DownsampleResult",
    "coverage_to_fragment_count",
    "downsample_arrays",
    "downsample_fragment_file",
    "effective_genome_size",
    "subsample_indices",
]

#: The depths the ablation runs at.
DEFAULT_COVERAGES: tuple[float, ...] = (1.0, 0.5, 0.2, 0.1)

#: Effective genome size per build, in bases: the non-N bases of the
#: primary assembly. These are the conventional constants used for
#: coverage arithmetic; the exact value moves a coverage number by well
#: under one percent, which is why the achieved coverage is reported.
EFFECTIVE_GENOME_SIZE: dict[str, int] = {
    "hg19": 3_095_677_412,
    "hg38": 3_088_269_833,
}

#: Rows per block when the random draws are generated. The draws are
#: consumed in blocks so that the memory a downsampling pass needs does
#: not grow with the size of the file.
DEFAULT_BLOCK_ROWS = 1_000_000


class UnknownGenomeBuildError(KeyError):
    """The genome build has no effective-genome-size constant."""


def effective_genome_size(build: str) -> int:
    """The effective genome size of a build, in bases."""
    try:
        return EFFECTIVE_GENOME_SIZE[build]
    except KeyError as exc:
        raise UnknownGenomeBuildError(
            f"no effective genome size is known for {build!r}; known builds "
            f"are {', '.join(sorted(EFFECTIVE_GENOME_SIZE))}"
        ) from exc


def coverage_to_fragment_count(
    coverage: float,
    genome_size: int,
    mean_fragment_length: float,
) -> int:
    """How many fragments give a target effective coverage.

    ``coverage = n * mean_length / genome_size``, inverted. The mean
    fragment length is measured from the file itself rather than assumed,
    because a cohort's median fragment length moves with its library
    preparation and a fixed 166 bp would silently bias the count.
    """
    if coverage <= 0:
        raise ValueError(f"a target coverage must be positive, got {coverage}")
    if mean_fragment_length <= 0:
        raise ValueError(
            "a mean fragment length must be positive, got "
            f"{mean_fragment_length}"
        )
    return int(round(coverage * genome_size / mean_fragment_length))


def subsample_indices(
    n_fragments: int,
    keep_probability: float,
    *,
    seed: int,
    block_size: int = DEFAULT_BLOCK_ROWS,
) -> np.ndarray:
    """The indices of a uniform random subset of ``n_fragments``.

    The subset is chosen by keeping every fragment whose uniform draw
    falls below ``keep_probability``. The draws are produced by one
    `numpy.random.Generator` consumed in blocks, so the result depends
    only on ``(n_fragments, keep_probability, seed)`` and not on
    ``block_size`` -- which is what makes the nested-depth property hold.
    """
    if n_fragments < 0:
        raise ValueError(
            f"n_fragments must not be negative, got {n_fragments}")
    if not 0.0 <= keep_probability <= 1.0:
        raise ValueError(
            f"keep_probability must be in [0, 1], got {keep_probability}"
        )
    rng = np.random.default_rng(seed)
    kept: list[np.ndarray] = []
    drawn = 0
    while drawn < n_fragments:
        size = min(block_size, n_fragments - drawn)
        draws = rng.random(size)
        kept.append(np.flatnonzero(draws < keep_probability) + drawn)
        drawn += size
    if not kept:
        return np.empty(0, dtype=np.int64)
    return np.concatenate(kept)


@dataclass(frozen=True)
class DownsampleResult:
    """What one downsampling pass produced."""

    sample: str
    build: str
    coverage_target: float
    coverage_achieved: float
    n_fragments_total: int
    n_fragments_kept: int
    mean_fragment_length: float
    genome_size: int
    seed: int

    def to_dict(self) -> dict[str, object]:
        """The result as a plain dict, for a JSON record."""
        return asdict(self)


def _length_offset(coordinate_system: str) -> int:
    """The number of extra bases a fragment has beyond ``end - start``."""
    return 1 if coordinate_system == ONE_BASED_CLOSED else 0


def _fragment_lengths(
    start: np.ndarray,
    end: np.ndarray,
    coordinate_system: str,
) -> np.ndarray:
    """The length of every fragment, under the file's coordinate system."""
    return (end - start) + _length_offset(coordinate_system)


def downsample_arrays(
    start: np.ndarray,
    end: np.ndarray,
    *,
    coverage: float,
    seed: int,
    build: str = "hg38",
    sample: str = "",
    coordinate_system: str = ZERO_BASED_HALF_OPEN,
) -> tuple[np.ndarray, DownsampleResult]:
    """Downsample in-memory fragment intervals to a target coverage.

    Returns the indices of the kept fragments and the record of what was
    achieved.
    """
    start = np.asarray(start, dtype=np.int64)
    end = np.asarray(end, dtype=np.int64)
    if start.shape != end.shape:
        raise ValueError(
            f"start and end must have the same shape, got {start.shape} and "
            f"{end.shape}"
        )
    n_total = int(start.size)
    genome_size = effective_genome_size(build)
    if n_total == 0:
        raise ValueError("there are no fragments to downsample")
    lengths = _fragment_lengths(start, end, coordinate_system)
    mean_length = float(lengths.mean())
    target_count = coverage_to_fragment_count(coverage, genome_size,
                                              mean_length)
    keep_probability = min(1.0, target_count / n_total)
    indices = subsample_indices(n_total, keep_probability, seed=seed)
    kept_length = float(lengths[indices].sum()) if indices.size else 0.0
    result = DownsampleResult(
        sample=sample,
        build=build,
        coverage_target=float(coverage),
        coverage_achieved=kept_length / genome_size,
        n_fragments_total=n_total,
        n_fragments_kept=int(indices.size),
        mean_fragment_length=mean_length,
        genome_size=genome_size,
        seed=int(seed),
    )
    return indices, result


def _iter_text_lines(path: str) -> Iterator[str]:
    """The lines of a (possibly compressed) text file, without the header."""
    if _is_gzip(path):
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            for line in handle:
                yield line
    else:
        with open(path, "rt", encoding="utf-8") as handle:
            for line in handle:
                yield line


def _iter_rows(path: str, spec: _ReaderSpec) -> Iterator[list[str]]:
    """The tab-separated fields of every data row of a fragment file."""
    start_col, end_col, mapq_col = _column_positions(spec)
    first = True
    for line in _iter_text_lines(path):
        if first:
            first = False
            if line.startswith("#"):
                continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) <= max(start_col, end_col, mapq_col):
            continue
        yield fields


def _column_positions(spec: _ReaderSpec) -> tuple[int, int, int]:
    """The (start, end, mapq) column positions of a detected layout.

    A mapq column of -1 means the file has none, and the mapq filter
    then has nothing to filter on.
    """
    names = list(spec.names)
    start_col = spec.usecols[names.index("start")]
    end_col = spec.usecols[names.index("end")]
    mapq_col = (spec.usecols[names.index("mapq")]
                if "mapq" in names else -1)
    return start_col, end_col, mapq_col


def _measure_fragments(
    path: str,
    spec: _ReaderSpec,
    *,
    mapq_threshold: int,
    coordinate_system: str,
) -> tuple[int, float]:
    """How many fragments the file holds and how long they are on average.

    A first streaming pass: the fraction of fragments to keep depends on
    the total, so the total has to be known before the decision can be
    made.
    """
    start_col, end_col, mapq_col = _column_positions(spec)
    offset = _length_offset(coordinate_system)
    n_total = 0
    total_length = 0
    for fields in _iter_rows(path, spec):
        if mapq_col >= 0 and int(fields[mapq_col]) < mapq_threshold:
            continue
        n_total += 1
        total_length += int(fields[end_col]) - int(fields[start_col]) + offset
    if n_total == 0:
        raise ValueError(f"{path}: no fragment passed the mapq filter")
    return n_total, total_length / n_total


def downsample_fragment_file(
    source: str,
    destination: str,
    *,
    coverage: float,
    seed: int,
    build: str = "hg38",
    sample: str = "",
    mapq_threshold: int = 0,
    coordinate_system: str = ZERO_BASED_HALF_OPEN,
    block_size: int = DEFAULT_BLOCK_ROWS,
) -> DownsampleResult:
    """Write a downsampled copy of a fragment file.

    The copy holds whole fragments only, and the rows are copied
    verbatim, so the downsampled file is the same kind of file the
    extractor reads. The pass is streaming: the file is read twice (once
    to measure it, once to write the copy) and never held in memory.

    A Parquet source produces a Parquet copy; a text source produces a
    text copy, gzipped when the destination ends in ``.gz`` or ``.bgz``.
    """
    if _is_parquet(source):
        return _downsample_parquet_file(
            source, destination, coverage=coverage, seed=seed, build=build,
            sample=sample, mapq_threshold=mapq_threshold,
            coordinate_system=coordinate_system,
        )
    genome_size = effective_genome_size(build)
    spec = _detect_reader(source)
    start_col, end_col, mapq_col = _column_positions(spec)
    offset = _length_offset(coordinate_system)

    n_total, mean_length = _measure_fragments(
        source, spec, mapq_threshold=mapq_threshold,
        coordinate_system=coordinate_system,
    )
    target_count = coverage_to_fragment_count(coverage, genome_size,
                                              mean_length)
    keep_probability = min(1.0, target_count / n_total)

    rng = np.random.default_rng(seed)
    kept = 0
    kept_length = 0
    rows: list[list[str]] = []

    compressed = destination.endswith((".gz", ".bgz"))
    opener = (gzip.open(destination, "wt", encoding="utf-8") if compressed
              else open(destination, "wt", encoding="utf-8"))
    with opener as out:
        for fields in _iter_rows(source, spec):
            if mapq_col >= 0 and int(fields[mapq_col]) < mapq_threshold:
                continue
            rows.append(fields)
            if len(rows) < block_size:
                continue
            kept, kept_length = _flush_rows(
                rows, rng, keep_probability, out, kept, kept_length,
                start_col, end_col, offset,
            )
            rows = []
        if rows:
            kept, kept_length = _flush_rows(
                rows, rng, keep_probability, out, kept, kept_length,
                start_col, end_col, offset,
            )

    return DownsampleResult(
        sample=sample or os.path.basename(source),
        build=build,
        coverage_target=float(coverage),
        coverage_achieved=kept_length / genome_size,
        n_fragments_total=n_total,
        n_fragments_kept=kept,
        mean_fragment_length=mean_length,
        genome_size=genome_size,
        seed=int(seed),
    )


def _flush_rows(
    rows: list[list[str]],
    rng: np.random.Generator,
    keep_probability: float,
    out: TextIO,
    kept: int,
    kept_length: int,
    start_col: int,
    end_col: int,
    offset: int,
) -> tuple[int, int]:
    """Write the rows whose draw falls below the threshold."""
    draws = rng.random(len(rows))
    for row, draw in zip(rows, draws):
        if draw < keep_probability:
            out.write("\t".join(row))
            out.write("\n")
            kept += 1
            kept_length += int(row[end_col]) - int(row[start_col]) + offset
    return kept, kept_length


def _downsample_parquet_file(
    source: str,
    destination: str,
    *,
    coverage: float,
    seed: int,
    build: str,
    sample: str,
    mapq_threshold: int,
    coordinate_system: str,
) -> DownsampleResult:
    """Write a downsampled copy of a Parquet fragment file.

    The Parquet path mirrors the text one: a measuring pass over the
    batches, then a writing pass that keeps whole rows and copies their
    columns verbatim.
    """
    import pyarrow as pa
    import pyarrow.parquet as pq

    genome_size = effective_genome_size(build)
    chrom_col, start_col, end_col, strand_col, mapq_col = _parquet_columns(
        source)
    offset = _length_offset(coordinate_system)
    parquet = pq.ParquetFile(source)

    n_total = 0
    total_length = 0
    for batch in parquet.iter_batches():
        frame = batch.to_pandas()
        lengths = (frame[end_col].to_numpy(dtype=np.int64)
                   - frame[start_col].to_numpy(dtype=np.int64) + offset)
        keep = np.ones(frame.shape[0], dtype=bool)
        if mapq_col:
            keep &= frame[mapq_col].to_numpy(dtype=np.int64) >= mapq_threshold
        n_total += int(keep.sum())
        total_length += int(lengths[keep].sum())
    if n_total == 0:
        raise ValueError(f"{source}: no fragment passed the mapq filter")
    mean_length = total_length / n_total

    target_count = coverage_to_fragment_count(coverage, genome_size,
                                              mean_length)
    keep_probability = min(1.0, target_count / n_total)
    rng = np.random.default_rng(seed)
    kept = 0
    kept_length = 0
    writer = pq.ParquetWriter(destination, parquet.schema_arrow)
    try:
        for batch in parquet.iter_batches():
            frame = batch.to_pandas()
            lengths = (frame[end_col].to_numpy(dtype=np.int64)
                       - frame[start_col].to_numpy(dtype=np.int64) + offset)
            eligible = np.ones(frame.shape[0], dtype=bool)
            if mapq_col:
                eligible &= (frame[mapq_col].to_numpy(dtype=np.int64)
                             >= mapq_threshold)
            draws = rng.random(frame.shape[0])
            mask = eligible & (draws < keep_probability)
            if not mask.any():
                continue
            writer.write_table(pa.Table.from_batches(
                [batch.filter(pa.array(mask))]))
            kept += int(mask.sum())
            kept_length += int(lengths[mask].sum())
    finally:
        writer.close()

    return DownsampleResult(
        sample=sample or os.path.basename(source),
        build=build,
        coverage_target=float(coverage),
        coverage_achieved=kept_length / genome_size,
        n_fragments_total=n_total,
        n_fragments_kept=kept,
        mean_fragment_length=mean_length,
        genome_size=genome_size,
        seed=int(seed),
    )


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--frag-file", required=True,
                        help="the fragment file to downsample")
    parser.add_argument("--out-dir", required=True,
                        help="where to write the downsampled copies")
    parser.add_argument("--coverage", type=float, nargs="+",
                        default=list(DEFAULT_COVERAGES),
                        help="the target coverages (default: 1.0 0.5 0.2 0.1)")
    parser.add_argument("--seed", type=int, default=0,
                        help="the seed; the same seed reproduces the same "
                             "subsets exactly")
    parser.add_argument("--build", default="hg38",
                        help="the genome build the fragments are on")
    parser.add_argument("--sample", default="",
                        help="the sample's name, recorded in the result")
    parser.add_argument("--mapq", type=int, default=0,
                        help="drop fragments below this mapping quality")
    parser.add_argument("--coordinate-system", default=ZERO_BASED_HALF_OPEN,
                        choices=[ZERO_BASED_HALF_OPEN, ONE_BASED_CLOSED],
                        help="how the fragment file counts its bases")
    parser.add_argument("--report", default=None,
                        help="where to write the JSON record of what was "
                             "achieved (default: <out-dir>/downsample.json)")
    args = parser.parse_args(argv)

    os.makedirs(args.out_dir, exist_ok=True)
    stem = os.path.basename(args.frag_file)
    for suffix in (".gz", ".bgz", ".tsv", ".bed"):
        if stem.endswith(suffix):
            stem = stem[: -len(suffix)]
            break
    results = []
    for coverage in args.coverage:
        destination = os.path.join(
            args.out_dir, f"{stem}.{coverage:g}x.bed.gz")
        result = downsample_fragment_file(
            args.frag_file,
            destination,
            coverage=coverage,
            seed=args.seed,
            build=args.build,
            sample=args.sample or stem,
            mapq_threshold=args.mapq,
            coordinate_system=args.coordinate_system,
        )
        results.append(result)
        print(
            f"[FRAGMA] {coverage:g}x -> {result.n_fragments_kept:,}/"
            f"{result.n_fragments_total:,} fragments "
            f"(achieved {result.coverage_achieved:.4f}x) -> {destination}",
            file=sys.stderr,
        )
    report = args.report or os.path.join(args.out_dir, "downsample.json")
    with open(report, "w", encoding="utf-8") as handle:
        json.dump([r.to_dict() for r in results], handle, indent=2,
                  sort_keys=True)
    print(f"[FRAGMA] wrote {report}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
