"""The fragment-file formats this package reads.

Why this module exists
----------------------
Two modules need to know how a fragment file is laid out: the
extractor, which reads the coordinates, and the downsampler, which
copies whole rows. When each of them knew the layout on its own, the
two could disagree -- and a disagreement between "what the extractor
reads" and "what the downsampler copies" is a silent difference
between the file that is measured and the file that is trained on.

So the layouts live here, once, and both modules ask.

The layouts
-----------
Three text layouts are in the repositories, and they are told apart by
their columns:

- five columns, no header: ``chrom start end mapq strand`` (the
  FinaleDB and SAUNA deposits),
- six columns, with a header: ``#chrom start end name mapq strand``
  (the immunotherapy deposit, written by ``bedtools bamtobed -bedpe``),
- four columns, no header: ``chrom start end strand`` (a fragment table
  without a mapping quality).

A header is recognised by its leading ``#`` *or* by its columns not
parsing as numbers, so a header written without the hash is a header
and not a data row.

A Parquet table is read too: the audit's R6 records that there is no
Parquet on disk today and no Parquet reader in the repository, so the
reader exists here so that a fragment table in that format needs no new
code path.

A BAM is read as well. It is not a *layout* of columns but a container
of alignment records, so the format detection only has to recognise it
(the magic bytes ``BAM\\1``, which sit inside the BGZF compression) and
the extractor asks pysam for the records. The repository already
writes such a file -- ``scripts/finaleme_bam_from_frag.py`` turns a
fragment file into a BAM in which every fragment is a read pair at the
same coordinates, one mate forward and one reverse -- so a BAM is a
format this repository both reads and produces.

Compression is detected from the file's magic bytes rather than from
its name, because the repositories disagree about the extension: the
FinaleDB deposits use ``.bed.gz`` and the SAUNA deposit uses ``.bgz``
(bgzip, which is gzip-compatible but does not end in ``.gz``).
"""
from __future__ import annotations

import gzip
from dataclasses import dataclass
from typing import Iterator, Sequence

__all__ = [
    "ReaderSpec",
    "column_positions",
    "detect_reader",
    "is_bam",
    "is_gzip",
    "is_parquet",
    "iter_text_rows",
    "parquet_columns",
]


@dataclass(frozen=True)
class ReaderSpec:
    """How one fragment file is laid out on disk."""

    path: str
    compression: str | None
    skiprows: int
    usecols: tuple[int, ...]
    names: tuple[str, ...]

    @property
    def has_header(self) -> bool:
        """Does the file carry a header row?"""
        return self.skiprows > 0


def is_gzip(path: str) -> bool:
    """Is the file gzip-compressed?

    The magic bytes are checked rather than the file name, because the
    repositories disagree about the extension: the FinaleDB deposits
    use ``.bed.gz`` and the SAUNA deposit uses ``.bgz`` (bgzip, which is
    gzip-compatible but does not end in ``.gz``).
    """
    with open(path, "rb") as handle:
        return handle.read(2) == b"\x1f\x8b"


def is_parquet(path: str) -> bool:
    """Is the file a Parquet file?

    Parquet's magic bytes are ``PAR1`` at both ends of the file, so a
    four-byte read is enough to tell one from a text file.
    """
    with open(path, "rb") as handle:
        return handle.read(4) == b"PAR1"


def is_bam(path: str) -> bool:
    """Is the file a BAM file?

    A BAM file's magic bytes are ``BAM\\1``, but they sit *inside* the
    compression: a BAM on disk is a BGZF stream (gzip with an extra
    field), so the first bytes of the file are the gzip magic and the
    ``BAM\\1`` appears in the first decompressed block. An uncompressed
    BAM starts with the magic directly. Both are checked, because the
    BAMs this repository writes (through samtools, and through pysam)
    are BGZF while a hand-written one may not be.

    A SAM file starts with the text ``@HD`` and a text fragment file
    with a chromosome name, so neither is mistaken for a BAM.
    """
    with open(path, "rb") as handle:
        head = handle.read(4)
    if head == b"BAM\x01":
        return True
    if head[:2] != b"\x1f\x8b":
        return False
    with gzip.open(path, "rb") as handle:
        return handle.read(4) == b"BAM\x01"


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


def detect_reader(path: str) -> ReaderSpec:
    """Work out the file's compression, header and column layout.

    The header is skipped whenever the first row is one -- whether it
    is marked with a leading '#' or only by its column names -- because
    a header read as data dies with an opaque error about a column
    called ``start``.
    """
    import pandas as pd

    compression = "gzip" if is_gzip(path) else None
    head = pd.read_csv(path, sep="\t", header=None, nrows=1,
                       compression=compression, engine="c")
    if head.shape[0] == 0:
        raise ValueError(f"{path}: the fragment file is empty")
    fields = [str(value).strip() for value in head.iloc[0]]

    is_header = fields[0].startswith("#") or _looks_like_header(fields)
    skiprows = 1 if is_header else 0

    if is_header:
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
        if "mapq" not in lowered:
            raise ValueError(
                f"{path}: the header names {lowered!r} but no mapq column; "
                "the mapq filter needs one"
            )
        mapq_col = lowered.index("mapq")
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
    return ReaderSpec(
        path=path,
        compression=compression,
        skiprows=skiprows,
        usecols=tuple(usecols),
        names=tuple(names),
    )


def column_positions(spec: ReaderSpec) -> tuple[int, int, int]:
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


def parquet_columns(path: str) -> tuple[str, str, str, str, str]:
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


def iter_text_lines(path: str) -> Iterator[str]:
    """The lines of a (possibly compressed) text file."""
    if is_gzip(path):
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            for line in handle:
                yield line
    else:
        with open(path, "rt", encoding="utf-8") as handle:
            for line in handle:
                yield line


def iter_text_rows(path: str, spec: ReaderSpec) -> Iterator[list[str]]:
    """The tab-separated fields of every data row of a fragment file.

    The header is skipped by *count*, not by looking for a '#': the
    detected layout knows how many rows to drop, and a header written
    without the hash has to be dropped too. Skipping by the '#' alone
    would leave the extractor and the downsampler reading the same file
    two different ways, which is the one thing this module exists to
    prevent.
    """
    start_col, end_col, mapq_col = column_positions(spec)
    skipped = 0
    for line in iter_text_lines(path):
        if skipped < spec.skiprows:
            skipped += 1
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) <= max(start_col, end_col, mapq_col):
            continue
        yield fields
