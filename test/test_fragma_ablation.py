"""Tests for the FRAGMA bisulfite-free fragmentomics backbone.

WHAT THIS FILE GUARDS AGAINST
-----------------------------
Three ways this pipeline can be wrong without ever raising an error,
each of which would shift every number in the ablation by one base or
drop half the signal:

**The reference is read with its line terminators.** A `.fai` records a
chromosome's length in *bases*, but the FASTA stores those bases one
per line. Reading the chromosome's bytes without dropping the newlines
shifts every base by the number of lines, so the CpG index is right
about the dinucleotides and wrong about where they are. `test_the_cpg_
index_uses_base_coordinates_not_file_offsets` pins the positions.

**The two strands are encoded differently from the way they are read.**
The chunk reader hands the accumulator a strand array, and if the two
disagree -- a boolean against a `+1 / -1` convention -- every
minus-strand fragment is silently dropped and the minus-strand CpGs
come out empty. `test_the_minus_strand_is_not_dropped` pins that a
minus-strand fragment is counted.

**The coordinate convention is assumed.** The fragment files are
0-based half-open; read as 1-based closed, every cut moves by one base
and nothing complains. `test_the_one_based_closed_conversion_...` and
its negative control pin the conversion and pin that the two readings
really do differ.

On top of those, the file checks what the plan asks for: the 11-nt
window's indexing on both strands and at both edges, the downsampler's
reproducibility, the patient-disjoint split (with a negative control,
so the check cannot pass by construction), and the rule that the
pipeline writes nothing under `results/`.

Run: python -m pytest test/test_fragma_ablation.py -v
"""
from __future__ import annotations

import gzip
import json
import os
import sys
from pathlib import Path

import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(_ROOT))

from src.fragma_ablation import cleavage_extractor as ce  # noqa: E402
from src.fragma_ablation import formats as fm  # noqa: E402
from src.fragma_ablation import downsample as ds  # noqa: E402
from src.fragma_ablation import splits as sp  # noqa: E402

#: The window's positions, in the order they are stored: -5 .. +5.
WINDOW_POSITIONS = list(range(-ce.WINDOW_RADIUS, ce.WINDOW_RADIUS + 1))


# --------------------------------------------------------------------------
# Fixtures
# --------------------------------------------------------------------------

def _write_reference(
    path: Path,
    sequences: dict[str, str],
    line_width: int = 10,
) -> str:
    """Write a FASTA and a matching `.fai`, and return the FASTA's path.

    The `.fai` is written here rather than with samtools so that the
    test controls the line width: a FASTA with one base per line is the
    case that breaks a reader that forgets to drop the terminators.
    """
    entries = []
    offset = 0
    with open(path, "w", encoding="utf-8") as handle:
        for name, seq in sequences.items():
            header = f">{name}\n"
            handle.write(header)
            offset += len(header)
            entries.append(
                (name, len(seq), offset, line_width, line_width + 1))
            for i in range(0, len(seq), line_width):
                handle.write(seq[i:i + line_width] + "\n")
            offset += len(seq) + -(-len(seq) // line_width)
    with open(str(path) + ".fai", "w", encoding="utf-8") as handle:
        for name, length, start, lb, lw in entries:
            handle.write(f"{name}\t{length}\t{start}\t{lb}\t{lw}\n")
    return str(path)


def _write_fragments(
    path: Path,
    rows: list[tuple],
    *,
    header: list[str] | None = None,
    gzipped: bool = True,
) -> str:
    """Write a fragment file and return its path.

    The five-column layout is ``chrom start end mapq strand``; the six
    column layout is ``chrom start end name mapq strand``, which is what
    ``bedtools bamtobed -bedpe`` writes and what the immunotherapy
    deposit carries.
    """
    opener = gzip.open if gzipped else open
    with opener(path, "wt", encoding="utf-8") as handle:
        if header is not None:
            handle.write("\t".join(header) + "\n")
        for row in rows:
            handle.write("\t".join(str(field) for field in row) + "\n")
    return str(path)


def _profile_at(
    profiles: dict,
    position: int,
    strand: int,
) -> np.ndarray:
    """The 11-nt count row of one CpG, or zeros when it is absent."""
    positions = profiles["position"]
    strands = profiles["strand"]
    for i in range(positions.size):
        if positions[i] == position and strands[i] == strand:
            return profiles["counts"][i]
    return np.zeros(ce.N_WINDOW_POSITIONS, dtype=np.int64)


def _window_positions(row: np.ndarray) -> dict[int, int]:
    """The window positions a count row has hits at.

    The counts are stored in the order -5 .. +5, so the index of a
    column is the window position plus the radius.
    """
    return {position: int(row[index])
            for index, position in enumerate(WINDOW_POSITIONS)
            if row[index]}


@pytest.fixture
def reference(tmp_path: Path) -> str:
    """A 220-base chromosome with two CpG sites, at 100 and at 150.

    Each site is a `CG` dyad, and the reverse complement of `CG` is
    `CG`, so each site has a cytosine on each strand: the + strand's
    at 100 and 150, the - strand's at 101 and 151.

    The reference is written with a ten-base line width, so a reader
    that keeps the newlines would place both CpGs twenty bases late.
    """
    seq = list("N" * 220)
    seq[100] = "C"
    seq[101] = "G"     # a CpG: + cytosine at 100, - cytosine at 101
    seq[150] = "C"
    seq[151] = "G"     # a CpG: + cytosine at 150, - cytosine at 151
    return _write_reference(tmp_path / "mini.fa", {"chr1": "".join(seq)})


# --------------------------------------------------------------------------
# 1. The CpG index
# --------------------------------------------------------------------------

def test_the_cpg_index_uses_base_coordinates_not_file_offsets(reference):
    """The CpGs are at the base coordinates, not shifted by the lines.

    This is the regression guard for the reader that kept the FASTA's
    line terminators: the two CpGs would be at 120 and 171 instead.
    """
    index = ce.build_cpg_index(reference, build="hg19")
    assert index.plus["chr1"].tolist() == [100, 150]
    assert index.minus["chr1"].tolist() == [101, 151]


def test_the_cpg_index_finds_both_orientations(reference):
    """One CpG site has a cytosine on each strand."""
    index = ce.build_cpg_index(reference, build="hg19")
    assert index.n_cpg_sites("chr1") == 2
    assert index.chromosomes == ("chr1",)


def test_the_two_strands_are_the_same_cpg_sites_seen_from_opposite_ends(
        reference):
    """The - strand index is the + strand index, shifted by one base.

    A CpG is a `CG` dyad and its reverse complement is `CG` as well, so
    the same site has a cytosine on each strand and the two cytosines
    are one base apart. The index therefore holds twice as many
    cytosines as there are sites, and the two arrays have the same
    length.
    """
    index = ce.build_cpg_index(reference, build="hg19")
    assert index.minus["chr1"].tolist() == (index.plus["chr1"] + 1).tolist()
    assert len(index.plus["chr1"]) == len(index.minus["chr1"])


def test_a_plus_strand_gc_is_not_a_cpg_on_either_strand(tmp_path):
    """A `GC` dinucleotide is not a CpG, and is not indexed as one.

    This is the regression guard for the index that took the C of a
    plus-strand `GC` as a minus-strand CpG. The reverse complement of
    `GC` is `GC` as well, so a plus-strand `GC` reads as a `GC` from
    both sides and there is no CpG anywhere in it. There are about four
    times as many `GC` dinucleotides in a human chromosome as there are
    CpGs, so that index measured cleavage at more than a million
    non-CpG dinucleotides on chr21 alone and missed every true
    minus-strand CpG.
    """
    seq = list("N" * 60)
    seq[20] = "G"
    seq[21] = "C"     # a GC: not a CpG on either strand
    seq[30] = "C"
    seq[31] = "G"     # a CpG
    ref = _write_reference(tmp_path / "gc.fa", {"chr1": "".join(seq)})
    index = ce.build_cpg_index(ref, build="hg19")
    assert index.plus["chr1"].tolist() == [30]
    assert index.minus["chr1"].tolist() == [31]


def test_the_cpg_index_refuses_a_chromosome_the_reference_does_not_have(
        reference):
    """A typo in ``--chrom`` is an error, not an empty result."""
    with pytest.raises(KeyError):
        ce.build_cpg_index(reference, build="hg19", chromosomes=["chrZ"])


# --------------------------------------------------------------------------
# 2. The window's indexing
# --------------------------------------------------------------------------

def test_the_window_is_centred_on_the_cytosine_on_the_plus_strand(
        reference, tmp_path):
    """A + strand fragment whose 5' end is the cytosine lands at position 0."""
    frag = _write_fragments(
        tmp_path / "s.frag.bed.gz",
        [("chr1", 100, 160, 60, "+")],
    )
    profiles = ce.extract_profiles(frag, reference, build="hg19")
    row = _profile_at(profiles, 100, 1)
    assert _window_positions(row) == {0: 1}


def test_the_window_is_centred_on_the_cytosine_on_the_minus_strand(
        reference, tmp_path):
    """A - strand fragment's 5' end is its last base, and lands at position 0.

    The fragment ends at 152, so its 5' end is base 151 -- the cytosine
    of the - strand CpG.
    """
    frag = _write_fragments(
        tmp_path / "s.frag.bed.gz",
        [("chr1", 120, 152, 60, "-")],
    )
    profiles = ce.extract_profiles(frag, reference, build="hg19")
    row = _profile_at(profiles, 151, -1)
    assert _window_positions(row) == {0: 1}


def test_the_mirrored_case_puts_the_upstream_base_at_minus_one(
        reference, tmp_path):
    """On the - strand, the base upstream of the cytosine is to the right.

    The - strand runs right to left, so the base immediately upstream of
    the cytosine at 151 is the base at 152. A cut there is at window
    position -1, and a cut at 150 is at position +1.
    """
    frag = _write_fragments(
        tmp_path / "s.frag.bed.gz",
        [("chr1", 152, 153, 60, "-"),    # 5' end at 152 -> position -1
         ("chr1", 150, 151, 60, "-")],   # 5' end at 150 -> position +1
    )
    profiles = ce.extract_profiles(frag, reference, build="hg19")
    row = _profile_at(profiles, 151, -1)
    assert _window_positions(row) == {-1: 1, 1: 1}


def test_the_window_edges_are_not_off_by_one(reference, tmp_path):
    """A cut exactly five bases away counts; six bases away does not."""
    rows = [
        ("chr1", 95, 160, 60, "+"),     # 5' end at 95  -> position -5
        ("chr1", 105, 160, 60, "+"),    # 5' end at 105 -> position +5
        ("chr1", 94, 160, 60, "+"),     # 5' end at 94  -> outside
        ("chr1", 106, 160, 60, "+"),    # 5' end at 106 -> outside
    ]
    frag = _write_fragments(tmp_path / "s.frag.bed.gz", rows)
    profiles = ce.extract_profiles(frag, reference, build="hg19")
    row = _profile_at(profiles, 100, 1)
    assert _window_positions(row) == {-5: 1, 5: 1}


def test_the_minus_strand_edges_are_not_off_by_one(reference, tmp_path):
    """The - strand's window runs the other way, and its edges with it."""
    rows = [
        ("chr1", 146, 152, 60, "-"),    # 5' end at 151 -> position 0
        ("chr1", 146, 147, 60, "-"),    # 5' end at 146 -> position +5
        ("chr1", 146, 157, 60, "-"),    # 5' end at 156 -> position -5
        ("chr1", 146, 158, 60, "-"),    # 5' end at 157 -> outside
    ]
    frag = _write_fragments(tmp_path / "s.frag.bed.gz", rows)
    profiles = ce.extract_profiles(frag, reference, build="hg19")
    row = _profile_at(profiles, 151, -1)
    assert _window_positions(row) == {0: 1, -5: 1, 5: 1}


def test_the_minus_strand_is_not_dropped(reference, tmp_path):
    """A - strand fragment is counted.

    The regression guard for the reader that encoded the strand as a
    boolean while the accumulator compared against -1: every - strand
    fragment was dropped, and the - strand CpGs came out empty.
    """
    frag = _write_fragments(
        tmp_path / "s.frag.bed.gz",
        [("chr1", 140, 151, 60, "-")],
    )
    profiles = ce.extract_profiles(frag, reference, build="hg19")
    assert profiles["strand"].tolist() == [-1]
    assert int(profiles["counts"].sum()) == 1


def test_each_cpg_counts_the_cuts_on_its_own_strand(reference, tmp_path):
    """A + strand fragment does not contribute to the - strand CpG."""
    frag = _write_fragments(
        tmp_path / "s.frag.bed.gz",
        # 5' end at 151: the - strand cytosine
        [("chr1", 151, 160, 60, "+")],
    )
    profiles = ce.extract_profiles(frag, reference, build="hg19")
    assert int(_profile_at(profiles, 151, -1).sum()) == 0
    assert int(_profile_at(profiles, 100, 1).sum()) == 0


# --------------------------------------------------------------------------
# 3. The coordinate convention
# --------------------------------------------------------------------------

def test_the_one_based_closed_conversion_reproduces_the_half_open_profiles(
        reference, tmp_path):
    """The same fragments, written 1-based closed, give the same profiles."""
    rows = [
        ("chr1", 100, 160, 60, "+"),
        ("chr1", 120, 152, 60, "-"),
        ("chr1", 140, 165, 60, "+"),
    ]
    half_open = _write_fragments(tmp_path / "half.bed.gz", rows)
    closed = _write_fragments(
        tmp_path / "closed.bed.gz",
        [(chrom, start + 1, end, mapq, strand)
         for chrom, start, end, mapq, strand in rows],
    )
    from_half = ce.extract_profiles(half_open, reference, build="hg19")
    from_closed = ce.extract_profiles(
        closed, reference, build="hg19",
        coordinate_system=ce.ONE_BASED_CLOSED,
    )
    assert from_half["position"].tolist() == from_closed["position"].tolist()
    assert from_half["strand"].tolist() == from_closed["strand"].tolist()
    assert from_half["counts"].tolist() == from_closed["counts"].tolist()


def test_the_coordinate_convention_is_not_interchangeable(reference, tmp_path):
    """Reading a 1-based closed file as 0-based half-open moves every cut.

    This is the negative control for the test above: it shows that the
    conversion is doing real work, so the agreement above is not the
    agreement of two readings that happen to coincide.
    """
    rows = [("chr1", 100, 160, 60, "+")]
    half_open = _write_fragments(tmp_path / "half.bed.gz", rows)
    closed = _write_fragments(
        tmp_path / "closed.bed.gz",
        [(chrom, start + 1, end, mapq, strand)
         for chrom, start, end, mapq, strand in rows],
    )
    from_half = ce.extract_profiles(half_open, reference, build="hg19")
    misread = ce.extract_profiles(closed, reference, build="hg19")
    assert _window_positions(_profile_at(from_half, 100, 1)) == {0: 1}
    assert _window_positions(_profile_at(misread, 100, 1)) == {1: 1}


def test_the_coordinate_conversion_is_explicit_about_unknown_systems():
    """An unknown convention raises rather than shifting everything by one."""
    with pytest.raises(ce.CoordinateSystemError):
        ce.normalise_coordinates(
            np.array([1]), np.array([2]), "zero-based-closed-ish",
        )


def test_a_fragment_starting_at_the_cytosine_and_one_ending_at_it_agree(
        reference, tmp_path):
    """The plan's own case, stated as this file states it.

    Under the 0-based half-open rule, a fragment that *starts* at a
    CpG's cytosine and a fragment whose *last base* is that cytosine
    both have the cytosine as their 5' end: one at the start of the
    interval, the other at the end of it. Each is counted at window
    position 0 of the CpG it belongs to, and the two intervals have the
    same length.

    The same file read as 1-based closed moves the + strand's cut one
    base to the left and leaves the - strand's cut where it is -- which
    is exactly why the convention has to be stated rather than assumed.
    """
    frag = _write_fragments(
        tmp_path / "s.frag.bed.gz",
        [("chr1", 100, 160, 60, "+"),    # starts at the + CpG's cytosine
         ("chr1", 91, 152, 60, "-")],    # ends at the - CpG's cytosine
    )
    profiles = ce.extract_profiles(frag, reference, build="hg19")
    assert _window_positions(_profile_at(profiles, 100, 1)) == {0: 1}
    assert _window_positions(_profile_at(profiles, 151, -1)) == {0: 1}

    # Read as 1-based closed: the + strand's start moves one base left,
    # the - strand's end does not move at all.
    misread = ce.extract_profiles(
        frag, reference, build="hg19", coordinate_system=ce.ONE_BASED_CLOSED,
    )
    assert _window_positions(_profile_at(misread, 100, 1)) == {-1: 1}
    assert _window_positions(_profile_at(misread, 151, -1)) == {0: 1}


# --------------------------------------------------------------------------
# 4. The reader's layouts
# --------------------------------------------------------------------------

def test_the_reader_accepts_the_five_column_layout(tmp_path):
    """The FinaleDB and SAUNA layout: five columns, no header."""
    spec = fm.detect_reader(
        _write_fragments(
            tmp_path / "s.frag.bed.gz",
            [("chr1", 100, 160, 60, "+")],
        )
    )
    assert spec.skiprows == 0
    assert spec.names == ("chrom", "start", "end", "mapq", "strand")


def test_the_reader_accepts_the_six_column_bed_layout(tmp_path):
    """The immunotherapy layout: six columns with a '#' header."""
    spec = fm.detect_reader(
        _write_fragments(
            tmp_path / "s.frag.bed.gz",
            [("chr1", 100, 160, ".", 60, "+")],
            header=["#chrom", "start", "end", "name", "mapq", "strand"],
        )
    )
    assert spec.skiprows == 1
    assert spec.names == ("chrom", "start", "end", "mapq", "strand")


def test_the_reader_skips_the_header_row(tmp_path):
    """The header is not read as a fragment."""
    frag = _write_fragments(
        tmp_path / "s.frag.bed.gz",
        [("chr1", 100, 160, ".", 60, "+")],
        header=["#chrom", "start", "end", "name", "mapq", "strand"],
    )
    chunks = list(ce.iter_fragment_chunks(frag))
    assert sum(chunk["codes"].size for chunk in chunks) == 1


def test_a_header_without_a_hash_is_skipped(tmp_path):
    """A header row is skipped whether or not it carries a '#'.

    The header is recognised by its column names as well as by its
    leading '#'. Read as data, a header dies with an opaque error
    about a column called ``start`` -- and the module's docstring
    promises that a header is recognised either way.
    """
    frag = _write_fragments(
        tmp_path / "s.frag.bed.gz",
        [("chr1", 100, 160, ".", 60, "+")],
        header=["chrom", "start", "end", "name", "mapq", "strand"],
    )
    spec = fm.detect_reader(frag)
    assert spec.skiprows == 1
    assert spec.names == ("chrom", "start", "end", "mapq", "strand")
    chunks = list(ce.iter_fragment_chunks(frag))
    assert sum(chunk["codes"].size for chunk in chunks) == 1
    assert int(chunks[0]["start"][0]) == 100


def test_the_reader_accepts_a_bgzip_named_file(tmp_path):
    """The SAUNA deposit's ``.bgz`` extension is gzip, whatever it is
    called."""
    frag = _write_fragments(
        tmp_path / "s.frag.tsv.bgz",
        [("chr1", 100, 160, 40, "+")],
    )
    assert fm.is_gzip(frag)
    chunks = list(ce.iter_fragment_chunks(frag))
    assert sum(chunk["codes"].size for chunk in chunks) == 1


def test_the_reader_drops_fragments_below_the_mapq_threshold(tmp_path):
    """The mapq filter is applied, and it is applied to the right column."""
    frag = _write_fragments(
        tmp_path / "s.frag.bed.gz",
        [("chr1", 100, 160, 60, "+"),
         ("chr1", 200, 260, 5, "+")],
    )
    chunks = list(ce.iter_fragment_chunks(frag, mapq_threshold=30))
    assert sum(chunk["codes"].size for chunk in chunks) == 1


def test_the_reader_rejects_a_file_without_a_strand_column(tmp_path):
    """A file with no strand column is an error, not a silent zero."""
    frag = _write_fragments(
        tmp_path / "s.frag.bed.gz",
        [("chr1", 100, 160, 60)],
    )
    with pytest.raises(ValueError):
        fm.detect_reader(frag)


def _write_parquet(path: Path, rows: list[tuple]) -> str:
    """Write a Parquet fragment table and return its path."""
    pa = pytest.importorskip("pyarrow")
    import pyarrow.parquet as pq

    table = pa.table({
        "chrom": [row[0] for row in rows],
        "start": [row[1] for row in rows],
        "end": [row[2] for row in rows],
        "mapq": [row[3] for row in rows],
        "strand": [row[4] for row in rows],
    })
    pq.write_table(table, path)
    return str(path)


def _write_bam(path: Path, rows: list[tuple], length: int = 220) -> str:
    """Write a fragment BAM and return its path.

    Every row becomes a read pair at the same coordinates, one mate
    forward and one reverse -- the layout
    ``scripts/finaleme_bam_from_frag.py`` writes for FinaleMe. The
    pair therefore carries the fragment's two ends, one on each strand.
    """
    pysam = pytest.importorskip("pysam")

    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": length}],
    }
    with pysam.AlignmentFile(path, "wb", header=header) as bam:
        for index, row in enumerate(rows):
            start, end, mapq = row[1], row[2], row[3]
            span = end - start
            for flag in (99, 147):
                read = pysam.AlignedSegment()
                read.query_name = f"frag{index}"
                read.flag = flag
                read.reference_id = 0
                read.reference_start = start
                read.mapping_quality = mapq
                read.cigartuples = [(0, span)]
                read.query_sequence = "A" * span
                read.query_qualities = [40] * span
                read.next_reference_id = 0
                read.next_reference_start = start
                read.template_length = span if flag == 99 else -span
                bam.write(read)
    return str(path)


def test_the_reader_accepts_a_parquet_fragment_table_and_a_bam(
    reference, tmp_path
):
    """A Parquet table and a BAM each give the profile they should.

    The audit's R6 records that there is no Parquet on disk today and no
    Parquet reader in the repository. The reader exists here so that a
    fragment table in that format needs no new code path -- and it has
    to agree with the text path exactly, or the format would be a
    silent source of a different answer.

    A BAM is read differently, and the difference is the point of the
    test: a BAM holds both mates of a fragment and each mate
    contributes its own 5' end, so a BAM counts the fragment's *two*
    ends, while a text file lists one row per fragment and counts the
    one end that row records. The BAM is therefore compared against
    the text file that lists the same fragment on both strands -- the
    comparison that says the two readers agree, rather than the one
    that hides the difference behind a row that was never there.
    """
    rows = [("chr1", 100, 160, 60, "+"), ("chr1", 91, 152, 60, "-")]
    parquet = _write_parquet(tmp_path / "s.frag.parquet", rows)
    text = _write_fragments(tmp_path / "s.frag.bed.gz", rows)
    from_parquet = ce.extract_profiles(parquet, reference, build="hg19")
    from_text = ce.extract_profiles(text, reference, build="hg19")
    assert from_parquet["position"].tolist() == from_text["position"].tolist()
    assert from_parquet["strand"].tolist() == from_text["strand"].tolist()
    assert from_parquet["counts"].tolist() == from_text["counts"].tolist()

    # One fragment, written as a read pair.
    bam = _write_bam(tmp_path / "s.frag.bam", [("chr1", 95, 105, 60, "+")])
    from_bam = ce.extract_profiles(bam, reference, build="hg19")
    both_strands = _write_fragments(
        tmp_path / "both.bed.gz",
        [("chr1", 95, 105, 60, "+"), ("chr1", 95, 105, 60, "-")],
    )
    from_both = ce.extract_profiles(both_strands, reference, build="hg19")
    assert from_bam["position"].tolist() == from_both["position"].tolist()
    assert from_bam["strand"].tolist() == from_both["strand"].tolist()
    assert from_bam["counts"].tolist() == from_both["counts"].tolist()

    # The two ends are the fragment's two ends: the forward mate cuts
    # at the left base on the + strand, the reverse mate at the right
    # base on the - strand. The CpGs sit at 100/101 and 150/151.
    assert from_bam["n_fragments"] == 2
    assert _window_positions(_profile_at(from_bam, 100, 1)) == {-5: 1}
    assert _window_positions(_profile_at(from_bam, 101, -1)) == {-3: 1}

    # A BAM is read in pysam's own 0-based half-open coordinates, so
    # asking for the one-based closed convention on one is an error
    # rather than a shift of every base by one.
    with pytest.raises(ce.CoordinateSystemError):
        ce.extract_profiles(
            bam, reference, build="hg19",
            coordinate_system=ce.ONE_BASED_CLOSED,
        )


def test_the_parquet_downsampler_keeps_whole_rows(tmp_path):
    """A Parquet file is downsampled into a Parquet file, row for row."""
    pytest.importorskip("pyarrow")
    import pyarrow.parquet as pq

    rows = [("chr1", 1000 * i, 1000 * i + 166, 60, "+")
            for i in range(2_000)]
    source = _write_parquet(tmp_path / "s.frag.parquet", rows)
    destination = tmp_path / "small.parquet"
    result = ds.downsample_fragment_file(
        source, str(destination), coverage=0.00005, seed=4, build="hg38",
    )
    kept = pq.read_table(destination).to_pandas()
    assert len(kept) == result.n_fragments_kept
    # every kept row is one of the original rows, untruncated
    originals = {(start, end) for _c, start, end, _m, _s in rows}
    assert all((start, end) in originals
               for start, end in zip(kept["start"].to_numpy(),
                                    kept["end"].to_numpy()))


# --------------------------------------------------------------------------
# 5. The downsampler
# --------------------------------------------------------------------------

def _synthetic_fragments(n: int = 200_000, length: int = 166):
    """A block of fragment intervals, spread over one chromosome."""
    start = np.arange(n, dtype=np.int64) * 1000
    return start, start + length


def test_the_coverage_arithmetic_converts_a_target_into_a_fragment_count():
    """One times coverage is the genome's worth of base pairs."""
    genome = ds.effective_genome_size("hg38")
    assert ds.coverage_to_fragment_count(1.0, genome, 166.0) == 18_604_035
    assert ds.coverage_to_fragment_count(0.1, genome, 166.0) == 1_860_404


def test_the_coverage_arithmetic_rejects_a_nonsense_target():
    """A coverage of zero or a length of zero is an error, not a division."""
    with pytest.raises(ValueError):
        ds.coverage_to_fragment_count(0.0, 1000, 166.0)
    with pytest.raises(ValueError):
        ds.coverage_to_fragment_count(1.0, 1000, 0.0)


def test_the_same_seed_reproduces_the_same_fragments():
    """The same seed returns the same set, exactly."""
    n = 100_000
    first = ds.subsample_indices(n, 0.25, seed=7)
    second = ds.subsample_indices(n, 0.25, seed=7)
    assert first.tolist() == second.tolist()
    assert first.size == pytest.approx(25_000, rel=0.02)


def test_a_different_seed_gives_a_different_subset():
    """A different seed is a different draw, not the same one relabelled."""
    n = 100_000
    first = ds.subsample_indices(n, 0.25, seed=7)
    second = ds.subsample_indices(n, 0.25, seed=8)
    assert first.tolist() != second.tolist()
    overlap = np.intersect1d(first, second).size
    assert overlap < first.size * 0.8


def test_the_depths_are_nested():
    """The 0.1x selection is inside the 0.5x one, at the same seed.

    The depth-decay curve compares nested samples, so it measures the
    effect of depth rather than the noise of four different draws.
    """
    n = 100_000
    shallow = ds.subsample_indices(n, 0.1, seed=3)
    deep = ds.subsample_indices(n, 0.5, seed=3)
    assert set(shallow.tolist()) <= set(deep.tolist())


def test_the_subsample_does_not_depend_on_the_block_size():
    """The block size is a memory choice, not part of the result."""
    n = 50_000
    one_block = ds.subsample_indices(n, 0.3, seed=11, block_size=n)
    many = ds.subsample_indices(n, 0.3, seed=11, block_size=997)
    assert one_block.tolist() == many.tolist()


def test_the_achieved_coverage_is_reported_and_close_to_the_target():
    """A requested coverage is reached, and what was reached is recorded."""
    start, end = _synthetic_fragments()
    genome = ds.effective_genome_size("hg38")
    observed = float((end - start).sum()) / genome
    target = observed * 0.5
    indices, result = ds.downsample_arrays(
        start, end, coverage=target, seed=5, build="hg38", sample="S1",
    )
    assert result.coverage_target == pytest.approx(target)
    assert result.coverage_achieved == pytest.approx(target, rel=0.03)
    assert result.n_fragments_kept == indices.size
    assert result.n_fragments_total == start.size


def test_a_coverage_above_the_file_s_own_is_reported_as_not_reached():
    """A target the file cannot supply is reported as not reached.

    The achieved coverage is what the file actually has, and the report
    says so: a reader never has to infer it.
    """
    start, end = _synthetic_fragments(n=1_000)
    genome = ds.effective_genome_size("hg38")
    observed = float((end - start).sum()) / genome
    indices, result = ds.downsample_arrays(
        start, end, coverage=observed * 10, seed=5, build="hg38",
    )
    assert result.n_fragments_kept == start.size
    assert result.coverage_achieved == pytest.approx(observed)
    assert result.coverage_achieved < result.coverage_target


def test_the_downsample_is_fragment_level(tmp_path):
    """Whole fragments are kept or dropped; none is truncated."""
    rows = [("chr1", 1000 * i, 1000 * i + 166, 60, "+") for i in range(2_000)]
    source = _write_fragments(tmp_path / "s.frag.bed.gz", rows)
    destination = tmp_path / "small.bed.gz"
    result = ds.downsample_fragment_file(
        source, str(destination), coverage=0.00005, seed=4, build="hg38",
    )
    assert destination.exists()
    with gzip.open(destination, "rt", encoding="utf-8") as handle:
        kept = [line.rstrip("\n") for line in handle]
    original = {f"{chrom}\t{start}\t{end}\t60\t+"
                for chrom, start, end, _, _ in rows}
    assert set(kept) <= original
    assert len(kept) == len(set(kept)) == result.n_fragments_kept
    assert result.coverage_achieved > 0


def test_the_downsampler_reads_a_header_the_extractor_reads(tmp_path):
    """The two readers of one file agree, header or no header.

    The extractor and the downsampler read the same file, and the
    point of the shared format module is that they cannot read it two
    different ways. A header written without its leading '#' is a
    header: the extractor skips it, and so must the downsampler.
    """
    rows = [("chr1", 1000 * i, 1000 * i + 166, 60, "+") for i in range(200)]
    for header in (None, ["chrom", "start", "end", "mapq", "strand"]):
        source = _write_fragments(
            tmp_path / "s.frag.bed.gz", rows, header=header)
        # the extractor reads the rows
        chunks = list(ce.iter_fragment_chunks(source))
        assert sum(chunk["codes"].size for chunk in chunks) == len(rows)
        # and so must the downsampler
        destination = tmp_path / "small.bed.gz"
        result = ds.downsample_fragment_file(
            source, str(destination), coverage=0.00005, seed=4, build="hg38",
        )
        assert result.n_fragments_total == len(rows)
        with gzip.open(destination, "rt", encoding="utf-8") as handle:
            kept = [line for line in handle if not line.startswith("chrom")]
        assert len(kept) == result.n_fragments_kept


def test_the_downsampled_file_is_reproducible(tmp_path):
    """The same seed writes the same file, byte for byte."""
    rows = [("chr1", 1000 * i, 1000 * i + 166, 60, "+") for i in range(2_000)]
    source = _write_fragments(tmp_path / "s.frag.bed.gz", rows)
    first = tmp_path / "a.bed.gz"
    second = tmp_path / "b.bed.gz"
    ds.downsample_fragment_file(source, str(first), coverage=0.00005, seed=9,
                                build="hg38")
    ds.downsample_fragment_file(source, str(second), coverage=0.00005, seed=9,
                                build="hg38")
    # The gzip container itself carries the file name and the
    # modification time, so the comparison is on the content.
    with gzip.open(first, "rb") as handle:
        first_content = handle.read()
    with gzip.open(second, "rb") as handle:
        second_content = handle.read()
    assert first_content == second_content


def test_an_unknown_build_is_an_error():
    """A build with no effective genome size is refused, not guessed."""
    with pytest.raises(ds.UnknownGenomeBuildError):
        ds.effective_genome_size("hg17")


# --------------------------------------------------------------------------
# 6. The splits
# --------------------------------------------------------------------------

def test_the_patient_id_is_derived_from_the_draw_suffix():
    """The two id conventions in the repositories, and the third."""
    assert sp.patient_id("CGPLLU13_D28") == "CGPLLU13"
    assert sp.patient_id("CGPLLU13_D5") == "CGPLLU13"
    assert sp.patient_id("CGPLLU13_D91") == "CGPLLU13"
    assert sp.patient_id("CGPLLU13_D-2") == "CGPLLU13"
    assert sp.patient_id("CCF03230-01-001") == "CCF03230"
    assert sp.patient_id("CCF03230-02-001") == "CCF03230"
    # A Jiang id carries no draw suffix: one sample, one patient.
    assert sp.patient_id("JiangSample001") == "JiangSample001"


def test_the_draws_of_one_patient_land_together():
    """Every draw of a patient maps to the same patient id."""
    patients = sp.patient_ids(
        ["CGPLLU13_D28", "CGPLLU13_D5", "CGPLLU13_D91", "CGPLLU13_D-2",
         "CCF03230-01-001", "CCF03230-02-001"],
    )
    assert patients["CGPLLU13_D28"] == patients["CGPLLU13_D5"]
    assert patients["CGPLLU13_D28"] == patients["CGPLLU13_D-2"]
    assert patients["CCF03230-01-001"] == patients["CCF03230-02-001"]
    assert patients["CGPLLU13_D28"] != patients["CCF03230-01-001"]


def test_the_patient_disjoint_split_holds_no_sample_twice():
    """Every sample is in exactly one partition."""
    samples = [f"CGPLLU{i:02d}_D{d}" for i in range(20) for d in (5, 28)]
    patients = sp.patient_ids(samples)
    splits = sp.patient_disjoint_split(samples, patients, seed=1)
    every = [sid for name in sp.SPLIT_NAMES for sid in splits[name]]
    assert sorted(every) == sorted(samples)
    assert len(every) == len(set(every))


def test_the_patient_disjoint_split_holds_no_patient_twice():
    """No patient is split across the partitions.

    This is the check the audit's R1 is about: a patient whose second
    draw sits in the training set while the first sits in the test set
    makes the held-out number optimistic.
    """
    samples = [f"CGPLLU{i:02d}_D{d}" for i in range(20) for d in (5, 28)]
    patients = sp.patient_ids(samples)
    splits = sp.patient_disjoint_split(samples, patients, seed=1)
    report = sp.check_split_integrity(splits, patients)
    assert report.ok, report.failures()
    assert not report.patient_overlaps
    assert not report.sample_overlaps


def test_a_patient_on_both_sides_fails_the_check():
    """The negative control: the check can fail.

    A guard that cannot fail is not a guard, so the split is
    deliberately broken here and the check has to notice.
    """
    samples = [f"CGPLLU{i:02d}_D{d}" for i in range(20) for d in (5, 28)]
    patients = sp.patient_ids(samples)
    splits = sp.patient_disjoint_split(samples, patients, seed=1)
    # Move one draw of a patient into the test split.
    victim = splits["train"][0]
    assert patients[victim] in {patients[s] for s in splits["train"]}
    splits["test"] = sorted(splits["test"] + [victim])
    report = sp.check_split_integrity(splits, patients)
    assert not report.ok
    assert report.patient_overlaps
    with pytest.raises(sp.SplitIntegrityError):
        sp.assert_split_integrity(splits, patients)


def test_a_sample_in_two_splits_fails_the_check():
    """The bookkeeping leak is caught too, not only the patient leak."""
    splits = {"train": ["a", "b"], "val": ["c"], "test": ["a"]}
    report = sp.check_split_integrity(
        splits, {"a": "p1", "b": "p2", "c": "p3"})
    assert not report.ok
    assert report.sample_overlaps


def test_the_split_reports_how_the_cohorts_are_distributed():
    """The cohorts are counted per split, so a missing cohort is visible."""
    samples = [f"CGPLLU{i:02d}_D5" for i in range(10)]
    samples += [f"CCF{i:05d}-01-001" for i in range(10)]
    patients = sp.patient_ids(samples)
    cohorts = {sid: ("cristiano" if sid.startswith("CGPLLU") else "phts")
               for sid in samples}
    splits = sp.patient_disjoint_split(samples, patients, seed=2)
    report = sp.check_split_integrity(splits, patients, cohorts=cohorts)
    assert report.ok
    for name in sp.SPLIT_NAMES:
        assert set(report.cohort_counts[name]) == {"cristiano", "phts"}


def test_the_split_is_reproducible():
    """The same seed gives the same split."""
    samples = [f"CGPLLU{i:02d}_D{d}" for i in range(20) for d in (5, 28)]
    patients = sp.patient_ids(samples)
    first = sp.patient_disjoint_split(samples, patients, seed=3)
    second = sp.patient_disjoint_split(samples, patients, seed=3)
    assert first == second


def test_the_profiles_file_loads_without_pickling(reference, tmp_path):
    """The ``.npz`` output loads with numpy's default call.

    ``numpy.load`` refuses an object array unless the caller passes
    ``allow_pickle=True``. A file that needs that flag cannot be read
    by the default call, which is the call a consumer writes.
    """
    frag = _write_fragments(
        tmp_path / "s.frag.bed.gz",
        [("chr1", 100, 160, 60, "+"), ("chr1", 91, 152, 60, "-")],
    )
    out_npz = tmp_path / "profiles.npz"
    profiles = ce.extract_profiles(frag, reference, build="hg19")
    ce.write_profiles(str(out_npz), profiles)
    with np.load(out_npz) as loaded:
        assert loaded["position"].tolist() == profiles["position"].tolist()
        assert loaded["counts"].tolist() == profiles["counts"].tolist()
        assert loaded["chromosomes"].tolist() == ["chr1"]
        metadata = json.loads(str(loaded["metadata"]))
    assert metadata["build"] == "hg19"
    assert metadata["window_positions"] == ce.N_WINDOW_POSITIONS
    assert metadata["n_fragments"] == 2


# --------------------------------------------------------------------------
# 7. The pipeline writes nothing under results/
# --------------------------------------------------------------------------

def test_the_pipeline_writes_nothing_under_results(tmp_path, reference):
    """Running the pipeline leaves the repository's results directory alone.

    The rule the repository follows is that a synthetic or scratch run
    never lands in `results/`, where the real artefacts live. The
    Phase 3 smoke test extends this to its own fixtures; the guard
    starts here, with the Phase 2 pipeline.
    """
    results = _ROOT / "results"
    before = _snapshot(results)

    frag = _write_fragments(
        tmp_path / "s.frag.bed.gz",
        [("chr1", 1000 * i, 1000 * i + 166, 60, "+") for i in range(500)],
    )
    out_npz = tmp_path / "profiles.npz"
    profiles = ce.extract_profiles(frag, reference, build="hg19")
    ce.write_profiles(str(out_npz), profiles)
    ds.downsample_fragment_file(frag, str(tmp_path / "small.bed.gz"),
                                coverage=0.00005, seed=1, build="hg38")

    assert _snapshot(results) == before


def _snapshot(directory: Path) -> list[tuple[str, int, float]]:
    """A directory's files, with their sizes and modification times."""
    if not directory.exists():
        return []
    return sorted(
        (str(path.relative_to(directory)), path.stat().st_size,
         path.stat().st_mtime)
        for path in directory.rglob("*") if path.is_file()
    )


def test_the_smoke_marker_never_appears_under_results():
    """No artefact under `results/` carries a smoke-test marker.

    The Phase 3 smoke test writes synthetic numbers, and a synthetic
    number that reaches a results file would be read as a real one. The
    marker is the thing a reader would look for, so the rule is that it
    never appears there.
    """
    results = _ROOT / "results"
    if not results.exists():
        pytest.skip("no results directory in this checkout")
    offenders = []
    for path in results.rglob("*"):
        if not path.is_file() or path.suffix in (".png", ".pkl", ".npy",
                                                  ".h5", ".npz", ".gz"):
            continue
        try:
            text = path.read_text(encoding="utf-8")
        except (UnicodeDecodeError, OSError):
            continue
        if "smoke_test" in text or "SMOKE_TEST" in text:
            offenders.append(str(path.relative_to(results)))
    assert not offenders, (
        f"a smoke-test artefact is under results/: {offenders}")


# --------------------------------------------------------------------------
# 8. The encoders, the ablation runner and the figures
# --------------------------------------------------------------------------

def _torch():
    """The real torch, or skip."""
    torch = pytest.importorskip("torch")
    if getattr(torch, "__deepcheck_stub__", False) or getattr(
            torch, "__deepcatch_stub__", False):
        pytest.skip("the deep-learning extra is not installed")
    return torch


@pytest.fixture
def encoder_fixture():
    """A small synthetic CpG set: the profile, the bases, the target."""
    rng = np.random.default_rng(0)
    n_rows, n_cpgs = 200, 30
    cleavage = rng.poisson(4.0, size=(n_rows, n_cpgs, 11)).astype(float)
    sequence = rng.integers(0, 4, size=(n_rows, n_cpgs, 11))
    target = (0.5 + 0.1 * cleavage[:, :, 5]
              + rng.normal(scale=0.02, size=(n_rows, n_cpgs)))
    return cleavage, sequence, target


def test_both_encoders_build_and_predict(encoder_fixture):
    """Both encoders map the window to a score and a latent."""
    torch = _torch()
    from src.fragma_ablation import encoder as fe

    cleavage, sequence, target = encoder_fixture
    flat_cleavage = cleavage.reshape(-1, 11)
    flat_sequence = sequence.reshape(-1, 11)
    for name in ("cnn", "attention"):
        model = fe.build_encoder(fe.FRAGMAEncoderConfig(encoder=name))
        model.eval()
        score, latent = model(
            torch.tensor(flat_cleavage[:32], dtype=torch.float32),
            torch.tensor(flat_sequence[:32], dtype=torch.float32))
        assert score.shape == (32,)
        assert latent.shape == (32, fe.FRAGMAEncoderConfig().latent_dim)


def test_the_standardisation_is_fitted_on_the_training_split(encoder_fixture):
    """The profile's statistics come from the training rows only.

    A statistic computed over every sample would leak the test set
    into the input, which is the discipline the repository's
    pretrainer already follows.
    """
    _torch()
    from src.fragma_ablation import encoder as fe

    cleavage, sequence, target = encoder_fixture
    flat_cleavage = cleavage.reshape(-1, 11)
    flat_sequence = sequence.reshape(-1, 11)
    flat_target = target.reshape(-1)
    trainer = fe.FRAGMATrainer(fe.TrainerConfig(epochs=1, device="cpu"))
    trainer.fit(flat_cleavage, flat_sequence, flat_target,
                train_idx=np.arange(100))
    expected = flat_cleavage[:100].mean(axis=0)
    assert np.allclose(trainer.standardisation.mean, expected)
    # and the held-out rows were not part of it
    assert not np.allclose(trainer.standardisation.mean,
                           flat_cleavage.mean(axis=0))


def test_the_encoder_checkpoint_uses_the_repository_s_shape(tmp_path):
    """The checkpoint carries the keys the repository's own loops read."""
    torch = _torch()
    from src.fragma_ablation import encoder as fe

    rng = np.random.default_rng(1)
    cleavage = rng.poisson(4.0, size=(80, 11)).astype(float)
    sequence = rng.integers(0, 4, size=(80, 11))
    target = rng.normal(size=80)
    trainer = fe.FRAGMATrainer(fe.TrainerConfig(epochs=1, device="cpu"))
    trainer.fit(cleavage, sequence, target)
    path = str(tmp_path / "fragma_cnn.pt")
    trainer.save_checkpoint(path)
    checkpoint = torch.load(path, map_location="cpu")
    for key in ("encoder_state_dict", "classifier_state_dict", "config"):
        assert key in checkpoint
    other = fe.FRAGMATrainer(fe.TrainerConfig(epochs=1, device="cpu"))
    assert other.load_checkpoint(path)
    assert np.allclose(other.predict(cleavage, sequence),
                       trainer.predict(cleavage, sequence))


def test_the_mixed_precision_falls_back_on_a_cpu_machine(encoder_fixture):
    """The amp path runs on CPU, and it can be turned off."""
    torch = _torch()
    from src.fragma_ablation import encoder as fe

    cleavage, sequence, target = encoder_fixture
    flat_cleavage = cleavage.reshape(-1, 11)
    flat_sequence = sequence.reshape(-1, 11)
    flat_target = target.reshape(-1)
    trainer = fe.FRAGMATrainer(
        fe.TrainerConfig(epochs=1, device="cpu", amp=True))
    assert trainer._amp_enabled()
    assert trainer._amp_dtype() is torch.bfloat16
    history = trainer.fit(flat_cleavage, flat_sequence, flat_target)
    assert len(history["loss_history"]) == 1
    off = fe.FRAGMATrainer(
        fe.TrainerConfig(epochs=1, device="cpu", amp=False))
    assert not off._amp_enabled()
    off.fit(flat_cleavage, flat_sequence, flat_target)


def test_the_folds_are_patient_grouped():
    """No patient appears in two folds, and every patient is held out."""
    from src.fragma_ablation import run_ablation as ra

    patients = np.repeat(np.arange(10), 4)
    folds = ra._group_folds(patients, 5, seed=0)
    seen = set()
    for train_idx, test_idx in folds:
        held = set(patients[test_idx].tolist())
        assert not (held & set(patients[train_idx].tolist()))
        assert not (seen & held)
        seen |= held
    assert len(seen) == 10


def test_the_three_modes_are_scored_on_the_same_samples():
    """Every mode's out-of-fold vector covers every sample."""
    from src.fragma_ablation import run_ablation as ra

    inputs = ra.make_smoke_fixture(n_samples=20, n_cpgs=12, n_patients=10)
    folds = ra._group_folds(inputs.patients, 5, seed=0)
    fragma_channel = np.zeros(len(inputs.labels))
    for train_idx, test_idx in folds:
        fragma_channel[test_idx] = np.arange(len(test_idx), dtype=float)
    scores = {mode: np.zeros(len(inputs.labels)) for mode in ra.FUSION_MODES}
    for train_idx, test_idx in folds:
        fold = ra._score_modes(inputs, train_idx, test_idx, fragma_channel)
        for mode, values in fold.items():
            scores[mode][test_idx] = values
    for mode, values in scores.items():
        assert values.shape == (len(inputs.labels),)
        assert np.isfinite(values).all()


def test_a_depth_thins_the_counts_rather_than_scaling_them():
    """The depth simulation has to add the noise a lower depth brings.

    A plain multiplication is undone by the standardisation, so the
    depth axis of the ablation would come out flat. A Poisson thinning
    is what dropping a fraction of the fragments does to a count.
    """
    from src.fragma_ablation import run_ablation as ra

    inputs = ra.make_smoke_fixture(n_samples=8, n_cpgs=10, n_patients=4)
    thinned = ra._scaled_inputs(inputs, 0.1, seed=0)
    assert thinned.cleavage.mean() < inputs.cleavage.mean() * 0.5
    # and the surviving counts are not a multiple of the original ones
    assert not np.allclose(thinned.cleavage, inputs.cleavage * 0.1)


def test_the_smoke_test_is_reproducible_and_writes_nothing_under_results(
        tmp_path, encoder_fixture):
    """The smoke test's artefact goes to a scratch directory, and it is
    the same every time.

    The reproducibility is the point, and it is a regression guard for a
    defect that was in the pipeline for a release: the encoder's
    initial weights came out of the global generator, and nothing seeded
    it, so two runs of the same command on the same data gave different
    numbers -- the ablation's result was not reproducible from one run
    to the next, and the worker count was a field nothing read. The seed
    now covers the model as well as the training order, and the worker
    count changes the speed and not the numbers.
    """
    _torch()
    from src.fragma_ablation import encoder as fe
    from src.fragma_ablation import run_ablation as ra

    results = _ROOT / "results"
    before = _snapshot(results)
    out_dir = tmp_path / "smoke"
    code = ra.main(["--smoke-test", "--epochs", "1", "--seeds", "1",
                    "--folds", "2", "--out", str(out_dir)])
    assert code == 0
    assert (out_dir / "fragma_ablation.json").exists()
    assert _snapshot(results) == before
    artefact = json.loads((out_dir / "fragma_ablation.json").read_text())
    assert artefact["smoke_test"] is True

    # The same command again, into another scratch directory: the same
    # numbers.
    again_dir = tmp_path / "smoke_again"
    assert ra.main(["--smoke-test", "--epochs", "1", "--seeds", "1",
                     "--folds", "2", "--out", str(again_dir)]) == 0
    again = json.loads((again_dir / "fragma_ablation.json").read_text())
    assert again == artefact, (
        "two runs of the same smoke test gave different numbers: the "
        "encoder's initial weights are not coming from the seed")

    # And the worker count changes the speed, not the numbers.
    cleavage, sequence, target = encoder_fixture
    flat_cleavage = cleavage.reshape(-1, 11)
    flat_sequence = sequence.reshape(-1, 11)
    flat_target = target.reshape(-1)

    def train(workers):
        trainer = fe.FRAGMATrainer(
            fe.TrainerConfig(epochs=1, device="cpu", seed=5,
                             n_workers=workers))
        trainer.fit(flat_cleavage, flat_sequence, flat_target)
        return trainer.loss_history

    assert train(0) == train(2), (
        "the worker count changed the training result: the batch order "
        "must not depend on how the batches are fetched")


def test_the_figures_refuse_a_smoke_artefact(tmp_path):
    """A figure is never drawn from synthetic numbers."""
    _torch()
    from src.fragma_ablation import plot_results as pr

    path = tmp_path / "ablation.json"
    path.write_text(json.dumps({"smoke_test": True, "results": []}))
    with pytest.raises(ValueError):
        pr.load_ablation(str(path))


def test_the_depth_decay_figure_is_written(tmp_path):
    """The figure is drawn from a real-shaped artefact."""
    _torch()
    from src.fragma_ablation import plot_results as pr

    rows = []
    for depth in (1.0, 0.5, 0.2, 0.1):
        rows.append({
            "depth": depth,
            "encoder": "cnn",
            "auc_mean": {"full_multimodal": 0.9, "bisulfite_free_fragma": 0.85,
                         "no_methylation_baseline": 0.7},
            "per_seed": [{"full_multimodal": {"auc": 0.9, "pearson_r": 0.4},
                          "bisulfite_free_fragma": {"auc": 0.85,
                                                    "pearson_r": 0.3},
                          "no_methylation_baseline": {"auc": 0.7,
                                                     "pearson_r": 0.2}}],
        })
    path = tmp_path / "ablation.json"
    path.write_text(json.dumps({"results": rows}))
    out = pr.plot_depth_decay(str(path), str(tmp_path / pr.DEPTH_DECAY))
    assert os.path.getsize(out) > 0


def test_the_saliency_figure_marks_positions_zero_and_minus_one(tmp_path):
    """The two marked positions are the cytosine and its upstream base."""
    _torch()
    from src.fragma_ablation import plot_results as pr

    rng = np.random.default_rng(2)
    cleavage = rng.poisson(4.0, size=(50, 11)).astype(float)
    attribution = rng.normal(size=(50, 11))
    out = pr.plot_cleavage_saliency(
        cleavage, attribution, str(tmp_path / pr.SALIGNY))
    assert os.path.getsize(out) > 0
    assert pr.HIGHLIGHTED == (0, -1)


# --------------------------------------------------------------------------
# 9. The chromosome names, and the real-cohort driver
# --------------------------------------------------------------------------

def test_a_bare_chromosome_name_is_matched_onto_the_reference(tmp_path):
    """FinaleDB's hg19 files write "22"; the reference writes "chr22".

    Both conventions are in the wild -- the hg38 fragment files say
    "chr1" and the hg19 ones say "1" -- and a file read with the wrong
    convention is not obviously wrong: every fragment lands on an
    unknown contig and the profiles come out empty.
    """
    seq = list("N" * 60)
    seq[20] = "C"
    seq[21] = "G"
    ref = _write_reference(tmp_path / "mini.fa", {"chr1": "".join(seq)})
    frag = _write_fragments(
        tmp_path / "s.frag.bed.gz",
        # a + strand fragment whose 5' end is the cytosine, and a - strand
        # one whose 5' end is the cytosine of the same dyad read from
        # the other strand
        [("1", 20, 40, 60, "+"), ("1", 20, 22, 60, "-")],
    )
    profiles = ce.extract_profiles(frag, ref, build="hg19")
    assert profiles["position"].size == 2
    assert set(profiles["position"].tolist()) == {20, 21}


def test_the_repository_s_own_reader_also_maps_both_conventions(tmp_path):
    """The fragmentomics extractor must not read an hg19 file as empty.

    It reads the chromosome column against a fixed list of "chr"-prefixed
    names, so a bare-named file put every fragment on an unknown contig
    and the features came out empty rather than wrong.
    """
    sys.path.insert(0, str(_ROOT / "src"))
    from fragmentomics import finale_features

    frag = _write_fragments(
        tmp_path / "s.frag.bed.gz",
        [("1", 100, 200, 60, "+"), ("2", 100, 200, 60, "+")],
    )
    codes, start, end, mapq = next(
        finale_features.iter_fragments(frag))
    assert (codes >= 0).all()
    assert set(codes.tolist()) == {0, 1}
    assert start.tolist() == [100, 100]


def test_the_beta_summary_statistics_are_the_repositories_set():
    """The channel's summary is the repository's own set of statistics."""
    from src.fragma_ablation import real_cohort as rc

    betas = np.array([1.0, 1.0, 1.0, 0.7, 0.0, 0.0])
    stats = rc.summarise_betas(betas)
    assert stats.shape == (len(rc.BETA_STATISTICS),)
    assert stats[0] == pytest.approx(0.6167, abs=1e-3)   # the mean
    assert stats[1] == pytest.approx(0.85)                # the median
    assert stats[3] == pytest.approx(4 / 6)               # fraction > 0.5
    assert stats[4] == pytest.approx(3 / 6)               # fraction fully


def test_the_cohort_loader_joins_the_two_signals(tmp_path):
    """A sample is kept when a cleavage profile and a decoded beta meet.

    The join is on the CpG's cytosine, which is the position both
    files record: the decoded file's position is the + strand's
    cytosine, and so is the extractor's + strand row.
    """
    from src.fragma_ablation import real_cohort as rc

    cohort = tmp_path / "cohort"
    (cohort / "final_work").mkdir(parents=True)
    (cohort / "cohort_labels.tsv").write_text(
        "sample\tlabel\tdisease\nS1\t1\tColorectal cancer\n", encoding="utf-8")
    with gzip.open(cohort / "final_work" / "S1.decoded.txt.gz", "wt") as fh:
        fh.write("#chr\tstart\tend\tmethy_perc_predict\tmethy_count_predict\t"
                 "total_count_predict\tmethy_perc_obs\tmethy_count_obs\t"
                 "total_count_obs\n")
        fh.write("chr22\t100\t101\t100.0\t1\t1\t100.0\t1\t2\n")
        fh.write("chr22\t200\t201\t0.0\t0\t1\t0.0\t0\t1\n")
    profiles = tmp_path / "profiles"
    profiles.mkdir()
    np.savez(profiles / "S1.chr22.npz",
             chromosome_index=np.array([0, 0, 0]),
             position=np.array([100, 200, 300]),
             strand=np.array([1, 1, 1]),
             counts=np.ones((3, 11)))
    samples = rc.load_cohort(str(cohort), str(profiles), min_cpgs=2)
    assert len(samples) == 1
    sample = samples[0]
    assert sample.label == 1
    assert sample.positions.tolist() == [100, 200]
    assert sample.beta.tolist() == [1.0, 0.0]
    assert sample.n_observations.tolist() == [2, 1]


def test_the_depth_matched_cohort_caps_every_sample_at_the_same_count():
    """Every sample keeps the same number of CpGs, and the same loci.

    The plan's R7: the methylation channel is depth-matched, and a
    FRAGMA channel inherits the same obligation -- a profile's
    magnitude scales with depth, so an un-matched score is a depth
    detector. Two things have to hold. Every sample must end with
    *exactly* the cap (an integer stride leaves some samples a few
    rows short, and the count is what the match removes), and the
    channels must still describe the same loci, so the cleavage
    profile, the beta and the observation counts are sliced together.
    """
    from src.fragma_ablation import real_cohort as rc

    def sample(name, label, n):
        return rc.CohortSample(
            name=name, label=label, disease="Colorectal cancer",
            positions=np.arange(n, dtype=np.int64) * 10,
            profile=np.arange(n * 11, dtype=np.float64).reshape(n, 11),
            beta=np.linspace(0.0, 1.0, n), sequence=np.zeros((n, 11)),
            n_observations=np.arange(1, n + 1, dtype=np.float64),
            features=np.empty(0))

    samples = [sample("A", 1, 10), sample("B", 0, 4), sample("C", 1, 7)]
    capped = rc.depth_match_samples(samples)
    assert [int(s.beta.size) for s in capped] == [4, 4, 4]

    # The slices stay aligned: every row of the profile, the beta and
    # the observation count belongs to the same locus.
    for original, capped_sample in zip(samples, capped):
        for i in range(capped_sample.beta.size):
            locus = int(capped_sample.positions[i])
            j = int(np.where(original.positions == locus)[0][0])
            assert capped_sample.beta[i] == original.beta[j]
            assert (capped_sample.n_observations[i]
                    == original.n_observations[j])
            assert np.array_equal(capped_sample.profile[i],
                                  original.profile[j])
        assert capped_sample.beta.size == capped_sample.profile.shape[0]
        assert capped_sample.beta.size == capped_sample.n_observations.size

    # The retained loci span the sample's range rather than clustering
    # at one end: the first and the last are kept.
    assert capped[0].positions[0] == samples[0].positions[0]
    assert capped[0].positions[-1] == samples[0].positions[-1]
    # And they are distinct, so the cap is really the cap.
    assert len(set(capped[0].positions.tolist())) == 4


def test_a_constant_feature_is_no_information_not_a_degenerate_score():
    """A feature with no variance must read 0.5, not the estimator's artefact.

    The leave-one-out logistic on a constant feature learns only the
    class prior, and each fold's intercept then makes the score rank
    the samples by how many cases the training fold held. The result
    is a number that looks like a measurement (0.0, or 1.0, depending
    on the fold) and is not one at all. The depth-matched cohort
    produces exactly this feature -- every sample has the same
    matched-CpG count -- so the guard is what keeps the confound
    table's "no information" row honest.
    """
    from src.fragma_ablation import real_cohort as rc

    y = np.array([1] * 18 + [0] * 13)
    constant = np.full((31, 1), 416.0)
    assert rc.loo_logistic_auc(constant, y) == 0.5

    # A feature that does vary is scored normally.
    informative = np.arange(31, dtype=float).reshape(-1, 1)
    assert rc.loo_logistic_auc(informative, y) > 0.9
