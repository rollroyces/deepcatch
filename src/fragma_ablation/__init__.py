"""
FRAGMA-style bisulfite-free cfDNA fragmentomics.

This package is the engineering backbone of the FRAGMA ablation: it
turns raw cfDNA fragment files into the cleavage-to-methylation signal
that a bisulfite-free assay would use, and it does so reproducibly.

.. rubric:: Public API

**Cleavage extraction** (``fragma_ablation.cleavage_extractor``)
    - :func:`extract_profiles` — the cleavage profiles of one fragment
      file, with the wall-clock, throughput and peak-RSS measurements
      that make the speed claim checkable
    - :func:`build_cpg_index` — the CpG cytosines of a reference, per
      chromosome and per strand
    - :func:`iter_fragment_chunks` — a fragment file, read in chunks
    - :func:`normalise_coordinates` — the 0-based half-open / 1-based
      closed conversion, stated rather than assumed
    - :func:`write_profiles` — the profiles and their metadata, as one
      ``.npz``

**Depth downsampling** (``fragma_ablation.downsample``)
    - :func:`downsample_arrays` — a seeded fragment-level subsample of
      in-memory intervals
    - :func:`downsample_fragment_file` — a seeded, streaming copy of a
      fragment file at a target coverage
    - :func:`subsample_indices` — the indices of a uniform random
      subset
    - :func:`effective_genome_size` — the coverage arithmetic's
      constant, per build

**Splits** (``fragma_ablation.splits``)
    - :func:`patient_id` — the patient a sample id belongs to
    - :func:`patient_disjoint_split` — a train/val/test split in which
      no patient appears twice
    - :func:`check_split_integrity` — the check, as a report
    - :func:`assert_split_integrity` — the check, as an exception

.. rubric:: Conventions

The two conventions that would silently shift every number if they were
wrong are stated in the module docstrings and pinned by the tests:
fragment intervals are **0-based half-open**, and window position 0 is
**the cytosine of the CpG** with position -1 the base immediately
upstream of it *in that CpG's own orientation*.

.. rubric:: Not yet here

The encoders (:mod:`fragma_ablation.encoder`), the three-way fusion
ablation (:mod:`fragma_ablation.run_ablation`) and the figures
(:mod:`fragma_ablation.plot_results`) are the next phase. This package
is deliberately importable without PyTorch so that the extraction and
the depth arithmetic can be run, and tested, on a machine with no GPU.
"""

from .formats import (
    ReaderSpec,
    column_positions,
    detect_reader,
    is_gzip,
    is_parquet,
    iter_text_rows,
    parquet_columns,
)
from .cleavage_extractor import (
    CHUNK_ROWS,
    COORDINATE_SYSTEMS,
    CoordinateSystemError,
    CpGIndex,
    N_WINDOW_POSITIONS,
    ONE_BASED_CLOSED,
    WINDOW_RADIUS,
    ZERO_BASED_HALF_OPEN,
    build_cpg_index,
    clearance_profiles,
    extract_profiles,
    iter_fragment_chunks,
    normalise_coordinates,
    peak_rss_bytes,
    write_profiles,
)
from .downsample import (
    DEFAULT_COVERAGES,
    DownsampleResult,
    UnknownGenomeBuildError,
    coverage_to_fragment_count,
    downsample_arrays,
    downsample_fragment_file,
    effective_genome_size,
    subsample_indices,
)
from .splits import (
    PATIENT_ID_RULES,
    SPLIT_NAMES,
    SplitIntegrityError,
    SplitReport,
    assert_split_integrity,
    check_split_integrity,
    patient_disjoint_split,
    patient_id,
    patient_ids,
)

__all__ = [
    # File formats
    "ReaderSpec",
    "column_positions",
    "detect_reader",
    "is_gzip",
    "is_parquet",
    "iter_text_rows",
    "parquet_columns",
    # Cleavage extraction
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
    # Depth downsampling
    "DEFAULT_COVERAGES",
    "DownsampleResult",
    "UnknownGenomeBuildError",
    "coverage_to_fragment_count",
    "downsample_arrays",
    "downsample_fragment_file",
    "effective_genome_size",
    "subsample_indices",
    # Splits
    "PATIENT_ID_RULES",
    "SPLIT_NAMES",
    "SplitIntegrityError",
    "SplitReport",
    "assert_split_integrity",
    "check_split_integrity",
    "patient_disjoint_split",
    "patient_id",
    "patient_ids",
]
