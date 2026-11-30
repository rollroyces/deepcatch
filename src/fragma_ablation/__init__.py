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

**The encoders** (``fragma_ablation.encoder``)
    - :class:`FRAGMACNN` -- the 1-D convolutional baseline
    - :class:`FRAGMAAttention` -- the self-attention variant
    - :class:`FRAGMATrainer` -- the training loop, with mixed precision
      that falls back on a CPU-only machine

**The ablation** (``fragma_ablation.run_ablation``)
    - :func:`run_fusion_ablation` -- the three fusion modes at four
      depths with both encoders, under the patient-grouped protocol
    - :func:`assert_no_smoke_artefacts` -- the rule that a synthetic
      number never reaches ``results/``

**The figures** (``fragma_ablation.plot_results``)
    - :func:`plot_depth_decay` -- AUROC and Pearson r against depth
    - :func:`plot_cleavage_saliency` -- the profile and the
      attribution, with positions 0 and -1 marked

.. rubric:: Conventions

The two conventions that would silently shift every number if they were
wrong are stated in the module docstrings and pinned by the tests:
fragment intervals are **0-based half-open**, and window position 0 is
**the cytosine of the CpG** with position -1 the base immediately
upstream of it *in that CpG's own orientation*.

This package is importable without PyTorch: the extraction and the
depth arithmetic can be run, and tested, on a machine with no GPU. The
encoders are the only part that needs it.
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
from .run_ablation import (
    DEPTHS,
    FUSION_MODES,
    SMOKE_TEST_MARKER,
    AblationInputs,
    assert_no_smoke_artefacts,
    make_smoke_fixture,
    run_fusion_ablation,
    summarise_scores,
)
from .plot_results import (
    DEPTH_DECAY,
    SALIGNY,
    load_ablation,
    plot_cleavage_saliency,
    plot_depth_decay,
)

# The encoders need PyTorch, which is an optional extra. The extraction
# and the depth arithmetic must stay importable without it, so a
# missing torch leaves the encoders out of the package's API rather
# than breaking the import.
try:  # pragma: no cover - depends on the installed extras
    from .encoder import (
        FRAGMAAttention,
        FRAGMACNN,
        FRAGMAEncoder,
        FRAGMAEncoderConfig,
        FRAGMATrainer,
        Standardisation,
        TrainerConfig,
        available_device,
        build_encoder,
        select_device,
    )
except ImportError:  # pragma: no cover
    # The encoders are not in the package's API without PyTorch, and
    # they are not in ``__all__`` either -- an ``import *`` without
    # the deep-learning extra has to work.
    _ENCODER_NAMES = [
        "FRAGMAAttention",
        "FRAGMACNN",
        "FRAGMAEncoder",
        "FRAGMAEncoderConfig",
        "FRAGMATrainer",
        "Standardisation",
        "TrainerConfig",
        "available_device",
        "build_encoder",
        "select_device",
    ]
else:
    _ENCODER_NAMES = []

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
    # The ablation runner
    "AblationInputs",
    "DEPTHS",
    "FUSION_MODES",
    "SMOKE_TEST_MARKER",
    "assert_no_smoke_artefacts",
    "make_smoke_fixture",
    "run_fusion_ablation",
    "summarise_scores",
    # The figures
    "DEPTH_DECAY",
    "SALIGNY",
    "load_ablation",
    "plot_cleavage_saliency",
    "plot_depth_decay",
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

# The encoders are only importable with PyTorch installed.
__all__ = [name for name in __all__ if name not in _ENCODER_NAMES]
__all__.extend(name for name in _ENCODER_NAMES if name in globals())
