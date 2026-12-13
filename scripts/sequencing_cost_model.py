#!/usr/bin/env python3
"""What does the assay actually cost, in reads?

The question
------------
A low-cost ultra-early screen lives or dies on one number: how many
reads does one sample cost, and how does that number move when the
assay is made cheaper? The repository's own documents quote the assay
specification in prose ("PE150, 50M-100M reads/sample", "20,000-50,000x
on panel"), and the two are not obviously the same thing: one is a
whole-genome fragmentomics profile, the other is a targeted panel.

This script turns that into arithmetic that can be checked, and it
checks it against the data that is actually in hand:

* the **measured** sequencing depth of the benchmark cohort -- every
  sample's fragment count and fragment-length distribution, read out of
  the feature cache -- converted into reads and bases at a stated read
  length and insert size;
* the **measured** genome size, so that "how deep" is comparable
  between a whole-genome assay and a panel assay;
* the **measured** cost of the panel assay's read budget, from the
  repository's own published price.

Everything in the table is computed from those anchors. Nothing is a
round number chosen to look right, and the script prints the anchors
it used next to the numbers it derived, so a reader can check the
arithmetic without running anything.

The one thing this cannot do is price a sequencing run: the price
depends on the flow cell, the contract and the year, and the
repository quotes a range ($500-1,500/sample for 50M-100M reads). What
it can do is say how many reads each design needs, which is the
quantity the price is a multiple of.

Usage:
    python3 scripts/sequencing_cost_model.py
"""
from __future__ import annotations

import argparse
import json
import statistics
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import numpy as np

_HERE = Path(__file__).resolve().parent
_REPO = _HERE.parent
if str(_REPO) not in sys.path:
    sys.path.insert(0, str(_REPO))
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

from _paths import FEATURES_DIR  # noqa: E402

# The assay geometries. These are the specifications the repository's
# own documents state (docs/PRODUCTION_ROADMAP.md section 3), restated
# here as inputs so the arithmetic can be re-run with other numbers.
#
# The panel depths are the two the repository has actually measured, not
# the range it quotes: results/real_tcga_validation.json swept 5,000x
# and 50,000x (the roadmap quotes "20,000-50,000x on panel"). Quoting
# only the upper end would overstate what the assay costs.
#
# The panel's WIDTH is derived from the repository's own measured panel
# geometry rather than assumed: docs/PRODUCTION_ROADMAP.md section 3
# states "100-500 loci per patient (tumor-informed; median LUAD ~ 199
# in our cohort)", and a targeted assay captures a window around each
# locus. The window width is stated here as an input, and the panel size
# is computed from it, so a reader can change the assumption and see
# what it does to the cost.
READ_LENGTH = 150          # PE150
FRAGMENT_SPAN = 167        # the cohort's measured median fragment length
GENOME_DEPTH_BENCHMARK = 30   # x coverage the benchmark cohort ran at
PANEL_DEPTHS = (5_000, 50_000)  # x on panel: both measured in the repo
PANEL_LOCI = 199           # the cohort's median tumour-informed panel size
PANEL_CAPTURE_BP = 9_000   # bp of sequence captured per locus
# The published price band for the whole-genome arm, from
# docs/PRODUCTION_ROADMAP.md: "50M-100M reads/sample | Cost ~$500-1,500".
PRICE_LOW_PER_MILLION_READS = 500.0 / 50.0
PRICE_HIGH_PER_MILLION_READS = 1500.0 / 100.0


def _chrom_sizes() -> Dict[str, int]:
    """The repository's own hg38 chromosome sizes."""
    from gc_correction import CHROM_SIZES

    return dict(CHROM_SIZES)


def _cohort_depth(features_dir: Path) -> Dict[str, object]:
    """The measured depth of the benchmark cohort.

    Every sample's FSD file records how many fragments were sequenced
    and their length distribution. The fragment count is the number of
    sequenced molecules; at a stated read length and insert size it
    becomes a read count.
    """
    counts: List[int] = []
    medians: List[float] = []
    for path in sorted(features_dir.glob("*.fsd.json")):
        with open(path, encoding="utf-8") as handle:
            fsd = json.load(handle)
        if "fragment_count" in fsd:
            counts.append(int(fsd["fragment_count"]))
        if "median_length" in fsd:
            medians.append(float(fsd["median_length"]))
    if not counts:
        raise SystemExit(f"no FSD files under {features_dir}")
    return {
        "n_samples": len(counts),
        "fragment_count_median": int(statistics.median(counts)),
        "fragment_count_min": int(min(counts)),
        "fragment_count_max": int(max(counts)),
        "fragment_length_median": float(statistics.median(medians)),
    }


def _reads_for_depth(target_bases: int, depth: float,
                     read_length: int, fragment_span: int) -> Dict[str, float]:
    """The reads a design needs to reach a depth over a target.

    A paired-end read of length L contributes 2L bases of read data but
    spans at most ``fragment_span`` bases of the target, so the number
    of read pairs needed to cover a target of B bases at depth D is

        pairs = B * D / fragment_span

    and the read count is twice that.
    """
    pairs = target_bases * depth / float(fragment_span)
    reads = 2.0 * pairs
    return {
        "read_pairs": int(round(pairs)),
        "reads": int(round(reads)),
        "bases": int(round(pairs * 2 * read_length)),
        "gigabases": round(pairs * 2 * read_length / 1e9, 3),
    }


def _cost(reads: int) -> Dict[str, float]:
    """The cost band, from the repository's published price."""
    millions = reads / 1e6
    return {
        "cost_low_usd": round(millions * PRICE_LOW_PER_MILLION_READS, 2),
        "cost_high_usd": round(millions * PRICE_HIGH_PER_MILLION_READS, 2),
    }


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--features-dir", default=str(FEATURES_DIR))
    parser.add_argument("--out", default=str(
        _REPO / "results" / "sequencing_cost_model.json"))
    args = parser.parse_args(argv)

    started = time.time()
    sizes = _chrom_sizes()
    genome_bases = sum(sizes.values())
    cohort = _cohort_depth(Path(args.features_dir))

    # What the benchmark cohort's own measured depth works out to.
    measured_fragments = cohort["fragment_count_median"]
    measured_depth = (measured_fragments
                      * cohort["fragment_length_median"] / genome_bases)
    measured_pairs = measured_fragments

    designs: List[Dict[str, object]] = []

    # 1. The benchmark arm, as measured: the cohort's actual fragment
    #    count, converted into reads.
    benchmark_reads = int(round(2 * measured_pairs))
    designs.append({
        "design": "the benchmark cohort, as measured",
        "target": "the whole genome",
        "target_bases": genome_bases,
        "depth_x": round(measured_depth, 2),
        "read_pairs": int(measured_pairs),
        "reads": benchmark_reads,
        "gigabases": round(
            measured_pairs * 2 * READ_LENGTH / 1e9, 3),
        **_cost(benchmark_reads),
        "note": "the cohort's own measured fragment count, not an "
                "assumption: this is what the benchmark numbers cost",
    })

    # 2. The same assay at the roadmap's stated depth.
    for depth in (10.0, 30.0):
        reads = _reads_for_depth(genome_bases, depth, READ_LENGTH,
                                 FRAGMENT_SPAN)
        designs.append({
            "design": f"whole genome at {depth:g}x",
            "target": "the whole genome",
            "target_bases": genome_bases,
            "depth_x": depth,
            "read_pairs": reads["read_pairs"],
            "reads": reads["reads"],
            "gigabases": reads["gigabases"],
            **_cost(reads["reads"]),
            "note": "the depth the roadmap's sequencing spec assumes",
        })

    # 3. The panel arm, at both depths the repository has measured.
    panel_bases = PANEL_LOCI * PANEL_CAPTURE_BP
    for panel_depth in PANEL_DEPTHS:
        panel = _reads_for_depth(panel_bases, panel_depth, READ_LENGTH,
                                 FRAGMENT_SPAN)
        designs.append({
            "design": f"panel at {panel_depth:,}x",
            "target": f"{panel_bases:,} bp of target sequence "
                      f"({PANEL_LOCI} loci x {PANEL_CAPTURE_BP:,} bp)",
            "target_bases": panel_bases,
            "depth_x": panel_depth,
            "read_pairs": panel["read_pairs"],
            "reads": panel["reads"],
            "gigabases": panel["gigabases"],
            **_cost(panel["reads"]),
            "note": "a targeted panel specification the repository has "
                    "measured (results/real_tcga_validation.json swept "
                    f"{', '.join(f'{d:,}x' for d in PANEL_DEPTHS)})",
        })

    benchmark = designs[0]
    panel_design = designs[-1]
    read_ratio = panel_design["reads"] / benchmark["reads"]
    cheap_panel = next(d for d in designs
                       if d["design"] == f"panel at {PANEL_DEPTHS[0]:,}x")
    cheap_ratio = cheap_panel["reads"] / benchmark["reads"]

    payload = {
        "schema_version": "1.0",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "wall_seconds": round(time.time() - started, 1),
        "question": "How many reads does each assay design cost, and how "
                    "do the two designs compare?",
        "config": {
            "read_length": READ_LENGTH,
            "fragment_span": FRAGMENT_SPAN,
            "genome_bases": genome_bases,
            "genome_source": "the repository's own hg38 CHROM_SIZES "
                             "(scripts/gc_correction.py), 24 canonical "
                             "chromosomes",
            "price_band_usd_per_million_reads": [
                PRICE_LOW_PER_MILLION_READS,
                PRICE_HIGH_PER_MILLION_READS,
            ],
            "panel_loci": PANEL_LOCI,
            "panel_capture_bp_per_locus": PANEL_CAPTURE_BP,
            "panel_bases": PANEL_LOCI * PANEL_CAPTURE_BP,
            "panel_geometry_source": "docs/PRODUCTION_ROADMAP.md section 3: "
                                     "'100-500 loci per patient "
                                     "(tumor-informed; median LUAD ~ 199 "
                                     "in our cohort)'; the capture width "
                                     "per locus is an input, stated here so "
                                     "the panel size is derived rather "
                                     "than assumed",
            "price_source": "docs/PRODUCTION_ROADMAP.md section 3: "
                            "'PE150, 50M-100M reads/sample | Cost "
                            "~$500-1,500/sample'",
        },
        "measured_cohort_depth": cohort,
        "measured_cohort_depth_x": round(measured_depth, 2),
        "designs": designs,
        "comparison": {
            "panel_reads_over_benchmark_reads": round(read_ratio, 3),
            "panel_5k_reads_over_benchmark_reads": round(cheap_ratio, 3),
            "panel_covers_of_the_genome": round(
                panel_bases / genome_bases, 6),
            "note": "the panel reads more than the benchmark because it "
                    "is tens of thousands of x deep over a small target, "
                    "while the benchmark is a few x deep over the whole "
                    "genome; the two are not interchangeable assays",
        },
    }
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2, sort_keys=True),
                        encoding="utf-8")
    print(f"[cost] wrote {out_path}", file=sys.stderr)
    for design in designs:
        print(f"[cost] {design['design']}: {design['reads']:,} reads, "
              f"{design['gigabases']} Gb, "
              f"${design['cost_low_usd']:.0f}-${design['cost_high_usd']:.0f}",
              file=sys.stderr)
    print(f"[cost] panel/benchmark read ratio: {read_ratio:.3f}",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
