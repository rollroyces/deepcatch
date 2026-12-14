#!/usr/bin/env python3
"""Unified stage-stratified evaluation gate — one CLI, every cohort.

Answers the question the ultra-early claim rests on:

    "What is Stage I sensitivity at a screening-grade specificity, with
     a confidence interval, on a cohort whose stage labels we can
     actually read?"

Usage
-----
Score one cohort (TSV needs ``sample_id``, ``score``, ``y`` and
``stage``; ``cancer_label`` and ``study`` are accepted and ignored):

    python scripts/stage_benchmark.py \\
        --scores-tsv results/gse124600_scores.tsv \\
        --cohort-name gse124600 \\
        --out results/stage_benchmark_gse124600.json

Smoke-test the machinery without data:

    python scripts/stage_benchmark.py --synthetic --n 400

Aggregate several cohort artifacts into one table and one sentence:

    python scripts/stage_benchmark.py \\
        --aggregate results/stage_benchmark_*.json \\
        --out results/stage_benchmark_summary.json \\
        --out-md results/stage_benchmark_summary.md

The aggregate deliberately does not pool sensitivity across cohorts —
see ``src/stage_benchmark.py`` for why.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path
import numpy as np

_REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(_REPO_ROOT))

from src.per_cancer_sens_at_spec import (  # noqa: E402
    DEFAULT_PREVALENCES,
    DEFAULT_SPECIFICITIES,
    PPV_AT_SPEC,
    SCREENING_SPECIFICITIES,
)
from src.stage_benchmark import (  # noqa: E402
    STAGE_ORDER,
    aggregate_stage_benchmarks,
    build_stage_benchmark,
    render_markdown,
)

#: Stage fixtures for --synthetic. Means are the score shift over
#: healthy controls; the decay across stages is the point of the
#: fixture — it reproduces a burden reader, which separates on advanced
#: disease and sits near chance on Stage I at the default effect scale.
_SYNTHETIC_STAGE_MEANS: dict[str, float] = {
    "0": 0.15,
    "I": 0.35,
    "II": 0.70,
    "III": 1.00,
    "IV": 1.30,
}
_SYNTHETIC_STAGE_COUNTS: dict[str, int] = {
    "0": 10,
    "I": 30,
    "II": 30,
    "III": 20,
    "IV": 15,
    "UNKNOWN": 10,
}


def build_synthetic_stage_cohort(
    n_healthy: int = 200,
    seed: int = 42,
    effect_scale: float = 1.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Deterministic synthetic cohort with a graded stage structure.

    Returns ``(y, score, stage_label)``. One cancer sample carries an
    unparseable stage token so the ``unrecognised_tokens`` reporting
    path is exercised on every smoke run.
    """
    rng = np.random.default_rng(seed)
    y_parts: list[np.ndarray] = [np.zeros(n_healthy, dtype=np.int64)]
    score_parts: list[np.ndarray] = [rng.normal(0.0, 1.0, n_healthy)]
    stage_parts: list[np.ndarray] = [
        np.array(["UNKNOWN"] * n_healthy, dtype=object)
    ]

    for stage, count in _SYNTHETIC_STAGE_COUNTS.items():
        mean = _SYNTHETIC_STAGE_MEANS.get(stage, 0.6) * effect_scale
        y_parts.append(np.ones(count, dtype=np.int64))
        score_parts.append(rng.normal(mean, 1.0, count))
        stage_parts.append(np.array([stage] * count, dtype=object))

    y = np.concatenate(y_parts)
    score = np.concatenate(score_parts)
    stage = np.concatenate(stage_parts)

    # One deliberately unparseable token, in the cancer arm.
    first_unknown = int(np.where((y == 1) & (stage == "UNKNOWN"))[0][0])
    stage[first_unknown] = "GRADE 3"
    return y, score, stage


def _load_tsv(path: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Load ``(y, score, stage)`` from a scores TSV.

    Requires ``sample_id``, ``score``, ``y`` and ``stage``. Duplicate
    sample ids and an empty table are errors rather than silent
    reweightings of the benchmark.
    """
    with open(path, "r", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        cols = reader.fieldnames or []
        required = ["sample_id", "score", "y", "stage"]
        missing = [c for c in required if c not in cols]
        if missing:
            raise ValueError(
                f"scores TSV {path!r} missing required columns: {missing}; "
                f"got {cols}. The stage column is required — a cohort "
                "without stage labels cannot enter the stage gate."
            )
        rows = list(reader)
    if not rows:
        raise ValueError(f"scores TSV {path!r} is empty.")
    ids = [r["sample_id"] for r in rows]
    if len(set(ids)) != len(ids):
        raise ValueError(f"scores TSV {path!r} has duplicate sample_id values.")
    y = np.array([int(r["y"]) for r in rows], dtype=np.int64)
    score = np.array([float(r["score"]) for r in rows], dtype=np.float64)
    stage = np.array([r["stage"] for r in rows], dtype=object)
    return y, score, stage


def _print_summary(result: dict) -> None:
    """Console view: one line per stage plus the headline."""
    coverage = result["stage_label_coverage"]
    print(
        f"cohort={result['cohort']}  n={result['n_samples']}  "
        f"cancer={result['n_cancer']}  healthy={result['n_healthy']}  "
        f"stage coverage={100.0 * coverage['covered_fraction']:.1f}%"
    )
    print(f"{'stage':>8} {'n':>5} {'AUC':>6} {'sens@99':>8} {'95% CI':>16}  verdict")
    for stage in list(STAGE_ORDER) + ["UNKNOWN"]:
        row = result["per_stage"][stage]
        block = (row.get("sens_at_spec") or {}).get(str(PPV_AT_SPEC), {})
        auc = row.get("auc_mean")
        sens = block.get("sensitivity")
        ci = (
            "NA"
            if block.get("ci_lo") is None
            else f"[{block['ci_lo']:.3f}, {block['ci_hi']:.3f}]"
        )
        auc_cell = "NA" if auc is None else f"{auc:6.3f}"
        sens_cell = "NA" if sens is None else f"{sens:8.3f}"
        print(
            f"{stage:>8} {row['n_pos']:>5} {auc_cell} {sens_cell} "
            f"{ci:>16}  {row['verdict']}"
        )
    headline = result["headline"]
    headline_sens = headline["sensitivity"]
    sens_text = "NA" if headline_sens is None else f"{100.0 * headline_sens:.1f}%"
    print(
        f"\nStage I sens@{100.0 * headline['specificity']:.1f}% = {sens_text} "
        f"(n={headline['n_stage_i']}, verdict={headline['verdict']})"
    )
    if coverage["unrecognised_tokens"]:
        print(
            "unrecognised stage tokens (mapped to UNKNOWN): "
            + ", ".join(repr(t) for t in coverage["unrecognised_tokens"])
        )


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    source = ap.add_mutually_exclusive_group()
    source.add_argument(
        "--scores-tsv",
        default=None,
        help="TSV with columns sample_id, score, y, stage "
             "[, cancer_label, study].",
    )
    source.add_argument(
        "--synthetic",
        action="store_true",
        help="Build a deterministic graded-stage fixture (smoke mode).",
    )
    ap.add_argument(
        "--aggregate",
        nargs="+",
        default=None,
        metavar="JSON",
        help="Aggregate one or more stage_benchmark JSON artifacts into a "
             "single table plus a headline sentence.",
    )
    ap.add_argument(
        "--cohort-name",
        default=None,
        help="Cohort identifier recorded in the artifact "
             "(default: derived from the TSV filename or 'synthetic').",
    )
    ap.add_argument(
        "--n",
        type=int,
        default=200,
        help="[synthetic] Number of healthy controls (default 200).",
    )
    ap.add_argument(
        "--seed",
        type=int,
        default=42,
        help="[synthetic] RNG seed (default 42).",
    )
    ap.add_argument(
        "--synthetic-effect",
        type=float,
        default=1.0,
        help="[synthetic] Scale on the stage-mean shift. 1.0 reproduces a "
             "burden reader (Stage I near chance); 3.0 separates every "
             "stage (default 1.0).",
    )
    ap.add_argument(
        "--specificities",
        type=float,
        nargs="+",
        default=list(DEFAULT_SPECIFICITIES) + list(SCREENING_SPECIFICITIES),
        help="Operating-point specificities for the sens@spec grid "
             "(default: %(default)s).",
    )
    ap.add_argument(
        "--headline-specificity",
        type=float,
        default=PPV_AT_SPEC,
        help="Operating point quoted in the headline (default: %(default)s).",
    )
    ap.add_argument("--out", default=None, help="Output JSON path.")
    ap.add_argument(
        "--out-md",
        default=None,
        help="[aggregate] Also render a markdown table to this path.",
    )
    args = ap.parse_args()

    if args.aggregate:
        if args.synthetic or args.scores_tsv:
            ap.error("--aggregate cannot be combined with a data source.")
        results = []
        for path in args.aggregate:
            with open(path, "r") as handle:
                payload = json.load(handle)
            if payload.get("schema") != "deepcatch.stage_benchmark.v1":
                raise ValueError(
                    f"{path!r} is not a stage_benchmark artifact "
                    f"(schema={payload.get('schema')!r})."
                )
            if payload.get("kind") == "aggregate":
                raise ValueError(
                    f"{path!r} is already an aggregate; pass the per-cohort "
                    "artifacts it was built from, not the aggregate itself."
                )
            results.append(payload)
        aggregate = aggregate_stage_benchmarks(
            results, headline_specificity=args.headline_specificity
        )
        out_path = Path(args.out) if args.out else (
            _REPO_ROOT / "results" / "stage_benchmark_summary.json"
        )
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(aggregate, indent=2) + "\n")
        markdown = render_markdown(aggregate)
        if args.out_md:
            md_path = Path(args.out_md)
            md_path.parent.mkdir(parents=True, exist_ok=True)
            md_path.write_text(markdown + "\n")
        print(markdown)
        print(f"\nwrote {out_path}")
        return 0

    if (args.scores_tsv is None) ^ args.synthetic:
        ap.error("Exactly one of --scores-tsv, --synthetic or --aggregate is required.")

    if args.synthetic:
        y, score, stage = build_synthetic_stage_cohort(
            n_healthy=args.n, seed=args.seed, effect_scale=args.synthetic_effect
        )
        cohort = args.cohort_name or "synthetic"
        default_out = _REPO_ROOT / "results" / "stage_benchmark_synthetic.json"
    else:
        y, score, stage = _load_tsv(args.scores_tsv)
        cohort = args.cohort_name or Path(args.scores_tsv).stem
        default_out = (
            _REPO_ROOT / "results" / f"stage_benchmark_{cohort}.json"
        )

    result = build_stage_benchmark(
        y=y,
        score=score,
        stage_label=stage,
        cohort=cohort,
        specificities=args.specificities,
        prevalences=DEFAULT_PREVALENCES,
        headline_specificity=args.headline_specificity,
    )

    out_path = Path(args.out) if args.out else default_out
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(result, indent=2) + "\n")
    _print_summary(result)
    print(f"\nwrote {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
