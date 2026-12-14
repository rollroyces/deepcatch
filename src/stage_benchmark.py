"""Unified stage-stratified evaluation gate for ultra-early detection.

The question this module answers, in one artifact:

    "At what sensitivity does this model detect Stage I cancer, at a
     screening-grade specificity, and is that number distinguishable
     from chance?"

That single question was previously answerable only by reading four
separate readiness documents, each measuring a different cohort with a
different bucket convention. This module puts every cohort on one axis.

Design
------
1. **Ordinal stage coercion** (``coerce_stage_ordinal``) maps raw
   per-sample stage strings to canonical ``0`` / ``I`` / ``II`` /
   ``III`` / ``IV`` / ``UNKNOWN``. Stage 0 is kept as its own bucket
   because in-situ disease is the earliest signal a screening assay can
   hope to see, and collapsing it into Stage I hides that. Unrecognised
   tokens are mapped to ``UNKNOWN`` and *recorded*, never silently
   discarded or conservatively re-labelled.

   This is deliberately stricter than ``per_cancer_sens_at_spec.
   _coerce_stage``, which maps anything unrecognised to ``LATE`` so that
   an early-detection claim can never be inflated by a parsing failure.
   Both behaviours are defensible for their purpose; this module reports
   the unrecognised tokens and a coverage fraction so the cost of the
   strict reading is visible rather than implied.

2. **Per-stage rows share one healthy distribution** (``build_stage_
   benchmark``), so sens@spec is directly comparable across stages. Each
   row carries an AUC with a DeLong CI and a verdict derived from that
   CI, not from a point estimate.

3. **Stage-label coverage is a mandatory field**, not a footnote. A
   cohort that is 30% annotated cannot support a Stage I claim, and the
   output says so numerically instead of leaving the reader to infer it.

4. **Monotonicity** (Spearman rho of score against ordinal stage) tests
   whether the score tracks disease progression. A model that detects
   cancer but reads only tumour burden will show a flat or
   non-monotonic trend, which is the failure mode the GSE124600
   methylation analysis documented.

5. **Aggregation** (``aggregate_stage_benchmarks``) combines per-cohort
   artifacts into one table plus a single honest sentence. It does not
   pool sensitivities across cohorts — sample-weighted pooling of
   heterogeneous cohorts is how benchmarks acquire numbers they cannot
   defend. It reports the range and the per-cohort verdicts instead.

The math layer is the shared, tested DeLong implementation in
``src.per_cancer_sens_at_spec``; this module only adds the stage axis.
"""
from __future__ import annotations

from typing import Iterable, Optional, Sequence

import numpy as np
from scipy import stats

from src.per_cancer_sens_at_spec import (
    DEFAULT_PREVALENCES,
    DEFAULT_SPECIFICITIES,
    MIN_POSITIVES_FOR_CI,
    PPV_AT_SPEC,
    delong_auc_ci,
    delong_sens_at_spec_ci,
    ppv_at_prevalence,
)

# ──────────────────────────────────────────────────────────────────────
# Canonical stage vocabulary
# ──────────────────────────────────────────────────────────────────────

STAGE_0 = "0"
STAGE_I = "I"
STAGE_II = "II"
STAGE_III = "III"
STAGE_IV = "IV"
STAGE_UNKNOWN = "UNKNOWN"

#: Ordinal order, earliest to latest. Index is the numeric rank used by
#: the monotonicity test.
STAGE_ORDER: tuple[str, ...] = (STAGE_0, STAGE_I, STAGE_II, STAGE_III, STAGE_IV)

#: Every bucket emitted in ``per_stage``. ``UNKNOWN`` is reported last
#: because it is an absence of information, not a disease stage.
REPORTED_STAGES: tuple[str, ...] = STAGE_ORDER + (STAGE_UNKNOWN,)

SCHEMA_VERSION = "deepcatch.stage_benchmark.v1"

#: Verdicts a stage row can carry.
VERDICT_SEPARATED = "separated"
VERDICT_SEPARATED_INVERSE = "separated_inverse"
VERDICT_NULL = "null"
VERDICT_INSUFFICIENT = "insufficient_data"

_VERDICT_LABELS: dict[str, str] = {
    VERDICT_SEPARATED: "CI excludes 0.5 (score rises with cancer)",
    VERDICT_SEPARATED_INVERSE: "CI excludes 0.5 (score falls with cancer)",
    VERDICT_NULL: "CI includes 0.5 (no separation from controls)",
    VERDICT_INSUFFICIENT: "too few positives for a DeLong CI",
}

# Token sets for ordinal coercion. Matching is on the normalised token,
# so "Stage_IIIA" and "stage iiia" both land here.
_UNKNOWN_TOKENS: frozenset[str] = frozenset(
    {
        "",
        "NA",
        "N/A",
        "NIL",
        "NONE",
        "UNKNOWN",
        "?",
        "-",
        "MISSING",
        "NAN",
        "NOT REPORTED",
        "NOT AVAILABLE",
        "UNK",
    }
)
_STAGE_0_TOKENS: frozenset[str] = frozenset(
    {"0", "0A", "0B", "TIS", "CIS", "IN SITU", "STAGE 0"}
)
_STAGE_I_TOKENS: frozenset[str] = frozenset(
    {"I", "1", "IA", "IB", "IC", "1A", "1B", "1C", "T1", "T1A", "T1B", "T1C", "I A", "I B"}
)
_STAGE_II_TOKENS: frozenset[str] = frozenset(
    {"II", "2", "IIA", "IIB", "IIC", "2A", "2B", "2C", "T2", "T2A", "T2B", "II A", "II B"}
)
_STAGE_III_TOKENS: frozenset[str] = frozenset(
    {"III", "3", "IIIA", "IIIB", "IIIC", "3A", "3B", "3C", "T3", "T3A", "T3B", "III A", "III B"}
)
_STAGE_IV_TOKENS: frozenset[str] = frozenset(
    {"IV", "4", "IVA", "IVB", "4A", "4B", "T4", "IV A", "IV B"}
)

_TOKEN_LOOKUP: dict[str, str] = {}
for _token_set, _canonical in (
    (_STAGE_0_TOKENS, STAGE_0),
    (_STAGE_I_TOKENS, STAGE_I),
    (_STAGE_II_TOKENS, STAGE_II),
    (_STAGE_III_TOKENS, STAGE_III),
    (_STAGE_IV_TOKENS, STAGE_IV),
):
    for _tok in _token_set:
        _TOKEN_LOOKUP[_tok] = _canonical


def _normalise_stage_token(raw: object) -> str:
    """Normalise one raw stage value to a lookup token.

    Handles the shapes actually seen in public deposits: ``"I"``,
    ``"Stage_I"``, ``"stage IIIA"``, ``"crc grade: Stage_II"``,
    ``"T1b"``, ``"NA"``. Anything after the last ``":"`` is kept, so a
    prefixed field value resolves correctly.

    Examples
    --------
    >>> _normalise_stage_token("Stage_I")
    'I'
    >>> _normalise_stage_token("crc grade: Stage_II")
    'II'
    >>> _normalise_stage_token(None)
    ''
    """
    if raw is None:
        return ""
    text = str(raw).strip().upper()
    if not text:
        return ""
    if ":" in text:
        text = text.rsplit(":", 1)[-1]
    text = text.replace("_", " ").replace("-", " ").replace(".", " ")
    # Drop a leading "STAGE" word, then collapse whitespace.
    words = [w for w in text.split() if w != "STAGE"]
    text = " ".join(words)
    # "IIIA" → "III A" so the roman+letter split variants match, but only
    # when the trailing letter is a recognised sub-stage letter.
    if len(text) > 2 and text[-1] in {"A", "B", "C"} and text[:-1] in {
        "I", "II", "III", "IV",
    }:
        text = f"{text[:-1]} {text[-1]}"
    return text


def coerce_stage_ordinal(stage_label: Sequence[object]) -> np.ndarray:
    """Map raw per-sample stage strings to canonical buckets.

    Parameters
    ----------
    stage_label : sequence of raw stage values (strings, ``None``, NaN).

    Returns
    -------
    np.ndarray of dtype object, each element one of ``"0"``, ``"I"``,
    ``"II"``, ``"III"``, ``"IV"``, ``"UNKNOWN"``.

    Notes
    -----
    Unlike ``_coerce_stage`` in ``per_cancer_sens_at_spec``, an
    unrecognised non-empty token becomes ``UNKNOWN`` rather than
    ``LATE``. The token is retained by ``unrecognised_stage_tokens`` so
    the reader can see what failed to parse.
    """
    labels = np.asarray(stage_label, dtype=object)
    out = np.empty(len(labels), dtype=object)
    for i, raw in enumerate(labels):
        token = _normalise_stage_token(raw)
        if token in _UNKNOWN_TOKENS:
            out[i] = STAGE_UNKNOWN
            continue
        out[i] = _TOKEN_LOOKUP.get(token, STAGE_UNKNOWN)
    return out


def unrecognised_stage_tokens(stage_label: Sequence[object]) -> list[str]:
    """Raw values that did not resolve to a canonical stage.

    Empty / NA-like values are *not* listed — they are legitimately
    unannotated, not a parsing failure. This distinction matters: a
    cohort full of ``"NA"`` is under-annotated, while a cohort full of
    ``"GRADE 3"`` is being mis-parsed, and the fix is different.
    """
    seen: list[str] = []
    for raw in np.asarray(stage_label, dtype=object):
        token = _normalise_stage_token(raw)
        if token in _UNKNOWN_TOKENS:
            continue
        if token not in _TOKEN_LOOKUP:
            text = str(raw).strip()
            if text and text not in seen:
                seen.append(text)
    return sorted(seen)


# ──────────────────────────────────────────────────────────────────────
# Coverage — the mandatory honesty field
# ──────────────────────────────────────────────────────────────────────

def stage_label_coverage(
    y: Sequence[int],
    stage_label: Sequence[object],
) -> dict:
    """Per-cohort stage annotation coverage over the cancer arm.

    Healthy samples' stage values are ignored: stage is a property of
    the tumour, and a control record carrying ``"NA"`` is not missing
    data.

    Returns
    -------
    dict with
        n_cancer              : cancer samples in the cohort
        n_stage_annotated     : cancer samples with a resolvable stage
        covered_fraction      : n_stage_annotated / n_cancer (0.0 if none)
        per_stage_counts      : canonical bucket -> count over cancer arm
        unrecognised_tokens   : raw values that failed to parse
        is_usable_for_stage_claim : True only when Stage I has at least
                                    ``MIN_POSITIVES_FOR_CI`` samples
    """
    y_arr = np.asarray(y, dtype=np.int64)
    if len(y_arr) != len(np.asarray(stage_label, dtype=object)):
        raise ValueError("y and stage_label must have the same length.")
    bucket = coerce_stage_ordinal(stage_label)
    cancer_mask = y_arr == 1
    cancer_buckets = bucket[cancer_mask]
    n_cancer = int(cancer_mask.sum())
    counts = {stage: int((cancer_buckets == stage).sum()) for stage in REPORTED_STAGES}
    n_annotated = int(sum(counts[s] for s in STAGE_ORDER))
    return {
        "n_cancer": n_cancer,
        "n_stage_annotated": n_annotated,
        "covered_fraction": (n_annotated / n_cancer) if n_cancer else 0.0,
        "per_stage_counts": counts,
        "unrecognised_tokens": unrecognised_stage_tokens(
            np.asarray(stage_label, dtype=object)[cancer_mask]
        ),
        "is_usable_for_stage_claim": counts[STAGE_I] >= MIN_POSITIVES_FOR_CI,
    }


# ──────────────────────────────────────────────────────────────────────
# Monotonicity — does the score track progression?
# ──────────────────────────────────────────────────────────────────────

def stage_monotonicity(
    y: Sequence[int],
    score: Sequence[float],
    stage_label: Sequence[object],
) -> dict:
    """Spearman rho of score against ordinal stage, within the cancer arm.

    A positive rho means the score rises with stage — i.e. the model is
    reading tumour burden. That is a *limitation* for early detection,
    not a virtue: a burden reader can look excellent on advanced-stage
    cohorts and be at chance on Stage I. Reporting rho alongside the
    Stage I row makes that failure mode visible.

    Returns
    -------
    dict with ``rho``, ``p_value``, ``n``, ``available`` and, when not
    available, a ``reason``.
    """
    y_arr = np.asarray(y, dtype=np.int64)
    s_arr = np.asarray(score, dtype=np.float64)
    bucket = coerce_stage_ordinal(stage_label)

    rank_of = {stage: float(i) for i, stage in enumerate(STAGE_ORDER)}
    ordinals: list[float] = []
    scores: list[float] = []
    for yi, si, bi in zip(y_arr, s_arr, bucket):
        if yi != 1 or bi not in rank_of:
            continue
        if not np.isfinite(si):
            continue
        ordinals.append(rank_of[bi])
        scores.append(float(si))

    n = len(ordinals)
    if n < 3:
        return {
            "rho": None,
            "p_value": None,
            "n": n,
            "available": False,
            "reason": "fewer than 3 stage-annotated cancer samples.",
        }
    arr_o = np.asarray(ordinals, dtype=np.float64)
    arr_s = np.asarray(scores, dtype=np.float64)
    if arr_o.std() == 0.0 or arr_s.std() == 0.0:
        return {
            "rho": None,
            "p_value": None,
            "n": n,
            "available": False,
            "reason": "zero variance in stage ordinal or score.",
        }
    result = stats.spearmanr(arr_o, arr_s)
    rho = float(result.statistic)
    p_value = float(result.pvalue)
    if not np.isfinite(rho) or not np.isfinite(p_value):
        return {
            "rho": None,
            "p_value": None,
            "n": n,
            "available": False,
            "reason": "Spearman statistic was not finite.",
        }
    return {
        "rho": rho,
        "p_value": p_value,
        "n": n,
        "available": True,
        "reason": "",
    }


# ──────────────────────────────────────────────────────────────────────
# Row construction
# ──────────────────────────────────────────────────────────────────────

def _exact_binomial_ci(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    """Clopper-Pearson exact interval for ``k`` successes out of ``n``.

    Used only when the DeLong placement variance degenerates to zero,
    which happens when every positive falls on the same side of the
    threshold (sensitivity exactly 0 or 1). The placement formula then
    reports a zero-width interval — ``[0.000, 0.000]`` — which reads as
    certainty about a proportion estimated from a handful of samples.
    The exact binomial interval is the honest answer in that corner.
    """
    if n <= 0:
        return float("nan"), float("nan")
    lo = 0.0 if k <= 0 else float(stats.beta.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k >= n else float(stats.beta.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return lo, hi


def _sens_at_spec_block(
    y: np.ndarray, score: np.ndarray, spec_target: float
) -> dict:
    """Sensitivity at a specificity with a non-degenerate 95% CI.

    Wraps ``delong_sens_at_spec_ci`` and repairs the boundary case where
    the placement variance is zero. The returned dict carries a
    ``ci_method`` field so the provenance of every interval is visible
    in the artifact.
    """
    block = dict(delong_sens_at_spec_ci(y, score, spec_target))
    n_pos = int(block.get("n_pos", 0))
    se = block.get("se")
    degenerate = (
        n_pos > 0
        and se is not None
        and np.isfinite(se)
        and se == 0.0
        and not block.get("ci_unreliable", False)
    )
    if not degenerate:
        block["ci_method"] = "delong_placement"
        return block
    k = int(round(float(block["sensitivity"]) * n_pos))
    lo, hi = _exact_binomial_ci(k, n_pos)
    block["ci_lo"] = lo
    block["ci_hi"] = hi
    block["ci_method"] = "clopper_pearson_exact_degenerate_placement"
    return block


def _classify_auc(auc: Optional[float], ci_lo: float, ci_hi: float) -> str:
    """Turn an AUC interval into a verdict.

    The rule is CI-based on purpose. A point estimate of 0.62 with a CI
    of [0.45, 0.79] is not evidence of detection, and a benchmark that
    reports it as one is how nulls become headlines.
    """
    if auc is None or not np.isfinite(auc) or not np.isfinite(ci_lo) or not np.isfinite(ci_hi):
        return VERDICT_INSUFFICIENT
    if ci_lo > 0.5:
        return VERDICT_SEPARATED
    if ci_hi < 0.5:
        return VERDICT_SEPARATED_INVERSE
    return VERDICT_NULL


def _json_safe(obj: object) -> object:
    """Recursively convert numpy scalars / non-finite floats for JSON."""
    if isinstance(obj, dict):
        return {k: _json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_json_safe(v) for v in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        obj = float(obj)
    if isinstance(obj, float):
        if not np.isfinite(obj):
            return None
        return obj
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    return obj


def _stage_row(
    stage: str,
    y: np.ndarray,
    score: np.ndarray,
    specificities: tuple[float, ...],
    prevalences: tuple[float, ...],
) -> dict:
    """Build one stage row against the shared healthy distribution.

    ``y`` / ``score`` must already be restricted to this stage's
    positives plus all controls.
    """
    n = len(y)
    n_pos = int((y == 1).sum())
    n_neg = int((y == 0).sum())
    if n_pos == 0 or n_neg == 0:
        return {
            "stage": stage,
            "n": n,
            "n_pos": n_pos,
            "n_neg": n_neg,
            "auc_mean": None,
            "auc_ci": [None, None],
            "sens_at_spec": {},
            "ppv_at_prevalence": {},
            "verdict": VERDICT_INSUFFICIENT,
            "verdict_label": _VERDICT_LABELS[VERDICT_INSUFFICIENT],
            "skipped": True,
            "skip_reason": (
                f"degenerate subset (n_pos={n_pos}, n_neg={n_neg}); "
                "AUC and sens@spec are undefined."
            ),
        }

    auc = delong_auc_ci(y, score)
    sens_block: dict[str, dict] = {}
    for spec_target in specificities:
        sens_block[str(spec_target)] = _sens_at_spec_block(y, score, spec_target)

    # PPV is evaluated at the module's canonical operating point, matching
    # build_per_cancer_table so the two artifacts stay comparable.
    spec_key = str(PPV_AT_SPEC)
    sens_at_ppv_spec = (
        sens_block[spec_key]["sensitivity"]
        if spec_key in sens_block
        else _sens_at_spec_block(y, score, PPV_AT_SPEC)["sensitivity"]
    )
    ppv_block = {
        f"prev_{p}": ppv_at_prevalence(sens_at_ppv_spec, PPV_AT_SPEC, p)
        for p in prevalences
    }

    insufficient = n_pos < MIN_POSITIVES_FOR_CI
    verdict = _classify_auc(auc["auc"], auc["ci_lo"], auc["ci_hi"])
    row: dict = {
        "stage": stage,
        "n": n,
        "n_pos": n_pos,
        "n_neg": n_neg,
        "auc_mean": auc["auc"],
        "auc_ci": [auc["ci_lo"], auc["ci_hi"]],
        "sens_at_spec": sens_block,
        "ppv_at_prevalence": ppv_block,
        "verdict": verdict if not insufficient else VERDICT_INSUFFICIENT,
        "verdict_label": _VERDICT_LABELS[
            verdict if not insufficient else VERDICT_INSUFFICIENT
        ],
        "skipped": insufficient,
    }
    if insufficient:
        row["skip_reason"] = (
            f"n_pos={n_pos} < MIN_POSITIVES_FOR_CI={MIN_POSITIVES_FOR_CI}; "
            "point estimates are emitted for context but the DeLong CI is "
            "unreliable below this floor (Sun & Xu 2014)."
        )
    return row


# ──────────────────────────────────────────────────────────────────────
# Public entry point
# ──────────────────────────────────────────────────────────────────────

def build_stage_benchmark(
    y: Sequence[int],
    score: Sequence[float],
    stage_label: Sequence[object],
    cohort: str = "unspecified",
    specificities: Iterable[float] = DEFAULT_SPECIFICITIES,
    prevalences: Iterable[float] = DEFAULT_PREVALENCES,
    headline_specificity: float = PPV_AT_SPEC,
) -> dict:
    """Build the unified stage-stratified benchmark for one cohort.

    Parameters
    ----------
    y : binary labels (0 = control, 1 = cancer).
    score : continuous score, higher = more cancer-like.
    stage_label : raw per-sample stage string; only the cancer arm is
        read. Controls may carry anything.
    cohort : cohort identifier recorded in the artifact.
    specificities : operating-point grid for sens@spec.
    prevalences : prevalence grid for the PPV block.
    headline_specificity : the operating point quoted in the headline.

    Returns
    -------
    dict, JSON-serialisable, schema ``deepcatch.stage_benchmark.v1``.
    """
    y_arr = np.asarray(y, dtype=np.int64)
    s_arr = np.asarray(score, dtype=np.float64)
    labels = np.asarray(stage_label, dtype=object)
    if not (len(y_arr) == len(s_arr) == len(labels)):
        raise ValueError(
            "y, score and stage_label must have the same length; got "
            f"{len(y_arr)}, {len(s_arr)}, {len(labels)}."
        )
    specificities = tuple(float(x) for x in specificities)
    prevalences = tuple(float(x) for x in prevalences)

    bucket = coerce_stage_ordinal(labels)
    coverage = stage_label_coverage(y_arr, labels)
    monotonicity = stage_monotonicity(y_arr, s_arr, labels)

    neg_idx = np.where(y_arr == 0)[0]
    per_stage: dict[str, dict] = {}
    for stage in REPORTED_STAGES:
        stage_pos_idx = np.where((y_arr == 1) & (bucket == stage))[0]
        if len(stage_pos_idx) == 0:
            per_stage[stage] = {
                "stage": stage,
                "n": 0,
                "n_pos": 0,
                "n_neg": int(len(neg_idx)),
                "auc_mean": None,
                "auc_ci": [None, None],
                "sens_at_spec": {},
                "ppv_at_prevalence": {},
                "verdict": VERDICT_INSUFFICIENT,
                "verdict_label": _VERDICT_LABELS[VERDICT_INSUFFICIENT],
                "skipped": True,
                "skip_reason": f"no cancer samples in stage bucket {stage!r}.",
            }
            continue
        idx = np.concatenate([stage_pos_idx, neg_idx])
        per_stage[stage] = _stage_row(
            stage, y_arr[idx], s_arr[idx], specificities, prevalences
        )

    headline = _build_headline(per_stage, coverage, headline_specificity)

    return _json_safe(
        {
            "schema": SCHEMA_VERSION,
            "cohort": str(cohort),
            "n_samples": int(len(y_arr)),
            "n_cancer": int((y_arr == 1).sum()),
            "n_healthy": int((y_arr == 0).sum()),
            "stage_label_coverage": coverage,
            "monotonicity": monotonicity,
            "headline": headline,
            "per_stage": per_stage,
            "config": {
                "specificities": list(specificities),
                "prevalences": list(prevalences),
                "headline_specificity": float(headline_specificity),
                "ppv_at_spec": PPV_AT_SPEC,
                "min_positives_for_ci": MIN_POSITIVES_FOR_CI,
                "stage_order": list(STAGE_ORDER),
                "reported_stages": list(REPORTED_STAGES),
            },
        }
    )


def _build_headline(
    per_stage: dict[str, dict],
    coverage: dict,
    headline_specificity: float,
) -> dict:
    """The one number a collaborator asks for: Stage I sens@spec + CI."""
    stage_i = per_stage.get(STAGE_I, {})
    spec_key = str(headline_specificity)
    sens = None
    ci: list[Optional[float]] = [None, None]
    block = (stage_i.get("sens_at_spec") or {}).get(spec_key)
    if block:
        sens = block.get("sensitivity")
        ci = [block.get("ci_lo"), block.get("ci_hi")]
    return {
        "stage": STAGE_I,
        "specificity": float(headline_specificity),
        "sensitivity": sens,
        "sensitivity_ci": ci,
        "n_stage_i": stage_i.get("n_pos", 0),
        "auc": stage_i.get("auc_mean"),
        "auc_ci": stage_i.get("auc_ci", [None, None]),
        "verdict": stage_i.get("verdict", VERDICT_INSUFFICIENT),
        "coverage": coverage.get("covered_fraction", 0.0),
        "is_usable_for_stage_claim": coverage.get("is_usable_for_stage_claim", False),
    }


# ──────────────────────────────────────────────────────────────────────
# Aggregation across cohorts
# ──────────────────────────────────────────────────────────────────────

def _fmt_pct(value: Optional[float]) -> str:
    return "NA" if value is None else f"{100.0 * value:.1f}%"


def _fmt_ci(ci: Sequence[Optional[float]]) -> str:
    lo, hi = (list(ci) + [None, None])[:2]
    if lo is None or hi is None:
        return "NA"
    return f"[{100.0 * lo:.1f}, {100.0 * hi:.1f}]"


def aggregate_stage_benchmarks(
    results: Sequence[dict],
    headline_specificity: float = PPV_AT_SPEC,
) -> dict:
    """Combine per-cohort artifacts into one table and one sentence.

    Deliberately does **not** pool sensitivity across cohorts. Cohorts
    differ in class balance, stage mix and assay; a sample-weighted
    pooled mean would look precise while being uninterpretable. The
    aggregate reports the range and the count of cohorts with a
    separable CI.
    """
    if not results:
        raise ValueError("aggregate_stage_benchmarks needs at least one result.")

    rows: list[dict] = []
    for res in results:
        coverage = res.get("stage_label_coverage", {})
        stage_i = (res.get("per_stage") or {}).get(STAGE_I, {})
        block = (stage_i.get("sens_at_spec") or {}).get(str(headline_specificity), {})
        mono = res.get("monotonicity", {})
        rows.append(
            {
                "cohort": res.get("cohort", "unspecified"),
                "n_cancer": res.get("n_cancer", 0),
                "n_stage_i": stage_i.get("n_pos", 0),
                "coverage": coverage.get("covered_fraction", 0.0),
                "stage_i_sensitivity": block.get("sensitivity"),
                "stage_i_sensitivity_ci": [block.get("ci_lo"), block.get("ci_hi")],
                "stage_i_auc": stage_i.get("auc_mean"),
                "stage_i_auc_ci": stage_i.get("auc_ci", [None, None]),
                "verdict": stage_i.get("verdict", VERDICT_INSUFFICIENT),
                "monotonicity_rho": mono.get("rho"),
                "monotonicity_p": mono.get("p_value"),
                "usable": coverage.get("is_usable_for_stage_claim", False),
            }
        )

    usable = [r for r in rows if r["usable"]]
    separated = [r for r in usable if r["verdict"] == VERDICT_SEPARATED]
    nulls = [r for r in usable if r["verdict"] == VERDICT_NULL]
    sens_values = [
        r["stage_i_sensitivity"]
        for r in usable
        if r["stage_i_sensitivity"] is not None
    ]
    total_stage_i = int(sum(r["n_stage_i"] for r in usable))

    if not usable:
        sentence = (
            "No cohort in this set carries enough Stage I samples "
            f"(>= {MIN_POSITIVES_FOR_CI}) to support a stage-stratified "
            "claim; the stage axis is unmeasured rather than negative."
        )
    else:
        lo = min(sens_values) if sens_values else None
        hi = max(sens_values) if sens_values else None

        def _plural(count: int) -> str:
            return "cohort" if count == 1 else "cohorts"

        def _verb(count: int) -> str:
            return "shows" if count == 1 else "show"

        sentence = (
            f"Across {len(usable)} stage-annotated {_plural(len(usable))} "
            f"({total_stage_i} Stage I cancers in total), Stage I "
            f"sensitivity at {100.0 * headline_specificity:.1f}% specificity "
            f"ranges {_fmt_pct(lo)} to {_fmt_pct(hi)}; "
            f"{len(separated)} {_plural(len(separated))} "
            f"{_verb(len(separated))} a CI excluding 0.5 and "
            f"{len(nulls)} {_verb(len(nulls))} no separation from controls."
        )

    return _json_safe(
        {
            "schema": SCHEMA_VERSION,
            "kind": "aggregate",
            "headline_specificity": float(headline_specificity),
            "cohorts": rows,
            "n_cohorts": len(rows),
            "n_usable_cohorts": len(usable),
            "total_stage_i_cancers": total_stage_i,
            "headline_sentence": sentence,
        }
    )


def render_markdown(aggregate: dict) -> str:
    """Render an aggregate artifact as a markdown table + headline."""
    spec = 100.0 * float(aggregate.get("headline_specificity", PPV_AT_SPEC))
    lines: list[str] = [
        "# Stage-stratified ultra-early benchmark",
        "",
        f"Stage I sensitivity evaluated at {spec:.1f}% specificity. "
        "Each row shares its cohort's healthy distribution, so numbers are "
        "comparable across cohorts but are **not** pooled.",
        "",
        f"| Cohort | Cancer n | Stage I n | Stage label coverage | "
        f"Stage I sens @ {spec:.1f}% | 95% CI | Stage I AUC | Verdict | "
        "Stage rho (p) |",
        "|---|---:|---:|---:|---:|---|---:|---|---|",
    ]
    for row in aggregate.get("cohorts", []):
        rho = row.get("monotonicity_rho")
        p = row.get("monotonicity_p")
        rho_cell = "NA" if rho is None else f"{rho:.3f} ({p:.3g})" if p is not None else f"{rho:.3f}"
        verdict = row.get("verdict", VERDICT_INSUFFICIENT)
        if not row.get("usable", False):
            verdict = f"{verdict} (underpowered)"
        lines.append(
            "| {cohort} | {n_cancer} | {n_stage_i} | {cov} | {sens} | {ci} | "
            "{auc} | {verdict} | {rho} |".format(
                cohort=row.get("cohort", "unspecified"),
                n_cancer=row.get("n_cancer", 0),
                n_stage_i=row.get("n_stage_i", 0),
                cov=_fmt_pct(row.get("coverage")),
                sens=_fmt_pct(row.get("stage_i_sensitivity")),
                ci=_fmt_ci(row.get("stage_i_sensitivity_ci", [None, None])),
                auc=(
                    "NA"
                    if row.get("stage_i_auc") is None
                    else f"{row['stage_i_auc']:.3f}"
                ),
                verdict=verdict,
                rho=rho_cell,
            )
        )
    lines.extend(
        [
            "",
            "## Headline",
            "",
            aggregate.get("headline_sentence", ""),
            "",
            "A positive stage rho means the score rises with stage, which "
            "indicates the model is reading tumour burden. That is a "
            "limitation for early detection: a burden reader can be at "
            "chance on Stage I while looking strong on advanced disease.",
            "",
        ]
    )
    return "\n".join(lines)
