"""The three-way bisulfite-free fusion ablation.

What this measures
------------------
Three fusion modes, each scored on the same out-of-fold samples:

============================  ================  ================  ==========
Mode                          Fragmentomics     Methylation        Sequence
============================  ================  ================  ==========
Full multi-modal              yes               explicit           yes
Bisulfite-free (FRAGMA)       yes               cleavage-inferred  yes
No-methylation baseline       yes               --                yes
============================  ================  ================  ==========

The question the third mode answers is the point of the experiment:
if the cleavage-inferred methylation carries the same signal as the
explicit bisulfite methylation, then a bisulfite assay -- and its cost
-- can be left out.

The protocol
------------
The folds are **grouped by patient**, because the audit's R1 found
that a per-sample split lets a patient's second blood draw sit in the
training set while the first sits in the test set. Every mode is
scored on the *same* out-of-fold samples, so the comparison between
them is paired, and it is reported with DeLong's test for correlated
AUCs (`validation/delong_test.py`) as well as the per-seed spread.

The depth
---------
The ablation runs at four simulated depths (1.0x, 0.5x, 0.2x, 0.1x).
The depth is simulated by the downsampler, which keeps whole
fragments, so a lower depth is a genuinely noisier cleavage profile
rather than a rescaled one.

The smoke test
--------------
``--smoke-test`` runs the whole thing on tiny synthetic fixtures. Its
numbers are **synthetic** and they are written to a scratch directory
that is named for the run, never to ``results/``, and every artefact
it writes carries a ``smoke_test`` marker. A guard then asserts that
no file under ``results/`` carries that marker -- the repository's
rule, in the same spirit as the guard that keeps the arXiv bundle
free of anything arXiv would refuse.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import tempfile
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

try:
    from ..foundation.regularized_fusion import (
        regularized_late_fusion,
        regularized_late_fusion_3,
    )
except (ImportError, ValueError):  # pragma: no cover
    # The package is reachable both as ``src.fragma_ablation`` and as
    # a top-level ``fragma_ablation`` (the second is how the scripts
    # in this repository are run), and the relative import only works
    # for the first.
    import os as _os
    import sys as _sys

    _root = _os.path.abspath(
        _os.path.join(_os.path.dirname(__file__), "..", "..", ".."))
    if _root not in _sys.path:
        _sys.path.insert(0, _root)
    from src.foundation.regularized_fusion import (
        regularized_late_fusion,
        regularized_late_fusion_3,
    )

__all__ = [
    "AblationInputs",
    "DEPTHS",
    "FUSION_MODES",
    "SMOKE_TEST_MARKER",
    "assert_no_smoke_artefacts",
    "make_smoke_fixture",
    "run_fusion_ablation",
    "summarise_scores",
]

#: The simulated depths the ablation runs at.
DEPTHS: Tuple[float, ...] = (1.0, 0.5, 0.2, 0.1)

#: The three fusion modes, in the order they are reported.
FUSION_MODES: Tuple[str, ...] = (
    "full_multimodal",
    "bisulfite_free_fragma",
    "no_methylation_baseline",
)

#: The marker a synthetic artefact carries, so it can never be mistaken
#: for a real one.
SMOKE_TEST_MARKER = "smoke_test"


@dataclass
class AblationInputs:
    """Everything one ablation run needs.

    ``cleavage`` and ``sequence`` are per-CpG and per-sample:
    ``(n_samples, n_cpgs, 11)``. ``cpgs_methylation`` is the explicit
    per-CpG methylation the encoder is supervised on -- the bisulfite
    value, not a per-sample summary.
    """

    panel: np.ndarray
    fragmentomics: np.ndarray
    methylation: np.ndarray
    labels: np.ndarray
    patients: np.ndarray
    cleavage: np.ndarray
    sequence: np.ndarray
    cpgs_methylation: np.ndarray

    def __post_init__(self) -> None:
        n = len(self.labels)
        for name in ("panel", "fragmentomics", "methylation", "patients"):
            if len(getattr(self, name)) != n:
                raise ValueError(
                    f"the {name} channel has {len(getattr(self, name))} "
                    f"rows and the labels {n}")
        if self.cleavage.shape[:2] != self.cpgs_methylation.shape:
            raise ValueError(
                f"the cleavage profile {self.cleavage.shape} and the "
                f"per-CpG methylation {self.cpgs_methylation.shape} must "
                "agree on the samples and the CpGs")
        if self.cleavage.shape[2] != 11:
            raise ValueError(
                f"the cleavage window has {self.cleavage.shape[2]} "
                "positions; it has to be 11")


def _group_folds(
    patients: np.ndarray,
    n_folds: int,
    seed: int,
) -> List[Tuple[np.ndarray, np.ndarray]]:
    """Patient-grouped folds, with a seeded group order.

    The groups are shuffled with the seed and then dealt into the
    folds, so the fold assignment changes between seeds while a
    patient never appears in two folds.
    """
    groups = np.unique(patients)
    rng = np.random.default_rng(seed)
    order = rng.permutation(len(groups))
    shuffled = groups[order]
    folds: List[Tuple[np.ndarray, np.ndarray]] = []
    for fold in range(n_folds):
        held = set(shuffled[fold::n_folds].tolist())
        test_mask = np.array([p in held for p in patients])
        test_idx = np.flatnonzero(test_mask)
        train_idx = np.flatnonzero(~test_mask)
        folds.append((train_idx, test_idx))
    return folds


def _encoder_scores(
    inputs: AblationInputs,
    fit_idx: np.ndarray,
    predict_idx: np.ndarray,
    encoder_name: str,
    seed: int,
    epochs: int,
) -> np.ndarray:
    """The per-sample cleavage-inferred methylation of ``predict_idx``.

    The encoder is fitted on ``fit_idx``'s CpGs only, and the
    per-sample score is the mean of the predicted methylation over the
    sample's CpGs -- a mean rather than a sum, so the score does not
    scale with how many CpGs the sample covered.
    """
    from .encoder import (
        FRAGMAEncoderConfig,
        FRAGMATrainer,
        TrainerConfig,
    )

    trainer = FRAGMATrainer(
        TrainerConfig(epochs=epochs, seed=seed),
        FRAGMAEncoderConfig(encoder=encoder_name),
    )
    train_cleavage = inputs.cleavage[fit_idx].reshape(-1, 11)
    train_sequence = inputs.sequence[fit_idx].reshape(-1, 11)
    train_target = inputs.cpgs_methylation[fit_idx].reshape(-1)
    trainer.fit(train_cleavage, train_sequence, train_target)

    predict_cleavage = inputs.cleavage[predict_idx].reshape(-1, 11)
    predict_sequence = inputs.sequence[predict_idx].reshape(-1, 11)
    predicted = trainer.predict(predict_cleavage, predict_sequence)
    n_cpgs = inputs.cleavage.shape[1]
    per_sample = predicted.reshape(len(predict_idx), n_cpgs).mean(axis=1)
    return per_sample.astype(np.float64)


def _cross_fitted_scores(
    inputs: AblationInputs,
    train_idx: np.ndarray,
    encoder_name: str,
    seed: int,
    epochs: int,
    n_inner: int,
) -> np.ndarray:
    """The training fold's cleavage-inferred scores, cross-fitted.

    The meta-learner has to be trained on the training fold, so it
    needs a methylation score for the training samples too. Those
    cannot come from an encoder that was fitted on them: the encoder
    would be scoring samples it had memorised, and the stacker would
    learn a weight for a channel that looks far more informative on the
    training rows than it is on the held-out ones.

    So the training fold is split again, the encoder is fitted on each
    inner part and scores the held-out inner part, and the training
    scores are assembled from those. The protocol is the same
    cross-fitting `src/fragmentomics/fusion_ablation.py` uses for its
    tumour-naive channel.
    """
    if n_inner < 2:
        raise ValueError(
            f"the inner cross-fitting needs at least two folds, got {n_inner}")
    inner = _group_folds(inputs.patients[train_idx], n_inner, seed + 1000)
    scores = np.zeros(len(train_idx), dtype=np.float64)
    for inner_train, inner_test in inner:
        if len(inner_test) == 0 or len(inner_train) == 0:
            continue
        scores[inner_test] = _encoder_scores(
            inputs, train_idx[inner_train], train_idx[inner_test],
            encoder_name, seed, epochs)
    return scores


def _score_modes(
    inputs: AblationInputs,
    train_idx: np.ndarray,
    test_idx: np.ndarray,
    fragma_score: np.ndarray,
) -> Dict[str, np.ndarray]:
    """The three modes' scores for the held-out samples.

    ``fragma_score`` is the full-length cleavage-inferred methylation
    channel: the held-out samples' scores from an encoder fitted on the
    training fold, and the training fold's from the cross-fitting.
    """
    y = inputs.labels
    patients = inputs.patients
    full = regularized_late_fusion_3(
        inputs.panel, inputs.fragmentomics, inputs.methylation,
        y, train_idx, test_idx, patients)
    fragma = regularized_late_fusion_3(
        inputs.panel, inputs.fragmentomics, fragma_score,
        y, train_idx, test_idx, patients)
    baseline = regularized_late_fusion(
        inputs.panel, inputs.fragmentomics,
        y, train_idx, test_idx, patients)
    return {
        "full_multimodal": np.asarray(full["score"], dtype=float),
        "bisulfite_free_fragma": np.asarray(fragma["score"], dtype=float),
        "no_methylation_baseline": np.asarray(baseline["score"], dtype=float),
    }


def summarise_scores(
    y_true: np.ndarray,
    scores: Dict[str, np.ndarray],
) -> Dict[str, Any]:
    """AUROC, Pearson r and the paired DeLong tests for the three modes."""
    from sklearn.metrics import roc_auc_score

    summary: Dict[str, Any] = {}
    for mode, values in scores.items():
        values = np.asarray(values, dtype=float)
        auc = float(roc_auc_score(y_true, values))
        r = 0.0
        if len(y_true) > 1:
            r = float(np.corrcoef(y_true, values)[0, 1])
        summary[mode] = {"auc": round(auc, 4), "pearson_r": round(r, 4)}

    # The paired DeLong tests, on the same out-of-fold samples. The
    # DeLong test lives in the repository's validation/ package, which is
    # a sibling of src/ rather than inside it, so the repo root is put on
    # the path and the import is absolute.
    try:
        from validation.delong_test import delong_test
    except (ImportError, ValueError):
        root = os.path.abspath(
            os.path.join(os.path.dirname(__file__), "..", "..", ".."))
        if root not in sys.path:
            sys.path.insert(0, root)
        from validation.delong_test import delong_test

    pairs = {
        "full_vs_fragma": ("full_multimodal", "bisulfite_free_fragma"),
        "full_vs_baseline": ("full_multimodal", "no_methylation_baseline"),
        "fragma_vs_baseline": ("bisulfite_free_fragma",
                               "no_methylation_baseline"),
    }
    for name, (a, b) in pairs.items():
        result = delong_test(y_true, scores[a], scores[b])
        summary[name] = {
            "auc_a": round(float(result["auc_a"]), 4),
            "auc_b": round(float(result["auc_b"]), 4),
            "delta_auc": round(float(result["delta_auc"]), 4),
            "p_value": float(result["p_value"]),
        }
    return summary


def run_fusion_ablation(
    inputs: AblationInputs,
    *,
    depths: Sequence[float] = DEPTHS,
    encoders: Sequence[str] = ("cnn", "attention"),
    n_folds: int = 5,
    n_seeds: int = 3,
    epochs: int = 5,
    n_inner: int = 3,
    depth_scale: Optional[Dict[float, float]] = None,
) -> Dict[str, Any]:
    """Run the three-way ablation across depths and encoders.

    ``depth_scale`` maps a depth to the factor the cleavage profile is
    scaled by, which is how a simulated depth reaches the encoder when
    the profiles are not physically re-extracted from downsampled
    fragments. A run that uses real downsampled fragments passes
    ``None``: the depth is already in the data.
    """
    y = inputs.labels
    results: Dict[str, Any] = {
        "n_samples": int(len(y)),
        "n_patients": int(len(np.unique(inputs.patients))),
        "n_cpgs": int(inputs.cleavage.shape[1]),
        "n_folds": int(n_folds),
        "n_seeds": int(n_seeds),
        "n_inner": int(n_inner),
        "protocol": "patient-grouped folds, every mode on the same "
                    "out-of-fold samples; the cleavage-inferred channel's "
                    "training scores are cross-fitted",
        "depths": list(depths),
        "encoders": list(encoders),
        "results": [],
    }
    for depth in depths:
        for encoder_name in encoders:
            per_seed: List[Dict[str, Any]] = []
            for seed in range(n_seeds):
                folds = _group_folds(inputs.patients, n_folds, seed)
                scores = {mode: np.zeros(len(y)) for mode in FUSION_MODES}
                for train_idx, test_idx in folds:
                    scaled = (inputs if depth_scale is None
                              else _scaled_inputs(inputs, depth_scale[depth],
                                                 seed=seed))
                    fragma_channel = np.zeros(len(y), dtype=np.float64)
                    fragma_channel[test_idx] = _encoder_scores(
                        scaled, train_idx, test_idx, encoder_name,
                        seed, epochs)
                    fragma_channel[train_idx] = _cross_fitted_scores(
                        scaled, train_idx, encoder_name, seed, epochs, n_inner)
                    fold_scores = _score_modes(
                        inputs, train_idx, test_idx, fragma_channel)
                    for mode, values in fold_scores.items():
                        scores[mode][test_idx] = values
                summary = summarise_scores(y, scores)
                per_seed.append(summary)
            results["results"].append({
                "depth": float(depth),
                "encoder": encoder_name,
                "per_seed": per_seed,
                "auc_mean": {
                    mode: round(float(np.mean(
                        [s[mode]["auc"] for s in per_seed])), 4)
                    for mode in FUSION_MODES
                },
                "auc_std": {
                    mode: round(float(np.std(
                        [s[mode]["auc"] for s in per_seed])), 4)
                    for mode in FUSION_MODES
                },
            })
    return results


def _scaled_inputs(
    inputs: AblationInputs,
    factor: float,
    seed: int = 0,
) -> AblationInputs:
    """The inputs with the cleavage profile thinned to ``factor``.

    Scaling the counts would not simulate a depth: the encoder's
    standardisation removes the profile's mean scale, so a multiplied
    profile is indistinguishable from the original one and the depth
    axis of the ablation comes out flat.

    A depth is simulated the way the downsampler simulates it -- by
    keeping fewer fragments -- so the counts at a CpG become smaller
    *and* noisier. A Poisson thinning is the count-level statement of
    that: each cleavage event survives with probability ``factor``,
    which is what dropping a fraction of the fragments does.
    """
    rng = np.random.default_rng(seed)
    rate = np.clip(inputs.cleavage * float(factor), 0.0, None)
    thinned = rng.poisson(rate).astype(np.float64)
    return AblationInputs(
        panel=inputs.panel,
        fragmentomics=inputs.fragmentomics,
        methylation=inputs.methylation,
        labels=inputs.labels,
        patients=inputs.patients,
        cleavage=thinned,
        sequence=inputs.sequence,
        cpgs_methylation=inputs.cpgs_methylation,
    )


def make_smoke_fixture(
    n_samples: int = 24,
    n_cpgs: int = 40,
    n_patients: int = 12,
    seed: int = 0,
) -> AblationInputs:
    """A tiny synthetic fixture for the smoke test.

    Every number in it is synthetic and it is only ever used to check
    that the pipeline runs; the artefact it produces carries the smoke
    marker and never reaches ``results/``.
    """
    rng = np.random.default_rng(seed)
    patients = np.repeat(np.arange(n_patients), n_samples // n_patients)
    labels = (patients % 2).astype(int)
    panel = rng.normal(size=n_samples) + 0.4 * labels
    fragmentomics = rng.normal(size=n_samples) + 0.4 * labels
    methylation = rng.normal(size=n_samples) + 0.4 * labels
    # The cleavage profile is related to the methylation, so the encoder
    # has something to learn in the fixture.
    base = rng.normal(size=(n_samples, n_cpgs, 1))
    cleavage = rng.poisson(4.0, size=(n_samples, n_cpgs, 11)).astype(float)
    cleavage += 2.0 * base
    sequence = rng.integers(0, 4, size=(n_samples, n_cpgs, 11))
    cpgs_methylation = (0.5 + 0.2 * base[:, :, 0]
                        + 0.05 * rng.normal(size=(n_samples, n_cpgs)))
    return AblationInputs(
        panel=panel,
        fragmentomics=fragmentomics,
        methylation=methylation,
        labels=labels,
        patients=patients,
        cleavage=cleavage,
        sequence=sequence,
        cpgs_methylation=cpgs_methylation,
    )


def assert_no_smoke_artefacts(results_dir: str) -> None:
    """No artefact under ``results/`` may carry the smoke-test marker.

    This runs at the end of every run, real or synthetic. A synthetic
    number that reached ``results/`` would be read as a real one, and
    the marker is the thing a reader would look for.
    """
    if not os.path.isdir(results_dir):
        return
    offenders: List[str] = []
    for root, _dirs, files in os.walk(results_dir):
        for name in files:
            path = os.path.join(root, name)
            if name.endswith((".npz", ".npy", ".pkl", ".png", ".gz")):
                continue
            try:
                with open(path, "r", encoding="utf-8") as handle:
                    text = handle.read()
            except (UnicodeDecodeError, OSError):
                continue
            if SMOKE_TEST_MARKER in text:
                offenders.append(os.path.relpath(path, results_dir))
    if offenders:
        raise AssertionError(
            "a smoke-test artefact is under results/: "
            + ", ".join(sorted(offenders)))


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--smoke-test", action="store_true",
                        help="run the whole thing on tiny synthetic "
                             "fixtures; the output goes to a scratch "
                             "directory and never to results/")
    parser.add_argument("--out", default=None,
                        help="where to write the JSON result (default: a "
                             "scratch directory)")
    parser.add_argument("--epochs", type=int, default=5,
                        help="the encoder's training epochs")
    parser.add_argument("--seeds", type=int, default=3,
                        help="how many fold assignments to run")
    parser.add_argument("--folds", type=int, default=5,
                        help="how many patient-grouped folds")
    parser.add_argument("--depth-scale", default=None,
                        help="a JSON mapping of depth to the factor the "
                             "cleavage profile is scaled by")
    args = parser.parse_args(argv)

    if args.smoke_test:
        inputs = make_smoke_fixture()
        depth_scale = {d: d for d in DEPTHS}
    else:
        raise SystemExit(
            "the real run needs the per-sample channel table and the "
            "cleavage profiles; pass --smoke-test to check the pipeline "
            "on synthetic fixtures")

    result = run_fusion_ablation(
        inputs,
        n_folds=args.folds,
        n_seeds=args.seeds,
        epochs=args.epochs,
        depth_scale=depth_scale,
    )
    result[SMOKE_TEST_MARKER] = bool(args.smoke_test)

    if args.out:
        out_dir = args.out
    else:
        out_dir = tempfile.mkdtemp(prefix="fragma_smoke_")
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, "fragma_ablation.json")
    with open(path, "w", encoding="utf-8") as handle:
        json.dump(result, handle, indent=2, sort_keys=True)

    root = os.path.abspath(
        os.path.join(os.path.dirname(__file__), "..", "..", ".."))
    assert_no_smoke_artefacts(os.path.join(root, "results"))
    print(f"[FRAGMA] wrote {path}", file=sys.stderr)
    if args.smoke_test:
        print("[FRAGMA] SMOKE TEST: the numbers are synthetic and the "
              "artefact is not a benchmark", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
