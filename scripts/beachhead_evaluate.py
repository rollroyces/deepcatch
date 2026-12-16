#!/usr/bin/env python3
"""Score the beachhead's arms and report them with the standard evaluator.

What it does
------------
Loads a cohort, produces out-of-fold scores for each arm on the SAME
folds, and reports each arm with ``src/beachhead/evaluator.py``:
the AUC with a DeLong CI, sensitivity at fixed specificities, PPV/NPV at
the stated prevalence, calibration, the decision curve and the subgroup
AUCs.

Two cohorts are supported, and the two together are the beachhead's
retrospective tier:

* ``--cohort benchmark`` -- the 627-sample cross-study cohort. The
  contrast is HCC versus healthy, which is the contrast the repository
  has always quoted. **This arm's numbers must reproduce the committed
  headline (0.9684) or the run is refused**, because an evaluator that
  cannot reproduce the number it is being compared with cannot be used
  to compare anything else.
* ``--cohort liver-disease`` -- HCC versus the hepatitis-B and cirrhosis
  controls, from the public FinaleDB publication-6 samples this
  repository fetches. This is the contrast the beachhead needs and the
  benchmark does not have.
* ``--cohort both`` -- all three arms together, so that the healthy
  control effect is a difference between two contrasts in one artifact.

The depth-orthogonalised arm is reported alongside every cohort: the
depth measurement showed that a model trained on deep samples transfers
to shallow ones worse than a size-matched random split does, so a
product that trains at one depth and runs at another needs the arm that
removes the axis.

Usage:
    export DEEPCATCH_NAS_ROOT=<the share's root>
    python3 scripts/beachhead_evaluate.py --cohort both --out results/beachhead_arms.json
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(_REPO_ROOT))
sys.path.insert(0, str(_REPO_ROOT / "scripts"))

from representation import (  # noqa: E402
    DEFAULT_REPRESENTATION,
    REPRESENTATIONS,
)

from src.beachhead.evaluator import (  # noqa: E402
    EVIDENCE_MEASURED,
    compare_arms,
    json_safe,
)
from src.beachhead.pipeline import cross_validated_scores  # noqa: E402

SEEDS = (42, 13, 7, 99, 1234)
PCA_N = 200

# The headline each representation must reproduce before the evaluator is
# allowed to report anything else, and the committed artifact that
# measures it.
COMMITTED_HEADLINES = {
    "gc-corrected": (0.9684, "results/cross_study_finallydb_gc_corrected.json"),
    "per-sample-normalised": (0.9770, "results/cross_study_finallydb.json"),
}
HEADLINE_TOLERANCE = 0.0015


def _load_benchmark(representation: str = "gc-corrected"
                    ) -> Tuple[np.ndarray, np.ndarray, np.ndarray, Dict]:
    """The 627-sample cross-study cohort: HCC versus healthy.

    ``representation`` picks the coverage channel:

    * ``gc-corrected`` -- the repository's default: the GC-vs-coverage
      curve is subtracted from the per-bin coverage and the sample's own
      median normalisation is NOT applied;
    * ``per-sample-normalised`` -- the channel as the DELFI loader builds
      it, ``counts / median(counts)``.

    The two are different representations, not two settings of one, and
    `docs/beachhead/GC_ARM_DECISION.md` measures the difference: they read
    0.9684 and 0.9770 in cohort, and they transfer differently. The
    repository's own transfer measurements (the leave-one-study-out and the
    external validation) are on the per-sample-normalised arm; its in-cohort
    headline is on the corrected one.
    """
    from _paths import FEATURES_DIR, LABELS_TSV
    from cross_study_finallydb import (apply_cell_line_filter,
                                        load_labels_multiclass)
    from load5_gc_corrected import (load5_gc_corrected,
                                     load5_gc_corrected_cv)
    from load5_with_motifs import _motif_block

    labels, studies, disease_class, publication = load_labels_multiclass(
        str(LABELS_TSV), {"6", "8"})
    apply_cell_line_filter(labels, studies, disease_class, publication)
    _, order = _motif_block(labels, str(FEATURES_DIR), "zero_fill")
    position = {s: i for i, s in enumerate(order)}

    if representation == "per-sample-normalised":
        X_all, y_all, st_all = load5_gc_corrected(
            labels, studies, str(FEATURES_DIR), gc_corrected=False)
    else:
        X_all, y_all, st_all = load5_gc_corrected_cv(
            labels, studies, str(FEATURES_DIR), seeds=SEEDS)
    rows = np.asarray([position[s] for s in order])
    X, y, st = X_all[rows], y_all[rows], st_all[rows]
    depths = _depths(str(FEATURES_DIR), order)
    return X, y, st, depths, list(order)


def _depths(features_dir: str, samples: Sequence[str]) -> Dict[str, float]:
    out: Dict[str, float] = {}
    for sample in samples:
        path = Path(features_dir) / f"{sample}.fsd.json"
        if path.is_file():
            with open(path, encoding="utf-8") as handle:
                out[sample] = float(json.load(handle)["fragment_count"])
    return out


def _sha256(path: Path) -> str:
    """A file's digest, for the provenance the artifacts carry."""
    import hashlib

    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _load_liver_disease(representation: str = "gc-corrected"
                         ) -> Tuple[np.ndarray, np.ndarray, np.ndarray, Dict]:
    """The liver-disease control cohort, fetched from the public S3.

    The cohort is loaded through the SAME representation as the benchmark
    cohort it will be scored against: a control set loaded through the
    other channel is not a harder control set, it is a different
    measurement, and the contrast it produces says nothing about the
    contrast it is named after.
    """
    from _paths import FEATURES_DIR
    from load5_gc_corrected import (load5_gc_corrected,
                                     load5_gc_corrected_cv)

    # The path comes from the environment, like every other path in this
    # repository: a mount path belongs to the machine it was mounted on.
    root = Path(os.environ.get(
        "DEEPCATCH_LIVER_CONTROLS",
        str(Path(os.environ.get("DEEPCATCH_NAS_ROOT", ""))
            / "projects" / "deepcatch" / "liver_disease_controls")))
    manifest_path = root / "manifest.json"
    features_dir = root / "features"

    # The manifest is written when the fetch finishes, but the features
    # appear as they are extracted -- so a cohort that is still being
    # fetched is usable, and the manifest is preferred when it exists.
    samples: List[str] = []
    manifest_digest = None
    if manifest_path.is_file():
        with open(manifest_path, encoding="utf-8") as handle:
            manifest = json.load(handle)
        samples = [s["sample"] for s in manifest["samples"]
                   if s.get("status") == "ok"]
        # The cohort's provenance: the digest of the manifest that names
        # every sample, its publication, its diagnosis and the sha256 of
        # its fragment file. The committed copy of that manifest is
        # results/liver_disease_controls_manifest.json, so a reader can
        # check the cohort without the NAS.
        manifest_digest = _sha256(manifest_path)
    if not samples and features_dir.is_dir():
        samples = sorted(p.name[:-len(".fsd.json")]
                         for p in features_dir.glob("*.fsd.json"))
    if not samples:
        raise SystemExit(
            f"no liver-disease samples under {features_dir}; run "
            "scripts/fetch_liver_disease_controls.py first")
    labels = {s: 0 for s in samples}
    studies = {s: "jiang" for s in samples}
    # The features are read from the cohort's OWN directory, not from the
    # benchmark's cache: these samples are not in the benchmark.
    if representation == "per-sample-normalised":
        X, y, st = load5_gc_corrected(labels, studies,
                                      str(features_dir), gc_corrected=False)
    else:
        X, y, st = load5_gc_corrected_cv(labels, studies,
                                         str(features_dir), seeds=SEEDS)
    depths = _depths(str(features_dir), samples)
    return X, y, st, depths, list(samples), manifest_digest


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--cohort", default="benchmark",
                        choices=("benchmark", "liver-disease", "both"))
    parser.add_argument("--prevalence", type=float, default=0.2407,
                        help="the population the PPV and NPV are stated "
                             "for (the LR-3 malignancy rate)")
    parser.add_argument("--representation",
                        default=DEFAULT_REPRESENTATION,
                        choices=REPRESENTATIONS,
                        help="which coverage channel the arms are scored on "
                             "(docs/beachhead/GC_ARM_DECISION.md)")
    parser.add_argument("--out", default=str(
        _REPO_ROOT / "results" / "beachhead_arms.json"))
    args = parser.parse_args()

    started = time.time()
    Xb, yb, stb, depthb, names_b = _load_benchmark(args.representation)
    print(f"[beachhead] benchmark cohort: {len(yb)} samples "
          f"({int((yb == 1).sum())} cancer / {int((yb == 0).sum())} healthy)",
          flush=True)

    bench = cross_validated_scores(
        Xb, yb, stb, seeds=SEEDS, pca_n=PCA_N,
        depth=np.asarray([depthb.get(s, 0.0) for s in names_b]))
    committed, committed_artifact = COMMITTED_HEADLINES[args.representation]
    print(f"[beachhead] benchmark headline: {bench['mean_auc']:.4f} "
          f"(committed {committed} in {committed_artifact})", flush=True)
    if abs(bench["mean_auc"] - committed) > HEADLINE_TOLERANCE:
        print("[beachhead] the evaluator does not reproduce the committed "
              "headline for this representation, so it is not allowed to "
              "report anything else", file=sys.stderr)
        return 1

    cohorts: Dict[str, object] = {"benchmark": {
        "contrast": "HCC versus healthy",
        "representation": args.representation,
        "committed_headline_artifact": committed_artifact,
        "n": int(len(yb)),
        "n_cancer": int((yb == 1).sum()),
        "n_healthy": int((yb == 0).sum()),
        "auc": round(bench["mean_auc"], 4),
        "auc_std": round(bench["std_auc"], 4),
        "reproduces_the_committed_headline": True,
    }}

    arms: Dict[str, np.ndarray] = {"cfDNA (benchmark cohort)":
                                   bench["pooled_scores"]}
    liver_scores: Optional[np.ndarray] = None
    liver_labels: Optional[np.ndarray] = None

    if args.cohort in ("liver-disease", "both"):
        try:
            (Xl, yl, stl, depthl, names_l, manifest_digest) = (
                _load_liver_disease(args.representation))
        except SystemExit as exc:
            if args.cohort == "liver-disease":
                raise
            print(f"[beachhead] liver-disease cohort unavailable: {exc}",
                  flush=True)
            Xl = None
        if Xl is not None:
            print(f"[beachhead] liver-disease cohort: {len(yl)} samples",
                  flush=True)
            # The liver-disease samples are ALL controls, so they are
            # scored by the benchmark's fold models rather than
            # cross-validated on their own: the same model and the same
            # folds for the cases and for the controls.
            liver = cross_validated_scores(
                Xb, yb, stb, seeds=SEEDS, pca_n=PCA_N,
                external_X=Xl,
                external_study=stl,
                external_depth=np.asarray([depthl.get(s, 0.0)
                                           for s in names_l]))
            liver_scores = liver["external_pooled_scores"]
            liver_labels = yl
            cohorts["liver-disease"] = {
                "contrast": "HCC versus hepatitis B and cirrhosis",
                "n": int(len(yl)),
                "n_liver_disease_controls": int(len(yl)),
                "provenance": {
                    "manifest": "results/liver_disease_controls_manifest.json",
                    "manifest_sha256": manifest_digest,
                    "note": "the manifest names every sample, its "
                            "publication, its diagnosis and the sha256 of "
                            "its fragment file",
                },
                "auc_healthy_controls_only": round(liver["mean_auc"], 4),
                "auc_std": round(liver["std_auc"], 4),
                "note": "this AUC is against HEALTHY controls only: the "
                        "liver-disease arm is scored below, on the "
                        "liver-disease controls",
            }
            arms["cfDNA (healthy controls)"] = liver_scores

    # -- the standard evaluator, on each contrast -------------------------
    evaluations: Dict[str, object] = {}

    # Contrast 1: the benchmark's own -- HCC versus healthy.
    evaluations["hcc_vs_healthy"] = compare_arms(
        yb, {"cfDNA": bench["pooled_scores"]},
        prevalence=args.prevalence, evidence=EVIDENCE_MEASURED)

    # Contrast 2: HCC versus the liver-disease controls. The healthy
    # controls are scored by the same model (trained on the same folds),
    # so the difference between the two contrasts is the healthy-control
    # effect.
    if liver_scores is not None:
        # The pure liver-disease contrast: the benchmark's HCC cases
        # against the hepatitis-B and cirrhosis samples ONLY. The
        # benchmark's own healthy controls are NOT in this arm -- mixing
        # them in would answer a different question.
        hcc_mask = yb == 1
        liver_block = compare_arms(
            np.concatenate([yb[hcc_mask], liver_labels]),
            {"cfDNA": np.concatenate([bench["pooled_scores"][hcc_mask],
                                     liver_scores])},
            prevalence=args.prevalence, evidence=EVIDENCE_MEASURED)
        evaluations["hcc_vs_liver_disease"] = liver_block

        # And the third arm: HCC against every control there is.
        both_block = compare_arms(
            np.concatenate([yb, liver_labels]),
            {"cfDNA": np.concatenate([bench["pooled_scores"], liver_scores])},
            prevalence=args.prevalence, evidence=EVIDENCE_MEASURED)
        evaluations["hcc_vs_all_controls"] = both_block

        # The STUDY-MATCHED healthy arm. The benchmark's 264 healthy
        # controls are 232 Cristiano and 32 Jiang, while every HCC
        # sample is Jiang -- so the headline contrast mixes the studies
        # and the liver-disease contrast does not. This arm is HCC
        # against the Jiang healthy controls ONLY: like for like, with
        # both arms inside one study.
        jiang_healthy = np.asarray(
            [s == "jiang" for s in stb]) & (yb == 0)
        matched = compare_arms(
            np.concatenate([yb[yb == 1], yb[jiang_healthy]]),
            {"cfDNA": np.concatenate([bench["pooled_scores"][yb == 1],
                                     bench["pooled_scores"][jiang_healthy]])},
            prevalence=args.prevalence, evidence=EVIDENCE_MEASURED)
        evaluations["hcc_vs_jiang_healthy_only"] = matched

        # The same contrast with the external arm scored by ONE fold
        # model instead of the average of five, so the comparison can be
        # read without the averaging advantage.
        single = compare_arms(
            np.concatenate([yb[hcc_mask], liver_labels]),
            {"cfDNA": np.concatenate([bench["pooled_scores"][hcc_mask],
                                     liver["external_first_fold_scores"]])},
            prevalence=args.prevalence, evidence=EVIDENCE_MEASURED)
        evaluations["hcc_vs_liver_disease_single_model"] = single

    payload = {
        "schema_version": "1.0",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "wall_seconds": round(time.time() - started, 1),
        "representation": args.representation,
        "question": "Do the beachhead's arms separate the classes, and by "
                    "how much, at a stated prevalence?",
        "protocol": {
            "seeds": list(SEEDS),
            "pca_n": PCA_N,
            "representation": args.representation,
            "harmonization": "per-study z-score, fitted on the train "
                             "folds",
            "gc_correction": "per fold, fitted on the train rows",
            "evidence": EVIDENCE_MEASURED,
            "prevalence": args.prevalence,
            "note": "the depth-orthogonalised arm is reported by "
                    "scripts/fragment_depth_invariance.py, which is where "
                    "it was measured",
        },
        "cohorts": cohorts,
        "evaluations": evaluations,
    }
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as handle:
        json.dump(json_safe(payload), handle, indent=2, sort_keys=True,
                  allow_nan=False)
    print(f"[beachhead] wrote {out_path}", flush=True)
    return 0


def _auc(y, s) -> float:
    from sklearn.metrics import roc_auc_score

    return float(roc_auc_score(y, s))


if __name__ == "__main__":
    raise SystemExit(main())
