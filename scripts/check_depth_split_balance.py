#!/usr/bin/env python3
"""Is the deep-to-shallow drop really about the depth?

The claim under test
--------------------
The depth measurement reports: a model trained on the deep half and
scored on the shallow half reads 0.8897, against 0.9464 for a random
split of the same size. The difference, 0.0567, is called "the
depth-specific part of the drop".

That subtraction is only valid if the two arms are comparable in
everything except the depth. And there is one asymmetry: the
deep/shallow split is made on the depth *alone*, while the random
control is stratified by the label. So the two arms can end up with
different class balances in their train and test sets -- and an AUC is
not immune to that.

This script measures the asymmetry and then re-runs the comparison with
a label-stratified depth split, in which the deep and shallow halves
have the same class balance as the study they come from. If the
depth-specific part of the drop survives that, the claim is safe; if it
does not, the number has to be restated.

Usage:
    DEEPCATCH_NAS_ROOT=<the share's root> python3 scripts/check_depth_split_balance.py
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

_HERE = Path(__file__).resolve().parent
_REPO = _HERE.parent
if str(_REPO) not in sys.path:
    sys.path.insert(0, str(_REPO))
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

from representation import (  # noqa: E402
    DEFAULT_REPRESENTATION,
    REPRESENTATIONS,
)

SEEDS: Tuple[int, ...] = (42, 13, 7, 99, 1234)
PCA_N = 200


def _depth_by_sample(features_dir: Path, samples: Sequence[str]
                     ) -> Dict[str, float]:
    out: Dict[str, float] = {}
    for sample in samples:
        path = features_dir / f"{sample}.fsd.json"
        if not path.is_file():
            continue
        with open(path, encoding="utf-8") as handle:
            out[sample] = float(json.load(handle)["fragment_count"])
    return out


def _train_and_score(X, y, st, depth, train, test, seeds, pca_n,
                     orthogonalise) -> List[float]:
    from cross_study_model_design import harmonize
    from sklearn.decomposition import PCA
    from sklearn.metrics import roc_auc_score
    from sklearn.model_selection import StratifiedKFold

    from cross_study_model_design import fit_predict

    per_seed: List[float] = []
    for seed in seeds:
        Xtr, Xte = X[train].copy(), X[test].copy()
        Xtr, scalers = harmonize(Xtr, st[train], None)
        Xte, _ = harmonize(Xte, st[test], scalers)
        if orthogonalise:
            Xtr, Xte = _orthogonalise_depth(
                Xtr, Xte, st[train], st[test], depth[train], depth[test])
        n_components = int(min(pca_n, min(Xtr.shape[0], Xtr.shape[1])))
        pca = PCA(n_components=n_components, random_state=seed)
        pca.fit(Xtr)
        score = fit_predict("lr", pca.transform(Xtr), y[train],
                            pca.transform(Xte), seed)
        per_seed.append(float(roc_auc_score(y[test], score)))
    return per_seed


def _orthogonalise_depth(Xtr, Xte, st_tr, st_te, d_tr, d_te):
    Xtr = Xtr.copy()
    Xte = Xte.copy()
    for study in sorted(set(st_tr.tolist())):
        mtr = st_tr == study
        mte = st_te == study
        if not mtr.any() or not mte.any():
            continue
        d = d_tr[mtr]
        centred = d - d.mean()
        denominator = float((centred ** 2).sum())
        if denominator <= 0:
            continue
        beta = ((Xtr[mtr] - Xtr[mtr].mean(axis=0)) *
                centred[:, None]).sum(axis=0) / denominator
        Xtr[mtr] -= beta * centred[:, None]
        Xte[mte] -= beta * (d_te[mte] - d.mean())[:, None]
    return Xtr, Xte


def _split_on_depth(depth, st, y, stratify_by_label: bool
                    ) -> Tuple[np.ndarray, np.ndarray]:
    """The deep and shallow halves, split within each study.

    With ``stratify_by_label`` the split is made inside each class as
    well, so the two halves carry the same class balance as the study
    they came from.
    """
    deep_rows: List[int] = []
    shallow_rows: List[int] = []
    for study in sorted(set(st.tolist())):
        idx = np.where(st == study)[0]
        if stratify_by_label:
            for label in (0, 1):
                pool = idx[y[idx] == label]
                if len(pool) == 0:
                    continue
                order = pool[np.argsort(depth[pool], kind="stable")]
                cut = len(order) // 2
                deep_rows.extend(order[cut:].tolist())
                shallow_rows.extend(order[:cut].tolist())
        else:
            median = float(np.median(depth[idx]))
            deep_rows.extend(idx[depth[idx] >= median].tolist())
            shallow_rows.extend(idx[depth[idx] < median].tolist())
    return (np.asarray(deep_rows, dtype=int),
            np.asarray(shallow_rows, dtype=int))


def _balance(y: np.ndarray, rows: np.ndarray) -> str:
    if len(rows) == 0:
        return "0/0"
    cancer = int((y[rows] == 1).sum())
    return f"{cancer}/{len(rows) - cancer}"


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--out", default=str(
        _REPO / "results" / "depth_split_balance_check.json"))
    parser.add_argument("--representation",
                        choices=REPRESENTATIONS,
                        default=DEFAULT_REPRESENTATION,
                        help="which coverage channel the split is measured on "
                             "(docs/beachhead/GC_ARM_DECISION.md)")
    args = parser.parse_args(argv)

    from _paths import FEATURES_DIR, LABELS_TSV
    from cross_study_finallydb import (apply_cell_line_filter,
                                        load_labels_multiclass)
    from load5_gc_corrected import load5_gc_corrected, load5_gc_corrected_cv
    from load5_with_motifs import _motif_block

    labels, studies, disease_class, publication = load_labels_multiclass(
        str(LABELS_TSV), {"6", "8"})
    apply_cell_line_filter(labels, studies, disease_class, publication)
    _, order = _motif_block(labels, str(FEATURES_DIR), "zero_fill")
    position = {s: i for i, s in enumerate(order)}

    if args.representation == "per-sample-normalised":
        X, y_all, st_all = load5_gc_corrected(labels, studies,
                                              str(FEATURES_DIR),
                                              gc_corrected=False)
    else:
        X, y_all, st_all = load5_gc_corrected_cv(labels, studies,
                                                 str(FEATURES_DIR),
                                                 seeds=SEEDS)
    depths = _depth_by_sample(Path(FEATURES_DIR), order)
    samples = [s for s in order if s in depths]
    rows = np.asarray([position[s] for s in samples])
    X, y, st = X[rows], y_all[rows], st_all[rows]
    depth = np.asarray([depths[s] for s in samples], dtype=float)

    arms: Dict[str, object] = {}

    # --- the split as committed: on the depth alone ----------------------
    deep, shallow = _split_on_depth(depth, st, y, stratify_by_label=False)
    committed = _train_and_score(X, y, st, depth, deep, shallow, SEEDS,
                                 PCA_N, False)
    arms["committed_split"] = {
        "stratified_by_label": False,
        "train_n": int(len(deep)),
        "train_cancer_control": _balance(y, deep),
        "test_n": int(len(shallow)),
        "test_cancer_control": _balance(y, shallow),
        "train_depth_median": int(np.median(depth[deep])),
        "test_depth_median": int(np.median(depth[shallow])),
        "auc": round(float(np.mean(committed)), 4),
    }

    # --- the label-stratified split --------------------------------------
    deep_s, shallow_s = _split_on_depth(depth, st, y, stratify_by_label=True)
    strat = _train_and_score(X, y, st, depth, deep_s, shallow_s, SEEDS,
                              PCA_N, False)
    arms["label_stratified_split"] = {
        "stratified_by_label": True,
        "train_n": int(len(deep_s)),
        "train_cancer_control": _balance(y, deep_s),
        "test_n": int(len(shallow_s)),
        "test_cancer_control": _balance(y, shallow_s),
        "train_depth_median": int(np.median(depth[deep_s])),
        "test_depth_median": int(np.median(depth[shallow_s])),
        "auc": round(float(np.mean(strat)), 4),
    }

    # --- the size-matched random control, on the same protocol ----------
    random_aucs: List[float] = []
    random_balances: List[str] = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        parts: List[np.ndarray] = []
        for study in sorted(set(st.tolist())):
            idx = np.where(st == study)[0]
            for label in (0, 1):
                pool = idx[y[idx] == label]
                if len(pool) == 0:
                    continue
                parts.append(rng.permutation(pool)[:len(pool) // 2])
        train = np.concatenate(parts)
        test = np.setdiff1d(np.arange(len(y)), train)
        random_balances.append(_balance(y, test))
        random_aucs.extend(_train_and_score(X, y, st, depth, train, test,
                                            [seed], PCA_N, False))
    arms["random_split_control"] = {
        "stratified_by_label": True,
        "train_n": int(len(parts and np.concatenate(parts))),
        "test_cancer_control_per_seed": random_balances,
        "auc": round(float(np.mean(random_aucs)), 4),
    }

    committed_drop = arms["random_split_control"]["auc"] - arms[
        "committed_split"]["auc"]
    strat_drop = arms["random_split_control"]["auc"] - arms[
        "label_stratified_split"]["auc"]

    payload = {
        "schema_version": "1.0",
        "representation": args.representation,
        "question": "Is the deep-to-shallow drop attributable to the depth, "
                    "or to an asymmetry between the depth split and the "
                    "random control?",
        "arms": arms,
        "depth_specific_drop_committed": round(committed_drop, 4),
        "depth_specific_drop_label_stratified": round(strat_drop, 4),
        "verdict": (
            "the depth-specific drop survives a label-stratified depth "
            "split"
            if abs(strat_drop - committed_drop) < 0.01 else
            "the depth-specific drop CHANGES when the depth split is "
            "stratified by the label -- the committed number needs "
            "restating"),
    }
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2, sort_keys=True),
                        encoding="utf-8")
    print(json.dumps(payload, indent=2, sort_keys=True))
    print(f"[balance] wrote {out_path}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
