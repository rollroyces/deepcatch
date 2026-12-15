"""Cross-validated scoring on the benchmark's own protocol.

Why this module exists
----------------------
The evaluator in ``src/beachhead/evaluator.py`` scores arms; this
module produces the scores it scores. The pipeline is the benchmark's,
unchanged:

* per-study z-score harmonisation, fitted on the train folds only;
* an optional GC correction, fitted on the train folds only;
* fold-internal PCA;
* a logistic regression on the train folds.

The point of reusing it rather than writing a new one is that a
difference between the beachhead's arms must not be a difference
between the scoring procedures. A number produced here must reproduce
the repository's committed headline -- 0.9684 on the 627-sample
cross-study cohort -- and ``scripts/beachhead_evaluate.py`` checks
exactly that before it reports anything.

The depth-orthogonalised arm
----------------------------
``depth_orthogonalise`` regresses the depth axis out of the features,
per study, with the slope fitted on the train rows and the train rows'
mean depth as the origin. It exists because the depth measurement
(``scripts/fragment_depth_invariance.py``) showed that the fragmentomics
signal survives a depth-orthogonalised fit -- 0.9668 against the base's
0.9684 -- and that a depth-trained model transfers to shallow samples
worse than a size-matched random split does. A product trained at one
depth and run at another needs the arm that removes the axis.
"""
from __future__ import annotations

import sys
from pathlib import Path
from typing import Dict, Optional, Sequence, Tuple

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
if str(_REPO_ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT / "scripts"))


def harmonize(X: np.ndarray, study: np.ndarray,
              scalers: Optional[Dict[str, object]] = None
              ) -> Tuple[np.ndarray, Dict[str, object]]:
    """Per-study z-score, fitted on the train rows and applied to all.

    The same semantics as the benchmark's own harmonisation: a
    ``StandardScaler`` fitted on the training rows of each study and
    applied to every row of that study.
    """
    from sklearn.preprocessing import StandardScaler

    if scalers is None:
        scalers = {}
        for st in np.unique(study):
            mask = study == st
            if mask.sum() > 1:
                scalers[st] = StandardScaler().fit(X[mask])
    for st, sc in scalers.items():
        mask = study == st
        if mask.any():
            X[mask] = sc.transform(X[mask])
    return X, scalers


def orthogonalise_depth(Xtr: np.ndarray, Xte: np.ndarray,
                        st_tr: np.ndarray, st_te: np.ndarray,
                        d_tr: np.ndarray, d_te: np.ndarray
                        ) -> Tuple[np.ndarray, np.ndarray]:
    """Regress the depth axis out of the features, per study.

    The slope is fitted on the train rows of each study and applied to
    the test rows of the same study, with the train rows' mean depth as
    the origin, so no test information enters the fit.
    """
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


def cross_validated_scores(X: np.ndarray, y: np.ndarray,
                           study: np.ndarray, *,
                           seeds: Sequence[int] = (42, 13, 7, 99, 1234),
                           pca_n: int = 200,
                           depth: Optional[np.ndarray] = None,
                           depth_orthogonalise: bool = False,
                           extra_blocks: Optional[Dict[str, np.ndarray]] = None,
                           external_X: Optional[np.ndarray] = None,
                           external_study: Optional[np.ndarray] = None,
                           external_depth: Optional[np.ndarray] = None,
                           ) -> Dict[str, object]:
    """Out-of-fold scores for one feature matrix.

    ``extra_blocks`` adds per-sample covariate blocks (a clinical score, a
    delta) to the matrix, so that an arm with covariates and an arm
    without them are scored on the SAME folds.

    ``external_X`` is an EXTERNAL set that is scored by the same fold
    models but never trains them. It exists because the beachhead's
    control arm is all-negative: the hepatitis-B and cirrhosis samples
    carry label 0 only, so they cannot be cross-validated on their own
    (a fold of one class cannot train a classifier). They are scored by
    the model each fold fitted on the benchmark's training rows, which is
    also the only way the comparison is fair: the same model, the same
    folds, for the cases and for the controls.

    The returned scores are the mean over the seeds of the per-seed
    out-of-fold scores -- the repository's ``pooled_score_auc``
    convention -- and the per-seed AUCs are returned alongside so a
    spread can be reported.
    """
    from sklearn.decomposition import PCA
    from sklearn.model_selection import StratifiedKFold

    from cross_study_model_design import fit_predict

    blocks = [X]
    for name in sorted(extra_blocks or {}):
        block = np.asarray((extra_blocks or {})[name], dtype=float)
        if block.ndim == 1:
            block = block[:, None]
        blocks.append(block)
    matrix = np.hstack(blocks) if len(blocks) > 1 else X

    ext_blocks = []
    if external_X is not None:
        ext_blocks = [external_X]
        for name in sorted(extra_blocks or {}):
            block = np.asarray((extra_blocks or {})[name], dtype=float)
            if block.ndim == 1:
                block = block[:, None]
            ext_blocks.append(block)
        external_matrix = np.hstack(ext_blocks)
        external_study = (external_study if external_study is not None
                          else np.zeros(len(external_X), dtype=object))
        external_depth = (external_depth if external_depth is not None
                          else np.zeros(len(external_X)))
    else:
        external_matrix = None

    seed_scores: List[np.ndarray] = []
    external_scores: List[np.ndarray] = []
    per_seed_auc: Dict[int, float] = {}
    for seed in seeds:
        cv = StratifiedKFold(5, shuffle=True, random_state=seed)
        oof = np.zeros(len(y), dtype=float)
        for tr, te in cv.split(matrix, y):
            Xtr, Xte = matrix[tr].copy(), matrix[te].copy()
            Xtr, scalers = harmonize(Xtr, study[tr], None)
            Xte, _ = harmonize(Xte, study[te], scalers)
            if depth_orthogonalise:
                if depth is None:
                    raise ValueError(
                        "depth_orthogonalise=True needs the depths")
                Xtr, Xte = orthogonalise_depth(Xtr, Xte, study[tr],
                                              study[te], depth[tr], depth[te])
            n_components = int(min(pca_n, min(Xtr.shape[0], Xtr.shape[1])))
            pca = PCA(n_components=n_components, random_state=seed)
            pca.fit(Xtr)
            oof[te] = fit_predict("lr", pca.transform(Xtr), y[tr],
                                   pca.transform(Xte), seed)
            if external_matrix is not None:
                Xex, scalers_ex = harmonize(external_matrix.copy(),
                                            external_study, scalers)
                if depth_orthogonalise:
                    Xex, _ = orthogonalise_depth(
                        Xtr.copy(), Xex, study[tr], external_study,
                        depth[tr], external_depth)
                external_scores.append(
                    fit_predict("lr", pca.transform(Xtr), y[tr],
                                pca.transform(Xex), seed))
        seed_scores.append(oof)
        from sklearn.metrics import roc_auc_score

        per_seed_auc[seed] = float(roc_auc_score(y, oof))

    scores = np.asarray(seed_scores)
    pooled = scores.mean(axis=0)
    from sklearn.metrics import roc_auc_score

    result = {
        "pooled_scores": pooled,
        "per_seed_scores": scores,
        "per_seed_auc": per_seed_auc,
        "pooled_auc": float(roc_auc_score(y, pooled)),
        "mean_auc": float(np.mean(list(per_seed_auc.values()))),
        "std_auc": float(np.std(list(per_seed_auc.values()), ddof=0)),
    }
    if external_scores:
        ext = np.asarray(external_scores)
        result["external_pooled_scores"] = ext.mean(axis=0)
        result["external_per_seed_scores"] = ext
        # The single-model variant: the benchmark's own test rows are
        # each scored by ONE fold model, while an external row is out of
        # sample for EVERY fold and is therefore scored by their average.
        # Averaging reduces variance, which flatters the external arm, so
        # the first fold's scores are reported too and the comparison can
        # be read without that advantage.
        result["external_first_fold_scores"] = ext[0]
    return result
