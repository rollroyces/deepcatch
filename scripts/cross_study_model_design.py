#!/usr/bin/env python3
"""AI-driven model design on the cross-study fragmentomics benchmark.

Why this exists
---------------
The repository's headline fragmentomics number -- pooled cross-study OOF AUC
**0.9684 ± 0.0027** over 627 samples from two publications (Jiang 2015 and
Cristiano 2019) -- comes from a *design choice*, not from a search: the
5-channel DELFI profile is reduced by PCA inside every fold and scored by a
logistic regression. Nothing in the repository asks whether a different
model design does better on the same data under the same protocol.

That is the question this script asks. It is deliberately not a search for
the best number: every arm runs on the SAME features, the SAME folds, the
SAME harmonization and the SAME representation, so the only thing that
changes between arms is the model design. The arms are:

* ``lr`` -- the baseline: logistic regression on fold-internal PCA-200
  components, trained with the log-loss. Reproduces the committed headline.
* ``ranking`` -- the same representation, trained with a **pairwise ranking
  (AUC-surrogate) loss** instead of the log-loss. The metric is the AUC, so
  the objective should be the AUC.
* ``lda`` -- the same representation, compressed with a **supervised**
  projection (shrinkage LDA) instead of the unsupervised one.
* ``gbm`` -- the same representation, scored by a **nonlinear** model
  (histogram gradient boosting), so channel interactions are available.
* ``lr_5mb_flat`` -- the matched baseline for the CNN arm: logistic
  regression on the same flat 5 Mb profile the CNN reads.
* ``cnn_5mb`` -- a **1D convolutional network over the genome-axis profile**:
  the per-bin ratio and coverage profiles read as a sequence, so local shape
  across neighbouring bins is available to the model. This is the arm a
  channel-wise linear model cannot express.
* ``blend`` -- the rank-mean of the five model arms' out-of-fold scores.

Controls, because an AUC without them is not a result:

* the **foldwise permuted-label null** for the baseline and for the best
  arm (the labels are permuted inside the same fold blocks, so the fold
  structure and the representation are untouched);
* the **true-confound control** -- cancer = Jiang only, healthy = Cristiano
  only -- which must collapse, because a model that separates two studies
  has separated the study, not the cancer.

What this does not do
---------------------
It does not claim a new biological feature, and it does not touch the
manuscript's numbers. It reports what a model-design change does to the
benchmark's AUC, measured on the same protocol the benchmark already uses.

Usage:
    python scripts/cross_study_model_design.py \\
        --out-json results/cross_study_model_design_base.json
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from datetime import datetime, timezone

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import rankdata
from scipy.stats import t as student_t
from sklearn.decomposition import PCA
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(_HERE)
for _path in (_REPO, _HERE):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from representation import (  # noqa: E402
    DEFAULT_REPRESENTATION,
    REPRESENTATIONS,
)

from _paths import FEATURES_DIR, LABELS_TSV, SIBLING_PIPELINE  # noqa: E402
from cross_study_finallydb import (  # noqa: E402
    DEFAULT_PCA_N, DEFAULT_SEEDS, apply_cell_line_filter, load_labels_multiclass,
)

REPO_GC_NPY = os.path.join(_REPO, "data", "reference", "hg38_100kb_gc_per_bin.npy")
SIBLING_GC_NPY = str(SIBLING_PIPELINE / "data" / "references" / "hg38_100kb_gc.npy")

MODEL_ARMS = ("lr", "ranking", "lda", "pls", "gbm", "lr_5mb_flat", "cnn_5mb")
NN_ARMS = ("lr_5mb_flat", "cnn_5mb")


# --------------------------------------------------------------------------- #
# The protocol, shared by every arm.
# --------------------------------------------------------------------------- #

def harmonize(X, study_arr, scalers=None):
    """Per-study z-score, fitted on the train rows only.

    The semantics of the pipeline's ``train_classifier._harmonize``: a
    StandardScaler fitted on the training rows of each study, applied to
    every row of that study. Fitted on train, applied to test.
    """
    if scalers is None:
        scalers = {}
        for st in np.unique(study_arr):
            mask = study_arr == st
            if mask.sum() > 1:
                scalers[st] = StandardScaler().fit(X[mask])
    for st, sc in scalers.items():
        mask = study_arr == st
        if mask.any():
            X[mask] = sc.transform(X[mask])
    return X, scalers


def fit_ranking_linear(X, y, l2: float = 1.0, max_pairs: int = 20000,
                        seed: int = 0) -> np.ndarray:
    """A linear model trained on the pairwise logistic (AUC surrogate) loss.

    The log-loss asks the model to estimate a probability; the metric is the
    rank statistic. The pairwise loss asks for what the metric measures: every
    (positive, negative) pair contributes softplus(-(s_pos - s_neg)), so the
    model is pushed to order positives above negatives instead of to
    calibrate. Pairs are sampled, with a fixed seed, to keep the problem
    small.
    """
    pos, neg = X[y == 1], X[y == 0]
    rng = np.random.default_rng(seed)
    i = rng.integers(0, len(pos), max_pairs)
    j = rng.integers(0, len(neg), max_pairs)
    diff = (pos[i] - neg[j]).astype(np.float64)
    dim = diff.shape[1]

    def objective(w):
        margins = diff @ w
        loss = np.logaddexp(0.0, -margins).mean() + l2 * float(w @ w)
        grad = -(diff * expit(-margins)[:, None]).mean(axis=0) + 2 * l2 * w
        return loss, grad

    result = minimize(objective, np.zeros(dim), jac=True, method="L-BFGS-B",
                      options={"maxiter": 500})
    return result.x


def fit_predict(arm: str, Xtr, ytr, Xte, seed: int) -> np.ndarray:
    """One arm's fit and prediction, on the shared representation."""
    if arm == "lr":
        model = LogisticRegression(max_iter=2000).fit(Xtr, ytr)
        return model.predict_proba(Xte)[:, 1]
    if arm == "ranking":
        w = fit_ranking_linear(Xtr, ytr, seed=seed)
        return expit(Xte @ w)
    if arm == "lda":
        model = LinearDiscriminantAnalysis(
            solver="lsqr", shrinkage="auto").fit(Xtr, ytr)
        return model.predict_proba(Xte)[:, 1]
    if arm == "pls":
        from sklearn.cross_decomposition import PLSRegression
        model = PLSRegression(n_components=20, scale=False).fit(Xtr, ytr)
        return LogisticRegression(max_iter=2000).fit(
            model.transform(Xtr), ytr).predict_proba(
                model.transform(Xte))[:, 1]
    if arm == "gbm":
        model = HistGradientBoostingClassifier(
            max_iter=300, learning_rate=0.06, max_leaf_nodes=15,
            l2_regularization=1.0, early_stopping=False,
            random_state=seed).fit(Xtr, ytr)
        return model.predict_proba(Xte)[:, 1]
    raise ValueError(f"unknown arm: {arm}")


def cnn_predict_proba(Xtr, ytr, Xte, seed: int) -> np.ndarray:
    """A 1D convolutional network over the genome-axis profile.

    The input is (n_samples, n_channels, n_bins): the per-bin ratio and
    coverage profiles, so the network reads neighbouring bins together and
    can use local shape that a channel-wise model cannot. Trained with the
    binary cross-entropy, Adam, fixed seed, deterministic ordering.
    """
    import torch
    from torch import nn

    torch.manual_seed(seed)
    torch.use_deterministic_algorithms(True, warn_only=True)

    class ProfileCNN(nn.Module):
        def __init__(self, channels: int):
            super().__init__()
            self.net = nn.Sequential(
                nn.Conv1d(channels, 32, kernel_size=15, stride=2, padding=7),
                nn.BatchNorm1d(32), nn.GELU(),
                nn.Conv1d(32, 64, kernel_size=9, stride=2, padding=4),
                nn.BatchNorm1d(64), nn.GELU(),
                nn.Conv1d(64, 64, kernel_size=7, stride=4, padding=3),
                nn.BatchNorm1d(64), nn.GELU(),
            )
            self.head = nn.Sequential(
                nn.Linear(64, 32), nn.GELU(), nn.Dropout(0.2),
                nn.Linear(32, 1),
            )

        def forward(self, x):
            h = self.net(x)
            h = h.amax(dim=2)
            return self.head(h).squeeze(1)

    xtr = torch.tensor(Xtr, dtype=torch.float32)
    xte = torch.tensor(Xte, dtype=torch.float32)
    ytr_t = torch.tensor(ytr.astype(np.float32))
    model = ProfileCNN(Xtr.shape[1])
    optimiser = torch.optim.Adam(model.parameters(), lr=3e-3, weight_decay=1e-4)
    loss_fn = nn.BCEWithLogitsLoss()
    generator = torch.Generator().manual_seed(seed)
    n = len(xtr)
    batch = 64
    model.train()
    for _ in range(60):
        order = torch.randperm(n, generator=generator)
        for start in range(0, n, batch):
            idx = order[start:start + batch]
            optimiser.zero_grad()
            logits = model(xtr[idx])
            loss = loss_fn(logits, ytr_t[idx])
            loss.backward()
            optimiser.step()
    model.eval()
    with torch.no_grad():
        return torch.sigmoid(model(xte)).numpy()


def run_protocol(X, y, st, seeds, pca_n, arms, profiles=None,
                 pca_seed_offset=0):
    """5-seed x 5-fold OOF scores for every arm.

    The PCA pass is shared by the arms on purpose: the arms must differ in
    the model design and in nothing else. The fold components are cached so
    the null control can reuse them.
    """
    oof = {arm: np.zeros(len(y)) for arm in arms}
    per_seed = {arm: [] for arm in arms}
    seed_vectors = {}
    cache = {}
    for sd in seeds:
        cv = StratifiedKFold(5, shuffle=True, random_state=sd)
        seed_oof = {arm: np.zeros(len(y)) for arm in arms}
        for fold, (tr, te) in enumerate(cv.split(X, y)):
            Xtr = X[tr].copy()
            Xte = X[te].copy()
            Xtr, scalers = harmonize(Xtr, st[tr], None)
            Xte, _ = harmonize(Xte, st[te], scalers)
            max_pca = min(Xtr.shape[0], Xtr.shape[1])
            pca = PCA(n_components=min(pca_n, max_pca),
                      random_state=sd + pca_seed_offset).fit(Xtr)
            Ptr = pca.transform(Xtr)
            Pte = pca.transform(Xte)
            cache[(sd, fold)] = (tr, te, Ptr, Pte)
            for arm in arms:
                if arm in NN_ARMS:
                    continue
                seed_oof[arm][te] = fit_predict(arm, Ptr, y[tr], Pte, sd)
            if profiles is not None and any(a in arms for a in NN_ARMS):
                prof_tr = profiles[tr].astype(np.float32)
                prof_te = profiles[te].astype(np.float32)
                mean = prof_tr.mean(axis=(0, 2), keepdims=True)
                std = prof_tr.std(axis=(0, 2), keepdims=True) + 1e-8
                prof_tr = (prof_tr - mean) / std
                prof_te = (prof_te - mean) / std
                if "lr_5mb_flat" in arms:
                    seed_oof["lr_5mb_flat"][te] = fit_predict(
                        "lr", prof_tr.reshape(len(tr), -1), y[tr],
                        prof_te.reshape(len(te), -1), sd)
                if "cnn_5mb" in arms:
                    seed_oof["cnn_5mb"][te] = cnn_predict_proba(
                        prof_tr, y[tr], prof_te, sd)
        seed_vectors[sd] = {arm: seed_oof[arm].copy() for arm in arms}
        for arm in arms:
            per_seed[arm].append(float(roc_auc_score(y, seed_oof[arm])))
            oof[arm] += seed_oof[arm]
    for arm in arms:
        oof[arm] /= len(seeds)
    return oof, per_seed, cache, seed_vectors


def rank_mean(score_vectors) -> np.ndarray:
    """The mean of the arms' rank-transformed scores."""
    from scipy.stats import rankdata
    stacked = np.vstack([rankdata(v) / len(v) for v in score_vectors])
    return stacked.mean(axis=0)


def auc_rank(y, scores) -> float:
    """The rank AUC with ties averaged."""
    y = np.asarray(y)
    scores = np.asarray(scores, dtype=float)
    pos = y == 1
    n_pos, n_neg = int(pos.sum()), int((~pos).sum())
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    ranks = rankdata(scores)
    return float((ranks[pos].sum() - n_pos * (n_pos + 1) / 2.0)
                 / (n_pos * n_neg))


def paired_test(a, b):
    """A paired t-test over the per-seed AUCs, the repository's convention."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    diff = a - b
    n = len(diff)
    mean = float(diff.mean())
    if n < 2 or diff.std() == 0:
        return {"mean_delta": mean, "t": None, "p": None,
                "wins": int((diff > 0).sum()), "n_seeds": n}
    se = diff.std(ddof=1) / np.sqrt(n)
    t_stat = mean / se
    p = 2 * (1 - student_t.cdf(abs(t_stat), df=n - 1))
    return {"mean_delta": round(mean, 6), "t": round(float(t_stat), 4),
            "p": round(float(p), 6), "wins": int((diff > 0).sum()),
            "n_seeds": n}


def shuffled_label_null(cache, y, st, seeds, arm, profiles=None):
    """The foldwise permuted-label null, on the cached fold components.

    The representation is unsupervised, so the cached PCA stays valid: the
    labels are permuted inside the same fold blocks and the arm is refitted.
    """
    from src.foundation.label_control import (assert_not_degenerate,
                                              foldwise_permuted_labels)
    folds = [cache[(sd, fold)][:2] for sd in seeds
             for fold in range(5)]
    y_perm = foldwise_permuted_labels(y, folds, seed=20261208)
    assert_not_degenerate(y, y_perm)
    oof = np.zeros(len(y))
    for sd in seeds:
        for fold in range(5):
            tr, te, Ptr, Pte = cache[(sd, fold)]
            if arm == "cnn_5mb":
                if profiles is None:
                    raise ValueError("the CNN null needs the per-bin profile")
                prof_tr = profiles[tr].astype(np.float32)
                prof_te = profiles[te].astype(np.float32)
                mean = prof_tr.mean(axis=(0, 2), keepdims=True)
                std = prof_tr.std(axis=(0, 2), keepdims=True) + 1e-8
                oof[te] += cnn_predict_proba(
                    (prof_tr - mean) / std, y_perm[tr], (prof_te - mean) / std, sd)
            else:
                oof[te] += fit_predict(arm, Ptr, y_perm[tr], Pte, sd)
    return round(float(roc_auc_score(y_perm, oof / len(seeds))), 4)


def load_profiles(sample_ids, feat_dir):
    """The per-bin 5 Mb profile: (n_samples, 2, n_bins)."""
    ratio, coverage = [], []
    for sid in sample_ids:
        ratio.append(np.load(os.path.join(
            feat_dir, f"{sid}.delfi_5mb_ratio.npy")))
        coverage.append(np.load(os.path.join(
            feat_dir, f"{sid}.delfi_5mb_coverage.npy")))
    ratio = np.asarray(ratio, dtype=np.float32)
    coverage = np.asarray(coverage, dtype=np.float32)
    return np.stack([ratio, coverage], axis=1)


def motif_availability(sample_ids, y, feat_dir):
    """Which samples carry a cached motif vector, and what the availability
    bit alone says about the class.

    The motif block is zero-filled for the samples whose vector is not
    cached, so "is this block non-empty" is a property of the sample, not
    of the assay. It has to be measured rather than assumed, because a bit
    that correlates with the class would turn the block into a label
    proxy.
    """
    have = np.array(
        [os.path.exists(os.path.join(feat_dir, f"{n}.motifs.npy"))
         for n in sample_ids], dtype=bool)
    n_cancer = int(y[have].sum())
    n_healthy = int((1 - y[have]).sum())
    pos, neg = y == 1, y == 0
    p, n = have[pos].astype(float), have[neg].astype(float)
    auc = float((p[:, None] < n[None, :]).mean()
                + 0.5 * float((p[:, None] == n[None, :]).mean()))
    return {
        "n_samples": int(len(sample_ids)),
        "n_with_a_cached_motif_vector": int(have.sum()),
        "of_which_cancer": n_cancer,
        "of_which_healthy": n_healthy,
        "availability_bit_auc_as_a_cancer_score": round(auc, 4),
        "reading": "0.5 means the availability bit carries no class "
                   "information, so it is not a label proxy.",
    }


def availability_group_auc(y, score, have):
    """The out-of-fold AUC inside the samples that carry a motif vector and
    inside the ones that do not.

    A zero-filled block makes the samples that have a vector individually
    identifiable to a linear model, so those samples' training labels can be
    memorised and carried into their own test folds. If the lift is
    concentrated in that group, the configuration's advantage is a
    memorisation effect, not a representation gain.
    """
    out = {}
    for name, mask in (("with_a_cached_motif_vector", have),
                       ("without_one", ~have)):
        yy = y[mask]
        if len(yy) == 0 or yy.min() == yy.max():
            out[name] = None
            continue
        out[name] = {"n": int(mask.sum()), "n_cancer": int(yy.sum()),
                     "auc": round(auc_rank(yy, score[mask]), 4)}
    return out


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--features-dir", default=str(FEATURES_DIR))
    ap.add_argument("--labels-multiclass", default=str(LABELS_TSV))
    ap.add_argument("--gc-npy", default=None,
                    help="the per-bin GC reference (30894 bins)")
    ap.add_argument("--publications", nargs="+", default=["6", "8"])
    ap.add_argument("--seeds", type=int, nargs="+", default=DEFAULT_SEEDS)
    ap.add_argument("--pca", type=int, default=DEFAULT_PCA_N)
    ap.add_argument("--out-json",
                    default="results/cross_study_model_design_base.json")
    ap.add_argument("--skip-cnn", action="store_true")
    ap.add_argument("--representation",
                    choices=REPRESENTATIONS,
                    default=DEFAULT_REPRESENTATION,
                    help="which coverage channel the arms are fitted on "
                         "(docs/beachhead/GC_ARM_DECISION.md)")
    ap.add_argument("--feature-set", choices=("base", "motifs"), default="base",
                    help="'motifs' appends the 256-dim 4-mer end-motif block "
                         "to the GC-corrected 5-channel profile")
    ap.add_argument("--pca-seed-offset", type=int, default=0,
                    help="shift the PCA solver's random_state: the probe for "
                         "how much of the AUC depends on the randomised "
                         "solver's approximation rather than on the features")
    ap.add_argument("--feature-control",
                    choices=("none", "noise", "sparse-noise"),
                    default="none",
                    help="'noise' appends 256 random columns to the base "
                         "matrix: the mechanism control for the motif block")
    ap.add_argument("--motif-control", choices=("none", "shuffled"),
                    default="none",
                    help="'shuffled' permutes the motif vectors among the "
                         "samples that have one: the availability pattern "
                         "survives, the content does not")
    ap.add_argument("--motif-cohort-mode", default="zero_fill",
                    choices=("zero_fill", "strict"))
    ap.add_argument("--arms", nargs="+", default=None,
                    help="restrict the arms (default: every arm)")
    ap.add_argument("--protocol-cache", default=None,
                    help="path to cache the fold components and the per-seed "
                         "scores, so a rerun does not retrain the CNN")
    args = ap.parse_args()

    gc_npy = args.gc_npy
    if gc_npy is None:
        gc_npy = REPO_GC_NPY if os.path.exists(REPO_GC_NPY) else SIBLING_GC_NPY
    if not os.path.exists(gc_npy):
        print(f"no GC reference at {gc_npy}; build it with "
              "`python scripts/gc_correction.py build-reference`")
        return 1

    print(f"[1/5] labels: {args.labels_multiclass}")
    labels, studies, disease_class, publication = load_labels_multiclass(
        args.labels_multiclass, set(args.publications))
    apply_cell_line_filter(labels, studies, disease_class, publication)

    sample_ids = sorted(labels)
    sample_ids = [s for s in sample_ids
                  if os.path.exists(os.path.join(
                      args.features_dir, f"{s}.delfi_5mb_ratio.npy"))]
    print(f"[2/5] features: {args.features_dir} (GC reference {gc_npy}, "
          f"feature set: {args.feature_set})")
    from load5_with_motifs import MOTIF_DIM
    if args.feature_set == "motifs":
        if args.representation == "per-sample-normalised":
            from load5_with_motifs import (
                load5_per_sample_normalised_with_motifs_cv)
            X, y, st = load5_per_sample_normalised_with_motifs_cv(
                labels, studies, args.features_dir, seeds=args.seeds,
                cohort_mode=args.motif_cohort_mode)
        else:
            from load5_with_motifs import load5_gc_corrected_with_motifs_cv
            X, y, st = load5_gc_corrected_with_motifs_cv(
                labels, studies, args.features_dir, seeds=args.seeds,
                cohort_mode=args.motif_cohort_mode, gc_npy=gc_npy)
        if args.motif_control == "shuffled":
            # The control for the motif block: permute the motif vectors
            # among the samples that HAVE one, so the availability pattern
            # is preserved and only the content is destroyed. If the AUC
            # stays where it is, the lift was the availability pattern; if
            # it falls back to the baseline, the vectors carried the signal.
            motif_block = X[:, -MOTIF_DIM:]
            present = np.where(np.abs(motif_block).sum(axis=1) > 0)[0]
            rng = np.random.default_rng(args.seeds[0])
            order = rng.permutation(len(present))
            permuted = np.zeros_like(motif_block)
            permuted[present] = motif_block[present][order]
            X = np.hstack([X[:, :-MOTIF_DIM], permuted])
            print(f"      (motif control: {len(present)} vectors permuted "
                  f"among the samples that have one)")
    elif args.representation == "per-sample-normalised":
        from load5_gc_corrected import load5_gc_corrected
        X, y, st = load5_gc_corrected(
            labels, studies, args.features_dir, gc_corrected=False)
    else:
        from load5_gc_corrected import load5_gc_corrected_cv
        X, y, st = load5_gc_corrected_cv(
            labels, studies, args.features_dir, seeds=args.seeds, gc_npy=gc_npy)
    if args.feature_control in ("noise", "sparse-noise"):
        # Two controls on the BASE matrix, with no motif block at all.
        #   noise        -- 256 dense random columns: does the matrix's
        #                   shape alone move the AUC?
        #   sparse-noise -- the same 256 columns, zero for every sample
        #                   that has no cached motif vector and random for
        #                   the ones that have: does the zero-fill
        #                   STRUCTURE alone move it?
        rng = np.random.default_rng(args.seeds[0])
        block = rng.normal(size=(X.shape[0], MOTIF_DIM))
        if args.feature_control == "sparse-noise":
            have = np.array(
                [os.path.exists(os.path.join(args.features_dir,
                                             f"{n}.motifs.npy"))
                 for n in sample_ids], dtype=bool)
            block[~have] = 0.0
            print(f"      (feature control: {MOTIF_DIM} columns, zero for the "
                  f"{int((~have).sum())} samples without a cached motif "
                  f"vector and random for the other {int(have.sum())})")
        else:
            print(f"      (feature control: {MOTIF_DIM} dense noise columns "
                  f"appended to the base matrix, no motif block)")
        X = np.hstack([X, block])
    print(f"      X.shape={X.shape}, cancer={(y == 1).sum()}, "
          f"healthy={(y == 0).sum()}, studies={sorted(set(st.tolist()))}")

    assert len(sample_ids) == X.shape[0], (
        f"sample order reconstruction failed: {len(sample_ids)} vs "
        f"{X.shape[0]}")

    # The arms that read the per-bin profile need that profile. When it is
    # unavailable the arms are dropped rather than left to score nothing:
    # an arm with no features is an AUC of exactly 0.5, which looks like a
    # measurement and is not one.
    profiles = None
    arms = [a for a in MODEL_ARMS if a not in NN_ARMS]
    if args.arms:
        arms = [a for a in arms if a in args.arms]
    if not args.skip_cnn and "cnn_5mb" in (args.arms or MODEL_ARMS):
        try:
            profiles = load_profiles(sample_ids, args.features_dir)
            arms = list(MODEL_ARMS)
        except Exception as exc:  # pragma: no cover - torch may be absent
            print(f"      CNN arm unavailable ({exc}); continuing without it")

    print(f"[3/5] protocol: {len(args.seeds)} seeds x 5 folds, PCA-{args.pca}, "
          f"arms={arms}")
    started = time.time()
    cache_path = args.protocol_cache
    if cache_path and os.path.exists(cache_path):
        blob = np.load(cache_path, allow_pickle=True)
        oof = {a: blob[f"oof_{a}"] for a in arms}
        per_seed = {a: list(blob[f"seed_{a}"]) for a in arms}
        cache = {tuple(int(v) for v in key.split(",")): (
            blob[f"tr_{i}"], blob[f"te_{i}"], blob[f"ptr_{i}"], blob[f"pte_{i}"])
            for i, key in enumerate(blob["fold_keys"])}
        seed_vectors = {int(sd): {a: blob[f"sv_{sd}_{a}"] for a in arms}
                        for sd in blob["seed_ids"]}
        print(f"      loaded the cached protocol from {cache_path}")
    else:
        oof, per_seed, cache, seed_vectors = run_protocol(
            X, y, st, args.seeds, args.pca, arms, profiles,
            pca_seed_offset=args.pca_seed_offset)
        if cache_path:
            blob = {}
            for a in arms:
                blob[f"oof_{a}"] = oof[a]
                blob[f"seed_{a}"] = np.asarray(per_seed[a])
            for i, key in enumerate(sorted(cache)):
                tr, te, Ptr, Pte = cache[key]
                blob[f"tr_{i}"], blob[f"te_{i}"] = tr, te
                blob[f"ptr_{i}"], blob[f"pte_{i}"] = Ptr, Pte
            blob["fold_keys"] = np.asarray(
                [",".join(str(v) for v in k) for k in sorted(cache)])
            blob["seed_ids"] = np.asarray(sorted(seed_vectors))
            for sd in seed_vectors:
                for a in arms:
                    blob[f"sv_{sd}_{a}"] = seed_vectors[sd][a]
            np.savez_compressed(cache_path, **blob)
            print(f"      cached the protocol to {cache_path}")
    print(f"      done in {time.time() - started:.1f}s")

    pooled = {arm: round(float(roc_auc_score(y, oof[arm])), 4) for arm in arms}
    print(f"[4/5] pooled OOF AUC: {pooled}")

    # The blends: the rank-mean of the arms' out-of-fold scores, per seed
    # and pooled. The rank transform puts probabilities and ranking scores
    # on one scale without fitting anything.
    #   blend        -- every arm, including the profile-reading ones
    #   blend_models -- the arms the true-confound control also runs, so the
    #                  control can be measured on the same ensemble
    model_arm_names = [a for a in arms if a not in NN_ARMS]
    # The gradient-boosting arm fails the true-confound control in one
    # direction, so the ensemble that excludes it is measured separately:
    # that is the one whose lift can be attributed to the cancer signal.
    clean_arm_names = [a for a in model_arm_names if a != "gbm"]
    for name, members in (("blend", list(arms)),
                          ("blend_models", model_arm_names),
                          ("blend_clean", clean_arm_names)):
        blend_per_seed = []
        for sd in args.seeds:
            vectors = [seed_vectors[sd][a] for a in members]
            blend_per_seed.append(float(roc_auc_score(y, rank_mean(vectors))))
        blend_pooled = rank_mean([oof[a] for a in members])
        pooled[name] = round(float(roc_auc_score(y, blend_pooled)), 4)
        per_seed[name] = blend_per_seed

    print(f"[5/5] controls ...")
    nulls = {}
    null_cache = (args.protocol_cache + ".nulls.json"
                  if args.protocol_cache else None)
    if null_cache and os.path.exists(null_cache):
        with open(null_cache) as handle:
            nulls = json.load(handle)
        print(f"      loaded the cached nulls from {null_cache}")
    else:
        for arm in ("lr", "cnn_5mb") if "cnn_5mb" in arms else ("lr",):
            nulls[arm] = shuffled_label_null(cache, y, st, args.seeds, arm,
                                            profiles)
            print(f"      permuted-label null, {arm}: {nulls[arm]}")
        if null_cache:
            with open(null_cache, "w") as handle:
                json.dump(nulls, handle, indent=2)

    # The true-confound control: cancer = Jiang only, healthy = Cristiano
    # only. The class is then the study, and a model that separates them has
    # separated the study. With the per-study harmonization in place the
    # separation has to collapse -- and it has to collapse for EVERY arm,
    # including the ones that look better than the baseline.
    confound_arms = [a for a in arms if a not in NN_ARMS]
    studies_present = sorted(set(st.tolist()))
    confound = {"definition": "cancer = one study, healthy = the other",
                "studies": studies_present, "arms": {}}
    if len(studies_present) == 2:
        for left, right in ((studies_present[0], studies_present[1]),
                            (studies_present[1], studies_present[0])):
            mask = ((y == 1) & (st == left)) | ((y == 0) & (st == right))
            sub_oof, sub_seed, _, _ = run_protocol(
                X[mask], y[mask], st[mask], args.seeds, args.pca,
                confound_arms, None,
                pca_seed_offset=args.pca_seed_offset)
            key = f"cancer_{left}_healthy_{right}"
            confound["arms"].setdefault(key, {})
            for arm in confound_arms:
                confound["arms"][key][arm] = round(
                    float(roc_auc_score(y[mask], sub_oof[arm])), 4)
            # The ensemble needs its own control: an ensemble that mixes a
            # study detector with cancer detectors inherits the detector.
            confound["arms"][key]["blend_models"] = round(float(
                roc_auc_score(y[mask], rank_mean(
                    [sub_oof[a] for a in confound_arms]))), 4)
            confound["arms"][key]["blend_clean"] = round(float(
                roc_auc_score(y[mask], rank_mean(
                    [sub_oof[a] for a in confound_arms if a != "gbm"]))), 4)
            print(f"      true-confound {left}/{right}: "
                  + ", ".join(f"{a}={confound['arms'][key][a]}"
                              for a in confound_arms
                              for key in confound["arms"]
                              if key.endswith(f"healthy_{right}")))

    payload = {
        "schema_version": "1.0",
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "question": "Does an AI-driven model design raise the cross-study "
                    "fragmentomics AUC over the repository's PCA + logistic "
                    "regression baseline, on the same features, the same "
                    "folds and the same protocol?",
        "protocol": {
            "cohort": "FinaleDB publications 6 (Jiang 2015) + 8 (Cristiano 2019)",
            "n_samples": int(X.shape[0]),
            "n_cancer": int((y == 1).sum()),
            "n_healthy": int((y == 0).sum()),
            "feature_set": (
                "5-channel DELFI with the per-sample-normalised 100 kb "
                "coverage channel" if args.representation
                == "per-sample-normalised" else
                "5-channel DELFI with the GC-corrected 100 kb "
                "coverage channel") + (
                    " + the 256-dim 4-mer end-motif block"
                    if args.feature_set == "motifs" else ""),
            "coverage_channel": args.representation,
            "harmonization": "per-study z-score, fitted on the train fold",
            "representation": f"PCA-{args.pca} fitted inside every fold",
            "cv": "5-fold StratifiedKFold, pooled over seeds",
            "seeds": list(args.seeds),
            "arms": arms + ["blend", "blend_models", "blend_clean"],
            "motif_control": args.motif_control,
            "gc_reference": ("the repository's per-bin reference"
                             if gc_npy == REPO_GC_NPY
                             else "the sibling pipeline's per-bin reference"),
        },
        "headline_auc_mean_per_seed": {
            arm: {"mean": round(float(np.mean(per_seed[arm])), 4),
                  # The repository's artifacts report the spread over the seeds
            # with ddof=0, so the same convention is used here: a figure
            # that means one thing in the artifacts must mean the same
            # thing in the documents that quote it.
            "std": round(float(np.std(per_seed[arm], ddof=0)), 4)}
            for arm in per_seed
        },
        "pooled_score_auc": pooled,
        "motif_availability": (
            motif_availability(sample_ids, y, args.features_dir)
            if args.feature_set == "motifs" else None),
        "availability_group_auc": (
            availability_group_auc(
                y, oof["lr"],
                np.array([os.path.exists(os.path.join(
                    args.features_dir, f"{n}.motifs.npy"))
                    for n in sample_ids], dtype=bool))
            if args.feature_set == "motifs" else None),
        "per_seed_auc": {arm: [round(v, 6) for v in values]
                         for arm, values in per_seed.items()},
        "paired_vs_baseline": {
            arm: paired_test(per_seed[arm], per_seed["lr"])
            for arm in per_seed if arm != "lr"
        },
        "controls": {
            "foldwise_permuted_label_null_auc": nulls,
            "true_confound": confound,
            "reading": "A permuted-label null near 0.5 is what makes the "
                       "measured AUC readable; the representation is "
                       "unsupervised, so the cached fold components stay "
                       "valid under the permutation.",
        },
    }

    os.makedirs(os.path.dirname(args.out_json) or ".", exist_ok=True)
    with open(args.out_json, "w") as handle:
        json.dump(payload, handle, indent=2)
        handle.write("\n")
    print(f"\n  wrote {args.out_json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
