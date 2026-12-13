"""The beachhead's longitudinal feature schema, its arms, and its harness.

Why this module exists
-----------------------
The beachhead is a *longitudinal* question: a patient with an indeterminate
liver nodule (LI-RADS 3, and a selected LR-4) is drawn twice, 6 to 12 weeks
apart, and the two cfDNA fragmentomics profiles are read together to estimate
the risk of HCC within 12 months. Every component of that product needs a
declared input, a declared transformation and a declared comparison, and none
of the three exists in the repository today.

This module provides the three:

* **the schema** -- what one draw contributes, what the clinical layer
  contributes, and what the delta between two draws is;
* **the arms** -- LI-RADS + AFP, GALAD, cfDNA single-sample, clinical + cfDNA
  combined, and cfDNA longitudinal-delta, all scored on the same folds;
* **the harness** -- the fold machinery, with the harmonisation fitted on the
  training patients only.

What this module does NOT do
----------------------------
It does not report a clinical performance. **No cohort available to this
repository contains a patient with two draws**: every specimen in every
public cohort here is a single time point. There is therefore no measured
longitudinal number to report, and the module is written so that it cannot
produce one by accident -- see ``scripts/beachhead_longitudinal.py``, whose
every output is labelled ``simulation``.

The harmonisation, and why it is the whole ballgame
---------------------------------------------------
A raw difference between two draws is not a quantity that means anything: the
two libraries differ in depth, in GC content and in batch, and each of those
moves the fragment profile by more than a tumour does. The delta that is
comparable is the delta of *reference-normalised* features -- each draw
z-scored against a reference distribution fitted on the TRAINING patients'
baseline draws -- and the reference is fitted on the training patients only,
so no test patient's own baseline draw enters the normalisation it is then
scored by.

A second convention matters here: **a missing clinical input fails closed.**
An arm that needs AFP-L3% and DCP and is given neither does not quietly
become "cfDNA-only" and then get reported as "GALAD"; it raises. The
beachhead's whole claim is a comparison, and a comparison arm that silently
degrades is worse than no comparison arm at all.
"""
from __future__ import annotations

import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

SCHEMA_VERSION = "1.0"

# --------------------------------------------------------------------------
# The cfDNA layer: what one draw contributes
# --------------------------------------------------------------------------
# These are the summary features the longitudinal delta is DEFINED on. The
# full representation is 63,246 numbers per sample (the five channels: 5 Mb
# ratio and coverage, 100 kb ratio and coverage, and the 196 end-motif
# fractions), and a delta over 63,246 numbers is neither interpretable nor
# stable -- every one of those numbers moves with the library's depth. The
# schema therefore reduces each draw to seven interpretable summaries before
# the difference is taken.
#
# `delfi_100kb_meanlen` is the one the benchmark computes and never uses: the
# fragment-length axis (Jiang's "shortening"). A repeat draw is the only
# place where a *change* in that axis can be observed, which is why it is
# the first entry here.
CFDNA_DRAW_FEATURES: Tuple[Tuple[str, str, str], ...] = (
    ("len_mean", "bp",
     "median fragment length across the 100 kb bins (delfi_100kb_meanlen)"),
    ("len_short_frac", "fraction",
     "fraction of fragments shorter than 150 bp"),
    ("cn_median", "ratio",
     "median of the 5 Mb copy-number ratio profile"),
    ("cn_iqr", "ratio",
     "interquartile range of the 5 Mb copy-number ratio profile"),
    ("short_ratio_median", "ratio",
     "median of the 100 kb short/long ratio profile"),
    ("motif_entropy", "nats",
     "entropy of the 196-dimensional end-motif distribution"),
    ("motif_top1_share", "fraction",
     "largest single end-motif share"),
)

CFDNA_DRAW_FEATURE_NAMES: Tuple[str, ...] = tuple(
    name for name, _, _ in CFDNA_DRAW_FEATURES)

# --------------------------------------------------------------------------
# The clinical layer: what the cohort has to hand over
# --------------------------------------------------------------------------
# `required_for` says which arm refuses to be built without the field. The
# list is the ingestion contract: nothing here exists in any cohort this
# repository can read, and every one of these fields has to arrive with the
# specimens.
CLINICAL_INPUTS: Tuple[Tuple[str, str, str, str], ...] = (
    ("li_rads", "LI-RADS category (3, 4, 5, M, TIV)",
     "the imaging arm and the inclusion rule",
     "liras_afp"),
    ("afp_ng_ml", "AFP in ng/mL",
     "the imaging arm and GALAD", "liras_afp"),
    ("afp_l3_pct", "AFP-L3 in %",
     "the GALAD score", "galad"),
    ("dcp_ng_ml", "des-gamma-carboxy prothrombin (PIVKA-II) in ng/mL",
     "the GALAD score", "galad"),
    ("age", "years", "the GALAD score", "galad"),
    ("sex", "1 for male, 0 for female", "the GALAD score", "galad"),
    ("nodule_size_mm", "nodule diameter on MRI, mm",
     "the imaging arm, and the size confounder", "liras_afp"),
    ("child_pugh", "A, B or C",
     "the calibration subgroup analysis", "subgroup"),
    ("etiology", "HBV, HCV, alcohol, MASLD or other",
     "the calibration subgroup analysis", "subgroup"),
)

CLINICAL_FIELD_NAMES: Tuple[str, ...] = tuple(
    name for name, _, _, _ in CLINICAL_INPUTS)

# The arms. Each is a set of columns of the patient matrix; the order is the
# order they are reported in.
ARM_NAMES: Tuple[str, ...] = (
    "liras_afp",
    "galad",
    "cfdna_single",
    "combined_clinical_cfdna",
    "longitudinal_delta",
    "longitudinal_delta_raw",
)

ARM_DESCRIPTIONS: Dict[str, str] = {
    "liras_afp":
        "the clinical baseline: LI-RADS category, log AFP and nodule size",
    "galad":
        "the published GALAD score (Luo et al., J Hepatol 2019): "
        "Z = -10.08 + 1.67 x gender + 0.09 x age + 0.04 x AFP-L3 + "
        "2.34 x log10(AFP) + 1.33 x log10(DCP)",
    "cfdna_single":
        "the baseline cfDNA draw only, reference-normalised",
    "combined_clinical_cfdna":
        "the clinical arm and the baseline cfDNA draw together",
    "longitudinal_delta":
        "the baseline cfDNA draw and the reference-normalised change "
        "between the two draws",
    "longitudinal_delta_raw":
        "the same change taken on the RAW features, with no reference "
        "normalisation -- the control for the arm above, because the "
        "difference between the two is the normalisation's contribution",
}


class MissingClinicalInput(ValueError):
    """An arm was asked for a clinical input the cohort does not have.

    This is the fail-closed path: an arm that cannot be built must not
    quietly become a different arm.
    """

    def __init__(self, arm: str, missing: Sequence[str]):
        self.arm = arm
        self.missing = list(missing)
        super().__init__(
            f"the {arm!r} arm needs clinical inputs this cohort does not "
            f"have: {', '.join(self.missing)}. The arm is refused rather "
            "than built from a different set of inputs.")


# --------------------------------------------------------------------------
# Records
# --------------------------------------------------------------------------
@dataclass
class Draw:
    """One blood draw.

    ``reference_group`` names the calibration group the draw belongs to --
    the library preparation batch and the assay conditions it was run
    under. It is the axis the longitudinal normalisation works on: a draw
    is compared to the other draws from the SAME group, because two draws
    from different groups differ by the group, not by the patient.
    """

    draw_id: str
    days_from_baseline: float
    features: Dict[str, float]
    depth: float = 0.0
    gc_median: float = 0.0
    reference_group: str = "default"
    is_reference: bool = False

    def vector(self, names: Sequence[str] = CFDNA_DRAW_FEATURE_NAMES
               ) -> np.ndarray:
        missing = [n for n in names if n not in self.features]
        if missing:
            raise KeyError(f"draw {self.draw_id} is missing {missing}")
        return np.asarray([float(self.features[n]) for n in names], float)


@dataclass
class PatientRecord:
    """One patient: the clinical layer, and the draws."""

    patient_id: str
    label: int                      # 1 = HCC within 12 months
    baseline: Draw
    repeat: Optional[Draw] = None
    clinical: Dict[str, float] = field(default_factory=dict)
    study: str = "synthetic"

    @property
    def has_pair(self) -> bool:
        return self.repeat is not None


def require_clinical(records: Sequence[PatientRecord], arm: str) -> None:
    """Raise unless every record carries the fields the arm needs.

    The check is over the whole cohort, not over one record: an arm whose
    inputs are present for 90% of the cohort is an arm with a 10% hole in
    it, and a hole in a clinical input is filled by imputation in practice.
    """
    needed = _required_clinical_fields(arm)
    missing = [name for name in needed
               if any(name not in (r.clinical or {}) for r in records)]
    if missing:
        raise MissingClinicalInput(arm, missing)


def _required_clinical_fields(arm: str) -> List[str]:
    """The clinical fields an arm refuses to be built without."""
    if arm == "galad":
        wanted = {"galad"}
    elif arm in ("liras_afp", "combined_clinical_cfdna"):
        # The combined arm is the imaging arm plus the baseline draw, so it
        # needs the imaging arm's inputs -- not GALAD's, which are a
        # separate clinical arm.
        wanted = {"liras_afp"}
    else:
        return []
    return [name for name, _, _, required_for in CLINICAL_INPUTS
            if required_for in wanted]


def galad_score(age: float, sex: int, afp_ng_ml: float, afp_l3_pct: float,
                dcp_ng_ml: float) -> float:
    """The published GALAD score.

    Luo Q, et al. "GALAD score for hepatocellular carcinoma: an
    integrated nomogram based on gender, age, AFP, AFP-L3% and DCP".
    J Hepatol 2019;70(1):131-140. The coefficients are the ones used in
    the validation literature, e.g. PMC12576547, which states

        Z = -10.08 + 1.67 x gender + 0.09 x age + 0.04 x AFP-L3
            + 2.34 x log10(AFP) + 1.33 x log10(DCP)

    with gender encoded 1 for male and 0 for female, AFP in ng/mL, AFP-L3
    in % and DCP in ng/mL.
    """
    afp = max(float(afp_ng_ml), 1e-3)
    dcp = max(float(dcp_ng_ml), 1e-3)
    return float(
        -10.08
        + 1.67 * float(sex)
        + 0.09 * float(age)
        + 0.04 * float(afp_l3_pct)
        + 2.34 * np.log10(afp)
        + 1.33 * np.log10(dcp)
    )


# --------------------------------------------------------------------------
# The patient matrix
# --------------------------------------------------------------------------
@dataclass
class PatientMatrix:
    """The features of a cohort of patients, and the arms over them."""

    X: np.ndarray
    y: np.ndarray
    columns: List[str]
    arms: Dict[str, List[int]]
    patient_ids: List[str]
    studies: List[str]
    clinical: List[Dict[str, float]]
    subgroups: Dict[str, np.ndarray]

    def arm_matrix(self, arm: str) -> np.ndarray:
        if arm not in self.arms:
            raise KeyError(f"unknown arm: {arm!r}")
        idx = self.arms[arm]
        return self.X[:, idx]


def _reference_zscores(draws: np.ndarray, reference_mean: np.ndarray,
                       reference_std: np.ndarray) -> np.ndarray:
    return (draws - reference_mean) / np.where(reference_std > 0,
                                               reference_std, 1.0)


def fit_references(records: Sequence[PatientRecord],
                   reference_draws: Optional[Sequence[Draw]] = None
                   ) -> Dict[str, Tuple[np.ndarray, np.ndarray]]:
    """The per-calibration-group reference, for every group in the cohort.

    A reference is the (mean, standard deviation) of the draws in one
    calibration group -- one library-prep batch and assay condition. It is
    what a draw is compared to, and it is why the longitudinal delta is
    taken in calibrated space: two draws from DIFFERENT groups differ by
    the group, and subtracting them raw leaves the group difference in the
    delta.

    **The reference is a QC material, not a set of patients.** Every batch
    in the protocol runs a pooled reference plasma, and the calibration is
    against that. This matters for a reason that is easy to get wrong: if
    the reference were the patient draws of the batch, and the batch
    happened to contain mostly cases, then the calibration would remove the
    signal along with the batch -- the batch offset and the tumour signal
    would be the same number, and normalising it away would normalise the
    signal away with it. A reference material carries the batch and not the
    patient.

    When no reference material is supplied, the patient draws of the group
    are used instead, and the groups with fewer than three draws fall back
    to the pooled reference, because a standard deviation fitted on two
    draws is noise.
    """
    by_group: Dict[str, List[np.ndarray]] = {}
    patient_by_group: Dict[str, List[np.ndarray]] = {}
    for draw in (reference_draws or []):
        by_group.setdefault(draw.reference_group, []).append(draw.vector())
    for record in records:
        for draw in (record.baseline, record.repeat):
            if draw is None:
                continue
            patient_by_group.setdefault(draw.reference_group, []).append(
                draw.vector())
    # The QC material is used ALONE for the groups it covers. Mixing the
    # patients of a batch into their own reference would put the batch's
    # patient mix into the calibration -- and since a retrospective cohort
    # often runs its cases and its controls in different batches, that mix
    # is label-correlated, so the calibration would take the signal away
    # with the batch.
    for group, values in patient_by_group.items():
        if group not in by_group:
            by_group[group] = values
    pooled = [v for values in by_group.values() for v in values]
    pooled_mean = np.mean(np.asarray(pooled, float), axis=0)
    pooled_std = np.std(np.asarray(pooled, float), axis=0, ddof=0)
    references: Dict[str, Tuple[np.ndarray, np.ndarray]] = {}
    for group, values in by_group.items():
        if len(values) < 3:
            references[group] = (pooled_mean, pooled_std)
            continue
        stacked = np.asarray(values, float)
        references[group] = (stacked.mean(axis=0), stacked.std(axis=0, ddof=0))
    return references


def _calibrate(draws: np.ndarray, groups: Sequence[str],
               references: Dict[str, Tuple[np.ndarray, np.ndarray]]
               ) -> np.ndarray:
    """Z-score each draw against the reference of its own group."""
    out = np.zeros_like(draws, dtype=float)
    pooled = None
    if references:
        pooled = (np.mean([m for m, _ in references.values()], axis=0),
                  np.mean([s for _, s in references.values()], axis=0))
    for group in sorted(set(groups)):
        mask = np.asarray([g == group for g in groups], dtype=bool)
        if not mask.any():
            continue
        # A group the reference does not cover -- one that appears only in
        # the held-out patients -- falls back to the pooled reference rather
        # than raising.
        mean, std = references.get(group, pooled)
        if mean is None:
            continue
        out[mask] = _reference_zscores(draws[mask], mean, std)
    return out


def build_patient_matrix(records: Sequence[PatientRecord], *,
                         reference: Optional[
                             Dict[str, Tuple[np.ndarray, np.ndarray]]] = None
                         ) -> PatientMatrix:
    """Build the patient feature matrix and the arms over it.

    ``reference`` is the per-calibration-group reference, fitted by
    ``fit_references`` on the TRAINING patients' draws. When it is None the
    matrix is built with the cohort's own draws as the reference, which is
    only correct for a whole-cohort description and NOT for scoring a held
    out fold -- the fold harness in this module fits the reference on the
    training patients and passes it in.
    """
    paired = [r for r in records if r.has_pair]

    base = np.asarray([r.baseline.vector() for r in records], float)
    rep = (np.asarray([r.repeat.vector() for r in paired], float)
           if paired else np.zeros((0, len(CFDNA_DRAW_FEATURE_NAMES))))
    base_groups = [r.baseline.reference_group for r in records]
    rep_groups = [r.repeat.reference_group for r in paired]

    references = reference if reference is not None else fit_references(records)
    z_base = _calibrate(base, base_groups, references)
    z_rep = (_calibrate(rep, rep_groups, references) if paired
             else np.zeros((0, len(CFDNA_DRAW_FEATURE_NAMES))))

    n = len(records)
    columns: List[str] = []
    values: Dict[str, np.ndarray] = {}
    arms: Dict[str, List[int]] = {name: [] for name in ARM_NAMES}

    def add_column(name: str, column: np.ndarray, arm: str) -> int:
        """Add a column and register it with the arm(s) that use it."""
        idx = len(columns)
        columns.append(name)
        values[name] = column
        arms[arm].append(idx)
        return idx

    # -- the clinical columns ------------------------------------------------
    liras = np.asarray([float((r.clinical or {}).get("li_rads", 3))
                        for r in records])
    afp = np.asarray([float((r.clinical or {}).get("afp_ng_ml", 1.0))
                      for r in records])
    size = np.asarray([float((r.clinical or {}).get("nodule_size_mm", 10.0))
                       for r in records])
    add_column("li_rads", liras, "liras_afp")
    add_column("log_afp", np.log10(np.clip(afp, 1e-3, None)), "liras_afp")
    add_column("nodule_size_mm", size, "liras_afp")

    galad_values = np.asarray([
        galad_score(
            float((r.clinical or {}).get("age", 60)),
            int((r.clinical or {}).get("sex", 1)),
            float((r.clinical or {}).get("afp_ng_ml", 1.0)),
            float((r.clinical or {}).get("afp_l3_pct", 10.0)),
            float((r.clinical or {}).get("dcp_ng_ml", 10.0)))
        for r in records])
    add_column("galad", galad_values, "galad")

    # -- the cfDNA columns ---------------------------------------------------
    # The combined and the longitudinal arms REUSE these columns rather
    # than duplicating them, so every arm's matrix stays interpretable and
    # a column means the same thing wherever it appears.
    baseline_idx = [
        add_column(f"baseline_{name}", z_base[:, i], "cfdna_single")
        for i, name in enumerate(CFDNA_DRAW_FEATURE_NAMES)]

    # -- the delta columns ---------------------------------------------------
    # The delta is taken in CALIBRATED space: each draw is z-scored against
    # the reference of its own calibration group, and the delta is the
    # difference of the two calibrated values. The raw difference is kept
    # as a separate arm, because the difference between the two arms is
    # the normalisation's contribution and it has to be measured, not
    # assumed.
    delta_rows = np.zeros((n, len(CFDNA_DRAW_FEATURE_NAMES)))
    raw_delta_rows = np.zeros((n, len(CFDNA_DRAW_FEATURE_NAMES)))
    if paired:
        delta_rows[:len(paired)] = z_rep - z_base[:len(paired)]
        raw_delta_rows[:len(paired)] = rep - base[:len(paired)]
    delta_idx = [
        add_column(f"delta_{name}", delta_rows[:, i], "longitudinal_delta")
        for i, name in enumerate(CFDNA_DRAW_FEATURE_NAMES)]
    raw_delta_idx = [
        add_column(f"raw_delta_{name}", raw_delta_rows[:, i],
                   "longitudinal_delta_raw")
        for i, name in enumerate(CFDNA_DRAW_FEATURE_NAMES)]

    X = np.zeros((n, len(columns)))
    for idx, name in enumerate(columns):
        X[:, idx] = values[name]

    # The combined arm is the clinical columns and the baseline draw; the
    # longitudinal arm is the baseline draw and the delta.
    arms["combined_clinical_cfdna"] = (
        arms["liras_afp"] + list(baseline_idx))
    arms["longitudinal_delta"] = list(baseline_idx) + list(delta_idx)
    arms["longitudinal_delta_raw"] = list(baseline_idx) + list(raw_delta_idx)

    y = np.asarray([int(r.label) for r in records])
    patient_ids = [r.patient_id for r in records]
    studies = [r.study for r in records]

    subgroups: Dict[str, np.ndarray] = {}
    for field_name in ("child_pugh", "etiology"):
        values = [(r.clinical or {}).get(field_name) for r in records]
        if any(v is not None for v in values):
            for level in sorted({v for v in values if v is not None}):
                mask = np.asarray([v == level for v in values], dtype=bool)
                subgroups[f"{field_name}={level}"] = mask
    return PatientMatrix(X=X, y=y, columns=columns, arms=arms,
                          patient_ids=patient_ids, studies=studies,
                          clinical=[dict(r.clinical or {}) for r in records],
                          subgroups=subgroups)


# --------------------------------------------------------------------------
# The fold harness
# --------------------------------------------------------------------------
def cross_validated_longitudinal_scores(
        records: Sequence[PatientRecord], arm: str, *,
        seeds: Sequence[int] = (42, 13, 7, 99, 1234),
        prevalence: float = 0.2407,
        reference_draws: Optional[Sequence[Draw]] = None,
        ) -> Dict[str, object]:
    """Score one arm out-of-fold, with the calibration fitted on the train.

    The calibration (the per-batch reference the draws are compared to) is
    fitted inside the fold and applied to the test patients' draws, so no
    test patient contributes to the calibration it is scored by. The
    threshold that the operating points are reported at is the one the
    training rows reach at 90% sensitivity -- a threshold fitted on the
    training rows, then applied to the held-out ones.

    ``reference_draws`` is the QC material run in every batch. It is not
    patient data, so it is used whole in every fold.
    """
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import StratifiedKFold
    from sklearn.preprocessing import StandardScaler

    require_clinical(records, arm)
    y = np.asarray([int(r.label) for r in records])
    if len(np.unique(y)) < 2:
        raise ValueError("an arm needs both classes to be scored")

    seed_scores: List[np.ndarray] = []
    per_seed_auc: Dict[int, float] = {}
    thresholds: Dict[int, float] = {}

    for seed in seeds:
        cv = StratifiedKFold(5, shuffle=True, random_state=seed)
        oof = np.zeros(len(records), dtype=float)
        fold_thresholds: List[float] = []
        for tr, te in cv.split(np.zeros(len(records)), y):
            tr_records = [records[i] for i in tr]
            te_records = [records[i] for i in te]
            # The references are fitted INSIDE the fold, on the training
            # patients' draws, one per calibration group -- and applied to
            # both the training and the test draws. A test patient's own
            # draw never enters the reference it is scored by, and a
            # patient's two draws are calibrated against their own groups,
            # so the group difference does not land in the delta.
            reference = fit_references(tr_records, reference_draws)
            train_matrix = build_patient_matrix(tr_records,
                                                reference=reference)
            test_matrix = build_patient_matrix(te_records,
                                               reference=reference)
            Xtr = train_matrix.arm_matrix(arm)
            Xte = test_matrix.arm_matrix(arm)
            scaler = StandardScaler().fit(Xtr)
            Xtr = scaler.transform(Xtr)
            Xte = scaler.transform(Xte)
            model = LogisticRegression(max_iter=2000, random_state=seed)
            model.fit(Xtr, y[tr])
            oof[te] = model.predict_proba(Xte)[:, 1]
            # The threshold is chosen on the TRAINING rows -- on their own
            # in-fold predictions -- and then applied to the held-out rows.
            # A threshold read off the out-of-fold scores would be a
            # parameter fitted on the data it is then evaluated on.
            fold_thresholds.append(_threshold_at_sensitivity(
                y[tr], model.predict_proba(Xtr)[:, 1], 0.90))
        seed_scores.append(oof)
        from sklearn.metrics import roc_auc_score

        per_seed_auc[seed] = float(roc_auc_score(y, oof))
        thresholds[seed] = float(np.median(fold_thresholds))

    scores = np.asarray(seed_scores)
    pooled = scores.mean(axis=0)
    from sklearn.metrics import roc_auc_score

    return {
        "arm": arm,
        "pooled_scores": pooled,
        "per_seed_scores": scores,
        "per_seed_auc": per_seed_auc,
        "pooled_auc": float(roc_auc_score(y, pooled)),
        "mean_auc": float(np.mean(list(per_seed_auc.values()))),
        "std_auc": float(np.std(list(per_seed_auc.values()), ddof=0)),
        "thresholds_at_90_sensitivity": thresholds,
        "prevalence": float(prevalence),
    }


def _threshold_at_sensitivity(y: np.ndarray, scores: np.ndarray,
                              sensitivity: float) -> float:
    """The lowest threshold that still reaches the given sensitivity.

    Fitted on the rows it is given -- the training rows, in the harness
    above -- and then applied to the rows it was not fitted on.
    """
    from sklearn.metrics import roc_curve

    fpr, tpr, thr = roc_curve(y, scores)
    ok = np.where(tpr >= sensitivity)[0]
    if not len(ok):
        return float(thr[0])
    return float(thr[ok[0]])


# --------------------------------------------------------------------------
# The synthetic cohort
# --------------------------------------------------------------------------
SCENARIOS: Tuple[str, ...] = ("no_signal", "signal_in_baseline",
                               "signal_in_delta")

# The calibration groups of the simulated cohort, and the offset each group
# puts on the raw features. These are the LIBRARY-PREPARATION differences:
# a constant per group, of the same order as the tumour effect, which is
# exactly the kind of thing the raw delta picks up and the calibrated delta
# does not. They are NOT the per-draw jitter (the depth and the GC of that
# one library), which no group-level reference can remove -- a per-draw
# reference sample would be needed for that, and the protocol says so.
_BATCH_GROUPS: Tuple[str, ...] = ("batchA", "batchB", "batchC")
_BATCH_OFFSETS: Dict[str, Dict[str, float]] = {
    "batchA": {"len_mean": 0.0, "len_short_frac": 0.0,
               "cn_median": 0.0, "short_ratio_median": 0.0},
    "batchB": {"len_mean": 1.8, "len_short_frac": 0.012,
               "cn_median": -0.006, "short_ratio_median": 0.035},
    "batchC": {"len_mean": -1.4, "len_short_frac": -0.009,
               "cn_median": 0.005, "short_ratio_median": -0.028},
}


def simulate_reference_draws(n_per_group: int = 60, *,
                             seed: int = 20261204) -> List[Draw]:
    """The pooled QC plasma run in every batch.

    One reference material per calibration group, carrying that group's
    library-preparation offset and no tumour signal. It is what a patient's
    draw is calibrated against, and it is why the calibration does not also
    calibrate the signal away: the reference contains the batch and not the
    patient.
    """
    rng = np.random.default_rng(seed)
    draws: List[Draw] = []
    for group in _BATCH_GROUPS:
        for i in range(n_per_group):
            depth = float(np.exp(rng.normal(np.log(3.0e7), 0.35)))
            gc = float(rng.normal(0.41, 0.02))
            draws.append(Draw(
                draw_id=f"ref_{group}_{i:03d}",
                days_from_baseline=0.0,
                features=_simulate_draw_features(
                    rng, 0.0, depth, gc, _BATCH_OFFSETS[group]),
                depth=depth,
                gc_median=gc,
                reference_group=group,
                is_reference=True))
    return draws


def simulate_longitudinal_cohort(n: int = 600, *,
                                 scenario: str = "signal_in_delta",
                                 seed: int = 20261201,
                                 malignancy_prevalence: float = 0.2407,
                                 ) -> List[PatientRecord]:
    """A synthetic cohort of patients with two draws each.

    This is a SIMULATION. Every number derived from it is a property of the
    generator, not a measurement of anything, and the script that uses it
    labels every output ``simulation``.

    The generator plants a tumour-shedding process that moves the fragment
    profile: a tumour fraction ``tf`` shortens the median fragment length,
    raises the short-fragment fraction, and tilts the end-motif
    distribution. What varies between the scenarios is WHERE the signal is:

    * ``no_signal`` -- the cases carry no cfDNA signal at all. This is the
      negative control: every arm must come out near 0.5, and an arm that
      does not is a broken harness, not a finding.
    * ``signal_in_baseline`` -- the signal is already there at the first
      draw. The longitudinal arm has nothing to add.
    * ``signal_in_delta`` -- the signal appears between the two draws. This
      is the beachhead's hypothesis.

    The nuisance is planted alongside the signal: a per-draw sequencing
    depth, a per-draw GC content, and a per-patient batch, all of which move
    the raw features by more than the tumour does. That is why the delta is
    taken on reference-normalised features.
    """
    if scenario not in SCENARIOS:
        raise ValueError(f"unknown scenario: {scenario!r}")
    # The random streams are SEPARATE, and each one is in the same state in
    # every scenario: the clinical layer is drawn from one generator, the
    # planted signal from another, the library nuisance from a third, and
    # the order from a fourth. The scenarios therefore differ ONLY in the
    # signal they plant, and the clinical arms score identically in all
    # three -- which is what makes the comparison between them readable.
    rng_clinical = np.random.default_rng(seed)
    rng_signal = np.random.default_rng(seed + 2)
    rng_draw = np.random.default_rng(seed + 3)
    records: List[PatientRecord] = []
    n_cases = int(round(n * malignancy_prevalence))

    for i in range(n):
        is_case = i < n_cases
        # The clinical layer: cases carry more advanced imaging and a
        # higher AFP; both overlap with the controls, because in the real
        # world they do.
        li_rads = int(rng_clinical.choice(
            [3, 4, 5], p=([0.30, 0.40, 0.30] if is_case
                          else [0.75, 0.20, 0.05])))
        age = int(np.clip(rng_clinical.normal(62 if is_case else 58, 11),
                          30, 88))
        sex = int(rng_clinical.random() < (0.68 if is_case else 0.55))
        afp = float(np.exp(rng_clinical.normal(
            np.log(8.0 if is_case else 5.0), 0.9)))
        afp_l3 = float(np.clip(rng_clinical.normal(
            12 if is_case else 8, 4), 0.5, 60))
        dcp = float(np.exp(rng_clinical.normal(
            np.log(40 if is_case else 25), 0.6)))
        size = float(np.clip(rng_clinical.normal(
            16 if is_case else 12, 5), 6, 60))
        child_pugh = str(rng_clinical.choice(["A", "B"], p=[0.8, 0.2]))
        etiology = str(rng_clinical.choice(
            ["HBV", "HCV", "alcohol", "MASLD"], p=[0.4, 0.15, 0.15, 0.30]))

        # The tumour fraction per draw.
        if scenario == "no_signal":
            tf_base, tf_rep = 0.0, 0.0
        elif scenario == "signal_in_baseline":
            tf_base = float(rng_signal.uniform(0.01, 0.08)) if is_case else 0.0
            tf_rep = tf_base
        else:
            tf_base = 0.0
            tf_rep = float(rng_signal.uniform(0.01, 0.08)) if is_case else 0.0

        draws = []
        # The batch assignment is CORRELATED WITH THE LABEL, which is what
        # a retrospective cohort looks like when the cases were run in one
        # sequencing batch and the controls in another -- and it is exactly
        # the confound the calibration exists to remove. The two draws of a
        # patient are six to twelve weeks apart, so they are in different
        # batches, and the raw difference between them therefore carries
        # the batch difference.
        if is_case:
            group_base = "batchA" if rng_draw.random() < 0.8 else "batchB"
            group_rep = "batchB" if rng_draw.random() < 0.8 else "batchC"
        else:
            group_base = "batchC" if rng_draw.random() < 0.8 else "batchB"
            group_rep = "batchA" if rng_draw.random() < 0.8 else "batchB"
        for draw_index, (tf, group) in enumerate(
                ((tf_base, group_base), (tf_rep, group_rep))):
            depth = float(np.exp(rng_draw.normal(np.log(3.0e7), 0.35)))
            gc = float(rng_draw.normal(0.41, 0.02))
            features = _simulate_draw_features(rng_draw, tf, depth, gc,
                                               _BATCH_OFFSETS[group])
            draws.append(Draw(
                draw_id=f"draw{draw_index + 1}",
                days_from_baseline=0.0 if draw_index == 0 else float(
                    rng_draw.choice([42, 56, 70, 84])),
                features=features,
                depth=depth,
                gc_median=gc,
                reference_group=group))
        records.append(PatientRecord(
            patient_id=f"syn_{i:05d}",
            label=int(is_case),
            baseline=draws[0],
            repeat=draws[1],
            clinical={
                "li_rads": float(li_rads),
                "afp_ng_ml": afp,
                "afp_l3_pct": afp_l3,
                "dcp_ng_ml": dcp,
                "age": float(age),
                "sex": float(sex),
                "nodule_size_mm": size,
                "child_pugh": child_pugh,
                "etiology": etiology,
            },
            study="synthetic"))
    # The order of the patients is FIXED across the scenarios: the shuffle
    # uses its own generator, so the same seed produces the same cohort
    # order whatever the scenario plants. The clinical arms therefore score
    # identically in every scenario, and a difference between them is a
    # difference in the planted signal and not in the fold assignment.
    np.random.default_rng(seed + 1).shuffle(records)
    return records


def _simulate_draw_features(rng: np.random.Generator, tf: float,
                            depth: float, gc: float,
                            batch_offset: Optional[Dict[str, float]] = None
                            ) -> Dict[str, float]:
    """One draw's summary features, with the signal and the nuisance in."""
    # The tumour fraction shortens the fragments and raises the short
    # fraction; the library depth and GC content move the same features,
    # in the same units, by more.
    offset = batch_offset or {}
    len_mean = (167.0
                - 9.0 * tf
                - 1.6 * (depth / 3.0e7 - 1.0)
                + offset.get("len_mean", 0.0)
                + rng.normal(0, 2.0))
    len_short = (0.36
                 + 0.22 * tf
                 + 0.02 * (gc - 0.41) * 10
                 + offset.get("len_short_frac", 0.0)
                 + rng.normal(0, 0.015))
    cn_median = (1.0
                 + 0.10 * tf
                 + offset.get("cn_median", 0.0)
                 + rng.normal(0, 0.012)
                 + 0.02 * (depth / 3.0e7 - 1.0))
    cn_iqr = float(max(0.02, 0.08 + 0.05 * tf + rng.normal(0, 0.01)))
    short_ratio = (1.0
                   + 0.18 * tf
                   + 0.05 * (gc - 0.41) * 10
                   + offset.get("short_ratio_median", 0.0)
                   + rng.normal(0, 0.03))
    # The end-motif distribution: the entropy falls and the dominant motif
    # takes share as the tumour fraction rises.
    motif_entropy = float(max(1.0, 4.60 - 0.55 * tf + rng.normal(0, 0.05)))
    motif_top1 = float(min(0.6, 0.16 + 0.10 * tf + rng.normal(0, 0.01)))
    return {
        "len_mean": float(len_mean),
        "len_short_frac": float(len_short),
        "cn_median": float(cn_median),
        "cn_iqr": float(cn_iqr),
        "short_ratio_median": float(short_ratio),
        "motif_entropy": motif_entropy,
        "motif_top1_share": motif_top1,
    }
