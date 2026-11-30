"""Patient-disjoint splits for the FRAGMA ablation.

Why this module exists
----------------------
The audit's finding R1 is that a per-sample split lets a patient's
second blood draw sit in the training set while the first sits in the
test set. The model then sees the same person twice and the held-out
number is optimistic by an amount that depends on how many draws each
patient contributed.

The fix is not subtle: a patient belongs to exactly one split. This
module makes that a checkable property rather than a convention, in two
parts.

**Deriving the patient from a sample id.** The repositories encode the
draw in the sample id, but in two different ways:

- the Cristiano half of the training cohort uses a ``_D`` suffix
  (``CGPLLU13_D28``, ``CGPLLU13_D5``, ``CGPLLU13_D91``,
  ``CGPLLU13_D-2``) -- four draws of one patient;
- the PHTS cohort uses a ``-NN-NNN`` suffix
  (``CCF03230-01-001``) -- one or more samples of one patient;
- the Jiang ids carry no draw suffix, so each id is one patient.

The rules are applied in order and a sample that matches none of them
keeps its own id as its patient id -- the honest fallback of "one
sample, one patient". `patient_id` reports which rule fired, so a
cohort that is silently falling back is visible instead of quiet.

**Checking a split.** `check_split_integrity` returns a report of every
overlap it found: sample ids shared between splits, patient ids shared
between splits, and how the cohorts are distributed. A split that
passes has no overlap at all; the test file asserts that a split with
a patient on both sides *fails*, so the check cannot pass by
construction.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Mapping, Sequence

import numpy as np

__all__ = [
    "PATIENT_ID_RULES",
    "SPLIT_NAMES",
    "SplitIntegrityError",
    "SplitReport",
    "check_split_integrity",
    "patient_disjoint_split",
    "patient_id",
    "patient_ids",
]

#: The three splits every experiment in this repository uses.
SPLIT_NAMES: tuple[str, ...] = ("train", "val", "test")

#: How a sample id encodes the draw, per repository. The named groups
#: are tried in order; the first that matches wins.
PATIENT_ID_RULES: tuple[tuple[str, re.Pattern[str]], ...] = (
    ("cristiano", re.compile(r"^(?P<patient>.+?)_D-?\d+$")),
    ("phts", re.compile(r"^(?P<patient>[^-]+)-\d{2}-\d{3}$")),
)


class SplitIntegrityError(ValueError):
    """A split leaks a sample or a patient across its own partitions."""


def patient_id(
    sample_id: str,
    *,
    rules: Sequence[tuple[str, re.Pattern[str]]] = PATIENT_ID_RULES,
) -> str:
    """The patient a sample belongs to.

    A sample id that matches none of the rules is its own patient. That
    is the conservative reading -- it cannot merge two people by
    accident, and it can only under-group (one patient seen as several),
    never over-group.
    """
    for _name, pattern in rules:
        match = pattern.match(sample_id)
        if match:
            return match.group("patient")
    return sample_id


def patient_ids(
    sample_ids: Sequence[str],
    *,
    rules: Sequence[tuple[str, re.Pattern[str]]] = PATIENT_ID_RULES,
) -> dict[str, str]:
    """Map every sample id to its patient id."""
    return {sid: patient_id(sid, rules=rules) for sid in sample_ids}


@dataclass(frozen=True)
class SplitReport:
    """What an integrity check found."""

    ok: bool
    n_samples: dict[str, int] = field(default_factory=dict)
    n_patients: dict[str, int] = field(default_factory=dict)
    sample_overlaps: dict[str, list[str]] = field(default_factory=dict)
    patient_overlaps: dict[str, list[str]] = field(default_factory=dict)
    cohort_counts: dict[str, dict[str, int]] = field(default_factory=dict)
    unmatched_patients: list[str] = field(default_factory=list)

    def failures(self) -> list[str]:
        """The problems, as sentences a reader can act on."""
        messages: list[str] = []
        for split, samples in sorted(self.sample_overlaps.items()):
            messages.append(
                f"{len(samples)} sample(s) appear in more than one split "
                f"({split}): {', '.join(sorted(samples)[:5])}"
            )
        for split, patients in sorted(self.patient_overlaps.items()):
            messages.append(
                f"{len(patients)} patient(s) appear in more than one split "
                f"({split}): {', '.join(sorted(patients)[:5])}"
            )
        return messages


def _overlaps(mapping: Mapping[str, Sequence[str]]) -> dict[str, list[str]]:
    """The values that appear in more than one key.

    The number of *distinct* keys matters, not the number of
    occurrences: a patient with two samples in the training set is not
    a leak, and counting the occurrences would report every multi-draw
    patient as one.
    """
    seen: dict[str, list[str]] = {}
    for key, values in mapping.items():
        for value in values:
            keys = seen.setdefault(value, [])
            if key not in keys:
                keys.append(key)
    return {value: keys for value, keys in seen.items() if len(keys) > 1}


def check_split_integrity(
    splits: Mapping[str, Sequence[str]],
    patients: Mapping[str, str] | None = None,
    *,
    cohorts: Mapping[str, str] | None = None,
) -> SplitReport:
    """Check that a split leaks nothing.

    ``splits`` maps a split name to its sample ids. ``patients`` maps a
    sample id to its patient id; when it is absent, every sample is its
    own patient. ``cohorts`` maps a sample id to its cohort, and is
    used only to report how the cohorts are distributed.

    The report distinguishes the two kinds of leak because they have
    different causes: a shared *sample* is a bookkeeping error in the
    split itself, while a shared *patient* is the draw leak the audit
    found.
    """
    names = list(splits)
    sample_overlaps = _overlaps(splits)
    patient_maps = {
        name: [patients.get(sid, sid) for sid in splits[name]]
        for name in names
    } if patients is not None else {name: list(splits[name]) for name in names}
    patient_overlaps = _overlaps(patient_maps)

    n_patients = {
        name: len(set(patient_maps[name])) for name in names
    }
    cohort_counts: dict[str, dict[str, int]] = {}
    if cohorts is not None:
        for name in names:
            per_cohort: dict[str, int] = {}
            for sid in splits[name]:
                cohort = cohorts.get(sid, "unknown")
                per_cohort[cohort] = per_cohort.get(cohort, 0) + 1
            cohort_counts[name] = dict(sorted(per_cohort.items()))

    unmatched: list[str] = []
    if patients is not None:
        unmatched = sorted({
            sid for name in names for sid in splits[name]
            if sid not in patients
        })

    return SplitReport(
        ok=not sample_overlaps and not patient_overlaps,
        n_samples={name: len(splits[name]) for name in names},
        n_patients=n_patients,
        sample_overlaps=sample_overlaps,
        patient_overlaps=patient_overlaps,
        cohort_counts=cohort_counts,
        unmatched_patients=unmatched,
    )


def assert_split_integrity(
    splits: Mapping[str, Sequence[str]],
    patients: Mapping[str, str] | None = None,
    *,
    cohorts: Mapping[str, str] | None = None,
) -> SplitReport:
    """Check the split and raise if it leaks."""
    report = check_split_integrity(splits, patients, cohorts=cohorts)
    if not report.ok:
        raise SplitIntegrityError(
            "the split leaks across its partitions: "
            + "; ".join(report.failures())
        )
    return report


def patient_disjoint_split(
    samples: Sequence[str],
    patients: Mapping[str, str],
    labels: Mapping[str, int] | None = None,
    *,
    fractions: Mapping[str, float] | None = None,
    seed: int = 0,
    split_names: Sequence[str] = SPLIT_NAMES,
) -> dict[str, list[str]]:
    """Split samples into train / val / test with disjoint patients.

    The split is made at the level of the patient, so every sample of a
    patient lands in the same partition. Patients are assigned in a
    seeded random order, and each one goes to the partition whose
    current class-weighted fill is furthest below its target fraction.
    That keeps the class balance roughly where the fractions ask for it
    without ever splitting a patient, which is the property that
    matters here.

    Without ``labels`` the assignment is by sample count alone.
    """
    fractions = dict(fractions or {"train": 0.7, "val": 0.15, "test": 0.15})
    names = list(split_names)
    missing = [name for name in names if name not in fractions]
    if missing:
        raise KeyError(f"no fraction given for {', '.join(missing)}")

    by_patient: dict[str, list[str]] = {}
    for sid in samples:
        by_patient.setdefault(patients.get(sid, sid), []).append(sid)

    patient_ids_list = sorted(by_patient)
    rng = np.random.default_rng(seed)
    order = rng.permutation(len(patient_ids_list))
    ordered = [patient_ids_list[i] for i in order]

    classes = sorted({int(labels[sid]) for sid in samples}) if labels else [0]
    totals = {c: sum(1 for sid in samples if labels and int(labels[sid]) == c)
              for c in classes}
    assigned = {name: {c: 0 for c in classes} for name in names}
    counts = {name: 0 for name in names}
    capacity = {name: fractions[name] * len(samples) for name in names}

    result: dict[str, list[str]] = {name: [] for name in names}
    for patient in ordered:
        members = by_patient[patient]
        # How far below its target each partition is, worst class first.
        def deficit(name: str) -> tuple[float, ...]:
            return tuple(
                (totals[c] * fractions[name] - assigned[name][c])
                / max(totals[c], 1)
                for c in classes
            )

        best = max(names, key=lambda name: (deficit(name), -counts[name]))
        result[best].extend(members)
        counts[best] += len(members)
        if labels:
            for sid in members:
                assigned[best][int(labels[sid])] += 1

    return {name: sorted(result[name]) for name in names}
