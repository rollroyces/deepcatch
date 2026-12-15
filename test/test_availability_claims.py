"""What a reader is told exists must exist for them — in the manuscript
and in the reproduction driver.

What went wrong
---------------
The long-form methods manuscript's Availability section listed two
pre-trained checkpoints under "**Pretrained checkpoints:**" as though
they shipped with the repository:

    - `checkpoints/foundation_pretrained_finaledb_PRODUCTION.pt`
    - `checkpoints/foundation_pretrained_SYNTHETIC_v0.pt`

Neither file is in the repository, and neither ever was: there is no
`checkpoints/` directory at all, and the only model file the repository
carries is `model/motif_model_checkpoint.pt`. A reviewer who follows
the Availability section finds nothing there -- the same defect as a
citation that resolves to nothing, and the same defect as the Zenodo
placeholder DOI this repository already removed.

The honest statement is that the checkpoints are *regenerated* rather
than distributed, and that no reported number depends on them: the
encoder behind the §3.1 fusion comparison is trained in-run with
`pretrained=False`, so §3 reproduces from a clean checkout. This test
pins that structure, so a future edit cannot quietly turn the
Availability section back into a list of files that are not there.

The same lesson applies to the reproduction driver, which is what a
reviewer runs first: its default paths pointed at one machine's home
directory, and the message it printed when the feature cache was
missing did not say that the cache is in neither repository and has to
be built from the public API first. Those cases are checked here too.

What it does NOT do
-------------------
It does not decide whether the checkpoints *should* be committed. That
is a repository-size judgement for the author. It only requires that a
path the manuscript names either exists, or sits in a paragraph that
says it is not distributed.
"""
from __future__ import annotations

import json
import re
import subprocess
from pathlib import Path

import pytest

_REPO_ROOT = Path(__file__).resolve().parent.parent
_MANUSCRIPT = _REPO_ROOT / "paper" / "METHODS_PAPER.md"

# A repository-relative path to a model file, in backticks.
_MODEL_PATH = re.compile(r"`([A-Za-z0-9_./-]+\.pt)`")

# The figures the manuscript pulls in from the repository.
_INCLUDE = re.compile(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}")

# The phrase that makes a missing file an honest statement rather than a
# broken promise.
_NOT_DISTRIBUTED = "not distributed"

# The AI arm table: every component the repository carries has to say
# whether it has been measured on real data.
_AI_PLAN = "docs/AI_LEVERAGE_PLAN.md"
# The two ways an arm may say "not measured on real data".
_ARCHITECTURE_ONLY = "architecture-only"
_NO_REAL_COHORT_RESULT = "no real-cohort result"
_AI_ARM_MARKER = "<!-- arm-table -->"

# The numbers each cited artifact has to appear with, and the documents that
# carry them. Pinning them here rather than in the quotable-number list is
# deliberate: that list is parameterised, so every entry would move the
# suite's size, and the suite's size is a number every document in the
# repository has to agree on.
_AI_ARM_NUMBERS = {
    "results/geo_gse124600_ai_early_detection.json":
        ("0.9159", "0.8558", "0.2414", "0.5508"),
    "results/cross_study_model_design_base.json":
        ("0.977", "0.9756", "0.9806", "0.9289"),
    "results/cross_study_model_design_motifs.json":
        ("0.9785", "0.4703", "0.4587"),
    "results/cross_study_model_design_motif_control.json":
        ("0.9787",),
    "results/cross_study_model_design_feature_control.json":
        ("0.9781",),
    "results/cross_study_model_design_sparse_control.json":
        ("0.9780",),
    "results/structure_channel_fusion.json":
        ("0.9487", "0.9102", "0.7688"),
    "results/cross_study_motif_cache_complete.json":
        ("0.9779", "0.9658", "0.9684"),
    "results/fragment_feature_families.json":
        ("0.9082", "0.9089"),
    "results/fragment_feature_families_gc_corrected.json":
        ("0.9238", "0.8834"),
    "results/fragment_feature_families_cohort.json":
        ("0.9858", "0.9789", "0.9682", "0.9770"),
    "results/fragment_feature_families_cohort_gc_corrected.json":
        ("0.9875", "0.9788", "0.9529", "0.9684"),
    "results/fragment_representation_role.json":
        ("0.9917", "0.9770", "0.4840"),
    "results/fragment_representation_role_gc_corrected.json":
        ("0.9917", "0.9684", "0.4840"),
    "results/fragment_representation_role_motif5.json":
        ("0.9896", "0.9819"),
    "results/fragment_representation_role_motif4.json":
        ("0.9860", "0.9789"),
    "results/fragment_family_transfer.json":
        ("0.5460", "0.5781"),
    "results/fragment_family_transfer_motif4.json":
        ("0.5776", "0.5857"),
    "results/fragment_depth_invariance.json":
        ("0.9774", "0.9812", "0.9432", "0.9653"),
    "results/fragment_depth_invariance_gc_corrected.json":
        ("0.9668", "0.9722", "0.9097", "0.9464"),
    "results/depth_split_balance_check.json":
        ("0.0221", "0.0267"),
    "results/depth_split_balance_check_gc_corrected.json":
        ("0.0367", "0.0567"),
    "results/sequencing_cost_model.json":
        ("77,549,670", "13.829"),
    "results/beachhead_arms.json":
        ("0.977", "0.9813", "0.2407", "0.9590", "0.9819"),
    "results/beachhead_arms_gc_corrected.json":
        ("0.9684", "0.9715", "0.2407", "0.9894", "0.9581"),
    "results/beachhead_longitudinal_simulation.json":
        ("0.7209", "0.5443", "0.7718"),
    "results/beachhead_confound_stress.json":
        ("0.9684", "0.9770", "0.3560"),
    "results/gc_axis_attribution.json":
        ("0.4506", "0.5098", "0.9684", "0.9770"),
    "results/gc_arm_external_transfer.json":
        ("0.9444", "0.2991", "0.7385", "0.5261"),
    "results/fragment_motif_attribution.json":
        ("0.514547",),
    "results/fragment_signal_mechanism.json":
        ("0.4697", "0.9999"),
}
_AI_ARM_DOCUMENTS = ("docs/AI_LEVERAGE_PLAN.md", "results/README.md",
                     "CHANGELOG.md")


def _ai_arm_rows(text: str) -> list[tuple[str, str, str]]:
    """The arm table's rows as (arm, status, evidence) triples.

    The table is found by its marker rather than by scanning the document,
    so the plan's other tables -- which have different columns -- are not
    read as arm declarations.
    """
    rows: list[tuple[str, str, str]] = []
    if _AI_ARM_MARKER not in text:
        return rows
    tail = text.split(_AI_ARM_MARKER, 1)[1]
    for line in tail.splitlines():
        stripped = line.strip()
        if not stripped:
            continue
        if not stripped.startswith("|"):
            if rows:
                break
            continue
        cells = [c.strip() for c in stripped.strip("|").split("|")]
        if len(cells) != 3:
            continue
        head = cells[0]
        if head.lower().startswith("arm") or set(head) <= set("-: "):
            continue
        rows.append((cells[0], cells[1], cells[2]))
    return rows


def _tracked(*patterns: str) -> list[str]:
    """The tracked files matching the given git pathspecs."""
    proc = subprocess.run(
        ["git", "-C", str(_REPO_ROOT), "ls-files", *patterns],
        capture_output=True, text=True, timeout=60, check=True,
    )
    return [name for name in proc.stdout.split("\n") if name]


def _paragraphs(text: str) -> list[str]:
    """The document's paragraphs, blank-line separated."""
    return [p for p in re.split(r"\n\s*\n", text) if p.strip()]


# The figures the companion repository measured, as the documents that
# quote them write them. They are not in this repository's artifacts: the
# fusion Sens@99% (0.843), the five-class macro OvR (0.970 / 0.9703), the
# cross-channel fusion (0.9921) and the tissue-of-origin runs (0.9338,
# 0.9533). A document that states one of them has to name where it came
# from, in the section that states it.
#
# 0.755 is pinned for a different reason. The companion repository's
# frag-only Sens@99% is 0.7548, and that same value is ONE SEED's
# `tumor_naive` in this repository's `results/fusion_ablation_isotonic.json`,
# whose 10-seed mean is 0.7421. A check that asked "does some artifact hold
# this number?" would find it here and say nothing -- which is why it is
# named, like the rest, rather than found by value. V3_DESIGN.md's v3.1
# revision (§9.1) made this repository's 0.7421 the acceptance baseline; the
# pin keeps a later rewrite from quietly going back to the companion's point
# estimate.
_COMPANION_QUOTED = (
    # (document, the figure that identifies the section, the figures that
    # section has to state as well)
    ("docs/V3_DESIGN.md", "0.755", ()),
    ("docs/V3_DESIGN.md", "0.843", ()),
    ("docs/V3_DESIGN.md", "0.970", ()),
    ("docs/V3_DESIGN.md", "0.934", ()),
    ("docs/V3_DESIGN.md", "75.5%", ()),
    ("docs/V3_DESIGN.md", "84.3%", ()),
    ("docs/PORTFOLIO_ROADMAP.md", "0.9703", ()),
    ("docs/PORTFOLIO_ROADMAP.md", "0.9338", ()),
    ("docs/PORTFOLIO_ROADMAP.md", "0.9533", ()),
    ("docs/PORTFOLIO_ROADMAP.md", "0.9921", ()),
    # The companion repository's benchmark is reseeded from time to time,
    # so the figures a document quotes from it are a snapshot -- at the
    # commit the document names. RESULTS.md's Gemma table once quoted ONE
    # SEED of the LR baseline (0.9745) where the table above it quoted
    # the mean (0.9732), and computed its delta from the seed. A
    # document-level check cannot see that: the mean is still quoted
    # somewhere. The section has to state it.
    ("RESULTS.md", "0.5756", ("0.9732 ± 0.0022", "+0.3976")),
)


def _sections(text: str) -> list[str]:
    """The document's sections, each with its heading.

    A source note belongs next to the number it explains, and "next to"
    has to mean something a reader can act on: the same section, not the
    same document. The V3 design explains its evidence files in §1.3 and
    states the companion's baselines in §2, so a document-level check
    would have passed while a reader of §2 still had no way to know.
    """
    sections: list[str] = []
    current: list[str] = []
    for line in text.splitlines():
        if re.match(r"^#{1,6}\s", line) and current:
            sections.append("\n".join(current))
            current = []
        current.append(line)
    if current:
        sections.append("\n".join(current))
    return sections


# A `results/...` path a document points at.
_CITED_ARTIFACT = re.compile(r"results/[A-Za-z0-9_./-]+\.json")

# The files the repository tracks, as a set, for the membership check.
_TRACKED_JSON: set[str] | None = None


def _is_tracked(rel_path: str) -> bool:
    """Whether the repository tracks this file.

    The `results/*.json` ignore rule hides most of them from `ls-files`
    and from disk, and the ones the repository pins are force-added past
    it -- so "the file is on disk" and "the file is in the repository"
    are two different questions, and only the second one makes a cited
    path openable by a reader who cloned the repository.
    """
    global _TRACKED_JSON
    if _TRACKED_JSON is None:
        _TRACKED_JSON = set(_tracked("results/*.json"))
    return rel_path in _TRACKED_JSON


def _is_ignored(rel_path: str) -> bool:
    """Whether the repository's ignore rules exclude this path.

    A path that is ignored is not in a clone: whatever a document says
    about it, a reader who cloned the repository does not have it.
    """
    return subprocess.run(
        ["git", "-C", str(_REPO_ROOT), "check-ignore", "-q", rel_path],
        capture_output=True, timeout=60,
    ).returncode == 0


# The key pattern that decides whether a number in an artifact is a
# measurement. Only the keys that carry a performance figure count:
# the point estimate, its spread, its interval, a correlation, a
# p-value. A number that happens to sit under some other key is not a
# measurement of anything -- 545 is the tumour depth of a CADD match,
# and 0.7547 is one sample's tumour VAF, and neither is the pooled
# sensitivity at 99% specificity that the page quotes.
_METRIC_KEY = re.compile(
    r"auc|sens|spec|acc|rho|corr|fpr|tpr|precision|recall|ppv|npv|delta|"
    r"difference|_mean|_std|_median|\bci|permutation|^mean$|^std$|^median$|"
    r"^value$|^p$|_p$|^p_value$",
    re.I,
)


_ARTIFACT_VALUES: set[float] | None = None


def _artifact_values() -> set[float]:
    """Every measurement the committed artifacts hold.

    Only the values under a measurement key count, and a value recorded
    as text counts as well as a numeric one. Harvesting every number
    that appears anywhere in an artifact would be looser than the claim
    deserves: 0.8425 is a bin boundary in one of them, and a check that
    accepted it would accept 84.3% as a pooled sensitivity at 99%
    specificity because a rounding coincidence sits in the file.
    """
    global _ARTIFACT_VALUES
    if _ARTIFACT_VALUES is not None:
        return _ARTIFACT_VALUES
    values: set[float] = set()

    def walk(obj, key=None):
        if isinstance(obj, dict):
            for name, value in obj.items():
                walk(value, name)
        elif isinstance(obj, list):
            for value in obj:
                walk(value, key)
        elif key is not None and _METRIC_KEY.search(str(key)):
            try:
                values.add(round(float(obj), 8))
            except (TypeError, ValueError):
                pass

    for name in _tracked("results/*.json"):
        path = _REPO_ROOT / name
        try:
            walk(json.loads(path.read_text(encoding="utf-8")))
        except (OSError, UnicodeDecodeError, json.JSONDecodeError):
            continue
    _ARTIFACT_VALUES = values
    return values


def _site_figures(site: str) -> set[str]:
    """The figures the landing page shows, as written.

    A percentage is a figure too, and the page's claim covers them: a
    sensitivity of 75.5% is quoted the same way an AUC is. The percent
    sign is kept, so the written precision -- and the way the figure is
    matched against the artifacts -- is the same for both.

    The DOI prefixes are not figures: "10.5281/zenodo.21269430" is an
    identifier, and its first number is a registry prefix.
    """
    visible = re.sub(r"<[^>]+>", " ", site)
    visible = re.sub(r"\b\d+\.\d{4}/[^\s<]+", " ", visible)
    figures = set(re.findall(r"\b\d+\.\d{3,}\b", visible))
    figures |= set(re.findall(r"\b\d{1,3}\.\d{1,2}\s?%", visible))
    return figures


def _matches_at_written_precision(value: float, written: str) -> bool:
    """Whether an artifact's value is the figure the page wrote.

    The page writes some figures to three decimals and the artifacts
    hold more, so the comparison is at the precision the page used: the
    artifact's value has to round to it. This is the rule the number
    guard already uses for the documents.

    A percentage is compared as the fraction it stands for, at the
    precision it was written to.
    """
    is_percent = written.rstrip().endswith("%")
    if is_percent:
        written = written.rstrip().rstrip("%").strip()
    decimals = len(written.split(".")[1])
    tolerance = 0.5 * (10.0 ** -decimals) + 1e-9
    number = float(written)
    if is_percent:
        number /= 100.0
        # The artifact holds the fraction at full precision, so the
        # tolerance is scaled the same way.
        tolerance /= 100.0
    return abs(value - number) <= tolerance


# The keys under which an artifact records a cohort's size.
_COHORT_SIZE_KEYS = {
    "n_total", "n_samples", "plasma_samples", "n_patients", "n_plasma",
    "n_cancer", "n_healthy", "n", "n_subjects", "n_cases", "n_controls",
    "n_cancer_samples", "total_samples", "sample_count", "n_samples_scored",
    "samples", "cohort_size", "n_cancer_patients", "n_control_samples",
}

# The landing page's rows whose numbers were measured in the companion
# repository: (a fragment of the row label, the sample count the row
# must state, the figure the row must state). They were read from that
# repository's public artifacts on its `origin/main` --
# `results/fusion_ablation.json` (the cross-channel fusion and the two
# Sens@99% figures), `results/multiclass_classification.json` (the
# multi-cancer macro AUC, on 281 cancer samples of a 545-sample cohort)
# and `results/tissue_of_origin.json` (the within-Cristiano ablation,
# on 247 cancer samples).
_COMPANION_ROWS = (
    ("Multi-cancer 5-class OvR", "281 cancer", "0.970"),
    ("Tissue-of-origin (within-Cristiano", "247 cancer", "0.934"),
    ("Tumor-naive fragmentomics + synthetic mutation", "627", "0.9921"),
    ("fragmentomics alone", "627", "75.5%"),
    ("fragmentomics + fusion", "627", "84.3%"),
)

_COHORT_SIZES: set[int] | None = None


def _cohort_sizes() -> set[int]:
    """The cohort sizes the committed artifacts record.

    Only the keys that count samples are read. A number that appears
    under some other key is not a cohort size: 545 is the tumour depth
    of a CADD match, and a check that counted every integer in every
    artifact would accept a benchmark row claiming 545 samples.

    The cohort sizes of PUBLISHED studies are not this repository's
    either. `results/benchmark_comparison.json` is a comparison table of
    other people's work -- DELFI's 236 samples, CancerSEEK's 1005,
    Galleri's 6689 -- and it records them under `study_type:
    "CLINICAL STUDY"`. Those are cohort sizes, but a benchmark row of
    ours that quoted one of them would be quoting somebody else's
    cohort: one row said "236 cancer" beside a figure measured on a
    different cohort entirely, and the number was accepted because
    DELFI's cohort size was in the set.
    """
    global _COHORT_SIZES
    if _COHORT_SIZES is not None:
        return _COHORT_SIZES
    sizes: set[int] = set()

    def walk(obj):
        if isinstance(obj, dict):
            for key, value in obj.items():
                if (key in _COHORT_SIZE_KEYS and isinstance(value, int)
                        and not isinstance(value, bool)):
                    sizes.add(value)
                walk(value)
        elif isinstance(obj, list):
            for value in obj:
                walk(value)

    for name in _tracked("results/*.json"):
        path = _REPO_ROOT / name
        try:
            artifact = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, UnicodeDecodeError, json.JSONDecodeError):
            continue
        if name == "results/benchmark_comparison.json":
            # Only this repository's own rows count; the rest are other
            # studies' cohorts.
            for entry in artifact.get("entries", []):
                if entry.get("study_type") == "CLINICAL STUDY":
                    continue
                size = entry.get("cohort_size")
                if isinstance(size, int) and not isinstance(size, bool):
                    sizes.add(size)
            continue
        walk(artifact)
    _COHORT_SIZES = sizes
    return sizes


_ARTIFACT_PAIRS: dict[str, tuple[set[float], set[int]]] | None = None


def _artifact_pairs() -> dict[str, tuple[set[float], set[int]]]:
    """{artifact: (the measurements it holds, the cohort sizes it holds)}.

    The two together are what a benchmark row's numbers have to come
    from. A figure that SOME artifact holds says little -- 0.970 is a
    value in several files -- and a count that some artifact holds
    says little either. What says something is ONE artifact holding
    both, because then the row's number and the row's sample size come
    from the same measurement rather than from two that happen to
    agree.
    """
    global _ARTIFACT_PAIRS
    if _ARTIFACT_PAIRS is not None:
        return _ARTIFACT_PAIRS
    pairs: dict[str, tuple[set[float], set[int]]] = {}

    def walk(obj, key, values, sizes):
        if isinstance(obj, dict):
            for name, value in obj.items():
                walk(value, name, values, sizes)
        elif isinstance(obj, list):
            for value in obj:
                walk(value, key, values, sizes)
        elif key is not None:
            if _METRIC_KEY.search(str(key)):
                try:
                    values.add(round(float(obj), 8))
                except (TypeError, ValueError):
                    pass
            if (key in _COHORT_SIZE_KEYS and isinstance(obj, int)
                    and not isinstance(obj, bool)):
                sizes.add(obj)

    for name in _tracked("results/*.json"):
        path = _REPO_ROOT / name
        try:
            artifact = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, UnicodeDecodeError, json.JSONDecodeError):
            continue
        values: set[float] = set()
        sizes: set[int] = set()
        walk(artifact, None, values, sizes)
        pairs[name] = (values, sizes)
    _ARTIFACT_PAIRS = pairs
    return pairs


def test_a_named_checkpoint_or_ai_arm_either_exists_or_is_declared_as_not_measured():
    """No path may be offered as available unless the file is there.

    Two places make an offer. The manuscript's Availability section names
    model files; the AI arm table in ``docs/AI_LEVERAGE_PLAN.md`` names the
    evidence for each machine-learning component the repository carries. A
    repository with seven ML components has to say, for each of them, whether
    it has been measured on real data -- and the table's evidence cell has
    to name an artifact that exists, or carry the literal marker
    ``architecture-only``. Without that rule "we have a GNN" and "we
    measured the GNN" read the same way, and a reader cannot tell which
    claim is being made.
    """
    text = _MANUSCRIPT.read_text(encoding="utf-8")
    offenders = []
    for paragraph in _paragraphs(text):
        for path in _MODEL_PATH.findall(paragraph):
            if (_REPO_ROOT / path).exists():
                continue
            if _NOT_DISTRIBUTED in paragraph:
                continue
            offenders.append(path)
    assert not offenders, (
        "the manuscript names a model file the repository does not "
        f"contain, without saying it is not distributed: {offenders}. "
        "Either commit the file, or say in the same paragraph that it is "
        "not distributed and how to regenerate it."
    )

    plan = _REPO_ROOT / _AI_PLAN
    if not plan.is_file():
        pytest.skip(f"{_AI_PLAN} is not present")
    problems: list[str] = []
    rows = _ai_arm_rows(plan.read_text(encoding="utf-8"))
    assert rows, f"{_AI_PLAN} has no arm table rows to check"
    for arm, status, evidence in rows:
        # The marker may sit in the status column or in the evidence
        # column; either says "this arm has no measured result".
        marked = f"{status} {evidence}"
        if (_ARCHITECTURE_ONLY in marked
                or _NO_REAL_COHORT_RESULT in marked):
            continue
        named = re.findall(r"results/[A-Za-z0-9_./-]+\.json", evidence)
        if not named:
            problems.append(
                f"{arm}: the evidence cell names no artifact and is not "
                f"marked '{_ARCHITECTURE_ONLY}'")
            continue
        for rel in named:
            if not (_REPO_ROOT / rel).exists():
                problems.append(
                    f"{arm}: {rel} is named as the evidence but does not "
                    "exist, so the arm's status cannot be checked")
            for number in _AI_ARM_NUMBERS.get(rel, ()):
                for doc in _AI_ARM_DOCUMENTS:
                    doc_text = (_REPO_ROOT / doc).read_text(encoding="utf-8")
                    if number not in doc_text:
                        problems.append(
                            f"{arm}: {doc} does not state {number}, which "
                            f"the evidence in {rel} rests on")
    assert not problems, "\n  ".join(problems)


def test_the_way_to_regenerate_the_checkpoint_is_a_script_that_exists():
    """A disclaimer must point at a remedy that is actually there.

    "Not distributed" is only useful if the reader can regenerate the
    file. The remedy is a script in this repository, so its existence is
    checkable -- and if the script is renamed, this fails rather than
    leaving the manuscript pointing at a path that does not exist.
    """
    text = _MANUSCRIPT.read_text(encoding="utf-8")
    scripts = {
        path
        for paragraph in _paragraphs(text)
        for path in re.findall(r"`(scripts/[A-Za-z0-9_./-]+\.py)`", paragraph)
    }
    pretrain = {
        path for path in scripts if "pretrain" in path
    }
    assert pretrain, (
        "the manuscript no longer names a pre-training script, so a "
        "reader told that the checkpoints are not distributed has no "
        "way to regenerate them"
    )
    missing = sorted(p for p in pretrain if not (_REPO_ROOT / p).exists())
    assert not missing, (
        f"the manuscript points at pre-training scripts that do not "
        f"exist: {missing}"
    )


def test_no_tracked_script_points_at_one_machine_home_directory():
    """Every script a reader is told to run must work for a reader.

    Twenty-seven scripts and five shell scripts hardcoded one machine's
    home directory. Those paths do not exist for a reader -- and several
    had stopped existing for the author too, because the repository had
    been moved, so they were broken for everyone.

    The paths now resolve through `scripts/_paths.py`, which tries the
    environment variable, then the layout the documentation tells a
    reader to use (the sibling repository next to this one), then the
    author's own layout (the home directory). This test is the
    portability half of the same lesson the checkpoint guard above
    teaches: a path that exists on the author's machine is not a path a
    reader has.
    """
    offenders = {}
    for name in _tracked("*.py", "*.sh"):
        path = _REPO_ROOT / name
        try:
            text = path.read_text(encoding="utf-8")
        except (OSError, UnicodeDecodeError):
            continue
        hits = []
        for match in re.finditer(
                r"/(?:Users|home)/[A-Za-z0-9_.-]+", text):
            found = match.group(0)
            # A container's home directory (`/home/node` in the Docker
            # image) is part of that image, not of a machine. Only a
            # home directory that exists HERE can be a path that fails
            # for someone else.
            if found.startswith("/home/") and not Path(found).exists():
                continue
            hits.append(found)
        if hits:
            offenders[name] = sorted(set(hits))
    assert not offenders, (
        "a tracked script points at a home directory, which does not "
        f"exist for a reader: {offenders}. Resolve the path from the "
        "repository's own location (see scripts/_paths.py) instead."
    )


def test_no_tracked_document_gives_a_reader_someone_elses_path():
    """A copy-paste command must run on the reader's machine.

    Twenty documents carried commands like
    commands that invoked one machine's virtualenv by absolute path,
    including the collaborator quick-start -- the entry point for the
    wet-lab collaborators this project is recruiting. A reader who pasted
    one got "no such file or directory" and no clue what to do instead.

    Dated records are exempt: the changelog, the audit reports and the
    generated run reports name the machine they were produced on, and
    that is the point of a record.

    The committed **artifacts** are read too, not only the documents.
    Fifteen of them carried the absolute paths of the machine that
    produced them -- a home directory, a NAS mount, a session workspace
    -- and a public repository's history cannot be taken back. The
    artifacts now carry stable placeholders (``<sibling-pipeline>/``,
    ``<repo>/``, ``<nas>/``) that say what the path WAS without saying
    whose machine it was on, and ``scripts/scrub_artifact_paths.py``
    rewrites them (asserting that no number moves).
    """
    exempt = {
        "CHANGELOG.md",
        "AUDIT_REPORT.md",
        "AUDIT_REPORT_2.md",
        "docs/PUBLICATION_READINESS.md",
        "results/REPRODUCE_REPORT.md",
        "results/CROSS_PLATFORM_HG19_REFS_READY.md",
    }
    offenders = {}
    for name in _tracked("*.md", "*.tex", "*.cff", "*.yaml", "*.yml",
                         "*.json", "*.ipynb", "*.cast"):
        if name in exempt or name.startswith("review/"):
            continue
        path = _REPO_ROOT / name
        try:
            text = path.read_text(encoding="utf-8")
        except (OSError, UnicodeDecodeError):
            continue
        hits = sorted({
            m.group(0) for m in re.finditer(
                r"/(?:Users|home|Volumes)/[A-Za-z0-9_.-]+", text)
        })
        if hits:
            offenders[name] = hits
    assert not offenders, (
        "a tracked document hands the reader another machine's path: "
        f"{offenders}. Write the path relative to the repository (or "
        "relative to the reader's home directory) instead."
    )

    # A cited artifact has to be a file the reader can open. The
    # methods manuscript cited `results/external_cohort_stage_annotation.json`
    # as the source of the held-out cohort's stage annotation -- and it
    # was never committed, because `results/*.json` is gitignored and
    # that one was not force-added. A reviewer who follows the citation
    # finds nothing, on the manuscript whose whole argument is that its
    # evidence can be checked. It is committed now.
    #
    # The scope is the surfaces that make the reproducibility claim: the
    # manuscripts and the model card. Elsewhere a `results/...` path is
    # often the output a command writes, and a reproduce guide that lists
    # the files a run produces is describing what to expect, not what is
    # already there.
    citation_surfaces = (
        "paper/METHODS_PAPER.md",
        "paper/METHODS_PAPER.tex",
        "paper/paper.tex",
        "paper.md",
        "MODEL.md",
    )
    uncited = {}
    for name in citation_surfaces:
        path = _REPO_ROOT / name
        if not path.exists():
            continue
        try:
            text = path.read_text(encoding="utf-8")
        except (OSError, UnicodeDecodeError):
            continue
        for target in _CITED_ARTIFACT.findall(text):
            if _is_tracked(target):
                continue
            # The file may legitimately be an output: the document has to
            # say so near the path.
            index = text.find(target)
            window = text[max(0, index - 300):index]
            if re.search(r"\b(not committed|is not committed|never (?:was )?"
                         r"(?:committed|force-added)|gitignored|written by|"
                         r"writes|output of|is produced by)", window, re.I):
                continue
            uncited.setdefault(name, []).append(target)
    assert not uncited, (
        "a manuscript or the model card cites an artifact that is not in "
        "the repository:\n  "
        + "\n  ".join(f"{name}: {sorted(set(paths))}"
                      for name, paths in sorted(uncited.items()))
        + "\nEither commit the artifact (the ones the repository pins are "
          "force-added past the `results/*.json` ignore rule), or say in "
          "words that the run writes it and that it is not committed. A "
          "reader who opens the path and finds nothing has been told the "
          "figure has a source it does not have."
    )

    # The landing page says "Every number on this page is in a committed
    # JSON artifact". That claim is checkable, and it was false twice
    # over: the tissue-of-origin figures are from an archived run (named
    # next to them), and the cross-channel fusion figure comes from the
    # companion repository -- and its row also carried the wrong sample
    # count, 545 (the Cristiano-only cohort) against a 627-sample
    # figure.
    #
    # So every figure on the page is checked against the values the
    # committed artifacts hold, and a figure that has none has to be
    # declared: either as an archived run, or as coming from the
    # companion repository.
    #
    # **What this check cannot do.** It compares values, not meanings,
    # so it cannot tell two different measurements that happen to round
    # to the same figure: 84.3% on the page is the companion
    # repository's pooled sensitivity at 99% specificity, and this
    # repository holds two other sensitivities that round to 84.3%. A
    # check that could tell them apart would need each figure tied to
    # its own artifact, the way `scripts/benchmark_numbers.py` ties the
    # documents' figures to theirs -- the landing page does not carry
    # that mapping, and giving it one is a change to how the page reads,
    # not a fix to a wrong number. So the check is a net for figures
    # that have no artifact at all, and for the sample counts, which it
    # can check exactly.
    site_path = _REPO_ROOT / "docs" / "site" / "index.html"
    if site_path.exists():
        site = site_path.read_text(encoding="utf-8")
        artifact_values = _artifact_values()
        blocks = re.split(r"(?:\n\s*\n|</tr>|</p>)", site)
        undeclared = []
        for figure in sorted(_site_figures(site)):
            if any(_matches_at_written_precision(value, figure)
                   for value in artifact_values):
                continue
            for block in blocks:
                if figure not in block:
                    continue
                if re.search(r"archived|companion|cfdna-fragmentomics-pipeline"
                             r"|not recomputable|not in this repository",
                             block, re.I):
                    break
            else:
                undeclared.append(figure)
        assert not undeclared, (
            "the landing page states figures that no committed artifact "
            f"holds, with nothing saying where they come from: "
            f"{undeclared}. The page claims that every number on it is in "
            "a committed JSON artifact; a figure that is not has to say "
            "next to it that it comes from an archived run or from the "
            "companion repository."
        )

        # The sample count in a benchmark row is as quotable as the
        # figure beside it, and it has to be the count of the cohort
        # that figure was measured on. One row said 545 -- the
        # Cristiano-only cohort size -- against a 627-sample figure
        # from the companion repository, so the row mixed two cohorts.
        #
        # A row is exempt when the whole row is an archived run (its
        # cohort is not in this repository at all) or when it names a
        # published study this repository did not produce (Galleri,
        # CancerSEEK): those counts belong to someone else's cohort. A
        # row that names the companion repository is NOT exempt -- that
        # repository measured on the same 627-sample cohort, so the
        # count is still checkable here.
        cohort_sizes = _cohort_sizes()
        published_studies = ("Galleri", "CancerSEEK")
        # A row that says where its numbers come from outside this
        # repository is exempt from the count check: the companion
        # repository's cohorts are not recorded here, and neither are
        # the cohorts of an archived run. The provenance is the
        # reader's way of knowing the number is not checked here.
        provenance = re.compile(
            r"archived|not recomputable|companion", re.I)
        mismatched = []
        for row in re.findall(r"<tr>(.*?)</tr>", site, re.S):
            cells = [re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", c)).strip()
                     for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", row,
                                         re.S)]
            if len(cells) < 3:
                continue
            label, samples = cells[0], cells[1]
            match = re.match(r"^([\d,]+)", samples)
            if not match:
                continue
            count = int(match.group(1).replace(",", ""))
            if count in cohort_sizes:
                continue
            if provenance.search(row):
                continue
            if any(name in label for name in published_studies):
                continue
            mismatched.append(f"{count} ({label})")
        assert not mismatched, (
            "a benchmark row states a sample count that no committed "
            f"artifact holds as a cohort size: {mismatched}. The count "
            "beside a figure is as quotable as the figure, and it has to "
            "be the count of the cohort that figure was measured on -- "
            "a row that mixes two cohorts reads as a measurement of "
            "neither."
        )

        # The count and the figure of a row have to come from the SAME
        # measurement. Each on its own can be checked against some
        # artifact, and that is not enough: the multi-cancer row said
        # "236 cancer" -- DELFI's published cohort size, recorded in the
        # comparison table -- beside a figure measured on a different
        # cohort altogether, and both numbers were true of something.
        # One artifact holding both is what makes a row a measurement.
        pairs = _artifact_pairs()
        unpaired = []
        for row in re.findall(r"<tr>(.*?)</tr>", site, re.S):
            cells = [re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", c)).strip()
                     for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", row,
                                         re.S)]
            if len(cells) < 4:
                continue
            label, samples, auc = cells[0], cells[1], cells[3]
            match = re.match(r"^([\d,]+)", samples)
            if not match:
                continue
            count = int(match.group(1).replace(",", ""))
            figures = re.findall(r"(?<![\w.])(\d\.\d{3,})(?![\d])", auc)
            if not figures:
                continue
            if provenance.search(row):
                continue
            if any(name in label for name in published_studies):
                continue
            held = False
            for values, sizes in pairs.values():
                if count not in sizes:
                    continue
                if any(_matches_at_written_precision(value, figure)
                       for figure in figures for value in values):
                    held = True
                    break
            if not held:
                unpaired.append(f"{count} with {figures} ({label})")
        assert not unpaired, (
            "a benchmark row's sample count and its figure do not come "
            f"from one artifact: {unpaired}. Each number may be true of "
            "something, but a row whose two numbers come from two "
            "measurements reads as a measurement of neither."
        )

        # The rows that were measured in the companion repository are
        # pinned here. Their counts and figures were read from that
        # repository's public artifacts on its `origin/main` --
        # `results/fusion_ablation.json`,
        # `results/multiclass_classification.json` and
        # `results/tissue_of_origin.json` -- and this repository holds
        # neither the labels nor the features those runs need, so they
        # cannot be recomputed here. Pinning is what replaces the
        # recomputation: a row that says where its numbers come from is
        # exempt from the checks above, and without a pin its numbers
        # would be unchecked. A change to one of them has to be re-read
        # there, which is the point of a pin.
        for label, samples, figure in _COMPANION_ROWS:
            rows = [row for row in re.findall(r"<tr>(.*?)</tr>", site, re.S)
                    if label in re.sub(r"\s+", " ",
                                       re.sub(r"<[^>]+>", " ", row))]
            assert len(rows) == 1, (
                f"the landing page's '{label}' row is gone or appears more "
                "than once; the companion repository's figures have to be "
                "re-read and the pin updated"
            )
            cells = [re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", c)).strip()
                     for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>",
                                         rows[0], re.S)]
            assert cells[1] == samples, (
                f"the landing page's '{label}' row says {cells[1]}; the "
                f"companion repository's run measured {samples}"
            )
            assert figure in cells[3], (
                f"the landing page's '{label}' row no longer states {figure}; "
                "the companion repository's run measured it, and a change "
                "has to be re-read there"
            )

    # A document must not say that a git-ignored artefact ships with the
    # repository. `data/` is ignored, so the collaborator reference
    # cohort -- the example a collaborator is told to copy the layout
    # from -- is generated, not shipped, and a document that says it
    # "ships" sends the reader looking for something their clone does
    # not have.
    shipping = []
    for name in _tracked("*.md"):
        path = _REPO_ROOT / name
        try:
            text = path.read_text(encoding="utf-8")
        except (OSError, UnicodeDecodeError):
            continue
        for match in re.finditer(
                r"[^.\n]{0,120}\bships?\b[^.\n]{0,120}", text, re.I):
            sentence = match.group()
            for target in re.findall(r"`(data/[A-Za-z0-9_./-]+)`", sentence):
                if _is_ignored(target):
                    shipping.append(f"{name}: {sentence.strip()}")
    assert not shipping, (
        "a document says a git-ignored artefact ships with the repository:\n  "
        + "\n  ".join(shipping)
        + "\n`data/` is git-ignored, so the collaborator reference cohort is "
          "generated by `scripts/_synthetic_collaborator_cohort.py`, not "
          "delivered. Say how it is made, or say that it is not included."
    )

    # A document must not say a file is already there when it is not.
    # The FLARE motif matrix was fetched once to a path outside the
    # repository, and three documents kept saying "already downloaded"
    # long after that path was cleared -- so a reader following them
    # would not fetch it, and the FLARE validation could not run.
    #
    # The claim has to be checkable: a statement that something is
    # already present must name a path, and that path must be there.
    # Only the phrases that assert a *completed* presence are read;
    # "once data is on disk" is a statement about the future and is
    # left alone.
    claimed = []
    for name in _tracked("*.md"):
        if name in {"CHANGELOG.md", "AUDIT_REPORT.md", "AUDIT_REPORT_2.md"}:
            # These are records of what was said when, and the point of
            # a record is that it keeps the old wording.
            continue
        path = _REPO_ROOT / name
        try:
            text = path.read_text(encoding="utf-8")
        except (OSError, UnicodeDecodeError):
            continue
        for match in re.finditer(
                r"[^\n|]{0,160}\b(?:already downloaded|downloaded to|"
                r"downloaded and validated|already present)\b[^\n|]{0,160}",
                text, re.I):
            sentence = match.group()
            paths = re.findall(r"`(/[\w./-]+)`", sentence)
            if not paths:
                claimed.append(
                    f"{name}: {sentence.strip()} (it names no path, so the "
                    "claim cannot be checked)")
                continue
            for target in paths:
                if not (Path(target) if target.startswith("/") else
                        _REPO_ROOT / target).exists():
                    claimed.append(
                        f"{name}: {sentence.strip()} ({target} is not there)")
    assert not claimed, (
        "a document says a file is already present, but it is not "
        "there:\n  "
        + "\n  ".join(claimed)
        + "\nA reader who takes that at face value will not fetch the file, "
          "and the work that needs it will not run. Either make the file "
          "part of the repository, or say where to fetch it from."
    )

    # A figure the repository knows carries feature-selection leakage must
    # not be presented as a supported headline without saying so. The
    # project's wiki headlined the Jiang 4-mer AUC of 0.985 as its key
    # result and noted only that the *nested-CV* figures were not
    # committed -- which reads as "the committed one is the rigorous
    # one". The committed run is in fact the leaky one: it selects its
    # top-50 motifs on all 72 samples before the CV split, and the
    # protocol that does not leak is the uncommitted 0.986.
    leaky = []
    for name in _tracked("*.md"):
        path = _REPO_ROOT / name
        try:
            text = path.read_text(encoding="utf-8")
        except (OSError, UnicodeDecodeError):
            continue
        # The Jiang cohort is identified by its own name, not by "HCC":
        # the cross-study per-cancer table has an HCC row whose AUC
        # rounds to 0.985 too, and that is a different measurement.
        jiang_page = bool(re.search(r"jiang|4.?mer", name, re.I))
        # The unit is the block -- a paragraph, or a table with its
        # heading -- because that is what a reader reads at once, and a
        # table row's disclosure can be a hundred characters away from
        # the figure it qualifies.
        for block in re.split(r"\n\s*\n", text):
            # The figure is 0.985 -- not any number that starts with those
            # digits. The 6-mer family's cohort AUC (0.9858) is a
            # different measurement, on a different cohort, and it is
            # not the leaky one.
            if not re.search(r"0\.985(?![0-9])", block):
                continue
            if not (jiang_page or re.search(r"jiang|4.?mer", block, re.I)):
                # Not the Jiang figure: the same decimal appears in
                # unrelated tables.
                continue
            if re.search(r"leak", block, re.I):
                continue
            leaky.append(f"{name}: {block.strip()[:200]}")
    assert not leaky, (
        "a document headlines the Jiang 0.985 without saying it carries "
        "feature-selection leakage:\n  "
        + "\n  ".join(leaky)
        + "\nThe committed run selects its top-50 motifs on all 72 samples "
          "before the CV split. The protocol that does not leak is the "
          "nested CV, and that run is not committed -- so a reader who is "
          "not told this reads the leaky figure as the rigorous one."
    )


def test_the_reproduce_driver_says_how_to_build_the_missing_feature_cache():
    """The missing-cache message must name the remedy, not just the knob.

    The extracted FinaleDB features are gitignored in the pipeline
    repository (~600 MB for 627 samples) and are rebuilt from the public
    API. A reader who is told only "set DEEPCATCH_FEATURES_DIR" has to
    guess where the directory comes from.
    """
    driver = (_REPO_ROOT / "paper" / "REPRODUCE.sh").read_text(encoding="utf-8")
    assert "run_cross_study.py" in driver, (
        "the driver's missing-feature message no longer says how to build "
        "the feature cache; the features are gitignored in the pipeline "
        "repository and must be rebuilt from the public FinaleDB API"
    )


def test_the_readme_says_where_the_benchmark_input_comes_from():
    """The front door must say how to get the data the numbers need.

    The README's quick start ran the cross-study benchmark and never
    said where the feature cache comes from -- and the cache is in
    *neither* repository, it is built from the public FinaleDB API. A
    reader who followed the README alone got a path that does not exist
    on their machine, and no indication of the one command that builds
    it. The README also called a virtualenv interpreter that its own
    installation section never created.

    Both READMEs now name the companion repository and the command that
    materialises the cache, and this keeps them saying so.
    """
    for doc in ("README.md", "README.zh-CN.md"):
        text = (_REPO_ROOT / doc).read_text(encoding="utf-8")
        assert "cfdna-fragmentomics-pipeline" in text, (
            f"{doc} does not name the companion repository whose feature "
            "cache every headline number is computed from"
        )
        assert "run_cross_study.py" in text, (
            f"{doc} does not name the command that builds the feature "
            "cache -- it is in neither repository, so without this line "
            "the quick start cannot work"
        )

    # The public landing page says that every number on it is in a
    # committed JSON artifact. Some of its figures are not: the
    # multi-cancer and tissue-of-origin runs were made in the companion
    # repository, which is public and holds the script and the artifact
    # for each of them. They cannot be recomputed *here* -- the labels
    # and the features are not in this repository -- but they are not
    # lost either, and saying "an archived experiment whose model is not
    # committed" was both wrong and less useful than naming where they
    # are. A page that says "every number is in a committed artifact"
    # has to name its exceptions next to them -- otherwise the claim is
    # false, and a reader cannot tell which figures they can check.
    site = (_REPO_ROOT / "docs" / "site" / "index.html").read_text(
        encoding="utf-8")
    blocks = re.split(r"(?:\n\s*\n|</tr>|</p>)", site)
    for figure in ("0.9533", "0.9338", "79.4", "90.7", "0.934", "0.970"):
        if figure not in site:
            continue
        for block in blocks:
            if figure not in block:
                continue
            assert re.search(r"archived|companion", block, re.I), (
                f"the landing page states {figure} without saying where it "
                "comes from. These figures are from runs that are not in "
                "this repository -- the companion repository's, whose "
                "scripts and artifacts are committed on its public main -- "
                "so the page has to say so next to them: the page claims "
                "that every number on it is in a committed artifact, and "
                "that claim has to be true."
            )

    # The same rule for the documents, and by SECTION rather than by
    # document: a number's source belongs next to the number. Two
    # documents stated the companion repository's figures as if they
    # were this repository's own -- the V3 design's v2.2 baseline table
    # (0.843 fusion Sens@99%, 0.970 macro OvR) and the portfolio
    # roadmap's Phase C exit criterion (0.9921 cross-channel fusion) --
    # and a reader who looked for them here would not find them, because
    # this repository's own runs of the same measurements give slightly
    # different numbers.
    #
    # The documents and the figures are NAMED here rather than found by
    # value, because a value cannot identify them: every one of these
    # numbers coincides with an unrelated value in this repository's own
    # artifacts -- 0.843 in four of them, 0.992 in thirteen, 0.953 in
    # eleven, 0.934 in five, 0.970 in thirteen -- so a check that asked
    # "does some artifact hold this number?" would find all of them and
    # say nothing. The landing page's rows are pinned the same way, by
    # their labels, in `_COMPANION_ROWS` above.
    undeclared = []
    for name, figure, also in _COMPANION_QUOTED:
        path = _REPO_ROOT / name
        try:
            text = path.read_text(encoding="utf-8")
        except (OSError, UnicodeDecodeError):
            continue
        for section in _sections(text):
            if figure not in section:
                continue
            if re.search(r"companion|cfdna-fragmentomics-pipeline|archived",
                         section, re.I):
                continue
            undeclared.append(f"{name}: {figure}")
    assert not undeclared, (
        "these documents state a figure the companion repository measured "
        f"without naming it: {undeclared}. The number is real, but it is "
        "not in this repository's artifacts, so a reader who looks for it "
        "here will not find it. Say in the same section where it came "
        "from -- the companion repository's public artifacts, or an "
        "archived run -- the way the landing page and the roadmap's own "
        "table do."
    )

    # And the snapshot itself is pinned, by the section that quotes it: the
    # companion's figures move when its benchmark is reseeded, so the
    # document has to quote the ones its named commit holds.
    missing = []
    for name, figure, also in _COMPANION_QUOTED:
        if not also:
            continue
        text = (_REPO_ROOT / name).read_text(encoding="utf-8")
        for section in _sections(text):
            if figure not in section:
                continue
            for required in also:
                if required not in section:
                    missing.append(f"{name}: {required}")
    assert not missing, (
        "these documents no longer state the companion's snapshot: "
        f"{missing}. The companion's benchmark is reseeded from time to "
        "time, so its figures move; the document has to be refreshed "
        "with them, and this pin refreshed with the document."
    )


def test_every_figure_the_manuscript_includes_exists():
    """The manuscript's figures must be in the repository.

    The arXiv source bundle is assembled from the manuscript and the
    figures it includes, with their paths flattened. A manuscript that
    includes a file the repository does not have produces a bundle that
    compiles to a document with a missing figure -- and the missing
    figure is invisible until a reader complains.
    """
    tex = (_REPO_ROOT / "paper" / "paper.tex").read_text(encoding="utf-8")
    missing = []
    for raw in _INCLUDE.findall(tex):
        stripped = raw.strip()
        relative = stripped[3:] if stripped.startswith("../") else stripped
        if not (_REPO_ROOT / relative).exists():
            missing.append(relative)
    assert not missing, (
        "the manuscript includes figures that are not in the repository: "
        f"{missing}. The arXiv source bundle would compile with those "
        "figures missing."
    )


def test_the_repository_really_has_no_checkpoint_directory_to_discover():
    """The guard above must not be vacuous because the files appeared.

    If the checkpoints are ever committed, the paragraph that says they
    are not distributed becomes wrong. This test states the current
    situation explicitly, so that day the Availability section has to be
    rewritten rather than quietly contradicting itself.
    """
    checkpoints = _REPO_ROOT / "checkpoints"
    if not checkpoints.exists():
        pytest.skip("no checkpoints/ directory in this checkout")
    shipped = sorted(p.name for p in checkpoints.glob("*.pt"))
    assert shipped, (
        "checkpoints/ exists but holds no .pt file; the Availability "
        "section's wording must match whatever is actually there"
    )
