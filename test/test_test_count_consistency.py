"""The documents must agree on how many tests the suite has.

What went wrong
---------------
The repository stated its test count in fourteen places -- the
manuscript, the methods paper, the README badge, the reviewer note, the
JOSS readiness table. Those copies drifted apart (the CI split said 395
core while the total said 581), and every time a test file was added the
number had to be chased by hand. Nothing failed when they disagreed.

This test does not pin the count -- it cannot, because the count moves
whenever a test is added. It pins the AGREEMENT: every document that
states a count must state the same one, and the per-job split must add
up. A test file added without updating the documents fails here.
"""
from __future__ import annotations

import re
from pathlib import Path

import pytest

_REPO_ROOT = Path(__file__).resolve().parent.parent

# Documents that state the suite's size. Each must quote the same total.
#
# `docs/PREPRINT_ABSTRACT.md` is NOT in this list, and no longer states a
# count: it is generated from the manuscript's abstract
# (`scripts/generate_preprint_abstract.py`), and the manuscript's abstract
# does not quote the suite size. It used to be here because the document
# was separately written and carried "All code (820 tests)" -- a sentence
# the paper itself does not make. The guard's rule is that documents
# which state a count must state the same one, not that every document
# must state one.
COUNT_DOCS = [
    "paper/paper.tex",
    "paper/METHODS_PAPER.md",
    "paper/PAPER.md",
    "paper.md",
    "README.md",
    # The Chinese README is a translation of the English one, and its
    # badge had drifted to 919 while the English one said 953 -- the
    # agreement test below compared the documents with each other and
    # the Chinese README was not among them.
    "README.zh-CN.md",
    "REVIEWERS.md",
    "NEXT_STEPS.md",
    "TEAM.md",
    "docs/JOURNAL_SUBMISSION.md",
    "docs/PORTFOLIO_ROADMAP.md",
    "docs/PATH_TO_IMPACT.md",
    # The public docs site quotes the suite's size in its quickstart, and
    # a reader lands on it before anything else.
    "docs/site/index.html",
]

# "658 tests", "658 collected", "Tests-658%20collected", "(658 tests)"
#
# The counts are three or four digits: the suite passed a thousand tests,
# and a three-digit-only pattern stops matching the badge ("Tests-1002%20")
# -- which leaves the README looking as if it states no count at all.
_COUNT_PATTERNS = (
    r"(\d{3,4})\s+tests\b",
    # The methods abstract and the candidate that compresses it both say
    # "ships with N regression tests", and the word "regression" between
    # the number and "tests" is what let them keep a count the guard
    # could not see: the manuscript said 1,055 and the candidate 1,040
    # while the suite was 1,120.
    r"(\d{3,4})\s+regression\s+tests\b",
    r"(\d{3,4})\s+collected\b",
    r"Tests-(\d{3,4})%20",
    r"\((\d{3,4})\s+tests\)",
)

# The README also describes a narrower gate ("Combined fast-path gate |
# 233 collected"), which is a different number about a different set of
# tests. Only its badge counts as the suite's size.
_DOC_PATTERNS = {
    "README.md": (r"Tests-(\d{3,4})%20",),
    # Same reason for the Chinese README: its badge states the suite's
    # size; its table states other numbers (the src/ discovery, the gate)
    # that belong to their own checks.
    "README.zh-CN.md": (r"Tests-(\d{3,4})%20",),
}


def _real_torch_installed() -> bool:
    """Is the real torch available?

    The suite's size depends on the deep-learning extra: the foundation
    module's tests are skipped without it, so the full-suite count only
    exists where torch is installed. The repository installs a STUB
    torch when the real one is missing (`src/multimodal_fusion/
    advanced_fusion.py`), and the stub is not torch.
    """
    try:
        import torch
    except ImportError:
        return False
    return not getattr(torch, "__deepcatch_stub__", False)


requires_real_torch = pytest.mark.skipif(
    not _real_torch_installed(),
    reason="the suite's size depends on the deep-learning extra; the "
           "[api] extra provides torch",
)


def _stated_counts(path: str) -> set[int]:
    text = (_REPO_ROOT / path).read_text(encoding="utf-8")
    if path.endswith(".html"):
        # The docs site's statistics live in markup: the number and the
        # word "tests" are separate elements, so the tags have to go
        # before the count can be read -- otherwise a stale number hides
        # behind its own markup.
        text = re.sub(r"<[^>]+>", " ", text)
    found = set()
    for pattern in _DOC_PATTERNS.get(path, _COUNT_PATTERNS):
        found.update(int(m) for m in re.findall(pattern, text))
    return found


@pytest.mark.parametrize("path", COUNT_DOCS)
def test_document_states_the_test_count(path):
    counts = _stated_counts(path)
    assert counts, (
        f"{path} does not state the suite's test count; every document that "
        f"quotes it must be updated together"
    )


def test_all_documents_quote_the_same_test_count():
    # The PLOS candidate abstract is checked here and not in COUNT_DOCS:
    # that list is the parameter of the test above, so adding a document
    # to it adds a collected test -- and the suite's size is a number
    # every document has to agree on, so it cannot move for a check.
    # The candidate states the count in its own text, where it had
    # drifted to 1,040 against the manuscript's 1,055, with neither of
    # them the suite's 1,120.
    documents = list(COUNT_DOCS) + ["paper/METHODS_PAPER_PLOS_ABSTRACT.md"]
    per_doc = {path: _stated_counts(path) for path in documents}
    totals = set()
    for path, counts in per_doc.items():
        totals |= counts
    assert len(totals) == 1, (
        "the documents disagree on the test count: "
        + "; ".join(f"{p} says {sorted(c)}" for p, c in per_doc.items())
    )


@requires_real_torch
def test_the_ci_split_adds_up_to_the_total():
    """The two CI jobs must account for every test."""
    total = None
    splits = []
    for path in COUNT_DOCS:
        text = (_REPO_ROOT / path).read_text(encoding="utf-8")
        for match in re.finditer(
                r"(\d{3,4})\s+tests?[^.]*?\((\d{3,4})\s+core\s*\+\s*(\d{3,4})\s+deep",
                text):
            total = int(match.group(1))
            splits.append((int(match.group(2)), int(match.group(3))))
    if not splits:
        pytest.skip("no document states the per-job split")
    for core, deep in splits:
        assert core + deep == total, (
            f"the CI split {core} + {deep} does not add up to the stated "
            f"total {total}")


@requires_real_torch
def test_the_readme_suite_table_matches_reality():
    """The README's per-suite test table must be the counts, not old ones.

    The README states how many tests each suite contributes and what
    the fast-path gate yields. Those numbers drifted (the biomedical-
    review suite said 24 when it had 37; the gate said "233 collected"
    when it collected 540), and nothing checked them -- the agreement
    test above only compares the documents with each other. This
    collects each suite and compares.
    """
    import subprocess
    import sys

    def collected(*args) -> int:
        proc = subprocess.run(
            [sys.executable, "-m", "pytest", *args, "--collect-only", "-q",
             "-o", "addopts="],
            cwd=_REPO_ROOT, capture_output=True, text=True, timeout=600,
        )
        if proc.returncode != 0:
            pytest.skip(f"collection failed here: {proc.stderr[-300:]}")
        for line in proc.stdout.splitlines():
            match = re.search(r"(\d+) tests? collected", line)
            if match:
                return int(match.group(1))
        return 0

    readme = (_REPO_ROOT / "README.md").read_text(encoding="utf-8")

    suites = {
        "`test/test_publication_readiness.py`": "test/test_publication_readiness.py",
        "`test/test_biomedical_review_fixes.py`": "test/test_biomedical_review_fixes.py",
        "`test/test_foundation_smoke.py`": "test/test_foundation_smoke.py",
        "`src/foundation/test_integration.py`": "src/foundation/test_integration.py",
    }
    for label, path in suites.items():
        stated = re.search(
            r"\|\s*" + re.escape(label) + r"\s*\|\s*(\d+)\s*\|", readme)
        assert stated, f"the README no longer states a count for {label}"
        real = collected(path)
        assert int(stated.group(1)) == real, (
            f"the README says {label} has {stated.group(1)} tests; it "
            f"collects {real}")

    # The fast-path gate: the README states both the collected total and
    # the outcome of running it.
    total = collected("test/", "src/foundation/test_integration.py")
    stated_total = re.search(
        r"\*\*Combined fast-path gate\*\*\s*\|\s*\*\*(\d+)\s+collected\*\*", readme)
    assert stated_total, "the README no longer states the fast-path gate total"
    assert int(stated_total.group(1)) == total, (
        f"the README says the fast-path gate collects "
        f"{stated_total.group(1)}; it collects {total}")


def _collect_counts(*args: str) -> tuple[int, int]:
    """(collected, deselected) for a pytest --collect-only run.

    pytest prints "228/228 tests collected (11 deselected)" when a marker
    deselects tests, so the two numbers have to be read separately: the
    first is the whole suite, the second is what the marker removed.
    """
    import subprocess
    import sys

    proc = subprocess.run(
        [sys.executable, "-m", "pytest", *args, "--collect-only", "-q",
         "-o", "addopts="],
        cwd=_REPO_ROOT, capture_output=True, text=True, timeout=600,
    )
    if proc.returncode != 0:
        pytest.skip(f"collection failed here: {proc.stderr[-300:]}")
    match = re.search(r"(\d+)(?:/(\d+))? tests? collected", proc.stdout)
    collected = int(match.group(2) or match.group(1)) if match else 0
    dropped = re.search(r"(\d+) deselected", proc.stdout)
    return collected, (int(dropped.group(1)) if dropped else 0)


def _workflow_job_count() -> int:
    """How many CI jobs the workflow files define.

    Counted with a regex rather than a YAML parser: PyYAML is not among
    the core job's installed packages, and a dependency added for a
    guard would be a dependency the guard itself could fail on.
    """
    total = 0
    for path in sorted((_REPO_ROOT / ".github" / "workflows").glob("*.yml")):
        in_jobs = False
        for line in path.read_text(encoding="utf-8").splitlines():
            if re.match(r"^jobs:\s*$", line):
                in_jobs = True
                continue
            if not in_jobs:
                continue
            if line and not line[0].isspace() and not line.startswith("#"):
                break
            if re.match(r"^  [A-Za-z0-9_-]+:\s*$", line):
                total += 1
    return total


@requires_real_torch
def test_the_results_md_test_status_row_matches_the_measured_counts():
    """RESULTS.md's test-status row must be the counts, not old ones.

    RESULTS.md is the consolidated results document a reviewer opens
    first, and its Section 8 said "28 tests in `test/`" while the suite
    collected 645 -- three generations stale, and no check covered it.
    The agreement test above covers the documents that state the TOTAL;
    this row states three different numbers (the standalone directory,
    the foundation integration file, and the whole suite), so it needs
    its own check.
    """
    results = (_REPO_ROOT / "RESULTS.md").read_text(encoding="utf-8")
    row = re.search(r"^\|\s*DeepCatch\s*\|(.+?)\|\s*$", results, re.M)
    assert row, "RESULTS.md no longer states a DeepCatch test-status row"
    stated = row.group(1)

    for label, real in (
        ("the standalone test directory", _collect_counts("test/")[0]),
        ("the foundation integration file",
         _collect_counts("src/foundation/test_integration.py")[0]),
        ("the whole suite", _collect_counts("src", "test")[0]),
    ):
        assert f"**{real}**" in stated, (
            f"RESULTS.md's test-status row does not state {label} as "
            f"{real}: {stated.strip()}")

    # The same document states the standalone directory's count a second
    # time, in prose ("`pytest test/` collects **N** (the standalone test
    # files)"). The row check above cannot see that sentence, and it was
    # left at an older count for exactly that reason -- so the count a
    # reader takes from the paragraph was a generation behind the row
    # above it.
    prose = re.search(r"`pytest test/`\s*collects\s*\*\*(\d+)\*\*", results)
    assert prose, "RESULTS.md no longer states the standalone count in prose"
    real_standalone = _collect_counts("test/")[0]
    assert int(prose.group(1)) == real_standalone, (
        f"RESULTS.md says `pytest test/` collects {prose.group(1)}; it "
        f"collects {real_standalone}")

    jobs = _workflow_job_count()
    assert f"{jobs} jobs" in stated, (
        f"RESULTS.md's test-status row does not state the CI job count "
        f"as {jobs}: {stated.strip()}")


@requires_real_torch
def test_the_readme_src_discovery_row_matches_reality():
    """The README's "Full src/ discovery" row must be the real numbers.

    The row states three numbers -- collected, run, deselected -- and the
    per-suite table guard below checks the named suites but not this one,
    so the row could drift on its own.
    """
    readme = (_REPO_ROOT / "README.md").read_text(encoding="utf-8")
    stated = re.search(
        r"\|\s*Full `src/` discovery\s*\|\s*(\d+)\s+collected\s*\|[^|]*?"
        r"(\d+)\s+run\s*,\s*(\d+)\s+deselected",
        readme,
    )
    assert stated, "the README no longer states the src/ discovery row"

    all_collected, _ = _collect_counts("src/")
    not_slow_collected, deselected = _collect_counts("src/", "-m", "not slow")
    assert int(stated.group(1)) == all_collected, (
        f"the README says src/ discovery collects {stated.group(1)}; it "
        f"collects {all_collected}")
    assert int(stated.group(2)) == not_slow_collected - deselected, (
        f"the README says src/ discovery runs {stated.group(2)}; it runs "
        f"{not_slow_collected - deselected}")
    assert int(stated.group(3)) == deselected, (
        f"the README says src/ discovery deselects {stated.group(3)}; it "
        f"deselects {deselected}")


@requires_real_torch
def test_the_stated_count_matches_the_real_collection():
    """The stated count must be the count, not a number that used to be.

    Every document agreeing on a wrong number is still wrong, so this
    test pins the AGREEMENT against reality: it collects the suite and
    compares what the documents claim with what is actually collected.

    It also protects the other direction. The count is updated by
    replacing a string across the documents, and a raw replacement
    silently rewrites any longer number that contains it -- that is how
    the external-validation figure 0.7097 became 0.7237 in two
    successive count updates. Collection is the ground truth, so this
    test fails the moment the two diverge.
    """
    import subprocess
    import sys

    proc = subprocess.run(
        [sys.executable, "-m", "pytest", "src", "test", "--collect-only", "-q",
         "-o", "addopts="],
        cwd=_REPO_ROOT, capture_output=True, text=True, timeout=600,
    )
    if proc.returncode != 0:
        pytest.skip(f"collection failed here: {proc.stderr[-300:]}")
    real = None
    for line in proc.stdout.splitlines():
        match = re.search(r"(\d+) tests? collected", line)
        if match:
            real = int(match.group(1))
            break
    assert real is not None, (
        "could not read the collected count from pytest's output:\n"
        f"{proc.stdout[-500:]}")

    stated = set()
    for path in COUNT_DOCS:
        stated |= _stated_counts(path)
    assert stated == {real}, (
        f"the documents state {sorted(stated)} tests but the suite collects "
        f"{real}. Update every place that states the count (and the CI "
        f"split) together.")
