#!/usr/bin/env python3
"""Measure the methods manuscript's abstract, and check the documents that state it.

Why this file exists
--------------------
PLOS Computational Biology's submission guidelines say "The Abstract should
be succinct; it must not exceed 300 words", and five documents in this
repository state how long the methods manuscript's abstract is. They all
said **414 words** when they were written -- and the real number is now
**494**. The figure had been measured by hand, wrongly, and nothing ever
re-measured it, so it sat in the row that says "this would come back for
revision" and under-stated the gap by 22 words.

It happened again, and the same way. The abstract grew; the count moved to
436 and then to 494; and three documents kept the number they had -- the
candidate's own header, the gap it states beside the count, and the
compilation guide's table. None of them was in the list of documents this
script checked, so none of them was measured. The list is the whole list
now: a document that states the count is a document the count is checked
against, and a document can state more than one count.

A number in a row about a venue's limit is exactly the kind of thing the
count guard exists to catch, and it was not caught. So it is measured here,
by the same rule every time, and the documents that state it are checked
against the measurement.

The rule
--------
The abstract is the ``## Abstract`` section of ``paper/METHODS_PAPER.md`` --
the source the manuscript's LaTeX is generated from. Its words are counted
as the text a reader sees: the markdown emphasis markers are not words,
and the structured labels ("Background.", "Methods.", "Results.",
"Conclusions.") are, because they are part of the submitted text. The
generated LaTeX renders within two words of this -- the difference is LaTeX
symbols that become a single word -- so the figure is the same either way.

Usage
-----
    python3 scripts/count_manuscript_abstract.py         # print the count
    python3 scripts/count_manuscript_abstract.py --check  # fail if a document disagrees
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MANUSCRIPT = ROOT / "paper" / "METHODS_PAPER.md"

# The PLOS-variant candidate abstract, when it is present. It is a
# compression of the manuscript's abstract, so it is held to two things:
# the venue's cap, and the rule that a compression states no number the
# manuscript's abstract does not state. The second is what keeps it a
# compression -- an abridgement that quietly introduces a figure is a
# different abstract.
CANDIDATE = ROOT / "paper" / "METHODS_PAPER_PLOS_ABSTRACT.md"

# PLOS Computational Biology's cap, from its own submission guidelines
# (https://journals.plos.org/ploscompbiol/s/submission-guidelines, checked
# 2026-11-26): "The Abstract should be succinct; it must not exceed 300
# words." Bioinformatics Advances, the other candidate venue for this
# manuscript, states no limit.
PLOS_WORD_LIMIT = 300

# The documents that state the count, and how each of them states it.
# Every one of them is required to state it: a check that only verified a
# number *if* it were there could be defeated by deleting it.
#
# A document can state more than one count -- the candidate's own header
# states the length of the candidate *and* the length of the abstract it
# compresses -- so each entry is a list of (pattern, source) pairs.
STATED_IN = {
    "CHANGELOG.md": (
        (r"abstract measures \*\*(\d+) words\*\*", "manuscript"),
    ),
    "docs/JOURNAL_SUBMISSION.md": (
        (r"abstract measures \*\*(\d+) words\*\*", "manuscript"),
    ),
    "paper/METHODS_PAPER_STATUS.md": (
        (r"abstract here measures (\d+)", "manuscript"),
    ),
    # The candidate's own header states its length, so it is held to its
    # own measurement rather than the manuscript's -- and the same header
    # states the manuscript's length and how far over PLOS's cap it is,
    # which are held to the manuscript's. Both were stale: the header
    # said 436 for an abstract that measures 494, and under-stated the
    # gap by the same 58 words.
    "paper/METHODS_PAPER_PLOS_ABSTRACT.md": (
        (r"candidate measures \*\*(\d+) words\*\*", "candidate"),
        (r"abstract measures \*\*(\d+) words\*\*", "manuscript"),
        (r"so it is \*\*(\d+) over\*\*", "gap"),
    ),
    # The compilation guide's table states the manuscript's abstract too.
    "paper/README.md": (
        (r"carries the (\d+)-word abstract", "manuscript"),
    ),
}


def abstract_text(path: Path = MANUSCRIPT) -> str:
    """The manuscript's abstract, as written."""
    text = path.read_text(encoding="utf-8")
    start = text.index("## Abstract") + len("## Abstract")
    end = text.index("\n---", start)
    return text[start:end].strip()


def word_count(text: str) -> int:
    """The number of words in the abstract.

    The markdown emphasis markers are not words; everything else in the
    text is, including the structured labels.
    """
    return len(text.replace("**", " ").split())


def measured(path: Path = MANUSCRIPT) -> int:
    """The abstract's measured word count."""
    return word_count(abstract_text(path))


def stated_counts() -> dict[str, list[int]]:
    """The word counts each document states, keyed by document."""
    found: dict[str, list[int]] = {}
    for rel, checks in STATED_IN.items():
        path = ROOT / rel
        if not path.is_file():
            found[rel] = []
            continue
        text = path.read_text(encoding="utf-8")
        values: list[int] = []
        for pattern, _source in checks:
            values.extend(int(m) for m in re.findall(pattern, text))
        found[rel] = values
    return found


def _wanted(source: str) -> int | None:
    """The count a source is held to, or None if it has none."""
    if source == "manuscript":
        return measured()
    if source == "candidate":
        return candidate_words()
    if source == "gap":
        # How far over PLOS's cap the manuscript's abstract is.
        return measured() - PLOS_WORD_LIMIT
    return None


def check() -> list[str]:
    """The problems the documents have, if any."""
    problems: list[str] = []
    counts = {"manuscript": measured(), "candidate": candidate_words(),
              "gap": measured() - PLOS_WORD_LIMIT}
    for rel, checks in STATED_IN.items():
        path = ROOT / rel
        if not path.is_file():
            if any(source == "manuscript" for _pattern, source in checks):
                problems.append(
                    f"{rel} does not state the methods abstract's word "
                    f"count; state it ({counts['manuscript']} words) or "
                    f"remove it from the guard")
            continue
        text = path.read_text(encoding="utf-8")
        for pattern, source in checks:
            wanted = _wanted(source)
            if wanted is None:
                continue
            values = [int(m) for m in re.findall(pattern, text)]
            if not values:
                problems.append(
                    f"{rel} does not state the {source} abstract's word "
                    f"count; state it ({wanted} words) or remove it from "
                    f"the guard")
                continue
            for value in values:
                if value != wanted:
                    problems.append(
                        f"{rel} states {value} words; the abstract measures "
                        f"{wanted}")
    problems.extend(_candidate_problems())
    return problems


def _candidate_problems() -> list[str]:
    """The problems the PLOS candidate abstract has, if it is present."""
    if not CANDIDATE.is_file():
        return []
    problems: list[str] = []
    candidate = abstract_text(CANDIDATE)
    words = word_count(candidate)
    if words > PLOS_WORD_LIMIT:
        problems.append(
            f"the PLOS candidate abstract is {words} words; PLOS's cap is "
            f"{PLOS_WORD_LIMIT}")
    manuscript_numbers = set(re.findall(r"\d+\.\d+", abstract_text(MANUSCRIPT)))
    candidate_numbers = set(re.findall(r"\d+\.\d+", candidate))
    extra = sorted(candidate_numbers - manuscript_numbers)
    if extra:
        problems.append(
            "the PLOS candidate states numbers the manuscript's abstract does "
            "not: " + ", ".join(extra))
    return problems


def candidate_words() -> int | None:
    """The candidate abstract's word count, or None if it is absent."""
    if not CANDIDATE.is_file():
        return None
    return word_count(abstract_text(CANDIDATE))


def main() -> int:
    count = measured()
    print(f"methods manuscript abstract: {count} words "
          f"(PLOS Comp Bio limit {PLOS_WORD_LIMIT}, "
          f"{count - PLOS_WORD_LIMIT} over)")
    candidate = candidate_words()
    if candidate is not None:
        print(f"PLOS candidate abstract:   {candidate} words "
              f"(limit {PLOS_WORD_LIMIT}, "
              f"{PLOS_WORD_LIMIT - candidate} to spare)")
    problems = check()
    if problems:
        print()
        for problem in problems:
            print(f"  !! {problem}")
        return 1
    print("every document that states it states the measured count")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
