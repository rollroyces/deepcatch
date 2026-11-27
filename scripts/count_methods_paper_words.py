#!/usr/bin/env python3
"""Measure the methods manuscript's length, and the prose in it.

Why this file exists
--------------------
`paper/METHODS_PAPER_STATUS.md` reports the manuscript's length so a
venue's word limit can be compared against it. The number it carried
was written by hand and was wrong in both of its forms: it said the
whole file reads 9,780 words when `wc -w` reads 9,870, and it called
the prose "~7,800 words" when the prose is 8,562. A hand count of a
document that grows is a number that is wrong the moment the document
is edited, and it was the number deciding whether the manuscript fits.

So it is measured here, by one rule, the same way every time:

  * **whole file** -- what `wc -w` reads, which counts every table
    cell, every code block and every markup character as part of a
    word;
  * **prose** -- what a reader actually reads: the fenced code blocks
    and the table rows are removed, and the remaining lines are
    counted with the same rule `wc -w` uses.

Both numbers are printed, because they answer different questions. The
whole-file count is what a venue's automated submission check sees.
The prose count is what a reviewer reads.

Usage
-----
    python3 scripts/count_methods_paper_words.py           # the counts
    python3 scripts/count_methods_paper_words.py --check   # fail if a
                                                          # document states
                                                          # a different one
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PAPER = ROOT / "paper" / "METHODS_PAPER.md"

# The documents that state the manuscript's length. Each one must state
# the measured count, so a number cannot be left behind when the
# manuscript grows.
DOCUMENTS = [
    "paper/METHODS_PAPER_STATUS.md",
]

_FENCE = re.compile(r"```.*?```", re.S)


def _words(text: str) -> int:
    """Count words the way ``wc -w`` does: by whitespace.

    ``wc -w`` counts sequences of non-whitespace characters, so a
    markdown table cell counts as one word and "AUC 0.9684" counts as
    two. A different rule would make the number this script prints
    disagree with the command the documents tell the reader to run.
    """
    return len(text.split())


def whole_file_words(text: str) -> int:
    """What `wc -w` reads: every token, markup and table cell included."""
    return _words(text)


def prose_words(text: str) -> int:
    """What a reader reads: no code blocks, no table rows."""
    without_code = _FENCE.sub(" ", text)
    lines = [line for line in without_code.splitlines()
             if not line.lstrip().startswith("|")]
    return _words("\n".join(lines))


def measure() -> dict:
    text = PAPER.read_text(encoding="utf-8")
    return {
        "whole_file": whole_file_words(text),
        "prose": prose_words(text),
    }


def _check(counts: dict) -> int:
    """Every document that states a count must state the measured one."""
    problems: list[str] = []
    for rel in DOCUMENTS:
        path = ROOT / rel
        if not path.exists():
            problems.append(f"{rel} does not exist")
            continue
        text = path.read_text(encoding="utf-8")
        for label, value in counts.items():
            written = f"{value:,}"
            if written not in text:
                problems.append(
                    f"{rel} does not state the measured {label} count "
                    f"({written})")
    if problems:
        print("The measured counts do not match the documents:")
        for problem in problems:
            print(f"  {problem}")
        print("\nRe-run this script for the current numbers, then update "
              "the documents.")
        return 1
    print("every document that states a count states the measured one")
    return 0


def main() -> int:
    counts = measure()
    print(f"methods manuscript whole file: {counts['whole_file']:,} words "
          f"(what `wc -w` reads)")
    print(f"methods manuscript prose:      {counts['prose']:,} words "
          f"(no code blocks, no table rows)")
    if "--check" in sys.argv:
        return _check(counts)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
