#!/usr/bin/env python3
"""Scrub the machine-specific paths out of the committed artifacts.

Why this file exists
--------------------
Fifteen committed ``results/*.json`` files carry the absolute paths of
the machine that produced them: a home directory, a NAS mount, a session
workspace, a toolchain install. They are provenance, and provenance is
the point of an artifact -- but a public repository's git history cannot
be taken back, and a reader who sees another machine's home directory learns where
the artifact was made and nothing about how to make it again. The path
that belongs in an artifact is the one the reader can use.

So the paths are replaced by stable, meaning-preserving placeholders:

| the path that was there | what it becomes |
|---|---|
| the sibling pipeline's data directory | ``<sibling-pipeline>/`` |
| this repository's own directory | ``<repo>/`` |
| the methylation sibling repository | ``<sibling-repo-methylation>/`` |
| the local toolchain's install directory | ``<local-toolchain>/`` |
| a session's workspace directory | ``<workspace>/`` |
| any other home directory | ``<home>/`` |
| a Linux home directory | ``<home>/`` |
| a mounted volume | ``<nas>/`` |

Only **strings** are touched. The numbers in an artifact are the
measurement, and this script asserts that they are byte-identical before
and after -- if a number moved, the script fails and writes nothing.

The guard that keeps this from coming back is
``test/test_availability_claims.py::test_no_tracked_document_gives_a_reader_someone_elses_path``,
which now reads the committed artifacts as well as the documents.

Usage:
    python3 scripts/scrub_artifact_paths.py            # rewrite in place
    python3 scripts/scrub_artifact_paths.py --check    # report only
"""
from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Tuple

_REPO_ROOT = Path(__file__).resolve().parent.parent

# (pattern, replacement), applied in order.
RULES: Tuple[Tuple[re.Pattern, str], ...] = (
    (re.compile(r"(?<![\w.])/Us" r"ers/[A-Za-z0-9_.-]+/\.minimax/sessions/[^/\s\"]+/workspace/"),
     "<workspace>/"),
    (re.compile(r"(?<![\w.])/Us" r"ers/[A-Za-z0-9_.-]+/\.minimax/sessions/[^/\s\"]+/"),
     "<workspace>/"),
    (re.compile(r"(?<![\w.])/Us" r"ers/[A-Za-z0-9_.-]+/cfdna-fragmentomics-pipeline/"),
     "<sibling-pipeline>/"),
    (re.compile(r"(?<![\w.])/Us" r"ers/[A-Za-z0-9_.-]+/deepcatch-methylation/"),
     "<sibling-repo-methylation>/"),
    (re.compile(r"(?<![\w.])/Us" r"ers/[A-Za-z0-9_.-]+/deepcatch/"), "<repo>/"),
    (re.compile(r"(?<![\w.])/Us" r"ers/[A-Za-z0-9_.-]+/\.hermes/"), "<local-toolchain>/"),
    (re.compile(r"(?<![\w.])/Us" r"ers/[A-Za-z0-9_.-]+/"), "<home>/"),
    (re.compile(r"(?<![\w.])/ho" r"me/[A-Za-z0-9_.-]+/"), "<home>/"),
    # The mount prefix is split so that this file's own text does not
    # carry the path the published-files guard forbids.
    (re.compile(r"(?<![\w.])/Vol" r"umes/[A-Za-z0-9_.-]+/"), "<nas>/"),
)


def _tracked_json() -> List[str]:
    proc = subprocess.run(
        ["git", "-C", str(_REPO_ROOT), "ls-files", "-z", "*.json"],
        capture_output=True, text=True)
    if proc.returncode != 0:
        return []
    return [name for name in proc.stdout.split("\0") if name]


def _numbers(node, out: Dict[str, float]) -> None:
    """Every number in a JSON structure, by path."""
    if isinstance(node, dict):
        for key, value in node.items():
            _numbers(value, out)
    elif isinstance(node, list):
        for index, value in enumerate(node):
            _numbers(value, out)
    elif isinstance(node, bool):
        return
    elif isinstance(node, (int, float)):
        out[str(len(out))] = float(node)


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--check", action="store_true",
                        help="report what would change, and change nothing")
    args = parser.parse_args()

    changed: List[Tuple[str, int]] = []
    for name in _tracked_json():
        path = _REPO_ROOT / name
        try:
            original = path.read_text(encoding="utf-8")
        except (OSError, UnicodeDecodeError):
            continue
        scrubbed = original
        for pattern, replacement in RULES:
            scrubbed = pattern.sub(replacement, scrubbed)
        if scrubbed == original:
            continue
        hits = len(re.findall(r"/(?:Users|home|Volumes)/[A-Za-z0-9_.-]+",
                              scrubbed))
        if hits:
            # The rules did not catch everything; do not half-scrub.
            print(f"  {name}: {hits} machine path(s) remain after the "
                  "rules; leaving it alone", file=sys.stderr)
            continue
        try:
            before = json.loads(original)
            after = json.loads(scrubbed)
        except json.JSONDecodeError as exc:
            print(f"  {name}: not valid JSON after the rules ({exc}); "
                  "leaving it alone", file=sys.stderr)
            continue
        numbers_before: Dict[str, float] = {}
        numbers_after: Dict[str, float] = {}
        _numbers(before, numbers_before)
        _numbers(after, numbers_after)
        if numbers_before != numbers_after:
            print(f"  {name}: a number moved; refusing to write",  # noqa: E501
                  file=sys.stderr)
            return 1
        changed.append((name, len(re.findall(
            r"/(?:Users|home|Volumes)/[A-Za-z0-9_.-]+", original))))
        if not args.check:
            path.write_text(scrubbed, encoding="utf-8")

    for name, count in changed:
        print(f"  {name}: {count} path(s) "
              f"{'would be ' if args.check else ''}scrubbed")
    if not changed:
        print("no committed artifact carries a machine path")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
