#!/usr/bin/env python3
"""Record the environment the committed numbers were produced in.

Why this file exists
--------------------
Every number in this repository is a number produced by a particular
version of numpy, scikit-learn and the rest, on a particular Python, on
a particular platform. The artifacts record what the numbers ARE; nothing
in the tree recorded what produced them, so a reader who reinstalled the
dependencies a year later had no way to tell whether a difference was the
code or the library.

This script captures that: the interpreter, the platform, and the exact
version of every package the analysis actually uses. It is a snapshot,
not a lock file, and it is deliberately NOT what the CI installs -- the CI
installs floating versions on purpose, because pinning the matrix to one
numpy would make the Python 3.14 leg of it uninstallable. The snapshot
is the record of what produced the committed numbers; the upper bounds
added to the dependency ranges are what keeps a future major release from
quietly changing them.

Usage:
    python3 scripts/capture_environment.py \
        --out results/environment_snapshot.json
"""
from __future__ import annotations

import argparse
import json
import platform
import sys
import time
from importlib import metadata
from pathlib import Path
from typing import Dict

_REPO_ROOT = Path(__file__).resolve().parent.parent

# The packages the analysis actually imports, and the extras they live in.
PACKAGES = (
    "numpy",
    "scipy",
    "scikit-learn",
    "pandas",
    "matplotlib",
    "seaborn",
    "requests",
    "tqdm",
    "torch",
    "torch-geometric",
    "fastapi",
    "uvicorn",
    "pydantic",
    "pytest",
    "xgboost",
    "shap",
)


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", default=str(
        _REPO_ROOT / "results" / "environment_snapshot.json"))
    args = parser.parse_args()

    versions: Dict[str, str] = {}
    missing: list[str] = []
    for package in PACKAGES:
        try:
            versions[package] = metadata.version(package)
        except metadata.PackageNotFoundError:
            versions[package] = "not installed"
            missing.append(package)

    payload = {
        "schema_version": "1.0",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "purpose": ("the environment the committed numbers were produced "
                    "in: a snapshot of what produced them, not a lock file "
                    "the CI installs from"),
        "python": {
            "version": sys.version.split()[0],
            "implementation": platform.python_implementation(),
            "full_version": sys.version.replace("\n", " "),
        },
        "platform": {
            "system": platform.system(),
            "release": platform.release(),
            "machine": platform.machine(),
        },
        "packages": versions,
        "not_installed": missing,
        "note": ("the CI installs floating versions on purpose, because a "
                 "pinned numpy would make the newest Python leg of the "
                 "matrix uninstallable; the dependency ranges in "
                 "pyproject.toml carry the upper bounds that keep a future "
                 "major release from quietly changing these numbers"),
    }
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
    print(f"wrote {out_path}")
    for package, version in versions.items():
        print(f"  {package:16s} {version}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
