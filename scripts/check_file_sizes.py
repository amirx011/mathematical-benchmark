#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Enforce the Phase 2.5 source-file size budget.

Every source file under include/, src/, suites/, tests/, scripts/, and
adapters/ with a source-code extension (.hpp, .cpp, .py, .sh) must stay at or
below the hard limit (default 800 physical lines); files above the soft limit
(default 600 lines) are reported as warnings. Generated data/artifacts under
datasets/, reports/, and build/ are intentionally excluded.
"""
import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
ROOTS = ("include", "src", "suites", "tests", "scripts", "adapters")
EXTENSIONS = {".hpp", ".cpp", ".py", ".sh"}
IGNORED_DIRS = {"__pycache__", ".git", "build"}


def iter_sources() -> list[Path]:
    paths: list[Path] = []
    for root_name in ROOTS:
        root = ROOT / root_name
        if not root.is_dir():
            continue
        for path in sorted(root.rglob("*")):
            if not path.is_file():
                continue
            if path.suffix not in EXTENSIONS:
                continue
            if any(part in IGNORED_DIRS for part in path.parts):
                continue
            paths.append(path)
    return paths


def count_lines(path: Path) -> int:
    data = path.read_bytes()
    if not data:
        return 0
    return data.count(b"\n") + (0 if data.endswith(b"\n") else 1)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check",
        action="store_true",
        help="check file sizes (default action)",
    )
    parser.add_argument(
        "--hard-limit",
        type=int,
        default=800,
        help="maximum allowed physical lines (default: 800)",
    )
    parser.add_argument(
        "--soft-limit",
        type=int,
        default=600,
        help="warning threshold in physical lines (default: 600)",
    )
    args = parser.parse_args()
    if args.hard_limit <= args.soft_limit:
        print("error: --hard-limit must exceed --soft-limit", file=sys.stderr)
        return 2

    failures: list[str] = []
    warnings: list[str] = []
    checked = 0
    for path in iter_sources():
        checked += 1
        lines = count_lines(path)
        rel = path.relative_to(ROOT)
        if lines > args.hard_limit:
            failures.append(f"{rel}: {lines} lines (hard limit {args.hard_limit})")
        elif lines > args.soft_limit:
            warnings.append(f"{rel}: {lines} lines (soft limit {args.soft_limit})")

    for warning in warnings:
        print(f"warning: {warning}", file=sys.stderr)
    if failures:
        for failure in failures:
            print(f"error: {failure}", file=sys.stderr)
        print(
            f"file size check FAILED: {len(failures)} file(s) exceed "
            f"{args.hard_limit} lines ({checked} checked, {len(warnings)} warning(s))",
            file=sys.stderr,
        )
        return 1
    print(
        f"file size check OK: {checked} source files checked, "
        f"{len(warnings)} above soft limit {args.soft_limit}, "
        f"none above hard limit {args.hard_limit}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
