#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Fail when a CodeQL SARIF file contains error-level findings.

Usage: scripts/check_sarif.py reports/codeql-cpp.sarif [reports/codeql-python.sarif ...]
"""
from __future__ import annotations

import json
import sys
from pathlib import Path


def _rule_levels(run: dict) -> dict[str, str]:
    levels: dict[str, str] = {}
    tool = run.get("tool", {})
    for component in [tool.get("driver", {})] + list(tool.get("extensions", [])):
        for rule in component.get("rules", []) or []:
            rule_id = rule.get("id")
            if not rule_id:
                continue
            level = (
                rule.get("defaultConfiguration", {}).get("level")
                or rule.get("properties", {}).get("problem.severity")
                or "warning"
            )
            levels[str(rule_id)] = str(level).lower()
    return levels


def check_file(path: Path) -> list[str]:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except Exception as exc:  # pragma: no cover - defensive CLI handling
        return [f"{path}: cannot read SARIF: {exc}"]
    if not isinstance(data, dict) or not isinstance(data.get("runs"), list) or not data["runs"]:
        return [f"{path}: malformed SARIF: missing non-empty runs array"]

    problems: list[str] = []
    for run_index, run in enumerate(data.get("runs", [])):
        if not isinstance(run, dict):
            problems.append(f"{path} run#{run_index}: run entry is not an object")
            continue
        defaults = _rule_levels(run)
        for result in run.get("results", []) or []:
            rule_id = str(result.get("ruleId") or result.get("rule", {}).get("id") or "")
            level = result.get("level")
            if not level:
                level = defaults.get(rule_id, "warning")
            level = str(level).lower()
            if level != "error":
                continue
            locations = []
            for loc in result.get("locations", []) or []:
                physical = loc.get("physicalLocation", {})
                artifact = physical.get("artifactLocation", {})
                region = physical.get("region", {})
                uri = artifact.get("uri", "?")
                line = region.get("startLine", "?")
                locations.append(f"{uri}:{line}")
            where = ", ".join(locations) if locations else "<no location>"
            message = str(result.get("message", {}).get("text", "")).strip()
            problems.append(
                f"{path} run#{run_index} [{rule_id}] {where}: {message}"
            )
    return problems


def main(argv: list[str]) -> int:
    if len(argv) < 2:
        print(__doc__, file=sys.stderr)
        return 2
    problems: list[str] = []
    for raw in argv[1:]:
        path = Path(raw)
        if not path.exists():
            problems.append(f"{path}: missing SARIF file")
            continue
        problems.extend(check_file(path))
    if problems:
        print(f"CodeQL SARIF check FAILED ({len(problems)} error-level finding(s)):")
        for problem in problems:
            print(f"  - {problem}")
        return 1
    print(f"CodeQL SARIF check passed ({len(argv) - 1} file(s), 0 error-level findings).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
