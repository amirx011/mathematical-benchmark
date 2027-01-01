#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Validate repository SPDX headers and canonical spec license/version metadata.

Checks:
  * every source, header, script, build file, CI workflow and Markdown document
    carries an SPDX-License-Identifier for GPL-3.0-or-later;
  * every JSON file under spec/ parses, declares the GPL-3.0-or-later license,
    and uses the canonical spec_version;
  * spec/version.json references an existing catalog file for every schema.
"""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
EXPECTED_LICENSE = "GPL-3.0-or-later"
SPDX_LINE = f"SPDX-License-Identifier: {EXPECTED_LICENSE}"

SOURCE_EXTS = {".hpp", ".cpp", ".py", ".sh", ".md", ".yml", ".yaml", ".cmake"}
SOURCE_NAMES = {"CMakeLists.txt", "Makefile"}
IGNORED_DIRS = {".git", "build", "build-adapters", "build-android", ".cache", "__pycache__"}
GENERATED_REPORT_SUFFIXES = {
    "results.json",
    "results.csv",
    "VERIFICATION_REPORT.md",
}
SPEC_FILES = {
    "comparators.json",
    "fields.json",
    "inputs.json",
    "operations.json",
    "outputs.json",
    "tolerances.json",
    "version.json",
}


def discover_files() -> list[Path]:
    paths: list[Path] = []
    for path in sorted(ROOT.rglob("*")):
        if not path.is_file():
            continue
        rel = path.relative_to(ROOT)
        if any(part in IGNORED_DIRS for part in rel.parts):
            continue
        if rel.parts and rel.parts[0] in {"datasets"}:
            continue
        if rel.parts and rel.parts[0] == "reports":
            if path.suffix == ".md":
                continue
            if path.name.startswith(("results.", "summary.")):
                continue
        if path.suffix not in SOURCE_EXTS and path.name not in SOURCE_NAMES:
            continue
        paths.append(path)
    return paths


def check_spdx(path: Path) -> str | None:
    try:
        lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError as exc:
        return f"{path.relative_to(ROOT)}: cannot read: {exc}"
    limit = 10 if path.suffix == ".md" else 3
    for line in lines[:limit]:
        if "SPDX-License-Identifier:" in line:
            if SPDX_LINE not in line:
                return f"{path.relative_to(ROOT)}: wrong SPDX license line {line.strip()!r}"
            return None
    return f"{path.relative_to(ROOT)}: missing '{SPDX_LINE}' in the first {limit} lines"


def check_spec() -> tuple[list[str], dict]:
    failures: list[str] = []
    spec_dir = ROOT / "spec"
    present = {p.name for p in spec_dir.glob("*.json")}
    missing = sorted(SPEC_FILES - present)
    if missing:
        failures.append(f"spec/: missing JSON file(s): {', '.join(missing)}")
    versions: dict[str, int] = {}
    loaded: dict[str, dict] = {}
    for path in sorted(spec_dir.glob("*.json")):
        where = path.relative_to(ROOT)
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            failures.append(f"{where}: invalid JSON: {exc}")
            continue
        if not isinstance(data, dict):
            failures.append(f"{where}: root must be a JSON object")
            continue
        loaded[path.name] = data
        if data.get("license") != EXPECTED_LICENSE:
            failures.append(
                f"{where}: license must be {EXPECTED_LICENSE!r}, "
                f"got {data.get('license')!r}"
            )
        version = data.get("spec_version")
        if not isinstance(version, int) or isinstance(version, bool):
            failures.append(f"{where}: missing integer spec_version")
        else:
            versions[path.name] = version
    if len(set(versions.values())) > 1:
        failures.append(f"spec/: inconsistent spec_version values: {versions}")
    canonical = versions.get("version.json")
    if canonical is not None and canonical != 1:
        failures.append(f"spec/version.json: expected spec_version 1, got {canonical}")
    version_doc = loaded.get("version.json", {})
    catalog = version_doc.get("catalog")
    if isinstance(catalog, dict):
        for name, filename in sorted(catalog.items()):
            if not isinstance(filename, str):
                failures.append(f"spec/version.json: catalog.{name} must be a filename")
                continue
            target = spec_dir / filename
            if not target.is_file():
                failures.append(
                    f"spec/version.json: catalog.{name} references missing spec/{filename}"
                )
    else:
        failures.append("spec/version.json: missing catalog object")
    total = len(loaded) if loaded else 0
    return failures, {"spec_files": total, "spec_version": canonical}


def main() -> int:
    failures = [problem for path in discover_files() if (problem := check_spdx(path))]
    spec_failures, info = check_spec()
    failures.extend(spec_failures)
    if failures:
        for failure in failures:
            print(f"error: {failure}", file=sys.stderr)
        print(
            f"license/spec validation FAILED: {len(failures)} issue(s)",
            file=sys.stderr,
        )
        return 1
    files_checked = len(discover_files())
    print(
        "license/spec validation OK: "
        f"{files_checked} source/doc files carry SPDX {EXPECTED_LICENSE}; "
        f"{info['spec_files']} spec/*.json files declare {EXPECTED_LICENSE}; "
        f"spec_version={info['spec_version']} and catalog references exist"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
