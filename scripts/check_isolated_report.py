#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Run an isolated report/dataset smoke test outside the repository tree.

Executes a small filtered verification with the offline mock engine in a
temporary directory (never writing repository reports/datasets), validates the
generated reports with ``reports/verify_reports.py --allow-subset``, and
independently checks that all generated dataset files are well-formed and cover
the complete registry.
"""
import argparse
import json
import re
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_BINARY = ROOT / "build" / "mathematical_benchmark"
MOCK_ENGINE = ROOT / "tests" / "fixtures" / "mock_engine.py"
MOCK_MANIFEST = ROOT / "tests" / "fixtures" / "sample_manifest.json"
VERIFY_REPORTS = ROOT / "reports" / "verify_reports.py"
SELECTED_CATEGORY = "ComplexGeometry.RootsOfUnity"
EXPECTED_SELECTED = 5
REQUIRED_DATASET_TEST_KEYS = (
    "id",
    "domain",
    "category",
    "difficulty",
    "description",
    "input",
    "expected",
    "validation",
)
TOTAL_RE = re.compile(r"^total:\s+(\d+)\s+registered tests$")


def run_command(cmd: list[str], cwd: Path) -> subprocess.CompletedProcess:
    return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)


def validate_datasets(dataset_dir: Path, expected_total: int) -> tuple[int, int]:
    files = sorted(dataset_dir.glob("*_tests.json"))
    if not files:
        raise RuntimeError(f"no dataset files generated under {dataset_dir}")
    all_ids: list[str] = []
    domains: set[str] = set()
    for path in files:
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            raise RuntimeError(f"invalid dataset JSON {path}: {exc}") from exc
        if not isinstance(data, dict):
            raise RuntimeError(f"dataset root is not an object: {path}")
        domain = data.get("domain")
        tests = data.get("tests")
        if not isinstance(domain, str) or not domain:
            raise RuntimeError(f"dataset missing domain: {path}")
        if not isinstance(tests, list):
            raise RuntimeError(f"dataset missing tests array: {path}")
        if data.get("count") != len(tests):
            raise RuntimeError(f"dataset count mismatch in {path}")
        domains.add(domain)
        for test in tests:
            if not isinstance(test, dict):
                raise RuntimeError(f"non-object dataset test in {path}")
            for key in REQUIRED_DATASET_TEST_KEYS:
                if not isinstance(test.get(key), str):
                    raise RuntimeError(f"dataset test in {path} missing/invalid {key}")
            if test.get("domain") != domain:
                raise RuntimeError(f"dataset test domain mismatch in {path}")
            all_ids.append(test["id"])
    if len(all_ids) != len(set(all_ids)):
        raise RuntimeError("dataset IDs are not unique")
    if len(all_ids) != expected_total:
        raise RuntimeError(
            f"dataset contains {len(all_ids)} tests, expected registry total {expected_total}"
        )
    return len(files), len(domains)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", default=str(DEFAULT_BINARY), help="path to mathematical_benchmark")
    args = parser.parse_args()
    binary = Path(args.binary).resolve()
    if not binary.is_file():
        print(f"error: binary not found: {binary}", file=sys.stderr)
        return 2

    try:
        with tempfile.TemporaryDirectory(prefix="mb-isolated-smoke-") as tmp:
            run_root = Path(tmp).resolve()
            try:
                run_root.relative_to(ROOT.resolve())
            except ValueError:
                pass
            else:
                print("error: isolated smoke directory unexpectedly lies inside repository", file=sys.stderr)
                return 2

            reports_dir = run_root / "reports"
            datasets_dir = run_root / "datasets"
            cmd = [
                str(binary),
                "--engine",
                "mock",
                "--cmd",
                f"{shlex.quote(sys.executable)} {shlex.quote(str(MOCK_ENGINE))}",
                "--manifest",
                str(MOCK_MANIFEST),
                "--category",
                SELECTED_CATEGORY,
                "--jobs",
                "2",
                "--emit-datasets",
                "--report-dir",
                str(run_root),
                "--dataset-dir",
                str(datasets_dir),
                "--quiet",
            ]
            completed = run_command(cmd, run_root)
            if completed.returncode != 0:
                raise RuntimeError(
                    f"isolated verification failed with exit code {completed.returncode}: "
                    f"{completed.stderr.strip() or completed.stdout.strip()}"
                )

            for name in (
                "results.mock.jsonl",
                "results.mock.json",
                "results.mock.csv",
                "summary.mock.json",
                "VERIFICATION_REPORT.mock.md",
            ):
                if not (reports_dir / name).is_file():
                    raise RuntimeError(f"isolated run missing report artifact: reports/{name}")

            verify_cmd = [
                sys.executable,
                str(VERIFY_REPORTS),
                "--engine",
                "mock",
                "--root",
                str(run_root),
                "--allow-subset",
                "--expected-total",
                str(EXPECTED_SELECTED),
                "--binary",
                str(binary),
            ]
            verified = run_command(verify_cmd, ROOT)
            if verified.returncode != 0:
                raise RuntimeError(
                    "isolated report verification failed: "
                    f"{verified.stderr.strip() or verified.stdout.strip()}"
                )

            listing = run_command([str(binary), "--list"], run_root)
            if listing.returncode != 0:
                raise RuntimeError(
                    f"--list failed in isolated run with exit code {listing.returncode}: "
                    f"{listing.stderr.strip()}"
                )
            registry_total = None
            for line in listing.stdout.splitlines():
                match = TOTAL_RE.match(line.strip()) or re.match(
                    r"^total:\s+(\d+)\s+registered tests$", line.strip()
                )
                if match:
                    registry_total = int(match.group(1))
            if registry_total is None:
                raise RuntimeError("could not parse registry total from --list in isolated run")

            dataset_files, domains = validate_datasets(datasets_dir, registry_total)
            subset_count = len(
                [
                    line
                    for line in (reports_dir / "results.mock.jsonl").read_text(encoding="utf-8").splitlines()
                    if line.strip()
                ]
            )
            if subset_count != EXPECTED_SELECTED:
                raise RuntimeError(
                    f"isolated report has {subset_count} records, expected {EXPECTED_SELECTED}"
                )
    except (OSError, RuntimeError, ValueError, json.JSONDecodeError) as exc:
        print(f"isolated report smoke check FAILED: {exc}", file=sys.stderr)
        return 1

    print(
        f"isolated report smoke check OK: {subset_count} selected {SELECTED_CATEGORY} "
        f"tests verified in temp report tree; {dataset_files} dataset files covering "
        f"{registry_total} unique tests across {domains} domains"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
