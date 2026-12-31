#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify deterministic ``--seed`` behavior with the offline fixture engine.

Runs a seed-sensitive category (B5.3_nonlinear_second_order) three times:
the same seed with ``--jobs 1`` and ``--jobs 2``, plus a different seed. The
stable input/contract/oracle fields must match for the repeated seed and must
change when the seed changes. No external CAS library is required.
"""
import argparse
import json
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_BINARY = ROOT / "build" / "mathematical_benchmark"
MOCK_ENGINE = ROOT / "tests" / "fixtures" / "mock_engine.py"
MOCK_MANIFEST = ROOT / "tests" / "fixtures" / "sample_manifest.json"
CATEGORY = "B5.3_nonlinear_second_order"
SEED_A = 424242
SEED_B = 999999
STABLE_FIELDS = (
    "id",
    "domain",
    "category",
    "difficulty",
    "operation",
    "input",
    "expected",
    "validation_method",
    "engine_request",
    "engine_expected",
    "engine_compare_kind",
    "status",
    "engine_capability_state",
    "engine_answer",
    "engine_failure_kind",
)


def run_case(binary: Path, seed: int, jobs: int, report_dir: Path) -> list[dict]:
    command = (
        f"{shlex.quote(sys.executable)} {shlex.quote(str(MOCK_ENGINE))}"
    )
    cmd = [
        str(binary),
        "--engine",
        "mock",
        "--cmd",
        command,
        "--manifest",
        str(MOCK_MANIFEST),
        "--category",
        CATEGORY,
        "--seed",
        str(seed),
        "--jobs",
        str(jobs),
        "--no-emit-datasets",
        "--report-dir",
        str(report_dir),
        "--quiet",
    ]
    completed = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    if completed.returncode not in (0, 1):
        raise RuntimeError(
            f"verification failed with exit code {completed.returncode}: "
            f"{completed.stderr.strip() or completed.stdout.strip()}"
        )
    jsonl = report_dir / "reports" / "results.mock.jsonl"
    summary = report_dir / "reports" / "summary.mock.json"
    if not jsonl.is_file() or not summary.is_file():
        raise RuntimeError(f"missing report artifacts under {report_dir / 'reports'}")
    meta = json.loads(summary.read_text(encoding="utf-8"))
    if meta.get("seed") != seed:
        raise RuntimeError(f"summary seed {meta.get('seed')!r} != requested {seed}")
    records = [
        json.loads(line)
        for line in jsonl.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    if not records:
        raise RuntimeError(f"no records produced for category {CATEGORY}")
    return records


def projection(records: list[dict]) -> list[tuple[str, ...]]:
    rows = [tuple(str(record.get(field, "")) for field in STABLE_FIELDS) for record in records]
    rows.sort(key=lambda row: row[0])
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", default=str(DEFAULT_BINARY), help="path to mathematical_benchmark")
    args = parser.parse_args()
    binary = Path(args.binary).resolve()
    if not binary.is_file():
        print(f"error: binary not found: {binary}", file=sys.stderr)
        return 2

    try:
        with tempfile.TemporaryDirectory(prefix="mb-determinism-") as tmp:
            base = Path(tmp)
            first = run_case(binary, SEED_A, 1, base / "a-j1")
            second = run_case(binary, SEED_A, 2, base / "a-j2")
            other = run_case(binary, SEED_B, 2, base / "b-j2")
    except (OSError, RuntimeError, ValueError, json.JSONDecodeError) as exc:
        print(f"determinism check FAILED: {exc}", file=sys.stderr)
        return 1

    first_rows = projection(first)
    second_rows = projection(second)
    other_rows = projection(other)
    if len(first_rows) != len(second_rows):
        print(
            "determinism check FAILED: seed "
            f"{SEED_A} produced {len(first_rows)} vs {len(second_rows)} records",
            file=sys.stderr,
        )
        return 1
    if first_rows != second_rows:
        print(
            f"determinism check FAILED: seed {SEED_A} differs between --jobs 1 and --jobs 2",
            file=sys.stderr,
        )
        return 1
    if [row[0] for row in first_rows] != [row[0] for row in other_rows]:
        print(
            f"determinism check FAILED: seed {SEED_B} changed the selected test IDs",
            file=sys.stderr,
        )
        return 1

    input_changes = sum(
        1
        for row_a, row_b in zip(first_rows, other_rows)
        if row_a[5] != row_b[5] or row_a[6] != row_b[6] or row_a[8] != row_b[8]
    )
    if input_changes == 0:
        print(
            f"determinism check FAILED: seed {SEED_B} did not change deterministic "
            f"inputs/expected/requests for {CATEGORY}",
            file=sys.stderr,
        )
        return 1

    print(
        f"determinism check OK: {len(first_rows)} {CATEGORY} tests identical for "
        f"seed {SEED_A} (jobs=1 vs jobs=2); seed {SEED_B} changed "
        f"inputs/expected/requests on {input_changes} test(s)"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
