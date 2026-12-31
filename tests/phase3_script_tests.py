#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Phase 3 script contract tests for capability-matrix and SARIF checks."""
import importlib.util
import json
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MATRIX = ROOT / "scripts" / "build_capability_matrix.py"
SARIF = ROOT / "scripts" / "check_sarif.py"
VERIFY = ROOT / "reports" / "verify_reports.py"
failures = 0
checks = 0


def check(name: str, condition: bool, detail: str = "") -> None:
    global failures, checks
    checks += 1
    if not condition:
        failures += 1
        print(f"FAIL: {name}{': ' + detail if detail else ''}", file=sys.stderr)


def run(cmd: list[str]) -> subprocess.CompletedProcess:
    return subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, check=False)


def record(test_id: str, domain: str, category: str, difficulty: str) -> dict:
    return {
        "id": test_id,
        "domain": domain,
        "category": category,
        "difficulty": difficulty,
        "status": "pass",
        "engine_failure_kind": "",
        "engine_capability_state": "SUPPORTED",
        "engine_backend": "mock",
        "engine_route": "calc.evaluate",
        "engine_compare_kind": "exact",
        "engine_request": "{}",
        "engine_expected": "1",
    }


def test_matrix(tmp: Path) -> None:
    rows = [
        record("ALG-0001", "algebra", "A1.1_linear_equations", "easy"),
        record("ALG-0002", "algebra", "A1.1_linear_equations", "medium"),
        record("ODE-0001", "ode", "B1.1_first_order", "easy"),
    ]
    jsonl = tmp / "results.mock.jsonl"
    jsonl.write_text("".join(json.dumps(r) + "\n" for r in rows), encoding="utf-8")
    registry = tmp / "registry.tsv"
    registry.write_text(
        "".join(f"{r['id']}|{r['domain']}|{r['category']}|{r['difficulty']}\n"
                for r in rows),
        encoding="utf-8",
    )
    matrix = tmp / "matrix.json"
    built = run([
        sys.executable, str(MATRIX), "--input", str(jsonl),
        "--expected-registry", str(registry), "--output", str(matrix),
    ])
    check("matrix build", built.returncode == 0, built.stderr)
    checked = run([
        sys.executable, str(MATRIX), "--input", str(jsonl),
        "--expected-registry", str(registry), "--output", str(matrix), "--check",
    ])
    check("matrix deterministic check", checked.returncode == 0, checked.stderr)

    # Reordering input rows must not change the deterministic matrix output.
    jsonl_reordered = tmp / "results.reordered.jsonl"
    jsonl_reordered.write_text(
        "".join(json.dumps(r) + "\n" for r in reversed(rows)), encoding="utf-8"
    )
    matrix_reordered = tmp / "matrix.reordered.json"
    built_rev = run([
        sys.executable, str(MATRIX), "--input", str(jsonl_reordered),
        "--expected-registry", str(registry), "--output", str(matrix_reordered),
    ])
    check("matrix build reordered", built_rev.returncode == 0, built_rev.stderr)
    check(
        "matrix category ordering deterministic",
        matrix.exists() and matrix_reordered.exists()
        and matrix.read_text() == matrix_reordered.read_text(),
    )

    drifted = run([
        sys.executable, str(MATRIX), "--input", str(jsonl),
        "--expected-registry", str(registry), "--output", str(matrix),
        "--expected-total", "2", "--check",
    ])
    check("matrix rejects conflicting expected total", drifted.returncode != 0)
    mismatched = run([
        sys.executable, str(MATRIX), "--input", str(jsonl),
        "--expected-total", "2", "--output", str(tmp / "bad.json"),
    ])
    check("matrix rejects wrong expected total", mismatched.returncode != 0)
    bad_registry = tmp / "bad_registry.tsv"
    bad_registry.write_text(
        f"ALG-0001|algebra|A1.1_linear_equations|easy\n"
        f"ALG-0002|ode|A1.1_linear_equations|medium\n"
        f"ODE-0001|ode|B1.1_first_order|easy\n",
        encoding="utf-8",
    )
    bad_map = run([
        sys.executable, str(MATRIX), "--input", str(jsonl),
        "--expected-registry", str(bad_registry), "--output", str(tmp / "badmap.json"),
    ])
    check("matrix rejects per-ID registry mismatch", bad_map.returncode != 0)

    matrix.write_text(matrix.read_text().replace("A1.1_linear_equations", "A1.1_tampered"),
                      encoding="utf-8")
    drift = run([
        sys.executable, str(MATRIX), "--input", str(jsonl),
        "--expected-registry", str(registry), "--output", str(matrix), "--check",
    ])
    check("matrix --check detects drift", drift.returncode != 0)


def test_sarif(tmp: Path) -> None:
    clean = {
        "version": "2.1.0",
        "runs": [{"tool": {"driver": {"rules": []}}, "results": []}],
    }
    clean_path = tmp / "clean.sarif"
    clean_path.write_text(json.dumps(clean), encoding="utf-8")
    passed = run([sys.executable, str(SARIF), str(clean_path)])
    check("SARIF clean file passes", passed.returncode == 0, passed.stderr)

    warning = {
        "version": "2.1.0",
        "runs": [{
            "tool": {"driver": {"rules": [
                {"id": "rule.warn", "defaultConfiguration": {"level": "warning"}}
            ]}},
            "results": [{"ruleId": "rule.warn", "message": {"text": "warn"}}],
        }],
    }
    warn_path = tmp / "warn.sarif"
    warn_path.write_text(json.dumps(warning), encoding="utf-8")
    warn_result = run([sys.executable, str(SARIF), str(warn_path)])
    check("SARIF warning-only file passes", warn_result.returncode == 0, warn_result.stderr)

    error = {
        "version": "2.1.0",
        "runs": [{
            "tool": {"driver": {"rules": [
                {"id": "rule.error", "defaultConfiguration": {"level": "error"}}
            ]}},
            "results": [{
                "ruleId": "rule.error",
                "message": {"text": "boom"},
                "locations": [{"physicalLocation": {
                    "artifactLocation": {"uri": "src/a.cpp"},
                    "region": {"startLine": 7},
                }}],
            }],
        }],
    }
    err_path = tmp / "error.sarif"
    err_path.write_text(json.dumps(error), encoding="utf-8")
    err_result = run([sys.executable, str(SARIF), str(err_path)])
    check("SARIF error-level finding fails", err_result.returncode == 1)

    malformed_path = tmp / "malformed.sarif"
    malformed_path.write_text(json.dumps({"version": "2.1.0"}), encoding="utf-8")
    malformed = run([sys.executable, str(SARIF), str(malformed_path)])
    check("SARIF missing runs fails", malformed.returncode == 1)


def test_verify_helpers() -> None:
    spec = importlib.util.spec_from_file_location("mb_verify_reports", VERIFY)
    if spec is None or spec.loader is None:
        check("load verify_reports helpers", False, "import spec unavailable")
        return
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)

    errors: list[str] = []
    module.check_summary_metadata(
        {"profile": "fast", "cost_class": "micro, heavy",
         "oracle_mode": "record", "oracle_cache": "cache.jsonl"},
        "summary", errors,
    )
    check("report metadata accepts valid values", not errors, str(errors))

    errors = []
    module.check_summary_metadata(
        {"profile": "bogus", "cost_class": "micro,nope",
         "oracle_mode": "bogus", "oracle_cache": 7},
        "summary", errors,
    )
    check("report metadata rejects invalid values", len(errors) == 4, str(errors))

    errors = []
    module.check_domains(
        {"algebra": 2, "ode": 1}, {"algebra": 2, "ode": 1}, "results", errors
    )
    check("report domains accept exact expected map", not errors, str(errors))

    errors = []
    module.check_domains(
        {"algebra": 1, "ode": 1, "extra": 1},
        {"algebra": 2, "ode": 1}, "results", errors,
    )
    check("report domains reject mismatch and unexpected", len(errors) == 2, str(errors))


def main() -> int:
    with tempfile.TemporaryDirectory(prefix="mb-phase3-tests-") as raw:
        tmp = Path(raw)
        test_matrix(tmp)
        test_sarif(tmp)
        test_verify_helpers()
    print(f"Phase 3 script checks: {checks - failures}/{checks} passed")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
