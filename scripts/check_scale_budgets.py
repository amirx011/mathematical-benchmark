#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Phase 3 scale gate: corpus-wide selection, runtime, memory, and output budgets.

Runs against the offline mock engine in an isolated temporary directory so no
repository reports or datasets are touched. The gate checks:

  * ``--list`` startup time and the complete profile/cost-class partition of
    the registered corpus;
  * a full 33,500-test verification run at ``--jobs 2`` within wall-time,
    peak-RSS, and generated-report size budgets;
  * strict report validation against the registry golden snapshot.
"""
import argparse
import json
import os
import re
import shlex
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_BINARY = ROOT / "build" / "mathematical_benchmark"
MOCK_ENGINE = ROOT / "tests" / "fixtures" / "mock_engine.py"
FULL_MANIFEST = ROOT / "adapters" / "sympy" / "manifest.json"
GOLDEN = ROOT / "tests" / "golden" / "registry.tsv"
VERIFY_REPORTS = ROOT / "reports" / "verify_reports.py"
COST_CLASSES = ("micro", "standard", "heavy", "stress")
DOMAIN_LINE_RE = re.compile(r"^([a-z_]+):\s*(\d+)$")
TOTAL_LINE_RE = re.compile(r"^total:\s*(\d+)\s+registered tests$")
LOCAL_FAILURE_STATUSES = ("FAIL", "ERROR", "TIMEOUT", "INVALID_TEST", "Crash", "OOM")


class ScaleError(RuntimeError):
    pass


def env_float(name: str, default: float) -> float:
    raw = os.environ.get(name)
    if not raw:
        return default
    try:
        value = float(raw)
    except ValueError as exc:
        raise ScaleError(f"invalid {name} value: {raw!r}") from exc
    if value <= 0:
        raise ScaleError(f"{name} must be positive: {raw!r}")
    return value


def load_golden(path: Path) -> tuple[int, dict[str, int]]:
    if not path.is_file():
        raise ScaleError(f"registry golden not found: {path}")
    counts: dict[str, int] = {}
    total = 0
    for line_no, raw in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split("|")
        if len(parts) != 4:
            raise ScaleError(f"malformed registry golden row {path}:{line_no}")
        domain = parts[1]
        if not domain:
            raise ScaleError(f"empty domain in registry golden row {path}:{line_no}")
        counts[domain] = counts.get(domain, 0) + 1
        total += 1
    if total == 0:
        raise ScaleError(f"registry golden is empty: {path}")
    return total, counts


def run_command(cmd: list[str], cwd: Path, timeout: float) -> tuple[subprocess.CompletedProcess, float]:
    started = time.monotonic()
    try:
        completed = subprocess.run(
            cmd, cwd=cwd, capture_output=True, text=True, timeout=timeout, check=False
        )
    except subprocess.TimeoutExpired as exc:
        raise ScaleError(f"command timed out after {timeout:.1f}s: {cmd[0]}") from exc
    elapsed = time.monotonic() - started
    return completed, elapsed


def parse_list_output(stdout: str) -> tuple[dict[str, int], int]:
    counts: dict[str, int] = {}
    declared_total = None
    for raw in stdout.splitlines():
        line = raw.strip()
        if not line:
            continue
        total_match = TOTAL_LINE_RE.match(line)
        if total_match:
            declared_total = int(total_match.group(1))
            continue
        domain_match = DOMAIN_LINE_RE.match(line)
        if not domain_match:
            raise ScaleError(f"unexpected --list line: {raw!r}")
        counts[domain_match.group(1)] = int(domain_match.group(2))
    if declared_total is None:
        raise ScaleError("--list output missing total line")
    return counts, declared_total


def list_selection(binary: Path, extra: list[str],
                   max_seconds: float) -> tuple[dict[str, int], int, float]:
    completed, elapsed = run_command(
        [str(binary), "--list", *extra], ROOT, timeout=max_seconds + 30.0
    )
    if completed.returncode != 0:
        raise ScaleError(
            f"--list {' '.join(extra)} failed ({completed.returncode}): "
            f"{completed.stderr.strip() or completed.stdout.strip()}"
        )
    if elapsed > max_seconds:
        raise ScaleError(
            f"--list {' '.join(extra)} took {elapsed:.3f}s > budget {max_seconds:.3f}s"
        )
    counts, declared_total = parse_list_output(completed.stdout)
    return counts, declared_total, elapsed


def merge_counts(parts: list[dict[str, int]]) -> dict[str, int]:
    merged: dict[str, int] = {}
    for part in parts:
        for domain, value in part.items():
            merged[domain] = merged.get(domain, 0) + value
    return {key: value for key, value in merged.items() if value}


def check_profile_partition(binary: Path, max_list_seconds: float,
                            expected_total: int, expected_domains: dict[str, int]) -> float:
    max_elapsed = 0.0
    base, declared, elapsed = list_selection(binary, [], max_list_seconds)
    max_elapsed = max(max_elapsed, elapsed)
    if declared != expected_total:
        raise ScaleError(f"--list declared total {declared} != golden total {expected_total}")
    if base != expected_domains:
        raise ScaleError(
            f"--list domain counts do not match registry golden: "
            f"{sorted(base.items())} != {sorted(expected_domains.items())}"
        )

    class_counts = {}
    for cost_class in COST_CLASSES:
        counts, declared, elapsed = list_selection(
            binary, ["--cost-class", cost_class], max_list_seconds
        )
        max_elapsed = max(max_elapsed, elapsed)
        if declared != expected_total:
            raise ScaleError(
                f"--cost-class {cost_class} declared total {declared} != {expected_total}"
            )
        class_counts[cost_class] = counts

    combined = merge_counts([class_counts[name] for name in COST_CLASSES])
    if combined != base:
        raise ScaleError("cost classes do not partition the full corpus per domain")
    if sum(sum(c.values()) for c in class_counts.values()) != expected_total:
        raise ScaleError("cost-class totals do not sum to the full corpus")

    fast = merge_counts([class_counts["micro"], class_counts["standard"]])
    heavy = merge_counts([class_counts["heavy"], class_counts["stress"]])
    expectations = {
        "full": base,
        "all": base,
        "default": base,
        "fast": fast,
        "ci": fast,
        "light": fast,
        "standard": fast,
        "heavy": heavy,
        "stress": class_counts["stress"],
        "micro": class_counts["micro"],
    }
    for profile, expected in expectations.items():
        counts, declared, elapsed = list_selection(
            binary, ["--profile", profile], max_list_seconds
        )
        max_elapsed = max(max_elapsed, elapsed)
        if declared != expected_total:
            raise ScaleError(
                f"--profile {profile} declared total {declared} != {expected_total}"
            )
        if counts != expected:
            raise ScaleError(
                f"--profile {profile} selection {sorted(counts.items())} != "
                f"expected {sorted(expected.items())}"
            )

    cost_expectations = {
        "micro,standard": fast,
        "heavy,stress": heavy,
        "micro,standard,heavy,stress": base,
    }
    for classes, expected in cost_expectations.items():
        counts, declared, elapsed = list_selection(
            binary, ["--cost-class", classes], max_list_seconds
        )
        max_elapsed = max(max_elapsed, elapsed)
        if declared != expected_total:
            raise ScaleError(
                f"--cost-class {classes} declared total {declared} != {expected_total}"
            )
        if counts != expected:
            raise ScaleError(
                f"--cost-class {classes} selection {sorted(counts.items())} != "
                f"expected {sorted(expected.items())}"
            )
    return max_elapsed


def write_all_not_exposed_manifest(path: Path) -> None:
    data = json.loads(FULL_MANIFEST.read_text(encoding="utf-8"))
    rules = data.get("rules")
    if not isinstance(rules, list) or not rules:
        raise ScaleError(f"manifest has no rules: {FULL_MANIFEST}")
    for rule in rules:
        rule["state"] = "NOT_EXPOSED"
        rule["reason"] = "scale budget fixture marks every capability not exposed"
    path.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


def directory_size_bytes(path: Path) -> int:
    return sum(p.stat().st_size for p in path.rglob("*") if p.is_file())


def check_full_run(binary: Path, tmp: Path, manifest: Path, jobs: int,
                   max_run_seconds: float, max_rss_mb: float,
                   max_output_mb: float, expected_total: int) -> tuple[float, float, float]:
    report_dir = tmp / "reports"
    dataset_dir = report_dir / "datasets"
    mock_cmd = f"{shlex.quote(sys.executable)} {shlex.quote(str(MOCK_ENGINE))}"
    cmd = [
        str(binary),
        "--engine", "mock",
        "--cmd", mock_cmd,
        "--manifest", str(manifest),
        "--jobs", str(jobs),
        "--emit-datasets",
        "--dataset-dir", str(dataset_dir),
        "--report-dir", str(report_dir),
        "--quiet",
    ]
    completed, elapsed = run_command(cmd, ROOT, timeout=max_run_seconds + 60.0)
    if completed.returncode not in (0, 1):
        raise ScaleError(
            f"full corpus run failed ({completed.returncode}): "
            f"{completed.stderr.strip() or completed.stdout.strip()}"
        )
    if elapsed > max_run_seconds:
        raise ScaleError(
            f"full corpus run took {elapsed:.2f}s > budget {max_run_seconds:.2f}s"
        )

    summary_path = report_dir / "reports" / "summary.mock.json"
    if not summary_path.is_file():
        raise ScaleError(f"missing full-run summary: {summary_path}")
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    if summary.get("total") != expected_total:
        raise ScaleError(
            f"full-run summary total {summary.get('total')} != {expected_total}"
        )
    status_counts = summary.get("summary", {})
    if status_counts.get("not supported") != expected_total:
        raise ScaleError(
            "full-run mock engine expected every test 'not supported', got "
            f"{status_counts}"
        )
    for status in LOCAL_FAILURE_STATUSES:
        if status_counts.get(status, 0):
            raise ScaleError(f"full-run produced local failure status {status}")
    peak_rss_kb = float(summary.get("peak_rss_kb", 0.0) or 0.0)
    peak_rss_mb = peak_rss_kb / 1024.0
    if peak_rss_kb <= 0.0:
        raise ScaleError("full-run summary missing positive peak_rss_kb")
    if peak_rss_mb > max_rss_mb:
        raise ScaleError(
            f"full-run peak RSS {peak_rss_mb:.1f} MB > budget {max_rss_mb:.1f} MB"
        )
    output_mb = directory_size_bytes(report_dir) / (1024.0 * 1024.0)
    if output_mb > max_output_mb:
        raise ScaleError(
            f"full-run report output {output_mb:.1f} MB > budget {max_output_mb:.1f} MB"
        )

    expected_summary_meta = {
        "profile": "full",
        "oracle_mode": "live",
    }
    for key, expected in expected_summary_meta.items():
        if summary.get(key) != expected:
            raise ScaleError(
                f"full-run summary {key}={summary.get(key)!r} != {expected!r}"
            )
    if directory_size_bytes(dataset_dir) <= 0:
        raise ScaleError(f"full-run produced no dataset output under {dataset_dir}")

    verify_cmd = [
        sys.executable,
        str(VERIFY_REPORTS),
        "--engine", "mock",
        "--root", str(report_dir),
        "--binary", str(binary),
        "--expected-registry", str(GOLDEN),
        "--forbid-local-failures",
        "--strict-run-id",
    ]
    verified, _ = run_command(verify_cmd, ROOT, timeout=max(120.0, max_run_seconds))
    if verified.returncode != 0:
        raise ScaleError(
            "full-run strict report verification failed: "
            f"{verified.stderr.strip() or verified.stdout.strip()}"
        )
    return elapsed, peak_rss_mb, output_mb


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", default=str(DEFAULT_BINARY))
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--max-list-seconds", type=float,
                        default=env_float("MB_SCALE_MAX_LIST_SECONDS", 10.0))
    parser.add_argument("--max-run-seconds", type=float,
                        default=env_float("MB_SCALE_MAX_RUN_SECONDS", 120.0))
    parser.add_argument("--max-rss-mb", type=float,
                        default=env_float("MB_SCALE_MAX_RSS_MB", 512.0))
    parser.add_argument("--max-output-mb", type=float,
                        default=env_float("MB_SCALE_MAX_OUTPUT_MB", 512.0))
    args = parser.parse_args()
    binary = Path(args.binary).resolve()
    if not binary.is_file() or not os.access(binary, os.X_OK):
        print(f"error: binary not found or not executable: {binary}", file=sys.stderr)
        return 2
    if args.jobs < 1:
        print("error: --jobs must be >= 1", file=sys.stderr)
        return 2

    try:
        expected_total, expected_domains = load_golden(GOLDEN)
        max_list_elapsed = check_profile_partition(
            binary, args.max_list_seconds, expected_total, expected_domains
        )
        with tempfile.TemporaryDirectory(prefix="mb-scale-gate-") as tmp_raw:
            tmp = Path(tmp_raw).resolve()
            try:
                tmp.relative_to(ROOT.resolve())
            except ValueError:
                pass
            else:
                raise ScaleError("scale gate temp directory unexpectedly lies inside repository")
            manifest = tmp / "all_not_exposed_manifest.json"
            write_all_not_exposed_manifest(manifest)
            run_elapsed, peak_rss_mb, output_mb = check_full_run(
                binary, tmp, manifest, args.jobs, args.max_run_seconds,
                args.max_rss_mb, args.max_output_mb, expected_total,
            )
    except (OSError, ValueError, json.JSONDecodeError, ScaleError) as exc:
        print(f"scale budget check FAILED: {exc}", file=sys.stderr)
        return 1

    print(
        f"scale budget check OK: {expected_total} tests across "
        f"{len(expected_domains)} domains; --list/profile partition max "
        f"{max_list_elapsed:.2f}s <= {args.max_list_seconds:.1f}s; full run "
        f"{run_elapsed:.2f}s <= {args.max_run_seconds:.1f}s, peak RSS "
        f"{peak_rss_mb:.1f} MB <= {args.max_rss_mb:.1f} MB, report output "
        f"{output_mb:.1f} MB <= {args.max_output_mb:.1f} MB; strict report "
        "verification passed"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
