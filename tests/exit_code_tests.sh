#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Integration checks for the CLI exit-code contract:
#   0 = selected tests ran and only pass / not supported (no hard failures)
#   1 = selected tests include a hard failure or wrong engine answer
#   2 = selector matched zero tests (or invalid arguments)
set -u

ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
BIN="${1:-$ROOT_DIR/build/mathematical_benchmark}"
PLUGIN_LIB="${2:-}"
if [ ! -x "$BIN" ]; then
    echo "FAIL: binary not found or not executable: $BIN" >&2
    exit 1
fi

MOCK_CMD="python3 $ROOT_DIR/tests/fixtures/mock_engine.py"
MOCK_MANIFEST="$ROOT_DIR/tests/fixtures/sample_manifest.json"
TMP_DIR="$(mktemp -d "${TMPDIR:-/tmp}/mb-exit-codes.XXXXXX")"
trap 'rm -rf "$TMP_DIR"' EXIT

failures=0
checks=0

run_cli() {
    "$BIN" "$@" >/dev/null 2>&1
}

expect_exit() {
    local name="$1" want="$2"
    shift 2
    run_cli "$@"
    local got=$?
    checks=$((checks + 1))
    if [ "$got" -ne "$want" ]; then
        failures=$((failures + 1))
        echo "FAIL: $name (got exit $got, want $want)" >&2
    fi
}

# Zero matched tests -> exit 2.
expect_exit "no matching category -> exit 2" 2 \
    --engine mock --cmd "$MOCK_CMD" --manifest "$MOCK_MANIFEST" \
    --category __NO_SUCH_CATEGORY__ --no-report --quiet

# A typo must not overwrite existing reports or datasets.
mkdir -p "$TMP_DIR/reports" "$TMP_DIR/datasets"
printf 'sentinel-report\n' > "$TMP_DIR/reports/results.mock.json"
printf 'sentinel-csv\n' > "$TMP_DIR/reports/results.mock.csv"
printf 'sentinel-dataset\n' > "$TMP_DIR/datasets/algebra_tests.json"
before="$(cat "$TMP_DIR/reports/results.mock.json" "$TMP_DIR/reports/results.mock.csv" \
               "$TMP_DIR/datasets/algebra_tests.json")"
expect_exit "typo selector with reports -> exit 2" 2 \
    --engine mock --cmd "$MOCK_CMD" --manifest "$MOCK_MANIFEST" \
    --category __NO_SUCH_CATEGORY__ --report-dir "$TMP_DIR" --emit-datasets
after="$(cat "$TMP_DIR/reports/results.mock.json" "$TMP_DIR/reports/results.mock.csv" \
              "$TMP_DIR/datasets/algebra_tests.json")"
checks=$((checks + 1))
if [ "$before" != "$after" ]; then
    failures=$((failures + 1))
    echo "FAIL: typo selector modified existing reports/datasets" >&2
fi

# Invalid numeric tolerance must exit 2 (not abort via std::stold throw).
expect_exit "invalid --abs-tol -> exit 2" 2 \
    --engine mock --cmd "$MOCK_CMD" --manifest "$MOCK_MANIFEST" \
    --category ComplexGeometry.RootsOfUnity --abs-tol not-a-number --no-report --quiet

# A selected capability whose fixture state is NOT_EXPOSED and whose mock
# engine answers NotSupported is an acceptable outcome -> exit 0.
expect_exit "only not-supported outcomes -> exit 0" 0 \
    --engine mock --cmd "$MOCK_CMD" --manifest "$MOCK_MANIFEST" \
    --category ComplexGeometry.RootsOfUnity --no-report --quiet

# The mock returns NotSupported even for a manifest-SUPPORTED capability; that
# violates the support contract and must be reported as a hard failure.
expect_exit "NotSupported on supported capability -> exit 1" 1 \
    --engine mock --cmd "$MOCK_CMD" --manifest "$MOCK_MANIFEST" \
    --test ALG-0001 --no-report --quiet

# Help exits successfully without selecting tests.
expect_exit "help -> exit 0" 0 --help

# Phase 2: --jobs produces identical result sets for 1 and 4 workers.
for jobs in 1 4; do
    expect_exit "jobs=$jobs subset" 0 \
        --engine mock --cmd "$MOCK_CMD" --manifest "$MOCK_MANIFEST" \
        --category ComplexGeometry.RootsOfUnity --jobs "$jobs" \
        --report-dir "$TMP_DIR/jobs$jobs" --no-emit-datasets --quiet
done
checks=$((checks + 1))
if ! python3 -c '
import json, sys
def load(p):
    return sorted((r["id"], r["status"], r["domain"], r["category"])
                  for r in (json.loads(l) for l in open(p)))
a = load(sys.argv[1]); b = load(sys.argv[2])
sys.exit(0 if len(a) == 5 and a == b else 1)
' "$TMP_DIR/jobs1/reports/results.mock.jsonl" "$TMP_DIR/jobs4/reports/results.mock.jsonl"; then
    failures=$((failures + 1))
    echo "FAIL: --jobs 1 and --jobs 4 result sets differ" >&2
fi

# Phase 2: shards are deterministic and disjoint and cover the selection.
for shard in 1 2; do
    expect_exit "shard $shard/2" 0 \
        --engine mock --cmd "$MOCK_CMD" --manifest "$MOCK_MANIFEST" \
        --category ComplexGeometry.RootsOfUnity --shard "$shard/2" \
        --report-dir "$TMP_DIR/shard$shard" --no-emit-datasets --quiet
done
checks=$((checks + 1))
if ! python3 -c '
import json, sys
def ids(p):
    return [json.loads(l)["id"] for l in open(p)]
a = ids(sys.argv[1]); b = ids(sys.argv[2])
sys.exit(0 if sorted((len(a), len(b))) == [2, 3] and not set(a) & set(b)
         and len(set(a+b)) == 5 else 1)
' "$TMP_DIR/shard1/reports/results.mock.jsonl" "$TMP_DIR/shard2/reports/results.mock.jsonl"; then
    failures=$((failures + 1))
    echo "FAIL: shards do not partition the selected tests" >&2
fi

# Phase 2: --resume skips completed IDs without duplicating JSONL records.
expect_exit "resume baseline run" 0 \
    --engine mock --cmd "$MOCK_CMD" --manifest "$MOCK_MANIFEST" \
    --category ComplexGeometry.RootsOfUnity --report-dir "$TMP_DIR/resume" \
    --no-emit-datasets --quiet
resume_out="$("$BIN" --engine mock --cmd "$MOCK_CMD" --manifest "$MOCK_MANIFEST" \
    --category ComplexGeometry.RootsOfUnity --report-dir "$TMP_DIR/resume" \
    --no-emit-datasets --resume --quiet 2>&1)"
resume_rc=$?
checks=$((checks + 1))
if [ "$resume_rc" -ne 0 ] || ! printf '%s\n' "$resume_out" | grep -q "resumed skipped: 5"; then
    failures=$((failures + 1))
    echo "FAIL: --resume did not skip completed IDs (rc=$resume_rc)" >&2
fi
checks=$((checks + 1))
if ! python3 -c '
import json, sys
rows = [json.loads(l) for l in open(sys.argv[1])]
ids = [r["id"] for r in rows]
sys.exit(0 if len(ids) == 5 and len(set(ids)) == 5 else 1)
' "$TMP_DIR/resume/reports/results.mock.jsonl"; then
    failures=$((failures + 1))
    echo "FAIL: --resume produced duplicate or missing JSONL records" >&2
fi

# Phase 2: native --engine-lib plugin and crash/timeout/OOM worker isolation.
if [ -n "$PLUGIN_LIB" ] && [ -e "$PLUGIN_LIB" ]; then
    expect_exit "native plugin verify" 1 \
        --engine-lib "$PLUGIN_LIB" --category A1.1_linear_equations --jobs 2 \
        --report-dir "$TMP_DIR/plugin" --no-emit-datasets --quiet
    checks=$((checks + 1))
    if ! python3 -c '
import json, sys
rows = [json.loads(l) for l in open(sys.argv[1])]
ids = [r["id"] for r in rows]
sys.exit(0 if len(rows) == 15 and len(set(ids)) == 15
         and all(r["status"] == "wrong engine answer" for r in rows) else 1)
' "$TMP_DIR/plugin/reports/results.plugin-mock.jsonl"; then
        failures=$((failures + 1))
        echo "FAIL: native plugin report did not record expected results" >&2
    fi

    MB_PLUGIN_CRASH_TEST=ALG-0002 MB_PLUGIN_HANG_TEST=ALG-0003 \
        MB_PLUGIN_OOM_TEST=ALG-0004 "$BIN" --engine-lib "$PLUGIN_LIB" \
        --category A1.1_linear_equations --jobs 2 --timeout-ms 250 \
        --mem-limit-mb 1024 --report-dir "$TMP_DIR/isolated" \
        --no-emit-datasets --quiet >/dev/null 2>&1
    isolated_rc=$?
    checks=$((checks + 1))
    if [ "$isolated_rc" -ne 1 ]; then
        failures=$((failures + 1))
        echo "FAIL: worker isolation run exit $isolated_rc, want 1" >&2
    fi
    checks=$((checks + 1))
    if ! python3 -c '
import json, sys
from collections import Counter
rows = [json.loads(l) for l in open(sys.argv[1])]
ids = [r["id"] for r in rows]
c = Counter(r["status"] for r in rows)
by_id = {r["id"]: r["status"] for r in rows}
sys.exit(0 if len(rows) == 15 and len(set(ids)) == 15
         and by_id.get("ALG-0002") == "Crash"
         and by_id.get("ALG-0003") == "TIMEOUT"
         and by_id.get("ALG-0004") == "OOM"
         and c["wrong engine answer"] == 12 else 1)
' "$TMP_DIR/isolated/reports/results.plugin-mock.jsonl"; then
        failures=$((failures + 1))
        echo "FAIL: worker crash/timeout/OOM isolation produced unexpected results" >&2
    fi
fi

echo "Exit-code checks: $((checks - failures))/$checks passed"
[ "$failures" -eq 0 ]
