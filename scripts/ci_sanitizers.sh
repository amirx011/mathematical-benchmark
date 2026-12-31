#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Build with AddressSanitizer + UndefinedBehaviorSanitizer and run the selected
# engine verification suite with leak/UB detection enabled.
set -euo pipefail
cd "$(dirname "$0")/.."

LOCK_FILE="${SANITIZE_LOCK_FILE:-build/.sanitize.lock}"
mkdir -p "$(dirname "$LOCK_FILE")"
exec 9>"$LOCK_FILE" || {
  echo "error: cannot open sanitizer lock: $LOCK_FILE" >&2
  exit 2
}
if ! flock -n 9; then
  echo "error: another sanitizer run is already active (lock: $LOCK_FILE)" >&2
  exit 2
fi

JOBS="${JOBS:-2}"
ENGINE="${MB_ENGINE:-sympy}"
# Bound the sanitizer verification runtime in CI. Use --profile fast for the
# default gate (24,251 tests) or MB_SANITIZE_PROFILE=full for all 33,500.
SANITIZE_PROFILE="${MB_SANITIZE_PROFILE:-fast}"
SANITIZE_TIMEOUT_MS="${MB_SANITIZE_TIMEOUT_MS:-120000}"
CXX_COMPILER="${CXX_COMPILER:-}"
if [ -z "$CXX_COMPILER" ]; then
  if command -v clang++ >/dev/null 2>&1; then
    CXX_COMPILER=clang++
  else
    CXX_COMPILER=c++
  fi
fi
# Always start from a clean sanitizer tree so a prior configure with another
# compiler (or stale instrumentation flags) cannot leak into this build.
rm -rf build/sanitize
cmake -S . -B build/sanitize \
  -DCMAKE_BUILD_TYPE=Debug \
  -DCMAKE_CXX_COMPILER="$CXX_COMPILER" \
  -DENABLE_SANITIZERS=ON \
  -DCMAKE_EXPORT_COMPILE_COMMANDS=ON
cmake --build build/sanitize -j"$JOBS"

export ASAN_OPTIONS="detect_leaks=1:halt_on_error=1:exitcode=86"
export UBSAN_OPTIONS="print_stacktrace=1:halt_on_error=1:exitcode=87"

# Run the sanitizer-instrumented unit and pipeline suites first.  The
# exit_code_tests suite is excluded because its RLIMIT_AS OOM fixture is
# incompatible with ASan's large virtual-address reservation.
ctest --test-dir build/sanitize --output-on-failure \
  -R '^(unit_tests|pipeline_tests)$'

# Keep sanitizer artifacts isolated from the Release reports and datasets.
rm -rf build/sanitize-out
mkdir -p build/sanitize-out/reports
cp reports/results.schema.json build/sanitize-out/reports/results.schema.json

SAN_ARGS=(--mode verify --engine "$ENGINE" --no-emit-datasets
          --profile "$SANITIZE_PROFILE"
          --report-dir build/sanitize-out
          --timeout-ms "$SANITIZE_TIMEOUT_MS" --quiet)
if [ -n "${MB_MANIFEST:-}" ]; then
  SAN_ARGS+=(--manifest "$MB_MANIFEST")
fi
if [ -n "${MB_ENGINE_LIB:-}" ]; then
  SAN_ARGS+=(--engine-lib "$MB_ENGINE_LIB")
else
  SAN_ARGS+=(--cmd "${MB_ENGINE_CMD:-python3 adapters/$ENGINE/adapter.py}")
fi

set +e
./build/sanitize/mathematical_benchmark "${SAN_ARGS[@]}"
rc=$?
set -e
if [ "$rc" -eq 86 ]; then
  echo "Sanitizer verification failed: AddressSanitizer/LeakSanitizer report (exit code 86)" >&2
  exit "$rc"
fi
if [ "$rc" -eq 87 ]; then
  echo "Sanitizer verification failed: UndefinedBehaviorSanitizer report (exit code 87)" >&2
  exit "$rc"
fi
# Exit 1 is the expected known-wrong-answer status for supported engines.
# Local hard failures and CLI errors are >= 2.
if [ "$rc" -ge 2 ]; then
  echo "Sanitizer verification failed with exit code $rc" >&2
  exit "$rc"
fi

VERIFY_ARGS=(--engine "$ENGINE" --root build/sanitize-out
             --forbid-local-failures)
if [ "$SANITIZE_PROFILE" != "full" ]; then
  VERIFY_ARGS+=(--allow-subset)
fi
python3 reports/verify_reports.py "${VERIFY_ARGS[@]}"
