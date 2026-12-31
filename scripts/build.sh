#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Build, run mandatory gates and ctest, optionally regenerate reports/datasets
# and verify them.
#
# Usage:
#   scripts/build.sh              configure/build, ctest, gates, verify selected engine
#   scripts/build.sh --clean      remove build and generated reports first
#   scripts/build.sh --build-only configure/build, ctest, and gates only
# Environment:
#   MB_ENGINE=sympy               selected engine id (default sympy)
#   MB_ENGINE_CMD=...             override subprocess engine command
#   MB_ENGINE_LIB=...             load a native plugin instead of --cmd
#   MB_MANIFEST=...               override capability manifest path
#   CMAKE_BUILD_TYPE=Release      CMake build type
#   CMAKE_FLAGS=...               extra CMake configure flags
#   JOBS=2                        build parallelism
set -euo pipefail

cd "$(dirname "$0")/.."

CLEAN=0
BUILD_ONLY=0
for arg in "$@"; do
  case "$arg" in
    --clean) CLEAN=1 ;;
    --no-clean) CLEAN=0 ;;
    --build-only) BUILD_ONLY=1 ;;
    -h|--help)
      sed -n '2,16p' "$0" | sed 's/^# \{0,1\}//'
      exit 0
      ;;
    *)
      echo "Unknown option: $arg" >&2
      exit 2
      ;;
  esac
done

BUILD_DIR="${BUILD_DIR:-build}"
JOBS="${JOBS:-2}"
ENGINE="${MB_ENGINE:-sympy}"
CMAKE_BUILD_TYPE="${CMAKE_BUILD_TYPE:-Release}"

if [ "$CLEAN" -eq 1 ]; then
  rm -rf "$BUILD_DIR"
  rm -f reports/results.json reports/results.csv reports/VERIFICATION_REPORT.md
fi

bash scripts/verify_gates.sh --static-only

# shellcheck disable=SC2086
cmake -S . -B "$BUILD_DIR" \
  -DCMAKE_BUILD_TYPE="$CMAKE_BUILD_TYPE" \
  ${CMAKE_FLAGS:-}
cmake --build "$BUILD_DIR" -j"$JOBS"
ctest --test-dir "$BUILD_DIR" --output-on-failure
bash scripts/verify_gates.sh --skip-static "$BUILD_DIR/mathematical_benchmark"

if [ "$BUILD_ONLY" -eq 1 ]; then
  echo "Build, core tests, and mandatory gates complete."
  exit 0
fi

BENCH_ARGS=(--mode verify --engine "$ENGINE" --emit-datasets --report-dir .)
if [ -n "${MB_MANIFEST:-}" ]; then
  BENCH_ARGS+=(--manifest "$MB_MANIFEST")
fi
if [ -n "${MB_ENGINE_LIB:-}" ]; then
  BENCH_ARGS+=(--engine-lib "$MB_ENGINE_LIB")
else
  BENCH_ARGS+=(--cmd "${MB_ENGINE_CMD:-python3 adapters/$ENGINE/adapter.py}")
fi

# The full suite exits 1 when any test is classified as wrong engine answer;
# treat only >=2 as a harness failure.
set +e
"./$BUILD_DIR/mathematical_benchmark" "${BENCH_ARGS[@]}"
rc=$?
set -e
if [ "$rc" -ge 2 ]; then
  echo "mathematical_benchmark failed with exit code $rc" >&2
  exit "$rc"
fi

python3 reports/verify_reports.py --engine "$ENGINE" --root . \
  --binary "$BUILD_DIR/mathematical_benchmark" \
  --expected-registry tests/golden/registry.tsv \
  --forbid-local-failures --strict-run-id
MATRIX="reports/capability_matrix.${ENGINE}.json"
python3 scripts/build_capability_matrix.py --engine "$ENGINE" \
  --expected-registry tests/golden/registry.tsv --output "$MATRIX"
python3 scripts/build_capability_matrix.py --engine "$ENGINE" \
  --expected-registry tests/golden/registry.tsv --output "$MATRIX" --check
echo "Build, core tests, report generation, capability matrix, and verification complete."
