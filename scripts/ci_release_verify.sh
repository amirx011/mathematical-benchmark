#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Run static gates, configure/build the release binary, run ctest and binary
# gates, then optionally verify any requested external engines and generate
# comparison reports.
set -euo pipefail
cd "$(dirname "$0")/.."

BUILD_DIR="${BUILD_DIR:-build}"
JOBS="${JOBS:-2}"
CMAKE_BUILD_TYPE="${CMAKE_BUILD_TYPE:-Release}"

bash scripts/verify_gates.sh --static-only

# shellcheck disable=SC2086
cmake -S . -B "$BUILD_DIR" \
  -DCMAKE_BUILD_TYPE="$CMAKE_BUILD_TYPE" \
  ${CMAKE_FLAGS:-}
cmake --build "$BUILD_DIR" -j"$JOBS"
ctest --test-dir "$BUILD_DIR" --output-on-failure
bash scripts/verify_gates.sh --skip-static "$BUILD_DIR/mathematical_benchmark"

mkdir -p reports datasets

ENGINES=()
if [ -n "${MB_ENGINES:-}" ]; then
  # Allow comma- or whitespace-separated engine ids.
  for item in $(printf '%s' "$MB_ENGINES" | tr ',' ' '); do
    [ -n "$item" ] && ENGINES+=("$item")
  done
elif [ -n "${MB_ENGINE:-}" ]; then
  ENGINES+=("$MB_ENGINE")
elif python3 -c 'import sympy, numpy, scipy' >/dev/null 2>&1; then
  ENGINES+=(sympy)
else
  echo "No external verification engine selected (set MB_ENGINES or install SymPy); core ctest passed." >&2
fi

run_verify() {
  local engine="$1"
  local args=(--mode verify --engine "$engine" --emit-datasets --report-dir . --quiet)
  if [ -n "${MB_MANIFEST:-}" ]; then
    args+=(--manifest "$MB_MANIFEST")
  fi
  if [ -n "${MB_ENGINE_LIB:-}" ]; then
    args+=(--engine-lib "$MB_ENGINE_LIB")
  elif [ "$engine" = "sympy" ] && [ -z "${MB_ENGINE_CMD:-}" ]; then
    args+=(--cmd "python3 adapters/sympy/adapter.py")
  elif [ -n "${MB_ENGINE_CMD:-}" ]; then
    args+=(--cmd "$MB_ENGINE_CMD")
  elif [ -f "adapters/$engine/adapter.py" ]; then
    args+=(--cmd "python3 adapters/$engine/adapter.py")
  else
    echo "No command configured for engine '$engine' (set MB_ENGINE_CMD or MB_ENGINE_LIB)" >&2
    return 2
  fi
  set +e
  "./$BUILD_DIR/mathematical_benchmark" "${args[@]}"
  local rc=$?
  set -e
  if [ "$rc" -ge 2 ]; then
    echo "$engine verification failed with exit code $rc" >&2
    exit "$rc"
  fi
  python3 reports/verify_reports.py --engine "$engine" --root . \
    --binary "$BUILD_DIR/mathematical_benchmark" \
    --expected-registry tests/golden/registry.tsv \
    --forbid-local-failures --strict-run-id
  local matrix="reports/capability_matrix.${engine}.json"
  python3 scripts/build_capability_matrix.py --engine "$engine" \
    --expected-registry tests/golden/registry.tsv --output "$matrix"
  python3 scripts/build_capability_matrix.py --engine "$engine" \
    --expected-registry tests/golden/registry.tsv --output "$matrix" --check
}

for engine in "${ENGINES[@]}"; do
  run_verify "$engine"
done

if [ "${#ENGINES[@]}" -gt 1 ]; then
  INPUTS=()
  for engine in "${ENGINES[@]}"; do
    INPUTS+=("reports/results.${engine}.json")
  done
  python3 reports/compare_report.py --inputs "${INPUTS[@]}" --baseline "${ENGINES[0]}"
fi
