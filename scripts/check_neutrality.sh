#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Verify the engine-neutrality and canonical-suite naming invariants.
set -euo pipefail
cd "$(dirname "$0")/.."

failures=0

check_no_match() {
  local label="$1"
  shift
  local output
  local rc=0
  if output=$(grep --exclude-dir=__pycache__ "$@" 2>&1); then
    rc=0
  else
    rc=$?
  fi
  if [ "$rc" -eq 0 ]; then
    echo "error: neutrality check failed ($label):" >&2
    printf '%s\n' "$output" >&2
    failures=$((failures + 1))
  elif [ "$rc" -ne 1 ]; then
    echo "error: neutrality grep failed to run ($label, rc=$rc):" >&2
    printf '%s\n' "$output" >&2
    failures=$((failures + 1))
  else
    echo "neutrality check OK: $label (zero matches)"
  fi
}

CORE_TERM="$(printf 'infi%s' 'nit')"
SUITE_PATTERN="${CORE_TERM}_core|linalg_|geom_|calc:"
LEGACY_PATTERN="legacy_native|req_calc|req_topic|req_ode|canonical_topic_operation|core_backend|core_route|wrong core answer"

check_no_match "no engine naming in core paths" -rni "$CORE_TERM" \
  src/ include/ spec/ suites/ reports/verify_reports.py \
  reports/compare_report.py reports/results.schema.json \
  CMakeLists.txt Makefile scripts/ .github/ README.md

check_no_match "no engine route names in suites" -rnE "$SUITE_PATTERN" suites/

check_no_match "no legacy report names in core/report code" -rnE \
  "$LEGACY_PATTERN" src/ include/ reports/

if [ "$failures" -ne 0 ]; then
  echo "neutrality check FAILED: $failures issue(s)" >&2
  exit 1
fi
echo "neutrality check passed"
