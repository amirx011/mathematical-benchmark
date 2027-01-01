#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Run the mandatory Phase 2.5 and Phase 3 verification gates.
#
# Usage:
#   scripts/verify_gates.sh [--static-only] [--skip-static] [--binary <path>]
#   scripts/verify_gates.sh [--skip-static] [<binary>]
set -euo pipefail
cd "$(dirname "$0")/.."

STATIC_ONLY=0
SKIP_STATIC=0
BINARY="${BUILD_DIR:-build}/mathematical_benchmark"
while [ "$#" -gt 0 ]; do
  case "$1" in
    --static-only)
      STATIC_ONLY=1
      shift
      ;;
    --skip-static)
      SKIP_STATIC=1
      shift
      ;;
    --binary)
      if [ "$#" -lt 2 ]; then
        echo "error: --binary requires a path" >&2
        exit 2
      fi
      BINARY="$2"
      shift 2
      ;;
    -h|--help)
      sed -n '2,9p' "$0" | sed 's/^# \{0,1\}//'
      exit 0
      ;;
    --*)
      echo "error: unknown option: $1" >&2
      exit 2
      ;;
    *)
      BINARY="$1"
      shift
      ;;
  esac
done

if [ "$SKIP_STATIC" -eq 0 ]; then
  echo "== static structural and contract gates =="
  python3 scripts/check_file_sizes.py --check
  python3 scripts/gen_test_metadata.py --check
  python3 scripts/check_license_spec.py
  bash scripts/check_neutrality.sh
  python3 scripts/check_adapter_purity.py
  python3 scripts/sync_manifests.py --check
  python3 scripts/sync_spec_docs.py --check
fi

if [ "$STATIC_ONLY" -eq 1 ]; then
  echo "static structural and contract gates passed"
  exit 0
fi

if [ ! -x "$BINARY" ]; then
  echo "error: binary not found or not executable: $BINARY" >&2
  exit 2
fi

echo "== registry golden, deterministic seed, isolated report smoke, and scale budget gates =="
python3 scripts/check_registry_golden.py --binary "$BINARY"
python3 scripts/check_determinism.py --binary "$BINARY"
python3 scripts/check_isolated_report.py --binary "$BINARY"
python3 scripts/check_scale_budgets.py --binary "$BINARY"
echo "all mandatory Phase 2.5 and Phase 3 verification gates passed"
