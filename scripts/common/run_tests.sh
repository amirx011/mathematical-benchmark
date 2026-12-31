#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
set -euo pipefail

cd "$(dirname "$0")/../.."
bash scripts/verify_gates.sh --static-only
make -j"$(nproc)"
bash scripts/verify_gates.sh --skip-static ./build/mathematical_benchmark

# Smoke test: one representative test per domain.
./build/mathematical_benchmark --test ALG-0001 --no-report
./build/mathematical_benchmark --test ODE-0001 --no-report
./build/mathematical_benchmark --test GEO-0001 --no-report
./build/mathematical_benchmark --test LA-0001 --no-report

# Full suite with reports and datasets, then strict Phase 3 verification.
./build/mathematical_benchmark --engine sympy --emit-datasets --report-dir .
python3 reports/verify_reports.py --engine sympy --root . \
  --binary build/mathematical_benchmark \
  --expected-registry tests/golden/registry.tsv \
  --forbid-local-failures --strict-run-id
python3 scripts/build_capability_matrix.py --engine sympy \
  --expected-registry tests/golden/registry.tsv \
  --output reports/capability_matrix.sympy.json
python3 scripts/build_capability_matrix.py --engine sympy \
  --expected-registry tests/golden/registry.tsv \
  --output reports/capability_matrix.sympy.json --check
