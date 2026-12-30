#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
set -euo pipefail

cd "$(dirname "$0")/../.."
make -j"$(nproc)"

# Smoke test: one representative test per domain.
./build/mathematical_benchmark --test ALG-0001 --no-report
./build/mathematical_benchmark --test ODE-0001 --no-report
./build/mathematical_benchmark --test GEO-0001 --no-report
./build/mathematical_benchmark --test LA-0001 --no-report

# Full suite with reports and datasets.
./build/mathematical_benchmark --emit-datasets --report-dir .
