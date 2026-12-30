#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Build and analyze CodeQL databases for C++ and Python, then fail on any
# error-level SARIF finding.
set -euo pipefail
cd "$(dirname "$0")/.."

JOBS="${JOBS:-2}"
CODEQL_RAM="${CODEQL_RAM:-4096}"
CODEQL="${CODEQL_BIN:-}"
if [ -z "$CODEQL" ]; then
  CODEQL="$(command -v codeql || true)"
fi
TOOLS_DIR="${CI_TOOLS_DIR:-${MB_CACHE_DIR:-$HOME/.cache/mathematical-benchmark}}"
for candidate in \
  "$TOOLS_DIR/codeql/codeql/codeql" \
  /opt/codeql/codeql \
  /opt/codeql/codeql/codeql; do
  if [ -z "$CODEQL" ] && [ -x "$candidate" ]; then CODEQL="$candidate"; fi
done
if [ -z "$CODEQL" ] || [ ! -x "$CODEQL" ]; then
  echo "codeql CLI not found; install CodeQL or set CODEQL_BIN" >&2
  exit 2
fi

mkdir -p reports build
rm -rf build/codeql build/codeql-db build/codeql-db-python

echo "== CodeQL: configure C++ build =="
cmake -S . -B build/codeql \
  -DCMAKE_BUILD_TYPE=None \
  -DENABLE_OPTIMIZATION=OFF \
  -DCMAKE_EXPORT_COMPILE_COMMANDS=ON

echo "== CodeQL: create C++ database =="
"$CODEQL" database create build/codeql-db \
  --language=cpp \
  --overwrite \
  --source-root=. \
  --ram="${CODEQL_RAM}" \
  --command="cmake --build build/codeql -j${JOBS}" \
  2>&1 | tee reports/codeql-cpp-create.log

PACK_ARGS=()
if [ -n "${CODEQL_PACKS:-}" ]; then
  PACK_ARGS=(--additional-packs="${CODEQL_PACKS}")
elif [ -d "$TOOLS_DIR/codeql/packs" ]; then
  PACK_ARGS=(--additional-packs="$TOOLS_DIR/codeql/packs")
fi

echo "== CodeQL: analyze C++ security & quality =="
"$CODEQL" database analyze "${PACK_ARGS[@]}" build/codeql-db \
  codeql/cpp-queries:codeql-suites/cpp-security-and-quality.qls \
  --format=sarif-latest \
  --output=reports/codeql-cpp.sarif \
  --threads="${JOBS}" \
  --ram="${CODEQL_RAM}" \
  2>&1 | tee reports/codeql-cpp-analyze.log

echo "== CodeQL: create Python database =="
"$CODEQL" database create build/codeql-db-python \
  --language=python \
  --overwrite \
  --source-root=. \
  --ram="${CODEQL_RAM}" \
  2>&1 | tee reports/codeql-python-create.log

echo "== CodeQL: analyze Python security & quality =="
"$CODEQL" database analyze "${PACK_ARGS[@]}" build/codeql-db-python \
  codeql/python-queries:codeql-suites/python-security-and-quality.qls \
  --format=sarif-latest \
  --output=reports/codeql-python.sarif \
  --threads="${JOBS}" \
  --ram="${CODEQL_RAM}" \
  2>&1 | tee reports/codeql-python-analyze.log

python3 scripts/check_sarif.py reports/codeql-cpp.sarif reports/codeql-python.sarif
