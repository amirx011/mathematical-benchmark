#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Stage, strictly validate, and optionally install full-corpus reports,
# datasets, and the capability matrix for one engine.
#
# The run is isolated in a temporary directory outside the repository. Reports
# are only copied into reports/ and datasets/*_tests.json after strict schema,
# registry-golden parity, dataset, freshness, and matrix checks pass.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd -P)"
cd "$ROOT"

ENGINE="${MB_ENGINE:-sympy}"
BINARY="${BUILD_DIR:-build}/mathematical_benchmark"
ENGINE_CMD="${MB_ENGINE_CMD:-}"
ENGINE_LIB="${MB_ENGINE_LIB:-}"
MANIFEST="${MB_MANIFEST:-}"
APPLY=0
KEEP_STAGE=0
STAGE_DIR=""

usage() {
  cat <<'EOF'
Usage: scripts/refresh_reports.sh [options]

Stages a full 33,500-test verification run outside the repository, validates
reports/datasets against tests/golden/registry.tsv, builds and checks the
capability matrix, and installs the artifacts only with --apply.

Options:
  --engine <id>        Engine id (default: sympy or MB_ENGINE)
  --cmd <command>      Subprocess adapter command (default: python3 adapters/<engine>/adapter.py)
  --engine-lib <path>  Native plugin library instead of --cmd
  --manifest <path>    Capability manifest override
  --binary <path>      Harness binary (default: build/mathematical_benchmark)
  --stage-dir <dir>    Explicit staging directory outside the repository
  --keep-stage         Keep the temporary staging directory for inspection
  --apply              Install validated reports/datasets into the repository
  -h, --help           Show this help

Without --apply the repository reports/ and datasets/ files are not modified.
EOF
}

while [ "$#" -gt 0 ]; do
  case "$1" in
    --engine)
      [ "$#" -ge 2 ] || { echo "error: --engine requires a value" >&2; exit 2; }
      ENGINE="$2"; shift 2 ;;
    --cmd)
      [ "$#" -ge 2 ] || { echo "error: --cmd requires a value" >&2; exit 2; }
      ENGINE_CMD="$2"; shift 2 ;;
    --engine-lib)
      [ "$#" -ge 2 ] || { echo "error: --engine-lib requires a value" >&2; exit 2; }
      ENGINE_LIB="$2"; shift 2 ;;
    --manifest)
      [ "$#" -ge 2 ] || { echo "error: --manifest requires a value" >&2; exit 2; }
      MANIFEST="$2"; shift 2 ;;
    --binary)
      [ "$#" -ge 2 ] || { echo "error: --binary requires a value" >&2; exit 2; }
      BINARY="$2"; shift 2 ;;
    --stage-dir)
      [ "$#" -ge 2 ] || { echo "error: --stage-dir requires a value" >&2; exit 2; }
      STAGE_DIR="$2"; shift 2 ;;
    --keep-stage)
      KEEP_STAGE=1; shift ;;
    --apply)
      APPLY=1; shift ;;
    -h|--help)
      usage; exit 0 ;;
    *)
      echo "error: unknown option: $1" >&2; exit 2 ;;
  esac
done

if [ ! -x "$BINARY" ]; then
  echo "error: binary not found or not executable: $BINARY" >&2
  echo "build first with: scripts/build.sh --build-only" >&2
  exit 2
fi

if [ -n "$ENGINE_LIB" ]; then
  :
elif [ -n "$ENGINE_CMD" ]; then
  :
elif [ -f "adapters/$ENGINE/adapter.py" ]; then
  ENGINE_CMD="python3 adapters/$ENGINE/adapter.py"
else
  echo "error: no command configured for engine '$ENGINE' (use --cmd or --engine-lib)" >&2
  exit 2
fi

if [ -n "$STAGE_DIR" ]; then
  ABS_STAGE="$(realpath -m -- "$STAGE_DIR")"
  case "$ABS_STAGE/" in
    "$ROOT/"*)
      echo "error: --stage-dir must lie outside the repository: $ABS_STAGE" >&2
      exit 2
      ;;
  esac
  if [ -e "$STAGE_DIR" ]; then
    echo "error: --stage-dir already exists: $STAGE_DIR" >&2
    exit 2
  fi
  mkdir -p "$STAGE_DIR"
else
  STAGE_DIR="$(mktemp -d "${TMPDIR:-/tmp}/mb-refresh.XXXXXX")"
fi

cleanup() {
  if [ "$KEEP_STAGE" -eq 0 ] && [ -z "${CUSTOM_STAGE:-}" ] && [ -n "${STAGE_DIR:-}" ]; then
    rm -rf -- "$STAGE_DIR"
  fi
}
if [ -n "${ABS_STAGE:-}" ]; then
  CUSTOM_STAGE=1
fi
trap cleanup EXIT

RUN_ARGS=(--mode verify --engine "$ENGINE" --emit-datasets
          --dataset-dir "$STAGE_DIR/datasets" --report-dir "$STAGE_DIR" --quiet)
if [ -n "$MANIFEST" ]; then
  RUN_ARGS+=(--manifest "$MANIFEST")
fi
if [ -n "$ENGINE_LIB" ]; then
  RUN_ARGS+=(--engine-lib "$ENGINE_LIB")
else
  RUN_ARGS+=(--cmd "$ENGINE_CMD")
fi

echo "== staged refresh: engine=$ENGINE binary=$BINARY =="
set +e
"$BINARY" "${RUN_ARGS[@]}"
rc=$?
set -e
if [ "$rc" -ge 2 ]; then
  echo "error: verification run failed with exit code $rc" >&2
  exit "$rc"
fi
if [ "$rc" -eq 1 ]; then
  echo "note: engine recorded wrong-answer outcomes (exit 1); validating full report"
fi

echo "== strict report/dataset verification against registry golden =="
python3 reports/verify_reports.py --engine "$ENGINE" --root "$STAGE_DIR" \
  --binary "$BINARY" --expected-registry tests/golden/registry.tsv \
  --forbid-local-failures --strict-run-id

MATRIX_REL="reports/capability_matrix.$ENGINE.json"
echo "== build and check capability matrix =="
python3 scripts/build_capability_matrix.py --root "$STAGE_DIR" \
  --engine "$ENGINE" --expected-registry tests/golden/registry.tsv \
  --output "$MATRIX_REL"
python3 scripts/build_capability_matrix.py --root "$STAGE_DIR" \
  --engine "$ENGINE" --expected-registry tests/golden/registry.tsv \
  --output "$MATRIX_REL" --check

if [ "$APPLY" -eq 0 ]; then
  echo "refresh staged and validated successfully; repository reports/datasets unchanged."
  echo "re-run with --apply to install the validated artifacts."
  exit 0
fi

echo "== installing validated artifacts =="
mkdir -p "$ROOT/reports" "$ROOT/datasets"

REPORT_FILES=(
  "results.$ENGINE.jsonl"
  "results.$ENGINE.json"
  "results.$ENGINE.csv"
  "summary.$ENGINE.json"
  "VERIFICATION_REPORT.$ENGINE.md"
  "capability_matrix.$ENGINE.json"
)
for name in "${REPORT_FILES[@]}"; do
  src="$STAGE_DIR/reports/$name"
  if [ ! -f "$src" ]; then
    echo "error: staged report artifact missing: $name" >&2
    exit 1
  fi
  tmp="$ROOT/reports/.${name}.tmp.$$"
  cp -- "$src" "$tmp"
  mv -f -- "$tmp" "$ROOT/reports/$name"
done

shopt -s nullglob
STAGED_DATASETS=("$STAGE_DIR"/datasets/*_tests.json)
if [ "${#STAGED_DATASETS[@]}" -eq 0 ]; then
  echo "error: no staged dataset files found" >&2
  exit 1
fi
NEW_DATASETS="$ROOT/datasets/.refresh-new.$$"
OLD_DATASETS="$ROOT/datasets/.refresh-old.$$"
mkdir -p "$NEW_DATASETS" "$OLD_DATASETS"
cp -- "${STAGED_DATASETS[@]}" "$NEW_DATASETS"/
EXISTING_DATASETS=("$ROOT"/datasets/*_tests.json)
if [ "${#EXISTING_DATASETS[@]}" -gt 0 ]; then
  mv -- "${EXISTING_DATASETS[@]}" "$OLD_DATASETS"/
fi
if ! mv -- "$NEW_DATASETS"/*_tests.json "$ROOT/datasets/"; then
  if [ "${#EXISTING_DATASETS[@]}" -gt 0 ]; then
    mv -- "$OLD_DATASETS"/*_tests.json "$ROOT/datasets/" || true
  fi
  rm -rf -- "$NEW_DATASETS" "$OLD_DATASETS"
  echo "error: failed to install dataset files" >&2
  exit 1
fi
rm -rf -- "$NEW_DATASETS" "$OLD_DATASETS"

echo "== verifying installed canonical artifacts =="
python3 reports/verify_reports.py --engine "$ENGINE" --root "$ROOT" \
  --binary "$BINARY" --expected-registry tests/golden/registry.tsv \
  --forbid-local-failures --strict-run-id
echo "refresh complete: installed ${#REPORT_FILES[@]} report artifacts and ${#STAGED_DATASETS[@]} dataset files for $ENGINE"
