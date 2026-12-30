# AGENTS.md — Mathematical Benchmark

Project-specific notes for coding agents working in this repository.

## Project identity

- Project/display name: **Mathematical Benchmark**
- CMake project and main executable target: `mathematical_benchmark`
- Release binary: `build/mathematical_benchmark`
- Sanitizer binary: `build/sanitize/mathematical_benchmark`
- License: **GPL-3.0-or-later** (`LICENSE`). Keep the SPDX header
  `SPDX-License-Identifier: GPL-3.0-or-later` on all source, script, and
  build/CI text files.
- The engine identifier `infinit`, directory `adapters/infinit/`, and optional
  plugin variables such as `INFINIT_CORE_DIR` are engine/adapter names, not
  project branding. Keep them confined to `adapters/infinit/`.

## Hard invariants

- Keep the registered corpus at exactly **3500 tests**:
  - algebra: 1000 (`ALG-*`)
  - ODE: 1000 (`ODE-*`)
  - geometry: 500 (`GEO-*`)
  - linear algebra: 1000 (`LA-*`)
- Do not modify anything under `../infinit`.
- Core harness, oracles, tests, and `ctest` must build and run without any
  external engine checkout. Native engines load only through `--engine-lib`;
  subprocess engines only through `--cmd`.
- Suites must remain engine-agnostic. This must return no matches:
  ```bash
  grep -rn "infinit_core\|linalg_\|geom_\|calc:" suites/
  ```
- All engine-specific route/topic translation belongs in
  `adapters/<engine>/`; external engines implement canonical `IMathEngine`.
- Each engine manifest (`adapters/*/manifest.json`) must cover all 269
  capability keys. Missing keys produce `NOT_IMPLEMENTED`; unexpected live
  answers from `NOT_EXPOSED` capabilities produce `SUPPORTED_LIVE`. Both fail
  `reports/verify_reports.py`.
- Never remove tests merely because an engine does not support them; report them
  as `not supported` with reviewed manifest state `NOT_EXPOSED`.
- Use the native edit/write tools for file edits instead of shell heredocs.
- Never download/upload external data without explicit owner approval.

## Build and run

Run commands from the repository root.

```bash
# Normal build + auxiliary checks
cmake -S . -B build
cmake --build build -j2
ctest --test-dir build --output-on-failure

# SymPy reference engine verification + report/dataset refresh
./build/mathematical_benchmark --mode verify --engine sympy \
  --cmd "python3 adapters/sympy/adapter.py" --emit-datasets --report-dir .
python3 reports/verify_reports.py --engine sympy --root . \
  --binary build/mathematical_benchmark

# Any subprocess engine
./build/mathematical_benchmark --mode verify --engine my_engine \
  --cmd "python3 adapters/my_engine/adapter.py" \
  --manifest adapters/my_engine/manifest.json --emit-datasets --report-dir .

# Any native plugin engine
./build/mathematical_benchmark --mode verify --engine my_plugin \
  --engine-lib /path/to/my_plugin.so --emit-datasets --report-dir .

# Optional standalone adapter build (outside the core dependency graph)
cmake -S . -B build-adapters -DMB_BUILD_EXTERNAL_ADAPTERS=ON
cmake --build build-adapters -j2

# Report generation/checks wrappers
scripts/build.sh
scripts/build.sh --build-only

# Benchmarks and comparison
./build/mathematical_benchmark --mode bench --engine sympy --warmup 3 --iters 10
python3 reports/compare_report.py \
  --inputs reports/results.engine_a.json reports/results.engine_b.json \
  --baseline engine_a --output reports/comparison.md
```

### Exit-code contract

- `0`: only `pass` / `not supported` (acceptable outcomes).
- `1`: any `FAIL`, `ERROR`, `TIMEOUT`, `INVALID_TEST`, `Crash`, `OOM`, or
  `wrong engine answer`. Scripts tolerate `1` for recorded wrong answers.
- `2`: invalid arguments, zero selected tests, or report/dataset write failure.
- Sanitizer exits `86` (ASan/LSan) or `87` (UBSan) on tool findings; scripts
  treat `>= 2` as fatal.

## Reporting and freshness

- Per-engine outputs:
  - `reports/results.<engine>.jsonl`, `.json`, `.csv`
  - `reports/summary.<engine>.json`
  - `reports/VERIFICATION_REPORT.<engine>.md`
  - shared schema: `reports/results.schema.json`
  - datasets: `datasets/{algebra,ode,geometry,linear_algebra}_tests.json`
- Unsuffixed aliases (`results.json`, `results.csv`, `VERIFICATION_REPORT.md`)
  are written only when `--write-alias` is passed.
- `reports/verify_reports.py` checks schema, status counts, JSONL/JSON/CSV/
  Markdown consistency, shared run metadata, stale manifest states, and artifact
  freshness relative to the binary. Pass `--binary` when using a custom build
  location.
- A custom `--root` without `datasets/` (for example the isolated sanitizer
  output tree) skips only dataset consistency validation; the canonical root
  still requires all datasets.
- Do not hand-edit generated JSON/CSV/Markdown reports or datasets unless
  explicitly asked; regenerate them with the harness. `--no-report` should be
  used for filtered exploratory runs so subsets do not replace full reports.

## Static analysis, sanitizers, CodeQL, CI

- clang-tidy gate:
  ```bash
  PATH="${CI_TOOLS_DIR:-$HOME/.cache/mathematical-benchmark}/toolroot/usr/bin:$PATH" \
  run-clang-tidy -p build/tidy -j 2 -quiet \
    -warnings-as-errors='bugprone-*,clang-analyzer-*' \
    '^(.*/)?(src|suites)/'
  ```
  `.clang-tidy` documents the five noisy analyzer suppressions
  (`StackAddressEscape`, `ArrayBound`, `UndefReturn`, `UnixAPI`, `unix.Malloc`). Keep
  `bugprone-*` and remaining `clang-analyzer-*` checks as error gates.
- Sanitizers:
  ```bash
  bash scripts/ci_sanitizers.sh
  ```
  The script rebuilds `build/sanitize` cleanly, writes isolated reports to
  `build/sanitize-out`, and uses `build/.sanitize.lock` (override with
  `SANITIZE_LOCK_FILE`). A busy lock exits `2`.
- CodeQL:
  ```bash
  CODEQL_RAM=4096 JOBS=1 bash scripts/run_codeql.sh
  python3 scripts/check_sarif.py reports/codeql-cpp.sarif reports/codeql-python.sarif
  ```
  Run CodeQL sequentially, never alongside sanitizer or full benchmarks on
  low-memory machines. The gate fails on any SARIF `error`-level finding.
- `.github/workflows/ci.yml` runs four GitHub Actions jobs: release build +
  `ctest` + SymPy verification, `clang-tidy`, sanitizers, and CodeQL
  (C++/Python). Each job uploads its reports, logs, and SARIF files as workflow
  artifacts.

## Current status

- Tests: 3500 registered across algebra 1000, ODE 1000, geometry 500, linear
  algebra 1000; `ctest` covers `unit_tests`, `pipeline_tests`, and
  `exit_code_tests`.
- Optional external adapters build with `-DMB_BUILD_EXTERNAL_ADAPTERS=ON` and
  are never linked into the main binary.
- Generate/refresh `build/`, `datasets/`, and `reports/results.<engine>.*`
  with the harness as described above before relying on them.
- See `DESIGN.md` for architecture and `HANDOFF.md` for the latest handoff
  details.
