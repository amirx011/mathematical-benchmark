<div align="center">

# Mathematical Benchmark

Mathematical Benchmark is a standalone C++17 multi-engine mathematical verification and benchmark suite for symbolic, numerical, and hybrid math engines.

![C++17](https://img.shields.io/badge/C%2B%2B-17-blue)
![Tests](https://img.shields.io/badge/tests-3500-informational)
![Engines](https://img.shields.io/badge/engines-subprocess%20%7C%20native%20plugin-success)
![Platform](https://img.shields.io/badge/platform-Linux-lightgrey)
![License](https://img.shields.io/badge/license-GPL--3.0--or--later-blue)

[Features](#features) · [Quick Start](#quick-start) · [Commands](#commands) · [Engine Integration](#engine-integration) · [Outputs](#outputs) · [Build from Source](#build-from-source) · [Architecture](#architecture)

</div>

## Features

- **3,500 deterministic tests:** 1,000 algebra (`ALG-`), 1,000 ODE/PDE (`ODE-`), 500 geometry (`GEO-`), and 1,000 linear algebra (`LA-`) tests with stable IDs and reproducible inputs controlled by `--seed`.
- **Engine-agnostic runner:** suites emit a canonical `ProblemSpec` (`operation` + mathematical `params`) and an `OracleSpec`. Suites contain no engine route names, wire topics, or engine-specific code; engines own all request/response translation.
- **Uniform engine interfaces:** every engine connects through either the subprocess JSONL/binary protocol (`--engine <id> --cmd "<command>"`) or a native C++ plugin loaded with `dlopen` (`--engine <id> --engine-lib <path/to/plugin.so>`).
- **Reference SymPy subprocess engine:** `adapters/sympy/adapter.py` implements a broad, manifest-gated subset of canonical operations (symbolic algebra, calculus, limits/series, complex analysis, linear algebra, polynomials, number theory, matrix equations, and tensor algebra). Unsupported capabilities return `NotSupported` and are explicitly marked `NOT_EXPOSED`.
- **Optional standalone adapters:** adapter-era plugins under `adapters/` can be built as optional standalone targets with `-DMB_BUILD_EXTERNAL_ADAPTERS=ON` and are never linked into the main binary. Suites remain independent of them.
- **Independent oracles:** expected values come from analytic solutions, invariants, and reference libraries (Eigen, GMP/GMPXX, MPFR, Boost, GSL, and nlohmann::json).
- **Verification reports:** per-engine JSONL/JSON, CSV, summary, and Markdown reports with shared `run_id`, `generated_at`, `seed`, engine comparison evidence, and stale-manifest guards (`SUPPORTED_LIVE` / `NOT_IMPLEMENTED` fail verification).
- **Benchmark mode:** reproducible `p50_ms`, `p95_ms`, `min_ms`, `max_ms`, `ops_per_sec`, and peak RSS statistics overall and per category/domain.
- **Multi-engine comparison:** `reports/compare_report.py` renders side-by-side coverage (including Core and Extended profile coverage from `spec/operations.json`), accuracy, latency, throughput, and speedup in Markdown, HTML, and JSON.
- **CI quality gates (GitHub Actions):** `.github/workflows/ci.yml` runs the release build, `ctest`, SymPy verification, `clang-tidy`, ASan/UBSan verification, and CodeQL C++/Python SARIF analysis with error-level gating.

## Quick Start

Run commands from the repository root. The core build, tests, datasets, and ctest targets need no external engine checkout.

```bash
# Configure, build, and run the core test suite (unit, pipeline, exit codes)
cmake -S . -B build
cmake --build build -j2
ctest --test-dir build --output-on-failure
```

Run the SymPy reference engine and verify its reports:

```bash
./build/mathematical_benchmark --mode verify --engine sympy \
  --cmd "python3 adapters/sympy/adapter.py" --emit-datasets --report-dir .
python3 reports/verify_reports.py --engine sympy --root .
```

Run a full build, ctest, selected-engine verification, dataset refresh, and report check:

```bash
scripts/build.sh
```

Generate a comparison when two engine reports exist:

```bash
python3 reports/compare_report.py \
  --inputs reports/results.sympy.json reports/results.other.json \
  --baseline sympy \
  --output reports/comparison.md
```

Read the results:

```bash
less reports/VERIFICATION_REPORT.sympy.md
less reports/comparison.md
```

> [!IMPORTANT]
> A verification run exits `1` when supported capabilities return wrong answers. This is a recorded test outcome, not a tooling failure. `scripts/build.sh` and the CI scripts tolerate exit `1` and fail on exit `>= 2`, sanitizer aborts, or report-verification failures.

## Commands

### Main commands

| Goal | Command |
|---|---|
| Full build + checks + selected-engine verify | `scripts/build.sh` |
| Clean rebuild + verify | `scripts/build.sh --clean` |
| Build, ctest, dataset/report generation only | `scripts/build.sh --build-only` |
| Configure/build core | `cmake -S . -B build && cmake --build build -j2` |
| Core tests | `ctest --test-dir build --output-on-failure` |
| SymPy verify | `./build/mathematical_benchmark --mode verify --engine sympy --cmd "python3 adapters/sympy/adapter.py" --emit-datasets --report-dir .` |
| Subprocess verify (generic) | `./build/mathematical_benchmark --mode verify --engine my_engine --cmd "python3 path/to/adapter.py" --manifest path/to/manifest.json` |
| Native plugin verify | `./build/mathematical_benchmark --mode verify --engine my_plugin --engine-lib build/my_plugin.so --manifest path/to/manifest.json` |
| Benchmark | `./build/mathematical_benchmark --mode bench --engine sympy --cmd "python3 adapters/sympy/adapter.py" --warmup 3 --iters 10` |
| Benchmark to a path | `./build/mathematical_benchmark --mode bench --engine sympy --cmd "python3 adapters/sympy/adapter.py" --filter '^A1\\.' --warmup 3 --iters 10 --output /tmp/bench.json` |
| Compare reports | `python3 reports/compare_report.py --inputs reports/results.sympy.json reports/results.other.json --baseline sympy` |
| Verify one engine | `python3 reports/verify_reports.py --engine sympy --root .` |

### Selectors and debugging

Use `--no-report` on filtered runs so a subset does not replace the full report.

| Task | Command |
|---|---|
| List tests/counts | `./build/mathematical_benchmark --list` |
| Run one domain | `./build/mathematical_benchmark --domain geometry --no-report --quiet` |
| Run category prefix | `./build/mathematical_benchmark --category B4 --no-report --quiet` |
| Run one test | `./build/mathematical_benchmark --test LA-0001 --no-report --quiet` |
| Filter by regex | `./build/mathematical_benchmark --filter 'A1\\.2|A2\\.1' --no-report --quiet` |
| Change seed | `./build/mathematical_benchmark --seed 12345 --no-report --quiet` |
| Isolated report dir | `./build/mathematical_benchmark --report-dir /tmp/math-benchmark-run --dataset-dir /tmp/math-benchmark-run/datasets` |
| Verbose test | `./build/mathematical_benchmark --test ALG-0001 --verbose --no-report` |

### Runtime CLI flags

| Flag | Meaning |
|---|---|
| `--mode verify\|bench` | Verification (default) or benchmark mode |
| `--engine <id>` | Engine/adapter identifier used via the selected integration interface |
| `--cmd <command>` / `--engine-cmd <command>` | External engine worker command speaking the subprocess protocol |
| `--engine-lib <path>` | Load a native C++ engine plugin exporting `mb_create_engine()` |
| `--manifest <path>` | Override the engine capability manifest path (default `adapters/<engine>/manifest.json`) |
| `--warmup <N>` / `--iters <N>` / `--min-time-ms <ms>` | Benchmark warm-up, maximum adaptive iterations, and minimum timed duration |
| `--no-adaptive-benchmark` | Run exactly `--iters` timed benchmark iterations per case |
| `--jobs <N>` | Independent verification worker processes (default 1) |
| `--shard <k/M>` | Deterministic 1-based shard selection |
| `--resume` | Skip completed IDs from the existing JSONL report and finalize it |
| `--mem-limit-mb <MB>` / `--timeout-ms <ms>` | Per-worker resource limit and per-test timeout |
| `--keep-pass-payloads` | Retain pass payload records in memory (off by default) |
| `--filter <regex>` | Filter by ID/domain/category/description |
| `--output <path>` | Benchmark JSON output path (or copy of the verification results JSON) |
| `--write-alias` | Also write unsuffixed `results.json` / `results.csv` / `VERIFICATION_REPORT.md` aliases |
| `--report-dir <dir>` / `--dataset-dir <dir>` | Output roots |
| `--no-report` / `--emit-datasets` / `--no-emit-datasets` | Control artifact generation |
| `--domain`, `--category`, `--test`, `--seed`, `--quiet`, `--verbose` | Selection and display controls |
| `--oracle-mode live\|record\|replay`, `--oracle-cache <path>` | Oracle cache recording/replay controls |
| `--profile`, `--cost-class`, `--shard`, `--abs-tol`, `--rel-tol` | Additional selection and tolerance overrides |

### Exit codes

| Code | Meaning |
|---:|---|
| `0` | No local hard failure and no `wrong engine answer` (`pass` and `not supported` are acceptable) |
| `1` | Any `FAIL`, `ERROR`, `TIMEOUT`, `INVALID_TEST`, or `wrong engine answer`; report verifier rejection uses non-zero |
| `2` | Invalid arguments, zero selected tests, or report/dataset write failure |

## Engine Integration

### Subprocess engine

A subprocess engine is a long-running process reading one JSON request per line on stdin and writing exactly one JSON response per line on stdout. Diagnostics go to stderr, never stdout. Register an engine with:

```bash
./build/mathematical_benchmark --mode verify \
  --engine my_engine \
  --cmd "python3 /path/to/my_adapter.py" \
  --manifest /path/to/my_manifest.json
```

The harness performs a handshake, discovers engine/version metadata, and may use binary dense/vector/CSR frames when the engine advertises the `binary_frame_v1` capability; otherwise it uses plain JSONL. See `adapters/sympy/adapter.py` for a complete reference implementation and `spec/` for the canonical schema.

Each engine's `manifest.json` lists all capability keys with state `SUPPORTED` or `NOT_EXPOSED` and a reason. Missing keys report `NOT_IMPLEMENTED`; a live answer from a `NOT_EXPOSED` capability reports `SUPPORTED_LIVE`. Both fail `reports/verify_reports.py` until the manifest is reviewed.

### Native C++ plugin

A native plugin is a shared library exporting an `engine::IMathEngine` factory:

```cpp
extern "C" engine::IMathEngine* mb_create_engine();
extern "C" void mb_destroy_engine(engine::IMathEngine* engine); // optional
```

Build it as a `MODULE` shared library and pass it to the harness:

```bash
./build/mathematical_benchmark --mode verify \
  --engine my_plugin \
  --engine-lib build/my_plugin.so \
  --manifest /path/to/my_manifest.json
```

`tests/fixtures/mock_plugin.cpp` is a minimal working plugin and the `pipeline_tests` / `exit_code_tests` ctest targets exercise plugin loading, isolation, and error handling.

### Optional external adapters

Adapters under `adapters/` that wrap external libraries are kept optional and self-contained. Enable external adapter builds explicitly when the relevant library tree is available:

```bash
cmake -S . -B build-adapters -DMB_BUILD_EXTERNAL_ADAPTERS=ON \
  -DCMAKE_BUILD_TYPE=Release
cmake --build build-adapters -j2
```

Any adapter-specific library path or toolchain setting can be supplied as its own CMake cache variable. The resulting plugin modules are loaded with `--engine-lib`; they are never linked into `mathematical_benchmark` and the core build, tests, oracles, and ctest targets do not require them.

### Multi-engine comparison

After generating per-engine reports, compare any set of engines:

```bash
python3 reports/compare_report.py \
  --inputs reports/results.<engineA>.json reports/results.<engineB>.json \
  --baseline <engineA> \
  --output reports/comparison.md
```

The script accepts arbitrary engine IDs, reads streaming JSONL or JSON reports, and reports Core/Extended coverage from the operation profiles in `spec/operations.json`.

## Outputs

| Path | Contents |
|---|---|
| `reports/results.<engine>.jsonl` | Canonical streaming per-test JSONL records appended during execution |
| `reports/results.<engine>.json` | Full per-test metadata generated by streaming the JSONL file |
| `reports/results.<engine>.csv` | CSV view generated by streaming the JSONL file |
| `reports/summary.<engine>.json` | Compact rollups, status counts, timing statistics, and metadata |
| `reports/VERIFICATION_REPORT.<engine>.md` | Human-readable verification report generated by streaming the JSONL file |
| `reports/results.json`, `results.csv`, `VERIFICATION_REPORT.md` | Optional unsuffixed aliases written only with `--write-alias` |
| `reports/comparison.md` / `.html` / `.json` | Side-by-side engine comparison |
| `reports/bench.<engine>.json` | Benchmark statistics when `--mode bench` runs without `--output` |
| `reports/codeql-cpp.sarif`, `reports/codeql-python.sarif` | CodeQL SARIF output generated by CI |
| `datasets/*.json` | Per-domain metadata sharing the report's `generated_at` / `run_id` |
| `reports/results.schema.json` | JSON Schema fixture for result reports |

Statuses: `pass` (supported, matched), `wrong engine answer` (supported, mismatch/rejection/failure), `not supported` (reviewed absent and live response absent/rejected/invalid), and local `FAIL`/`ERROR`/`TIMEOUT`/`INVALID_TEST`/`Crash`/`OOM`. Reviewed absent capabilities are still probed live; a structurally valid response becomes `SUPPORTED_LIVE`, which fails verification until the manifest is reviewed.

`reports/verify_reports.py` validates schema, JSONL/JSON/CSV/Markdown/summary/dataset consistency, matching `run_id`/`generated_at`, artifact freshness relative to `build/mathematical_benchmark`, and absence of `SUPPORTED_LIVE`/`NOT_IMPLEMENTED` states. `scripts/verify_reports.py` delegates to it.

## Build from Source

Requirements: Linux, a C++17 compiler, CMake 3.16+, GNU Make, Eigen 3, GSL, GMP/GMPXX, MPFR, Boost headers, nlohmann/json, and Python 3 with `jsonschema`. Running the SymPy reference engine additionally requires `sympy`, `numpy`, and `scipy`.

```bash
# configure, build, and test the core harness
cmake -S . -B build
cmake --build build -j2
ctest --test-dir build --output-on-failure

# or use the build script wrapper
make -j2 test-all
```

Sanitizer build:

```bash
cmake -S . -B build/sanitize -DCMAKE_BUILD_TYPE=Debug -DENABLE_SANITIZERS=ON
cmake --build build/sanitize -j2
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1:exitcode=86 \
UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1:exitcode=87 \
  ./build/sanitize/mathematical_benchmark --mode verify --engine sympy \
  --cmd "python3 adapters/sympy/adapter.py" \
  --no-emit-datasets --report-dir build/sanitize-out --timeout-ms 360000 --quiet
```

CI helper scripts:

- `scripts/build.sh` — configure/build, ctest, selected-engine verification, dataset refresh, and report validation.
- `scripts/ci_sanitizers.sh` — sanitizer configure, build, verification, and report validation.
- `scripts/run_codeql.sh` — CodeQL C++ and Python database creation/analysis plus SARIF gate.
- `scripts/check_sarif.py` — fails when a SARIF file contains error-level findings.
- `scripts/ci_release_verify.sh` — release build, ctest, optional external engine verification, and comparison report.

## Architecture

```
test registration (canonical ProblemSpec + OracleSpec)
  → local oracle validation
  → per-engine manifest resolution
  → IMathEngine::solve
       ├─ SubprocessAdapter (persistent JSONL/binary worker)
       └─ Native plugin loaded via dlopen (mb_create_engine)
  → structural validation → answer_compare comparator
  → status + per-engine reports/datasets → compare_report.py
```

Suites never name an engine, library route, or legacy topic. Each adapter translates canonical operations into its own request schema and maps native answers back to canonical structured fields. Every capability key must appear in each engine's `manifest.json`; missing keys are `NOT_IMPLEMENTED` stale-manifest failures, and unsupported engines should return `NotSupported` while exposing `NOT_EXPOSED` in their manifest.

See [DESIGN.md](DESIGN.md), [HANDOFF.md](HANDOFF.md), and the canonical contract catalogue in [spec/README.md](spec/README.md) for the detailed pipeline, taxonomy, capability manifest rules, comparators, benchmark semantics, and reporting metadata.

## License

This project is licensed under the GNU General Public License v3.0 or later
(GPL-3.0-or-later). Project source and script files carry the
`SPDX-License-Identifier: GPL-3.0-or-later` tag. See [LICENSE](LICENSE) for the
full license text.
