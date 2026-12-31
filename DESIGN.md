<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# Mathematical Benchmark Design

This document preserves the technical details behind the user-facing workflow in `README.md`.

## Scope and boundaries

`Mathematical Benchmark` is a standalone C++17 verification and benchmark harness for multiple mathematical engines. Test cases are derived from mathematical definitions, analytic solutions, invariants, and independent reference libraries. The suite is deliberately not limited to any one engine's feature set: unsupported capabilities stay visible as `not supported` rather than being removed from the test set.

The core build, oracles, datasets, and `ctest` targets have no dependency on any external math engine. Engines connect through one of two uniform interfaces:

- a persistent JSONL (or optional binary-frame) subprocess worker (`--engine <id> --cmd "<command>"`);
- a native C++ plugin shared library exported through `mb_create_engine()` and loaded with `--engine <id> --engine-lib <path>`.

## Repository layout

- `include/` — framework, canonical `ProblemSpec`/`OracleSpec`, `IMathEngine`, manifest loader, comparator interface, domain helpers.
- `src/` — CLI, runner/benchmark loop, report writers, answer comparator, subprocess adapter, native engine loader.
- `suites/` — deterministic test registration and independent oracle generation, grouped by domain.
- `spec/` — versioned engine-agnostic operation, input, output, comparator, tolerance, and field contracts.
- `adapters/<engine>/` — adapter code and reviewed `manifest.json`; engine-specific request/response translation and optional capability documentation live here. Standalone adapter plugins are enabled only with `-DMB_BUILD_EXTERNAL_ADAPTERS=ON` and are never linked into the core executable.
- `adapters/sympy/` — Python JSONL reference worker and reviewed manifest.
- `reports/` — report validator, comparison generator, schema, and generated artifacts.
- `datasets/` — per-domain generated metadata.
- `scripts/` — build/verification wrappers and CI helpers.
- `tests/` — comparator/manifest unit tests, pipeline tests, mock engines, and exit-code integration tests.

## Execution pipeline

1. **Registration.** Test families register deterministic `TestCase` objects with IDs, categories, input metadata, local validation callbacks, and canonical contract builders.
2. **Local validation.** Each test computes or cross-checks its oracle locally. Local failures become `FAIL`, `ERROR`, `TIMEOUT`, or `INVALID_TEST` and do not call the engine.
3. **Contract generation.** A locally passing test builds a `ProblemContract`: a canonical `ProblemSpec` (`operation` plus mathematical `params`), plus an `OracleSpec` with capability ID, expected JSON, comparator, tolerances, and structural flags. Suites do not build engine wire requests or name engine routes.
4. **Manifest resolution.** The runner asks the selected engine's manifest for the contract's `capability_id` (category or `category#subcase`). States are `SUPPORTED`, `NOT_EXPOSED`, and missing keys resolve to `NOT_IMPLEMENTED`. The first matching rule wins.
5. **Engine call.** `IMathEngine::solve()` is invoked with the canonical problem and per-case timeout.
   - `SubprocessAdapter` launches/reuses one external worker process, writes one JSON request line, and reads one JSON response line with `poll()`-based timeout handling. A timed-out or broken worker is killed and respawned on the next request.
   - Native plugins implement `engine::IMathEngine` directly and are loaded through `dlopen`/`dlsym`.
   - Optional external adapters translate canonical operations and payloads into their native protocol inside `adapters/<engine>/`.
6. **Structural validation.** Engine responses must satisfy the single canonical structural contract (`status=Ok` with a normalized answer object). Engine-specific metadata is passed through as opaque optional fields only.
7. **Answer extraction and comparison.** The comparator modules under `src/compare/` extract named fields/keys from normalized answers and run the contract comparator.
8. **Classification.** Matching supported answers become `pass`; supported mismatches become `wrong engine answer`; manifest-unsupported capabilities return `not supported` unless a live structurally valid answer promotes them to `SUPPORTED_LIVE` for that run. Local failures remain hard failures (`FAIL`, `ERROR`, `TIMEOUT`, `INVALID_TEST`, `Crash`, `OOM`).
9. **Reporting.** Results are streamed to per-engine JSONL, JSON, CSV, summary, and Markdown artifacts plus shared datasets with common run metadata. Unsuffixed aliases are written only when `--write-alias` is passed.

Runner exit policy: `pass` and `not supported` are acceptable; `wrong engine answer`, `FAIL`, `ERROR`, `TIMEOUT`, `INVALID_TEST`, `Crash`, and `OOM` return exit code `1`. Argument/CLI/report-write errors return `2`.

## Selection profiles, sharding, and scale controls

- Every metadata row carries a cost class (`micro`, `standard`, `heavy`, `stress`). `--profile` maps aliases onto cost classes (`full|all|default|empty` → all four; `fast|ci|light|standard` → `micro+standard`; `heavy` → `heavy+stress`; `stress` → `stress`; `micro` → `micro`), and `--cost-class` selects a comma-separated intersection/subset. Explicit selectors compose as an intersection, and empty selections exit `2` without touching reports/datasets.
- `--shard k/M` partitions the selected ordered registry deterministically and disjointly for parallel CI jobs. `--resume` loads an existing JSONL report and skips completed IDs while finalizing consistent summary/metadata.
- `--jobs N` runs independent worker processes; each worker records per-test `elapsed_ms`, `oracle_ms`, `engine_ms`, and `ipc_ms`, and summary metadata carries `profile`, `cost_class`, `oracle_mode`, `oracle_cache`, and `peak_rss_kb`.
- `--oracle-mode record` appends validated local outcomes and canonical `ProblemContract` objects to an oracle cache keyed by `id|seed|spec_version`; `--oracle-mode replay` reads matching entries (`oracle_source: "cache"`) and falls back to live local validation on a miss (`oracle_source: "live"`). Changing the seed or `spec_version` invalidates matching entries.
- `scripts/check_scale_budgets.py` exercises `--list` profile/cost-class partition invariants and a full 33,500-test isolated mock run with `--jobs 2`, enforcing configurable wall-time, peak-RSS, and output-size budgets plus strict report/dataset/registry verification. `scripts/refresh_reports.sh` uses the same isolated staging pattern before an explicit `--apply` install.

## Canonical problem model

`include/problem_spec.hpp` defines:

- `ProblemSpec`: `test_id`, `capability_id`, `operation`, `params`.
- `OracleSpec`: `expected_json`, `comparator`, `abs_tol`, `rel_tol`, `require_closed_form`, `allow_numeric_only`, `require_explicit_solution`, `supported`, `unsupported_reason`.
- `ProblemContract`: the problem and oracle pair.

Operations use a domain prefix separated by a dot: `calc.*`, `linalg.*`, `geom.*`, `ode.*`, `pde.*`, `discrete.*`, `opt.*`, `analysis.complex`, and `ineq.verify`. Each operation in `spec/operations.json` has a description and a profile (`core` or `extended`). `params` contain canonical mathematical inputs (for example `expression`, `matrix`, `matrix_a`, `p`, `q`, explicit ODE/PDE text, and coordinate/vertex arrays). Suites emit canonical operations only.

The acceptance invariant is enforced in `suites/` by keeping engine-specific route names out of test registration:

```bash
grep -rn "infinit_core\|linalg_\|geom_\|calc:" suites/
```

## Engine adapters and manifests

`IMathEngine` in `include/engine_adapter.hpp` defines `id()`, `version()`, `manifest()`, and `solve()`. `EngineResponse` carries normalized answer JSON, raw request/response strings, status, diagnostic, and backend/route metadata.

Each engine owns `adapters/<engine>/manifest.json`:

- `SUPPORTED`: reviewed as implemented; live answers are compared.
- `NOT_EXPOSED`: currently unsupported by this engine; returns `not supported` (or `SUPPORTED_LIVE` if a structurally valid answer unexpectedly appears).
- `NOT_IMPLEMENTED`: capability key missing from the manifest; stale-manifest error rejected by the verifier.

`SUPPORTED_LIVE` and `NOT_IMPLEMENTED` fail `reports/verify_reports.py` until the manifest is reviewed and updated.

### SymPy adapter

`adapters/sympy/adapter.py` is a persistent JSONL worker. It receives `{"request_id", "operation", "params", ...}` requests and returns one JSON object per line with `status` (`Ok`, `NotSupported`, or `Rejected`), `normalized_answer`, backend/route metadata, and optional diagnostics. It dispatches only when the capability resolves to `SUPPORTED` in `adapters/sympy/manifest.json`.

Every adapter manifest explicitly lists all 604 capability keys (`adapters/sympy/manifest.json` and `adapters/infinit/manifest.json`). A capability is promoted to `SUPPORTED` only when every test under that key passes; the remaining capabilities are `NOT_EXPOSED` with reasons. Unsupported operations return `NotSupported`, keeping full-corpus verification green with zero `SUPPORTED_LIVE` or `NOT_IMPLEMENTED` states.

### Subprocess protocol

One JSON request/response per line over worker stdin/stdout. The adapter sends a version discovery request at startup, enforces per-case timeouts, and keeps the worker alive across tests to avoid repeated startup overhead. The SymPy adapter is invoked with `--cmd "python3 adapters/sympy/adapter.py"` or the built-in default for `--engine sympy`. Any other engine uses `--cmd "<command>"` and `--manifest <path>` as needed.

### Native plugins

A native plugin is a `MODULE` shared library exporting `mb_create_engine()` (and optionally `mb_destroy_engine()`). `src/engine_loader.cpp` loads it with `dlopen`/`dlsym`; the core executable has no link-time dependency on any adapter. `tests/fixtures/mock_plugin.cpp` is a minimal working fixture exercised by `pipeline_tests` and `exit_code_tests`.

## Comparators

`include/answer_compare.hpp` and the comparator modules under `src/compare/` implement deterministic comparisons, including:

- exact rationals and numeric tolerances
- real/complex scalars, root sets with multiplicity/order semantics, intervals
- vectors, points, matrices, and complex pair matrices
- `named_values` topic-field comparisons with key lookup through `fields`/direct answer fields
- `symbolic_samples` and antiderivative sampling up to an additive constant
- decomposition invariants: QR, SVD, eigen/diagonalization, Schur, LU, polar, pseudoinverse, generalized Schur, and matrix-equation checks

## Verification reporting and metadata

Engine result reports use schema version `2`. Top-level metadata includes `engine`, `engine_version`, `bridge_version`, `generated_at` (UTC ISO-8601 with milliseconds), `run_id`, `seed`, `profile`, `cost_class`, `oracle_mode`, `oracle_cache`, `peak_rss_kb`, summary counts, and per-test results. Each result includes `operation`, `oracle_source`, `engine_backend`, `engine_route`, `engine_status`, `engine_request`, `engine_result`, `engine_evidence`, `engine_capability_state`, `engine_expected`, `engine_answer`, `engine_compare_kind`, `engine_compare_detail`, and `engine_failure_kind`.

- Any engine writes `reports/results.<engine>.jsonl`, `.json`, `.csv`, `reports/summary.<engine>.json`, and `reports/VERIFICATION_REPORT.<engine>.md`.
- `--write-alias` additionally writes unsuffixed `reports/results.json`, `results.csv`, and `VERIFICATION_REPORT.md` for any engine.
- JSON datasets are emitted under `datasets/` for full runs with `--emit-datasets`.
- All outputs are written through temporary files and atomically renamed.

`reports/verify_reports.py` validates JSON Schema compliance, JSONL/JSON/CSV/summary/Markdown consistency, total/status counts, dataset IDs/shared run metadata, artifact freshness relative to the selected binary, `oracle_source` provenance, and absence of `SUPPORTED_LIVE`/`NOT_IMPLEMENTED`. Strict flags add `--expected-registry tests/golden/registry.tsv` (per-ID domain/category/difficulty plus total/domain parity), `--forbid-local-failures`, and `--strict-run-id`. `--allow-subset` permits filtered runs; `--baseline-dir` compares datasets while ignoring volatile run metadata.

`scripts/build_capability_matrix.py` streams JSONL/JSON reports into a byte-deterministic per-category matrix (sorted categories, list fields, subcase keys, and lexicographic sample selection). `--check` compares existing output without rewriting it; `--expected-registry` additionally enforces per-ID metadata and domain totals. `scripts/refresh_reports.sh` stages full runs outside the repository, runs strict verification and matrix `--check`, and only then copies validated artifacts into `reports/` and `datasets/` with `--apply`; never hand-edit generated reports, datasets, or matrices.

## Benchmark mode

`--mode bench --engine <id> --warmup <N> --iters <N> [--filter <regex>] [--output <path>]`:

- Builds and validates each selected test's `ProblemContract` once before timing, excluding oracle generation from timed iterations.
- Runs one warm-up probe for manifest/support filtering, then `warmup` warm-up calls and `iters` timed `engine.solve()` calls (or adaptive timing until `--min-time-ms`) using `std::chrono::steady_clock`.
- Records `mean_ms`, `median_ms`/`p50_ms`, `p95_ms`, `min_ms`, `max_ms`, `ops_per_sec`/`throughput_ops_s`, and process peak RSS via `getrusage`, overall and per category/domain.
- Writes `reports/bench.<engine>.json` by default, or the path given by `--output`.

`reports/compare_report.py` accepts verify or bench JSON/JSONL inputs (`--inputs` or positional arguments), requires the baseline to be chosen explicitly with `--baseline` (default: first input), and emits Markdown, HTML, and JSON with coverage, accuracy, Core/Extended profile coverage from `spec/operations.json`, p50/p95 latency, throughput, peak RSS, and speedup ratios.

## CI/CD quality gates

`.github/workflows/ci.yml` defines the scheduled/manual GitHub Actions jobs (four job definitions; the CodeQL matrix runs C++ and Python):

1. **Static gates, release build, ctest, binary/scale gates, and SymPy verification** — the workflow runs `scripts/verify_gates.sh --static-only` (metadata generator check, file-size ceiling, SPDX/spec validation, neutrality greps, manifest and spec docs sync), then `scripts/ci_release_verify.sh` configures and builds the release binary, runs `ctest`, runs `scripts/verify_gates.sh --skip-static` (registry golden diff, deterministic `--seed`, isolated report smoke, and `scripts/check_scale_budgets.py`), verifies the SymPy reference engine with dataset/report regeneration, performs strict report verification, and builds plus `--check`s the capability matrix against `tests/golden/registry.tsv`.
2. **Static Analysis (`clang-tidy`)** — configures with `CMAKE_EXPORT_COMPILE_COMMANDS=ON`; runs `run-clang-tidy -p build/tidy -warnings-as-errors='bugprone-*,clang-analyzer-*'` over `src/` and `suites/` (and `include/` through the header filter). `.clang-tidy` enables the bugprone, clang-analyzer, modernize, performance, and readability families with project header filters and documented noise suppressions. `run-clang-tidy` is resolved from `PATH` or the `/usr/lib/llvm-*` / `/usr/share` fallbacks and fails if unavailable.
3. **Sanitizer Build & Verify (ASan + UBSan)** — `scripts/ci_sanitizers.sh` configures `-DENABLE_SANITIZERS=ON` (`-fsanitize=address,undefined -fno-omit-frame-pointer -g`), runs sanitizer-instrumented `unit_tests` and `pipeline_tests` via `ctest` (`exit_code_tests` is excluded because its RLIMIT_AS OOM fixture conflicts with ASan address-space reservation), then runs bounded verification with `--profile fast` (24,251 tests) by default or `MB_SANITIZE_PROFILE=full` for all 33,500 tests, using configurable `MB_SANITIZE_TIMEOUT_MS` (default 120,000), `ASAN_OPTIONS=detect_leaks=1:halt_on_error=1`, and `UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1`, and validates reports in an isolated output tree with `--forbid-local-failures`.
4. **CodeQL Analysis** — the CodeQL C++ (manual build) and Python matrix jobs run the standard security-and-quality suites via the CodeQL Action, write `reports/codeql-cpp.sarif` and `reports/codeql-python.sarif`, and `scripts/check_sarif.py` fails on any error-level finding or malformed/missing `runs` SARIF payload.

Each job uploads its generated reports, logs, and SARIF files as workflow artifacts. Any stale generated metadata, file-size violation, SPDX/spec violation, neutrality match, manifest/spec drift, registry golden diff, seed nondeterminism, isolated smoke failure, memory leak/UB, bugprone/clang-analyzer error, CodeQL error-level result, `SUPPORTED_LIVE`, or `NOT_IMPLEMENTED` fails the workflow with non-zero exit status.

## Build and checks

- `Makefile`: thin CMake wrapper for configure/build, `ctest`, SymPy verification, and mandatory `static-gates`/`gates` targets (binary gates include the Phase 3 scale budget gate); `scale-gate` runs the budget gate directly, `refresh-reports` stages report/dataset/matrix refresh, and `test-all` runs static gates, build, ctest, and binary/scale gates.
- `CMakeLists.txt`: builds `mathematical_benchmark`, `unit_tests`, `pipeline_tests`, and the mock plugin fixture; exports `compile_commands.json`; supports `-DENABLE_SANITIZERS=ON`, `-DENABLE_OPTIMIZATION=OFF` (used by the CodeQL database build for faster extraction), and `-DMB_BUILD_EXTERNAL_ADAPTERS=ON` for optional standalone adapter plugins. It has no external math-engine dependency. Generated metadata chunks are listed in `src/metadata/generated_sources.cmake` and built into both `mathematical_benchmark` and `pipeline_tests`.
- `scripts/build.sh`: static gates, configure/build, `ctest`, binary/scale gates, selected-engine verification, dataset refresh, strict report validation against the registry golden, and capability-matrix build/check. Treats test exit `1` (recorded wrong answers) as non-fatal and exit `>= 2` as failure.
- `scripts/refresh_reports.sh`: isolated full-run staging, strict report/dataset verification, deterministic capability-matrix generation/check, and explicit `--apply` installation.
- `scripts/check_scale_budgets.py`: profile/cost-class partition verification plus full 33,500-test runtime/RSS/output budget gate.
- `tests/golden/registry.tsv`: deterministic registration-order snapshot of all 33,500 test IDs, domains, categories, and difficulties, checked via `scripts/check_registry_golden.py`.
- `tests/unit_tests.cpp`: comparator and manifest unit tests.
- `tests/pipeline_tests.cpp`: recorded-response decision pipeline, status serialization, exit-code policy, and explicit-vs-implicit ODE handling.
- `tests/exit_code_tests.sh`: CLI exit-code, worker isolation, sharding, resume, profile/cost-class listing, oracle cache record/replay provenance, and native plugin integration checks.
- `tests/phase3_script_tests.py`: deterministic capability-matrix checks (`--check`, expected-registry/total rejection) and SARIF error-gate checks.
