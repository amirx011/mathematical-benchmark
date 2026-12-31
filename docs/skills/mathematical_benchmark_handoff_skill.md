---
name: mathematical-benchmark-handoff
description: Current handoff state for Mathematical Benchmark — verified invariants, Phase 2.5 structural modularity, mandatory gates, essential implementation facts, and canonical artifacts. Read at the start of any session or after pulling main.
---

<!-- SPDX-License-Identifier: GPL-3.0-or-later -->

# Mathematical Benchmark — Handoff Skill

Last updated: 2027-01-01 (Phase 4 in progress on `feat/30k-integration-roadmap`, based on `e84720b`; all changes uncommitted). See repository root `HANDOFF.md` for the complete Phase 4 state, remaining LA/ODE failures, contracts, and resume checklist.

## Current state

- Engine-agnostic decoupling refactoring is complete: core harness, suites, spec, reports, docs, and CI scripts have no engine coupling.
- Phase 0–2 complete: canonical `spec/` catalog, comparator extensions, 184-record corpus, 33,500 registered tests across 12 domains.
- Phase 4 in progress: pure `adapters/sympy/` separated from new `adapters/python_scipy/` (SymPy purity: no NumPy/SciPy imports under `adapters/sympy/`; SciPy/NumPy handlers, protocol/binary transport, and manifest live under `adapters/python_scipy/`). Domain evaluations largely pass (calculus, adversarial, discrete, MVC, PDE, complex analysis, geometry both engines, SciPy statistics/numerical, algebra 4,200 pass/300 not supported); linear algebra extension/base fixes and ODE `dsolve`/`dsolve_system`/`pdsolve` work remain. Full details and exact remaining failures/contracts are in root `HANDOFF.md`.
- Phase 2.5 structural modularity is complete:
  - Every `.hpp`, `.cpp`, `.py`, and `.sh` under `include/`, `src/`, `suites/`, `tests/`, `scripts/`, and `adapters/` is **≤800 physical lines**; 19 files remain between 601–800 lines (soft-limit warnings only).
  - Oversized metadata is emitted deterministically as 67 order-preserving C++ chunks (500 rows each) by `scripts/gen_test_metadata.py` into `src/metadata/`, along with the generated header/CMake source list and `include/extension_category_tables.hpp` (from `src/metadata/extension_category_blocks.json`); `--check` verifies all 70 generated files.
  - Headers, comparator (`src/compare/`), runner/executor/report/subprocess modules, all oversized suites, both test translation units, and optional adapters (`adapters/infinit/`, `adapters/sympy/`) were split by cohesive responsibility without changing IDs, counts, registration order, metadata order, contracts, or seed behavior.
- Phase 3 CI governance and scale hardening is complete:
  - `scripts/check_scale_budgets.py` verifies `--list` profile/cost-class partitions (all profile aliases and combined cost classes) and runs the full 33,500-test corpus against an isolated all-`NOT_EXPOSED` mock manifest within wall-time, peak-RSS, and output-size budgets, then runs strict report/dataset verification against `tests/golden/registry.tsv`.
  - `reports/verify_reports.py` validates `oracle_source`, supports `--expected-registry` (per-ID domain/category/difficulty, totals, domains), `--forbid-local-failures`, and `--strict-run-id`; dataset/report provenance checks remain streaming and isolated.
  - `scripts/build_capability_matrix.py` streams JSONL/JSON into a byte-deterministic per-category matrix with `--check`, `--expected-total`, and `--expected-registry` parity checks.
  - `scripts/refresh_reports.sh` stages full runs outside the repository, strictly verifies reports/datasets/matrix, and installs artifacts only with explicit `--apply`.
  - CI governance reviewed/hardened: sanitizer script runs sanitized `unit_tests`/`pipeline_tests` via `ctest`, verifies a bounded `--profile fast` corpus by default (`MB_SANITIZE_PROFILE=full` for all 33,500) with configurable timeout, and excludes incompatible RLIMIT_AS exit-code fixture under ASan; `check_sarif.py` rejects malformed/missing `runs`; workflow validates the capability matrix and uploads it; `clang-tidy` runner discovery remains CI-authoritative.
- Mandatory Phase 2.5/3 gates are wired into `scripts/verify_gates.sh`, `scripts/build.sh`, `scripts/ci_release_verify.sh`, `Makefile` (`static-gates`, `gates`, `scale-gate`, `refresh-reports`, `test-all`), `scripts/common/run_tests.sh`, and `.github/workflows/ci.yml`.
- `adapters/infinit/` remains an optional standalone adapter and is never linked into `mathematical_benchmark`.
- Repository is public at `https://github.com/amirx011/mathematical-benchmark`; the local Jenkins installation was left untouched.

## Verified invariants

- Registered corpus is exactly **33,500 tests**:
  - algebra 4,500 (`ALG-`), ode 4,500 (`ODE-`), geometry 3,000 (`GEO-`), linear_algebra 4,500 (`LA-`), calculus 4,000 (`CAL-`)
  - statistics 2,000, multivariable_calculus 2,000, discrete 2,500, complex_analysis 2,000, pde 1,500, numerical 1,500, adversarial 1,500
- Baseline 3,500 tests are preserved unchanged: algebra 1000, ODE 1000, geometry 500, linear algebra 1000.
- `tests/golden/registry.tsv` holds the deterministic 33,500-row `id|domain|category|difficulty` golden snapshot in registration order.
- `spec_version` is `1`; all 7 `spec/*.json` files carry `"license": "GPL-3.0-or-later"`.
- All three manifests (`adapters/sympy/manifest.json`, `adapters/python_scipy/manifest.json`, `adapters/infinit/manifest.json`) cover all **604 capability keys** with zero `NOT_IMPLEMENTED` (last observed: `sympy`: 441 SUPPORTED / 163 NOT_EXPOSED; `python_scipy`: 482 SUPPORTED / 122 NOT_EXPOSED; `infinit`: 266 SUPPORTED / 338 NOT_EXPOSED). Promote via the local manifest-promotion helper (outside the repository, parameterized by the working directory) after adding handlers.
- Zero case-insensitive `infinit` matches in:
  `src/ include/ spec/ suites/ reports/verify_reports.py reports/compare_report.py reports/results.schema.json CMakeLists.txt Makefile scripts/ .github/ README.md`.
- Zero matches for `infinit_core|linalg_|geom_|calc:` in `suites/`, zero legacy `core_*`/report names in `src/ include/ reports/`, and zero legacy `core_*` report keys.
- All tracked source/doc/script/config/Markdown files carry `SPDX-License-Identifier: GPL-3.0-or-later` (295 files checked by `scripts/check_license_spec.py`; generated report Markdown is excluded).
- Nothing under `../infinit` was modified.

## Essential implementation facts

- `spec/operations.json` defines the canonical operations with `core`/`extended` profiles; suites emit canonical operations only.
- Every extension suite emits canonical `ProblemSpec` / `OracleSpec` through `harness::lazy_loop` and `ext::emit_case`; the 184 corpus records (`datasets/corpus/*.jsonl`, 6 files) are loaded/validated by neutral `include/corpus.hpp` and covered by unit tests.
- Result/report schema uses canonical `engine_*` fields and `"wrong engine answer"`; `reports/results.schema.json` includes all statuses and failure kinds.
- Metadata catalog is `src/metadata/metadata_catalog.json`; `src/test_metadata.cpp` indexes generated chunks from `src/metadata/generated_metadata.hpp`. Extension category counts/order come from `src/metadata/extension_category_blocks.json` plus catalog counts and are emitted to `include/extension_category_tables.hpp`. Never hand-edit generated files; use `scripts/gen_test_metadata.py --update`.
- `CMakeLists.txt` builds the core binary and tests without any external math engine; optional adapters are gated behind `-DMB_BUILD_EXTERNAL_ADAPTERS=ON`.
- `scripts/verify_gates.sh --static-only` runs file sizes, metadata generator check, license/spec validation, neutrality greps, manifest sync, and spec docs sync.
- `scripts/verify_gates.sh --skip-static <binary>` runs registry golden diff, deterministic `--seed` check, isolated report+dataset smoke verification, and `scripts/check_scale_budgets.py`.
- `scripts/ci_release_verify.sh` runs static gates, release build, `ctest`, binary/scale gates, strict selected-engine verification/dataset validation, and capability-matrix build/check.
- `scripts/build.sh --build-only` runs static gates, build, `ctest`, and binary/scale gates; full `scripts/build.sh` additionally verifies the selected engine with strict registry checks and matrix generation/check.
- `scripts/refresh_reports.sh` stages a full run outside the repository, validates reports/datasets/matrix against `tests/golden/registry.tsv`, and installs only with `--apply`.
- `tests/pipeline_tests.cpp` + `tests/pipeline_recorded_tests.cpp`, `tests/unit_tests.cpp` + `tests/unit_tests_extended.cpp`, `tests/exit_code_tests.sh` (profile/cost-class, sharding, resume, oracle record/replay, worker isolation), and `tests/phase3_script_tests.py` (matrix determinism/check and SARIF gate) exercise engine-neutral contracts; mock subprocess/native fixtures remain engine-free.
- SymPy is pinned to 1.14.0; GitHub Actions runners use Ubuntu 24.04 with clang-tidy 18.
- Generated reports/datasets in the repository are still the prior baseline 3,500-test SymPy artifacts and were not hand-edited; use `scripts/refresh_reports.sh --engine sympy --apply` to install a validated full 33,500-test refresh.
- `ctest` now has four tests: `unit_tests`, `pipeline_tests`, `exit_code_tests`, and `phase3_script_tests`.

## Verified results (latest local run after last edit)

> Note: the results below are the last verified **Phase 3** gate run. Phase 4 adapter/domain changes have not yet been re-verified by the full static/build/ctest/scale gate suite; see root `HANDOFF.md` for Phase 4 progress and remaining work.

- Clean isolated Release configure/build: **passed**.
- `ctest`: **4/4 passed** (`unit_tests`, `pipeline_tests`, `exit_code_tests` including oracle cache and profile/cost-class, `phase3_script_tests`).
- Static gates: **passed**:
  - `check_file_sizes.py --check`: 274 source files checked, 19 above soft limit 600, zero files above hard limit 800.
  - `gen_test_metadata.py --check`: 70 generated files deterministic and in sync.
  - `check_license_spec.py`: 295 source/doc/script/config files carry SPDX GPL-3.0-or-later; 7 spec JSON files; `spec_version=1`; catalog references exist.
  - `check_neutrality.sh`: all three checks zero matches.
  - `sync_manifests.py --check`: 2 manifests cover 604 capability keys, zero `NOT_IMPLEMENTED`.
  - `sync_spec_docs.py --check`: operations/inputs/outputs/fields/comparators/tolerances fully documented.
- Binary/scale gates: **passed**:
  - `check_registry_golden.py`: 33,500 tests across 12 domains match `tests/golden/registry.tsv`.
  - `check_determinism.py`: same-seed determinism and different-seed sensitivity verified.
  - `check_isolated_report.py`: isolated 5-test report and 12 dataset files / 33,500 unique IDs validated.
  - `check_scale_budgets.py`: profile/cost-class partition invariants and full 33,500-test isolated mock run within budgets (~5–7s run, ~37–38MB peak RSS, ~170MB output) with strict registry report/dataset verification.
- `refresh_reports.sh` staged mock full run (33,500 tests, 12 datasets, 600 matrix categories) and strict report/matrix `--check` **passed** without modifying repository artifacts.
- `make test-all`: static gates + build + `ctest` + binary/scale gates **passed**.
- Python helper modules compile (`py_compile`); all shell scripts pass `bash -n`; `git diff --check` clean.
- Local sanitizer `ctest` unit/pipeline smoke passed on the existing instrumented build; `exit_code_tests` is intentionally not run under ASan due to RLIMIT_AS OOM fixture. Full clang-tidy, sanitizer, and CodeQL jobs remain CI-authoritative because local clang-tidy/CodeQL CLIs are not installed.

## Canonical artifacts

- Reports under `reports/` are harness-generated for `sympy`: `results.sympy.{jsonl,json,csv}`, `summary.sympy.json`, `VERIFICATION_REPORT.sympy.md`, plus `results.schema.json`.
- Datasets under `datasets/` currently hold the baseline SymPy artifacts (4 domain files, 3,500 tests); isolated smoke runs generate full 12-domain 33,500-test datasets only in temporary trees.
- Golden registry snapshot: `tests/golden/registry.tsv`.

Regenerate reports and datasets with the harness; never edit generated files by hand. Follow
`docs/skills/mathematical_benchmark_engineering_contracts_skill.md` for all build, test, and quality gates.
