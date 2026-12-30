---
name: mathematical-benchmark-handoff
description: Current handoff state for Mathematical Benchmark — verified invariants, essential implementation facts, green CI results, and canonical artifacts. Read at the start of any session or after pulling main.
---

<!-- SPDX-License-Identifier: GPL-3.0-or-later -->

# Mathematical Benchmark — Handoff Skill

Last updated: 2026-12-30 (final `main` commit `3301331`, GitHub Actions green).

## Current state

- Engine-agnostic decoupling refactoring is complete: core harness, suites, spec, reports, docs, and CI scripts have no engine coupling.
- `adapters/infinit/` remains an optional standalone adapter and is never linked into `mathematical_benchmark`.
- Repository is public at `https://github.com/amirx011/mathematical-benchmark`; the local Jenkins installation was left untouched.

## Verified invariants

- Corpus is exactly **3,500 tests**: algebra 1000 (`ALG-*`), ODE 1000 (`ODE-*`), geometry 500 (`GEO-*`), linear algebra 1000 (`LA-*`).
- Zero case-insensitive `infinit` matches in:
  `src/ include/ spec/ suites/ reports/verify_reports.py reports/compare_report.py reports/results.schema.json CMakeLists.txt Makefile scripts/ .github/ README.md`.
- Zero matches for `legacy_native|req_calc|req_topic|req_ode|canonical_topic_operation|core_backend|core_route` in `src/ include/ reports/`, and zero legacy `core_*` report keys.
- `grep -rn "infinit_core\|linalg_\|geom_\|calc:" suites/` returns no matches.
- Nothing under `../infinit` was modified.

## Essential implementation facts

- `spec/operations.json` defines 114 canonical operations with `core`/`extended` profiles; suites use 113 distinct operations across 3,500 contracts.
- Applied ODE/PDE/geometry topics emit canonical primitives (`ode.ivp`, `pde.solve`, `ode.numerical_convergence`, atomic `geom.*`) with canonical payload conventions.
- Capability key `A8.2_infinite_limits` was renamed to `A8.2_unbounded_limits`; metadata, manifests, and suites were updated.
- Result/report schema uses canonical `engine_*` fields and `"wrong engine answer"`; `reports/results.schema.json` includes all statuses and failure kinds.
- Both `adapters/sympy/manifest.json` and `adapters/infinit/manifest.json` cover all 269 capability keys with reviewed states and current test counts.
- `tests/pipeline_tests.cpp`, `tests/exit_code_tests.sh`, and mock subprocess/native fixtures exercise the engine-neutral contracts.
- `CMakeLists.txt` builds the core binary and tests without any external math engine; optional adapters are gated behind `-DMB_BUILD_EXTERNAL_ADAPTERS=ON`.
- `README.md`, `DESIGN.md`, `.github/workflows/ci.yml`, and `scripts/*.sh` are engine-neutral and parameterized by workspace/tool directories.
- SymPy is pinned to 1.14.0; GitHub Actions runners use Ubuntu 24.04 with clang-tidy 18.

## Verified results

- Clean isolated build without `../infinit`: `ctest` passed 3/3 (`unit_tests`, `pipeline_tests`, `exit_code_tests`).
- SymPy reference verification: `Selected: 3500 | pass: 1980 | FAIL: 0 | not supported: 1520 | wrong engine answer: 0 | ERROR: 0 | TIMEOUT: 0 | INVALID_TEST: 0 | Crash: 0 | OOM: 0`.
- `reports/verify_reports.py --engine sympy --root . --binary build/mathematical_benchmark` passed schema, JSONL/JSON/CSV/Markdown, summary, dataset, and status-count checks.
- Optional adapter plugin verification: 3465 pass, 35 not supported, zero hard failures or wrong answers.
- E2E mocks passed: subprocess (`--engine mock_sub --cmd ...`), native plugin (`--engine mock_so --engine-lib build/libmock_engine.so`), and `compare_report.py` Markdown/HTML/JSON output.
- All scripts pass `bash -n`; `spec/*.json` and `reports/results.schema.json` parse cleanly.
- Latest GitHub Actions CI run: https://github.com/amirx011/mathematical-benchmark/actions/runs/52758728463 — all five jobs green:
  - Release build, `ctest`, and SymPy verification
  - `clang-tidy` static analysis
  - ASan + UBSan verification
  - CodeQL (C++) and CodeQL (Python)

## Canonical artifacts

- Reports under `reports/` are harness-generated for `sympy`: `results.sympy.{jsonl,json,csv}`, `summary.sympy.json`, `VERIFICATION_REPORT.sympy.md`, plus `results.schema.json`.
- Datasets under `datasets/`: `algebra_tests.json` (1000), `ode_tests.json` (1000), `geometry_tests.json` (500), `linear_algebra_tests.json` (1000).

Regenerate reports and datasets with the harness; never edit generated files by hand. Follow
`docs/skills/mathematical_benchmark_engineering_contracts_skill.md` for all build, test, and quality gates.
