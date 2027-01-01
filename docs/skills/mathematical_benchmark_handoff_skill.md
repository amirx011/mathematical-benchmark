---
name: mathematical-benchmark-handoff
description: Current verified state for Mathematical Benchmark — Phase 0–4 invariants, gates, adapter purity, manifests, reports, and operational notes.
---

<!-- SPDX-License-Identifier: GPL-3.0-or-later -->

# Mathematical Benchmark — Handoff Skill

Last updated: 2027-01-01 (Phase 4 complete on `feat/30k-integration-roadmap`;
working tree uncommitted since `98b38b3`). See repository root `HANDOFF.md`
for the complete state, changed files, and verification evidence.

## Current state

- Phase 0–4 are complete and locally verified; clang-tidy, CodeQL, and full
  sanitizer runs remain CI-authoritative.
- Engine-neutral core: suites describe canonical `ProblemSpec` + `OracleSpec`;
  engines connect only through `--cmd` subprocess JSONL (plus optional MBB1
  binary frames) or `--engine-lib` native plugins.
- Pure SymPy adapter under `adapters/sympy/`; separate NumPy/SciPy adapter
  under `adapters/python_scipy/`. An AST/source purity gate enforces no
  NumPy/SciPy/binary protocol under `adapters/sympy/`.
- Optional standalone adapters are gated by
  `-DMB_BUILD_EXTERNAL_ADAPTERS=ON`, built as plugin modules, and never
  linked into `mathematical_benchmark`; `../infinit` was not modified.
- Repository corpus is 33,500 tests across 12 domains; baseline 3,500 IDs
  preserved; `spec_version=1`; all seven `spec/*.json` files declare
  `GPL-3.0-or-later`.
- Every source file under `include/`, `src/`, `suites/`, `tests/`, `scripts/`,
  and `adapters/` is `<=800` lines (soft warn `>600`).
- Repository `reports/` and `datasets/*_tests.json` remain the prior baseline
  3,500-test SymPy artifacts; full Phase 4 runs were staged outside the
  repository without `--apply`.

## Manifests

All three manifests cover all 604 capability keys with zero
`NOT_IMPLEMENTED`; `python3 scripts/sync_manifests.py --check` passes.

- `adapters/sympy/manifest.json`: **563 SUPPORTED / 41 NOT_EXPOSED**.
- `adapters/python_scipy/manifest.json`: **604 SUPPORTED / 0 NOT_EXPOSED**.
- `adapters/infinit/manifest.json`: **266 SUPPORTED / 338 NOT_EXPOSED**.

Phase 4 honestly promoted 122 capabilities on both Python engines (121 ODE
capabilities + `LA.lyapunov_equations`) using full 33,500-test probe evidence;
`ALG.multivariate_unsupported` and zero-test subcase rules remain preserved.

## Verified Phase 4 domain results

- ODE: 4,500/4,500 pass on SymPy and python_scipy.
- PDE: 1,500/1,500 pass on SymPy and python_scipy.
- Linear algebra: 4,500/4,500 pass on SymPy and python_scipy.
- SymPy deterministic symbolic ODE fallbacks are in
  `adapters/sympy/adapter_ode_symbolic.py`; `sp.dsolve` remains the general
  fallback.
- Full staged 33,500-test runs:
  - python_scipy: 33,200 pass, 300 not supported, 0 wrong/timeout/error;
    coverage 99.10%, accuracy on supported 100%.
  - sympy: 29,700 pass, 3,800 not supported, 0 wrong/timeout/error;
    coverage 88.66%, accuracy on supported 100%.
  - The 300 not-supported `ALG.multivariate_unsupported` rows are the suite
    oracle contract (explicit unsupported expected rather than a returned
    solution set). SymPy's remaining 3,500 not-supported rows are the 41
    `NOT_EXPOSED` NUM/Statistics capabilities.
- Cross-engine comparison (Markdown/HTML/JSON) was generated with
  `reports/compare_report.py --baseline sympy` from staged reports.

## Adapter purity and verification gates

- `scripts/check_adapter_purity.py` scans `adapters/sympy/` for forbidden
  NumPy/SciPy/binary-protocol usage, checks the SymPy adapter's protocol
  advertisement (`jsonl` only), and validates all manifests' schema,
  states, reasons, uniqueness, and 604-key coverage.
- `tests/adapter_purity_tests.py` tests the gate with healthy and negative
  fixtures (8 checks).
- Purity gate is wired into `scripts/verify_gates.sh --static-only`,
  `.github/workflows/ci.yml`, and `ctest` (`adapter_purity_tests`).
- `ctest` has 5 tests: `unit_tests`, `pipeline_tests`, `exit_code_tests`,
  `phase3_script_tests`, `adapter_purity_tests`.
- Final local gates passed:
  - static: file sizes (301 files, 29 soft warnings, none >800), 70
    generated metadata files in sync, 322 SPDX files checked, neutrality
    zero matches, purity clean (26 SymPy adapter Python files), manifest
    sync, spec docs sync;
  - clean Release build + `ctest` 5/5;
  - registry golden 33,500/12 domains, determinism seed check, isolated
    report/dataset smoke, and scale budgets (~4.5 s, ~37.8 MB peak RSS,
    ~170 MB output on full mock run);
  - touched adapter Python files pass `py_compile` and `pyright` with zero
    errors; project `pyrightconfig.json` supplies shared adapter paths.
- Optional Infinit plugin was built standalone and smoke-verified with
  `ALG-0001` passing; the core binary has no dependency on the external
  core. `../infinit` remains untouched.

## Essential implementation facts

- Metadata catalog is `src/metadata/metadata_catalog.json`; generated chunks
  and `include/extension_category_tables.hpp` are deterministic generator
  output; never hand-edit them.
- Reports per engine: `reports/results.<engine>.{jsonl,json,csv}`,
  `summary.<engine>.json`, `VERIFICATION_REPORT.<engine>.md`; datasets under
  `datasets/<domain>_tests.json`; capability matrix via
  `scripts/build_capability_matrix.py`; staged refresh via
  `scripts/refresh_reports.sh` (only `--apply` installs repository artifacts).
- Exit codes: `0` = pass/not supported only; `1` = any wrong answer/hard
  failure; `2` = CLI/IO/selection failure.
- No machine-local paths in repository docs/scripts. Never run Python inside
  scratch directories containing a shadowing `inspect.py`.

## Useful commands

```bash
# Static gates and purity
bash scripts/verify_gates.sh --static-only

# Release build, ctest, binary/scale gates
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j2
ctest --test-dir build --output-on-failure
bash scripts/verify_gates.sh --skip-static build/mathematical_benchmark

# Full staged run (does not modify repo artifacts)
scripts/refresh_reports.sh --engine python_scipy \
  --cmd "python3 adapters/python_scipy/adapter.py" \
  --manifest adapters/python_scipy/manifest.json \
  --stage-dir <staging-dir-outside-repo>

# Compare staged/full reports (writes .md/.html/.json)
python3 reports/compare_report.py \
  --inputs reports/results.sympy.json reports/results.python_scipy.json \
  --baseline sympy --output <comparison-base-path>

# Static type-check the touched adapter modules
pyright adapters/sympy/adapter_ode.py adapters/sympy/adapter_ode_ext.py \
  adapters/sympy/adapter_ode_numeric.py adapters/sympy/adapter_ode_symbolic.py \
  adapters/sympy/adapter_linalg_suite.py adapters/sympy/numeric_linalg.py \
  adapters/python_scipy/adapter_scipy_linalg.py \
  adapters/python_scipy/adapter_scipy_linalg_suite.py
```
