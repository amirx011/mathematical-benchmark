<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# HANDOFF — Phase 4 Complete (30k Roadmap)

Updated at completion of the Phase 4 work. Working tree is uncommitted since
`98b38b3` (`Advance 30k integration roadmap through Phase 4`); do not commit
unless asked.

## 1. Scope and Constraints

- **Branch / HEAD:** `feat/30k-integration-roadmap`, HEAD `98b38b3`.
- **Phase status:** Phases 0–4 complete and locally verified. Clang-tidy,
  CodeQL, and full sanitizer rebuilds remain CI-authoritative because those
  tools are not available in the local environment.
- **Phase 4 objective:** genuine multi-engine evaluation across the
  33,500-test corpus with honest manifest promotion, adapter purity, report
  integrity, and optional native adapter verification.
- Hard constraints preserved:
  - Every `.hpp`, `.cpp`, `.py`, `.sh` under `include/`, `src/`, `suites/`,
    `tests/`, `scripts/`, `adapters/` is `<=800` lines (warn `>600`).
  - Generated metadata/reports/datasets/capability matrices were not
    hand-edited.
  - IDs, counts, registration/metadata order, mappings, `spec_version`,
    comparators, status strings, seed determinism, and SPDX
    `GPL-3.0-or-later` are unchanged.
  - `adapters/sympy/` is pure SymPy/stdlib (no NumPy/SciPy/binary protocol);
    the purity gate enforces this automatically.
  - Repository `reports/` and `datasets/*_tests.json` remain the prior
    baseline 3,500-test SymPy artifacts; full Phase 4 runs were staged
    outside the repository without `--apply`.
  - `../infinit` was not modified.

## 2. Final Verified Results

### ODE, PDE, and linear algebra

- **ODE:** 4,500/4,500 pass on SymPy and python_scipy.
- **PDE:** 1,500/1,500 pass on SymPy and python_scipy.
- **Linear algebra:** 4,500/4,500 pass on SymPy and python_scipy.
- ODE deterministic symbolic paths live in
  `adapters/sympy/adapter_ode_symbolic.py` (first-order structural,
  Bernoulli/Riccati, linear homogeneous separable, second-order
  constant-coefficient IVP/forcing, constant-coefficient BVP); genuine
  SymPy `dsolve` remains the general fallback.
- sympy_ode response/envelope, complex-`cmath`, matrix-system, and PDE
  separation fixes are in place.

### Manifest promotion

- `adapters/sympy/manifest.json`: **563 SUPPORTED / 41 NOT_EXPOSED**.
- `adapters/python_scipy/manifest.json`: **604 SUPPORTED / 0 NOT_EXPOSED**.
- `adapters/infinit/manifest.json`: **266 SUPPORTED / 338 NOT_EXPOSED**
  (unchanged).
- Promoted 122 capabilities on both Python engines: all 121 ODE-domain
  capabilities plus `LA.lyapunov_equations` (`linalg.lyapunov`, 120 cases),
  based on full 33,500-test all-SUPPORTED probe evidence. Existing
  `SUPPORTED` entries, including zero-test subcase keys and
  `ALG.multivariate_unsupported`, were preserved.
- `python3 scripts/sync_manifests.py --check` passes: 3 manifests cover 604
  capability keys with zero `NOT_IMPLEMENTED`.

### Full 33,500-test staged verification (no `--apply`)

Run through `scripts/refresh_reports.sh` into staging directories outside
the repository; strict report/dataset verification and capability-matrix
generation/check passed for both engines.

| Engine | Pass | Not supported | Wrong / timeout / error | Coverage | Accuracy on supported |
|---|---:|---:|---:|---:|---:|
| python_scipy | 33,200 | 300 | 0 | 99.10% | 100% |
| sympy | 29,700 | 3,800 | 0 | 88.66% | 100% |

- `python_scipy`'s 300 not-supported rows are the
  `ALG.multivariate_unsupported` suite oracle contract (300 cases); all
  other capabilities pass.
- `sympy`'s 3,800 not-supported rows are 3,500 NUM/Statistics cases (41
  `NOT_EXPOSED` capabilities) plus the same 300 `ALG.multivariate_unsupported`
  oracle-contract cases.
- Staged timing: python_scipy mean 8.92 ms, p50 0.35 ms, p95 22.65 ms;
  sympy mean 9.30 ms, p50 0.31 ms, p95 34.72 ms.
- Cross-engine comparison generated in markdown/HTML/JSON with
  `reports/compare_report.py` (`--baseline sympy`): coverage, Core/Extended
  profile coverage, accuracy, latency, and throughput are reported.

### Adapter purity and coverage gate

- Added `scripts/check_adapter_purity.py` (stdlib AST/source scan):
  - rejects NumPy/SciPy imports, names, attributes, dynamic imports, and
    forbidden binary protocol strings under `adapters/sympy/`;
  - verifies `adapters/sympy/adapter.py` advertises only `jsonl`;
  - validates every `adapters/*/manifest.json` schema, states, reasons,
    uniqueness, and 604-key coverage.
- Added `tests/adapter_purity_tests.py` (8 checks: healthy repo plus
  fixture rejection cases).
- Wired into `scripts/verify_gates.sh --static-only`, the CI workflow, and
  CMake/ctest as `adapter_purity_tests`. `ctest` now has 5 tests.

### Optional Infinit adapter

- Configured/built standalone with
  `cmake -S . -B build-adapters -DMB_BUILD_EXTERNAL_ADAPTERS=ON
  -DCMAKE_BUILD_TYPE=Release -DINFINIT_CORE_DIR=<external core>`.
- Plugin `build-adapters/adapters/infinit/mb_adapter_infinit.so` loads with
  `--engine-lib`; smoke run `ALG-0001` passed with engine `infinit 1.0.0`,
  bridge `1.0.0`, backend `calc=1`.
- Core binary `ldd` has no dependency on the external core; optional plugins
  are never linked into `mathematical_benchmark`.

### Phase 2.5/3/4 gates re-run after final edits

- Clean Release configure/build: passed.
- `ctest --test-dir build --output-on-failure`: **5/5 passed**
  (`unit_tests`, `pipeline_tests`, `exit_code_tests`,
  `phase3_script_tests`, `adapter_purity_tests`).
- `scripts/verify_gates.sh --static-only`: passed:
  - file sizes: 301 source files, 29 >600-line soft warnings, none >800;
  - metadata generator: 70 generated files deterministic/in sync;
  - license/spec: 322 source/doc files carry SPDX GPL-3.0-or-later;
  - neutrality greps: zero matches;
  - adapter purity: 26 Python files under `adapters/sympy/` clean, 3
    manifests cover 604 keys;
  - manifest sync and spec docs sync: passed.
- `scripts/verify_gates.sh --skip-static build/mathematical_benchmark`:
  passed registry golden (33,500 tests / 12 domains), determinism check,
  isolated report smoke (5 tests, 12 dataset files, 33,500 unique IDs), and
  scale budgets (full mock run ~4.5 s, peak RSS ~37.8 MB, report output
  ~170 MB, within all limits).
- Python files pass `py_compile`; all touched Python files pass
  `pyright` with 0 errors (project `pyrightconfig.json` adds the shared
  adapter paths for static analysis; LSP diagnostics clean after reload).
- `git diff --check` is clean.
- Repository reports/datasets were not refreshed/applied.

## 3. Changed and New Files

Modified tracked files:

- `.github/workflows/ci.yml` — explicit adapter purity gate step.
- `CMakeLists.txt` — `adapter_purity_tests` ctest target.
- `HANDOFF.md` — final Phase 4 state.
- `adapters/python_scipy/adapter.py`,
  `adapters/python_scipy/adapter_scipy_linalg.py`,
  `adapters/python_scipy/manifest.json`.
- `adapters/sympy/adapter.py`,
  `adapters/sympy/adapter_discrete_dispatch.py`,
  `adapters/sympy/adapter_pde.py`,
  `adapters/sympy/manifest.json`.
- `scripts/check_license_spec.py` — ignore the `build-adapters/` build dir.
- `scripts/verify_gates.sh` — invoke the adapter purity gate.

New untracked files:

- `adapters/sympy/numeric_linalg.py`
- `adapters/sympy/adapter_linalg_suite.py`
- `adapters/sympy/adapter_ode.py`
- `adapters/sympy/adapter_ode_ext.py`
- `adapters/sympy/adapter_ode_numeric.py`
- `adapters/sympy/adapter_ode_symbolic.py`
- `adapters/python_scipy/adapter_scipy_linalg_suite.py`
- `scripts/check_adapter_purity.py`
- `tests/adapter_purity_tests.py`
- `pyrightconfig.json` (static analysis path config; JSON is outside the
  source license/line-count gates).

## 4. Remaining / CI-Authoritative Items

- `clang-tidy`, CodeQL, and full sanitizer runs remain CI-authoritative.
- Optional further work if requested: apply the staged full reports/datasets
  into the repository via `scripts/refresh_reports.sh ... --apply`, or commit
  the working tree.

## 5. Useful Commands

```bash
# Static gates (includes adapter purity)
bash scripts/verify_gates.sh --static-only

# Build + ctest + binary/scale gates
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j2
ctest --test-dir build --output-on-failure
bash scripts/verify_gates.sh --skip-static build/mathematical_benchmark

# Stage a full engine run without modifying repository artifacts
scripts/refresh_reports.sh --engine python_scipy \
  --cmd "python3 adapters/python_scipy/adapter.py" \
  --manifest adapters/python_scipy/manifest.json \
  --stage-dir <staging-dir-outside-repo>

# Optional external adapter build
cmake -S . -B build-adapters -DMB_BUILD_EXTERNAL_ADAPTERS=ON \
  -DCMAKE_BUILD_TYPE=Release \
  -DINFINIT_CORE_DIR=<external-core-tree>
cmake --build build-adapters -j2

# Type-check the touched adapter Python modules
pyright adapters/sympy/adapter_ode.py adapters/sympy/adapter_ode_ext.py \
  adapters/sympy/adapter_ode_numeric.py adapters/sympy/adapter_ode_symbolic.py \
  adapters/sympy/adapter_linalg_suite.py adapters/sympy/numeric_linalg.py \
  adapters/python_scipy/adapter_scipy_linalg.py \
  adapters/python_scipy/adapter_scipy_linalg_suite.py
```
