---
name: mathematical-benchmark-contracts
description: Engineering contracts, architectural invariants, build/run commands, domain-expansion rules, adapter honesty policy, and CI quality gates for Mathematical Benchmark. Read before modifying any code, suites, spec, reports, or adapters.
---

<!-- SPDX-License-Identifier: GPL-3.0-or-later -->

# Mathematical Benchmark — Engineering Contracts & Agent Skill

Follow every rule in this document when modifying the harness, adding mathematical domains/tests, updating `spec/`, building/maintaining adapters, or touching CI.

---

## 1. Core Identity & Hard Invariants

- **Project identity:** Project/display name is **Mathematical Benchmark**; CMake project and main executable target are `mathematical_benchmark`; release binary is `build/mathematical_benchmark`; sanitizer binary is `build/sanitize/mathematical_benchmark`.
- **License & SPDX:** Project license is `GPL-3.0-or-later`. Every source, header, script, build, CI, and Markdown file must begin with `SPDX-License-Identifier: GPL-3.0-or-later`. Every JSON file under `spec/` must include `"license": "GPL-3.0-or-later"`.
- **`infinit` naming boundary:** The engine identifier `infinit`, directory `adapters/infinit/`, and optional plugin variables such as `INFINIT_CORE_DIR` are engine/adapter names, not project branding. Keep them confined to `adapters/infinit/`.
- **Zero Engine Coupling in Core:** Never introduce engine-specific headers, libraries, build options, wire formats, or conditionals into `src/`, `include/`, `spec/`, `suites/`, `reports/`, `CMakeLists.txt`, `Makefile`, `scripts/`, `.github/`, or `README.md`.
- **Isolated Core Build:** The default build (`cmake -S . -B build`) and `ctest` (`unit_tests`, `pipeline_tests`, `exit_code_tests`) must compile and pass with **no** external math engine checkout and **no** Python CAS libraries installed. Native engines load only through `--engine-lib`; subprocess engines only through `--cmd`.
- **External Repo Boundary:** Never modify files outside this repository (in particular, never touch `../infinit`).
- **No Hand-Edited Artifacts:** Never hand-edit generated reports (`reports/results.*`, `reports/summary.*`, `reports/VERIFICATION_REPORT.*`) or `datasets/*.json` unless explicitly asked. Always regenerate them with `mathematical_benchmark`. Use `--no-report` for filtered exploratory runs.
- **No Machine-Local Paths:** Never commit personal paths (`/home/<user>/...`, `/tmp/opencode/...`) into scripts, workflows, docs, or skill/handoff files. Parameterize tool paths via environment variables (`CI_TOOLS_DIR`, `MB_CACHE_DIR`, `CODEQL_BIN`).
- **Editing & transfers:** Use native edit/write tools rather than shell heredocs for file edits. Never download/upload external data (packages, models, assets, reports, builds) without explicit owner approval.

---

## 2. Corpus Preservation & Domain Expansion Rules

- **Preserve the corpus:** The registered corpus must stay at exactly **3,500 tests**:
  - algebra: 1000 (`ALG-*`, `ALG-0001..1000`)
  - ODE: 1000 (`ODE-*`, `ODE-0001..1000`)
  - geometry: 500 (`GEO-*`, `GEO-0001..0500`)
  - linear algebra: 1000 (`LA-*`, `LA-0001..1000`)
  Never delete, renumber, or weaken existing tests. Deterministic inputs controlled by `--seed` must remain reproducible.
- **Extensible IDs & Domains:**
  - Test IDs must match `^[A-Z][A-Z0-9_]*-[0-9]+$` (do not lock schemas to 4-digit suffixes or 4 hardcoded domains).
  - New domains use lowercase `snake_case` names (e.g., `probability`, `transforms`, `multivariable_calculus`, `special_functions`, `discrete_math`, `pde`) and a unique uppercase ID prefix.
- **Lazy Registration & Incremental Builds:**
  - Register every test family via `harness::lazy_loop(...)` so `--list` and filtered runs stay constant in memory and startup time.
  - Give each new domain its own split dependency header (`include/<domain>_deps.hpp`) and CMake object library (`mb_add_suite_domain(mb_suites_<domain> ...)`) to avoid recompiling unrelated heavy headers and to prevent OOM on low-RAM machines.
  - Assign accurate cost classes (`micro`, `standard`, `heavy`, `stress`) and regenerate `src/test_metadata.cpp`.
- **Manifest Synchronization on Every Addition:** Whenever a new capability key is added, add an explicit entry for it in **every** `adapters/*/manifest.json` (using `NOT_EXPOSED` with a clear reason for adapters that do not yet support it) so `verify_reports.py` never hits `NOT_IMPLEMENTED`.

---

## 3. Canonical Specification & Anti-Bias Design (`spec/` & `suites/`)

- **Suites Describe Math Only:** Suites emit only canonical `ProblemSpec` (`operation` + math `params`) and `OracleSpec` (`expected_json`, `comparator`, tolerances, structural flags).
  - Mandatory suite invariant (must return 0 matches):
    ```bash
    grep -rn "infinit_core\|linalg_\|geom_\|calc:" suites/
    ```
- **Atomic, Engine-Neutral Operations (No Workbench Bias):**
  - Model operations as universal mathematical primitives (e.g., `ode.ivp`, `pde.solve`, `geom.circumcenter`, `prob.cdf`, `transform.laplace`), **never** as application-specific UI workbenches or named textbook topics (never `ode.cooling`, `ode.circuit`, `geom.triangle_centers`).
  - Tag every operation in `spec/operations.json` with `"profile": "core"` or `"profile": "extended"` so `compare_report.py` reports Core vs. Extended coverage fairly.
- **Structured Outputs Over Prose:**
  - Emit structured JSON `fields` in expected contracts rather than engine-formatted prose strings.
  - Use `{"__set__": [...]}` for unordered unique sets and `{"__multiset__": [...]}` for unordered multisets with multiplicity (e.g., polynomial roots).
- **Independent Oracles Only:**
  - Expected values must come from closed-form analytic identities, invariants, or independent C++ libraries (`Eigen`, `GMP/GMPXX`, `MPFR`, `Boost`, `GSL`).
  - Never use an engine under test as the oracle for its own contracts.
- **Spec Versioning:**
  - Document every new operation, input field, output field, comparator, and tolerance in `spec/*.json` and its paired `spec/*.md`.
  - Any breaking change to an existing operation, parameter name, output shape, or comparator semantics must increment `spec_version` in `spec/version.json` and align `TestCase::spec_version` (invalidating stale `id|seed|spec_version` oracle cache entries).
- **No Design in a Vacuum:** Every new comparator or contract shape must add unit checks in `tests/unit_tests.cpp` and recorded-response grading tests in `tests/pipeline_tests.cpp` covering `pass`, `wrong engine answer`, malformed output, and `not supported`.

---

## 4. Engine Integration, Adapter Honesty & Manifest Discipline

- **Two Uniform Integration Paths Only:**
  1. **Subprocess Adapter (`--engine <id> --cmd "<cmd>"`):** Persistent worker speaking newline-delimited JSON on `stdin`/`stdout` (logs/diagnostics to `stderr` only), with optional `MBB1` binary/CSR frames negotiated during `engine.info` handshake.
  2. **Native C++ Plugin (`--engine <id> --engine-lib <path.so>`):** Standalone `MODULE` shared library exporting `mb_create_engine()` (and optional `mb_destroy_engine()`), gated behind `-DMB_BUILD_EXTERNAL_ADAPTERS=ON` and **never** linked into `mathematical_benchmark`.
- **All Translation Lives in Adapters:** All engine-specific route/topic translation belongs in `adapters/<engine>/`; external engines implement the canonical `IMathEngine` contract.
- **No Adapter-Side Fallbacks or Hidden Solvers:**
  - Adapters are strictly translation layers between canonical `ProblemSpec`/`fields` and the engine's native API.
  - Never implement fallback mathematical solvers inside an adapter to mask engine gaps or errors.
- **Library-Purity Honesty:**
  - An adapter named for a single library (e.g., `sympy`) must evaluate **that library's own APIs**. Do not silently delegate its computations to a different library (e.g., NumPy/SciPy/LAPACK) under a pure-library engine ID.
  - Multi-library stacks must live under their own explicit adapter name (e.g., `python_scipy`).
- **Adapter Owns Native Envelope Validation:**
  - `src/runner.cpp` validates only the canonical `EngineResponse` contract (`Status::Ok`, JSON object `normalized_answer`, empty `error_code`/`diagnostic_code`, and optional `closed_form`/`numeric_only`/`explicit_solution`).
  - Any engine-specific envelope flags (`ok`, `verified`, `checks`, etc.) must be checked inside the adapter itself and mapped to `Status::Rejected` or `Status::RuntimeError`.
- **Honest Capability Manifests (`adapters/<engine>/manifest.json`):**
  - Each engine manifest must cover all **269 capability keys** as `SUPPORTED` or `NOT_EXPOSED` (with a specific reason).
  - Never remove tests merely because an engine does not support them; report them as `not supported` with reviewed manifest state `NOT_EXPOSED`.
  - Do not mark a capability `NOT_EXPOSED` merely because some test cases fail or time out when the engine genuinely exposes that mathematical API — mark it `SUPPORTED` so accuracy reflects reality.
  - Both `NOT_IMPLEMENTED` (missing key) and `SUPPORTED_LIVE` (unexpected valid answer from a `NOT_EXPOSED` key) are stale-manifest errors that must fail `reports/verify_reports.py`.

---

## 5. Reporting Schema, Exit Codes & Freshness

- **Canonical Report Naming:**
  - Per-test records use `engine_*` fields (`engine_backend`, `engine_route`, `engine_status`, `engine_request`, `engine_result`, `engine_evidence`, `engine_capability_state`, `engine_expected`, `engine_answer`, `engine_compare_kind`, `engine_compare_detail`, `engine_failure_kind`) and status `"wrong engine answer"`. Never reintroduce legacy `core_*` field names.
  - Per-engine files: `reports/results.<engine>.{jsonl,json,csv}`, `reports/summary.<engine>.json`, `reports/VERIFICATION_REPORT.<engine>.md`.
  - Shared schema: `reports/results.schema.json`.
  - Datasets: `datasets/{algebra,ode,geometry,linear_algebra}_tests.json`.
  - Unsuffixed aliases (`results.json`, `results.csv`, `VERIFICATION_REPORT.md`) are emitted **only** when `--write-alias` is explicitly passed.
  - Keep `reports/results.schema.json` typed and extensible (general ID pattern, general string `domain`, typed rollup properties).
- **Exit-Code Policy:**
  - `0`: Only `pass` and/or `not supported`.
  - `1`: Any `wrong engine answer`, `FAIL`, `ERROR`, `TIMEOUT`, `INVALID_TEST`, `Crash`, or `OOM`. Scripts tolerate `1` for recorded wrong answers.
  - `2`: Invalid CLI arguments, zero selected tests, or I/O/report-write failure (must not overwrite existing reports/datasets).
  - `86` / `87`: ASan/LSan or UBSan sanitizer failure; scripts treat `>= 2` as fatal.
- **Report Verification & Freshness:**
  - `reports/verify_reports.py` checks schema, status counts, JSONL/JSON/CSV/Markdown consistency, shared run metadata, stale manifest states, and artifact freshness relative to the binary. Pass `--binary` when using a custom build location.
  - A custom `--root` without `datasets/` (for example the isolated sanitizer output tree) skips only dataset consistency validation; the canonical root still requires all datasets.
  - Regenerate `build/`, `datasets/`, and `reports/results.<engine>.*` with the harness before relying on them; do not edit them by hand.

---

## 6. Mandatory Verification & Quality Gates

Run commands from the repository root. Run heavy gates **sequentially** on low-RAM machines (`JOBS=2`; `CODEQL_RAM=4096 JOBS=1` for CodeQL). GitHub Actions (`.github/workflows/ci.yml`) is the authoritative environment.

1. **Core build & tests (must succeed without external engines):**
   ```bash
   cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
   cmake --build build -j2
   ctest --test-dir build --output-on-failure
   ```
2. **Engine-neutrality & schema audits:**
   ```bash
   grep -rni "infinit" src/ include/ spec/ suites/ reports/verify_reports.py reports/compare_report.py reports/results.schema.json CMakeLists.txt Makefile scripts/ .github/ README.md
   grep -rn "infinit_core\|linalg_\|geom_\|calc:" suites/
   grep -rnE "legacy_native|req_calc|req_topic|req_ode|canonical_topic_operation|core_backend|core_route|wrong core answer" src/ include/ reports/
   ```
   All three commands must return **zero** matches.
3. **Static analysis (`clang-tidy`, compatible with clang-tidy 18):**
   ```bash
   PATH="${CI_TOOLS_DIR:-$HOME/.cache/mathematical-benchmark}/toolroot/usr/bin:$PATH" \
   run-clang-tidy -p build/tidy -j 2 -quiet \
     -warnings-as-errors='bugprone-*,clang-analyzer-*' \
     '^(.*/)?(src|suites)/'
   ```
   `.clang-tidy` documents the five noisy third-party analyzer suppressions (`StackAddressEscape`, `ArrayBound`, `UndefReturn`, `UnixAPI`, `unix.Malloc`). Keep `bugprone-*` and remaining `clang-analyzer-*` checks as error gates.
4. **Sanitizers (ASan + UBSan):**
   ```bash
   bash scripts/ci_sanitizers.sh
   ```
   The script rebuilds `build/sanitize` cleanly, writes isolated reports to `build/sanitize-out`, and uses `build/.sanitize.lock` (override with `SANITIZE_LOCK_FILE`). A busy lock exits `2`.
5. **CodeQL (C++ & Python SARIF error gate):**
   ```bash
   CODEQL_RAM=4096 JOBS=1 bash scripts/run_codeql.sh
   python3 scripts/check_sarif.py reports/codeql-cpp.sarif reports/codeql-python.sarif
   ```
   Run CodeQL sequentially, never alongside sanitizer or full benchmarks on low-memory machines. The gate fails on any SARIF `error`-level finding. In GitHub Actions, `analyze` writes `reports/codeql-<language>/<language>.sarif`.
6. **Report & capability matrix validation (after any binary/suite change):**
   ```bash
   python3 reports/verify_reports.py --engine sympy --root . --binary build/mathematical_benchmark
   python3 scripts/build_capability_matrix.py --engine sympy --output build/capability_matrix.sympy.json
   ```
7. **GitHub Actions CI (`ci.yml`):** Five jobs run on `ubuntu-24.04`:
   - Release build, `ctest`, and SymPy verification
   - `clang-tidy` static analysis
   - ASan + UBSan verification
   - CodeQL (C++) and CodeQL (Python) matrix

   Each job uploads its reports, logs, and SARIF files as workflow artifacts.

---

## 7. Build, Run & Operational Commands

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

Optional external adapters are never linked into `mathematical_benchmark`. See `DESIGN.md` for architecture; current verified status and CI results live in `docs/skills/mathematical_benchmark_handoff_skill.md`.
