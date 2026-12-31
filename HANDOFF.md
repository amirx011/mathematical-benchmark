<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# HANDOFF — Phase 4 In Progress (30k Roadmap)

## 1. Current State & Scope

- **Branch / worktree:** `feat/30k-integration-roadmap`, based on `e84720b`.
  All Phase 0–4 work is **uncommitted**. Do not commit unless asked.
- **Phase status:**
  - Phase 0–3: **complete and previously verified**.
  - Phase 4: **in progress, not final-verified**.
  - This handoff was written when stopping work to resume in a fresh
    session; no further Phase 4 fixes were applied while writing it.
- **Phase 4 objective:** honest multi-engine evaluation across the
  33,500-test corpus while preserving adapter-library purity, manifest
  honesty, and repository report/dataset integrity.
- **Hard constraints:**
  - Every `.hpp`, `.cpp`, `.py`, `.sh` under `include/`, `src/`, `suites/`,
    `tests/`, `scripts/`, `adapters/` must stay `<=800` lines (warn `>600`,
    fail `>800`), including generated code.
  - Generated metadata/test code is deterministic, order-preserving generator
    output and must never be hand-edited.
  - Preserve IDs/counts/registration order/metadata order/mappings/
    `spec_version`/comparators/status strings/seed determinism/linkage; no
    arbitrary slicing, unity builds, or forwarding headers hiding monoliths.
  - Preserve uncommitted Phase 0–3 and Phase 4 work; **do not modify
    `../infinit`**; keep SPDX `GPL-3.0-or-later` on all files.
  - Never hand-edit generated reports, datasets, or capability matrices;
    refresh only through the harness or `scripts/refresh_reports.sh`.
  - Repository `reports/` and `datasets/*_tests.json` remain the prior
    baseline 3,500-test SymPy artifacts unless explicitly refreshed.
  - **Adapter purity:** `adapters/sympy/` must use only SymPy/stdlib APIs and
    contain no NumPy/SciPy imports or logic. NumPy/SciPy logic lives only in
    `adapters/python_scipy/` (or other separately named adapters).
  - **Adapter honesty:** no hidden fallback solvers, no fake results;
    implementations are honest translation/evaluation of the named engine.
  - **Manifest honesty:** every manifest covers all 604 capability keys; no
    `NOT_IMPLEMENTED`; do not mark a genuinely exposed API `NOT_EXPOSED`
    merely because tests fail; `SUPPORTED_LIVE`/`NOT_IMPLEMENTED` are fatal
    verifier errors. Promote a capability once the underlying API is
    genuinely implemented, even if tests still fail.
  - Use native edit/write tools rather than shell heredocs. Use
    `blood-browser` if web access is ever needed. Final user report in Persian.

## 2. Completed Work (Phase 0–3, Condensed)

- Canonical `spec/` catalog, independent comparators, 184-record corpus
  (`datasets/corpus/*.jsonl`), 33,500 tests across 12 domains, and
  `tests/golden/registry.tsv`.
- Phase 2.5 modularity: generation of 67 metadata chunks + header/CMake list +
  extension category table via `scripts/gen_test_metadata.py`; all source/
  adapter files split to satisfy the 800-line ceiling.
- Phase 3 scale/governance: `check_scale_budgets.py`, strict
  `reports/verify_reports.py` (`--expected-registry`,
  `--forbid-local-failures`, `--strict-run-id`, oracle provenance),
  deterministic `build_capability_matrix.py`, staged `refresh_reports.sh`,
  sanitizer/SARIF hardening, and wiring into `verify_gates.sh`, `build.sh`,
  `ci_release_verify.sh`, `Makefile`, `run_tests.sh`, CI.
- Last verified Phase 3 state: clean Release build, `ctest` 4/4, static gates,
  registry golden (33,500/12 domains), deterministic seed, isolated report
  smoke, full isolated 33,500-test mock scale run, and staged refresh all
  passed. `ctest` tests: `unit_tests`, `pipeline_tests`, `exit_code_tests`,
  `phase3_script_tests`.

## 3. Completed Phase 4 Work So Far

### 3.1 Adapter split and purity

- `adapters/sympy/` is now the pure SymPy adapter (SymPy/stdlib only).
  It advertises only the `jsonl` protocol; binary frame/CSR support is off
  because binary codecs are owned by `python_scipy`.
- New `adapters/python_scipy/` implements a separate adapter with its own
  manifest and protocol:
  - `adapter_protocol.py`: protocol/manifest/binary transport
    (`jsonl`, `binary_frame_v1`, `csr_v1`, MBB1 binary codec).
  - `adapter.py`: dispatch/protocol; loads pure shared modules by appending
    `adapters/sympy` to `sys.path` and shadows selected handlers with
    NumPy/SciPy implementations.
  - `adapter_scipy_linalg.py`: SciPy/NumPy linalg overrides.
  - `adapter_scipy_stats.py`, `adapter_scipy_numerical.py`: SciPy statistics
    and numerical handlers.
- Shared pure modules under `adapters/sympy/`: `adapter_math.py` (expression/
  number/matrix conversion, binary/array-like handling by duck typing without
  NumPy/SciPy imports), `adapter_calc.py`, `adapter_calc_solve.py`,
  `adapter_complex_analysis.py`, `adapter_adversarial.py`,
  `adapter_algebra.py`, `adapter_analysis.py`, `adapter_calculus.py`,
  `adapter_discrete.py`, `adapter_discrete_dispatch.py`,
  `adapter_geometry_custom.py`, `adapter_geometry_diff.py`,
  `adapter_geometry_ext.py`, `adapter_linalg.py`, `adapter_linalg_ext.py`,
  `adapter_mvc.py`, `adapter_pde.py`, `adapter_quaternion.py`,
  `adapter_protocol.py`.
- File-size note: `adapter_discrete.py` is 783 lines, `adapter_calc.py` 732,
  `adapter_geometry_custom.py` 703, `adapter_geometry_ext.py` 674,
  `adapter_linalg.py` 641, `python_scipy/adapter_scipy_linalg.py` 644,
  `python_scipy/adapter_scipy_numerical.py` 710. New helpers must go into
  new modules to stay under 800.
- **No NumPy/SciPy imports under `adapters/sympy/`** (verify before final).

### 3.2 Manifests and tooling

- Last observed manifest state (all 604 capability keys, zero
  `NOT_IMPLEMENTED`):
  - `adapters/sympy/manifest.json`: `SUPPORTED=441`, `NOT_EXPOSED=163`
  - `adapters/python_scipy/manifest.json`: `SUPPORTED=482`,
    `NOT_EXPOSED=122`
  - `adapters/infinit/manifest.json`: `SUPPORTED=266`,
    `NOT_EXPOSED=338`
- `scripts/sync_manifests.py` scans `adapters/*/manifest.json`, requires
  `schema_version="2"`, states `{SUPPORTED, NOT_EXPOSED}`, non-empty reasons
  `>=12` chars (no TODO/TBD), and all capability keys.
- `<temp-work-dir>/update_manifest.py <engine>` imports the adapter handler map
  and reads `<temp-work-dir>/probe-all/reports/results.probe.jsonl` (33,500
  probe rows) to promote capabilities whose observed operations are all
  handled. **Re-run after adding handlers**, because adapters gate dispatch
  on `MANIFEST_STATES` and will otherwise reject new capabilities.
- `scripts/ci_release_verify.sh` and `scripts/refresh_reports.sh` discover
  `adapters/$engine/adapter.py`. CI currently uses `MB_ENGINE: sympy` with
  `sympy==1.14.0 numpy scipy jsonschema`.
- `executor.cpp` hardcodes `python3 adapters/sympy/adapter.py` only when
  `cfg.cmd` and `cfg.engine` are empty/sympy; for another engine pass
  `--cmd "python3 adapters/python_scipy/adapter.py"` (manifest defaults to
  `adapters/<engine>/manifest.json`).
- Adapter `RuntimeError`/`NotSupported` on a manifest-`SUPPORTED` capability
  are graded as `wrong engine answer` (`malformed_response`/
  `request_rejected_on_supported_capability`/`engine_runtime_error`), not
  local failures. `TIMEOUT`/`Crash`/`OOM` on supported capabilities remain
  forbidden local-failure statuses.

### 3.3 Domain results reached in Phase 4

Verified in isolated temp report dirs (no repo writes):

- `calculus`: SymPy **4,000/4,000** pass.
- `adversarial`: SymPy **1,500/1,500** pass.
- `discrete`: SymPy **2,500/2,500** pass.
- `multivariable_calculus`: SymPy **2,000/2,000** pass.
- `pde`: SymPy **1,500/1,500** pass.
- `complex_analysis`: SymPy **2,000/2,000** pass.
- `statistics`: `python_scipy` **2,000/2,000** pass.
- `numerical`: `python_scipy` **1,500/1,500** pass.
- `geometry`: **3,000/3,000** pass on both `sympy` and `python_scipy`
  (artifacts `<temp-work-dir>/gext5/reports/results.sympy.jsonl` and
  `<temp-work-dir>/gext5s/reports/results.python_scipy.jsonl`).
- `algebra`: after fixes, **4,200 pass / 300 not supported** (full algebra
  suite result verified after algebra suite changes; build succeeded).
  Fixed and verified: `ALG.factor`, `ALG.simplify`, `ALG.expand`,
  `ALG.linear_systems`, `ALG.multivariate_systems`,
  `ALG.roots_quadratic`, `ALG.roots_rational_radical_abs`, discrete
  NumberTheory/Sequences/Combinatorics/FiniteFields categories, and
  `MultivariateSystems.Resultant` (10/10).
- `ode`: only baseline results exist; **~4,475 not supported / 25 wrong**
  (includes `ODEExt.PDESeparation` wrong/timeouts). Genuine SymPy
  `dsolve`, `dsolve_system`, `pdsolve` work is still pending.
- `linear_algebra`: baseline `<temp-work-dir>/lafresh/reports/results.sympy.jsonl`
  (4,500 tests, generated after current adapter files) has the remaining
  failures listed in Section 4.
- `python_scipy` still lacks contract parity with the pure adapter for many
  linear algebra extensions/base cases; it must be mirrored after fixes.

## 4. Active Work: Linear Algebra Remaining Failures

Baseline file: `<temp-work-dir>/lafresh/reports/results.sympy.jsonl`
(generated after current adapter files, 4,500 rows).

### 4.1 Passing categories (do not regress)

All D1; D2 except D2.7; D3.2/D3.3/D3.5/D3.6; D4.2/D4.5/D4.6; D5;
D6.1–D6.3/D6.5/D6.6; D7.3–D7.6; D8; `LA.cholesky_pd`,
`LA.determinant`, `LA.higham_conditioning`, `LA.inverse`,
`LA.iterative_solve`, `LA.jordan_form`, `LA.least_squares`, `LA.low_rank`,
`LA.lu_decomposition`, `LA.markov_chains`, `LA.matrix_exponential`,
`LA.matrix_multiply`, `LA.matrix_power`, `LA.numeric_inverse`, `LA.rank`,
`LA.rref`, `LA.svd_decomposition`, `LA.sylvester_equation`, `LA.trace`,
`LA.transpose`, `NumericalLinearAlgebra.SparseIterative`,
`TensorAlgebra.HadamardKronecker`.

### 4.2 Remaining failing categories (pass/fail counts)

- `ComplexLinearAlgebra.Decompositions`: 22 pass / 13 wrong
  (`Q*T*Q^H != A` or missing comparator-required `Q,Z,S,T`).
- `ComplexLinearAlgebra.LinearSystems`: 10 pass / 15 TIMEOUT.
- `ComplexLinearAlgebra.MatrixFunctions`: 14 pass / 6 TIMEOUT.
- `D2.7_lu_factorization`: 7 pass / 3 wrong (`TypeError` in `int(perm)`).
- `D3.1_symmetric_eigen`: 11 pass / 4 TIMEOUT.
- `D3.4_spectral_functional_calculus`: 7 pass / 3 TIMEOUT.
- `D3.7_generalized_symmetric_eigen`: 0 pass / 15 wrong (cardinality
  mismatch).
- `D4.1_svd_reconstruction`: 11 pass / 1 wrong / 8 TIMEOUT.
- `D4.3_numerical_rank_svd`: 3 pass / 17 wrong (rank 3 vs expected 1/2).
- `D4.4_low_rank_approximation`: 7 pass / 8 wrong
  (`NonSquareMatrixError`).
- `D4.7_matrix_norms`: 17 pass / 8 wrong (non-JSON `Infinity`).
- `D6.4_gmp_number_theory`: 0 pass / 20 wrong (`NotSupported`).
- `D7.1_matrix_exponential`: 23 pass / 2 TIMEOUT.
- `D7.2_matrix_sqrt_log_power`: 14 pass / 6 TIMEOUT.
- `LA.complex_hermitian`: 12 pass / 48 wrong.
- `LA.diagonalization`: 0 pass / 60 wrong.
- `LA.eigen_transforms`: 0 pass / 50 wrong.
- `LA.generalized_eigen`: 0 pass / 60 wrong.
- `LA.gershgorin`: 0 pass / 50 wrong.
- `LA.gram_schmidt`: 0 pass / 60 wrong.
- `LA.iterative_eigen`: 0 pass / 100 wrong.
- `LA.linear_solve`: 22 pass / 128 wrong.
- `LA.lyapunov_equations`: 0 pass / 120 not supported.
- `LA.matrix_calculus`: 0 pass / 50 wrong.
- `LA.matrix_functions`: 20 pass / 40 wrong.
- `LA.matrix_norms`: 0 pass / 60 wrong.
- `LA.orthogonal_matrices`: 0 pass / 50 wrong.
- `LA.orthogonal_projection`: 0 pass / 60 wrong.
- `LA.preconditioning`: 0 pass / 60 wrong.
- `LA.qr_decomposition`: 0 pass / 100 wrong.
- `LA.regularization`: 0 pass / 40 wrong.
- `LA.schur_polar`: 0 pass / 60 wrong.
- `LA.sparse_solve`: 0 pass / 200 wrong.
- `LA.structured_matrices`: 17 pass / 33 wrong.
- `LA.symmetric_eigen`: 0 pass / 100 wrong.
- `LA.tensor_products`: 0 pass / 150 wrong.
- `MatrixAnalysis.JordanDefective`: 12 pass / 3 TIMEOUT.
- `MatrixEquations.SylvesterLyapunov`: 10 pass / 10 TIMEOUT.

### 4.3 Known contract/comparator facts and required fixes

Comparator/serialization facts:

- `fields`/`named_values` recursively require every expected key to exist and
  match; extra answer keys (including nested objects) are ignored. Expected
  objects can be satisfied via `ans["fields"]`, top-level answer, or named
  lookup through `collect_named`.
- `collect_named` collects shallow `fields` (one value per key), top-level
  `solution`/`canonical_result`/`result_expr`/`simplified_result`/
  `expression`/`value`/`result`, and parses `candidates` assignment strings.
  `lookup_expected_named` checks all stored values for a key.
- `answer_numbers` prioritizes `finite_solutions` if present. Avoid duplicate
  numeric containers for scalar/list expected values; for
  `real_multiset`/`numeric_set`/`eigenvalues` emit only the expected numeric
  list shape (e.g. `solution` list of 2 numbers, not both `solution` and
  `finite_solutions` pairs).
- Complex scalar serialization (`cval`): plain float when
  `abs(imag) <= 1e-12`, otherwise `[real, imag]`.
- Extension `LA.*` suites use comparator `fields` with `1e-7/1e-7`
  tolerances and expect exact Eigen/oracle field values, so match Eigen
  conventions/signs/ordering, not merely mathematically valid decompositions.
- Decomposition comparator (`src/compare/compare_invariant.cpp`):
  - `lu`: L lower + U upper + `P*A = L*U`.
  - `qr`: dimension/orthonormality/reconstruction checks.
  - `svd`: accepts full `(m×m, m×n, n×n)` or thin `(m×k, k×k, n×k)`;
    U/V orthogonal and reconstruction must hold.
  - `eigen`/`diagonalize`: P invertible, D diagonal, `A*P = P*D`.
  - `schur`: Q unitary, T upper triangular, `Q*T*Q^H = A`.
  - `polar`: U unitary, P Hermitian PSD, `U*P = A`.
  - `cholesky`: L lower positive diagonal, `L*L^H = A`.
  - `generalized_eigen`/`qz`: Q/Z unitary, S/T upper triangular,
    `Q*S*Z^H = A`, `Q*T*Z^H = B`.

Required implementation fixes (from baseline samples):

- **Numeric core helpers needed** (add pure Python module under
  `adapters/sympy/` within 800-line limit; no NumPy/SciPy): partial-pivot
  numeric LU with complex support, Eigen-exact Householder QR, fast
  full/thin SVD, symmetric/Hermitian Jacobi eig, generalized eig, Schur,
  polar via SVD, scaling-squaring/Padé matrix exp, SPD sqrt, near-identity
  log, numeric Jordan fast path, and banded/tridiagonal solve. All output
  must be JSON-safe/finite.
- `h_linalg_lu`: crashes on SymPy perm list (`int(idx)` TypeError on nested
  list); implement partial-pivot numeric LU (`P*A=L*U`), complex support.
  Extension expects `matrix=LU`, `value=det`. Base `D2.7` uses `linalg.lu`
  and expects `{"matrix": A, "op":"lu"}` plus invariant.
- `h_linalg_svd`: return valid full/thin dimensions for rank-deficient/
  rectangular matrices. Sample D4.1 `LA-0296` A `"1, 0; -3, 0"`; current thin
  SVD gives U 2×1/S 1×1/V 1×1 causing dimension error. D4.3 needs relative
  threshold dropping `sigma_3≈3.8e-9` (expected rank 2 with sigma_1=1.8,
  sigma_2=1.1). D4.4 rectangular 5×4 must support low-rank target field.
  D4.7 must omit/normalize non-finite values.
- `h_linalg_diagonalize`/`h_linalg_symmetric_eigen`: fast symmetric Jacobi
  eig for 4×4 D3.1 (currently timeout); return ascending eigenvalues,
  `trace`, `value=det(A)`, P/D satisfying `A*P=P*D`. Extension
  `LA.symmetric_eigen` expects `value=det(A)` (not `trace(A^2)/2.5`).
- `h_linalg_generalized_eigen`: D3.7 expects only a plain sorted real list
  (cardinality n); extension expects `eigenvalues` ascending, `trace`, and
  `value=max`. Complex Decompositions kind3 (`linalg.generalized_eigen` with
  `matrix_a=A, matrix_b=I`) expects fields `op=generalized_eigen`,
  `matrix=A`, `B=I`, complex pair eigenvalues plus comparator-required
  `Q,Z,S,T`.
- `h_linalg_orthogonal`: must return `matrix=Q^T`, `value=det(Q)`, `trace`;
  currently returns Q.
- `h_linalg_eigen_transforms`: extension sends `matrix_a=A`, `matrix_b=S`
  and expects `S^{-1} A S`, `trace`, `value=det(B)`. Base
  `D3.3_eigenvalue_transforms` still expects `A^2` with
  `complex_matrix_tol`.
- `h_linalg_matrix_calculus`: extension sends `matrix` and
  `kind=trace_square`, expects `matrix=2*A^T`, `value=trace(A^2)`,
  `trace=trace(grad)`. Sample A `[[1.5,-.5],[.25,3.0]]` expects matrix
  `[[3.0,0.5],[-1.0,6.0]]`, trace `9.0`, value `11.0`. Current code reads
  only `matrix_a`.
- `h_linalg_structured`: symmetric classification bug (sample `LA-4252` got
  general). Circulant extension passes `matrix`, not `first_row`; extension
  expects `classification=mode`, `trace`, `value=det`; sample symmetric
  `[[2,-.5,-.5],[-.5,2,-.5],[-.5,-.5,2]]` must classify symmetric.
- `h_linalg_preconditioning`: `matrix=diag(1/A_ii)`, `value=trace(D^-1 A)=n`,
  `condition_number=||A||_F * ||A^{-1}||_F` (Frobenius product, not
  D^-1 A 2-norm); current uses 2-norm and `M.trace()`.
- `h_linalg_regularization`: Tikhonov solution, `value=||x||`,
  `error=||(A^T A + aI)x - A^T b||` (~4e-16 normal-equation residual).
- `h_linalg_gershgorin`: `value=max row radius`, `trace=sum centers`,
  `distance=min center`; sample distance `1.5`, value `.75`. Current code
  emits distance `max(radii)` and lacks `value`.
- `h_linalg_projection`: extension params are vectors `a,b`, expects
  `value=a*(a·b)/(a·a)` and `distance=||b-proj||`; current requires `basis`.
- `h_linalg_tensor_ops`: extension kronecker/hadamard/outer expects
  `matrix=C`, `value=||C||_F`; base D7.4 expects named fields `K`, `tr(K)`.
  Current emits trace as `value` and lacks `outer`.
- `h_linalg_matrix_functions`: extension power (`operation=power`,
  `order=n`) expects `matrix=A^n`, `value=trace(A^order)`, `trace=trace(A)`.
  Fast numeric exp/sqrt/log needed for real/complex, including base D3.4
  plain matrix exp, D7.1 named `exp(A)`, D7.2 named `S`/`L`.
- `h_linalg_schur_polar`: extension no-operation case expects SVD polar
  (`matrix_q=U`, `matrix_p=P`, `value=det(Q)`) with `A=U*P`. Sample
  `[[1.5,-.5],[.25,3.0]]` gives Q `[[.9863939,-.164399],[.164399,.9863939]]`
  and P diag `[1.5206906,3.0413813]`. Complex schur operation expects
  `op=schur`, `matrix=A`, and Q/T satisfying `Q*T*Q^H=A`; current
  `_complex_schur` Qacc orientation/reconstruction is wrong.
- `h_linalg_solve`: force pure complex Gaussian for complex/large systems
  (complex 5×5 times out in symbolic `LUsolve`). Extension `LA.linear_solve`
  expects `value=sum(vals)`, `residual`, `solution`; sample expected value
  `0.0`.
- `h_linalg_matrix_equations`: symbolic Kronecker+LUsolve times out on
  complex 3×3; use vectorized pure complex Gaussian. Sylvester
  `A X + X B = C`; discrete Lyapunov solves `A X A^H - X = -Q` and emits
  field `X`; add continuous `h_linalg_lyapunov` for `linalg.lyapunov`
  solving `A P + P A^T = -Q` with `matrix=P`, `value=trace(P)`. Dispatch for
  `linalg.lyapunov` is currently missing in `adapter.py`. Extension
  `LA.lyapunov_equations` (`matrix_a=A`, `matrix_q=Q`) expects `matrix=P`,
  `value=trace(P)`.
- `h_linalg_jordan`: symbolic 4×4 complex repeated eigenvalue times out;
  fast numeric path detects λ=trace/n and geometric multiplicity 1 via
  nilpotent `A-λI`; `MatrixAnalysis.JordanDefective` expects Jordan block
  diagonal `-0.25+0.75i` and superdiagonal 1.
- `h_linalg_sparse_solve`: sample `LA-3382` is 64×64 tridiagonal COO
  (threshold >512 bytes) arriving as binary/array-like; avoid dense Gaussian
  creation. Expects `solution=x`, `error=||Ax-b||`, `value=||x||`, COO
  64×64 tridiagonal; current lacks `value` and uses dense Gauss.
- `D6.4_gmp_number_theory`/`discrete.gcd`: `h_discrete_extra` returns
  NotSupported; add raw integer result matching expected scalar (e.g. gcd
  `1`).
- `h_linalg_norm`: omit `cond_2` when non-finite (`smin > 1e-4*smax`
  threshold) so D4.7 never emits JSON `Infinity`; base `linalg.norm` expects
  `cond_2(A)`, `||A||_1`, `||A||_2`, `||A||_inf`. Extension `LA.matrix_norms`
  expects Frobenius `value=norm`, `norm=Frobenius`, `distance=max entry`
  (current base uses 2-norm).
- `h_linalg_iterative_eigen`: deterministic initial
  `v=[1, 0.25*(j%4)]` normalized, then exactly 200 steps `v=A*v` and
  normalize; `lam=v·A v`; no early stop. Source IDs `LA-3681..LA-3780` map
  `j=0..99` (`LA-3681` j=0 expected `[1,0]`; `LA-3682` j=1 diagonal expected
  `[2.076716e-83,1]`; other j produce repeated 4-cycle sign patterns).
  Verify against baseline rather than special-casing expected outputs.
- `h_linalg_gram_schmidt`: expected Eigen Householder QR Q columns, not
  row-normalized SymPy basis. Sample 3×2 `[[1,.6],[0,1],[1,-.4]]` expects Q
  `[[-.7071,-.4082],[0,-.8165],[-.7071,.4082]]` and
  `value=||Q.col(0)||`.
- `h_linalg_qr`: match Eigen Householder QR sign convention: for vector `x`,
  `beta=sqrt(|c0|^2+||tail||^2)`; if `real(c0)>=0`, negate `beta`;
  `essential=tail/(c0-beta)`; `tau=conj((beta-c0)/beta)`;
  `H=I-tau*v*v^H`; build Q from reverse Householders; R has negative leading
  diagonals; extension expects `trace=Q.trace()`, `matrix=R`. Current SymPy
  QR has positive diagonals/wrong trace.
- `h_linalg_complex_hermitian`: `a` param is imaginary off-diagonal magnitude;
  construct `H=[[matrix00, br+i*a],[br-i*a, matrix11]]`, then eigenvalues
  ascending, `trace`, `value=max`. Sample `LA-2872`:
  `matrix=[[2,.75],[.75,3]]`, `a=-.25` -> expected
  `[1.5645856533,3.4354143467]`.
- `ComplexLinearAlgebra.Decompositions`: kind3 as above; kind4
  `linalg.schur_polar` op `schur` expects `op=schur`, `matrix=A`, Q/T with
  `Q*T*Q^H=A`; kind5 `calc.complex_cholesky` expects
  `{op:cholesky,matrix:H}`; kind6 `linalg.low_rank` expects
  `{rank:r,approximation_error:0.0,S:I_r}`.
- `ComplexLinearAlgebra.MatrixFunctions`: exp expects field `exp(A)`; sqrt/
  log expect `S`/`L`; 4×4 complex paths timeout.
- `ComplexLinearAlgebra.LinearSystems`: 5×5 complex timeout from symbolic
  solve; use `_pure_gauss` for complex systems.
- `MatrixEquations.SylvesterLyapunov`: complex 3×3 timeout; vectorized pure
  complex solve; `method=lyapunov` is discrete
  `A X A^H - X = -Q`, expected field `X`.
- `python_scipy` parity: mirror all fixed contracts/fields/JSON-safe output
  in `adapters/python_scipy/adapter_scipy_linalg.py` (current `matrix_multiply`
  lacks value/trace, det format, inverse complex handling, norm fields,
  orthogonal transposition, generalized eigen eigenvalues, schur orientation,
  structured kinds, tensor norm/value, projection extension, matrix
  functions/equations/Jordan/iterative eigen, etc.). Use SciPy/NumPy only
  here; match Eigen conventions where suite expects them.

## 5. Remaining Phase 4 Work

1. **Linear algebra fixes** per Section 4.3 in pure adapter, then mirror in
   `python_scipy`; rerun LA domain on both engines in isolated temp dirs;
   inspect and iterate to zero avoidable failures/timeouts.
2. **ODE domain**: implement genuine SymPy handlers using `sympy.dsolve`,
   `sympy.dsolve` systems, `sympy.pdsolve`, and honest special-function
   handling per `suites/ode/` contracts; fix `ODEExt.PDESeparation` timeouts;
   rerun ODE on both engines; promote manifests honestly.
3. **Manifest promotion**: run `<temp-work-dir>/update_manifest.py sympy` and
   `python_scipy` after handlers (remember manifest gate precedes dispatch),
   re-check manifest sync, all 604 keys, no `NOT_IMPLEMENTED`.
4. **Adapter purity/coverage checks**: add script/check rejecting
   NumPy/SciPy imports/use under `adapters/sympy/`, manifest coverage/
   protocol smoke, and wire into `scripts/verify_gates.sh`/CI/ctest as
   appropriate while keeping neutrality greps clean.
5. **Optional Infinit plugin**: build with
   `cmake -S . -B build-adapters -DMB_BUILD_EXTERNAL_ADAPTERS=ON`; verify
   `adapters/infinit` plugin loading/evaluation; **never modify
   `../infinit`** (it has pre-existing unrelated modified/untracked files;
   `../infinit/core/build/lib/libodecore.so` exists locally).
6. **Final cross-engine verification/comparison**:
   - Static gates, Release build, `ctest`, scale/binary gates, adapter checks,
     `git diff --check`.
   - Stage full reports/datasets/matrix for each engine via
     `scripts/refresh_reports.sh --engine <engine>` without `--apply` first;
     apply only intentionally if requested/required for final artifacts.
   - Generate cross-engine comparison via `reports/compare_report.py`
     (Markdown/HTML/JSON) with core vs extended profile breakdown per domain.
   - Update `HANDOFF.md`/handoff docs with final scorecard/diffs and deliver
     Persian final report.
7. **Optional**: decide whether to commit accumulated Phase 0–4 changes; do
   not commit unless asked.

## 6. Repository Integrity & Generated Artifacts

- Repository `reports/` and `datasets/*_tests.json` still contain the prior
  baseline 3,500-test SymPy artifacts; they were not refreshed or
  hand-edited. Use `scripts/refresh_reports.sh` only (and `--apply` only when
  intentionally installing validated artifacts).
- Isolated evaluation/report directories used in this work live under
  `<temp-work-dir>/`:
  - `<temp-work-dir>/lafresh/` — latest LA 4,500 SymPy baseline
  - `<temp-work-dir>/gext5/`, `<temp-work-dir>/gext5s/` — geometry both engines
  - `<temp-work-dir>/probe-all/` — 33,500-row probe corpus used by manifest
    promotion
  - `<temp-work-dir>/update_manifest.py` — manifest promotion helper
  - other `<temp-work-dir>/` artifacts (`split_*`, etc.) from earlier work
- Local env versions: SymPy 1.14.0, NumPy 2.5.5, SciPy 1.18.1,
  mpmath 1.3.0, jsonschema 4.26.0.
- Build binary `./build/mathematical_benchmark` was last built successfully
  after the algebra suite changes. Adapter handler edits are Python-only and
  do not require binary rebuild unless suites/metadata/spec/C++ change.

## 7. Last Verified State vs. Unverified Work

- **Verified earlier:** Phase 0–3 clean build, ctest 4/4, all mandatory static
  and scale gates; algebra full result; geometry/full domains and SciPy
  statistics/numerical as listed in Section 3.3.
- **File-size gate:** last known passing (all listed adapter files under 800;
  re-run before final). No new files were added during this handoff update.
- **Not yet re-run after Phase 4 adapter work:** full static gates
  (file sizes/license/neutrality/manifest/spec), clean rebuild,
  `ctest`, full scale/determinism/isolated-report gates, adapter purity
  check (not yet added), full LA/ODE domain reruns, full cross-engine report
  refresh/comparison, optional Infinit plugin build/verification.
- **Blocked/locally unavailable:** `clang-tidy`/`run-clang-tidy`/CodeQL and
  full sanitizer rebuild remain CI-authoritative; local clang-tidy toolchain
  symlink target is absent and prior build/sanitize artifacts predate recent
  changes. Sanitizer `ctest` unit/pipeline smoke was last verified on an
  existing instrumented build.

## 8. Relevant Files / Commands

Adapters:
- `adapters/sympy/adapter.py` (dispatch; manifest gate; missing
  `linalg.lyapunov` wiring)
- `adapters/sympy/adapter_linalg.py` (main SymPy linalg handlers; all listed
  base/extension contract bugs)
- `adapters/sympy/adapter_linalg_ext.py` (extension linalg handlers)
- `adapters/sympy/adapter_discrete_dispatch.py` (`D6.4`/`discrete.gcd` gap)
- `adapters/sympy/adapter_math.py` (shared expression/number/matrix helpers:
  `parse_matrix_text`, `real_or_complex_matrix_json`, `matrix_has_complex`,
  `sx`, `split_top`, `complex_str`, duck-typed `_unwrap_array_like`)
- `adapters/sympy/adapter_geometry_{ext,custom,diff}.py`
- `adapters/sympy/adapter_{algebra,calc,calc_solve,calculus,complex_analysis,discrete,mvc,pde,quaternion,analysis,adversarial}.py`
- `adapters/python_scipy/{adapter.py,adapter_protocol.py,adapter_scipy_linalg.py,adapter_scipy_stats.py,adapter_scipy_numerical.py,manifest.json}`
- `adapters/sympy/manifest.json`, `adapters/infinit/manifest.json`
- `adapters/infinit/CMakeLists.txt`, `adapters/infinit/infinit_adapter.cpp`,
  `infinit_extract.cpp`, `infinit_internal.hpp`, `infinit_normalize.cpp`,
  `infinit_request.cpp`, `infinit_runtime.cpp` (modified/untracked from
  prior work; do not edit `../infinit`)

Suites/contracts:
- `suites/linear_algebra/linear_algebra_extensions_part1.cpp` (families 0–11
  contracts: `small_matrix`, `spd_matrix`, LU/QR/SVD/eigen/polar/etc.)
- `suites/linear_algebra/linear_algebra_extensions_part2.cpp` (families
  12–15 contracts: low_rank/regularization/higham/gershgorin/structured/
  markov/orthogonal/eigen_transforms/matrix_calculus)
- `suites/linear_algebra/linear_algebra_d1d2.cpp` (D1/D2 incl. D2.7)
- `suites/linear_algebra/linear_algebra_d3d4.cpp` (D3/D4)
- `suites/linear_algebra/linear_algebra_d5d6.cpp` (D5/D6 incl. D6.4)
- `suites/linear_algebra/linear_algebra_d7d8.cpp` (D7/D8)
- `suites/linear_algebra/linear_algebra_ext.cpp`,
  `linear_algebra_ext_part2.cpp` (complex systems/decompositions/matrix
  functions/Sylvester/Lyapunov/Jordan)
- `suites/linear_algebra/linear_algebra_extensions_helpers.hpp` (deterministic
  `small_matrix`/`spd_matrix`/`rref_local`)
- `suites/ode/` (ODE base/ext contracts)
- `src/compare/compare_invariant.cpp`,
  `src/compare/compare_public.cpp`, `src/compare/compare_exact.cpp`
- `src/metadata/extension_category_blocks.json`,
  `include/extension_category_tables.hpp`

Harness/scripts:
- `scripts/verify_gates.sh`, `scripts/build.sh`,
  `scripts/ci_release_verify.sh`, `scripts/refresh_reports.sh`,
  `scripts/check_file_sizes.py`, `scripts/gen_test_metadata.py`,
  `scripts/check_license_spec.py`, `scripts/check_neutrality.sh`,
  `scripts/sync_manifests.py`, `scripts/sync_spec_docs.py`,
  `scripts/check_registry_golden.py`, `scripts/check_determinism.py`,
  `scripts/check_isolated_report.py`, `scripts/check_scale_budgets.py`,
  `scripts/build_capability_matrix.py`, `scripts/check_sarif.py`
- `reports/verify_reports.py`, `reports/compare_report.py`
- `tests/golden/registry.tsv`
- `spec/*.json`, `spec/*.md`
- `datasets/corpus/*.jsonl`
- `docs/skills/mathematical_benchmark_engineering_contracts_skill.md`
- `HANDOFF.md` (this file)

Useful commands (use isolated temp dirs for evaluations; never write report
artifacts into repo accidentally):

```bash
# Domain rerun via direct harness invocation (adjust profile/domain filters
# to whatever the binary supports; keep --out/root in <temp-work-dir>/...)
./build/mathematical_benchmark ...

# Manifest promotion (after adding handlers)
python3 <temp-work-dir>/update_manifest.py sympy
python3 <temp-work-dir>/update_manifest.py python_scipy

# Strict verification / matrix / staging (never hand-edit outputs)
python3 reports/verify_reports.py --root <temp> --engine sympy ...
python3 scripts/build_capability_matrix.py ...
bash scripts/refresh_reports.sh --engine sympy        # stage + verify only
bash scripts/refresh_reports.sh --engine sympy --apply # install intentionally

# Optional external plugin build
cmake -S . -B build-adapters -DMB_BUILD_EXTERNAL_ADAPTERS=ON
cmake --build build-adapters -j2
```

## 9. Resume Checklist (Next Session)

1. Read `AGENTS.md`, `HANDOFF.md`, and `docs/skills/` completely first.
2. Confirm no unintended changes under `../infinit` and preserve all
   uncommitted work.
3. Add pure numeric linear algebra helper module(s) within line limits (no
   NumPy/SciPy in `adapters/sympy/`), fix LA handlers/contracts per Section 4,
   mirror in `python_scipy`, rerun LA baseline into a fresh temp dir, iterate.
4. Implement genuine ODE/`dsolve`/`dsolve_system`/`pdsolve` handlers and fix
   PDE separation timeouts; rerun ODE.
5. Promote manifests honestly; add purity/coverage checks; wire gates.
6. Build/verify optional Infinit adapter with external adapters flag.
7. Run all static/build/ctest/scale/determinism/report gates; stage and
   verify full multi-engine reports/datasets/matrix; generate cross-engine
   comparison; update handoff and deliver Persian final report.
