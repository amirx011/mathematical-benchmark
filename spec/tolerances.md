<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# Tolerances

Version 1 tolerance classes are listed in `tolerances.json`.

Each contract carries explicit `abs_tol` and `rel_tol` values. When a numeric
comparator is invoked with both zero, the comparator defaults to
`abs_tol = 1e-9`, `rel_tol = 1e-8`. Exact comparators (`exact`,
`exact_int`, `exact_rational`, `discrete_exact`, `exact_string`,
`bool_exact`) never apply tolerance.

- Comparison accepts an element when
  `|expected - actual| <= abs_tol + rel_tol * max(|expected|, |actual|)`.
- Structured `__set__` and `__multiset__` matching pairs elements using the
  same tolerance.
- Symbolic sample comparators evaluate both expressions at generated sample
  points and apply the configured tolerance.
- Adapters must clamp precision requests (for example decimal digit counts) to
  a bounded range and must not pre-round canonical numeric output beyond the
  tolerance class requested by the contract.

## Extended tolerance classes

Additive tolerance classes introduced for expanded domains:

- `statistics`: `abs = 1e-7`, `rel = 1e-7` for densities, moments, test
  statistics, p-values, and regression coefficients.
- `numeric_iterative`: `abs = 1e-6`, `rel = 1e-6` for iterative root finders,
  linear solvers, interpolation, and optimization.
- `pde_grid`: `abs = 1e-2`, `rel = 1e-2` for grid-discretized PDEs and
  truncated Fourier series.
- `adversarial_high_precision`: `abs = 1e-12`, `rel = 1e-12` for conditioning
  and cancellation probes.

Comparators `distribution_summary`, `vector_calculus`, `eigen_spectrum`,
`special_function`, `contour_series`, and `tensor_tol` honor the contract's
explicit `abs_tol`/`rel_tol`; when both are zero they use the standard numeric
default (`abs_tol = 1e-9`, `rel_tol = 1e-8`) except exact categorical fields
(decisions, names, booleans), which require canonical equality. Generic
structured comparators still do not apply tolerance to exact comparators.

<!-- BEGIN SPEC CATALOG -->
## Complete tolerance catalog

| Tolerance | Abs | Rel | Description |
| --- | --- | --- | --- |
| `exact` | 0.0 | 0.0 | No numeric approximation. |
| `strict` | 1e-12 | 1e-12 | Exact rational/float identities. |
| `numeric_standard` | 1e-09 | 1e-08 | Default numeric comparison when tolerances are omitted for numeric comparators. |
| `numeric_tight` | 1e-09 | 1e-08 | Tight numeric checks. |
| `numeric_moderate` | 1e-06 | 1e-06 | Moderate numeric checks. |
| `numeric_coarse` | 1e-05 | 1e-05 | Coarse numeric checks for iterative or sampled results. |
| `ode_numeric` | 0.0001 | 0.001 | ODE numerical integration checks. |
| `statistics` | 1e-07 | 1e-07 | Probability, moments, test statistics, and regression coefficients. |
| `numeric_iterative` | 1e-06 | 1e-06 | Iterative numerical methods (roots, linear solvers, optimization). |
| `pde_grid` | 0.01 | 0.01 | Grid-based numerical PDE and Fourier series comparisons. |
| `adversarial_high_precision` | 1e-12 | 1e-12 | High-precision adversarial and conditioning probes. |
<!-- END SPEC CATALOG -->
