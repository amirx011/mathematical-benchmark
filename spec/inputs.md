<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# Canonical Inputs

Version 1 parameter fields are catalogued in `inputs.json`. Parameter names are
mathematical and engine-agnostic. Adapters translate them to their native wire
keys internally.

## General rules

- All `ProblemSpec.params` are JSON objects. Numeric scalars are JSON numbers;
  symbolic expressions and ODE/PDE text are strings.
- Matrices are JSON 2D arrays (row-major), vectors are JSON arrays, points are
  `[x, y]` or `[x, y, z]` arrays, and polygons/vertex lists are arrays of
  points.
- `ode.ivp` carries the explicit `equation`, `unknown`, `variable`,
  `parameters`, `initial_conditions`, and evaluation point `at`. It does not
  encode a domain-specific model name; adapters recognize equivalent model
  parameters internally when needed.
- `ode.series_solution` carries the explicit linear ODE coefficients
  `p`, `q`, series length `terms`, and expansion point `x0`.
- `ode.numerical_convergence` carries the explicit problem `f`, `exact`,
  initial data `x0`, `y0`, step `h`, count `n`, and integrator `method`.
- `pde.solve` carries the canonical `equation`, initial/boundary data,
  coefficient `parameters`, spatial domains, evaluation point/time, and
  truncation count `terms`.
- `calc.*` requests carry `expression` and may include `action`, `var`,
  `point`, `direction`, or bounds. Symbolic adapters must return structural
  results usable for equivalence/residual verification, not merely echo the
  input expression.
- Geometry inputs contain only fields used by the stated problem; suites must
  not include padding or placeholder fields. General-form lines use explicit
  `a1`, `b1`, `c1` and `a2`, `b2`, `c2` coefficients.
- Precision requests are bounded by adapters and must not be pre-truncated by
  suites.
