<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# Canonical Outputs

Version 1 answer objects are catalogued in `outputs.json`.

## Answer envelope

An adapter response must contain either a `solution` string, a `fields`
object, or both. `fields` is the machine-checked canonical output; `solution`
is display text and is never the sole basis of a structural check unless the
contract comparator is explicitly a string comparator.

## Structured field discipline

- Numeric values in `fields` are JSON numbers in the requested tolerance
  class. Discrete/exact values are JSON integers or booleans.
- Solution systems return a `solutions` array; use the `__set__` marker in
  contracts to ignore ordering.
- Repeated roots are preserved in `root_set`; contracts use `__multiset__`
  when multiplicity matters.
- Empty solution sets are represented by empty arrays, never prose tokens such
  as `\varnothing`.
- Symbolic actions return structural data (expanded coefficients, factor
  objects, simplified residuals, limit values, convergence booleans) and
  retain the original expression only for display.
- Finite-field and modular results expose explicit modulus/modulus residue
  fields alongside the value.
- Probability, hypothesis-test, and regression outputs use named fields
  (`pdf`, `pmf`, `cdf`, `quantile`, `mean`, `variance`, `statistic`, `p_value`,
  `decision`, `coefficients`, `r_squared`) rather than prose.
- Vector-calculus outputs use named component fields (`gradient`, `hessian`,
  `jacobian`, `divergence`, `curl`, `laplacian`, `potential`, `flux`,
  `vector_field`, `coordinates`, `jacobian_determinant`), plus scalar
  derivative fields (`value`, `derivative`, `directional`, `dy_dx`),
  critical-point objects (`critical_points` with `point`/`classification`),
  constrained-optimization fields (`primal`, `multipliers`, `objective`), and
  integral fields (`integral`, `line_integral`, `double_integral`,
  `surface_integral`, `volume_integral`). Two-dimensional curl may be a scalar
  component or a vector array.
- Eigenvalue outputs use `eigenvalues` with complex values represented as real
  numbers or `[real, imaginary]` pairs; repeated eigenvalues are preserved and
  compared as unordered multisets.
- Special-function outputs use `value` plus optional derivative/recurrence or
  ordered `series` coefficient arrays.
- Complex contour/series outputs use `residue`, `integral`, `radius`, ordered
  `coefficients`, and unordered `poles` collections.
- Complex analysis outputs use `[re, im]` pairs for complex scalars and points:
  `value`, `modulus`/`argument`/`conjugate`, unordered `root_set` multisets of
  pairs, `zeros_inside` for the argument principle, transcendental identity
  fields (`sin`, `cos`, `sinh`, `cosh`, `ln`), Mobius fields (`determinant`,
  `images`, `cross_ratio_before`, `cross_ratio_after`, unordered `fixed_points`),
  conformal fields (`f_value`, `derivative`, `v1_image`, `v2_image`,
  `angle_before`, `angle_after`), Cauchy-Riemann/harmonic derivative fields
  (`u_x`, `u_y`, `v_x`, `v_y`, `u_xx`, `u_yy`, `laplacian`, `v`), Cauchy
  integral fields (`f_at_center`, `integral`), winding fields (`winding_number`,
  `integral`), residue fields (`residue`, `pole`, `order`), and ordered Laurent
  `coefficients`.
- PDE outputs use structured named fields: `classification` and `discriminant`
  for second-order classification; `value` for profile/BVP/transform
  evaluations; `decay_rate` and `frequency` for heat/wave series modes;
  `shock_time` for Burgers/quasilinear characteristics; `constant_term`,
  ordered `cos_coefficients`, ordered `sin_coefficients`, and `value` for
  Fourier series; ordered `coefficients`, ordered `norms`, `value`, and
  `energy` for orthogonal series/Parseval contracts; and `transform_value` or
  `radius` for convolution and Z-transform contracts.
- Numerical outputs use structured `fields`: `root` and `residual` for
  single-root methods; unordered `root_set` (with `__set__`) for multi-root
  isolation; ordered `coefficients`, `value`, `derivative`, and `error` for
  interpolation and numerical differentiation; `integral` and `error` for
  quadrature; `primal`, `multipliers`, and `objective` for optimization;
  `condition_number`, `residual`, `backward_error`, and stable `value` for
  conditioning/cancellation analyses; and ordered `solution`,
  `inverse_matrix`, `eigenvalues`, `eigenvectors`, `singular_values`,
  `condition_number`, and matrix factors `P`, `L`, `U`, `Q`, `R` for
  numerical linear algebra. Numeric values and arrays use tolerance while
  factor and coefficient order is significant.
- Graph, group, PDE, and numerical outputs use the canonical field names in
  `fields.json` (`distance`, `path`, `reachable`, `weight`, `edges`, `matrix`,
  `connected`, `bipartite`, `eulerian`, `spanning_trees`, `chromatic_number`,
  `order`, `element_orders`, `abelian`, `cyclic`, `subgroup`, `index`,
  `cycles`, `parity`, `cycle_text`, `value`, `coefficients`, `root`,
  `root_set`, `residual`, `solution`, `inverse_matrix`, `P`, `L`, `U`, `Q`,
  `R`, `eigenvalues`, `eigenvectors`, `singular_values`, `condition_number`,
  `backward_error`, `primal`, `multipliers`, `objective`, `integral`,
  `derivative`, `iterations`, `error`). Unreachable shortest-path contracts
  set `distance` to `null` and include `reachable: false`.
- Adversarial outputs use structured fields: `value` for Legendre/series/erf/
  Gaussian/limit/domain results, `bessel_j` and `bessel_y` for Bessel pairs,
  ordered `coefficients` for polynomial/Taylor/series outputs, unordered
  `root_set` (`__set__`) for quadratic and complex root traps, `rejected` and
  `classification` for deterministic syntax/domain/overflow rejections,
  `residual` for verified symbolic identities, `elementary` and
  `classification` for antiderivative coverage, and `inverse_matrix`,
  `condition_number`, `residual`, or `singular` for near-singular and singular
  matrix traps.
- Discrete combinatorics, number theory, relations, sets, and boolean formulas
  use exact structured fields: `binomial`, `permutations`, `derangements`,
  `stirling`, `bell`, `catalan`, `partitions`, `totient`, `mobius`, `factors`,
  `factorization`, `congruence_residue`, `jacobi`, `solvable`, `power_set_size`,
  `result`, `reflexive`, `symmetric`, `transitive`, `antisymmetric`,
  `equivalence`, `partial_order`, `total_order`, `classification`, `closure`,
  `outputs`, and `satisfiable`.

<!-- BEGIN SPEC CATALOG -->
## Complete output catalog

### `answer_object`

| Key | Meaning |
| --- | --- |
| `solution` | optional human-readable string |
| `fields` | structured canonical field object |
| `candidates` | optional array of alternate representations |

### `canonical_shapes`

| Shape key | Canonical JSON shape |
| --- | --- |
| `solutions` | `{"solutions": {"__set__": [{"x": 0, "y": 0}]}}` |
| `no_solution` | `{"finite_solutions": []}` |
| `root_set` | `{"root_set": [1, 1, 2]}` |
| `gcd` | `{"gcd": 12}` |
| `fibonacci_identities` | `{"gcd_fib": 1, "cassini": 1}` |
| `primality` | `{"is_prime": true}` |
| `modular_inverse` | `{"inverse": 4}` |
| `binomial` | `{"binomial": 10}` |
| `sequence_value` | `{"value": 55}` |
| `catalan` | `{"catalan": 42}` |
| `stirling` | `{"stirling": 25}` |
| `sum` | `{"sum": 5050}` |
| `fermat_wilson` | `{"fermat": 1, "wilson_minus_one": true, "p": 7, "a": 2}` |
| `fp_polynomial` | `{"poly": "x^2+1", "factorization": "(x+2)(x+3)", "mod": 5}` |
| `crt` | `{"x": 123, "mod": 1001}` |
| `legendre` | `{"legendre": 1, "a": 2, "p": 7}` |
| `primitive_root` | `{"primitive_root": 3, "p": 7}` |
| `quaternion_conjugate` | `{"conjugate": [1, -2, -3, -4]}` |
| `expansion` | `{"expanded": {"coefficients": []}}` |
| `factorization` | `{"factored": {"factors": []}}` |
| `simplification` | `{"simplified": {"residual": "0"}}` |
| `limit` | `{"limit": 2}` |
| `series_convergence` | `{"convergent": true}` |
| `series_sum` | `{"series_value": 1.5}` |
| `distribution_summary` | `{"pdf": 0.377, "cdf": 0.5, "mean": 0.0, "variance": 1.0}` |
| `hypothesis_test_result` | `{"statistic": 1.96, "p_value": 0.05, "decision": "reject"}` |
| `regression_fit` | `{"coefficients": [1.0, 2.0], "r_squared": 0.99}` |
| `vector_calculus` | `{"gradient": [1.0, -2.0], "divergence": 0.0, "curl": [0.0, 0.0, 2.0]}` |
| `multivariable_calculus` | `{"value": 1.0, "gradient": [1.0, -2.0], "hessian": [[2.0, 0.0], [0.0, 2.0]], "laplacian": 4.0, "critical_points": [{"point": [0.0, 0.0], "classification": "stable node"}], "integral": 0.5}` |
| `eigen_spectrum` | `{"eigenvalues": {"__multiset__": [[2.0, 0.0], [2.0, 0.0], [1.0, 1.0], [1.0, -1.0]]}}` |
| `special_function` | `{"value": 0.7651976866, "series": [1.0, 0.0, -0.25]}` |
| `contour_series` | `{"residue": 0.5, "poles": {"__set__": [-2.0, -1.0]}, "coefficients": [1.0, -2.0]}` |
| `tensor` | `{"components": [[[1.0, 2.0], [3.0, 4.0]]]}` |
| `discrete_graph` | `{"distance": 5, "path": [0, 2, 3], "spanning_trees": 8, "chromatic_number": 3}` |
| `discrete_graph_invariants` | `{"reachable": true, "weight": 7, "edges": [[0, 1, 2], [1, 2, 5]], "connected": true, "bipartite": false, "eulerian": true}` |
| `discrete_group` | `{"order": 4, "element_orders": [1, 2, 4, 4], "subgroup": [0, 2], "index": 2, "abelian": true, "cyclic": true, "cycles": 2, "parity": "odd", "cycle_text": "(1 2) (3)"}` |
| `discrete_combinatorics` | `{"binomial": 120, "permutations": 720, "derangements": 44, "stirling": 15, "bell": 52, "catalan": 42, "partitions": 7}` |
| `discrete_number_theory` | `{"totient": 12, "mobius": -1, "factors": [[2, 2], [3, 1]], "factorization": "2^2*3", "congruence_residue": 1, "jacobi": 1, "solvable": true, "power_set_size": 8, "result": [1, 2]}` |
| `discrete_relation` | `{"reflexive": true, "symmetric": true, "transitive": true, "antisymmetric": false, "equivalence": true, "partial_order": false, "total_order": false, "classification": "equivalence relation", "closure": [[1, 1], [1, 1]]}` |
| `discrete_boolean` | `{"outputs": [0, 1, 1, 0], "classification": "satisfiable", "satisfiable": true}` |
| `complex_arithmetic` | `{"value": [5.0, 1.0]}` |
| `complex_modulus_argument` | `{"modulus": 5.0, "argument": 0.927295218}` |
| `complex_polynomial_roots` | `{"root_set": {"__multiset__": [[0.0, 1.0], [0.0, -1.0]]}}` |
| `complex_argument_principle` | `{"zeros_inside": 2}` |
| `complex_branch_cut` | `{"value": [0.0, 3.1415926536]}` |
| `complex_transcendental_topic` | `{"sin": [0.0, 1.0], "cos": [1.0, 0.0], "sinh": [0.0, 1.0], "cosh": [1.0, 0.0], "ln": [0.0, 1.5707963268]}` |
| `complex_mobius` | `{"determinant": [-1.0, 0.0], "images": [[1.0, 0.0], [0.5, 0.0], [0.3333333333, 0.0], [0.25, 0.0]], "cross_ratio_before": [1.0, 0.0], "cross_ratio_after": [1.0, 0.0], "fixed_points": {"__multiset__": [[1.0, 0.0], [-1.0, 0.0]]}}` |
| `complex_conformal` | `{"f_value": [0.0, 1.0], "derivative": [2.0, 2.0], "v1_image": [2.0, 2.0], "v2_image": [-2.0, 2.0], "angle_before": 1.5707963268, "angle_after": 1.5707963268}` |
| `complex_cauchy_riemann` | `{"u_x": 1.0, "u_y": -1.0, "v_x": 1.0, "v_y": 1.0, "derivative": [1.0, 1.0]}` |
| `complex_harmonic` | `{"u_x": 1.0, "u_y": -1.0, "u_xx": 2.0, "u_yy": -2.0, "laplacian": 0.0, "v": 1.0, "v_x": 1.0, "v_y": 1.0}` |
| `complex_cauchy_integral` | `{"f_at_center": [1.0, 0.0], "integral": [0.0, 6.2831853072]}` |
| `complex_residue` | `{"residue": [0.0, 1.0], "pole": [0.0, 0.0], "order": 1}` |
| `complex_winding` | `{"winding_number": 2, "integral": [0.0, 12.5663706144]}` |
| `complex_laurent` | `{"coefficients": [[1.0, 0.0], [1.0, 0.0], [0.5, 0.0]]}` |
| `pde_solution` | `{"value": 0.25, "coefficients": [0.5, 0.0, 0.1], "eigenvalue": 4.9348}` |
| `pde_classification` | `{"classification": "hyperbolic", "discriminant": 16.0}` |
| `pde_mode_solution` | `{"value": 0.25, "decay_rate": 4.9348}` |
| `pde_wave_mode` | `{"value": 0.25, "frequency": 3.1415926536}` |
| `pde_burgers` | `{"value": 0.5, "shock_time": 2.0}` |
| `pde_fourier_series` | `{"constant_term": 0.0, "cos_coefficients": [0.0, 0.0], "sin_coefficients": [0.6366197724, -0.3183098862], "value": 0.6366197724}` |
| `pde_parseval` | `{"coefficients": [0.5, 0.1], "norms": [1.0, 0.5], "value": 0.55, "energy": 0.75}` |
| `pde_transform` | `{"value": 0.2, "radius": 2.0}` |
| `pde_convolution` | `{"value": 0.25, "transform_value": 4.0}` |
| `numerical_result` | `{"root": 1.414213562, "integral": 0.746824133, "iterations": 6, "error": 1e-12}` |
| `numerical_root_finding` | `{"root": 1.414213562, "residual": 0.0}` |
| `numerical_interpolation` | `{"coefficients": [0.0, 1.0, 1.0], "value": 2.25}` |
| `numerical_differentiation` | `{"derivative": 2.0, "error": 1e-10}` |
| `numerical_quadrature` | `{"integral": 0.746824133, "error": 1e-12}` |
| `numerical_optimization` | `{"primal": [7.0, 6.0], "multipliers": [1.0], "objective": 45.0}` |
| `numerical_conditioning` | `{"condition_number": 0.25, "backward_error": 1e-17, "residual": 0.0}` |
| `numerical_linear_algebra` | `{"solution": [1.0, 2.0], "residual": 0.0, "inverse_matrix": [[1.0, 0.0], [0.0, 1.0]], "P": [[1.0, 0.0], [0.0, 1.0]], "L": [[1.0, 0.0], [0.5, 1.0]], "U": [[2.0, 1.0], [0.0, 1.5]], "Q": [[0.6, -0.8], [0.8, 0.6]], "R": [[5.0, 0.0], [0.0, 2.0]], "eigenvalues": [1.0, 4.0], "eigenvectors": [[1.0, 0.0], [0.0, 1.0]], "singular_values": [3.0, 1.0], "condition_number": 3.0}` |
| `adversarial_special_functions` | `{"value": 0.7651976866, "coefficients": [0.0, 2.0], "bessel_j": 0.7651976866, "bessel_y": -0.0882569642}` |
| `adversarial_roots` | `{"root_set": {"__set__": [2, -2]}}` |
| `adversarial_complex_roots` | `{"root_set": {"__set__": [[0.0, 1.0], [0.0, -1.0]]}}` |
| `adversarial_syntax_rejection` | `{"rejected": true, "classification": "malformed_syntax"}` |
| `adversarial_symbolic_identity` | `{"residual": 0.0, "value": "x + 2"}` |
| `adversarial_limits` | `{"value": 0.5}` |
| `adversarial_special_gap` | `{"value": 24.0, "coefficients": [0.0, -2.0, 4.0]}` |
| `adversarial_antiderivative` | `{"elementary": false, "classification": "non_elementary"}` |
| `adversarial_domain_traps` | `{"value": "i*pi", "rejected": true, "classification": "domain_error"}` |
| `adversarial_matrices` | `{"inverse_matrix": [[0.0, 1.0], [1.0, 0.0]], "condition_number": 1.0, "residual": 0.0, "singular": true}` |
| `extension_algebra` | `{"factored": {"leading": 1, "roots": [2, 3]}, "residual": 0.0}` |
| `extension_algebra_expand` | `{"expanded": {"coefficients": [1, 2, 1]}, "value": 4.0}` |
| `extension_algebra_inequalities` | `{"bounds": [-4, -3], "residual": 0.0, "value": 0.0}` |
| `extension_algebra_unsupported` | `{"unsupported": true, "classification": "unsupported_expected", "reason": "general multivariate nonlinear solve must report explicit unsupported"}` |
| `extension_calculus` | `{"value": 2.0, "residual": 0.0}` |
| `extension_calculus_non_elementary` | `{"elementary": false, "classification": "non_elementary", "value": 0.7788007831}` |
| `extension_calculus_improper` | `{"convergent": true, "divergent": false, "value": 0.5}` |
| `extension_calculus_extrema` | `{"classification": "minimum", "critical_points": [{"point": [0.0], "classification": "minimum"}], "derivative": 0.0, "value": 0.0}` |
| `extension_ode` | `{"residual": 0.0, "value": 1.0}` |
| `extension_ode_series` | `{"coefficients": [1.0, 0.0, 0.5], "residual": 0.0, "value": 1.5}` |
| `extension_ode_wronskian` | `{"residual": 0.0, "value": 1.0, "wronskian": 2.0}` |
| `extension_geometry` | `{"classification": "parallel", "point": [0.0, 0.0], "value": 1.0}` |
| `extension_geometry_solid` | `{"classification": "cube", "surface_area": 6.0, "value": 1.0}` |
| `extension_geometry_surface` | `{"area": 1.0, "distance": 1.0, "matrix": [[1.0, 0.0], [0.0, 1.0]], "point": [1.0, 2.0], "surface_area": 3.0, "trace": 2.0, "value": 1.0}` |
| `extension_linear_algebra` | `{"trace": 5.0, "value": 5.0}` |
| `extension_linear_algebra_solve` | `{"residual": 0.0, "solution": [1.0, 2.0], "value": 3.0}` |
| `extension_linear_algebra_schur_polar` | `{"matrix_p": [[1.0, 0.0], [0.0, 1.0]], "matrix_q": [[1.0, 0.0], [0.0, 1.0]], "value": 2.0}` |
<!-- END SPEC CATALOG -->
