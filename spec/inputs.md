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
- Statistics inputs name the distribution (`distribution`/`family`), evaluation
  `kind`, and parameter object; hypothesis tests carry `statistic`, `data` or
  `samples`, `alpha`, `alternative`, and null/sigma values, while regression
  inputs carry `x`, `y`, and `task`. Conditional-probability inputs use
  `priors`/`likelihoods`; Markov inputs use `matrix`, `stationary`, `steps`,
  and `initial`; discrete expectations use `values`, `probabilities`, and
  optional `g`.
- Multivariate calculus inputs carry explicit expressions/components,
  variable lists, evaluation points, and integration bounds or regions.
  Directional cases add a `direction` vector; implicit cases use `equation`
  plus `dependent`; critical-point cases use `f`, `g`, and `xmin`/`xmax`/
  `ymin`/`ymax`; vector-field cases use `mode`/`potential` or `task` with
  `surface`/`region` descriptors; coordinate cases use `system` with `r`,
  `rho`, `theta`, `phi`, `z`, and optional `angle_unit`; constrained
  quadratic cases use matrices/vectors `Q`, `c`, `A`, and `b`.
- Discrete graph inputs carry `n`, `edges`, optional `source`/`sink`, and
  `task`; discrete algebra inputs carry explicit integers, moduli (`moduli`
  and `residues` arrays for CRT systems), formula strings, variables
  (`vars`/`var`), relation matrices, permutations (`perm`), generating-
  function sequences, or polynomial coefficients. Graph edges are `[u, v]` or
  `[u, v, weight]` arrays; set operations carry `operation` and `sets`.
- Complex analysis inputs carry explicit complex expressions and parameters;
  complex scalars and points use `[re, im]` pairs, polynomial coefficients are
  ascending `[re, im]` arrays, Mobius transforms carry `a`, `b`, `c`, `d` and
  four points `z1`..`z4`, conformal maps carry `f`, `z0`, `v1`, `v2`,
  Cauchy-Riemann/harmonic cases carry `u`/`v` and `point` `[x, y]`, Cauchy
  integrals carry `f`, `z0`, `R`, residues carry `f`, `z0`, `r`, `order`,
  Laurent series carry `f`, `min_power`, `max_power`, analytic continuation
  carries `function` and `end`, winding cases carry `a`, `b`, `z0`, and
  argument-principle cases carry `coefficients` and `R`.
- PDE inputs carry explicit equation/coefficient strings (including `A`, `B`,
  `C` classification coefficients and `alpha`, `c`, `k` PDE parameters),
  domains and radii (`L`, `a`, `b`, `R`, `R1`, `R2`), boundary profile strings
  (`f`, `g`, `f1`, `f2`), evaluation points/times (`x`, `y`, `r`, `theta`,
  `t`, `T`), modes and truncation counts (`m`, `n`, `N`, `l`, `terms`,
  `family`, `mode`, `trig`, `domain` bounded/unbounded wave selector),
  transform parameters (`s`, `t`, `w`, `p`, `q`, `a`, `shift`, `omega`,
  `gain`, `y0`, `v0`, `base`, `scale`, `z`, `F` inverse-Laplace expression),
  and grid dimensions (`nx`, `ny`). Subcase selectors use `case`.
- Numerical inputs carry explicit `f`, derivative expression `df`, brackets
  or initial iterates (`a`, `b`, `x0`, `x1`), `tol`, `max_iter`, `method`,
  nodes/values, evaluation point `x`, step `h`, matrices/vectors (`matrix`,
  `c`, `constraints`, `rhs`), quadratic coefficients (`A`, `B`, `C`, `D`,
  `E`, `F`), quadrature/iteration settings (`points`, `degree`, `depth`,
  `levels`, `coef`), tridiagonal/conditioning settings (`n`, `diagonal`,
  `off_diagonal`, `matrix_family`, `perturbation_exponent`), and
  regularization parameters. Structured numeric matrices/vectors are JSON
  arrays rather than delimited strings.
- Adversarial inputs use the same mathematical fields as ordinary operations
  plus explicit tolerances and probe-kind selectors (`kind`, `n`, `x`, `nu`,
  `f`, `L`, `x0`, `N`, `family`, `function`, `m`, `parameter`, `limit_kind`,
  `integrand`, `center`, `offset`, `p`, `q`, `order`, `singular`,
  `parameters`, `expression`, `matrix`, `rhs`, `a`, `b`, `expected_rejection`);
  they never encode engine route names or text-scraping instructions.

<!-- BEGIN SPEC CATALOG -->
## Complete input schema catalog

### `calc_problem`

Applies to: `calc.*`

| Field | Type / meaning |
| --- | --- |
| `expression` | string |
| `action` | optional string (solve_complex, solve_system, expand, factor, simplify, limit, series_test, sum, qconj, taylor, complex_cholesky) |
| `explicit_numeric` | optional boolean |

### `ode_direct`

Applies to: `ode.solve`

| Field | Type / meaning |
| --- | --- |
| `input` | string |

### `ode_numeric`

Applies to: `ode.numeric`, `ode.numeric_system`, `ode.stiff`, `ode.complex`, `ode.nonlinear_pendulum`, `ode.predator_prey`, `ode.dde`

| Field | Type / meaning |
| --- | --- |
| `f` | rhs string |
| `f1` | system component string |
| `g` | gravity |
| `L` | length |
| `rhs` | delay differential equation text |
| `history` | history function or value |
| `tau` | delay |
| `steps_per_tau` | optional integer |
| `x0` | initial independent variable |
| `xend` | final independent variable |
| `y0` | initial value |
| `z0` | complex or second initial value |
| `t0` | initial time |
| `tend` | final time |
| `t` | evaluation time |
| `theta0` | initial angle |
| `omega0` | initial angular velocity |
| `v0` | optional initial velocity |
| `atol` | optional absolute tolerance |
| `rtol` | optional relative tolerance |
| `h` | optional step size |

### `ode_ivp`

Applies to: `ode.ivp`

| Field | Type / meaning |
| --- | --- |
| `equation` | explicit first-order ODE string |
| `unknown` | dependent variable name |
| `variable` | independent variable name |
| `parameters` | object of numeric model parameters |
| `initial_conditions` | object mapping derivative order (y0, dy0, ...) to value |
| `at` | evaluation point |

### `ode_boundary`

Applies to: `ode.bvp_symbolic`, `ode.bvp_nonhomogeneous`, `ode.sturm_liouville`

| Field | Type / meaning |
| --- | --- |
| `equation` | explicit ODE string |
| `f` | forcing function |
| `p` | coefficient function |
| `q` | zeroth-order coefficient |
| `w` | weight function |
| `a` | left endpoint |
| `b` | right endpoint |
| `alpha` | left boundary value |
| `beta` | right boundary value |
| `alpha1` | left Robin coefficient |
| `alpha2` | left Robin value |
| `beta1` | right Robin coefficient |
| `beta2` | right Robin value |
| `N` | term or grid count |
| `K` | eigenvalue index |

### `ode_series_convergence`

Applies to: `ode.series_solution`, `ode.numerical_convergence`

| Field | Type / meaning |
| --- | --- |
| `p` | coefficient of y |
| `q` | coefficient of y' |
| `terms` | series term count |
| `x0` | series/initial point |
| `exact` | exact solution string |
| `f` | ODE rhs string |
| `h` | step size |
| `method` | numeric integrator name |
| `n` | step count |
| `y0` | initial value |

### `pde_solve`

Applies to: `pde.solve`

| Field | Type / meaning |
| --- | --- |
| `equation` | canonical PDE string |
| `initial_condition` | initial profile string |
| `initial_velocity` | optional wave initial velocity string |
| `boundary_condition` | boundary data string |
| `parameters` | object of PDE coefficients (for example alpha or c) |
| `spatial_domain` | [start, end] interval |
| `spatial_domain_x` | [start, end] x interval |
| `spatial_domain_y` | [start, end] y interval |
| `time` | evaluation time |
| `evaluation_point` | spatial evaluation point |
| `terms` | series term count |

### `geometry_topics`

Applies to: `geom.*`

| Field | Type / meaning |
| --- | --- |
| `a` | point [x, y] |
| `b` | point [x, y] |
| `c` | point [x, y] |
| `d` | point [x, y] |
| `point` | point [x, y] or [x, y, z] |
| `line_a` | first point on a line |
| `line_b` | second point on a line |
| `m` | section numerator |
| `n` | section denominator |
| `p` | betweenness or polynomial parameter |
| `vertices` | array of 2D/3D vertices |
| `polygon` | array of [x, y] points |
| `polygon_a` | first polygon |
| `polygon_b` | second polygon |
| `points` | array of [x, y] points |
| `center` | circle center [x, y] |
| `radius` | circle radius |
| `r1` | first circle radius |
| `r2` | second circle radius |
| `c1` | first circle center, or general line coefficient c |
| `c2` | second circle center, or second-line coefficient c |
| `a1` | general line coefficient a or first line field |
| `b1` | general line coefficient b or second line field |
| `a2` | second-line coefficient a |
| `b2` | second-line coefficient b |
| `matrix` | homogeneous transform |
| `t` | curve parameter |
| `var` | differentiation variable |
| `at` | evaluation parameter |
| `form` | coordinate differential form |
| `u0` | first surface parameter |
| `v0` | second surface parameter |
| `x` | coordinate function |
| `y` | coordinate function |
| `z` | coordinate function |
| `f` | surface or scalar function |
| `kind` | transform kind |
| `case` | subcase selector |

### `linalg_topics`

Applies to: `linalg.*`

| Field | Type / meaning |
| --- | --- |
| `matrix` | 2D numeric array |
| `rhs` | array |
| `n` | dimension |
| `m` | rows/columns |
| `matrix_a` | 2D array |
| `matrix_b` | 2D array |
| `matrix_c` | 2D array |
| `matrix_q` | 2D array |
| `basis` | 2D basis array |
| `mod` | modulus |
| `method` | optional method selector |
| `operation` | matrix operation selector |
| `order` | matrix/tensor order |
| `power` | matrix exponent |
| `target_rank` | optional integer |
| `oversample` | optional integer |
| `power_iterations` | optional integer |
| `max_iter` | optional integer |
| `tol` | optional tolerance |
| `nodes` | graph nodes |
| `edges` | graph edges |
| `laplacian` | graph Laplacian |
| `split` | optional split dimension |
| `mode` | optional projection mode |

### `norm_topics`

Applies to: `linalg.norm`, `linalg.numeric_norm`

| Field | Type / meaning |
| --- | --- |
| `matrix` | 2D array or row-vector payload |
| `vector` | array |
| `p` | norm order |

### `finite_fields`

Applies to: `discrete.finite_field`, `discrete.isprime`, `discrete.crt`, `discrete.gcd`, `discrete.modinv`

| Field | Type / meaning |
| --- | --- |
| `p` | prime modulus |
| `a` | integer residue/base |
| `b` | integer |
| `mods` | moduli array |
| `rems` | remainders array |
| `moduli` | moduli array |
| `residues` | remainders array |
| `poly` | polynomial coefficient list or expression |
| `task` | finite-field task selector |
| `var` | polynomial variable |
| `m` | modulus |

### `symbolic_actions`

Applies to: `calc.expand`, `calc.factor`, `calc.simplify`, `calc.limit`, `calc.series_test`, `calc.sum`, `calc.taylor`, `calc.solve_complex`, `calc.solve_system`, `calc.qconj`, `calc.complex_cholesky`

| Field | Type / meaning |
| --- | --- |
| `expression` | string |
| `action` | string |
| `var` | variable name |
| `point` | limit point |
| `direction` | optional string |
| `terms` | series/sum bounds |
| `n` | index upper bound or parameter |
| `kind` | optional convergence-test kind |

### `discrete_combinatorics`

Applies to: `discrete.gcd`, `discrete.isprime`, `discrete.modinv`, `discrete.crt`, `discrete.catalan`, `discrete.combinations`, `discrete.stirling`, `discrete.recurrence`, `discrete.finite_field`

| Field | Type / meaning |
| --- | --- |
| `a` | integer |
| `b` | integer |
| `m` | integer modulus |
| `n` | integer |
| `k` | integer parameter |
| `r` | permutation or count parameter |
| `mods` | moduli array |
| `rems` | remainders array |
| `moduli` | moduli array for CRT systems |
| `residues` | remainders array for CRT systems |
| `poly` | polynomial expression |
| `task` | recurrence or field task |
| `initials` | recurrence initial values |
| `coeffs` | recurrence coefficients |
| `index` | recurrence index |

### `inequality_optimization`

Applies to: `ineq.verify`, `opt.rayleigh`, `opt.convex_2d`, `opt.kkt_qp`

| Field | Type / meaning |
| --- | --- |
| `expr` | inequality expression |
| `kind` | inequality family |
| `values` | substitution values |
| `matrix` | symmetric matrix |
| `v` | Rayleigh test vector |
| `c` | linear objective vector |
| `matrix_q` | quadratic objective matrix |
| `matrix_a` | constraint matrix |
| `rhs` | constraint rhs |

### `analysis_complex`

Applies to: `analysis.complex`

| Field | Type / meaning |
| --- | --- |
| `case` | complex-analysis case selector |
| `R` | radius |
| `r` | radius parameter |
| `order` | pole or derivative order |
| `z0` | center point |
| `x0` | upper limit |
| `y0` | lower limit |
| `f` | function expression |

### `algebra_problem`

Applies to: `algebra.*`

| Field | Type / meaning |
| --- | --- |
| `expression` | polynomial/rational/equation expression string |
| `equations` | array of equation strings for systems |
| `variables` | array of variable names |
| `var` | primary variable name |
| `relation` | inequality relation such as >, >=, <, <= |
| `bounds` | optional [lower, upper] interval for real roots |

### `special_function_problem`

Applies to: `special.*`

| Field | Type / meaning |
| --- | --- |
| `function` | bessel, legendre, erf, erfc, orthogonal-spline family name |
| `order` | integer/real order or degree |
| `degree` | polynomial degree |
| `kind` | first/second modified/spherical or evaluation kind |
| `x` | real or complex evaluation point |
| `z` | complex evaluation point |
| `parameters` | family-specific numeric parameter object |
| `series` | orthogonal polynomial family name |
| `f` | function expression to expand |
| `terms` | number of series terms |
| `a` | interval lower endpoint or scale |
| `b` | interval upper endpoint |

### `statistics_problem`

Applies to: `stat.*`

| Field | Type / meaning |
| --- | --- |
| `distribution` | canonical distribution name (normal, binomial, poisson, ...) |
| `kind` | pdf, pmf, cdf, sf, quantile, mean, variance, mgf, fit, test, interval |
| `parameters` | object of distribution/model parameters (for example n/p, shape/rate, values/probabilities) |
| `x` | evaluation point, predictor vector, or data/joint matrix |
| `p` | probability, proportion, or quantile parameter |
| `q` | upper-tail probability |
| `data` | numeric sample array |
| `samples` | optional named sample arrays |
| `n` | sample size or trial count |
| `k` | success count or quantile index |
| `alpha` | significance level or confidence level parameter |
| `alternative` | two_sided, less, or greater |
| `mu` | population mean or hypothesised mean |
| `mu0` | null mean |
| `sigma` | known population standard deviation |
| `statistic` | test statistic type (z_test, t_test, two_sample_t, chi_square_gof, anova, one_proportion) |
| `predictors` | predictor matrix, vector, or array (alias accepted as x) |
| `y` | response vector or paired sample |
| `task` | fit/predict/interval/diagnostic/summary selector |
| `priors` | prior probabilities array or object |
| `likelihoods` | likelihood values array |
| `matrix` | transition or covariance matrix |
| `family` | distribution or model family |
| `method` | paired-sample, correlation, or estimation method selector (pooled, welch, pearson, spearman) |
| `level` | confidence level for interval estimates |
| `parameter` | estimated population parameter name |
| `observed` | observed frequency or category count array |
| `expected` | expected frequency or category count array |
| `groups` | array of numeric sample arrays for grouped tests |
| `degree` | polynomial regression degree |
| `values` | discrete support values |
| `probabilities` | discrete probability weights aligned with values |
| `g` | function selector or expression for LOTUS expectations |
| `points` | evaluation points for moment-generating or functional summaries |
| `stationary` | boolean Markov-chain stationary-distribution selector |
| `steps` | number of Markov-chain transition steps |
| `initial` | initial Markov-chain state distribution vector |

### `multivariable_calculus_problem`

Applies to: `mvc.*`

| Field | Type / meaning |
| --- | --- |
| `f` | scalar or vector-valued expression string or component array |
| `components` | array of component expression strings |
| `variables` | array of independent variable names |
| `var` | differentiation/integration variable |
| `order` | derivative order |
| `point` | evaluation point array or object |
| `direction` | direction vector for directional derivatives |
| `equation` | implicit relation string containing '=' |
| `dependent` | dependent variable name for implicit differentiation |
| `region` | integration domain description or bounds array |
| `bounds` | nested numeric integration bounds |
| `lower` | per-variable lower integration bounds as expressions or numbers |
| `upper` | per-variable upper integration bounds as expressions or numbers |
| `curve` | parametric curve description |
| `constraint` | constraint expression or equations |
| `xmin` | minimum x coordinate of a critical-point search window |
| `xmax` | maximum x coordinate of a critical-point search window |
| `ymin` | minimum y coordinate of a critical-point search window |
| `ymax` | maximum y coordinate of a critical-point search window |
| `mode` | vector-field construction mode (hamiltonian or gradient) |
| `potential` | scalar potential or Hamiltonian expression string |
| `task` | vector-calculus task selector (flux, green, stokes_theorem, divergence_theorem) |
| `surface` | surface descriptor object for flux or Stokes cases |
| `u` | first coordinate expression |
| `v` | second coordinate expression |
| `w` | third coordinate expression |
| `system` | coordinate system name (polar, cylindrical, spherical) |
| `r` | radial coordinate value |
| `rho` | spherical radial coordinate value |
| `theta` | azimuthal angle value |
| `phi` | polar angle value |
| `z` | height coordinate value |
| `angle_unit` | angular unit for coordinate inputs (degrees) |
| `Q` | quadratic objective Hessian matrix |
| `c` | linear objective coefficient vector |
| `A` | linear equality constraint matrix |
| `b` | linear equality constraint right-hand side vector |

### `discrete_graph_problem`

Applies to: `discrete.graph_paths`, `discrete.spanning_tree`, `discrete.graph_structure`, `discrete.graph_coloring`

| Field | Type / meaning |
| --- | --- |
| `n` | number of vertices |
| `edges` | array of [u, v] or [u, v, weight] edges, or edge descriptor string |
| `source` | start vertex |
| `sink` | target vertex |
| `task` | shortest, floyd, mst, trees, connectivity, chromatic, degrees selector |
| `method` | optional algorithm selector |
| `weights` | optional explicit edge weights |

### `discrete_algebra_problem`

Applies to: `discrete.logic_sat`, `discrete.boolean_expression`, `discrete.relation`, `discrete.set_operations`, `discrete.group_order`, `discrete.permutation_group`, `discrete.subgroup`, `discrete.euler_phi`, `discrete.factorization`, `discrete.mobius`, `discrete.modular_power`, `discrete.diophantine`, `discrete.partitions`, `discrete.permutations`, `discrete.generating_function`, `discrete.quadratic_residues`, `discrete.primitive_root`, `discrete.polynomial_factorization`

| Field | Type / meaning |
| --- | --- |
| `formula` | propositional or boolean formula string |
| `vars` | variable names or truth assignment |
| `relation` | binary relation pairs array |
| `matrix` | square relation matrix of 0/1 entries |
| `sets` | array of input sets |
| `operation` | set operation selector |
| `n` | integer/order/size parameter |
| `a` | integer, coefficient, or generator |
| `b` | integer or second coefficient |
| `c` | integer or third coefficient |
| `m` | modulus |
| `p` | prime modulus |
| `D` | Pell/Diophantine parameter |
| `count` | number of requested solutions |
| `coeffs` | polynomial or recurrence coefficient array |
| `initials` | initial values/series data |
| `perms` | permutation array or cycle notation |
| `perm` | permutation array mapping indices to images |
| `element` | group element or residue |
| `gens` | generating set |
| `family` | group family selector |
| `task` | group or algebra task selector |
| `seq` | sequence coefficient array |
| `seq2` | second convolution sequence |
| `kind` | ogf/egf or operation variant selector |
| `var` | polynomial variable name |

### `complex_analysis_problem`

Applies to: `complex.*`

| Field | Type / meaning |
| --- | --- |
| `expression` | complex expression string |
| `f` | holomorphic function expression |
| `u` | real part expression |
| `v` | imaginary part expression |
| `z` | complex point or symbolic complex expression |
| `z0` | center/pole/evaluation point as [re, im] pair |
| `a` | Mobius numerator coefficient [re, im] or winding contour radius |
| `b` | Mobius numerator coefficient [re, im] or winding contour multiplicity |
| `c` | Mobius denominator coefficient [re, im] |
| `d` | Mobius denominator coefficient [re, im] |
| `z1` | first complex point [re, im] for a Mobius cross ratio |
| `z2` | second complex point [re, im] for a Mobius cross ratio |
| `z3` | third complex point [re, im] for a Mobius cross ratio |
| `z4` | fourth complex point [re, im] for a Mobius cross ratio |
| `point` | real evaluation point [x, y] for Cauchy-Riemann or harmonic cases |
| `v1` | first tangent vector [re, im] for a conformal map |
| `v2` | second tangent vector [re, im] for a conformal map |
| `coefficients` | ascending polynomial coefficients as [re, im] pairs |
| `function` | principal-branch analytic-continuation selector (sqrt, ln, cuberoot) |
| `end` | analytic-continuation endpoint as [re, im] pair |
| `min_power` | minimum Laurent series exponent |
| `max_power` | maximum Laurent series exponent |
| `R` | contour radius |
| `r` | inner radius or path radius |
| `order` | pole or derivative order |
| `terms` | Laurent/series term count |
| `path` | contour/path description |
| `case` | branch, conformal, residue, Cauchy-Riemann, Mobius selector |

### `pde_problem`

Applies to: `pde.*`

| Field | Type / meaning |
| --- | --- |
| `equation` | canonical PDE string |
| `f` | initial profile or spatial forcing expression |
| `g` | initial velocity or second profile expression |
| `F` | Laplace-domain transform expression for inverse transforms |
| `domain` | wave domain selector (bounded or unbounded) |
| `alpha` | diffusion coefficient |
| `c` | wave/transport speed or coefficient |
| `k` | Helmholtz coefficient or wave number |
| `L` | spatial interval length |
| `a` | spatial interval endpoint or radius |
| `b` | spatial interval endpoint |
| `x` | spatial evaluation point |
| `y` | second spatial evaluation point |
| `t` | time evaluation point |
| `T` | terminal time for grid solves |
| `terms` | truncation term count |
| `n` | series/mode count or grid size |
| `nx` | spatial grid points in x |
| `ny` | spatial grid points in y |
| `bc` | boundary-condition selector |
| `A` | second-order coefficient for classification/separation |
| `B` | mixed second-order coefficient |
| `C` | second-order coefficient for classification/separation |
| `f1` | inner boundary data |
| `f2` | outer boundary data |
| `R1` | inner radius |
| `R2` | outer radius |
| `R` | disk or sphere radius |
| `r` | radial evaluation coordinate |
| `theta` | angular evaluation coordinate |
| `l` | spherical harmonic degree |
| `mode` | subcase or numeric solver mode selector |
| `coef` | heat-kernel profile coefficient |
| `amp` | amplitude parameter of a PDE profile or mode |
| `m` | mode number |
| `p` | first power or transport coefficient |
| `q` | second power or transport coefficient |
| `w` | Fourier transform frequency |
| `family` | orthogonal basis family (sine, cosine, legendre) |
| `x0` | evaluation or expansion point |
| `N` | orthogonal series truncation order |
| `trig` | annulus trigonometric selector (1 sine, 2 cosine) |
| `case` | PDE or transform subcase selector |
| `f_mode` | unbounded-domain d'Alembert profile family selector |
| `g_mode` | unbounded-domain d'Alembert velocity family selector |
| `kf` | unbounded-domain d'Alembert profile wave number |
| `kg` | unbounded-domain d'Alembert velocity wave number |
| `ampf` | unbounded-domain d'Alembert profile amplitude |
| `ampg` | unbounded-domain d'Alembert velocity amplitude |
| `mf` | finite-domain d'Alembert profile mode |
| `mg` | finite-domain d'Alembert velocity mode |
| `omega` | oscillator natural frequency for impulse response |
| `gain` | impulse response gain |
| `y0` | initial displacement |
| `v0` | initial velocity |
| `base` | geometric base of a Z-transform sequence |
| `scale` | amplitude scale of a Z-transform sequence |
| `z` | Z-transform evaluation variable |
| `sequence` | symbolic discrete sequence expression |
| `shift` | step/impulse shift |
| `s` | Laplace-domain variable or complex frequency |

### `numerical_problem`

Applies to: `num.*`

| Field | Type / meaning |
| --- | --- |
| `f` | univariate/multivariate function expression or callable string |
| `df` | optional derivative expression |
| `a` | interval lower endpoint or left bracket |
| `b` | interval upper endpoint or right bracket |
| `tol` | requested solver tolerance |
| `max_iter` | iteration limit |
| `method` | algorithm selector (bisection, newton, brent, simpson, etc.) |
| `x0` | initial iterate or expansion point |
| `x` | evaluation point |
| `nodes` | interpolation nodes |
| `values` | interpolation values |
| `degree` | polynomial degree or spline order |
| `matrix` | matrix payload or coefficient matrix |
| `beta` | regularization parameter |
| `n` | dimension or count |
| `h` | step size |
| `task` | accuracy/conditioning/grid selector |
| `x1` | second initial iterate for the secant method |
| `rhs` | right-hand side vector for linear systems or least squares |
| `c` | linear or quadratic objective coefficient vector |
| `constraints` | matrix of linear equality constraint rows |
| `points` | number of quadrature nodes |
| `depth` | Romberg extrapolation depth |
| `levels` | number of Richardson extrapolation levels |
| `coef` | nonnegative coefficient parameter for quadrature or conditioning families |
| `A` | quadratic x^2 coefficient |
| `B` | quadratic xy coefficient |
| `C` | quadratic y^2 coefficient |
| `D` | quadratic x linear coefficient |
| `E` | quadratic y linear coefficient |
| `F` | quadratic constant term |
| `diagonal` | tridiagonal matrix diagonal entry |
| `off_diagonal` | tridiagonal matrix off-diagonal entry |
| `matrix_family` | structured matrix family selector |
| `perturbation_exponent` | decimal exponent of the cancellation perturbation |

### `adversarial_problem`

Applies to: `adv.*`

| Field | Type / meaning |
| --- | --- |
| `matrix` | matrix payload for conditioning/cancellation probes |
| `rhs` | right-hand side vector |
| `expression` | expression string for domain/syntax/cancellation probes |
| `limits` | asymptotic expansion or tolerance parameter object |
| `a` | first operand or scale |
| `b` | second operand or scale |
| `atol` | absolute tolerance |
| `rtol` | relative tolerance |
| `kind` | probe variant selector |
| `expected_rejection` | boolean indicating malformed input rejection |
| `n` | degree, order, or matrix dimension |
| `x` | real evaluation point or polynomial variable name |
| `nu` | Bessel function order |
| `f` | univariate function expression or family selector |
| `L` | expansion interval length |
| `x0` | series evaluation or expansion point |
| `N` | series truncation or term count |
| `family` | special-function, orthogonal-series, or identity family selector |
| `function` | named special function (erf, erfc) or Taylor function expression |
| `m` | quadratic root magnitude parameter |
| `parameter` | symbolic identity parameter |
| `limit_kind` | closed-form limit family selector |
| `integrand` | antiderivative integrand expression |
| `center` | absolute-value root center |
| `offset` | absolute-value root offset |
| `p` | quartic-substitution quadratic coefficient or root parameter |
| `q` | quartic-substitution squared radius or root parameter |
| `order` | series truncation order or derivative/pole order |
| `singular` | boolean singular-matrix flag |
| `parameters` | array of special-function numeric parameters |
<!-- END SPEC CATALOG -->
