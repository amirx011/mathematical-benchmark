<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# Structured `fields` Contract

Version 1 answers are JSON objects with an optional `fields` object:

```json
{"fields": {"gcd": 42}}
```

Comparators resolve an expected field path against `fields` first, then a
direct top-level answer field, then named answer fields. Expected objects are
partial projections by default: unspecified answer fields are ignored.
Stringified JSON values are parsed when they encode an object or array.

## Ordering markers

- `{"__set__": [e1, e2, ...]}`: unordered set. Duplicate elements in the
  answer are ignored; cardinality is compared after deduplication.
- `{"__multiset__": [e1, e2, ...]}`: unordered multiset. Multiplicity must
  match; elements are paired by bipartite matching using the active numeric
  tolerances.

Use `__set__` for systems whose solutions are distinct mathematical objects and
`__multiset__` for roots that can repeat (for example a double root).

## Canonical field shapes

| Domain | Expected shape |
| --- | --- |
| Systems | `{"solutions": {"__set__": [{"x": 1, "y": 2}, ...]}}` |
| No solution | `{"finite_solutions": []}` or `{"solution_set": []}` |
| Polynomial roots | `{"root_set": [root, ...]}` with repetitions, compared as a multiset |
| GMP | `{"gcd": g}`, `{"gcd_fib": Fg, "cassini": csign}`, `{"is_prime": true}` |
| Modular | `{"inverse": inv}`, `{"x": x, "mod": 1001}` |
| Combinatorics | `{"binomial": c}`, `{"permutations": p}`, `{"derangements": d}`, `{"stirling": s}`, `{"bell": b}`, `{"catalan": c}`, `{"partitions": p}`, `{"coefficients": [...]}` |
| Boolean/relations/sets | `{"outputs": [...], "classification": "...", "satisfiable": true}`, `{"reflexive": ..., "symmetric": ..., "transitive": ..., "antisymmetric": ..., "equivalence": ..., "partial_order": ..., "total_order": ..., "classification": "...", "closure": [[...]]}`, `{"result": [...], "power_set_size": n}` |
| Number theory | `{"totient": phi}`, `{"mobius": mu}`, `{"factors": [[p, e], ...], "factorization": "..."}`, `{"a": a, "mod": m, "totient": phi, "congruence_residue": r}`, `{"jacobi": j, "a": a, "n": n}`, `{"gcd": g, "solvable": true}`, `{"D": D, "count": k, "solutions": [{"x": x, "y": y}]}` |
| Sequences/sums | `{"value": Fn}`, `{"sum": s}` |
| Finite fields | `{"fermat": 1, "wilson_minus_one": true, "p": p, "a": a}`, `{"poly": lhs, "factorization": text, "mod": p}`, `{"legendre": s, "a": a, "p": p}`, `{"primitive_root": r, "p": p}` |
| Quaternions | `{"conjugate": [w, -x, -y, -z]}` |
| Applied ODEs | `{"theta": ..., "omega": ...}`, `{"x": ..., "y": ...}` at the requested `t` |
| Symbolic actions | `{"expanded": ...}`, `{"factored": ...}`, `{"simplified": ...}` or residual-based fields |
| Statistics | `{"pdf": ..., "cdf": ..., "sf": ...}`, `{"mean": ..., "variance": ..., "second_moment": ...}`, `{"statistic": ..., "p_value": ..., "critical_value": ..., "decision": ...}`, `{"confidence_interval": [lo, hi]}`, `{"coefficients": [...], "r_squared": ...}`, `{"median": ..., "q1": ..., "q3": ..., "skewness": ..., "excess_kurtosis": ...}`, `{"mean_x": ..., "mean_y": ..., "covariance": ..., "correlation": ..., "independent": ...}`, `{"posterior": [...]}`, `{"mgf_values": [...]}`, `{"stationary_distribution": [...]}` / `{"distribution_after_steps": [...]}`, `{"value": ...}` |
| Multivariable calculus | `{"value": ..., "gradient": [...], "hessian": [[...]], "laplacian": ...}`, `{"derivative": ...}`, `{"directional": ...}`, `{"dy_dx": ...}`, `{"critical_points": [{"point": [x, y], "classification": "..."}]}`, `{"potential": ..., "vector_field": [...], "divergence": ..., "curl": ...}`, `{"x": ..., "y": ..., "z": ..., "coordinates": [...], "jacobian": [[...]], "jacobian_determinant": ...}`, `{"primal": [...], "multipliers": [...], "objective": ...}`, `{"integral": ...}`, `{"line_integral": ..., "double_integral": ..., "flux": ..., "surface_integral": ..., "volume_integral": ...}` |
| Eigen/special | `{"eigenvalues": [...]}`, `{"value": ..., "series": [...]}` |
| Complex structures | `{"residue": ..., "poles": [...]}`, `{"coefficients": [...]}` |
| Complex analysis | Complex values are `[re, im]` pairs: `{"value": [re, im]}`, `{"modulus": ..., "argument": ...}`, `{"conjugate": [re, -im]}`, `{"root_set": {"__multiset__": [[re, im], ...]}}`, `{"zeros_inside": n}`, `{"sin": ..., "cos": ..., "sinh": ..., "cosh": ..., "ln": ...}`, `{"determinant": ..., "images": [...], "cross_ratio_before": ..., "cross_ratio_after": ..., "fixed_points": {"__multiset__": [...]}}`, `{"f_value": ..., "derivative": ..., "v1_image": ..., "v2_image": ..., "angle_before": ..., "angle_after": ...}`, `{"u_x": ..., "u_y": ..., "v_x": ..., "v_y": ..., "derivative": ...}`, `{"u_x": ..., "u_y": ..., "u_xx": ..., "u_yy": ..., "laplacian": ..., "v": ..., "v_x": ..., "v_y": ...}`, `{"f_at_center": ..., "integral": ...}`, `{"winding_number": n, "integral": ...}`, `{"residue": ..., "pole": ..., "order": n}`, `{"coefficients": [[re, im], ...]}` |
| Discrete/graphs | `{"distance": ... \| null, "path": [...], "reachable": true}`, `{"weight": w, "edges": [...]}`, `{"matrix": [[...]]}`, `{"connected": ...}`, `{"bipartite": ...}`, `{"eulerian": ...}`, `{"spanning_trees": ...}`, `{"chromatic_number": ...}`, `{"order": ..., "element_orders": [...], "abelian": true, "cyclic": true}`, `{"order": ..., "subgroup": [...], "index": ...}`, `{"order": ..., "cycles": ..., "parity": "...", "cycle_text": "..."}` |
| PDE/numerical | PDE: `{"classification": "...", "discriminant": ...}`, `{"value": ..., "decay_rate": ...}`, `{"value": ..., "frequency": ...}`, `{"value": ..., "shock_time": ...}`, `{"constant_term": ..., "cos_coefficients": [...], "sin_coefficients": [...], "value": ...}`, `{"coefficients": [...], "norms": [...], "value": ..., "energy": ...}`, `{"value": ..., "transform_value": ..., "radius": ...}`; numerical: `{"root": ..., "residual": ...}`, `{"root_set": {"__set__": [...]}}`, `{"coefficients": [...], "value": ..., "derivative": ..., "error": ...}`, `{"integral": ..., "error": ...}`, `{"primal": [...], "multipliers": [...], "objective": ...}`, `{"condition_number": ...}`, `{"value": ...}`, `{"residual": ..., "backward_error": ...}`, `{"solution": [...], "residual": ...}`, `{"inverse_matrix": [[...]]}`, `{"P": [[...]], "L": [[...]], "U": [[...]]}`, `{"Q": [[...]], "R": [[...]]}`, `{"L": [[...]]}`, `{"eigenvalues": [...], "eigenvectors": [[...]]}`, `{"singular_values": [...], "condition_number": ...}`; `{"iterations": ..., "error": ...}` |
| Tensors | `{"components": [[[...]]]}` |
| Adversarial | `{"value": ...}`, `{"bessel_j": ..., "bessel_y": ...}`, `{"coefficients": [...]}`, `{"root_set": {"__set__": [...]}}`, `{"rejected": true, "classification": "..."}`, `{"residual": ...}`, `{"elementary": ..., "classification": "elementary|non_elementary"}`, `{"inverse_matrix": [[...]], "condition_number": ..., "residual": ...}`, `{"singular": true}` |
| Existing-domain extensions | algebra: `{"factored": {"leading": l, "roots": [...]}, "residual": 0}`, `{"expanded": {"coefficients": [...]}, "value": ...}`, `{"simplified": {"residual": 0}, "value": ...}`, `{"coefficients": [...], "value": ...}`, `{"root_set": [...], "value": ..., "residual": 0}`, `{"bounds": [lo, hi], "residual": 0, "value": ...}`, `{"sum": s, "value": s}`, `{"solutions": [...], "value": ...}`, `{"unsupported": true, "classification": "unsupported_expected", "reason": "..."}`; calculus: `{"value": ..., "residual": ...}`, `{"classification": "continuous_differentiable", "derivative": ..., "value": ...}`, `{"derivative": ..., "residual": ...}`, `{"classification": "power_rule|non_elementary|...", "residual": 0, "value": ...}`, `{"elementary": false, "classification": "non_elementary", "value": ...}`, `{"convergent": true, "divergent": false, "value": ...}`, `{"classification": "...", "convergent": false, "divergent": true, "value": ...}`, `{"coefficients": [...], "residual": 0, "value": ...}`, `{"radius": r, "residual": 0, "value": ...}`, `{"classification": "...", "critical_points": [...], "derivative": ..., "value": ...}`, `{"distance": ..., "residual": 0, "trace": ..., "value": ...}`, `{"residual": 0, "value": ..., "volume": ...}`, `{"convergent": true, "sum": s, "value": s}`; ODE: `{"residual": ..., "value": ...}` plus optional `derivative`, `omega`, `solution`, `error`, `coefficients`, `wronskian`, `classification`; geometry: `{"classification": "...", "point": [x, y], "value": ...}`, `{"inradius": ..., "perimeter": ..., "value": ...}`, `{"area": ..., "value": ...}`, `{"distance": ..., "value": ...}`, `{"perimeter": ..., "value": ...}`, `{"classification": "...", "surface_area": ..., "value": ...}`, `{"cross": [...], "surface_area": ..., "value": ...}`, `{"point": [...], "surface_area": ..., "value": ...}`, `{"distance": ..., "point": [...], "value": ...}`, `{"cross": [...], "distance": ..., "surface_area": ..., "value": ...}`, `{"classification": "...", "trace": ..., "value": ...}`, `{"distance": ..., "error": ..., "value": ...}`, `{"area": ..., "distance": ..., "matrix": [[...]], "point": [...], "surface_area": ..., "trace": ..., "value": ...}`, `{"surface_area": ..., "value": ...}`, `{"area": ..., "perimeter": ..., "value": ...}`, `{"length": ..., "value": ...}`, `{"radius": ..., "surface_area": ..., "value": ...}`; linear algebra: `{"trace": ..., "value": ...}`, `{"matrix": [[...]], "value": ...}`, `{"residual": ..., "solution": [...], "value": ...}`, `{"error": ..., "solution": [...], "value": ...}`, `{"distance": ..., "norm": ..., "value": ...}`, `{"matrix": [[...]], "trace": ...}`, `{"eigenvalues": [...], "trace": ..., "value": ...}`, `{"classification": "...", "matrix": [[...]], "trace": ..., "value": ...}`, `{"matrix_p": [[...]], "matrix_q": [[...]], "value": ...}`, `{"condition_number": ..., "matrix": [[...]], "value": ...}`, `{"norm": ..., "trace": ..., "value": ...}` |

Adapters must emit structured values rather than prose whenever a comparator
requests a structured field. Legacy prose fields may remain as `solution`
text for human display only.

<!-- BEGIN SPEC CATALOG -->
## Complete field catalog

| Marker | Meaning | Example |
| --- | --- | --- |
| `__set__` | Marks an array as an unordered set. Duplicates are ignored and cardinality is compared after deduplication. | `{"__set__": [{"x": 1, "y": 2}, {"x": 3, "y": 4}]}` |
| `__multiset__` | Marks an array as an unordered multiset. Multiplicity is preserved and elements are matched by bipartite matching within tolerance. | `{"__multiset__": [1, 1, 2]}` |

| Field | Type | Description |
| --- | --- | --- |
| `solutions` | array | Canonical solution rows, e.g. [{x:..,y:..,z:..}]. Use __set__ for unordered systems. |
| `finite_solutions` | array | Finite solution set; empty array means no solution. |
| `solution_set` | array | Canonical solution set; empty array means no solution. |
| `root_set` | array | Polynomial roots with multiplicity, as real numbers or [re, im] pairs; unordered matching with tolerance. |
| `gcd` | integer |  |
| `gcd_fib` | integer |  |
| `cassini` | integer | +1 or -1 Cassini sign. |
| `is_prime` | boolean |  |
| `inverse` | integer |  |
| `binomial` | integer |  |
| `permutations` | integer | Exact r-permutations count P(n,r). |
| `derangements` | integer | Subfactorial count !n. |
| `bell` | integer | Bell number B_n. |
| `partitions` | integer | Integer partition count p(n). |
| `value` | number\|string\|array | Scalar, symbolic, or [re, im] complex result. |
| `catalan` | integer |  |
| `stirling` | integer |  |
| `sum` | number\|string |  |
| `fermat` | integer |  |
| `wilson_minus_one` | boolean |  |
| `p` | integer |  |
| `a` | integer |  |
| `poly` | string |  |
| `factorization` | string\|object |  |
| `mod` | integer |  |
| `x` | number\|string | First state component, coordinate, or polynomial variable. |
| `y` | number\|string | Second state component or coordinate. |
| `z` | number\|string | Third coordinate component. |
| `theta` | number | Pendulum angle at the requested time. |
| `omega` | number | Pendulum angular velocity at the requested time. |
| `legendre` | integer | -1, 0 or 1 Legendre symbol. |
| `primitive_root` | integer |  |
| `conjugate` | array | Complex conjugate [re, -im] or quaternion conjugate [w,x,y,z]. |
| `expanded` | object | Expanded expression coefficients or terms. |
| `factored` | object | Factored expression structure. |
| `simplified` | object | Simplified residuals or canonical expression. |
| `convergent` | boolean |  |
| `limit` | number\|string |  |
| `series_value` | number\|string |  |
| `pdf` | number | Probability density or mass function evaluation. |
| `pmf` | number | Discrete probability mass function evaluation. |
| `cdf` | number | Cumulative distribution function value. |
| `sf` | number | Survival (upper-tail) probability value. |
| `probability` | number | Interval, total, or conditional probability value. |
| `quantile` | number | Inverse CDF/quantile value. |
| `mean` | number | Distribution or sample mean. |
| `variance` | number | Distribution or sample variance. |
| `stddev` | number | Standard deviation. |
| `median` | number | Sample median. |
| `q1` | number | Sample first quartile. |
| `q3` | number | Sample third quartile. |
| `skewness` | number | Sample skewness. |
| `excess_kurtosis` | number | Sample excess kurtosis. |
| `correlation` | number | Pearson, Spearman, or derived correlation coefficient. |
| `covariance` | number | Covariance of two discrete random variables. |
| `mean_x` | number | Mean of the first marginal variable. |
| `mean_y` | number | Mean of the second marginal variable. |
| `variance_x` | number | Variance of the first marginal variable. |
| `variance_y` | number | Variance of the second marginal variable. |
| `independent` | boolean | Joint-independence decision. |
| `posterior` | array | Bayesian posterior probability vector. |
| `second_moment` | number | Raw second moment E[X^2]. |
| `third_moment` | number | Raw third moment E[X^3]. |
| `expectation` | number | Expected value of a transformed discrete variable. |
| `mgf_values` | array | Moment-generating function values at requested points. |
| `stationary_distribution` | array | Markov-chain stationary distribution vector. |
| `distribution_after_steps` | array | Markov-chain state distribution after a finite number of steps. |
| `statistic` | number | Test statistic value. |
| `p_value` | number | Hypothesis-test p-value. |
| `critical_value` | number | Critical value at the configured significance level. |
| `decision` | string | Canonical hypothesis-test decision (reject/fail_to_reject). |
| `confidence_interval` | array | Two-element [lower, upper] confidence interval. |
| `coefficients` | array | Fitted model, series, or Laurent coefficients; complex pairs use [re, im]. |
| `r_squared` | number | Coefficient of determination. |
| `deviance` | number | Binomial logistic-regression deviance. |
| `residuals` | array | Regression or numerical residuals. |
| `gradient` | array | Gradient vector components. |
| `hessian` | array | Hessian matrix of second partial derivatives. |
| `jacobian` | array | Jacobian matrix. |
| `divergence` | number\|string | Divergence of a vector field. |
| `curl` | number\|array | Curl vector components, or scalar 2D curl component. |
| `laplacian` | number\|string | Laplacian of a scalar field. |
| `directional` | number | Directional derivative along a normalized direction vector. |
| `derivative` | number\|array | Derivative value at an evaluation point; complex derivatives use [re, im]. |
| `dy_dx` | number | Implicit derivative dy/dx at an evaluation point. |
| `point` | array | Evaluation or equilibrium point coordinates. |
| `classification` | string | Linearized equilibrium, relation, PDE, or boolean-formula classification label. |
| `discriminant` | number | Discriminant B^2 - 4AC for second-order PDE classification. |
| `decay_rate` | number | Exponential decay rate of a heat-series mode. |
| `frequency` | number | Angular oscillation frequency of a wave-series mode. |
| `shock_time` | number | Characteristic shock formation time for a Burgers or quasilinear profile. |
| `constant_term` | number | Constant term a_0/2 of a Fourier series. |
| `cos_coefficients` | array | Ordered cosine Fourier coefficients a_1..a_n. |
| `sin_coefficients` | array | Ordered sine Fourier coefficients b_1..b_n. |
| `norms` | array | Squared norms of an orthogonal basis family. |
| `energy` | number | Signal energy or squared L2 norm used by Parseval identities. |
| `transform_value` | number | Value of the transform-domain product or transformed sequence expression. |
| `critical_points` | array | Array of objects with point and classification fields. |
| `potential` | number\|string\|object | Potential or Hamiltonian value or expression. |
| `vector_field` | array | Vector-field component array. |
| `coordinates` | array | Converted Cartesian coordinate vector. |
| `jacobian_determinant` | number | Determinant of a coordinate-transform Jacobian. |
| `primal` | array | Primal solution vector for constrained optimization. |
| `multipliers` | array | Lagrange multiplier vector for equality constraints. |
| `objective` | number | Objective function value at the solution. |
| `line_integral` | number | Line integral of a vector field along a curve. |
| `double_integral` | number | Double integral over a planar region. |
| `flux` | number | Flux of a vector field through a surface. |
| `surface_integral` | number | Surface integral of a scalar or vector field. |
| `volume_integral` | number | Volume integral of a scalar field. |
| `eigenvalues` | array | Eigenvalue spectrum; real numbers or [re, im] pairs. |
| `eigenvectors` | array | Eigenvector columns/rows. |
| `residue` | number\|string\|array | Complex residue at a pole, scalar or [re, im] pair. |
| `poles` | array | Unordered pole locations. |
| `radius` | number | Convergence or contour radius. |
| `integral` | number\|string\|array | Definite, contour, or numerical integral value; complex contour integrals use [re, im]. |
| `root` | number\|string | Numerical root approximation. |
| `iterations` | integer | Iterations performed by an iterative method. |
| `distance` | number\|null | Graph shortest-path or geometric distance; null when no path is reachable. |
| `path` | array | Graph path vertex sequence. |
| `spanning_trees` | integer | Number of spanning trees. |
| `chromatic_number` | integer | Graph chromatic number. |
| `order` | integer | Group or polynomial order. |
| `subgroup` | array | Subgroup element list. |
| `weight` | integer | Total minimum-spanning-tree edge weight. |
| `edges` | array | Graph edge list, either [u, v] or [u, v, weight]. |
| `matrix` | array | Distance matrix or relation matrix. |
| `connected` | boolean | Undirected graph connectivity decision. |
| `bipartite` | boolean | Graph bipartiteness decision. |
| `eulerian` | boolean | Eulerian-circuit existence decision. |
| `factors` | array | Prime factorization pairs [prime, exponent] or polynomial factors. |
| `totient` | integer | Euler totient function value. |
| `reflexive` | boolean | Relation reflexivity decision. |
| `symmetric` | boolean | Relation symmetry decision. |
| `transitive` | boolean | Relation transitivity decision. |
| `antisymmetric` | boolean | Relation antisymmetry decision. |
| `equivalence` | boolean | Relation equivalence-relation decision. |
| `partial_order` | boolean | Relation partial-order decision. |
| `total_order` | boolean | Relation total-order decision. |
| `closure` | array | Transitive closure matrix of a relation. |
| `abelian` | boolean | Group commutativity decision. |
| `cyclic` | boolean | Group cyclicity decision. |
| `element_orders` | array | Element-order list of a finite group. |
| `index` | integer | Subgroup index in the ambient group. |
| `cycles` | integer | Number of disjoint cycles of a permutation. |
| `parity` | string | Permutation parity label (even or odd). |
| `cycle_text` | string | Canonical 1-based permutation cycle notation. |
| `mobius` | integer | Mobius arithmetic function value in {-1,0,1}. |
| `congruence_residue` | integer | Residue of a^phi(m) modulo m. |
| `jacobi` | integer | Jacobi symbol value in {-1,0,1}. |
| `n` | integer | Integer parameter, size, or modulus. |
| `D` | integer | Pell equation parameter D. |
| `count` | integer | Requested solution count. |
| `solvable` | boolean | Diophantine equation solvability decision. |
| `power_set_size` | integer | Cardinality of the power set. |
| `result` | array | Set-operation result element list. |
| `outputs` | array | Boolean truth-table output column in lexicographic assignment order. |
| `satisfiable` | boolean | Boolean formula satisfiability decision. |
| `reachable` | boolean | Directed graph reachability decision. |
| `components` | array | Constructed tensor or vector components. |
| `error` | number | Numerical error or residual magnitude. |
| `modulus` | number | Magnitude \|z\| of a complex number. |
| `argument` | number | Principal argument Arg(z) in (-pi, pi]. |
| `zeros_inside` | integer | Number of polynomial zeros inside a contour (argument principle). |
| `sin` | array | Complex sine value as [re, im]. |
| `cos` | array | Complex cosine value as [re, im]. |
| `sinh` | array | Complex hyperbolic sine value as [re, im]. |
| `cosh` | array | Complex hyperbolic cosine value as [re, im]. |
| `ln` | array | Principal complex logarithm value as [re, im]. |
| `determinant` | array | Complex determinant of a Mobius transformation matrix as [re, im]. |
| `images` | array | Ordered array of complex image points, each [re, im]. |
| `cross_ratio_before` | array | Cross ratio of the original four points as [re, im]. |
| `cross_ratio_after` | array | Cross ratio of the transformed points as [re, im]. |
| `fixed_points` | array | Mobius fixed points as [re, im] pairs; typically unordered. |
| `f_value` | array | Complex function value at a point as [re, im]. |
| `v1_image` | array | Image of the first tangent vector under a conformal map as [re, im]. |
| `v2_image` | array | Image of the second tangent vector under a conformal map as [re, im]. |
| `angle_before` | number | Signed angle between two tangent vectors before mapping. |
| `angle_after` | number | Signed angle between mapped tangent vectors. |
| `u_x` | number | Partial derivative u_x of a harmonic or analytic real part. |
| `u_y` | number | Partial derivative u_y of a harmonic or analytic real part. |
| `v_x` | number | Partial derivative v_x of a harmonic conjugate or imaginary part. |
| `v_y` | number | Partial derivative v_y of a harmonic conjugate or imaginary part. |
| `u_xx` | number | Second partial derivative u_xx. |
| `u_yy` | number | Second partial derivative u_yy. |
| `v` | number | Harmonic conjugate value at the requested point with v(0,0)=0 normalization. |
| `f_at_center` | array | Holomorphic integrand value at the contour center as [re, im]. |
| `winding_number` | integer | Oriented winding number of a closed contour about a point. |
| `pole` | array | Location of an isolated pole as a [re, im] pair. |
| `residual` | number | Absolute residual, equation error, or composition error magnitude. |
| `solution` | array | Ordered numeric solution vector for linear solves and least-squares fits. |
| `inverse_matrix` | array | Ordered numeric inverse matrix as a 2D row-major array. |
| `condition_number` | number | Relative condition number or singular-value condition number. |
| `backward_error` | number | Normwise backward error of a numerical linear solve. |
| `singular_values` | array | Ordered nonincreasing singular values of a matrix. |
| `P` | array | Row-permutation matrix from a pivoted LU factorization. |
| `L` | array | Unit lower-triangular factor from an LU, Cholesky, or related factorization. |
| `U` | array | Upper-triangular factor from an LU factorization. |
| `Q` | array | Orthonormal Q factor from a QR factorization. |
| `R` | array | Upper-triangular R factor from a QR factorization. |
| `bessel_j` | number | Cylindrical Bessel function J_nu(x) value. |
| `bessel_y` | number | Cylindrical Neumann function Y_nu(x) value. |
| `elementary` | boolean | Whether an antiderivative is elementary. |
| `rejected` | boolean | Whether a malformed or out-of-domain expression is rejected. |
| `singular` | boolean | Whether a matrix is singular and non-invertible. |
| `area` | number | Planar geometric area or region area. |
| `bounds` | array | [lower, upper] interval boundary pair for inequalities or integration ranges. |
| `cross` | number\|array | Cross product vector or signed planar cross-product scalar. |
| `divergent` | boolean | Whether an integral or series diverges. |
| `inradius` | number | Radius of the inscribed circle of a triangle or regular polygon. |
| `length` | number | Curve, segment, arc, or mesh edge length. |
| `matrix_p` | array | Second matrix factor P from a polar, Schur, or generalized factorization. |
| `matrix_q` | array | Orthogonal or unitary matrix factor Q from a Schur, QR, or related factorization. |
| `norm` | number\|string | Norm, magnitude, or normalized value of a vector, matrix, or scalar. |
| `perimeter` | number | Boundary perimeter of a triangle, polygon, clipped region, or convex hull. |
| `surface_area` | number | Surface area of a solid, surface patch, or polyhedron. |
| `trace` | number | Matrix trace or sum of diagonal entries. |
| `volume` | number | Three-dimensional volume of a solid, tetrahedron, or surface of revolution. |
| `wronskian` | number | Wronskian determinant of a function family evaluated at the requested point. |
<!-- END SPEC CATALOG -->
