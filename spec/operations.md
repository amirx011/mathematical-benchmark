<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# Canonical Operations

Version 1 defines the operation names in `operations.json`. Every `ProblemSpec`
uses one of these canonical operation strings (or a documented `calc.<action>`
variant). Suites must not embed engine route names, topic names, or legacy
underscore-prefixed route families.

Each operation entry has a `description` and a `profile`:

- `core`: universal mathematical primitives expected of a general-purpose
  symbolic, numerical, or hybrid engine.
- `extended`: specialized geometry, modeling, or workbench-level operations
  that extend the core mathematical surface.

## Domains

- `calc.*`: symbolic calculus and algebra actions. `calc.evaluate` with
  optional `params.action` is the generic expression entry point. Additional
  atomic calculus operations cover derivatives, integrals, arc length,
  revolution volume, continuity, extrema, tangent/normal lines, series radius
  and Laurent expansions, implicit/parametric derivatives, and Cauchy
  principal values.
- `algebra.*`: atomic algebra extensions for partial fractions, elimination,
  inequalities, and univariate equation solving.
- `linalg.*`: linear algebra decomposition, solving, norms, matrix functions,
  conditioning, regularization/preconditioning, iterative methods, Gram-Schmidt,
  Cholesky, symmetric eigensolvers, and Lyapunov/Sylvester equations.
- `geom.*`: atomic plane/space geometry, triangle/circle primitives, polygons,
  curves, surfaces, differential geometry (fundamental forms, Christoffel
  symbols, metric/curvature, geodesics), coordinate transforms, conics,
  quadrics, projective transforms, Voronoi structures, and solid metrics.
- `ode.*`: initial-value problems (`ode.ivp`, `ode.solve`), numerical ODEs,
  systems, boundary-value problems, phase portraits, stability, Wronskians,
  Laplace-transform IVPs, series solutions, and convergence studies.
- `pde.*`: canonical partial differential equations (`pde.solve`) and atomic
  PDE/transform operations: heat/wave IVPs, Laplace/Poisson/Helmholtz BVP,
  transport, characteristics, classification, Fourier/Laplace/Z transforms,
  convolutions, Parseval identities, disk/annulus/sphere BVP, heat kernels,
  and numerical grid solvers.
- `special.*`: Bessel, Legendre, error/Gaussian functions, and orthogonal
  polynomial series.
- `discrete.*`: exact number theory, combinatorics, finite fields, graphs,
  logic/boolean algebra, relations/sets, groups/permutations, generating
  functions, quadratic residues, and polynomial factorization over finite
  fields.
- `stat.*`: probability distributions, moments, hypothesis tests, confidence
  intervals, regression, descriptive statistics, correlation, conditional/joint
  distributions, Markov chains, proportions, and estimation.
- `mvc.*`: multivariate calculus: partial derivatives, gradients, Hessians,
  Jacobians/coordinate transforms, chain rule, implicit derivatives,
  divergence/curl/Laplacian, multiple/line integrals, critical points,
  Lagrange multipliers, and vector fields.
- `complex.*`: complex arithmetic/roots/powers/transcendentals, Laurent
  series, conformal mappings, branch cuts, contour integrals, residues,
  Cauchy-Riemann, harmonic conjugates, and Mobius transformations.
- `num.*`: numerical root finding, quadrature, interpolation, conditioning,
  optimization, dense linear algebra, numerical differentiation, and
  floating-point analysis.
- `adv.*`: adversarial numerical/symbolic probes (ill-conditioned systems,
  cancellation, overflow/underflow, degenerate geometry, delicate limits,
  special-function gaps, syntax rejection, domain traps, symbolic identities).
- `opt.*`: optimization problems.
- `analysis.complex`: legacy complex-analysis entry point.
- `ineq.verify`: inequality verification.

### Profiles

Every operation declares `"profile": "core"` for universal mathematical
primitives or `"profile": "extended"` for specialized or workbench-level
operations. The additions above are additive to spec version 1; no existing
operation semantics changed.

Each capability ID in an engine manifest must resolve to one or more of these
canonical operations. Adapter manifests are declarative: missing capability
keys report `NOT_IMPLEMENTED`; `NOT_EXPOSED` capabilities must stay unsupported.

<!-- BEGIN SPEC CATALOG -->
## Complete operation catalog

All 281 canonical operations from `operations.json` are listed below with their profile and semantics.

| Operation | Profile | Description |
| --- | --- | --- |
| `engine.info` | core | Adapter handshake returning engine identity, version, and protocol metadata. |
| `calc.evaluate` | core | Symbolic/numeric evaluation, simplification, solving or integration driven by params.expression and optional params.action. |
| `calc.solve_complex` | core | Solve a polynomial equation over the complex numbers. |
| `calc.solve_system` | core | Solve a polynomial or linear system, emitting structured solution rows. |
| `calc.expand` | core | Expand a symbolic expression into an equivalent polynomial or sum form. |
| `calc.factor` | core | Factor a polynomial expression over the rationals. |
| `calc.simplify` | core | Simplify a symbolic expression using canonical algebraic identities. |
| `calc.limit` | core | Compute a one- or two-sided symbolic limit. |
| `calc.series_test` | core | Test convergence of an unbounded series. |
| `calc.sum` | core | Evaluate a finite or unbounded symbolic sum. |
| `calc.taylor` | core | Compute a Taylor or Maclaurin coefficient expansion. |
| `calc.complex_cholesky` | core | Compute a complex Hermitian positive-definite Cholesky factorization. |
| `calc.qconj` | core | Quaternion conjugate. |
| `linalg.solve` | core | Solve a linear system A x = b. |
| `linalg.det` | core | Determinant of a square matrix. |
| `linalg.inverse` | core | Matrix inverse. |
| `linalg.trace` | core | Matrix trace. |
| `linalg.rank` | core | Matrix rank. |
| `linalg.rref` | core | Reduced row echelon form. |
| `linalg.lu` | core | LU decomposition. |
| `linalg.qr` | core | QR decomposition. |
| `linalg.svd` | core | Singular value decomposition. |
| `linalg.power` | core | Matrix power. |
| `linalg.norm` | core | Matrix or vector norm. |
| `linalg.numeric_norm` | core | Numeric matrix or vector norm. |
| `linalg.matrix_multiply` | core | Matrix multiplication. |
| `linalg.tensor_ops` | extended | Hadamard, Kronecker and tensor operations. |
| `linalg.diagonalize` | core | Matrix diagonalization. |
| `linalg.jordan` | extended | Jordan canonical form. |
| `linalg.eigen_transforms` | core | Eigenvalue and eigenvector transforms. |
| `linalg.generalized_eigen` | core | Generalized eigenvalue problem. |
| `linalg.gershgorin` | extended | Gershgorin disc bounds. |
| `linalg.markov` | extended | Markov chain / stochastic matrix analysis. |
| `linalg.orthogonal` | extended | Orthogonalization and orthogonal matrices. |
| `linalg.positive_definite` | core | Positive-definite matrix checks and factorizations. |
| `linalg.least_squares` | core | Least-squares solution. |
| `linalg.low_rank` | extended | Low-rank approximation. |
| `linalg.projection` | core | Orthogonal projection. |
| `linalg.sparse_solve` | core | Sparse linear solve. |
| `linalg.structured` | extended | Structured matrix operations. |
| `linalg.matrix_equations` | extended | Matrix equation solving. |
| `linalg.matrix_functions` | extended | Matrix functions. |
| `linalg.matrix_calculus` | extended | Matrix calculus derivatives. |
| `linalg.complex_hermitian` | extended | Complex Hermitian matrix operations. |
| `linalg.graph` | extended | Graph Laplacian and spectral graph operations. |
| `linalg.perturbation` | extended | Perturbation estimates. |
| `linalg.numeric_eigen` | core | Numeric eigenvalue computation. |
| `linalg.schur_polar` | extended | Schur decomposition and polar decomposition. |
| `geom.point_distance` | core | Euclidean distance and midpoint between two planar points. |
| `geom.section_point` | core | Point dividing a segment in a given ratio, with its midpoint. |
| `geom.betweenness` | core | Betweenness and distances for three collinear points. |
| `geom.point_line_projection` | core | Projection, reflection and distance of a point relative to a line through two points. |
| `geom.line_intersection` | core | Intersection of two non-parallel planar lines given in general form. |
| `geom.line_pair_relation` | core | Angle and parallelism relation for a pair of planar lines. |
| `geom.parallel_line_distance` | core | Distance between two parallel planar lines. |
| `geom.point_segment_distance` | core | Closest point and distance from a point to a segment. |
| `geom.segment_intersection` | core | Intersection point and crossing predicate for two segments. |
| `geom.circle_line_intersection` | core | Intersection chord and center-line distance for a circle and a line. |
| `geom.circle_intersection` | core | Intersection points of two circles. |
| `geom.circumcenter` | core | Circumcenter and radius of a triangle given by three points. |
| `geom.incenter` | core | Incenter and inradius of a triangle given by three points. |
| `geom.orthocenter` | core | Orthocenter of a triangle given by three points. |
| `geom.euler_line` | core | Centroid, circumcenter and orthocenter of a triangle. |
| `geom.triangle_solve` | core | Solve a triangle from side lengths, returning angles, area and perimeter. |
| `geom.polygon_metrics` | core | Polygon area, perimeter, centroid, convexity and optional point location. |
| `geom.point_polygon_distance` | core | Point location and distance to a polygon boundary. |
| `geom.polygon_intersection` | core | Area, perimeter and overlap metrics for two polygons. |
| `geom.polygon_union` | core | Area metrics for the union of two polygons. |
| `geom.convex_hull` | core | Convex hull area and perimeter of a planar point set. |
| `geom.bounding_box` | core | Axis-aligned bounding box of a planar point set. |
| `geom.polyline_turning` | core | Total turning angle of a closed or open polyline. |
| `geom.tetrahedron_metrics` | core | Volume and face areas of a tetrahedron given by four 3D vertices. |
| `geom.vectors_3d` | core | 3D vector dot product, cross product, angle and projection. |
| `geom.line_plane_3d` | core | 3D line and plane geometry, intersections and distances. |
| `geom.transform_2d` | core | 2D affine transforms. |
| `geom.transform_3d` | core | 3D rigid/affine transforms. |
| `geom.complex_plane` | extended | Complex-plane geometry. |
| `geom.arc_reparam` | extended | Arc-length reparameterization. |
| `geom.curve_2d_diff` | extended | 2D curve differential geometry. |
| `geom.bezier_spline` | extended | Bezier and spline curves. |
| `geom.frenet_3d` | extended | 3D Frenet frame and curvature. |
| `geom.conic_properties` | extended | Conic properties. |
| `geom.sphere_3d` | core | Sphere geometry. |
| `geom.surface_curvature` | extended | Surface curvature. |
| `geom.resultant_elim` | extended | Resultant and elimination geometry. |
| `ode.solve` | core | Direct symbolic ODE solve from canonical text input. |
| `ode.ivp` | core | Solve an explicit initial-value ODE problem and return its symbolic solution. |
| `ode.numeric` | core | Numeric ODE IVP integration over an interval. |
| `ode.numeric_system` | core | Numeric ODE system integration. |
| `ode.stiff` | extended | Stiff ODE integration. |
| `ode.series_solution` | extended | Power-series solution of a linear ODE. |
| `ode.nonlinear_pendulum` | extended | Nonlinear pendulum ODE. |
| `ode.predator_prey` | extended | Predator-prey ODE system. |
| `ode.bvp_symbolic` | extended | Symbolic boundary-value problem. |
| `ode.bvp_nonhomogeneous` | extended | Nonhomogeneous boundary-value problem. |
| `ode.sturm_liouville` | extended | Sturm-Liouville eigenproblem. |
| `ode.numerical_convergence` | core | Numerical convergence study for an ODE integrator. |
| `ode.complex` | extended | Complex ODE methods. |
| `ode.dde` | extended | Delay differential equations. |
| `pde.solve` | extended | Solve an explicit partial differential equation with boundary and initial data. |
| `discrete.gcd` | core | GCD, Fibonacci GCD, primality and integer roots. |
| `discrete.modinv` | core | Modular inverse and modular arithmetic. |
| `discrete.crt` | core | Chinese remainder theorem solution. |
| `discrete.isprime` | core | Primality tests and Fermat/Wilson identities. |
| `discrete.combinations` | core | Binomial and multinomial coefficients. |
| `discrete.catalan` | extended | Catalan numbers. |
| `discrete.stirling` | extended | Stirling numbers. |
| `discrete.recurrence` | extended | Linear recurrence sequences. |
| `discrete.finite_field` | core | Finite-field arithmetic, polynomial factorization and primitive roots. |
| `opt.convex_2d` | extended | 2D convex optimization. |
| `opt.kkt_qp` | extended | KKT quadratic programming. |
| `opt.rayleigh` | extended | Rayleigh quotient optimization. |
| `analysis.complex` | extended | Complex analysis topics. |
| `ineq.verify` | core | Inequality verification. |
| `algebra.apart` | extended | Partial-fraction decomposition of a rational expression. |
| `algebra.eliminate` | extended | Eliminate variables using resultants or Groebner bases. |
| `algebra.solve_inequality` | core | Solve a univariate inequality and return its interval solution set. |
| `algebra.solve_equation` | core | Solve a univariate rational, radical, absolute-value, or transcendental equation. |
| `ode.system_solve` | core | Solve a linear or nonlinear system of ordinary differential equations. |
| `ode.wronskian` | core | Compute the Wronskian of a list of functions. |
| `ode.phase_portrait` | extended | Compute phase-plane equilibrium, stability, and trajectory invariants. |
| `ode.stability` | extended | Analyze local or Lyapunov stability of an ODE or equilibrium. |
| `ode.bvp_two_point` | extended | Solve a two-point boundary-value problem numerically or symbolically. |
| `ode.laplace_solve` | extended | Solve a linear initial-value ODE using Laplace transforms. |
| `special.bessel` | core | Evaluate Bessel or modified Bessel functions and recurrence identities. |
| `special.legendre` | core | Evaluate Legendre or associated Legendre functions and recurrence identities. |
| `special.erf` | core | Evaluate error, complementary error, and Gaussian-integral functions. |
| `special.orthogonal_series` | extended | Expand a function in a classical orthogonal-polynomial series. |
| `geom.barycentric` | core | Barycentric coordinates and weighted triangle interpolation. |
| `geom.circle_power` | core | Power of a point, radical axis, and circle incidence invariants. |
| `geom.conic_classify` | core | Classify a general conic from its quadratic coefficients. |
| `geom.coordinate_transform` | core | Convert coordinates between Cartesian, polar, cylindrical, and spherical systems. |
| `geom.surface_fundamental` | extended | Compute first and second fundamental forms of a parametric surface. |
| `geom.christoffel_symbols` | extended | Compute Christoffel symbols and covariant derivatives of a metric. |
| `geom.riemann_metric` | extended | Compute Riemann-curvature or metric tensor invariants of a surface. |
| `geom.geodesic` | extended | Compute geodesic equations or geodesic trajectories on a surface. |
| `geom.surface_tangent` | extended | Compute tangent and normal vectors to a parametric surface. |
| `geom.surface_global` | extended | Compute global surface invariants such as area, boundary, and total curvature. |
| `geom.isocline` | extended | Compute isoclines and slope-field geometry of a planar ODE. |
| `geom.least_squares_fit` | core | Fit polynomial or affine geometric models by least squares. |
| `geom.line_2d` | core | Planar line geometry including distance, angle, and intersection. |
| `geom.mesh_simplify` | extended | Simplify a polygonal or triangular mesh to a target element count. |
| `geom.osculating_circle` | extended | Compute osculating circles, curvature, and evolute of a planar curve. |
| `geom.phase_geometry` | extended | Phase-plane geometry for a planar vector field or ODE system. |
| `geom.polygon_clip` | core | Clip polygons against a convex window and return the clipped boundary. |
| `geom.projective_transform` | extended | Projective plane transformations, cross-ratios, and incidence invariants. |
| `geom.quadratic_form` | core | Classify and diagonalize planar or spatial quadratic forms. |
| `geom.quadric_classify` | extended | Classify a three-dimensional quadric from its implicit coefficients. |
| `geom.similarity_ratio` | core | Compute similarity ratios and geometric scaling factors. |
| `geom.so3_interpolation` | extended | Interpolate spatial rotations on SO(3) using slerp or Euler/quaternion maps. |
| `geom.solid_metrics` | core | Compute volume, surface area, and invariants of three-dimensional solids. |
| `geom.centroid` | core | Compute centroid or area-weighted center of a geometric figure. |
| `geom.voronoi_diagram` | extended | Compute planar Voronoi or Delaunay nearest-neighbor structures. |
| `linalg.cholesky` | core | Cholesky factorization of a Hermitian positive-definite matrix. |
| `linalg.transpose` | core | Matrix transpose or conjugate transpose. |
| `linalg.symmetric_eigen` | core | Eigenvalues and eigenvectors of a symmetric or Hermitian matrix. |
| `linalg.iterative_eigen` | extended | Iterative approximation of dominant eigenvalues and eigenvectors. |
| `linalg.iterative_solve` | extended | Iterative linear-system solution methods. |
| `linalg.conditioning` | core | Condition numbers, backward-error bounds, and perturbation sensitivity. |
| `linalg.regularization` | extended | Regularized linear least-squares systems such as Tikhonov or ridge solvers. |
| `linalg.preconditioning` | extended | Construct or apply a preconditioner for iterative linear solvers. |
| `linalg.matrix_exponential` | core | Compute the matrix exponential or a related matrix function. |
| `linalg.lyapunov` | extended | Solve a continuous or discrete Lyapunov matrix equation. |
| `linalg.sylvester` | extended | Solve a Sylvester matrix equation. |
| `linalg.gram_schmidt` | core | Orthonormalize a vector set using Gram-Schmidt or modified Gram-Schmidt. |
| `calc.derivative` | core | Compute explicit, implicit, parametric, or higher-order derivatives. |
| `calc.integral` | core | Compute definite, indefinite, improper, singular, or principal-value integrals. |
| `calc.principal_value` | extended | Compute a Cauchy principal value integral. |
| `calc.arc_length` | core | Compute arc length of a planar or spatial curve. |
| `calc.volume_of_revolution` | core | Compute volume generated by rotating a planar region about an axis. |
| `calc.continuity` | core | Analyze continuity, differentiability, and one-sided behavior at a point. |
| `calc.extrema` | core | Find critical points, extrema, and concavity intervals of a univariate function. |
| `calc.tangent_line` | core | Compute tangent and normal lines to a curve at a point. |
| `calc.series_radius` | core | Compute convergence radius and interval of a power series. |
| `calc.laurent_series` | extended | Compute Laurent or Frobenius series expansions around a singular point. |
| `calc.implicit_derivative` | core | Compute derivatives defined implicitly by an equation. |
| `calc.parametric_derivative` | core | Compute derivatives of parametrically defined curves. |
| `stat.pdf` | core | Probability mass or density function evaluation for a named distribution. |
| `stat.cdf` | core | Cumulative distribution, survival, or quantile function evaluation. |
| `stat.quantile` | core | Distribution quantile or inverse cumulative probability evaluation. |
| `stat.moments` | core | Distribution moments, expectation, variance, and moment-generating functions. |
| `stat.hypothesis_test` | core | Compute a test statistic, p-value, critical value, and rejection decision. |
| `stat.confidence_interval` | core | Compute a confidence interval for a population parameter. |
| `stat.regression` | core | Fit simple, multiple, or polynomial ordinary least-squares regression models. |
| `stat.descriptive` | core | Compute descriptive statistics of a sample or dataset. |
| `stat.correlation` | core | Compute Pearson, Spearman, or rank correlation coefficients. |
| `stat.conditional_probability` | core | Compute Bayesian posterior, total probability, and conditional probabilities. |
| `stat.joint_distribution` | core | Compute joint, marginal, covariance, and conditional distribution summaries. |
| `stat.markov_chain` | extended | Compute Markov-chain transition, absorption, and stationary quantities. |
| `stat.proportion_test` | core | Perform a hypothesis test or interval estimate for a proportion. |
| `stat.estimation` | core | Compute point or interval parameter estimators from data. |
| `mvc.gradient` | core | Compute the gradient of a multivariate scalar function. |
| `mvc.partial_derivative` | core | Compute partial derivatives of a multivariate function. |
| `mvc.hessian` | core | Compute the Hessian matrix of second partial derivatives. |
| `mvc.jacobian` | core | Compute the Jacobian matrix of a vector-valued map or coordinate transform. |
| `mvc.chain_rule` | core | Apply the multivariate chain rule to composite functions. |
| `mvc.implicit_derivative` | core | Compute multivariate derivatives defined implicitly. |
| `mvc.divergence` | core | Compute divergence of a vector field. |
| `mvc.curl` | core | Compute curl of a three-dimensional vector field. |
| `mvc.laplacian` | core | Compute the Laplacian of a scalar field. |
| `mvc.multiple_integral` | core | Compute multiple integrals over planar or spatial regions. |
| `mvc.line_integral` | extended | Compute scalar or vector line integrals along a curve. |
| `mvc.critical_points` | core | Classify critical points and saddle points of a multivariate function. |
| `mvc.lagrange_multipliers` | extended | Solve constrained optimization problems using Lagrange multipliers. |
| `mvc.vector_field` | core | Compute vector-field potentials, fluxes, and Hamiltonian gradients. |
| `mvc.coordinate_transform` | core | Transform derivatives and Jacobians between coordinate systems. |
| `discrete.graph_paths` | core | Compute shortest paths, distances, and path properties in a graph. |
| `discrete.spanning_tree` | core | Compute spanning-tree counts, Laplacian invariants, and tree structure. |
| `discrete.graph_structure` | core | Compute graph connectedness, degrees, and structural invariants. |
| `discrete.graph_coloring` | extended | Compute chromatic number or colorings of a graph. |
| `discrete.logic_sat` | core | Evaluate propositional formulas, satisfiability, and normal-form operations. |
| `discrete.boolean_expression` | core | Evaluate boolean algebra expressions and truth assignments. |
| `discrete.relation` | core | Compute properties of binary relations and directed graphs. |
| `discrete.set_operations` | core | Compute union, intersection, difference, and set identities. |
| `discrete.group_order` | core | Compute group order, element orders, and group structure invariants. |
| `discrete.permutation_group` | core | Compute permutation group closure, cycle structure, and orbits. |
| `discrete.subgroup` | extended | Enumerate or test subgroups generated by a set of elements. |
| `discrete.euler_phi` | core | Compute Euler totient and related multiplicative arithmetic functions. |
| `discrete.factorization` | core | Compute prime factorization and divisor structure of an integer. |
| `discrete.mobius` | extended | Compute the Moebius function and divisor-sum identities. |
| `discrete.modular_power` | core | Compute modular powers and Fermat/Wilson/Euler identities. |
| `discrete.diophantine` | core | Solve linear, Pell, and related Diophantine equations. |
| `discrete.partitions` | extended | Compute integer partitions, Bell numbers, derangements, and related enumerations. |
| `discrete.permutations` | core | Count permutations, r-permutations, and combinatorial orderings. |
| `discrete.generating_function` | extended | Construct and convolve ordinary or exponential generating functions. |
| `discrete.quadratic_residues` | core | Compute Legendre/Jacobi symbols, quadratic residues, and roots mod p. |
| `discrete.primitive_root` | core | Find primitive roots modulo a prime or prime power. |
| `discrete.polynomial_factorization` | core | Factor polynomials over a prime finite field. |
| `complex.arithmetic` | core | Complex arithmetic, modulus, argument, conjugate, and division. |
| `complex.roots` | core | Compute polynomial complex roots or roots of unity. |
| `complex.powers` | core | Compute complex powers, roots, and De Moivre identities. |
| `complex.transcendental` | extended | Evaluate and simplify complex elementary transcendental functions. |
| `complex.laurent` | core | Compute Laurent series, poles, and order of singularities. |
| `complex.conformal` | core | Analyze conformal mappings, angles, and local scale factors. |
| `complex.branch_cut` | core | Analyze branch cuts and branch choices of multi-valued complex functions. |
| `complex.contour_integral` | core | Evaluate complex contour integrals and Cauchy integral formulas. |
| `complex.residue` | core | Compute residues at isolated poles and the residue theorem. |
| `complex.cauchy_riemann` | core | Verify Cauchy-Riemann equations and analyticity. |
| `complex.harmonic_conjugate` | extended | Find harmonic conjugates and analytic completions of harmonic functions. |
| `complex.mobius` | extended | Analyze Mobius transformations, cross-ratios, and fixed points. |
| `pde.heat_ivp` | core | Solve a heat-equation initial-boundary-value problem. |
| `pde.wave_ivp` | core | Solve a wave-equation initial-boundary-value problem. |
| `pde.laplace_bvp` | core | Solve a Laplace boundary-value problem in a rectangular or radial domain. |
| `pde.transport` | core | Solve first-order transport or advection equations by characteristics. |
| `pde.classify` | core | Classify second-order PDEs as elliptic, parabolic, or hyperbolic. |
| `pde.fourier_series` | core | Compute Fourier series coefficients and truncated series values. |
| `pde.fourier_transform` | core | Compute Fourier transforms and inverse transforms. |
| `pde.laplace_transform` | core | Compute Laplace transforms of functions, derivatives, and steps/impulses. |
| `pde.inverse_laplace` | core | Compute inverse Laplace transforms and series solutions. |
| `pde.z_transform` | core | Compute Z transforms and inverse Z transforms of discrete sequences. |
| `pde.convolution` | core | Compute continuous or discrete convolutions and convolution theorem identities. |
| `pde.parseval` | core | Verify Parseval identities for Fourier or orthogonal expansions. |
| `pde.helmholtz` | extended | Solve Helmholtz boundary-value problems on rectangular domains. |
| `pde.poisson_bvp` | core | Solve Poisson boundary-value problems symbolically or numerically. |
| `pde.characteristics` | core | Solve first-order PDEs using characteristics or quasi-linear methods. |
| `pde.burgers` | extended | Solve viscous or inviscid Burgers equations. |
| `pde.heat_kernel` | extended | Compute heat-kernel evolution and fundamental-solution quantities. |
| `pde.disk_bvp` | extended | Solve harmonic boundary-value problems on a disk. |
| `pde.annulus_bvp` | extended | Solve boundary-value problems on an annulus. |
| `pde.sphere_bvp` | extended | Solve boundary-value problems on a spherical surface. |
| `pde.heat_numeric` | extended | Numerically solve the heat equation on a spatial grid. |
| `pde.wave_numeric` | extended | Numerically solve the wave equation on a spatial grid. |
| `pde.mol` | extended | Solve a PDE using the method of lines. |
| `num.root_finding` | core | Find real or complex roots using bisection, Newton, secant, Brent, or multi-root methods. |
| `num.quadrature` | core | Compute numerical integrals using quadrature rules. |
| `num.interpolation` | core | Construct and evaluate polynomial, Chebyshev, Newton, Lagrange, or spline interpolants. |
| `num.conditioning` | core | Analyze floating-point conditioning, cancellation, and backward error. |
| `num.optimization` | core | Solve numerical unconstrained, constrained, linear, or quadratic optimization problems. |
| `num.linear_algebra` | core | Perform numerical matrix factorizations and linear-system solves. |
| `num.differentiation` | core | Compute numerical derivatives using forward, central, or Richardson schemes. |
| `num.floating_point` | extended | Analyze floating-point error, precision, and overflow/underflow behavior. |
| `adv.ill_conditioned` | core | Evaluate or solve ill-conditioned linear systems with certified error bounds. |
| `adv.cancellation` | core | Detect and evaluate catastrophic cancellation cases. |
| `adv.overflow_underflow` | core | Detect and handle overflow, underflow, and extreme-exponent arithmetic. |
| `adv.degenerate_geom` | core | Handle degenerate geometric configurations and singularity traps. |
| `adv.numeric_limit` | extended | Evaluate numerically delicate limits and asymptotic behavior. |
| `adv.special_function_gap` | extended | Probe special-function coverage boundaries and unsupported forms. |
| `adv.syntax_rejection` | core | Reject malformed or ambiguous mathematical syntax deterministically. |
| `adv.domain_trap` | core | Detect branch, domain, and singularity traps in symbolic evaluation. |
| `adv.symbolic_identity` | core | Verify or refute delicate symbolic identities. |
| `adv.symbolic_stress` | extended | Stress symbolic engines with adversarial CAS identity cases. |
<!-- END SPEC CATALOG -->
