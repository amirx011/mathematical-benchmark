<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# Phase 0 Inventory & Overlap Audit

This audit catalogs the **30,000 tests / 335 domain-category pairs** in the
30k source corpus, classifies them into new domains versus existing-domain
extensions, records source-side unsupported markers, maps every source category
to canonical atomic operations in `spec/operations.json`, and proves that the
planned destination ID ranges do not collide with the preserved 3,500-test
baseline.

## Corpus totals and domain classification

There are **335 domain-category pairs** but **331 unique category names**: four
names occur in both `ADV` and `ODE` (`bessel_series`, `orthogonal_series`,
`special_bessel`, `special_legendre`). New suite categories will be
domain-qualified where needed so manifest capability keys stay unambiguous.

| Source code | Canonical domain | Classification | Source tests | Categories | Source unsupported | Destination prefix | Destination IDs | Phase |
|---|---|---|---:|---:|---:|---|---|---|
| `ALG` | `algebra` | Existing extension | 3,500 | 14 | 0 | `ALG-` | `ALG-1001..4500` | 2 |
| `ODE` | `ode` | Existing extension | 3,500 | 69 | 0 | `ODE-` | `ODE-1001..4500` | 2 |
| `GEO` | `geometry` | Existing extension | 2,500 | 42 | 0 | `GEO-` | `GEO-0501..3000` | 2 |
| `LA` | `linear_algebra` | Existing extension | 3,500 | 42 | 0 | `LA-` | `LA-1001..4500` | 2 |
| `CAL` | `calculus` | Existing `calc.*` extension (new domain bucket) | 4,000 | 19 | 0 | `CAL-` | `CAL-0001..4000` | 2 |
| `STA` | `statistics` | New domain | 2,000 | 9 | 0 | `STA-` | `STA-0001..2000` | 1.1 |
| `MVC` | `multivariable_calculus` | New domain | 2,000 | 10 | 140 | `MVC-` | `MVC-0001..2000` | 1.2 |
| `DSC` | `discrete` | New domain | 2,500 | 35 | 225 | `DSC-` | `DSC-0001..2500` | 1.3 |
| `CMP` | `complex_analysis` | New domain | 2,000 | 17 | 160 | `CMP-` | `CMP-0001..2000` | 1.4 |
| `PDE` | `pde` | New domain | 1,500 | 30 | 60 | `PDE-` | `PDE-0001..1500` | 1.5 |
| `NUM` | `numerical` | New domain | 1,500 | 32 | 1,180 | `NUM-` | `NUM-0001..1500` | 1.6 |
| `ADV` | `adversarial` | New domain | 1,500 | 16 | 60 | `ADV-` | `ADV-0001..1500` | 1.7 |
| **Total** | | | **30,000** | **335 pairs / 331 names** | **1,825** | | | |

Phase 1 adds **13,000** tests in 7 net-new domains; Phase 2 adds **17,000**
tests in 5 existing-domain extensions. Final registered corpus target:
**3,500 + 13,000 + 17,000 = 33,500 tests**.

## ID collision proof

Baseline IDs remain fixed and are never renumbered or reused:

- `ALG-0001..1000` is disjoint from `ALG-1001..4500`.
- `ODE-0001..1000` is disjoint from `ODE-1001..4500`.
- `GEO-0001..0500` is disjoint from `GEO-0501..3000`.
- `LA-0001..1000` is disjoint from `LA-1001..4500`.
- `CAL`, `STA`, `MVC`, `DSC`, `CMP`, `PDE`, `NUM`, and `ADV` prefixes are not
  used by the baseline, so all of their ranges are collision-free.

`domain_id_prefix()` in `include/framework.hpp` now maps all twelve canonical
domains explicitly, and `dataset_file_for_domain()` maps them to
`<domain>_tests.json`.

## Source oracle-kind profile

Source oracle tags (before canonicalization into independent C++/Boost/GSL/GMP/
MPFR oracles) break down as follows:

- `ALG`: `roots` 1,030; `unsupported_expected` 320; `factor_complete`,
  `expand_poly`, `simplify_equiv`, `apart_fraction` 250 each; `assignment_set`
  500; `inequality` 250; `sum_finite` 200; `elimination` 100; `trig_family`
  100.
- `ODE`: `ode_scalar_kind` 1,390; `ode_expr_sample` 235; `ode_special_value`
  240; `ode_first_order` 245; `ode_residual` 220; `ode_linear_residual` 178;
  `ode_phi_matrix` 180; `ode_system_rk4` 60; `ode_string_kind` 60; `ode_sturm`
  60; plus system, series, stability, Wronskian, Laplace, complex, DDE, and
  phase-portrait oracle tags.
- `GEO`: `geo_checks` 2,500.
- `LA`: `la_matrix` 1,750; `la_det` 220; `la_scalar` 260; `la_sparse_solve`
  200; `la_tensor` 150; `la_perturbation` 160; `la_lyapunov` 120; `la_iterative`
  100; plus iterative, Krylov, preconditioning, low-rank, regularization,
  Gershgorin, structured, Markov, orthogonal, eigen-transform, and
  matrix-calculus oracle tags.
- `CAL`: `cal_definite` 650; `cal_limit` 600; `antiderivative` 400; `diff` 370;
  `taylor` 250; `cal_continuity` 200; `cal_integral_app`, `cal_tangent` 150/160;
  `cal_optimize` 140; `cal_series_*`, `cal_pv`, `cal_implicit`, `cal_param`,
  sums, and behaviour tags.
- `STA`: `sta_continuous` 420; `sta_test` 410; `sta_discrete` 360; `sta_ci` 90;
  `sta_describe` 80; `sta_proptest` 80; `sta_bayes`/`sta_total` 70 each;
  `sta_joint`/`sta_markov`/`sta_estimate` 60 each; correlation, regression,
  regression-multiple, MGF, and expectation tags.
- `MVC`: `mvc_partial` 620; `mvc_integral` 260; `mvc_critical` 200;
  `mvc_kkt` 200; `mvc_implicit`, `mvc_potential`, `mvc_coords` 160 each;
  `diff` 100; `none` 140 (unsupported markers).
- `DSC`: `dsc_topic` 2,255; `dsc_jacobi` 20; `none` 225 (unsupported markers).
- `CMP`: `complex_equiv` 1,060; `roots` 271; Mobius/conformal/Cauchy-Riemann/
  harmonic/transcendental/Cauchy-integral/residue topic tags; `none` 160.
- `PDE`: classification, first-order, characteristics, separation, heat/wave/
  Laplace series, heat kernel, disk/annulus/sphere, Burgers, quasilinear, heat/
  wave/Poisson/MOL numerics, Laplace/Fourier/Z transforms, convolution,
  Parseval, Helmholtz, D'Alembert, step/impulse, and derivative-transform tags.
- `NUM`: `none` 1,180 (source-side unsupported markers); root-finding, LP, QP,
  convex quadratic, matrix solve/inverse/LU/QR/Cholesky/eigen/SVD/least-squares
  tags.
- `ADV`: `adv_numeric` 250; `adv_legendre` 240; `adv_bessel` 200; `adv_gaussian`
  150; `roots` 122; `adv_orthogonal_series` 100; `expr_equiv` 83;
  `adv_expected_reject` 80; `adv_bessel_series` 70; `antiderivative` 64;
  `adv_domain_trap` 54; `adv_matrix_trap` 20; plus limit, Taylor, scalar-topic,
  and `none` tags.

## Canonical category-to-operation mapping

Every one of the 335 source categories maps to one or more curated atomic
operations. The mapping below uses only operations present in
`spec/operations.json`; no source category receives a named textbook-topic or
workbench operation.

### ALG (14 categories)

- `algebra.apart`: `apart`
- `algebra.eliminate`: `elimination_groebner`
- `algebra.solve_equation`: `roots_polynomial`, `roots_quadratic`, `roots_rational_radical_abs`, `transcendental_equations`
- `algebra.solve_inequality`: `inequalities`
- `calc.expand`: `expand`
- `calc.factor`: `factor`
- `calc.simplify`: `simplify`
- `calc.solve_system`: `linear_systems`, `multivariate_systems`, `multivariate_unsupported`
- `calc.sum`: `sums`

### ODE (69 categories)

- `ode.bvp_two_point`: `bvp_two_point`
- `ode.complex`: `complex_ode`
- `ode.dde`: `dde`
- `ode.ivp`: `circuit`, `cooling`, `falling_body`, `mixing`, `spring_mass`, `torricelli`
- `ode.laplace_solve`: `laplace_ivp`
- `ode.nonlinear_pendulum`: `nonlinear_pendulum`
- `ode.numeric`: `boundary_layer`, `euler`, `heun`, `multistep`, `ode_numeric`, `rk4`
- `ode.numeric_system`: `system_rk4`
- `ode.numerical_convergence`: `error_convergence`
- `ode.phase_portrait`: `phase_portrait`
- `ode.predator_prey`: `predator_prey`
- `ode.series_solution`: `bessel_series`, `series_frobenius`, `series_power`, `series_singular_points`
- `ode.solve`: `allee_effect`, `bernoulli`, `clairaut`, `d_operator`, `direct_integration`, `euler_equations`, `exact`, `growth_decay`, `higher_order`, `homogeneous`, `integrating_factor`, `kamke_corpus`, `linear`, `linear_cc`, `linear_higher`, `logistic`, `logistic_harvesting`, `ode_linear`, `quadratic_drag`, `reduction_of_order`, `riccati`, `separable`, `singular_solutions`, `undetermined_coefficients`, `variation_of_parameters`
- `ode.stability`: `nonlinear_stability`
- `ode.stiff`: `ode_stiff`
- `ode.sturm_liouville`: `sturm_liouville`
- `ode.system_solve`: `coupled_oscillators`, `coupled_systems_nd`, `linear_system`, `matrix_eigen`, `multi_tank_mixing`, `seir`, `sir`, `system_complex_eigen`, `system_fundamental`, `system_nonhomogeneous`, `system_repeated`, `system_theory`
- `ode.wronskian`: `wronskian`
- `special.bessel`: `special_bessel`
- `special.legendre`: `special_legendre`
- `special.orthogonal_series`: `orthogonal_series`

### GEO (42 categories)

- `geom.arc_reparam`: `geom_arc_reparam`
- `geom.barycentric`: `geom_barycentric`
- `geom.barycentric, geom.centroid, geom.circumcenter, geom.incenter, geom.orthocenter`: `geom_triangle_centers`
- `geom.bezier_spline`: `geom_bezier_spline`
- `geom.christoffel_symbols`: `geom_christoffel`
- `geom.circle_power, geom.circle_intersection, geom.circle_line_intersection`: `geom_circle_theorems`
- `geom.conic_classify`: `geom_conic_classify`
- `geom.conic_properties`: `geom_conic_properties`
- `geom.convex_hull`: `geom_convex_hull`
- `geom.coordinate_transform`: `geom_coords_convert`
- `geom.curve_2d_diff`: `geom_curve_2d_diff`
- `geom.frenet_3d`: `geom_frenet_3d`
- `geom.geodesic`: `geom_geodesics`
- `geom.isocline`: `geom_isoclines`
- `geom.least_squares_fit`: `geom_least_squares_fit`
- `geom.line_2d`: `geom_line_2d`
- `geom.line_plane_3d`: `geom_line_plane_3d`
- `geom.mesh_simplify`: `geom_mesh_simplify`
- `geom.osculating_circle`: `geom_osculating_evolute`
- `geom.phase_geometry`: `geom_phase_geometry`
- `geom.polygon_clip`: `geom_polygon_clip`
- `geom.polygon_metrics`: `geom_polygon_metrics`
- `geom.projective_transform`: `geom_projective_2d`
- `geom.quadratic_form`: `geom_quadratic_form`
- `geom.quadric_classify`: `geom_quadric_classify`
- `geom.resultant_elim`: `geom_resultant_elim`
- `geom.riemann_metric`: `geom_riemann_metric`
- `geom.similarity_ratio`: `geom_similarity_ratios`
- `geom.so3_interpolation`: `geom_so3_slerp`
- `geom.solid_metrics`: `geom_solids_3d`
- `geom.sphere_3d`: `geom_sphere_3d`
- `geom.surface_curvature`: `geom_surface_curvature`
- `geom.surface_fundamental`: `geom_first_fundamental`, `geom_second_fundamental`
- `geom.surface_global`: `geom_global_surface`
- `geom.surface_tangent`: `geom_surface_tangent`
- `geom.surface_tangent, geom.curve_2d_diff`: `geom_surface_curves`
- `geom.transform_2d`: `geom_transform_2d`
- `geom.transform_3d`: `geom_transform_3d`
- `geom.triangle_solve`: `geom_triangle_solver`
- `geom.vectors_3d`: `geom_vectors_3d`
- `geom.voronoi_diagram`: `geom_voronoi_delaunay`

### LA (42 categories)

- `linalg.cholesky`: `cholesky_pd`
- `linalg.complex_hermitian`: `complex_hermitian`
- `linalg.conditioning`: `higham_conditioning`
- `linalg.det`: `determinant`
- `linalg.diagonalize`: `diagonalization`
- `linalg.eigen_transforms`: `eigen_transforms`
- `linalg.generalized_eigen`: `generalized_eigen`
- `linalg.gershgorin`: `gershgorin`
- `linalg.gram_schmidt`: `gram_schmidt`
- `linalg.inverse`: `inverse`, `numeric_inverse`
- `linalg.iterative_eigen`: `iterative_eigen`
- `linalg.iterative_solve`: `iterative_solve`
- `linalg.jordan`: `jordan_form`
- `linalg.least_squares`: `least_squares`
- `linalg.low_rank`: `low_rank`
- `linalg.lu`: `lu_decomposition`
- `linalg.lyapunov`: `lyapunov_equations`
- `linalg.markov`: `markov_chains`
- `linalg.matrix_calculus`: `matrix_calculus`
- `linalg.matrix_exponential`: `matrix_exponential`
- `linalg.matrix_functions`: `matrix_functions`
- `linalg.matrix_multiply`: `matrix_multiply`
- `linalg.norm`: `matrix_norms`
- `linalg.orthogonal`: `orthogonal_matrices`
- `linalg.power`: `matrix_power`
- `linalg.preconditioning`: `preconditioning`
- `linalg.projection`: `orthogonal_projection`
- `linalg.qr`: `qr_decomposition`
- `linalg.rank`: `rank`
- `linalg.regularization`: `regularization`
- `linalg.rref`: `rref`
- `linalg.schur_polar`: `schur_polar`
- `linalg.solve`: `linear_solve`
- `linalg.sparse_solve`: `sparse_solve`
- `linalg.structured`: `structured_matrices`
- `linalg.svd`: `svd_decomposition`
- `linalg.sylvester`: `sylvester_equation`
- `linalg.symmetric_eigen`: `symmetric_eigen`
- `linalg.tensor_ops`: `tensor_products`
- `linalg.trace`: `trace`
- `linalg.transpose`: `transpose`

### CAL (19 categories)

- `calc.arc_length, calc.volume_of_revolution`: `arc_length_volume_revolution`
- `calc.continuity`: `continuity_differentiability`
- `calc.derivative`: `derivatives_rules_higher`
- `calc.derivative, calc.implicit_derivative, calc.parametric_derivative`: `derivatives_implicit_parametric_log`
- `calc.extrema`: `optimization_extrema_concavity`
- `calc.integral`: `antiderivatives_symbolic_families`, `definite_integrals`, `divergent_integrals`, `improper_integrals`, `non_elementary_gap`
- `calc.laurent_series`: `laurent_series`
- `calc.limit`: `limits_advanced`, `limits_finite`
- `calc.principal_value`: `cauchy_principal_value`
- `calc.series_radius`: `series_convergence_radius`
- `calc.sum`: `finite_sums`, `infinite_sums`
- `calc.tangent_line`: `tangent_normal`
- `calc.taylor`: `taylor_maclaurin`

### STA (9 categories)

- `stat.conditional_probability, stat.joint_distribution`: `conditioning`
- `stat.descriptive`: `descriptive_statistics`
- `stat.estimation, stat.confidence_interval`: `estimation_tests`
- `stat.hypothesis_test, stat.proportion_test`: `hypothesis_tests`
- `stat.markov_chain, stat.moments, stat.joint_distribution`: `markov_moments`
- `stat.pdf, stat.cdf, stat.moments`: `discrete_distributions`, `more_distributions`
- `stat.pdf, stat.cdf, stat.quantile, stat.moments`: `continuous_distributions`
- `stat.regression, stat.correlation`: `regression_multiple`

### MVC (10 categories)

- `mvc.chain_rule`: `chain_rule`
- `mvc.coordinate_transform, mvc.jacobian`: `coordinate_jacobians`
- `mvc.critical_points`: `saddle_points`
- `mvc.divergence, mvc.curl, mvc.laplacian, mvc.vector_field`: `vector_calculus_gaps`
- `mvc.hessian`: `hessian_schwarz`
- `mvc.implicit_derivative`: `implicit_function`
- `mvc.lagrange_multipliers`: `lagrange_multipliers`
- `mvc.multiple_integral, mvc.line_integral`: `multiple_integrals`
- `mvc.partial_derivative, mvc.gradient`: `partial_gradient`
- `mvc.vector_field`: `hamiltonian_gradient`

### DSC (35 categories)

- `discrete.boolean_expression, discrete.logic_sat`: `boolean_algebra`
- `discrete.catalan`: `catalan`
- `discrete.combinations`: `combinations`
- `discrete.crt`: `crt`
- `discrete.diophantine`: `linear_diophantine`, `pell_equations`
- `discrete.euler_phi`: `euler_phi`
- `discrete.factorization`: `factorization`
- `discrete.gcd`: `gcd`
- `discrete.generating_function`: `generating_functions`, `genfunc_convolution`
- `discrete.graph_coloring`: `graph_coloring`
- `discrete.graph_paths`: `graph_floyd`, `graph_mst`, `graph_shortest_path`
- `discrete.graph_structure`: `graph_structure`
- `discrete.group_order`: `group_structure`
- `discrete.isprime`: `primality`
- `discrete.mobius`: `mobius_mu`
- `discrete.modinv`: `modular_inverse`
- `discrete.modular_power`: `fermat_wilson_euler`
- `discrete.partitions`: `bell`, `derangements`, `partitions`
- `discrete.permutation_group`: `group_permutation`
- `discrete.permutations`: `permutations`
- `discrete.polynomial_factorization`: `polynomial_factorization_mod_p`
- `discrete.primitive_root`: `primitive_root_mod_p`
- `discrete.quadratic_residues`: `quadratic_residues`
- `discrete.recurrence`: `recurrence`
- `discrete.relation`: `relation_properties`
- `discrete.set_operations`: `set_operations`
- `discrete.spanning_tree`: `graph_laplacian_spanning_trees`
- `discrete.stirling`: `stirling`
- `discrete.subgroup`: `group_subgroup`

### CMP (17 categories)

- `complex.arithmetic`: `complex_arithmetic`, `complex_division`, `complex_modulus_arg`
- `complex.branch_cut`: `branch_cuts`
- `complex.cauchy_riemann`: `cauchy_riemann`
- `complex.conformal`: `conformal_mappings`
- `complex.contour_integral`: `cauchy_integral`
- `complex.harmonic_conjugate`: `harmonic_conjugate`
- `complex.mobius`: `mobius_transformations`
- `complex.powers`: `complex_powers`, `de_moivre`
- `complex.residue`: `residue`
- `complex.roots`: `complex_roots`, `roots_of_unity`
- `complex.transcendental`: `complex_transcendental`, `complex_transcendental_topic`
- `complex.transcendental, complex.laurent`: `complex_analysis_api_gaps`

### PDE (30 categories)

- `pde.annulus_bvp`: `pde_annulus`
- `pde.burgers`: `pde_burgers`
- `pde.characteristics`: `pde_characteristics`, `pde_quasilinear`
- `pde.classify`: `pde_classify`, `pde_classify_var`
- `pde.convolution`: `convolution`, `discrete_convolution`
- `pde.disk_bvp`: `pde_disk`
- `pde.fourier_series`: `fourier_series`
- `pde.fourier_transform`: `fourier_transform`
- `pde.heat_ivp`: `heat_series`
- `pde.heat_kernel`: `pde_heat_kernel`
- `pde.heat_numeric`: `pde_heat_numeric`
- `pde.helmholtz`: `pde_helmholtz`
- `pde.inverse_laplace`: `inverse_laplace`
- `pde.laplace_bvp`: `laplace_pde_series`
- `pde.laplace_transform`: `laplace_step_dirac`, `laplace_transform`, `transform_derivatives`
- `pde.mol`: `pde_mol`
- `pde.parseval`: `pde_parseval`
- `pde.poisson_bvp`: `pde_poisson_numeric`
- `pde.solve`: `pde_separation`
- `pde.sphere_bvp`: `pde_sphere`
- `pde.transport`: `pde_first_order`
- `pde.wave_ivp`: `pde_dalembert`, `wave_series`
- `pde.wave_numeric`: `pde_wave_numeric`
- `pde.z_transform`: `z_transform`

### NUM (32 categories)

- `num.conditioning, num.floating_point`: `floating_point_backward_error`, `floating_point_cancellation`, `floating_point_conditioning`
- `num.differentiation`: `numerical_differentiation_central`, `numerical_differentiation_forward`, `numerical_differentiation_richardson`
- `num.interpolation`: `interpolation_chebyshev_nodes`, `interpolation_lagrange`, `interpolation_newton_divided_differences`, `interpolation_runge`, `interpolation_splines`
- `num.linear_algebra`: `numerical_linear_cholesky`, `numerical_linear_eigen`, `numerical_linear_inverse`, `numerical_linear_least_squares`, `numerical_linear_lu`, `numerical_linear_qr`, `numerical_linear_solve`, `numerical_linear_svd`
- `num.optimization`: `convex_2d_minimization`, `gradient_newton_minimization`, `kkt_qp`, `linear_programming`
- `num.quadrature`: `quadrature_adaptive_simpson`, `quadrature_gauss_kronrod`, `quadrature_gauss_legendre`, `quadrature_romberg`
- `num.root_finding`: `rootfinding_bisection`, `rootfinding_brent`, `rootfinding_multiroot`, `rootfinding_newton`, `rootfinding_secant`

### ADV (16 categories)

- `adv.domain_trap, adv.degenerate_geom`: `domain_singularity_traps`
- `adv.ill_conditioned`: `near_singular_matrix_traps`
- `adv.numeric_limit`: `limits_numeric`
- `adv.special_function_gap`: `calc_special_function_gap`, `non_elementary_integrals`
- `adv.symbolic_identity`: `symbolic_identities`
- `adv.symbolic_stress, adv.cancellation, adv.overflow_underflow`: `wester_cas_torture`
- `adv.syntax_rejection`: `malformed_syntax_rejection`
- `algebra.solve_equation`: `solve_complex_roots_trap`, `solve_quadratic_roots`
- `special.bessel`: `bessel_series`, `special_bessel`
- `special.erf`: `gaussian_integral_erf`, `special_erf_numeric`
- `special.legendre`: `special_legendre`
- `special.orthogonal_series`: `orthogonal_series`

## Phase 0 infrastructure summary

- `spec/operations.json`: 281 atomic operations total (189 `core`, 92
  `extended`), adding 167 operations to the previous 114. Existing operations
  and baseline semantics are unchanged.
- `spec/inputs.json`, `spec/outputs.json`, `spec/comparators.json`,
  `spec/fields.json`, and `spec/tolerances.json` were extended additively and
  paired with their `.md` documentation. `spec_version` remains `1` because no
  existing operation, field, comparator, or cache semantics changed.
- `src/compare/` adds `distribution_summary`, `vector_calculus`,
  `eigen_spectrum`, `special_function`, `contour_series`, and `tensor_tol`
  before the default numeric fallback.
- `scripts/sync_manifests.py --check` verifies all `adapters/*/manifest.json`
  files cover the generated metadata categories plus manifest-only subcase keys
  with zero `NOT_IMPLEMENTED`, duplicate, or empty-reason entries. After Phase
  1.1–2, it is green for both adapter manifests (**604 capability keys** each).
