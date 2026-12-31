<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# Comparators

Version 1 comparator identifiers and semantics are listed in
`comparators.json`. The C++ implementation lives in `src/answer_compare.cpp`.

## Structured comparators

`exact`, `fields`, and aliases (`named`, `named_values`, `topic_fields`)
compare expected JSON against the answer object. For an expected object they
resolve each expected key against `ans.fields`, then direct `ans`, then named
answer fields. Nested objects are matched recursively with partial-key
semantics. Arrays support the order-independent markers `__set__` and
`__multiset__`.

## Numeric and set comparators

`root_set` matches roots as an unordered multiset within `abs_tol`/`rel_tol`,
preserving multiplicity. `interval_set` compares unions of intervals.
`real_tol`, `complex_tol`, `vector_tol` and `matrix_tol` apply scalar or
elementwise tolerance checks.

`tensor_tol` compares arbitrary-rank nested numeric arrays (vectors, matrices,
and higher-rank tensors) with shape validation and elementwise tolerance. It
accepts numeric expressions or numeric strings in answer fields/solution text.

## Domain-structured comparators

`distribution_summary` compares probability distribution summaries, moments,
hypothesis-test outputs, regression coefficients, and estimator fields. It
resolves expected keys against `fields`, named answer assignments, and nested
objects; numeric values use tolerance while categorical decisions and names
match canonically.

`vector_calculus` compares gradient, Jacobian, Hessian, divergence, curl,
Laplacian, potential, flux, and coordinate-transform fields, supporting nested
arrays and scalar fields with tolerance.

`eigen_spectrum` compares eigenvalues as an unordered multiset with
multiplicity and complex support. When the expected object includes named
eigenvector or residual fields, those are also checked against answer fields.

`special_function` compares special-function scalar values and named auxiliary
fields (value, derivative, recurrence, series coefficients) within tolerance.

`contour_series` compares contour/series structures: residues, poles,
integrals, radii, and ordered coefficient arrays, with tolerance on numeric
values and unordered matching for pole or coefficient sets marked with
`__set__`/`__multiset__`.

## Symbolic comparators

`symbolic`, `symbolic_samples`, and `symbolic_samples_up_to_constant` verify
symbolic answers by equivalence, sample agreement, or derivative agreement.
They must not accept a verbatim echo of the input expression.

## Exit contract

A comparator may only produce `pass`, `fail`, or `not supported` through the
runner's `CompareResult`. Comparator failures never silently downgrade to
`not supported`; engine support is declared by manifests and contracts.

<!-- BEGIN SPEC CATALOG -->
## Complete comparator catalog

| Comparator | Type | Aliases | Description |
| --- | --- | --- | --- |
| `exact` | structured | - | Exact JSON value comparison; structured objects match recursively against fields and support markers. |
| `exact_int` | exact | - | Exact integer equality. |
| `exact_rational` | exact | - | Exact rational equality. |
| `exact_string` | exact | - | Exact string equality after canonical trimming. |
| `discrete_exact` | exact | - | Exact integer/discrete answer comparison. |
| `bool_exact` | exact | - | Exact boolean comparison. |
| `fields` | structured | named, named_values, topic_fields | Structured named-field comparison with nested objects, arrays and markers. |
| `root_set` | multiset | - | Unordered root multiset with numeric tolerance and multiplicity. |
| `interval_set` | set | - | Unordered union of intervals. |
| `symbolic` | symbolic | - | Symbolic equivalence or residual check. |
| `symbolic_samples` | samples | - | Numeric agreement at sample points. |
| `symbolic_samples_up_to_constant` | samples | - | Numeric agreement at sample points, with additive constant ignored. |
| `real_tol` | numeric | - | Real scalar or array comparison within absolute/relative tolerance. |
| `complex_tol` | numeric | - | Complex scalar or array comparison within tolerance. |
| `vector_tol` | numeric | - | Vector comparison within tolerance. |
| `matrix_tol` | numeric | - | Matrix comparison within tolerance. |
| `distribution_summary` | structured | - | Structured probability, moments, hypothesis-test, regression, and estimator fields with mixed tolerance and exact categorical decisions. |
| `vector_calculus` | structured | - | Structured vector-calculus fields (gradient, Jacobian, Hessian, divergence, curl, Laplacian, potential, flux) with scalar and array tolerance. |
| `eigen_spectrum` | multiset | - | Eigenvalue spectrum compared as an unordered real/complex multiset with multiplicity, with optional structured eigenvector/invariant fields. |
| `special_function` | numeric | - | Special-function values, recurrences, series coefficients, and named auxiliary fields within tolerance. |
| `contour_series` | structured | - | Contour/series structures including residues, poles, integrals, radii, and ordered coefficient arrays with tolerance. |
| `tensor_tol` | numeric | - | Arbitrary-rank nested numeric arrays compared elementwise in order with shape checking and tolerance. |
<!-- END SPEC CATALOG -->
