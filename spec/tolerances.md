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
