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

## Symbolic comparators

`symbolic`, `symbolic_samples`, and `symbolic_samples_up_to_constant` verify
symbolic answers by equivalence, sample agreement, or derivative agreement.
They must not accept a verbatim echo of the input expression.

## Exit contract

A comparator may only produce `pass`, `fail`, or `not supported` through the
runner's `CompareResult`. Comparator failures never silently downgrade to
`not supported`; engine support is declared by manifests and contracts.
