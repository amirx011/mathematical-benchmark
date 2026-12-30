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
| Combinatorics | `{"binomial": c}`, `{"catalan": c}`, `{"stirling": s}` |
| Sequences/sums | `{"value": Fn}`, `{"sum": s}` |
| Finite fields | `{"fermat": 1, "wilson_minus_one": true, "p": p, "a": a}`, `{"poly": lhs, "factorization": text, "mod": p}`, `{"legendre": s, "a": a, "p": p}`, `{"primitive_root": r, "p": p}` |
| Quaternions | `{"conjugate": [w, -x, -y, -z]}` |
| Applied ODEs | `{"theta": ..., "omega": ...}`, `{"x": ..., "y": ...}` at the requested `t` |
| Symbolic actions | `{"expanded": ...}`, `{"factored": ...}`, `{"simplified": ...}` or residual-based fields |

Adapters must emit structured values rather than prose whenever a comparator
requests a structured field. Legacy prose fields may remain as `solution`
text for human display only.
