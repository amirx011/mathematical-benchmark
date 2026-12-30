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
