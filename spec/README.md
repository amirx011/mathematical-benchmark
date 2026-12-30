<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# Mathematical Benchmark Canonical Specification

This directory is the versioned, engine-agnostic contract catalogue shared by
the suites, the C++ verifier and every engine adapter. Test suites describe
mathematics only; adapter-specific routes, topics, prose formats and parameter
aliases belong in `adapters/`.

## Versioning

`spec/version.json` is the machine-readable entry point. Its `spec_version`
matches `TestContract::spec_version` and the `id|seed|spec_version` oracle
cache key. A breaking change to an operation, input/output field or comparator
semantics increments the version and adds a new version file.

## Catalog files

| File | Purpose |
| --- | --- |
| `version.json` | Version manifest, license and catalog index. |
| `operations.json` / `operations.md` | Canonical operation names and meanings. |
| `inputs.json` / `inputs.md` | Canonical input parameter fields per operation family. |
| `outputs.json` / `outputs.md` | Canonical answer shapes (`fields` objects). |
| `comparators.json` / `comparators.md` | Comparator identifiers and matching rules. |
| `tolerances.json` / `tolerances.md` | Numeric tolerance classes and meanings. |
| `fields.json` / `fields.md` | Structured `fields` schema and `__set__` / `__multiset__` markers. |

All JSON documents carry `"license": "GPL-3.0-or-later"`. Markdown documents
start with the SPDX header. Engine adapters translate canonical inputs into
their own wire format and translate native answers back into canonical
`fields` objects. They must not require suites to emit legacy keys or
human-readable prose.

## Structured answers

An adapter answer is a JSON object:

```json
{
  "solution": "optional human-readable text",
  "fields": { "canonical_field": "value" },
  "candidates": ["optional alternate representations"]
}
```

Comparators read `fields` when present and may also read documented legacy
top-level fields for backwards compatibility. Expected values may use the
marker objects documented in `fields.md`:

- `{"__set__": [ ... ]}` matches an array as an unordered set (duplicates
  ignored, cardinality compared after deduplication).
- `{"__multiset__": [ ... ]}` matches an array as an unordered multiset
  (multiplicity preserved, bipartite matching within tolerance).

Structured expected objects match recursively; expected object keys are a
partial projection of the answer object unless the comparator is explicitly
an exact-shape comparator.
