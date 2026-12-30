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
  optional `params.action` is the generic expression entry point.
- `linalg.*`: linear algebra decomposition, solving, norms, and matrix
  functions.
- `geom.*`: atomic plane/space geometry, triangle/circle primitives, polygons,
  curves, surfaces, transforms, and conics.
- `ode.*`: initial-value problems (`ode.ivp`, `ode.solve`), numerical ODEs,
  boundary-value problems, series solutions, and convergence studies.
- `pde.*`: canonical linear partial differential equations (`pde.solve`).
- `discrete.*`: exact number theory and combinatorics.
- `opt.*`: optimization problems.
- `analysis.complex`: complex analysis.
- `ineq.verify`: inequality verification.

Each capability ID in an engine manifest must resolve to one or more of these
canonical operations. Adapter manifests are declarative: missing capability
keys report `NOT_IMPLEMENTED`; `NOT_EXPOSED` capabilities must stay unsupported.
