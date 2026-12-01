---
name: auto-meshing
description: Plan, execute, and verify CFD meshing workflows across fixture-qualified Ansys Fluent 2022 R1 (16 Hexcore hybrid cases via AM-05 CLI) and independent Gmsh 4.15.2 (6 all-hex cases via AM-06 runner). Use for mesh planning, geometry/layer contract checks, and fresh-session mesh validation.
---

# Auto Meshing

Resolve geometry, units, required regions and names, mesh family, sizing,
boundary layers, interface policy, and acceptance criteria. Use
`scripts/plan_job.py` with the [job contract](references/job-contract.md) for
an offline plan. Distinguish `all_hex` from `hexcore` / `poly_hexcore` hybrids.
See [mesh families](references/mesh-families.md).

Select a version-matched, fixture-qualified backend route:
- **Fluent 2022 R1 (Hexcore hybrid, 16 verified public cases)**: use `scripts/am05_cli.py`
  and the [AM-05 engine guide](../docs/am05-engine.md) alongside
  [V221 benchmark](references/v221-benchmark.md),
  [layers and interfaces](references/layers-and-interfaces.md),
  [native CAD affine Hexcore](references/native-cad-affine-hexcore.md), and
  [rectangular size adaptation](references/rectangular-size-adaptation.md).
- **Gmsh 4.15.2 (all-hex `hex8`, 6 verified public cases)**: use `scripts/am06_runner.py`
  and the [AM-06 Gmsh backend guide](../docs/am06-gmsh-backend.md). Report native
  `minSJ` and `minSICN` without converting to Fluent Orthogonal Quality.

Use a new run directory and preserve source identity, mesh limits, and
quality thresholds. Inspect every saved mesh in a fresh backend session.
Use [validation](references/validation.md) to report persistence, naming,
cell-family composition, native quality, boundary layers, and connectivity
separately. Mesh validation does not establish CFD solver accuracy.
