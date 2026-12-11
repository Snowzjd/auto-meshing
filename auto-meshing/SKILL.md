---
name: auto-meshing
description: Diagnose STEP geometry, plan and verify CFD meshes for general heat exchangers, evaluate wall layers and grid convergence, and package Fluent meshes for solver handoff.
---

# Auto Meshing

Start with `scripts/auto_mesh_hx.py catalog` and the
[heat-exchanger guide](../docs/auto-mesh-hx-guide.md). Use `diagnose` for STEP
triage, `plan` for the [job contract](references/job-contract.md), `mesh` for
preset generation, `gci` for grid convergence and `package-handoff` for mesh
transfer. Use `export-openfoam` to package a snappyHexMesh case,
`fluent-adapter` to generate a release-specific script, and `compare` to
read native metrics from public evidence. Record geometry identity, units,
named regions and boundaries, mesh family, sizing and acceptance criteria.
Use [mesh families](references/mesh-families.md) to distinguish all-hex meshes
from Hexcore, Poly-Hexcore and mixed meshes.

- **Fluent 2022 R1**. Use `scripts/am05_cli.py` and the
  [AM-05 engine guide](../docs/am05-engine.md) for the fixture-qualified
  Hexcore cases.
- **Gmsh 4.15.2**. Use `scripts/am06_runner.py` for the
  [six all-hex benchmarks](../docs/am06-gmsh-backend.md). Use
  `scripts/am10_gmsh_f01_eval.py` for the mixed-layer bifurcation case.
- **Boundary layers and CAD**. Use `scripts/am08_bl_physics.py` for
  cryogenic or supercritical state envelopes and gap checks,
  `scripts/am08_cad_contract.py` for STEP/SCDOC task planning, and the
  independent layer, multi-domain and periodic inspectors. The
  [external STEP evidence](../docs/evidence/am08-04-step-workflow-2026-12-07.json)
  describes the verified fixture scope.
- **Grid convergence**. Use `scripts/am09_gci_triad.py` for fixed-wall-height
  triads, then `scripts/am09_gci_binding.py` and `scripts/am09_gci_math.py`
  for hash-bound metrics and GCI. Label synthetic metrics explicitly.
- **Backend selection and restart**. Use `scripts/am10_cli.py` for probes,
  plans and hash-checked checkpoints. Treat Fluent versions outside the
  verified V221 scope as unverified. OpenFOAM BASE is exercised in Linux CI.
- **Airfoil bridge**. Use `scripts/am11_phase_bl.py` for variable-property and
  phase-change screening estimates and `scripts/am11_gmsh_to_fluent.py` for
  connectivity-preserving mesh conversion. See the
  [airfoil report](../docs/am11-airfoil-fin-fluent.md) for native V221 reopen,
  OQ 0.2316 and six-layer coverage of all 12,738 wall faces of the public case.

- **CHT and periodic bridge**. Use `scripts/am12_step_triage.py` to recommend
  a route for an external STEP. Use `scripts/am12_cht_bridge.py` for audited
  Gmsh-to-Fluent export of conformal multi-domain and translational periodic
  meshes. Check the [MC-CHT V221 evidence](../docs/evidence/am12-01-cht-bridge-mc-cht-2026-12-11.json)
  for the native Solver reopen scope.
- **Solver handoff**. Use `scripts/am13_solver_handoff.py` to verify a portable
  Fluent mesh bundle with explicit source evidence and SHA-256 checksums.

- **OpenFOAM and backend evidence**. Use `scripts/am14_openfoam_inspector.py`
  to read native checkMesh quality and patch topology. Treat V222 and later
  Fluent adapters and PyFluent gRPC as unverified candidates. Keep Gmsh,
  Fluent and OpenFOAM metrics in separate columns.

Use `scripts/am11_fluent_cfd_gate.py` to report strict and geometry-based
wall-layer screening verdicts separately.

Work in a new run directory. Bind inputs and saved meshes by hash, reopen in
a fresh process and report native quality, topology and layer coverage
separately. Mesh qualification covers mesh evidence. Verify solver stability,
realized wall resolution and convergence on the actual flow case.
