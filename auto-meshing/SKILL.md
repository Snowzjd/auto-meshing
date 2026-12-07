---
name: auto-meshing
description: Plan and verify CFD meshes, boundary layers, external CAD, CHT and periodic interfaces, and three-grid GCI. Use verified public workflows for Fluent 2022 R1, Gmsh 4.15.2 and the NACA 0020 Gmsh-to-Fluent mesh bridge.
---

# Auto Meshing

Start with the offline planner `scripts/plan_job.py` and the
[job contract](references/job-contract.md). Record geometry identity, units,
named regions and boundaries, mesh family, sizing and acceptance criteria.
Use [mesh families](references/mesh-families.md) to distinguish all-hex meshes
from Hexcore, Poly-Hexcore and mixed meshes.

- **Fluent 2022 R1**. Use `scripts/am05_cli.py` and the
  [AM-05 engine guide](../docs/am05-engine.md) for the 16 fixture-qualified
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
  verified V221 scope as unverified. OpenFOAM remains deferred.
- **Airfoil bridge**. Use `scripts/am11_phase_bl.py` for variable-property and
  phase-change screening estimates and `scripts/am11_gmsh_to_fluent.py` for
  connectivity-preserving mesh conversion. See the
  [airfoil report](../docs/am11-airfoil-fin-fluent.md) for native V221 reopen,
  OQ 0.2316 and six-layer coverage of all 12,738 wall faces of the public case.

Use `scripts/am11_fluent_cfd_gate.py` to report strict and geometry-based
wall-layer screening verdicts separately.

Work in a new run directory. Bind inputs and saved meshes by hash, reopen in
a fresh process and report native quality, topology and layer coverage
separately. Mesh qualification covers mesh evidence. Verify solver stability,
realized wall resolution and convergence on the actual flow case.
