"""Build a local public release review candidate from an explicit text-only allowlist."""

import argparse
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import stat
import sys
import zipfile
import zlib


ALLOWLIST = (
    ".gitattributes",
    ".gitignore",
    "requirements-dev.txt",
    "requirements-gmsh.txt",
    "examples/job.json",
    "examples/future/am0403-circular-bend.json",
    "examples/future/am0404-local-contraction.json",
    "examples/future/backend-gmsh-candidate.json",
    "examples/future/engine-input.json",
    "examples/future/engine-sample-low-memory.json",
    "auto-meshing/agents/openai.yaml",
    "auto-meshing/references/fluent-workflow.md",
    "auto-meshing/references/job-contract.md",
    "auto-meshing/references/layers-and-interfaces.md",
    "auto-meshing/references/mesh-families.md",
    "auto-meshing/references/native-cad-affine-hexcore.md",
    "auto-meshing/references/native-cad-and-layer-contract.md",
    "auto-meshing/references/native-cad-strict-layers.md",
    "auto-meshing/references/rectangular-size-adaptation.md",
    "auto-meshing/references/repaired-layer-benchmark.md",
    "auto-meshing/references/sources.md",
    "auto-meshing/references/v221-benchmark.md",
    "auto-meshing/references/validation.md",
    "auto-meshing/scripts/am04_cad.py",
    "auto-meshing/scripts/am04_core.py",
    "auto-meshing/scripts/am04_geometry.py",
    "auto-meshing/scripts/am04_inspect.py",
    "auto-meshing/scripts/am04_lineage.py",
    "auto-meshing/scripts/am04_parameters.py",
    "auto-meshing/scripts/am04_run.py",
    "auto-meshing/scripts/am04_shell.py",
    "auto-meshing/scripts/am04_surface.py",
    "auto-meshing/scripts/am0402_acceptance.py",
    "auto-meshing/scripts/am0402_cad.py",
    "auto-meshing/scripts/am0402_interface.py",
    "auto-meshing/scripts/am0402_layers.py",
    "auto-meshing/scripts/am0402_scaffold.py",
    "auto-meshing/scripts/am0402_shell.py",
    "auto-meshing/scripts/am0403_curved.py",
    "auto-meshing/scripts/am0404_flowgraph.py",
    "auto-meshing/scripts/am05_baseline.py",
    "auto-meshing/scripts/am05_cht_adapter.py",
    "auto-meshing/scripts/am05_cli.py",
    "auto-meshing/scripts/am05_curved_complex_adapter.py",
    "auto-meshing/scripts/am05_curved_complex_plan.py",
    "auto-meshing/scripts/am05_engine.py",
    "auto-meshing/scripts/am05_legacy_entry.py",
    "auto-meshing/scripts/am05_native.py",
    "auto-meshing/scripts/am05_process.py",
    "auto-meshing/scripts/am05_runtime.py",
    "auto-meshing/scripts/am06_backends.py",
    "auto-meshing/scripts/am06_gmsh_inspector.py",
    "auto-meshing/scripts/am06_gmsh_producer.py",
    "auto-meshing/scripts/am06_runner.py",
    "auto-meshing/scripts/construct_native_affine_shell.py",
    "auto-meshing/scripts/diagnose_layer_cells.py",
    "auto-meshing/scripts/generate_cht_fixture.py",
    "auto-meshing/scripts/generate_fixture.py",
    "auto-meshing/scripts/generate_mixed_surface_fixture.py",
    "auto-meshing/scripts/generate_scdoc_fixture.py",
    "auto-meshing/scripts/generate_single_duct_scdoc.py",
    "auto-meshing/scripts/generate_step_fixture.py",
    "auto-meshing/scripts/generate_surface_fixture.py",
    "auto-meshing/scripts/inspect_boundary_layers.py",
    "auto-meshing/scripts/inspect_cht_mesh.py",
    "auto-meshing/scripts/inspect_fluent_mesh.py",
    "auto-meshing/scripts/inspect_v221_solver_mesh.py",
    "auto-meshing/scripts/plan_job.py",
    "auto-meshing/scripts/repair_native_duct_offsets.py",
    "auto-meshing/scripts/repair_planar_duct_layers.py",
    "auto-meshing/scripts/run_native_affine_hexcore.py",
    "auto-meshing/scripts/run_v221_benchmark.py",
    "auto-meshing/scripts/run_v221_cht_benchmark.py",
    "auto-meshing/scripts/run_v221_native_affine_benchmark.py",
    "auto-meshing/scripts/run_v221_native_cad_benchmark.py",
    "auto-meshing/scripts/run_v221_native_layer_benchmark.py",
    "auto-meshing/scripts/run_v221_repaired_layer_benchmark.py",
    "auto-meshing/scripts/verify_native_affine_lineage.py",
    "docs/am04-01-qualified-size-adaptation.md",
    "docs/am05-engine.md",
    "docs/am06-gmsh-backend.md",
    "docs/evidence/am06-gmsh-4.15.2-2026-12-01.json",
    "docs/evidence/layer-core-transition-repair-2026-11-01.json",
    "docs/evidence/layer-height-preservation-2026-10-31.json",
    "docs/evidence/layer-local-diagnostics-2026-10-31.json",
    "docs/evidence/layers-and-interfaces-2026-10-31.json",
    "docs/evidence/native-cad-affine-hexcore-2026-11-26.json",
    "docs/evidence/native-cad-and-layer-contract-2026-10-31.json",
    "docs/evidence/native-cad-strict-layers-2026-11-25.json",
    "docs/evidence/phase1-2026-10-31.json",
    "docs/evidence/rectangular-size-adaptation-2026-11-29.json",
    "docs/github-research.md",
    "docs/layer-core-transition-repair.md",
    "docs/layer-height-preservation.md",
    "docs/layers-and-interfaces.md",
    "docs/native-cad-and-layer-contract.md",
    "docs/native-cad-strict-layers.md",
    "docs/phase1-benchmarks.md",
    "tests/test_am04_final_layer_topology.py",
    "tests/test_am04_geometry.py",
    "tests/test_am04_parameters.py",
    "tests/test_am04_runner.py",
    "tests/test_am04_scaffold_provenance.py",
    "tests/test_am04_shell.py",
    "tests/test_am04_shell_regressions.py",
    "tests/test_am0402_cad.py",
    "tests/test_am0402_interface.py",
    "tests/test_am0402_layers.py",
    "tests/test_am0402_scaffold.py",
    "tests/test_am0402_shell.py",
    "tests/test_am0403_curved.py",
    "tests/test_am0404_flowgraph.py",
    "tests/test_am05_cht_adapter.py",
    "tests/test_am05_cli.py",
    "tests/test_am05_curved_complex_adapter.py",
    "tests/test_am05_curved_complex_plan.py",
    "tests/test_am05_engine.py",
    "tests/test_am05_legacy_entry.py",
    "tests/test_am05_process.py",
    "tests/test_am05_runtime.py",
    "tests/test_am06_backends.py",
    "tests/test_am06_gmsh_backend.py",
    "tests/test_boundary_layers.py",
    "tests/test_cht_benchmark.py",
    "tests/test_cht_fixture.py",
    "tests/test_cht_mesh.py",
    "tests/test_fixture.py",
    "tests/test_layer_diagnostics.py",
    "tests/test_mesh_inspector.py",
    "tests/test_native_affine_acceptance.py",
    "tests/test_native_affine_shell.py",
    "tests/test_native_cad_benchmark.py",
    "tests/test_native_duct_offsets.py",
    "tests/test_plan_job.py",
    "tests/test_repaired_layer_benchmark.py",
    "tests/test_scdoc_fixture.py",
    "tests/test_solver_mesh.py",
    "tests/test_step_fixture.py",
    "tests/test_surface_fixture.py",
    "tests/test_v221_benchmark.py",
    "tests/test_verify_native_affine_lineage.py",
    "auto-meshing/scripts/am08_benchmark_geometry.py",
    "auto-meshing/scripts/am08_benchmark_inspector.py",
    "auto-meshing/scripts/am08_benchmark_producer.py",
    "auto-meshing/scripts/am08_bl_physics.py",
    "auto-meshing/scripts/am08_cad_contract.py",
    "auto-meshing/scripts/am08_multidomain_inspector.py",
    "auto-meshing/scripts/am08_nlayer_inspector.py",
    "auto-meshing/scripts/am08_runner.py",
    "auto-meshing/scripts/am08_step_grid.py",
    "auto-meshing/scripts/am08_step_occ.py",
    "auto-meshing/scripts/am08_step_workflow.py",
    "auto-meshing/scripts/am09_gci_binding.py",
    "auto-meshing/scripts/am09_gci_math.py",
    "auto-meshing/scripts/am09_gci_triad.py",
    "auto-meshing/scripts/am10_cli.py",
    "auto-meshing/scripts/am10_fluent_versions.py",
    "auto-meshing/scripts/am10_gmsh_f01_eval.py",
    "auto-meshing/scripts/am11_airfoil_fin.py",
    "auto-meshing/scripts/am11_airfoil_geometry.py",
    "auto-meshing/scripts/am11_airfoil_inspector.py",
    "auto-meshing/scripts/am11_bridge_hdf.py",
    "auto-meshing/scripts/am11_bridge_verify.py",
    "auto-meshing/scripts/am11_cad_diagnostics.py",
    "auto-meshing/scripts/am11_fluent_airfoil.py",
    "auto-meshing/scripts/am11_fluent_cfd_gate.py",
    "auto-meshing/scripts/am11_fluent_gates.py",
    "auto-meshing/scripts/am11_fluent_hdf.py",
    "auto-meshing/scripts/am11_fluent_journal.py",
    "auto-meshing/scripts/am11_gmsh_to_fluent.py",
    "auto-meshing/scripts/am11_phase_bl.py",
    "docs/am11-airfoil-fin-fluent.md",
    "docs/evidence/am08-03-gmsh-benchmarks-2026-12-06.json",
    "docs/evidence/am08-04-step-workflow-2026-12-07.json",
    "docs/evidence/am09-gci-triad-2026-12-06.json",
    "docs/evidence/am10-gmsh-f01-eval-2026-12-07.json",
    "docs/evidence/am11-01-airfoil-step-gmsh-2026-12-07.json",
    "docs/evidence/am11-02-fluent-v221-airfoil-2026-12-07.json",
    "docs/evidence/am11-03-gmsh-to-fluent-airfoil-2026-12-07.json",
    "examples/future/am08-supercritical-cryogenic-bl.json",
    "examples/future/am08-two-fluid-cht-periodic.json",
    "tests/test_am08_benchmarks.py",
    "tests/test_am08_bl_physics.py",
    "tests/test_am08_cad_contract.py",
    "tests/test_am08_multidomain_inspector.py",
    "tests/test_am08_nlayer_inspector.py",
    "tests/test_am08_step_workflow.py",
    "tests/test_am09_gci_binding.py",
    "tests/test_am09_gci_math.py",
    "tests/test_am09_gci_triad.py",
    "tests/test_am10_ci.py",
    "tests/test_am10_cli.py",
    "tests/test_am10_fluent_versions.py",
    "tests/test_am11_airfoil_step.py",
    "tests/test_am11_fluent_airfoil.py",
    "tests/test_am11_fluent_cfd_gate.py",
    "tests/test_am11_gmsh_to_fluent.py",
    "tests/test_am11_phase_bl.py",
    "tests/test_prepare_release.py",
    "auto-meshing/scripts/am12_cht_bridge.py",
    "auto-meshing/scripts/am12_cht_hdf.py",
    "auto-meshing/scripts/am12_cht_verify.py",
    "auto-meshing/scripts/am12_hx_benchmarks.py",
    "auto-meshing/scripts/am12_hx_geometry.py",
    "auto-meshing/scripts/am12_hx_pipe.py",
    "auto-meshing/scripts/am12_hx_zigzag.py",
    "auto-meshing/scripts/am12_step_triage.py",
    "auto-meshing/scripts/am13_bilinear_bridge.py",
    "auto-meshing/scripts/am13_solver_handoff.py",
    "auto-meshing/scripts/auto_mesh_hx.py",
    "docs/auto-mesh-hx-guide.md",
    "docs/evidence/am12-01-cht-bridge-mc-cht-2026-12-11.json",
    "docs/evidence/am12-02-hx-benchmarks-2026-12-11.json",
    "tests/test_am12_cht_bridge.py",
    "tests/test_am12_hx_benchmarks.py",
    "tests/test_am12_step_triage.py",
    "tests/test_am13_auto_mesh_hx.py",
    "auto-meshing/scripts/am14_backend_benchmark.py",
    "auto-meshing/scripts/am14_fluent_adapters.py",
    "auto-meshing/scripts/am14_openfoam_backend.py",
    "auto-meshing/scripts/am14_openfoam_inspector.py",
    "tests/test_am14_backend_benchmark.py",
    "tests/test_am14_fluent_adapters.py",
    "tests/test_am14_openfoam.py",
    "tools/prepare_release.py",
)

README = """# Auto Meshing v1.0.0

Auto Meshing is an open-source CFD meshing skill for general heat exchangers,
including microchannels and zigzag PCHEs, plate fins and airfoil fins, double
pipes, chevron plates, manifolds and bifurcations, and periodic curved cells.
See the [skill entry point](auto-meshing/SKILL.md) and
[Apache-2.0 license](https://www.apache.org/licenses/LICENSE-2.0).

Start with the [heat-exchanger CLI](auto-meshing/scripts/auto_mesh_hx.py). Its
`catalog`, `diagnose`, `plan`, `mesh`, `gci`, `package-handoff`,
`export-openfoam`, `fluent-adapter` and `compare` commands cover geometry
screening, meshing, grid convergence, solver handoff and backend evidence. The [bilingual quick-start guide](docs/auto-mesh-hx-guide.md) gives
working examples.

## Verified workflows

| Stage | Capability and evidence |
| --- | --- |
| AM-05 | [Fluent and SpaceClaim 2022 R1](docs/am05-engine.md): fixture-qualified Hexcore hybrid cases, including conformal CHT and complex ducts. |
| AM-06 | [Gmsh 4.15.2](docs/am06-gmsh-backend.md): six verified first-order all-hexahedral public benchmarks with fresh-session MSH 4.1 readback. |
| AM-08 | [Cryogenic and supercritical boundary-layer planning](examples/future/am08-supercritical-cryogenic-bl.json), [multi-domain and periodic contracts](examples/future/am08-two-fluid-cht-periodic.json), [four native Gmsh benchmarks](docs/evidence/am08-03-gmsh-benchmarks-2026-12-06.json), and [external STEP import, CHT and periodic verification](docs/evidence/am08-04-step-workflow-2026-12-07.json). |
| AM-09 | [Fixed-wall-height three-grid generation and Celik/Roache GCI](docs/evidence/am09-gci-triad-2026-12-06.json). Metrics can be bound to verified mesh hashes. The public GCI demonstration uses synthetic metrics. |
| AM-10 | The [unified CLI](auto-meshing/scripts/am10_cli.py) provides planning, backend probes and hash-checked checkpoints. [Fluent version discovery](auto-meshing/scripts/am10_fluent_versions.py) treats versions beyond the verified V221 scope as unverified candidates. [Gmsh F01 mixed-layer evidence](docs/evidence/am10-gmsh-f01-eval-2026-12-07.json) covers the symmetric bifurcation with a mixed mesh. |
| AM-11 | [NACA 0020 microfin](docs/am11-airfoil-fin-fluent.md) with a [sampled 0.13 mm leading-edge radius](docs/evidence/am11-01-airfoil-step-gmsh-2026-12-07.json). The [Gmsh-to-Fluent bridge](docs/evidence/am11-03-gmsh-to-fluent-airfoil-2026-12-07.json) preserved 53,150 hex and 55,300 wedge cells and all six target layers across 12,738 wall faces. Independent V221 Solver reopen measured minimum OQ 0.2316. |
| AM-12 | The [CHT bridge](auto-meshing/scripts/am12_cht_bridge.py) supports N fluid and M solid regions with conformal interfaces and translational periodicity. Independent [Fluent V221 Solver reopen of MC-CHT](docs/evidence/am12-01-cht-bridge-mc-cht-2026-12-11.json) measured minimum OQ 0.7076 and preserved two coupled interfaces with 80 face pairs each, plus 128 periodic face pairs. [ZIGZAG-PCHE, DOUBLE-PIPE-CHT and CHEVRON-PLATE](docs/evidence/am12-02-hx-benchmarks-2026-12-11.json) passed independent Gmsh reopen and offline Fluent ASCII conservation. [STEP triage](auto-meshing/scripts/am12_step_triage.py) recommends a meshing route from sampled geometry and optional wall-layer physics. |
| AM-13 | The [unified heat-exchanger CLI](auto-meshing/scripts/auto_mesh_hx.py) exposes all 13 Gmsh presets. Its [bilinear face bridge](auto-meshing/scripts/am13_bilinear_bridge.py) audits volume conservation for warped quadrilaterals. The [solver handoff](auto-meshing/scripts/am13_solver_handoff.py) packages Fluent mesh bytes for workstation or HPC transfer with a relative-path journal, inspection summary and GNU SHA256SUMS. |
| AM-14 | [OpenFOAM export](auto-meshing/scripts/am14_openfoam_backend.py) builds a portable snappyHexMesh case. Linux CI meshes the public BASE duct and checks its native topology and quality. [Fluent adapters](auto-meshing/scripts/am14_fluent_adapters.py) generate V221–V252+ scripts. [Backend comparison](auto-meshing/scripts/am14_backend_benchmark.py) exports native quality from public evidence to JSON, Markdown and LaTeX. |

Gmsh quality evidence uses native minSJ and minSICN. Fluent quality evidence
uses native orthogonal quality and volume skewness. Fluent native validation
covers the public V221 cases. V222 and later and PyFluent gRPC are
`unverified_adapter_candidate`.
The NACA 0020 Fluent Watertight Poly-Hexcore route passed its native OQ and
skewness thresholds but had insufficient six-layer coverage near the sharp
trailing edge. Fluent and SpaceClaim native workflows require the corresponding
licensed installations. OpenFOAM quality evidence uses native non-orthogonality,
skewness and cell volume. Its native validation scope is the BASE duct on
Ubuntu 24.04 CI. STEP workflows are verified on public fixtures. CFD convergence, phase-change stability and
arbitrary CAD support require case-specific verification.

## Boundary-layer screening

The public [dual wall-layer gate](auto-meshing/scripts/am11_fluent_cfd_gate.py)
reports the strict six-layer contract alongside a geometry-based
singularity-aware screening result. The native Gmsh F01 audit supports both
Python-list and NumPy quality results and surfaces worker failures in CI.

## v0.7.1 patch

Linux CI excludes two AM-05 legacy fixtures that require Windows Job Objects
and Windows SSD paths. The Gmsh F01 evaluator handles NumPy quality arrays
and reports a bounded worker-log excerpt on failure.

## Quick verification

```text
python -B auto-meshing/scripts/auto_mesh_hx.py catalog
python -B auto-meshing/scripts/plan_job.py examples/job.json
python -m pip install -r requirements-dev.txt
python -B -m pytest tests/test_plan_job.py tests/test_am08_bl_physics.py tests/test_am09_gci_math.py tests/test_am10_fluent_versions.py tests/test_am11_gmsh_to_fluent.py tests/test_am12_step_triage.py tests/test_am13_auto_mesh_hx.py -q
```

Install `requirements-gmsh.txt` to run the pinned native Gmsh tests. The
[payload manifest](MANIFEST.sha256) records the released files. Vendor binaries,
licensed manuals, credentials and private CAD are excluded.
"""

SKILL = """---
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
"""

AM03_SUMMARY = """# AM-03 — fixed native-CAD duct

Historical qualification on 2026-11-26 covers the unchanged 40 × 10 × 10 mm
public rectangular duct and Fluent 2022 R1 Hexcore hybrid meshing. The run
passed the native save and fresh-session reopen gates with 137,196 cells,
minimum orthogonal quality 0.111383 and all 15,140 wall faces satisfying the
specified three-layer height contract. Independent inspection checked
98,170 layer-internal faces for unique records and exact owner pairs.

Use the [reproduction reference](../auto-meshing/references/native-cad-affine-hexcore.md)
and [historical evidence index](evidence/native-cad-affine-hexcore-2026-11-26.json).
Generate the synthetic CAD with the included fixture generator. Preserve the
expected identity of the chosen fixture and record each new run separately.
"""

GENERATED = {
    "README.md": README,
    "VERSION": "1.0.0\n",
    "auto-meshing/SKILL.md": SKILL,
    "docs/am03-qualified-native-cad.md": AM03_SUMMARY,
}
MAX_FILE_BYTES = 2 * 1024 * 1024
MAX_TOTAL_BYTES = 8 * 1024 * 1024
TEXT_SUFFIXES = {".md", ".py", ".json", ".txt", ".yaml"}
BLOCKED_COMPONENTS = {
    "runs", "private", "local", "vendor", "third_party", "third-party", "node_modules",
    "rpm", ".git", ".github", "00_project_management", "01_planning", "09_documents",
}
WINDOWS_DEVICE_NAME = re.compile(r"(?:CON|PRN|AUX|NUL|COM[1-9]|LPT[1-9])", re.IGNORECASE)
BLOCKERS = {
    "release_authorization": "The v1.0.0 tag and release require all three jobs on the main commit to pass.",
    "human_review": "Review each included file and resolve third-party attribution and redistribution rights.",
    "clean_install": "Reproduce a clean dependency install and the public examples for the reviewed package.",
    "licensed_reproduction": "Re-run selected native fixtures in licensed Fluent/SpaceClaim and verify their saved meshes.",
}
PATTERNS = {
    "credential_private_key": re.compile(
        r"-----BEGIN (?:[A-Z]+ )*PRIVATE KEY(?: BLOCK)?-----|(?:^|\s)PuTTY-User-Key-File-",
    ),
    "credential_token": re.compile(
        r"\b(?:sk-(?:proj-|svcacct-|live-|test-)?[A-Za-z0-9_-]{16,}|"
        r"gh[pousr]_[A-Za-z0-9]{16,}|github_pat_[A-Za-z0-9_]{16,}|"
        r"glpat-[A-Za-z0-9_-]{16,}|xox[baprs]-[A-Za-z0-9-]{16,}|"
        r"(?:AKIA|ASIA)[A-Z0-9]{16}|AIza[A-Za-z0-9_-]{35})\b"
    ),
    "credential_assignment": re.compile(
        r"""(?i)\b(?:api[-_ ]?key|access[-_ ]?token|auth[-_ ]?token|secret[-_ ]?key|"""
        r"""client[-_ ]?secret|password|passwd)\b["']?\s*[:=]\s*"""
        r"""(?:["'][^"'<>{}\s]{6,}["']|(?!["'<>{])[A-Za-z0-9+/_=-]{12,})"""
        r"""|\bauthorization\b["']?\s*[:=]\s*["']?bearer\s+[A-Za-z0-9._~+/-]{12,}"""
        r"""|\b[a-z][a-z0-9+.-]*\x3a//[^\s"""
        r""":/@]+:[^\s/@]+@""",
    ),
    "machine_path": re.compile(
        r"(?<![\w/])[A-Za-z]:[\\/]+|(?<![\w\\])\\\\[\w.-]+[\\/]+|"
        r"\bfile\x3a/+|(?<![:/\w])/(?:home|mnt|Users|Volumes|media|root|opt|usr/local|tmp"
        r"|var/(?:lib|tmp|log)|data|nix)/"
    ),
    "vendor_material": re.compile(
        r"(?i)(?:copyright|©)"
        r".*\b(?:ansys(?:,? inc\.?| ltd\.?)?|spaceclaim corporation)\b"
        r"|(?:^|\s)(?:ANSYS CONFIDENTIAL|CONFIDENTIAL AND PROPRIETARY)"
    ),
}


class InvalidArchive(ValueError):
    """An archive did not match the audited payload."""


class RejectedPath(ValueError):
    """An allowlist or filesystem safety check failed."""


def check_name(name):
    relative = PurePosixPath(name)
    if (not re.fullmatch(r"[A-Za-z0-9_./-]+", name)
            or relative.is_absolute() or str(relative) != name or ".." in relative.parts
            or any(part.casefold() in BLOCKED_COMPONENTS for part in relative.parts)
            or any(part.endswith((".", " ")) or WINDOWS_DEVICE_NAME.fullmatch(part.split(".", 1)[0])
                   for part in relative.parts)
            or any(part.startswith(".") for part in relative.parts if name not in {
                ".gitattributes", ".gitignore",
            })
            or (relative.suffix not in TEXT_SUFFIXES
                and name not in {".gitattributes", ".gitignore", "VERSION"})):
        raise RejectedPath("invalid_allowlist_path")
    return relative


def safe_stat(path):
    info = path.lstat()
    if stat.S_ISLNK(info.st_mode) or (
        getattr(info, "st_file_attributes", 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT
    ):
        raise RejectedPath("link_or_reparse_point")
    return info


def check_directory(path):
    for entry in (*reversed(path.parents), path):
        if not stat.S_ISDIR(safe_stat(entry).st_mode):
            raise RejectedPath("not_a_directory")


def checked_read(root, relative):
    path = root.joinpath(*relative.parts)
    check_directory(path.parent)
    info = safe_stat(path)
    if not stat.S_ISREG(info.st_mode) or info.st_nlink > 1:
        raise RejectedPath("not_a_single_link_regular_file")
    if not path.resolve(strict=True).is_relative_to(root):
        raise RejectedPath("path_escape")
    if info.st_size > MAX_FILE_BYTES:
        raise RejectedPath("file_size_limit")
    with path.open("rb") as source:
        if not os.path.samestat(info, os.fstat(source.fileno())):
            raise RejectedPath("source_changed")
        data = source.read(MAX_FILE_BYTES + 1)
        current = os.fstat(source.fileno())
    check_directory(path.parent)
    if (not os.path.samestat(info, safe_stat(path))
            or (current.st_size, current.st_mtime_ns) != (info.st_size, info.st_mtime_ns)
            or len(data) != info.st_size):
        raise RejectedPath("source_changed")
    return data


def scan_text(data):
    try:
        content = data.decode("utf-8")
    except UnicodeDecodeError:
        yield None, "non_utf8_or_binary"
        return
    for line_number, line in enumerate(content.split("\n"), 1):
        if any(ord(char) < 32 and char not in "\r\t" for char in line):
            yield line_number, "binary_control_character"
        for category, pattern in PATTERNS.items():
            if pattern.search(line):
                yield line_number, category


def checksum(data):
    return hashlib.sha256(data).hexdigest()


def audit_sources(root, allowlist, generated):
    files, findings = {}, []
    seen = set()
    total_bytes = 0
    sources = [(name, "allowlisted_source") for name in allowlist]
    sources.extend((name, "generated_document") for name in generated)
    for name, origin in sources:
        try:
            relative = check_name(name)
            if name.casefold() in seen:
                raise RejectedPath("duplicate_archive_path")
            seen.add(name.casefold())
            data = (checked_read(root, relative) if origin == "allowlisted_source"
                    else generated[name].encode("utf-8"))
        except RejectedPath as exc:
            # Invalid names are not necessarily safe to echo.
            findings.append({"file": None if str(exc) == "invalid_allowlist_path" else name,
                             "line": None, "category": str(exc)})
            continue
        except FileNotFoundError:
            findings.append({"file": name, "line": None, "category": "missing_source"})
            continue
        except OSError:
            findings.append({"file": name, "line": None, "category": "source_io_error"})
            continue

        total_bytes += len(data)
        if total_bytes > MAX_TOTAL_BYTES:
            findings.append({"file": name, "line": None, "category": "payload_size_limit"})
            break
        problems = list(scan_text(data))
        findings.extend({"file": name, "line": line, "category": category}
                        for line, category in problems)
        if not problems:
            files[name] = data, origin
    return files, findings


def verify_candidate(archive_path, manifest_path, rows, manifest):
    if manifest_path.read_bytes() != manifest:
        raise InvalidArchive("external_manifest_mismatch")

    expected = {row["path"]: (row["bytes"], row["sha256"]) for row in rows}
    expected["MANIFEST.sha256"] = len(manifest), checksum(manifest)
    with zipfile.ZipFile(archive_path) as archive:
        entries = archive.infolist()
        names = [entry.filename for entry in entries]
        if len({name.casefold() for name in names}) != len(names):
            raise InvalidArchive("duplicate_archive_member")
        if set(names) != set(expected):
            raise InvalidArchive("archive_member_set_mismatch")
        for entry in entries:
            if entry.create_system != 3 or not stat.S_ISREG(entry.external_attr >> 16):
                raise InvalidArchive("non_regular_archive_member")
            size, digest = expected[entry.filename]
            if entry.file_size != size:
                raise InvalidArchive("archive_member_size_mismatch")
            data = archive.read(entry)
            if entry.filename == "MANIFEST.sha256" and data != manifest:
                raise InvalidArchive("embedded_manifest_mismatch")
            if len(data) != size or checksum(data) != digest:
                raise InvalidArchive("archive_member_checksum_mismatch")


def write_candidate(output, files):
    rows = [{"path": name, "sha256": checksum(data), "bytes": len(data), "origin": origin}
            for name, (data, origin) in sorted(files.items())]
    manifest = "".join(f"{row['sha256']}  {row['path']}\n" for row in rows).encode("utf-8")
    archive_path = output / "auto-meshing-local-review.zip"
    manifest_path = output / "MANIFEST.sha256"
    temporary_archive = archive_path.with_suffix(".zip.tmp")
    temporary_manifest = manifest_path.with_suffix(".sha256.tmp")
    try:
        with zipfile.ZipFile(temporary_archive, "x") as archive:
            for name, data in [(name, files[name][0]) for name in sorted(files)] + [
                ("MANIFEST.sha256", manifest),
            ]:
                entry = zipfile.ZipInfo(name)
                entry.create_system = 3
                entry.external_attr = 0o100644 << 16
                archive.writestr(entry, data, compress_type=zipfile.ZIP_DEFLATED)
        with temporary_manifest.open("xb") as stream:
            stream.write(manifest)
        verify_candidate(temporary_archive, temporary_manifest, rows, manifest)
        with temporary_archive.open("rb") as stream:
            archive_hash = hashlib.file_digest(stream, "sha256").hexdigest()
        temporary_manifest.rename(manifest_path)
        temporary_archive.rename(archive_path)
    except (OSError, zipfile.BadZipFile, EOFError, RuntimeError, zlib.error) as exc:
        raise InvalidArchive("archive_io_or_decode_error") from exc
    finally:
        temporary_archive.unlink(missing_ok=True)
        temporary_manifest.unlink(missing_ok=True)
        if not archive_path.exists():
            manifest_path.unlink(missing_ok=True)

    return rows, {
        "path": archive_path.name,
        "sha256": archive_hash,
        "manifest_sha256": checksum(manifest),
    }


def build_candidate(root, output, *, allowlist=ALLOWLIST, generated=GENERATED):
    root, output = Path(root).absolute(), Path(output).absolute()
    check_directory(root)
    check_directory(output.parent)
    if output.resolve() == root or output in root.parents:
        raise RejectedPath("invalid_output_directory")
    if any(part == ".." for part in output.parts):
        raise RejectedPath("invalid_output_directory")
    output.mkdir(exist_ok=False)
    files, findings = audit_sources(root.resolve(strict=True), allowlist, generated)
    audit = {
        "schema": "am07-release-preparation-v1",
        "publication_status": "not_publishable",
        "content_scan_status": "failed" if findings else "passed",
        "candidate_status": "rejected",
        "archive_verification_status": "not_run",
        "intended_scope": ["heat-exchanger planning and STEP triage", "public V221 and Gmsh benchmarks",
                           "CHT and periodic mesh bridging", "GCI and solver handoff"],
        "exclusions": [
            "runs, local project management, private data, geometry and mesh artifacts",
            "vendor assets, cloud advisor and native executables",
            "development baseline lock and repository automation metadata",
        ],
        "publication_blockers": BLOCKERS,
        "findings": findings,
        "files": [],
        "archive": None,
    }
    if not findings:
        try:
            audit["files"], audit["archive"] = write_candidate(output, files)
        except InvalidArchive as exc:
            audit["archive_verification_status"] = "failed"
            findings.append({"file": "auto-meshing-local-review.zip", "line": None, "category": str(exc)})
        else:
            audit["candidate_status"] = "built"
            audit["archive_verification_status"] = "passed"
    (output / "release-audit.json").write_text(
        json.dumps(audit, indent=2, ensure_ascii=False) + "\n", encoding="utf-8",
    )
    return audit


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).parent.parent)
    parser.add_argument("--output-dir", type=Path, required=True, help="New directory with an existing parent")
    args = parser.parse_args(argv)
    try:
        audit = build_candidate(args.root, args.output_dir)
    except FileExistsError:
        print("Output directory already exists.", file=sys.stderr)
        return 2
    except RejectedPath as exc:
        print(f"Release preparation failed: {exc}", file=sys.stderr)
        return 2
    except OSError:
        print("Release preparation failed: filesystem I/O error.", file=sys.stderr)
        return 2
    print(f"Candidate {audit['candidate_status']}. Publication status: {audit['publication_status']}.")
    return 1 if audit["findings"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
