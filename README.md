# Auto Meshing v1.0.0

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
