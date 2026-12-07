# Auto Meshing v0.5.1

Auto Meshing provides an offline CFD mesh planner and independently verified
native meshing workflows for public benchmark geometries. See the
[skill entry point](auto-meshing/SKILL.md) and [Apache-2.0 license](LICENSE).

## Verified workflows

| Stage | Capability and evidence |
| --- | --- |
| AM-05 | [Fluent and SpaceClaim 2022 R1](docs/am05-engine.md): 16 fixture-qualified Hexcore hybrid cases, including conformal CHT and complex ducts. |
| AM-06 | [Gmsh 4.15.2](docs/am06-gmsh-backend.md): six verified first-order all-hexahedral public benchmarks with fresh-session MSH 4.1 readback. |
| AM-08 | [Cryogenic and supercritical boundary-layer planning](examples/future/am08-supercritical-cryogenic-bl.json), [multi-domain and periodic contracts](examples/future/am08-two-fluid-cht-periodic.json), [four native Gmsh benchmarks](docs/evidence/am08-03-gmsh-benchmarks-2026-12-06.json), and [external STEP import, CHT and periodic verification](docs/evidence/am08-04-step-workflow-2026-12-07.json). |
| AM-09 | [Fixed-wall-height three-grid generation and Celik/Roache GCI](docs/evidence/am09-gci-triad-2026-12-06.json). Metrics can be bound to verified mesh hashes. The public GCI demonstration uses synthetic metrics. |
| AM-10 | The [unified CLI](auto-meshing/scripts/am10_cli.py) provides planning, backend probes and hash-checked checkpoints. [Fluent version discovery](auto-meshing/scripts/am10_fluent_versions.py) treats versions beyond the verified V221 scope as unverified candidates. [Gmsh F01 mixed-layer evidence](docs/evidence/am10-gmsh-f01-eval-2026-12-07.json) covers the symmetric bifurcation with a mixed mesh. |
| AM-11 | [NACA 0020 microfin](docs/am11-airfoil-fin-fluent.md) with a 0.13 mm leading-edge radius. The [Gmsh-to-Fluent bridge](docs/evidence/am11-03-gmsh-to-fluent-airfoil-2026-12-07.json) preserved 53,150 hex and 55,300 wedge cells and all six target layers across 12,738 wall faces. Independent V221 Solver reopen measured minimum OQ 0.2316. |

Gmsh native minSJ/minSICN and Fluent orthogonal quality are reported separately.
The NACA 0020 Fluent Watertight Poly-Hexcore route passed its native OQ and
skewness thresholds but had insufficient six-layer coverage near the sharp
trailing edge. Fluent and SpaceClaim native workflows require the corresponding
licensed installations. OpenFOAM remains a deferred candidate. STEP workflows
are verified on public fixtures. CFD convergence, phase-change stability and
arbitrary CAD support require case-specific verification.

## v0.5.1 patch

The public [dual wall-layer gate](auto-meshing/scripts/am11_fluent_cfd_gate.py)
reports the strict six-layer contract alongside a geometry-based
singularity-aware screening result. The native Gmsh F01 audit supports both
Python-list and NumPy quality results and surfaces worker failures in CI.

## Quick verification

```text
python -B auto-meshing/scripts/plan_job.py examples/job.json
python -m pip install -r requirements-dev.txt
python -B -m pytest tests/test_plan_job.py tests/test_am08_bl_physics.py tests/test_am09_gci_math.py tests/test_am10_fluent_versions.py tests/test_am11_gmsh_to_fluent.py -q
```

Install `requirements-gmsh.txt` to run the pinned native Gmsh tests. The
[payload manifest](MANIFEST.sha256) records the released files. Vendor binaries,
licensed manuals, credentials and private CAD are excluded.
