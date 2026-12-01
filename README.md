# Auto Meshing v0.2.0

Released under the [Apache License 2.0](LICENSE). See [VERSION](VERSION).

The [skill entry point](auto-meshing/SKILL.md) provides:
1. **Offline job planner** (`auto-meshing/scripts/plan_job.py`) using Python stdlib.
2. **Ansys Fluent 2022 R1 / SpaceClaim 2022 R1 unified engine (AM-05)** (`auto-meshing/scripts/am05_cli.py`,
   see [docs/am05-engine.md](docs/am05-engine.md)): 16 fixture-qualified Hexcore hybrid cases
   (AM03, 7 rectangular size variants, 2-region conformal CHT, curved ducts C00-C03, and complex
   internal ducts F03/F02/F01), stability 6/6, final regression 16/16 (417,034 strict 3-layer wall
   faces, 0 violations, min OQ 0.1101811143).
3. **Independent Gmsh 4.15.2 all-hex backend (AM-06)** (`auto-meshing/scripts/am06_runner.py`,
   see [docs/am06-gmsh-backend.md](docs/am06-gmsh-backend.md)): 6 verified first-order `hex8`
   (`all_hex`) public benchmarks (BASE, C00, C01, CHT, F03, F02; 16,152 strict 3-layer wall faces,
   0 violations, native `minSJ >= 0.716470`, `minSICN >= 0.202502`, fresh-session MSH 4.1 readback).
   `F01` bifurcation is explicitly documented as unsupported for pure structured-hex Gmsh;
   OpenFOAM `snappyHexMesh` remains deferred on Windows.

Hexcore hybrids and `all_hex` meshes are tracked separately and never conflated. Arbitrary CAD and CFD solver verification, including solver convergence, are outside the verified scope.

## Quick Verification

```text
python -B auto-meshing/scripts/plan_job.py examples/job.json
python -m pip install -r requirements-gmsh.txt
python -B -X utf8 auto-meshing/scripts/am06_runner.py --out-root runs/am06-verify
python -B -m pytest tests/test_plan_job.py tests/test_am06_backends.py tests/test_am06_gmsh_backend.py -q
```

Licensed Fluent 2022 R1 and SpaceClaim 2022 R1 are required only for the Fluent native workflows.
No vendor binaries, manuals, credentials, or private CAD are bundled.
The [payload manifest](MANIFEST.sha256) lists SHA-256 hashes of all packaged files.
