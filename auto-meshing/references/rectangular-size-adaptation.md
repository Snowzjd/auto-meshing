# AM04 rectangular-size adaptation — B2-v1

**Status — seven exact matrix points qualified.** Fresh B2 executions for BASE, L01, L02, W01, W02, H01 and H02 passed native generation, saved-mesh fresh-session reopen and independent structure/layer/lineage checks. Final AM03 old-entry regression also passed after the code freeze. See the [qualification summary](../../docs/am04-01-qualified-size-adaptation.md). Each future run still needs its own full acceptance.

## Applicability

| Case | L × W × H (mm) |
|---|---|
| BASE | 40 × 10 × 10 |
| L01 | 30 × 10 × 10 |
| L02 | 50 × 10 × 10 |
| W01 | 40 × 7.5 × 10 |
| W02 | 40 × 12.5 × 10 |
| H01 | 40 × 10 × 7.5 |
| H02 | 40 × 10 × 12.5 |

Use an origin-anchored, axis-aligned rectangular duct with one fluid body and the six canonical `am04_geometry.SIDES` boundary names: inlet, outlet, and the four walls in `WALL_NAMES`. The runner recognizes geometry from hash-bound reports of the native CAD after save and reopen, not from fixed face IDs. The current code rejects all other requested sizes, including intermediate values and combined variations.

## What B2-v1 changes

B2 uses native scaffold wedge incidence to reconstruct three strict affine wall layers, then regenerates the core in Fluent V221. The result is **hexcore-hybrid**, not all-hex. Native prism settings alone do not produce or qualify the reconstructed layers.

```python
# W and H are measured in mm from revalidated native CAD evidence.
layer_heights_mm = (0.100, 0.120, 0.144)
t = 0.364
a, b = W - 2*t, H - 2*t
D = 2*a*b / (a+b)
reference_characteristic_length_mm = 9.272
s = min(1.15, max(1.0, D / reference_characteristic_length_mm))
surface_min_mm = 0.25*s
surface_max_mm = 0.50*s
scaffold_hex_min_mm = 0.25
scaffold_hex_max_mm = 0.40*s
final_core_max_mm = 0.50*s
final_tui_core_max_m = final_core_max_mm * 0.001
```

Use the reference characteristic length supplied by the validated controls. Layer heights stay physical and unscaled; the scaffold hex minimum stays fixed. Clearance and cell-count estimates are preflight checks, not evidence of realized mesh quality or cell count.

## Run one matrix point

1. **Prepare native CAD.** Run from the repository root with the required Python dependencies installed. Replace executable and artifact placeholders with host paths; use a separate CAD bundle and run directory for each point.

   ```sh
   python auto-meshing/scripts/am04_run.py prepare-cad --dimensions-mm 40 10 10 --spaceclaim "<SPACECLAIM_EXE>" --cad-dir "<CAD_BUNDLE>"
   ```

2. **Propose parameters.** Generate this complete BASE example as `request.json` from the module environment. Replace both placeholder strings with actual absolute paths in the host’s syntax; relative `cad_file` and `cad_bundle` values are rejected. For another case, use its exact dimensions and matching prepared bundle.

   ```python
   import json
   from pathlib import Path

   request = {
       "schema": "am04-parameter-request-v1",
       "cad_file": "/ABSOLUTE/PATH/TO/NATIVE_CAD_FILE",
       "cad_bundle": "/ABSOLUTE/PATH/TO/CAD_BUNDLE",
       "dimensions_mm": [40, 10, 10],
       "mesh_goal": "hexcore-hybrid",
       "boundary_layers": {
           "layers": 3, "first_height_mm": 0.100, "growth_rate": 1.2,
           "total_height_mm": 0.364, "relative_tolerance": 0.05
       },
       "quality": {
           "minimum_orthogonal_quality": 0.1, "max_cells_exclusive": 1000000,
           "positive_volume": True, "violated_faces": 0, "unknown_faces": 0
       }
   }
   Path("request.json").write_text(json.dumps(request, indent=2) + "\n", encoding="utf-8")
   ```

   ```sh
   python auto-meshing/scripts/am04_parameters.py propose --request request.json --out parameter-contract.json
   ```

   The output must not already exist. Proposal revalidates the frozen CAD evidence without launching native tools and emits `am04-parameter-contract-v1` with `runtime_acceptance: not_run`.

3. **Run B2.** `--parameter-contract` is required. The runner reissues and compares the whole contract, binds it to the loaded CAD and exact request, and pins the contract and evidence.

   ```sh
   python auto-meshing/scripts/am04_run.py mesh --strategy B2 --parameter-contract parameter-contract.json --cad-dir "<CAD_BUNDLE>" --fluent "<FLUENT_V221_EXE>" --run-dir "<RUN_DIR>" --baseline-lock "<BASELINE_LOCK>"
   ```

   Keep source and pinned inputs unchanged during the run. A and B0 remain separate research routes; do not use research overrides as B2 controls or relabel A/B0 results as B2. Any task-local memory guard is an execution safeguard, not product functionality.

## Evidence required for acceptance

- Verify the CAD binding and execution pins, native scaffold arguments and seals, boundary coverage and matching positive wall-face censuses, and reconstructed shell and inlet/outlet caps.
- Require native core-fill checks, metric/census agreement, and a final save followed by a fresh solver reopen. Confirm one connected fluid region, one fluid cell zone, all six expected boundaries, a positive hex count, positive cell volumes, `0 < cells < 1,000,000`, minimum orthogonal quality ≥ 0.1, and zero violated or unknown faces.
- Independently check the final mesh structure, identifiable three-layer wall stacks within 5% of the specified heights, zero unresolved wall faces, exact shell coordinates with zero lineage-node displacement, and native wedge-incidence lineage. A proposal or native-only pass is not acceptance.