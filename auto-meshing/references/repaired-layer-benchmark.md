# V221 planar duct: constrained layer repair

Use this route only for the public 40×10×10 mm duct. It is a separate native
zone-based Hexcore workflow plus explicit coordinate correction; it does not
certify the original Watertight Geometry layer settings or arbitrary CAD.
The output is a hybrid mesh with encoded hexahedra, not an all-hex claim.

Run `scripts/run_v221_repaired_layer_benchmark.py --fluent <V221-executable>
--run-dir <new-directory>` in the repository's dependency environment
(`requirements-dev.txt`: NumPy, h5py and Shapely). The runner rejects an
existing output directory and preserves intermediate artifacts on failure.
It does not install the skill, modify client configuration or change a
user-supplied geometry. The fixture and repair helpers are not standalone
certification of units or a complete mesh.

## Frozen contract

- Input four walls use 0.5 mm quadrilaterals; each inlet/outlet grid square is
  divided into four triangles about its center. Preserve the six exact names.
- Three layers: first wall-normal height 0.0001 m, growth 1.2, total 0.000364 m,
  relative tolerance 0.05. Check each linked original wall-node path, each
  height, successive growth and total; unknown paths cannot pass.
- Preserve geometry and original wall nodes. Projected extrusion heights are
  the acceptance quantity, not edge lengths.
- Fewer than 1,000,000 cells, minimum orthogonal quality at least 0.1,
  positive native minimum volume and total volume 4e-6 m³ within relative 1e-6.
- One fluid region, six exact boundary names/types/planes with complete,
  nonoverlapping coverage and one cell adjacency component.

## Evidence stages

1. Generate and independently read the public surface; preserve its identity.
2. Grow three layers and fill Hexcore in one native meshing session.
3. In a new copy only, trace strict cap mappings and collect all cumulative
   normal-coordinate constraints before writing. Reject conflicting shared
   node paths, incomplete layers or any movement of original wall nodes.
   Compare every non-coordinate HDF object, attribute and dataset unchanged.
4. In a fresh solver, merge the fluid zones and split inlet/outlet zones,
   retain legitimate internal zones, convert hanging nodes and save a native
   case. Do not mistake an unsuccessful interior-zone merge for success.
5. Reopen that case in meshing and export a real mesh; renaming a case suffix
   is not mesh export. Preserve and disclose actual conversion notices.
6. Independently reopen the mesh and bind native save/reopen logs and before/
   after mesh hashes to the explicit SI evidence manifest. Run structural,
   geometry, layer and native quality gates on the same artifact.

For normalized native output, use `inspect_v221_solver_mesh.py` with
`--unit-evidence <manifest>`. This is distinct from the original mesher-mm
reader. Missing intrinsic units are not guessed from coordinate magnitudes:
the explicit SI route requires the native evidence chain and rejects
contradicting HDF units/scaling. It supports only the observed normalized
layouts, not arbitrary legacy parent-face encodings.

Use `inspect_boundary_layers.py <mesh> --solver-evidence <manifest>
--height-contract <contract.json> --out <new-result.json>` to apply the same
strict layer measurement after that structure gate. Omitting the manifest
keeps the original reader behavior; it is not a fallback for unsupported SI
files. The standalone inspector's successful execution is a measurement
report, so callers must still require every wall's `all_faces_satisfied`.

## Limits

The native case-to-mesh operation warns that case boundary-condition values
are lost and may report obsolete merged zone IDs. Known observed notices must
be explicitly recorded, and final native zone names/types must be rechecked;
unknown notices fail closed. This fixture has no solution or physical
boundary-condition values to preserve. Do not reuse this conversion as a
solver-case-preservation workflow.

Original inlet/outlet surfaces may be remeshed during layer growth. Verify
their final plane and coverage rather than claiming all original end-face
vertices survive. Generation, coordinate correction, format conversion,
reopen, structure and height evidence remain separate; this route does not
certify y+, mesh independence, CFD convergence or generic batch support.
