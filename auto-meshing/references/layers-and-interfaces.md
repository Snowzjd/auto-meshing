# V221 layers and shared fluid-solid interfaces

These are synthetic development tests, not general-purpose CAD acceptance. The host requires
the same numpy/h5py environment as the original duct benchmark; no solver calculation is run.

## Layer execution and evidence

For the public duct, run `run_v221_benchmark.py` with `--layers 3 --size-mm 0.5`.
In the tested V221 native API, explicitly supplying `PrismLayers=True` to volume generation
left the final mesh identical to an equal-sizing no-layer control. Removing that override lets
the workflow resolve its dynamic setting and produces a different mesh with a `Generating Prisms...`
message. This is an empirically isolated V221 invocation issue; do not generalize the same workaround
to other Ansys versions. No-layer runs still explicitly disable the option.

The original control was created and its wall scope saved; that alone did not prove extrusion.
Changing the sharp-angle ignore preference alone did not resolve the issue. No geometric input,
surface sizing or requested layer count was changed in the successful comparison.

`inspect_boundary_layers.py mesh.msh.h5 --layers 3 --out <new.json>` follows each named wall face
through face-cell adjacency. Every recognized step requires disjoint equal-degree caps, one
quadrilateral side per cap edge, a bijection of extrusion edges, wall-normal alignment and positive
inward travel. It reports count/area coverage, projected heights and growth ratios.

The inspector deliberately does not classify split/collapsed/non-prismatic local topology as a
complete layer. Unrecognized faces stay unresolved, including those away from geometric corners.
An ordinary structured grid can also have stacks: topology plus a start marker is insufficient to
promote an inflation result to fully validated. The runner therefore retains `needs_review` even
if every wall face were identifiable, until attribution and the target height profile are certified.
No y+ conclusion follows from geometric heights without a flow solution.

The later [native CAD and height contract](native-cad-and-layer-contract.md) work diagnoses all ten
old unresolved faces without loosening prism recognition, and adds per-vertex height acceptance.
That strict height benchmark currently fails; topological coverage is not height compliance.

## Two-region fixture

`run_v221_cht_benchmark.py --fluent <V221 executable> --run-dir <new-directory> --size-mm 1.0`
generates a 40×10×10 mm fluid duct above a 40×2×10 mm solid plate. Their shared plane is y=0.
The input stores the interface once, with globally shared surface nodes. Surface labels, dimensions,
reference areas and volumes are generated deterministically with a JSON sidecar.

The native workflow describes both fluid and solid regions, explicitly creates regions, assigns
their types, meshes both and writes the output. Boundary naming has two explicit, observed V221
collision mappings: `fluid_ymax` → `fluid_ymax:1`, `solid_ymin` → `solid_ymin:1`. These exact aliases
are frozen in the fixture contract and geometrically checked; arbitrary suffix stripping is forbidden.
Cell-region names are explicitly updated to `fluid` and `solid`.

`inspect_cht_mesh.py` accepts the observed single shared-face HDF5 representation. It checks:

- two typed cell regions with the expected physical bounds and separate connected graphs;
- every interface face has valid distinct adjacent cells, exactly one of each region;
- the same interface face-node list is shared by both sides, with no disjoint coincident interface nodes;
- no other cross-region faces, correct interface plane and area, and one combined connected graph;
- exact exterior face identity, region incidence, geometry and types, valid indices and cell-type encodings.

The solver reopens the saved mesh with `/file/read-case` and may add its matching wall-shadow zone.
The current HDF5 inspector certifies the saved meshing representation; it does not parse solver-written
shadow-pair case files. Fresh solver `mesh/check`, quality and zone enumeration are separate evidence.

Fluent ASCII mesh section 13 uses hexadecimal IDs, but section 45 zone-name records use decimal IDs.
Test IDs above 9; examples containing only IDs 2–7 cannot reveal this formatting bug.

## Failure handling

Quality parsing requires one ordered read/check/quality/zones command sequence. Missing, repeated,
misplaced or conflicting metric blocks and mesh-check warnings/failures are rejected instead of
selecting the first passing values. Case directories and evidence outputs are never overwritten.
Do not broaden this surface-fixture acceptance to periodic interfaces, arbitrary thin gaps, CAD
naming transfer, CFD convergence or mesh independence. Native CAD naming has its own separately
verified two-body fixture and does not inherit this surface fixture's two aliases.
