# V221 native CAD and boundary-layer height contracts

This route is verified only on the public two-box fixture, using SpaceClaim 2022 R1 / API V21
and Fluent 2022 R1 Watertight Geometry. It does not accept arbitrary external CAD inputs.

## Native CAD route

Run `scripts/run_v221_native_cad_benchmark.py --spaceclaim <executable> --fluent <executable>
--run-dir <new-directory>`. The same host numpy/h5py dependencies as the duct harness are required.

The generator emits two scripts: one creates a 40×10×10 mm fluid body and 40×2×10 mm solid
plate, applies ForceShare at 1e-6 m tolerance, re-enumerates faces, creates 11 named selections
and saves `.scdoc`; the other independently opens the saved file and audits body/group geometry.
The runner verifies reports, identities and unchanged source bytes. CAD reports alone do not
certify shared mesh nodes.

Fluent imports with `FileFormat=CAD`, `FileName=<absolute .scdoc>`, `LengthUnit=mm`, creates
fluid/solid regions and generates Poly-Hexcore without layers. Exact original face names are
required; the surface-fixture aliases are forbidden in this native route. The saved HDF5 interface
must have common node IDs and one cell from each region per interface face. Fresh solver
`/file/read-case`, `/mesh/check`, `/mesh/quality` and zone enumeration complete mesh acceptance.

CAD import changes Fluent's current directory. Journals bind transcript and mesh paths absolutely;
embedded Python captures the original run directory before import for task/state JSON output.
All runners check mesh path, byte size and SHA-256 against inspection evidence before reopen and
before final reporting. Each run uses a new directory and preserves failures.

## Height contract and local diagnostics

Use the duct runner with `--layers 3 --layer-profile uniform-0.1mm --size-mm 0.5`. This freezes:
first height 0.0001 m, growth 1.2, layer heights 0.0001/0.00012/0.000144 m, total height
0.000364 m, and relative tolerance 0.05. No automatic relaxation is implemented.

`inspect_boundary_layers.py` accepts `--height-contract <json>` with exactly the keys
`first_height_m`, `growth_rate`, `total_height_m`, `relative_tolerance`. Total height must match
the geometric sum. Checks follow each original wall-node path through one-to-one cap mappings;
they check each projected layer height, successive ratio and total, not just face averages.
Face states are `satisfied`, `violated`, `unknown`. An observed violation takes precedence over
an incomplete path. Unknown topology cannot pass the height gate. Full layer attribution still
remains separate even if all measurable heights satisfy a contract.

The actual 68,190-cell uniform test passes ordinary mesh checks but violates the strict height
contract and is reported `failed` with nonzero exit. Do not relabel it validated or weaken the 5%
tolerance. Heights are geometric normal projections on this planar duct, not y+.

`diagnose_layer_cells.py` is diagnostic-only: it can recognize one transverse bottom edge merging
into a top vertex and trace onward through cell adjacency. For the older ten unresolved faces,
each path reaches three cells with positive normal travel, but the strict equal-cap prism detector
continues to reject the merge. This does not certify the prescribed thickness or generated layer
attribution. The recognizer and planar normals must not be generalized to curved surfaces silently.

## Orthogonal-layer diagnostic

Add `--diagnostic-orthogonal-layers 3` only to the frozen three-layer uniform-height duct run.
It splits the native workflow immediately before volume generation and sets V221
`/mesh/prism/controls/normal/orthogonal-layers 3`. The journal must read the parameter back
before and after volume generation in the correct order. Missing, duplicate or reordered
confirmations fail the diagnostic. Default workflow settings are unchanged.

The reproduced 68,441-cell result has minimum orthogonal quality 0.200144, but 231 faces have
measured height violations and 640 remain unknown. It is still `failed`, not a verified layer
profile. Keep-first and minimum-height experiments do not justify replacing wall-normal
projection with extrusion length. Embedded `invalid command [...]` output is an execution
error even if the Fluent process exits successfully.

Standalone zone-based probes use a different legacy HDF encoding. Missing unit metadata,
parent/child interfaces and multiple zones must not be silently admitted by this fixture's
reader. Local measurements on such files remain non-acceptance diagnostics until their
independent structural gates are established. No extra option promotes these probes to
production support.
