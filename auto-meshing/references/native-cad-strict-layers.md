# V221 native single-duct strict-layer trial

Use `scripts/run_v221_native_layer_benchmark.py --spaceclaim <exe> --fluent <exe>
--run-dir <new-directory> --diagnostic-orthogonal-layers 3` only for the public
40x10x10 mm single-fluid fixture. It builds a real `.scdoc`, reopens it in a
separate SpaceClaim session, then imports that file into Watertight Geometry.
This is a development/rejection benchmark, not a validated production route.

The same Fluent session saves its CAD-derived surface, invokes the host checker,
and proceeds to the layer/volume task only when that surface passes. The host
Python interpreter must have the requirements-dev dependencies; its explicit
PYTHONPATH is preserved while Fluent's PYTHONHOME is excluded from that child.
Native save hashes bind CAD, surface and final mesh; the final mesh is reopened
by a new solver process. Existing mesher-mm readers remain strict; no SI fallback
or coordinate repair is used.

The observed zero-cell CAD surface contains six type-40 `origin-*` reference
zones and six active boundaries. Validate both sets separately. Active shell
edges and original wall-node paths exclude reference facets. Explicit mm units
are required; an absent solver scaling field is allowed only for the exact
zero-cell native CAD surface signature, and is reported as absent. Final volume
output still requires explicit 0.001 scaling. Unknown layouts fail closed.

Keep the frozen three-layer heights 0.1/0.12/0.144 mm, total 0.364 mm, growth 1.2,
5% per-node tolerance, under one million cells, OQ >= 0.1, positive volume and
4e-6 m3 total volume. Require exact names, coverage, connectivity, source identity
and original wall-node preservation. Settings and a generated file do not pass
the strict layer gate.

The 2026-11-25 native trial produced 186,168 cells but OQ 0.0401797 and failed.
Read-only diagnostics also found 2,527 violated and 54 unknown wall faces.
The internal TaskObject ID-to-layer-name attribution adapter remains pending.
Preserve this failure and the distinct historical repaired-surface success;
neither establishes this native route as accepted. See repository
`docs/native-cad-strict-layers.md` and its evidence index.
