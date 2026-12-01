# Native V221 public-duct benchmark

Scope: Fluent 2022 R1 / build 10213, Watertight Geometry, double precision, two processes,
one closed 40 × 10 × 10 mm fluid duct. This is a development harness, not an arbitrary CAD adapter.
The runner creates its own public synthetic input; it never opens the user's research model.

## Run and interpret

Install the repository's `requirements-dev.txt` in an isolated Python environment. Invoke
`scripts/run_v221_benchmark.py --fluent <executable> --run-dir <new-directory>`.
The executable must be the licensed V221 installation. The native session uses its own embedded
Python; host h5py/numpy are used only for independent saved-mesh inspection.

Options are deliberately bounded: `--family poly-hexcore|hexcore`, `--size-mm 1.0|0.5`,
`--layers 0|3`, `--layer-profile smooth-transition|uniform-0.1mm`. The uniform profile requires
three layers and freezes a 0.1 mm first height, growth 1.2, total 0.364 mm and 5% relative tolerance.
Each process has a default 900 second timeout; if reached, only the launched
process tree is stopped. Coarse synthetic tests are expected to fit below 1,000,000 cells;
the saved result must satisfy the strict `< 1,000,000` acceptance check. This is an output gate,
not a hard mesher-internal memory or cell-allocation limit.

`result.json` is written only after independent solver reopen, quality and topology checks.
`failure.json` records exceptions; Fluent's exit code alone cannot establish success because
workflow commands may return errors without raising Python exceptions. Each executed task's
state and errors are checked. Exceptions stop the case; there is no automatic parameter relaxation.

Measured height violations write `result.json` with `status=failed` and exit with code 2;
this rejection uses the result report rather than an exception-only `failure.json`.
No-layer results can be `validated` within this fixture's scope. Requested three-layer results
now include actual topology-based coverage and height measurements. They remain `needs_review`:
identifiable stacks and a generation-start message alone do not certify inflation attribution,
target height profile, full coverage or y+. No flow solution is run. See
[layers and interfaces](layers-and-interfaces.md) for the corrected V221 layer invocation.

## Runtime findings

- `%py-exec` executes embedded Python from a native Scheme journal. V221 task arguments use
  `setState` / `getState`, not modern PyFluent `set_state` / `get_state`.
- The fluid-only description in V221 is exactly
  `The geometry consists of only fluid regions with no voids`.
- STL CAD import failed with an unsupported faceted-format error. The standard-library STEP
  fixture imports and meshes, but its face labels were not preserved as named selections.
  Neither route is accepted as a six-named-boundary regression test.
- The native ASCII surface fixture preserves six zones using `FileFormat=Mesh`, `MeshUnit=m`,
  `LengthUnit=mm`. Its original 12 triangles are remeshed by the workflow; it contains no volume cells.
- The current native output stores mm coordinates and a `meshing-to-solver-scaling-factor=0.001`.
  Fresh solver `/file/read-case` applies the factor to meters. The inspector reads the factor and
  verifies physical bounds and face areas; it must not silently treat stored coordinates as meters.
- Solver `/mesh/check`, `/mesh/quality` and `/define/boundary-conditions/list-zones` are the
  demonstrated reopen checks. Meshing uses `/mesh/check-mesh` before exit.
- The mesh file retains unused CAD/surface nodes. Report both stored and face-referenced node counts;
  do not mistake those unused nodes for disconnected volume cells.

## Acceptance and limits

Frozen baseline criteria: fewer than 1,000,000 positive-volume cells; solver minimum orthogonal
quality at least 0.1; total volume 4e-6 m³ within relative 1e-6; one fluid cell region; six exact
boundary names/types/planes/areas; one connected component through two-sided interior faces;
valid face-node/cell indices and encoded hexahedra present. The quality threshold is a test-fixture
criterion, not a universal CFD threshold. Hex presence does not imply hex majority.

`inspect_fluent_mesh.py` interprets the observed V221 HDF5 schema and three-dimensional cell
codes 2/4/5/6/7. It rejects unsupported structure; it does not infer hexahedra from face counts.
Native `.scdoc` import is separately demonstrated by the public two-body fixture; see
[native CAD and height contracts](native-cad-and-layer-contract.md). It is not arbitrary-CAD support.
Shared fluid-solid interfaces use the separate synthetic CHT runner and inspector. Periodic mapping,
solution convergence and mesh independence remain outside the demonstrated scope.

Research patterns: official PyFluent task ordering and separate solver checks were useful, while
modern PyFluent connectivity was not assumed. The implementation is a native version-specific
journal route, independently written rather than a copied community notebook.
