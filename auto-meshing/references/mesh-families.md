# Mesh families

| Contract value | Intended meaning | Acceptance implication |
|---|---|---|
| `hexcore` | Hexahedral core with other cells at transitions/walls as required | Report actual counts and fractions by cell type; not an all-hex claim |
| `poly_hexcore` | Hexahedral core combined with polyhedral transition and near-wall treatment | Mixed-cell output; verify boundary-layer treatment and actual composition |
| `all_hex` | All volume cells must satisfy the agreed hexahedron definition | Reject any non-hexahedral volume cells; select a separately validated route |
| `polyhedral` | Polyhedral volume meshing | Does not demonstrate Hexcore/Poly-Hexcore support |
| `tetrahedral` | Tetrahedral volume route, possibly with prism layers | State whether prism or pyramid cells are permitted |

“Unstructured” describes connectivity/organization, not a guarantee of cell shape.
Agree whether a hex percentage is by cell count or physical volume before applying a target.
A core-fill option alone does not establish the overall hex fraction.

Report solver-native types where available. Some exports encode even geometrically hexahedral
cells as generic polyhedra. Do not relabel them by face count alone: use a documented topology
classifier and distinguish topological shape from vendor element tags, or leave composition unresolved.

Independent execution and pure hexahedral generation are separate goals. A backend can be
independent of Fluent while still producing a hybrid mesh; all-hex generation may require
blocking/decomposition and substantial additional engineering.
