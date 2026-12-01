# Offline planning contract v1

`scripts/plan_job.py` accepts a JSON object:

- `schema_version`: integer 1.
- `job_id`: nonempty portable identifier (letters, digits, underscore or hyphen).
- `geometry`: object with nonempty `path` and explicit `units` (`m`, `mm`, `cm`, `um`).
- `backend`: currently `fluent_workflow` only; this means planning support, not an executable adapter.
- `product_version`: nonempty target release string, e.g. `2022 R1`.
- `workflow`: currently `watertight`.
- `mesh_family`: `hexcore`, `poly_hexcore`, `polyhedral` or `tetrahedral`.
- `constraints`: object holding the user/template-derived sizing and layer requirements; may be empty
  at the planning stage, in which case execution still requires resolving them.
- `acceptance`: object with an explicit `checks` array drawn from `reopen`, `names`, `cell_types`,
  `quality`, `connectivity`, `periodicity`, `boundary_layers`. Thresholds may be added here but the
  planner does not interpret or certify them.

Unknown top-level fields are rejected so misspelled constraints cannot disappear silently.
The planner records the input verbatim and adds ordered stages and `runtime_verified: false`.
It does not resolve relative geometry paths, hash sources, launch applications or validate engineering values.
`all_hex` and independent backends are intentionally unsupported until an appropriate adapter is validated.
