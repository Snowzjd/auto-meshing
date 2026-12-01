# Acceptance evidence

Define acceptance criteria before judging the output. No universal orthogonal-quality, skewness,
aspect-ratio, cell-count, hex-fraction or y+ limit is supplied by this skill.
If a required criterion is missing, report measured data and `needs_review` rather than invent a pass.

| Check | Required evidence |
|---|---|
| Input identity | Source hash, units, expected regions/names; source remains unchanged unless editing authorized |
| Persistence | Saved bytes/hash plus actual fresh-session read and matching core statistics |
| Naming | Source-to-export/runtime name mapping, region types, sizes and any software-created splits/shadows |
| Mesh family | Counts by supported cell type, agreed hex fraction basis, permitted transition/layer types |
| Quality | Native mesh-check output, signed volume validity, agreed quality metrics and thresholds, per-region outliers |
| Shared interfaces | Actual face/cell/node adjacency or an equally strong backend-specific connectivity representation |
| Periodicity | Pair identity, bijective pairing where conformal, agreed transform and tolerance |
| Boundary layers | Applied scopes and measurable layer evidence; requested count alone is not proof of realized layers |

For a face-based conformal representation, a shared face references two valid cells in the expected
regions and one common global node loop. Check every required interface, valid node IDs, duplicate
loop entries, missing/one-sided faces, unexpected region adjacencies and interface type. A wall/shadow
representation requires checking the actual pairing and node correspondence; do not require identical
face IDs across every backend. Coincident coordinates or CAD “no contacts” screenshots are insufficient.

Native HDF5 layout is implementation-specific. Pin the reader's supported layout/version and
cross-check counts with the application's reopened mesh; unknown layouts must not silently pass.

Preserve `pass`, `fail`, `not_run`, `unsupported` and `needs_review` separately. A missing artifact,
parser error or absent report section is never a zero-defect result. Link the raw reports and the exact
mesh hash they describe. Keep private evidence local even when the skill repository is public.
