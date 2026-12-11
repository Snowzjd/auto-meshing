# AM-04-01 qualified rectangular size adaptation

Seven exact rectangular-duct dimensions passed the B2-v1 workflow in Fluent V221, including native CAD provenance, final mesh save, fresh-session reopen, and independent structure, strict-layer and lineage checks. This qualifies hexcore-hybrid meshes on these points; it does not establish arbitrary CAD or continuous dimensional coverage.

| Case | L × W × H (mm) | Cells | Minimum OQ | Strict wall faces |
|---|---|---:|---:|---:|
| BASE | 40.0 × 10.0 × 10.0 | 137196 | 0.111383 | 15140 |
| L01 | 30.0 × 10.0 × 10.0 | 103740 | 0.152694 | 11320 |
| L02 | 50.0 × 10.0 × 10.0 | 170006 | 0.111383 | 18860 |
| W01 | 40.0 × 7.5 × 10.0 | 108566 | 0.134604 | 13312 |
| W02 | 40.0 × 12.5 × 10.0 | 125313 | 0.156427 | 13580 |
| H01 | 40.0 × 10.0 × 7.5 | 108940 | 0.145590 | 13304 |
| H02 | 40.0 × 10.0 × 12.5 | 125005 | 0.136456 | 13548 |

All 99,064 wall faces have zero violated and unknown height results. Three physical layers remain 0.100/0.120/0.144 mm with 1.2 growth, 0.364 mm total and 5% relative tolerance; positive volumes, minimum OQ ≥ 0.1, fewer than 1,000,000 cells, six boundaries, one connected fluid domain and exact shared-cap lineage are required.

B2 uses net-sectional hydraulic length to select bounded mesh controls. It retains AM03 absolute controls for smaller cross sections and coarsens the two larger cross sections; physical layers never scale. W02/H02 have 19.24%/19.71% fewer cells than fixed-control A. OQ improves for W02 and decreases for H02 while staying above the same gate; no universal quality improvement or CFD-accuracy claim follows.

The original research matrix comprises 7 accepted A runs,5 accepted B0 runs and2 accepted T02 single-parameter trials. Original narrow-section B0 failures are retained and are not relabeled as B2. Final B2 acceptance uses 7 new executions.

Final old-entry AM03 regression after the final source freeze passed with 137196 cells, 0.111383 minimum OQ, 15140 fully satisfied wall faces and fresh native reopen. The 119 protected baseline references remained unchanged. The official baseline mesh SHA-256 is `401d03f4137a6a8edf6adee2f20f6e66d5324a94ce1019b57107c285984cfdc1`.

Product tests: 393 passed plus 34 subtests; task-local resource-guard tests: 20 passed. Intermittent native-CAD startup and system commit-memory exhaustion remain environment limitations; task-only resource guards and qualified historical runs do not guarantee uninterrupted future execution.

Use the [B2 execution reference](../auto-meshing/references/rectangular-size-adaptation.md). Machine-readable public-fixture identities and metrics are in [evidence](evidence/rectangular-size-adaptation-2026-11-29.json). Full local logs, CAD bundles and the technical report remain under ignored run/output directories. No Git remote is configured, so no GitHub publication is claimed. AM-04-02 has not started.
