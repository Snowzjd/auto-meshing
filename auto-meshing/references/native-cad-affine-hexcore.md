# Native CAD affine Hexcore benchmark

Use this route only for the fixed 40 × 10 × 10 mm public SpaceClaim duct with Fluent V221. It does not modify the CAD or qualify other geometries.

```text
python auto-meshing/scripts/run_v221_native_affine_benchmark.py --cad <scdoc> --cad-sha256 <SHA256> --fluent <exe> --run-dir <new>
```

Supply the fixture's expected CAD SHA-256, the V221 Fluent executable, and a new run directory. Freeze the CAD and execution source identities by hash for the run. A hash mismatch blocks acceptance; do not substitute a different CAD or source revision under the same run identity.

## Mesh construction

Import the unchanged native CAD through Watertight Geometry, validate its named surface, and generate a 0.4 mm HexMax scaffold solely to recover layer topology. Its core is not a deliverable.

1. Retain the original wall triangles and the topology of all 45,420 native wedges. Construct the affine layers at cumulative offsets of 0.1, 0.22, and 0.364 mm by shrinking the original native wall coordinates in y and z.
2. Use CAD-derived core end triangles, discard the original scaffold core, and fill the core with native classic Hexcore at 0.5 mm.
3. Sew and normalize natively, converting cells with hanging nodes **before** the cap-first interior merge in a fresh solver session. Save the merged mesh and reopen it in a fresh solver session.

Use the dependencies in `requirements-dev.txt`. The input fixture is created by `generate_single_duct_scdoc.py` through SpaceClaim; preserve its native save/reopen evidence. This is a Hexcore hybrid mesh, not all-hex or a CFD solution.

## Acceptance

Do not reduce any checker threshold. All of the following must pass:

- Check all 15,140 wall faces at every node: layer heights of 0.1, 0.12, and 0.144 mm, growth factor 1.2, and total thickness 0.364 mm, with 5% per-node tolerance. No face may be unknown or violated.
- Require minimum orthogonal quality ≥ 0.1, fewer than 1,000,000 cells, strictly positive cell volumes, and total volume of 4 × 10⁻⁶ m³.
- Verify the exact six expected boundary names and one connected fluid region.
- Require exactly one final shared face for each expected wedge–wedge interface, with the exact expected pair of adjacent cell owners. Verify that all 15,140 third-layer caps are shared with the core.

Write `result.json` only after all gates pass, including the fresh solver reopen. Retain failed output and logs for review.

## Evidence status

The 2026-11-26 complete native-CAD run `acceptance-native-cad-04` passed all gates: 137,196 cells, minimum OQ 0.111383, all 15,140 wall faces satisfying the strict height contract, and 98,170 layer-internal faces with unique records and exact owner pairs. The final mesh was natively saved and independently reopened. AM-03 is complete for this fixed fixture only. Historical failed profiles and runs remain failed.

See repository `docs/am03-qualified-native-cad.md` and `docs/evidence/native-cad-affine-hexcore-2026-11-26.json` for hash-bound evidence. Each new run must establish its own complete acceptance.
