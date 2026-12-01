# AM-03 — fixed native-CAD duct

Historical qualification on 2026-11-26 covers the unchanged 40 × 10 × 10 mm
public rectangular duct and Fluent 2022 R1 Hexcore hybrid meshing. The run
passed the native save and fresh-session reopen gates with 137,196 cells,
minimum orthogonal quality 0.111383 and all 15,140 wall faces satisfying the
specified three-layer height contract. Independent inspection checked
98,170 layer-internal faces for unique records and exact owner pairs.

Use the [reproduction reference](../auto-meshing/references/native-cad-affine-hexcore.md)
and [historical evidence index](evidence/native-cad-affine-hexcore-2026-11-26.json).
Generate the synthetic CAD with the included fixture generator. Preserve the
expected identity of the chosen fixture and record each new run separately.
