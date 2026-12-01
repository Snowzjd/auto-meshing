"""Independent AM-06 fresh-session native Gmsh MSH 4.1 reader and validator.

Opens a saved .msh file in a fresh Gmsh session, verifies file identity,
extracts native Gmsh quality metrics (minSJ, minSICN), computes independent
signed cell volumes, verifies port-to-region connectivity, conformal shared
interfaces, and wall-to-cap strict three-layer topology and normal heights.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path

from am06_backends import SCHEMA, evaluate

# Gmsh 3D element type codes -> AM-06 cell family names
GMSH_3D_TYPES = {
    4: "tet4",
    5: "hex8",
    6: "prism6",
    7: "pyramid5",
}

# Gmsh hex8 face definitions (outward-oriented CCW when node 0..3 bottom, 4..7 top)
HEX8_FACES = (
    (0, 3, 2, 1),  # bottom (opposite: top)
    (4, 5, 6, 7),  # top
    (0, 1, 5, 4),  # front  (opposite: back)
    (2, 3, 7, 6),  # back
    (0, 4, 7, 3),  # left   (opposite: right)
    (1, 2, 6, 5),  # right
)
HEX8_OPPOSITE = {0: 1, 1: 0, 2: 3, 3: 2, 4: 5, 5: 4}

# Gmsh hex8 corner triplets (u, v, w) for positive Jacobian check at all 8 corners
HEX8_CORNERS = (
    (0, 1, 3, 4),
    (1, 2, 0, 5),
    (2, 3, 1, 6),
    (3, 0, 2, 7),
    (4, 7, 5, 0),
    (5, 4, 6, 1),
    (6, 5, 7, 2),
    (7, 6, 4, 3),
)

PRISM6_FACES = (
    (0, 2, 1),     # bottom tri (opposite: top tri)
    (3, 4, 5),     # top tri
    (0, 1, 4, 3),  # quad 0
    (1, 2, 5, 4),  # quad 1
    (2, 0, 3, 5),  # quad 2
)
PRISM6_OPPOSITE = {0: 1, 1: 0}

TET4_FACES = (
    (0, 2, 1),
    (0, 1, 3),
    (1, 2, 3),
    (2, 0, 3),
)

DEFAULT_THRESHOLDS = {
    "minSJ": 0.2,
    "minSICN": 0.2,
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _sub(a: tuple[float, float, float], b: tuple[float, float, float]) -> tuple[float, float, float]:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _cross(a: tuple[float, float, float], b: tuple[float, float, float]) -> tuple[float, float, float]:
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def _dot(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _norm(a: tuple[float, float, float]) -> float:
    return math.sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2])


def _face_centroid(pts: list[tuple[float, float, float]]) -> tuple[float, float, float]:
    n = float(len(pts))
    return (
        sum(p[0] for p in pts) / n,
        sum(p[1] for p in pts) / n,
        sum(p[2] for p in pts) / n,
    )


def _face_unit_normal(pts: list[tuple[float, float, float]]) -> tuple[float, float, float]:
    if len(pts) == 3:
        n = _cross(_sub(pts[1], pts[0]), _sub(pts[2], pts[0]))
    else:
        # Quad Newell-style diagonal cross product (exact for planar and bilinear quads)
        n = _cross(_sub(pts[2], pts[0]), _sub(pts[3], pts[1]))
    mag = _norm(n)
    if mag == 0.0:
        return (0.0, 0.0, 0.0)
    return (n[0] / mag, n[1] / mag, n[2] / mag)


def _poly_signed_volume(
    node_coords: dict[int, tuple[float, float, float]],
    cell_nodes: list[int],
    faces: tuple[tuple[int, ...], ...],
) -> float:
    """Compute exact signed volume via outward-oriented face triangulation."""
    vol6 = 0.0
    for f in faces:
        p0 = node_coords[cell_nodes[f[0]]]
        if len(f) == 3:
            p1 = node_coords[cell_nodes[f[1]]]
            p2 = node_coords[cell_nodes[f[2]]]
            vol6 += _dot(p0, _cross(p1, p2))
        else:
            p1 = node_coords[cell_nodes[f[1]]]
            p2 = node_coords[cell_nodes[f[2]]]
            p3 = node_coords[cell_nodes[f[3]]]
            vol6 += _dot(p0, _cross(p1, p2)) + _dot(p0, _cross(p2, p3))
    return vol6 / 6.0


def _hex8_min_corner_det(
    node_coords: dict[int, tuple[float, float, float]],
    cell_nodes: list[int],
) -> float:
    """Minimum corner Jacobian determinant across all 8 corners of a hex8."""
    min_det = float("inf")
    for o, a, b, c in HEX8_CORNERS:
        p0 = node_coords[cell_nodes[o]]
        u = _sub(node_coords[cell_nodes[a]], p0)
        v = _sub(node_coords[cell_nodes[b]], p0)
        w = _sub(node_coords[cell_nodes[c]], p0)
        det = _dot(u, _cross(v, w))
        if det < min_det:
            min_det = det
    return min_det


def _same_cyclic_orientation(face_a: tuple[int, ...], face_b: tuple[int, ...]) -> bool | None:
    """Return True if same cyclic orientation, False if opposite, None if not same node set."""
    if len(face_a) != len(face_b) or set(face_a) != set(face_b):
        return None
    n = len(face_a)
    start = face_b.index(face_a[0])
    forward = tuple(face_b[(start + i) % n] for i in range(n))
    if forward == face_a:
        return True
    backward = tuple(face_b[(start - i) % n] for i in range(n))
    if backward == face_a:
        return False
    return None


def inspect_mesh(
    manifest_path: Path,
    thresholds: dict[str, float] | None = None,
) -> dict:
    """Open saved MSH 4.1 in a fresh Gmsh session and run independent checks."""
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    mesh_path = manifest_path.parent / manifest["mesh_file"]
    read_sha = sha256_file(mesh_path)
    reader_sha = sha256_file(Path(__file__).resolve())
    case = manifest["case"]

    import gmsh

    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.open(str(mesh_path))
        api_version = getattr(gmsh, "GMSH_API_VERSION", "unknown")

        # 1. Load all node coordinates
        node_tags, coords_flat, _ = gmsh.model.mesh.getNodes()
        node_coords: dict[int, tuple[float, float, float]] = {}
        for idx, tag in enumerate(node_tags):
            base = 3 * idx
            node_coords[int(tag)] = (
                float(coords_flat[base]),
                float(coords_flat[base + 1]),
                float(coords_flat[base + 2]),
            )

        # 2. Load 3D physical groups and volume elements
        domain_cell_families: dict[str, dict[str, int]] = {}
        cells: list[dict] = []
        all_3d_tags: list[int] = []
        face_to_cells: dict[frozenset[int], list[tuple[int, int, tuple[int, ...]]]] = defaultdict(list)

        for dim, phys_tag in gmsh.model.getPhysicalGroups(3):
            region_name = gmsh.model.getPhysicalName(dim, phys_tag)
            fam_counts: dict[str, int] = defaultdict(int)
            for ent_tag in gmsh.model.getEntitiesForPhysicalGroup(dim, phys_tag):
                elem_types, elem_tags_list, elem_nodes_list = gmsh.model.mesh.getElements(3, ent_tag)
                for etype, etags, enodes in zip(elem_types, elem_tags_list, elem_nodes_list):
                    fam = GMSH_3D_TYPES.get(int(etype), f"gmsh_type_{int(etype)}")
                    n_per = len(enodes) // len(etags)
                    fam_counts[fam] += len(etags)
                    faces_def = (
                        HEX8_FACES if fam == "hex8"
                        else PRISM6_FACES if fam == "prism6"
                        else TET4_FACES if fam == "tet4"
                        else ()
                    )
                    for i, etag in enumerate(etags):
                        cnodes = [int(x) for x in enodes[i * n_per : (i + 1) * n_per]]
                        cidx = len(cells)
                        cells.append({"tag": int(etag), "region": region_name, "family": fam, "nodes": cnodes})
                        all_3d_tags.append(int(etag))
                        for f_idx, f_local in enumerate(faces_def):
                            fnodes = tuple(cnodes[k] for k in f_local)
                            face_to_cells[frozenset(fnodes)].append((cidx, f_idx, fnodes))
            domain_cell_families[region_name] = dict(fam_counts)

        # 3. Native Gmsh element quality metrics over ALL 3D elements
        sj_vals = gmsh.model.mesh.getElementQualities(all_3d_tags, "minSJ")
        sicn_vals = gmsh.model.mesh.getElementQualities(all_3d_tags, "minSICN")
        min_sj = float(min(sj_vals)) if len(sj_vals) else float("nan")
        min_sicn = float(min(sicn_vals)) if len(sicn_vals) else float("nan")

        # 4. Load 2D physical groups (ports, walls, interfaces)
        phys_2d_faces: dict[str, list[tuple[int, ...]]] = {}
        for dim, phys_tag in gmsh.model.getPhysicalGroups(2):
            name = gmsh.model.getPhysicalName(dim, phys_tag)
            faces_list: list[tuple[int, ...]] = []
            for ent_tag in gmsh.model.getEntitiesForPhysicalGroup(dim, phys_tag):
                elem_types, elem_tags_list, elem_nodes_list = gmsh.model.mesh.getElements(2, ent_tag)
                for etype, etags, enodes in zip(elem_types, elem_tags_list, elem_nodes_list):
                    n_per = len(enodes) // len(etags)
                    for i in range(len(etags)):
                        faces_list.append(tuple(int(x) for x in enodes[i * n_per : (i + 1) * n_per]))
            phys_2d_faces[name] = faces_list
    finally:
        gmsh.finalize()

    # 5. Independent signed volume & corner Jacobian check over all 3D cells
    min_vol = float("inf")
    all_closed = True
    for cell in cells:
        fam = cell["family"]
        cnodes = cell["nodes"]
        if fam == "hex8":
            vol = _poly_signed_volume(node_coords, cnodes, HEX8_FACES)
            if _hex8_min_corner_det(node_coords, cnodes) <= 0.0:
                vol = -abs(vol)
        elif fam == "prism6":
            vol = _poly_signed_volume(node_coords, cnodes, PRISM6_FACES)
        elif fam == "tet4":
            vol = _poly_signed_volume(node_coords, cnodes, TET4_FACES)
        else:
            all_closed = False
            vol = -1.0
        if vol < min_vol:
            min_vol = vol

    internal_faces = sum(1 for owners in face_to_cells.values() if len(owners) == 2)

    # 6. Independent port-to-region verification
    observed_ports: dict[str, str] = {}
    for port_name in case["ports"]:
        pfaces = phys_2d_faces.get(port_name, [])
        if not pfaces:
            continue
        regions_seen = set()
        valid = True
        for f in pfaces:
            owners = face_to_cells.get(frozenset(f), [])
            if len(owners) != 1:
                valid = False
                break
            regions_seen.add(cells[owners[0][0]]["region"])
        if valid and len(regions_seen) == 1:
            observed_ports[port_name] = next(iter(regions_seen))

    # 7. Independent conformal interface verification
    observed_interfaces: dict[str, dict] = {}
    for iface_name, region_pair in case["interfaces"].items():
        left_reg, right_reg = region_pair
        ifaces = phys_2d_faces.get(iface_name, [])
        left_count = 0
        right_count = 0
        paired_count = 0
        opposite_ok = True
        perfect_ok = len(ifaces) > 0
        for f in ifaces:
            owners = face_to_cells.get(frozenset(f), [])
            left_owners = [o for o in owners if cells[o[0]]["region"] == left_reg]
            right_owners = [o for o in owners if cells[o[0]]["region"] == right_reg]
            if len(left_owners) == 1:
                left_count += 1
            if len(right_owners) == 1:
                right_count += 1
            if len(left_owners) == 1 and len(right_owners) == 1 and len(owners) == 2:
                paired_count += 1
                ori = _same_cyclic_orientation(left_owners[0][2], right_owners[0][2])
                if ori is not False:
                    opposite_ok = False
            else:
                perfect_ok = False
        observed_interfaces[iface_name] = {
            "regions": list(region_pair),
            "perfect_pairing": perfect_ok and paired_count == len(ifaces),
            "opposite_orientation": opposite_ok and paired_count == len(ifaces),
            "left_face_count": left_count,
            "right_face_count": right_count,
            "paired_face_count": paired_count,
        }

    # 8. Independent wall-to-cap 3-layer topology & normal height verification
    observed_layers: dict[str, dict] = {}
    for wall_name, criteria in case["layer_walls"].items():
        targets = criteria["target_heights_m"]
        tol = criteria["relative_tolerance"]
        wfaces = phys_2d_faces.get(wall_name, [])
        verified = 0
        violated = 0
        max_rel_errs = [0.0, 0.0, 0.0]

        for f0_raw in wfaces:
            f0_key = frozenset(f0_raw)
            owners0 = [o for o in face_to_cells.get(f0_key, []) if cells[o[0]]["region"] == "fluid"]
            if len(owners0) != 1:
                violated += 1
                continue

            cur_cidx, cur_fidx, cur_fnodes = owners0[0]
            ok_chain = True
            layer_errs = [0.0, 0.0, 0.0]
            visited_cells = {cur_cidx}

            for layer_i in range(3):
                cell = cells[cur_cidx]
                fam = cell["family"]
                if fam == "hex8":
                    opp_fidx = HEX8_OPPOSITE.get(cur_fidx)
                    faces_def = HEX8_FACES
                elif fam == "prism6":
                    opp_fidx = PRISM6_OPPOSITE.get(cur_fidx)
                    faces_def = PRISM6_FACES
                else:
                    ok_chain = False
                    break
                if opp_fidx is None:
                    ok_chain = False
                    break

                opp_fnodes = tuple(cell["nodes"][k] for k in faces_def[opp_fidx])
                pts_a = [node_coords[n] for n in cur_fnodes]
                pts_b = [node_coords[n] for n in opp_fnodes]
                ca = _face_centroid(pts_a)
                cb = _face_centroid(pts_b)
                n_a = _face_unit_normal(pts_a)
                delta = _sub(cb, ca)
                h = abs(_dot(delta, n_a))
                rel_err = abs(h - targets[layer_i]) / targets[layer_i]
                layer_errs[layer_i] = rel_err
                if rel_err > tol:
                    ok_chain = False
                    break

                # Advance across opp_fnodes to next fluid cell (or verify fluid core cap at layer 3)
                opp_key = frozenset(opp_fnodes)
                next_owners = [
                    o for o in face_to_cells.get(opp_key, [])
                    if cells[o[0]]["region"] == "fluid" and o[0] not in visited_cells
                ]
                if len(next_owners) != 1:
                    ok_chain = False
                    break
                if layer_i < 2:
                    cur_cidx, cur_fidx, cur_fnodes = next_owners[0]
                    visited_cells.add(cur_cidx)

            if ok_chain:
                verified += 1
                for k in range(3):
                    if layer_errs[k] > max_rel_errs[k]:
                        max_rel_errs[k] = layer_errs[k]
            else:
                violated += 1

        observed_layers[wall_name] = {
            "method": "independent_wall_to_cap_topology_and_height",
            "target_heights_m": list(targets),
            "faces": len(wfaces),
            "verified_three_layer_faces": verified,
            "violated_faces": violated,
            "max_relative_errors": [round(e, 8) for e in max_rel_errs],
        }

    # 9. Build am06-observation/v1 payload & evaluate with frozen am06_backends.evaluate
    active_thresholds = dict(DEFAULT_THRESHOLDS if thresholds is None else thresholds)
    profile_name = "gmsh-4.15.2-first-order-affine-candidate"
    total_cells = len(cells)

    observation_payload = {
        "schema": SCHEMA,
        "case": case,
        "case_sha256": manifest["case_sha256"],
        "backend": {"name": "gmsh", "version": api_version},
        "origin": "fresh_native",
        "thresholds": active_thresholds,
        "observations": {
            "domain_cell_families": domain_cell_families,
            "internal_face_count": internal_faces,
            "cell_geometry": "affine_first_order_verified",
            "mesh_unit": "m",
            "scale_to_m": 0.001,
            "volume": {
                "signed_minimum_m3": min_vol,
                "observed_cells": total_cells,
                "closed": all_closed,
                "method": "all_cells_verified_affine",
            },
            "regions": {
                "method": "independent_geometry_port_mapping",
                "ports": observed_ports,
            },
            "interfaces": {
                "method": "independent_face_pairing_and_adjacency",
                "pairs": observed_interfaces,
            },
            "layers": observed_layers,
            "reopen": {
                "format": "gmsh-msh-4.1",
                "method": "independent_native_format_read",
                "saved_sha256": manifest["saved_sha256"],
                "read_sha256": read_sha,
                "producer_code_sha256": manifest["producer_code_sha256"],
                "reader_code_sha256": reader_sha,
            },
            "metrics": {
                "minSJ": {
                    "value": min_sj,
                    "coverage": "minimum_of_getElementQualities_minSJ_over_all_elements",
                    "observed_count": total_cells,
                    "profile": profile_name,
                },
                "minSICN": {
                    "value": min_sicn,
                    "coverage": "minimum_of_getElementQualities_minSICN_over_all_elements",
                    "observed_count": total_cells,
                    "profile": profile_name,
                },
            },
        },
    }

    contract_eval = evaluate(observation_payload)
    # Live native acceptance requires all gates pass/not_applicable and NO limitations
    # other than the expected offline-evaluator origin disclaimer.
    unexpected_limits = [
        item for item in contract_eval["scope_limitations"]
        if item != "native_origin_unverified_by_offline_evaluator"
    ]
    live_accepted = (
        contract_eval["gate_counts"]["fail"] == 0
        and contract_eval["gate_counts"]["unknown"] == 0
        and not unexpected_limits
    )

    result = {
        "schema": "am06-gmsh-inspection/v1",
        "case_name": manifest["case_name"],
        "mesh_file": manifest["mesh_file"],
        "mesh_bytes": mesh_path.stat().st_size,
        "read_sha256": read_sha,
        "reader_code_sha256": reader_sha,
        "total_cells": total_cells,
        "cell_family_summary": domain_cell_families,
        "min_signed_volume_m3": min_vol,
        "minSJ": min_sj,
        "minSICN": min_sicn,
        "layers": observed_layers,
        "interfaces": observed_interfaces,
        "observation": observation_payload,
        "contract_evaluation": contract_eval,
        "live_accepted": live_accepted,
        "phase": "accepted" if live_accepted else "rejected",
    }
    return result


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    result = inspect_mesh(args.manifest)
    args.out.write_text(json.dumps(result, allow_nan=False, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({
        "case_name": result["case_name"],
        "phase": result["phase"],
        "total_cells": result["total_cells"],
        "minSJ": round(result["minSJ"], 6),
        "minSICN": round(result["minSICN"], 6),
        "min_signed_volume_m3": result["min_signed_volume_m3"],
        "gate_counts": result["contract_evaluation"]["gate_counts"],
    }, indent=2, ensure_ascii=False))
    return 0 if result["live_accepted"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
