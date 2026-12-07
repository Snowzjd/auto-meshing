"""Behavior tests for AM-08 multi-domain and periodic inspections."""

from copy import deepcopy
import json
from pathlib import Path
import subprocess
import sys

import pytest


SCRIPT = Path(__file__).resolve().parents[1] / "auto-meshing/scripts/am08_multidomain_inspector.py"
sys.path.insert(0, str(SCRIPT.parent))

from am08_multidomain_inspector import REQUEST_SCHEMA, RESULT_SCHEMA, inspect_multidomain  # noqa: E402


def request():
    return {
        "schema": REQUEST_SCHEMA,
        "domains": [{"name": name, "kind": kind}
                    for name, kind in (("cold", "fluid"), ("wall", "solid"), ("hot", "fluid"))],
        "nodes": {}, "cells": [], "boundaries": {}, "interfaces": {}, "periodic_pairs": {},
    }


def inspect(data):
    return inspect_multidomain(*(data[k] for k in ("nodes", "cells", "domains", "boundaries",
                                                  "interfaces", "periodic_pairs")))


def add_nodes(r, points):
    ids = list(range(len(r["nodes"]), len(r["nodes"]) + len(points)))
    r["nodes"].update(zip(ids, points))
    return ids


def add_cell(r, nodes, domain="cold", kind="hex8"):
    r["cells"].append({"id": len(r["cells"]), "type": kind, "node_ids": nodes, "domain": domain})


def box(r, x, y, z, width=1.0, depth=1.0, height=1.0):
    nodes = add_nodes(r, [(x+dx, y+dy, z+dz) for dz in (0, height)
                          for dx, dy in ((0, 0), (width, 0), (width, depth), (0, depth))])
    add_cell(r, nodes)
    return nodes


def pair(r, transform, tol=1e-8, domain="cold"):
    r["periodic_pairs"]["repeat"] = {"domain": domain, "source_boundary": "s", "target_boundary": "t",
                                    "transform": transform, "tolerance_m": tol}


def period(r):
    return inspect(r)["periodic_pairs"]["repeat"]


def interfaces(r):
    return inspect(r)["interfaces"]


def issue_codes(row):
    return {issue["code"] for issue in row["issues"]}


def parallel_interfaces():
    r = request()
    sections = [add_nodes(r, [(x, y, z) for x, y in ((0, 0), (1, 0), (1, 1), (0, 1))])
                for z in range(4)]
    for i, domain in enumerate(("cold", "wall", "hot")):
        add_cell(r, sections[i] + sections[i+1], domain)
    for name, left, right, section in (("cold_wall", "cold", "wall", 1),
                                        ("wall_hot", "wall", "hot", 2)):
        r["interfaces"][name] = {"left_domain": left, "right_domain": right, "conformal": True}
        r["boundaries"][name] = [sections[section][1:] + sections[section][:1]]
    return r


def test_hybrid_interface_cycles_and_counts_for_two_independent_interfaces():
    r = parallel_interfaces()
    # Replace outer cold hex by a positive pyramidal cell sharing its quad.
    cold = r["cells"][0]
    top = cold["node_ids"][4:]
    tip = add_nodes(r, [(0.5, 0.5, 0.25)])[0]
    cold["type"] = "pyramid5"
    cold["node_ids"] = [top[2], top[1], top[0], top[3], tip]
    r["boundaries"]["cold_wall"][0].reverse()
    result = inspect(r)
    assert result["schema"] == RESULT_SCHEMA
    assert result["status"] == "pass"
    assert result["check_count"] == 2
    for row in result["interfaces"].values():
        assert row["left_face_count"] == row["right_face_count"] == row["paired_face_count"] == 1
        assert row["unpaired_faces"] == row["orientation_mismatches"] == 0


def test_prism_tet_interface_with_reversed_cyclic_rotation():
    r = request()
    nodes = add_nodes(r, [(0,0,0), (1,0,0), (0,1,0), (0,0,1), (1,0,1), (0,1,1), (.3,.3,2)])
    add_cell(r, nodes[:6], "cold", "prism6")
    add_cell(r, [nodes[i] for i in (4,5,3,6)], "wall", "tet4")
    r["interfaces"] = {"wall": {"left_domain": "wall", "right_domain": "cold", "conformal": True}}
    r["boundaries"] = {"wall": [[5, 3, 4]]}
    assert inspect(r)["status"] == "pass"


@pytest.mark.parametrize(("defect", "reason"), [
    ("flipped", "interface_orientation_mismatch"),
    ("dangling", "invalid_interface_owners"),
    ("wrong_domain", "invalid_interface_owners"),
    ("nonmanifold", "nonmanifold_interface_face"),
    ("degenerate", "invalid_interface_geometry"),
    ("folded_owner", "invalid_interface_geometry"),
    ("ghost_nodes", "invalid_interface_owners"),
])
def test_interface_defects_are_rejected(defect, reason):
    r = parallel_interfaces()
    if defect == "flipped":
        a, b, c, d, e, f, g, h = r["cells"][0]["node_ids"]
        r["cells"][0]["node_ids"] = [a, d, c, b, e, h, g, f]
    elif defect == "dangling":
        r["cells"] = r["cells"][1:]
    elif defect == "wrong_domain":
        r["cells"][0]["domain"] = "wall"
    elif defect == "nonmanifold":
        r["cells"].append({**r["cells"][0], "id": 9})
    elif defect == "degenerate":
        for i, node in enumerate(r["cells"][0]["node_ids"][4:]):
            r["nodes"][node] = (0, i, 1)
    elif defect == "folded_owner":
        node = r["cells"][0]["node_ids"][0]
        r["nodes"][node] = (.05, .05, 1.1)
    else:
        a = r["cells"][0]["node_ids"]
        a[4:] = add_nodes(r, [r["nodes"][i] for i in a[4:]])
    result = inspect(r)
    assert result["status"] == "fail"
    row = result["interfaces"]["cold_wall"]
    assert row["status"] == "fail"
    assert reason in issue_codes(row)
    assert row["paired_face_count"] == 0


def test_complete_shared_face_census_required_across_multiple_groups():
    r = parallel_interfaces()
    second = parallel_interfaces()
    offset = len(r["nodes"])
    for i, point in second["nodes"].items():
        r["nodes"][i + offset] = (point[0]+2, *point[1:])
    for cell in second["cells"]:
        add_cell(r, [i+offset for i in cell["node_ids"]], cell["domain"])
    omitted_face = [i+offset for i in second["boundaries"]["cold_wall"][0]]
    r["boundaries"]["wall_hot"].append([i+offset for i in second["boundaries"]["wall_hot"][0]])
    fail = interfaces(r)["cold_wall"]
    assert fail["paired_face_count"] == 1
    assert "interface_face_not_listed" in issue_codes(fail)
    assert fail["unpaired_faces"] == 1
    r["interfaces"]["cold_wall_two"] = deepcopy(r["interfaces"]["cold_wall"])
    r["boundaries"]["cold_wall_two"] = [omitted_face]
    assert inspect(r)["status"] == "pass"
    r["boundaries"]["cold_wall"].append(omitted_face)
    assert "interface_face_listed_more_than_once" in issue_codes(interfaces(r)["cold_wall_two"])


def test_empty_and_nonconformal_groups_are_not_verified():
    r = request()
    assert inspect(r)["status"] == "fail"
    r["interfaces"]["unknown"] = {"left_domain": "cold", "right_domain": "wall", "conformal": True}
    assert interfaces(r)["unknown"]["status"] == "unknown"
    r["interfaces"]["unknown"]["conformal"] = False
    assert interfaces(r)["unknown"]["status"] == "unknown"


def translation(translation_vector=(1, 0, 0), offset=0, tolerance=1e-8):
    r = request()
    nodes = box(r, offset, 0, 0)
    r["boundaries"] = {"s": [[nodes[i] for i in (0,3,7,4)]],
                       "t": [[nodes[i] for i in (5,2,1,6)]]}
    pair(r, {"kind": "translation", "vector_m": translation_vector}, tolerance)
    return r


def test_translation_matches_outward_cycles_independent_of_list_order():
    row = period(translation())
    assert row["status"] == "pass"
    assert row["source_face_count"] == row["target_face_count"] == row["matched_face_count"] == 1
    assert row["max_vertex_error_m"] == row["max_area_relative_error"] == 0


def test_large_offset_translation_retains_real_residual():
    r = translation((1.00001, 0, 0), offset=1e12, tolerance=1e-6)
    assert period(r)["status"] == "fail"
    r["periodic_pairs"]["repeat"]["tolerance_m"] = 2e-5
    assert period(r)["max_vertex_error_m"] == pytest.approx(1e-5, abs=1e-14)
    assert period(r)["status"] == "pass"


@pytest.mark.parametrize(("angle", "axis"), [(90, (0, 0, 4)), (-270, (0, 0, 1))])
def test_rodrigues_90_degree_rotation_about_nonorigin_axis(angle, axis):
    r = request()
    source = box(r, 11, 20, 30)
    target = box(r, 9, 20, 30)
    r["boundaries"] = {"s": [[source[i] for i in (0,3,7,4)]],
                       "t": [[target[i] for i in (2,3,7,6)]]}
    pair(r, {"kind": "rotation", "axis_point_m": (10,20,30),
             "axis_dir": axis, "angle_deg": angle})
    assert period(r)["status"] == "pass"
    assert period(r)["max_vertex_error_m"] == 0


def test_rodrigues_about_diagonal_axis_with_nonorigin_pivot():
    r = request()
    source = box(r, 11, 20, 30)
    target = box(r, 10, 20, 30)
    r["boundaries"] = {"s": [[source[i] for i in (0,3,7,4)]],
                       "t": [[target[i] for i in (2,3,7,6)]]}
    # (dx,dy,dz) goes to (dz,dx,dy) at +120 degrees around (1,1,1).
    pair(r, {"kind": "rotation", "axis_point_m": (10,20,30),
             "axis_dir": (1,1,1), "angle_deg": 120})
    assert period(r)["status"] == "pass"
    assert period(r)["max_vertex_error_m"] < 1e-14


def test_large_coordinate_rotation_preserves_small_orthogonal_components():
    r = request()
    far = 1e12
    offset = 1e-5
    points = [(far, offset, 0), (far, .125+offset, 0), (far, offset, .125)]
    source = add_nodes(r, [*points, (far+.5, offset, 0)])
    rotated = [(-y, x, z) for x, y, z in points]
    target = add_nodes(r, [*rotated, (-offset, far-.5, 0)])
    add_cell(r, source, kind="tet4")
    add_cell(r, [target[i] for i in (0,2,1,3)], kind="tet4")
    r["boundaries"] = {"s": [source[:3]], "t": [target[:3]]}
    pair(r, {"kind": "rotation", "axis_point_m": (0,0,0),
             "axis_dir": (0,0,1), "angle_deg": 90}, tol=1e-6)
    assert period(r)["status"] == "pass"
    assert period(r)["max_vertex_error_m"] == 0
    for node in target:
        x, y, z = r["nodes"][node]
        r["nodes"][node] = (x+offset, y, z)
    assert period(r)["status"] == "fail"


@pytest.mark.parametrize(("defect", "code"), [
    ("shift", "incomplete_periodic_bijection"),
    ("missing_group", "missing_or_empty_periodic_group"),
    ("missing_face", "incomplete_periodic_bijection"),
    ("same_normal", "periodic_orientation_mismatch"),
    ("wrong_domain", "invalid_target_boundary_owner"),
    ("internal", "invalid_target_boundary_owner"),
    ("same_face", "periodic_boundary_face_reused_on_both_sides"),
    ("area", "periodic_area_mismatch"),
])
def test_periodic_defects_reject(defect, code):
    r = translation()
    if defect == "shift":
        r["periodic_pairs"]["repeat"]["transform"]["vector_m"] = (1.01, 0, 0)
    elif defect == "missing_group":
        del r["boundaries"]["t"]
    elif defect == "missing_face":
        nodes = box(r, 0, 2, 0)
        r["boundaries"]["s"].append([nodes[i] for i in (0,3,7,4)])
    elif defect == "same_normal":
        nodes = box(r, 1, 0, 0)
        r["boundaries"]["t"] = [[nodes[i] for i in (0,3,7,4)]]
    elif defect == "wrong_domain":
        r["periodic_pairs"]["repeat"]["domain"] = "hot"
    elif defect == "internal":
        nodes = box(r, 1, 0, 0)
        face = r["boundaries"]["t"][0]
        mapped = {nodes[i]: face[j] for i, j in ((0,2), (3,1), (7,3), (4,0))}
        r["cells"][-1]["node_ids"] = [mapped.get(i, i) for i in nodes]
    elif defect == "same_face":
        r["boundaries"]["t"] = r["boundaries"]["s"]
        r["periodic_pairs"]["repeat"]["transform"] = {
            "kind": "rotation", "axis_point_m": (0, 0.5, 0.5),
            "axis_dir": (0, 0, 1), "angle_deg": 180,
        }
    else:
        r["periodic_pairs"]["repeat"]["tolerance_m"] = 0.1
        for node in r["boundaries"]["t"][0]:
            x, y, z = r["nodes"][node]
            r["nodes"][node] = (x, 1.03*y, z)
    assert inspect(r)["status"] == "fail"
    assert code in issue_codes(period(r))


def test_bijection_reassigns_candidates_and_rejects_ambiguous_matches():
    r = request()
    source_boxes = [box(r, 0, y, 0) for y in (0, .18)]
    target_boxes = [box(r, 2, y, 0) for y in (.09, -.09)]
    r["boundaries"]["s"] = [[nodes[i] for i in (0,3,7,4)] for nodes in source_boxes]
    r["boundaries"]["t"] = [[nodes[i] for i in (1,2,6,5)] for nodes in target_boxes]
    pair(r, {"kind": "translation", "vector_m": (3, 0, 0)}, tol=.12)
    assert period(r)["status"] == "pass"
    assert period(r)["matched_face_count"] == 2
    for i in source_boxes[1]:
        x, y, z = r["nodes"][i]
        r["nodes"][i] = (x, y-.18, z)
    assert "ambiguous_periodic_bijection" in issue_codes(period(r))
    assert inspect(r)["status"] == "fail"


def test_cli_emits_reports_for_both_statuses_and_errors_for_bad_input(tmp_path):
    input_file = tmp_path / "request.json"
    output = tmp_path / "inspection.json"
    r = translation()
    for defect, code in ((None, 0), ("missing", 1), ("bad_schema", 2)):
        if defect == "missing":
            del r["boundaries"]["t"]
        if defect == "bad_schema":
            r["schema"] = "bad"
        input_file.write_text(json.dumps(r), encoding="utf8")
        result = subprocess.run([sys.executable, "-B", "-X", "utf8", str(SCRIPT),
                                 str(input_file), "--out", str(output)],
                                capture_output=True, text=True, check=False)
        assert result.returncode == code, result.stderr
        if code != 2:
            assert json.loads(output.read_text(encoding="utf8"))["status"] == ("pass" if code == 0 else "fail")
            output.unlink()
        else:
            assert not output.exists()
            assert "schema must be" in result.stderr
