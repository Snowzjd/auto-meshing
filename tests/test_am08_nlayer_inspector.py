"""Offline topology and geometry behavior tests for the AM-08 inspector."""

import json
from pathlib import Path
import subprocess
import sys

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "auto-meshing" / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from am08_nlayer_inspector import REQUEST_SCHEMA, RESULT_SCHEMA, inspect_layers


def fixture(kind, count, *, faults=None, two_walls=False, skew=False):
    # SI units. Growth is intentional: reversing the layer order must fail.
    targets = [0.00002 * 1.12**i for i in range(count)]
    actual = targets.copy()
    for layer, scale in (faults or {}).items():
        actual[layer] *= scale
    ring = [(0.0, 0.0), (0.002, 0.0), (0.002, 0.001), (0.0, 0.001)]
    if kind == "prism6":
        ring = ring[:3]
    heights = [*actual, 0.0004] + (targets[::-1] if two_walls else [])
    nodes, planes = {}, []
    z = 0.0
    for i, height in enumerate([0.0, *heights]):
        z += height
        plane = []
        for j, (x, y) in enumerate(ring):
            node = i * len(ring) + j + 1
            nodes[node] = (y, z, x + 3 * z) if skew else (x, y, z)
            plane.append(node)
        planes.append(plane)
    cells = [
        {"id": f"cell-{i+1}", "type": kind, "node_ids": lo + hi,
         "region": "fluid", "role": "core" if i == count else "layer"}
        for i, (lo, hi) in enumerate(zip(planes, planes[1:]))
    ]
    wall_faces = [{"id": "lower", "node_ids": planes[0]}]
    if two_walls:
        top = planes[-1][::-1]
        wall_faces.append({"id": "upper", "node_ids": top[1:] + top[:1]})
    return {"schema": REQUEST_SCHEMA, "nodes": nodes, "cells": cells, "wall_faces": wall_faces,
            "layer_contract": {"target_heights_m": targets}}


def inspect(request):
    return inspect_layers(request["nodes"], request["cells"],
                          request["wall_faces"], request["layer_contract"])


def reasons(result, face=0):
    return [issue["code"] for issue in result["face_results"][face]["issues"]]


@pytest.mark.parametrize("kind", ["hex8", "prism6"])
@pytest.mark.parametrize("count", [3, 5, 12, 15, 25])
def test_conforming_columns_pass_and_report_layer_measurements(kind, count):
    request = fixture(kind, count)
    result = inspect(request)
    assert result["schema"] == RESULT_SCHEMA
    assert result["status"] == "pass"
    assert result["faces"] == result["verified_n_layer_faces"] == 1
    assert result["violated_faces"] == result["unknown_faces"] == 0
    targets = request["layer_contract"]["target_heights_m"]
    face = result["face_results"][0]
    assert [row["height_m"] for row in face["layers"]] == pytest.approx(targets)
    assert face["total_height_m"] == pytest.approx(sum(targets))
    assert face["core_cell_id"] == f"cell-{count+1}"
    assert set(face["top_face_node_ids"]) == {str(i) for i in request["cells"][-1]["node_ids"][:(4 if kind == "hex8" else 3)]}
    assert result["max_layer_relative_errors"] == pytest.approx([0.0] * count, abs=1e-12)
    assert result["max_total_height_relative_error"] == pytest.approx(0.0, abs=1e-12)


def test_hex_opposite_face_resolves_even_with_changed_local_numbering():
    request = fixture("hex8", 5)
    permutation = (1, 5, 6, 2, 0, 4, 7, 3)
    for cell in request["cells"][::2]:
        original = cell["node_ids"]
        cell["node_ids"] = [original[i] for i in permutation]
    result = inspect(request)
    assert result["status"] == "pass"
    assert result["face_results"][0]["core_cell_id"] == "cell-6"


@pytest.mark.parametrize("kind", ["hex8", "prism6"])
def test_opposite_walls_are_traced_independently_inward(kind):
    request = fixture(kind, 12, two_walls=True, skew=True)
    result = inspect(request)
    assert result["status"] == "pass"
    assert result["faces"] == result["verified_n_layer_faces"] == 2
    bottom, top = result["face_results"]
    assert bottom["core_cell_id"] == top["core_cell_id"] == "cell-13"
    assert len({row["cell_id"] for face in (bottom, top) for row in face["layers"]}) == 24
    assert top["layers"][0]["cell_id"] == "cell-25"


@pytest.mark.parametrize("kind", ["hex8", "prism6"])
def test_one_wall_over_tolerance_does_not_hide_the_other_wall_result(kind):
    request = fixture(kind, 5, faults={2: 1.08}, two_walls=True, skew=True)
    result = inspect(request)
    assert result["status"] == "fail"
    assert (result["faces"], result["verified_n_layer_faces"],
            result["violated_faces"], result["unknown_faces"]) == (2, 1, 1, 0)
    assert reasons(result) == ["layer_height_out_of_tolerance"]
    assert reasons(result, 1) == []
    assert result["max_layer_relative_errors"][2] == pytest.approx(0.08)
    assert result["max_total_height_relative_error"] < 0.05


def test_cumulative_error_is_reported_when_entire_stack_is_too_tall():
    result = inspect(fixture("hex8", 5, faults={i: 1.06 for i in range(5)}))
    assert result["status"] == "fail"
    assert result["max_total_height_relative_error"] == pytest.approx(0.06)
    assert reasons(result).count("layer_height_out_of_tolerance") == 5
    assert "total_height_out_of_tolerance" in reasons(result)


@pytest.mark.parametrize("kind", ["hex8", "prism6"])
@pytest.mark.parametrize(("defect", "reason", "measured_layers"), [
    ("break", "layer_disconnected", 2),
    ("short", "core_reached_early", 4),
    ("extra_layer", "missing_core_cell", 5),
    ("no_core", "dangling_core_face", 5),
    ("solid_layer", "solid_crossing", 2),
    ("solid_core", "solid_crossing", 5),
    ("nonmanifold", "nonmanifold_face", 2),
    ("inverted_core", "nonconforming_face", 5),
    ("zero_core_height", "degenerate_geometry", 5),
])
def test_definitive_topology_failures(kind, defect, reason, measured_layers):
    request = fixture(kind, 5)
    cells = request["cells"]
    n = 4 if kind == "hex8" else 3
    if defect == "break":
        cells.pop(2)
    elif defect == "short":
        cells[4]["role"] = "core"
    elif defect == "extra_layer":
        cells[-1]["role"] = "layer"
    elif defect == "no_core":
        cells.pop()
    elif defect == "solid_layer":
        cells[2]["region"] = "solid"
    elif defect == "solid_core":
        cells[-1]["region"] = "solid"
    elif defect == "nonmanifold":
        cells.append(dict(cells[2], id="duplicate-owner"))
    elif defect == "inverted_core":
        lo = cells[-1]["node_ids"][:n]
        hi = cells[-1]["node_ids"][n:]
        cells[-1]["node_ids"] = hi + lo
    elif defect == "zero_core_height":
        vertices = cells[-1]["node_ids"]
        for low, high in zip(vertices[:n], vertices[n:]):
            request["nodes"][high] = request["nodes"][low]
    result = inspect(request)
    assert result["status"] == "fail"
    assert result["violated_faces"] == 1
    assert result["unknown_faces"] == result["verified_n_layer_faces"] == 0
    assert len(result["face_results"][0]["layers"]) == measured_layers
    assert reason in reasons(result)
    assert result["face_results"][0]["core_cell_id"] is None


@pytest.mark.parametrize("kind", ["hex8", "prism6"])
def test_folded_back_core_with_matching_face_is_rejected(kind):
    request = fixture(kind, 5)
    n = 4 if kind == "hex8" else 3
    vertices = request["cells"][-1]["node_ids"]
    for low, high in zip(vertices[:n], vertices[n:]):
        x, y, z = request["nodes"][low]
        request["nodes"][high] = x, y, z - 0.0004
    result = inspect(request)
    assert result["status"] == "fail"
    assert reasons(result) == ["degenerate_geometry"]


@pytest.mark.parametrize("kind", ["hex8", "prism6"])
@pytest.mark.parametrize("cell_role", ["layer", "core"])
def test_partially_folded_cell_corner_cannot_pass(kind, cell_role):
    request = fixture(kind, 5)
    n = 4 if kind == "hex8" else 3
    cell = request["cells"][0 if cell_role == "layer" else -1]
    low, high = cell["node_ids"][0], cell["node_ids"][n]
    _, _, below = request["nodes"][low]
    _, _, above = request["nodes"][high]
    # Most of the cell extends upward, but one corner crosses its entry plane.
    request["nodes"][high] = 0.0003, 0.00015, below - 0.05 * (above - below)
    result = inspect(request)
    assert result["status"] == "fail"
    assert reasons(result) == ["degenerate_geometry"]
    assert "corner Jacobian" in result["face_results"][0]["issues"][0]["detail"]


@pytest.mark.parametrize(("defect", "reason"), [
    ("wall_missing", "missing_wall_face"),
    ("region_missing", "unknown_region"),
    ("role_missing", "unknown_fluid_role"),
    ("coordinate_missing", "missing_node_coordinates"),
    ("prism_side", "no_opposite_face"),
])
def test_missing_evidence_is_unknown_and_cannot_pass(defect, reason):
    request = fixture("prism6", 5)
    if defect == "wall_missing":
        request["wall_faces"][0]["node_ids"] = [71, 72, 73]
    elif defect == "region_missing":
        request["cells"][1].pop("region")
    elif defect == "role_missing":
        request["cells"][-1].pop("role")
    elif defect == "coordinate_missing":
        request["nodes"].pop(request["cells"][1]["node_ids"][-1])
    else:
        request["wall_faces"][0]["node_ids"] = [1, 2, 5, 4]
    result = inspect(request)
    assert result["status"] == "fail"
    assert result["unknown_faces"] == 1
    assert result["violated_faces"] == result["verified_n_layer_faces"] == 0
    assert reason in reasons(result)


def test_empty_wall_selection_cannot_pass_and_maxima_are_unknown():
    request = fixture("hex8", 5)
    request["wall_faces"] = []
    result = inspect(request)
    assert result["status"] == "fail"
    assert result["faces"] == result["verified_n_layer_faces"] == 0
    assert result["max_layer_relative_errors"] == [None] * 5
    assert result["max_total_height_relative_error"] is None


def test_solid_backed_wall_uses_the_fluid_owner():
    request = fixture("hex8", 5)
    low = request["wall_faces"][0]["node_ids"]
    for nid in low:
        x, y, z = request["nodes"][nid]
        request["nodes"][-nid] = x, y, z - 0.002
    solid = {"id": "wall-solid", "type": "hex8", "node_ids": [-nid for nid in low] + low,
             "region": "solid"}
    request["cells"].insert(0, solid)
    assert inspect(request)["status"] == "pass"


def test_layer_height_tolerance_boundary_and_override():
    request = fixture("hex8", 5, faults={1: 1.05})
    assert inspect(request)["status"] == "pass"
    request["layer_contract"]["relative_tolerance"] = 0.04
    assert reasons(inspect(request)) == ["layer_height_out_of_tolerance"]


@pytest.mark.parametrize(("key", "value"), [
    ("target_heights_m", [1.0] * 2), ("target_heights_m", [1.0] * 26),
    ("target_heights_m", [1.0, 0.0, 1.0]), ("target_heights_m", [1.0, float("nan"), 1.0]),
    ("target_heights_m", [1.0, True, 1.0]), ("relative_tolerance", -0.01),
    ("relative_tolerance", float("inf")), ("relative_tolerance", True),
])
def test_bad_contract_is_rejected(key, value):
    request = fixture("hex8", 5)
    request["layer_contract"][key] = value
    with pytest.raises(ValueError, match=key):
        inspect(request)


def test_cli_publishes_pass_and_failed_inspections_and_rejects_bad_schema(tmp_path):
    path = tmp_path / "request.json"
    out = tmp_path / "result.json"
    request = fixture("prism6", 5)
    cli = [sys.executable, "-B", "-X", "utf8", str(SCRIPTS / "am08_nlayer_inspector.py"),
           str(path), "--out", str(out)]
    path.write_text(json.dumps(request), encoding="utf-8")
    run = subprocess.run(cli, capture_output=True, text=True, check=False)
    assert run.returncode == 0, run.stderr
    assert json.loads(out.read_text(encoding="utf-8"))["status"] == "pass"
    request["cells"].pop()
    path.write_text(json.dumps(request), encoding="utf-8")
    run = subprocess.run(cli, capture_output=True, text=True, check=False)
    assert run.returncode == 1
    assert reasons(json.loads(out.read_text(encoding="utf-8"))) == ["dangling_core_face"]
    request["schema"] = "invalid/schema"
    path.write_text(json.dumps(request), encoding="utf-8")
    run = subprocess.run(cli, capture_output=True, text=True, check=False)
    assert run.returncode == 2
    assert "schema" in run.stderr
