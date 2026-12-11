"""Small analytic controls for the round-duct vertex-column checks."""

from copy import deepcopy
import math
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "auto-meshing/scripts"))
import am0403_curved as curved


def fixture(bend=False):
    heights = (0, 0.100, 0.220, 0.364)
    if bend:
        duct = {"kind": "circular_bend", "radius_mm": 1.0,
                "bend_radius_mm": 3.0, "sweep_rad": 1.2}

        def point(station, theta, height):
            radial = 1.0 - height
            center_radius = 3.0 + radial * math.cos(theta)
            return [center_radius * math.cos(station), center_radius * math.sin(station),
                    radial * math.sin(theta)]
    else:
        duct = {"kind": "straight", "radius_mm": 1.0, "length_mm": 8.0}

        def point(station, theta, height):
            radius = 1.0 - height
            return [radius * math.cos(theta), radius * math.sin(theta), station]

    return {
        "schema": "am0403.curved-input.v1",
        "origin": "synthetic",
        "units": "mm",
        "duct": duct,
        "criteria": {"root_tolerance_mm": 0.005, "tangential_tolerance_mm": 0.005,
                     "factor_epsilon": 0.001},
        "columns": {"outer": [point(0.6, 0, h) for h in heights],
                    "inner": [point(0.4, math.pi, h) for h in heights]},
        "gaps": {"opposite_walls": {"clearance_mm": 2, "left_offset_mm": 0.364,
                                     "right_offset_mm": 0.364, "margin_mm": 0.010}},
    }


def codes(report, kind="violations", column="outer"):
    return {item["code"] for item in report["columns"][column][kind]}


@pytest.mark.parametrize("bend", [False, True])
def test_valid_columns_and_rigid_transform(bend):
    doc = fixture(bend)
    first = curved.validate(doc)
    assert first["outcome"] == "pass"
    assert first["native_verification"] == "missing"
    assert first["global_self_intersection"] == "unknown"
    assert first["offset"]["minimum_tangential_factors"] == pytest.approx(
        (0.636, 0.909 if bend else 1.0)
    )
    doc["duct"]["frame"] = {"origin_mm": [10, 20, 30],
                            "axes": [[0, 1, 0], [0, 0, 1], [1, 0, 0]]}
    doc["columns"] = {label: [[10 + z, 20 + x, 30 + y] for x, y, z in points]
                      for label, points in doc["columns"].items()}
    rotated = curved.validate(doc)
    assert rotated["outcome"] == "pass"
    for label, column in first["columns"].items():
        for before, after in zip(column["layers"], rotated["columns"][label]["layers"]):
            assert after == pytest.approx(before)
            assert after["height_mm"] == pytest.approx(after["target_mm"])


def test_equal_wall_distances_do_not_hide_twisted_caps():
    doc = fixture()
    for index, angle in enumerate((0.03, 0.06, 0.09), start=1):
        x, _, z = doc["columns"]["outer"][index]
        doc["columns"]["outer"][index] = [x * math.cos(angle), x * math.sin(angle), z]
    result = curved.validate(doc)
    assert result["outcome"] == "fail"
    for layer in result["columns"]["outer"]["layers"]:
        assert layer["height_mm"] == pytest.approx(layer["target_mm"])
    assert codes(result) == {"tangential_step_outside_tolerance", "wall_root_drift_outside_tolerance"}


def test_bend_station_drift_keeps_same_radius_but_fails():
    doc = fixture(True)
    radius = 3.9
    doc["columns"]["outer"][1] = [radius * math.cos(0.61), radius * math.sin(0.61), 0]
    result = curved.validate(doc)
    assert result["outcome"] == "fail"
    assert result["columns"]["outer"]["layers"][0]["height_mm"] == pytest.approx(0.100)
    assert "wall_root_drift_outside_tolerance" in codes(result)


@pytest.mark.parametrize(("variant", "code"), [
    ("reverse", "outside_fluid_side"),
    ("missing", "requires_base_and_three_caps"),
    ("misordered", "layer_height_outside_tolerance"),
    ("same_total", "layer_height_outside_tolerance"),
    ("wrong_column", "wall_root_drift_outside_tolerance"),
    ("centerline", "centerline_or_nonunique_wall_root"),
])
def test_reject_bad_columns(variant, code):
    doc = fixture()
    col = doc["columns"]["outer"]
    if variant == "reverse":
        col[1][0] = 1.1
    elif variant == "missing":
        col.pop()
    elif variant == "misordered":
        col[1], col[2] = col[2], col[1]
    elif variant == "same_total":
        col[1][0] = 0.88
    elif variant == "wrong_column":
        col[1] = deepcopy(doc["columns"]["inner"][1])
    else:
        col[3][0] = 0
    result = curved.validate(doc)
    assert result["outcome"] == "fail"
    assert code in codes(result)
    assert not codes(result, column="inner")


def test_outside_projection_domain_is_distinct_from_confirmed_failure():
    doc = fixture(True)
    doc["columns"]["outer"][1] = [3.9, 0, 0]
    doc["columns"]["outer"][2] = [0, 0, 1]
    result = curved.validate(doc)
    assert result["outcome"] == "unknown"
    assert not codes(result)
    assert {"end_or_outside_station_domain", "nonunique_bend_station"} <= codes(result, "unknowns")


def test_distinct_local_curvature_and_clearance_failures():
    doc = fixture()
    doc["gaps"]["opposite_walls"].update(clearance_mm=0.728, margin_mm=0)
    result = curved.validate(doc)
    assert result["offset"]["outcome"] == "pass"
    assert result["gap_checks"]["outcome"] == "fail"
    assert result["outcome"] == "fail"
    doc["duct"]["radius_mm"] = 0.364
    result = curved.validate(doc)
    assert result["offset"]["outcome"] == "fail"


@pytest.mark.parametrize("invalid", ["reflection", "self_crossing_torus", "native_origin"])
def test_reject_out_of_scope_geometry_or_origin(invalid):
    doc = fixture(True)
    if invalid == "reflection":
        doc["duct"]["frame"] = {"origin_mm": [0, 0, 0],
                                "axes": [[-1, 0, 0], [0, 1, 0], [0, 0, 1]]}
    elif invalid == "self_crossing_torus":
        doc["duct"]["bend_radius_mm"] = 0.95
    else:
        doc["origin"] = "fresh_native"
    with pytest.raises(ValueError):
        curved.validate(doc)

def test_missing_gap_is_unknown_and_reduced_offsets_are_invalid():
    doc = fixture()
    saved = doc.pop("gaps")
    report = curved.validate(doc)
    assert report["outcome"] == "unknown"
    assert report["gap_checks"]["outcome"] == "unknown"
    doc["gaps"] = saved
    doc["gaps"]["opposite_walls"]["left_offset_mm"] = 0.10
    with pytest.raises(ValueError, match="three layers"):
        curved.validate(doc)
