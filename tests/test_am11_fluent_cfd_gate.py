"""Offline tests for strict wall-height and geometry-based Fluent CFD gates."""

from copy import deepcopy
import math
from pathlib import Path
import sys

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "auto-meshing" / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from am11_fluent_cfd_gate import evaluate_gate  # noqa: E402


TARGET_HEIGHT = 2e-6
BULK = "bulk_smooth_walls"
SINGULARITY = "singularity_zone"
STRICT = "strict_uniform_5pct"
PHYSICAL = "fluent_cfd_singularity_aware"


@pytest.fixture
def evidence():
    native = {
        "mesh_check_completed": True,
        "independent_reopen": True,
        "minimum_volume_m3": 8e-18,
        "minimum_orthogonal_quality": 0.205,
        "maximum_skewness": 0.82,
        "cells": 2500,
    }
    topology = {
        "components": 1,
        "free_edges": 0,
        "nonmanifold_edges": 0,
        "boundary_face_census": {"inlet": 5, "outlet": 5, "heated_wall": 200},
        "expected_boundaries": ["inlet", "outlet", "heated_wall"],
        "expected_wall_zones": ["heated_wall"],
    }
    geometry = {
        "cad_sha256": "a" * 64,
        "definition_sha256": "b" * 64,
        "boundary_layer_thickness_m": 17e-6,
        "features": [{
            "id": "test_sharp_edge",
            "kind": "sharp_edge",
            "measured_angle_deg": 30.0,
            "neighborhood_m": 25e-6,
        }],
        "basis_predeclared": True,
    }
    faces = [
        {
            "zone": "heated_wall",
            "area_m2": 6e-9 if index < 100 else 2e-9,
            "strict_status": "verified",
            "first_height_min_m": TARGET_HEIGHT,
            "first_height_max_m": TARGET_HEIGHT,
            "feature_distances_m": {"test_sharp_edge": 50e-6 if index < 100 else 10e-6},
        }
        for index in range(200)
    ]
    return native, topology, geometry, faces


def assess(evidence):
    return evaluate_gate(*evidence, target_first_height_m=TARGET_HEIGHT)


def set_first_height(face, *, lower, upper):
    face["first_height_min_m"] = lower * TARGET_HEIGHT
    face["first_height_max_m"] = upper * TARGET_HEIGHT


def test_dual_tracks_pass_with_complete_valid_evidence(evidence):
    report = assess(evidence)
    assert report["schema"] == "am11-fluent-cfd-gate/v1"
    assert report[STRICT]["status"] == report[PHYSICAL]["status"] == "pass"
    assert report[PHYSICAL]["failed_gates"] == []
    assert report[PHYSICAL][BULK]["strict_verified_fraction"] == pytest.approx(1)
    singular = report[PHYSICAL][SINGULARITY]
    assert singular["faces"] == 100
    assert singular["wall_face_fraction"] == pytest.approx(0.5)
    assert singular["wall_area_fraction"] == pytest.approx(0.25)


def test_physical_pass_does_not_override_strict_failure(evidence):
    faces = evidence[3]
    for face in faces[100:]:
        face["strict_status"] = "violated"
        set_first_height(face, lower=0.6, upper=0.8)
    report = assess(evidence)
    assert report[STRICT]["status"] == "fail"
    assert report[PHYSICAL]["status"] == "pass"
    assert report[PHYSICAL][SINGULARITY]["verified_faces"] == 0
    assert report[PHYSICAL][SINGULARITY]["median_first_height_min_m"] == pytest.approx(0.6 * TARGET_HEIGHT)


@pytest.mark.parametrize(
    ("minimum_oq", "skewness", "expected_failure"),
    [
        (math.nextafter(0.15, 0), 0.85, "minimum_orthogonal_quality"),
        (0.15, math.nextafter(0.85, 1), "maximum_skewness"),
        (0.15, 0.85, None),
    ],
)
def test_native_quality_thresholds_are_inclusive(evidence, minimum_oq, skewness, expected_failure):
    native = evidence[0]
    native["minimum_orthogonal_quality"] = minimum_oq
    native["maximum_skewness"] = skewness
    report = assess(evidence)
    assert report[STRICT]["status"] == "pass"
    verdict = report[PHYSICAL]
    assert verdict["status"] == ("fail" if expected_failure else "pass")
    assert verdict["failed_gates"] == ([expected_failure] if expected_failure else [])


@pytest.mark.parametrize(("minimum_oq", "grade"), [(0.1999, "meets_minimum"), (0.20, "preferred")])
def test_orthogonal_quality_marked_preferred_at_point_twenty(evidence, minimum_oq, grade):
    evidence[0]["minimum_orthogonal_quality"] = minimum_oq
    verdict = assess(evidence)[PHYSICAL]
    assert verdict["status"] == "pass"
    assert verdict["orthogonal_quality_grade"] == grade


@pytest.mark.parametrize(
    ("group", "field", "value"),
    [
        (0, "mesh_check_completed", False),
        (0, "independent_reopen", False),
        (0, "minimum_volume_m3", 0),
        (0, "negative_cell_count", 1),
        (0, "mesh_check_error_count", 1),
        (0, "cells", 1_000_000),
        (1, "components", 2),
        (1, "free_edges", 1),
        (1, "nonmanifold_edges", 1),
        (1, "boundary_face_census", {"inlet": 5, "heated_wall": 200}),
    ],
)
def test_required_solver_and_mesh_evidence_can_never_be_waived(evidence, group, field, value):
    evidence[group][field] = value
    assert assess(evidence)[PHYSICAL]["status"] == "fail"


@pytest.mark.parametrize(("violations", "expected"), [(10, "pass"), (11, "fail")])
def test_bulk_six_layer_rate_is_required_at_ninety_percent(evidence, violations, expected):
    for face in evidence[3][:violations]:
        face["strict_status"] = "violated"
    gate = assess(evidence)[PHYSICAL]
    assert gate[BULK]["strict_verified_fraction"] == pytest.approx((100 - violations) / 100)
    assert gate["status"] == expected
    assert ("bulk_strict_six_layer_coverage" in gate["failed_gates"]) == (expected == "fail")


@pytest.mark.parametrize(
    ("group", "start", "overheight", "expected"),
    [(BULK, 0, 1, "pass"), (BULK, 0, 2, "fail"),
     (SINGULARITY, 100, 2, "pass"), (SINGULARITY, 100, 3, "fail")],
)
def test_first_height_upper_threshold_uses_maximum_over_the_face(evidence, group, start, overheight, expected):
    faces = evidence[3]
    set_first_height(faces[start + overheight], lower=0.95, upper=1.05)
    for face in faces[start:start + overheight]:
        face["strict_status"] = "violated"
        # The minimum is safe while another location on the same face is too high.
        set_first_height(face, lower=0.98, upper=1.051)
    gate = assess(evidence)[PHYSICAL]
    assert gate[group]["first_height_under_upper_bound_fraction"] == pytest.approx((100 - overheight) / 100)
    assert gate["status"] == expected
    failed_key = "bulk_first_height_upper_bound" if group == BULK else "singularity_first_height_upper_bound"
    assert (failed_key in gate["failed_gates"]) == (expected == "fail")


@pytest.mark.parametrize(("layer_min", "expected"), [(0.5, "pass"), (0.499, "fail")])
def test_singularity_lower_floor_uses_median_of_face_minima(evidence, layer_min, expected):
    for face in evidence[3][100:]:
        face["strict_status"] = "violated"
        set_first_height(face, lower=layer_min, upper=0.9)
    gate = assess(evidence)[PHYSICAL]
    assert gate["status"] == expected
    assert gate[SINGULARITY]["median_first_height_min_m"] == pytest.approx(layer_min * TARGET_HEIGHT)
    assert ("singularity_first_height_median_floor" in gate["failed_gates"]) == (expected == "fail")


def test_unknown_fraction_includes_unresolved_height_and_topology_once(evidence):
    faces = evidence[3]
    faces[100]["strict_status"] = "unknown"
    faces[100]["first_height_min_m"] = faces[100]["first_height_max_m"] = None
    assert assess(evidence)[PHYSICAL]["status"] == "pass"
    faces[101]["strict_status"] = "unknown"
    failed = assess(evidence)[PHYSICAL]
    assert failed["status"] == "fail"
    assert "wall_measurability" in failed["failed_gates"]


@pytest.mark.parametrize("cause", ["missing", "posthoc", "missing_identity", "nonqualifying_edge", "nonqualifying_radius"])
def test_unsubstantiated_singularity_is_ineligible(evidence, cause):
    native, topology, geometry, faces = evidence
    if cause == "missing":
        geometry = None
    elif cause == "posthoc":
        geometry["basis_predeclared"] = False
    elif cause == "missing_identity":
        geometry.pop("cad_sha256")
    elif cause == "nonqualifying_edge":
        geometry["features"][0]["measured_angle_deg"] = 45.0
    elif cause == "nonqualifying_radius":
        radius = geometry["boundary_layer_thickness_m"]
        geometry["features"][0].update(kind="curvature", measured_radius_m=radius)
    result = assess((native, topology, geometry, faces))
    assert result[STRICT]["status"] == "pass"
    assert result[PHYSICAL]["status"] == "fail"
    assert "geometry_eligibility" in result[PHYSICAL]["failed_gates"]


def test_measured_curvature_strictly_below_total_bl_can_qualify(evidence):
    geometry = evidence[2]
    feature = geometry["features"][0]
    feature.pop("measured_angle_deg")
    feature.update(kind="curvature", measured_radius_m=geometry["boundary_layer_thickness_m"] / 2)
    assert assess(evidence)[PHYSICAL]["status"] == "pass"


def test_geometry_partition_uses_inclusive_distance_and_is_unchanged_by_failed_layers(evidence):
    _, _, geometry, faces = evidence
    neighborhood = geometry["features"][0]["neighborhood_m"]
    faces[0]["feature_distances_m"]["test_sharp_edge"] = neighborhood
    before = assess(evidence)[PHYSICAL]
    modified = deepcopy(evidence)
    for face in modified[3][:100]:
        face["strict_status"] = "violated"
        set_first_height(face, lower=0.2, upper=0.8)
    after = assess(modified)[PHYSICAL]
    assert before[SINGULARITY]["faces"] == 101
    assert before[BULK]["faces"] == 99
    for group in (BULK, SINGULARITY):
        assert after[group]["faces"] == before[group]["faces"]
        assert after[group]["wall_area_fraction"] == pytest.approx(before[group]["wall_area_fraction"])
    assert before["status"] == "pass" and after["status"] == "fail"


def test_unclassified_wall_face_cannot_disappear_from_geometry_gate(evidence):
    evidence[3][99]["feature_distances_m"].clear()
    report = assess(evidence)
    assert report[STRICT]["status"] == "pass"
    assert report[PHYSICAL]["unclassified_faces"] == 1
    assert "geometry_eligibility" in report[PHYSICAL]["failed_gates"]


def test_wall_faces_omitted_from_evidence_fail_both_censuses(evidence):
    evidence[3].pop()
    report = assess(evidence)
    assert report[STRICT]["status"] == "fail"
    assert "complete_wall_census" in report[PHYSICAL]["failed_gates"]


@pytest.mark.parametrize(("lower", "upper"), [(0.94, 0.99), (1.01, 1.06)])
def test_a_verified_face_cannot_contradict_its_measured_first_layer(evidence, lower, upper):
    set_first_height(evidence[3][0], lower=lower, upper=upper)
    with pytest.raises(ValueError, match=r"(?i)verif"):
        assess(evidence)


@pytest.mark.parametrize("native_difference", [None, "unmeasured_wall", "missing_outlet", "wrong_wall_type"])
def test_native_zone_table_crosschecks_the_expected_hdf_wall_census(evidence, native_difference):
    zones = {
        "inlet": {"type": "velocity-inlet"},
        "outlet": {"type": "pressure-outlet"},
        "heated_wall": {"type": "wall"},
        "interior": {"type": "interior"},
    }
    if native_difference == "unmeasured_wall":
        zones["unexpected_wall"] = {"type": "wall"}
    elif native_difference == "missing_outlet":
        zones.pop("outlet")
    elif native_difference == "wrong_wall_type":
        zones["heated_wall"]["type"] = "interior"
    evidence[0]["face_zones"] = zones
    result = assess(evidence)[PHYSICAL]
    assert result["status"] == ("pass" if native_difference is None else "fail")
    assert ("native_named_wall_census" in result["failed_gates"]) == (native_difference is not None)
