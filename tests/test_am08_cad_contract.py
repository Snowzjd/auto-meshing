"""Offline behavior checks for an AM-08 external CAD job contract."""

from copy import deepcopy
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

import pytest


ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "auto-meshing" / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from am08_cad_contract import JOB_SCHEMA, PLAN_SCHEMA, normalize_periodic_transform, plan_cad_job


EXAMPLE = ROOT / "examples" / "future" / "am08-two-fluid-cht-periodic.json"
SCRIPT = SCRIPTS / "am08_cad_contract.py"


@pytest.fixture
def job():
    return json.loads(EXAMPLE.read_text(encoding="utf-8"))


def test_example_plans_two_fluid_one_solid_without_opening_cad(job):
    assert not (EXAMPLE.parent / job["geometry"]["path"]).exists()
    plan = plan_cad_job(job)
    assert plan["schema"] == PLAN_SCHEMA
    assert plan["status"] == "planned"
    assert plan["geometry"]["meters_per_source_unit"] == 0.001
    assert plan["domains"] == [
        {"name": "cold_fluid", "kind": "fluid"},
        {"name": "hot_fluid", "kind": "fluid"},
        {"name": "solid_separator", "kind": "solid"},
    ]
    assert plan["ports"]["hot_outlet"]["role"] == "pressure_outlet"
    assert set(plan["interfaces"]) == {"cold_separator", "hot_separator"}
    assert plan["interfaces"]["hot_separator"] == {
        "left_domain": "hot_fluid", "right_domain": "solid_separator", "conformal": True,
    }
    assert plan["periodic_pairs"]["cold_pitch"]["transform"]["vector_m"] == [0.002, 0, 0]
    assert plan["mesh_family"] == "poly_hexcore"
    assert "Mixed mesh" in plan["mesh_family_semantics"]
    assert plan["quality_gates"]["thresholds"] == {"orthogonal_quality": 0.1}
    assert plan["quality_gates"]["metric_rules"]["orthogonal_quality"]["direction"] == "at_least"
    layers = plan["boundary_layers"]["cold_walls"]
    assert layers["relative_tolerance"] == 0.05
    assert layers["physics_result"]["status"] == "pass"
    assert layers["physics_result"]["governing_state_label"] == "gas_like_near_wall"
    assert len(layers["target_heights_m"]) == 12
    assert layers["target_heights_m"][0] == pytest.approx(3.369576232444599e-7)
    assert layers["target_heights_m"][-1] == pytest.approx(1.567658747220731e-6)
    assert layers["physics_result"]["total_bl_thickness_m"] == pytest.approx(9.772332907062545e-6)


def test_normalized_hash_is_reproducible_order_independent_and_sensitive(job):
    job["geometry"]["sha256"] = "ab" * 32
    first = plan_cad_job(job)
    normalized = first["normalized_job"]
    assert normalized["schema"] == JOB_SCHEMA
    compact = json.dumps(normalized, sort_keys=True, ensure_ascii=False, allow_nan=False,
                         separators=(",", ":")).encode("utf-8")
    assert first["contract_sha256"] == hashlib.sha256(compact).hexdigest()
    assert plan_cad_job(normalized)["contract_sha256"] == first["contract_sha256"]

    reserialized = json.loads(json.dumps(job, sort_keys=True))
    reserialized["geometry"]["path"] = r".\cad\two-fluid-cht-periodic.step"
    reserialized["geometry"]["sha256"] = job["geometry"]["sha256"].upper()
    reserialized["domains"].reverse()
    reserialized["description"] = "Another label for the same job."
    reserialized["boundary_layers"]["cold_walls"]["relative_tolerance"] = 0.05
    assert plan_cad_job(reserialized)["contract_sha256"] == first["contract_sha256"]

    reserialized["quality_gates"]["thresholds"]["orthogonal_quality"] = 0.2
    assert plan_cad_job(reserialized)["contract_sha256"] != first["contract_sha256"]


@pytest.mark.parametrize("family", ["hexcore", "poly_hexcore", "polyhedral", "all_hex"])
def test_each_declared_cell_family_has_own_requirements(job, family):
    job["mesh_family"] = family
    plan = plan_cad_job(job)
    assert plan["mesh_family"] == family
    if family == "all_hex":
        assert "Every volume cell must be hexahedral" in plan["mesh_family_semantics"]
    elif family in ("hexcore", "poly_hexcore"):
        assert "core" in plan["mesh_family_semantics"]


@pytest.mark.parametrize("geometry", [
    {"path": "nested/simple.STP", "source_unit": "m", "format": "step"},
    {"path": "block.SCDOC", "source_unit": "cm", "format": "scdoc"},
    {"path": "block.scdoc", "source_unit": "um", "format": "scdoc", "sha256": "A1" * 32},
])
def test_portable_geometry_declarations_and_units(job, geometry):
    job["geometry"] = geometry
    normalized = plan_cad_job(job)["geometry"]
    assert normalized["path"] == geometry["path"]
    assert normalized["meters_per_source_unit"] == {
        "m": 1.0, "cm": 0.01, "um": 1e-6,
    }[geometry["source_unit"]]
    if "sha256" in geometry:
        assert normalized["sha256"] == geometry["sha256"].lower()


@pytest.mark.parametrize(("field", "value", "message"), [
    ("path", "", "geometry.path"),
    ("path", "   ", "geometry.path"),
    ("path", "../part.step", "without traversal"),
    ("path", r"cad\..\part.step", "without traversal"),
    ("path", "/part.step", "relative"),
    ("path", r"\part.step", "relative"),
    ("path", '' + chr(92) + '' + chr(92) + 'host' + chr(92) + 'share' + chr(92) + 'part.step', "relative"),
    ("path", "Q:part.step", "relative"),
    ("path", 'Q:' + chr(92) + 'part.step', "relative"),
    ("path", "cad/.. /part.step", "relative"),
    ("path", "cad/NUL.step", "relative"),
    ("path", "cad/part.step:stream", "relative"),
    ("path", "part.scdoc", "extension"),
    ("source_unit", "inch", "source_unit"),
    ("format", "igs", "geometry.format"),
    ("sha256", "d" * 63, "64 hexadecimal"),
    ("sha256", "G" * 64, "64 hexadecimal"),
    ("sha256", None, "64 hexadecimal"),
])
def test_invalid_geometry_fails(job, field, value, message):
    job["geometry"][field] = value
    with pytest.raises(ValueError, match=message):
        plan_cad_job(job)


def test_rejects_undeclared_family_and_duplicate_or_all_solid_domains(job):
    with pytest.raises(ValueError, match="mesh_family"):
        plan_cad_job({**job, "mesh_family": "hex-dominant"})
    with pytest.raises(ValueError, match="duplicate domain name"):
        plan_cad_job({**job, "domains": job["domains"] + [job["domains"][0]]})
    with pytest.raises(ValueError, match="at least one fluid"):
        plan_cad_job({**job, "domains": [job["domains"][-1]]})


def test_minimal_single_fluid_does_not_require_solid_or_optional_sections(job):
    minimal = {key: job[key] for key in ("schema", "geometry", "mesh_family", "quality_gates")}
    minimal["domains"] = [job["domains"][0]]
    plan = plan_cad_job(minimal)
    assert plan["status"] == "planned"
    assert all(plan[key] == {} for key in ("ports", "interfaces", "periodic_pairs", "boundary_layers"))


@pytest.mark.parametrize(("section", "group", "field", "value", "message"), [
    ("ports", "cold_inlet", "domain", "solid_separator", "fluid domain"),
    ("ports", "cold_inlet", "domain", "absent", "declared domain"),
    ("ports", "cold_inlet", "role", "velocity_inlet", "role"),
    ("interfaces", "cold_separator", "right_domain", "cold_fluid", "different domains"),
    ("interfaces", "cold_separator", "left_domain", "absent", "declared domain"),
    ("interfaces", "hot_separator", "conformal", 1, "boolean"),
    ("periodic_pairs", "cold_pitch", "target_boundary", "cold_periodic_source", "must differ"),
    ("periodic_pairs", "cold_pitch", "tolerance_m", 0, "positive"),
    ("periodic_pairs", "cold_pitch", "tolerance_m", True, "finite number"),
    ("periodic_pairs", "cold_pitch", "domain", "missing", "declared domain"),
    ("boundary_layers", "cold_walls", "domain", "solid_separator", "fluid domain"),
    ("boundary_layers", "cold_walls", "relative_tolerance", -0.01, "nonnegative"),
])
def test_rejects_invalid_named_declarations(job, section, group, field, value, message):
    job[section][group][field] = value
    with pytest.raises(ValueError, match=message):
        plan_cad_job(job)


def test_rotation_axis_is_safely_normalized_for_huge_and_tiny_values():
    for scale in (1.7e308, 5e-324):
        normalized = normalize_periodic_transform({
            "kind": "rotation", "axis_point_m": [1, 2, 3], "axis_dir": [scale, 0, scale],
            "angle_deg": 450,
        })
        assert normalized["angle_deg"] == 90
        assert normalized["axis_point_m"] == [1, 2, 3]
        assert normalized["axis_dir"] == pytest.approx([2**-0.5, 0, 2**-0.5])


def test_rotation_preserves_contract_hash_when_normalized_job_is_replanned(job):
    job["periodic_pairs"]["cold_pitch"]["transform"] = {
        "kind": "rotation", "axis_point_m": [0, 0, 0],
        "axis_dir": [-0.05085864262290385, 0.31494500531451064, 0.3328209422496762],
        "angle_deg": 451,
    }
    planned = plan_cad_job(job)
    replayed = plan_cad_job(planned["normalized_job"])
    assert replayed["contract_sha256"] == planned["contract_sha256"]
    assert replayed["periodic_pairs"] == planned["periodic_pairs"]


@pytest.mark.parametrize(("transform", "message"), [
    ({"kind": "translation", "vector_m": [0, 0, -0.0]}, "nonzero"),
    ({"kind": "translation", "vector_m": [1, True, 3]}, "finite number"),
    ({"kind": "translation", "vector_m": [1, 2]}, "three coordinates"),
    ({"kind": "translation", "vector_m": [1, 2, math.inf]}, "finite number"),
    ({"kind": "rotation", "axis_point_m": [0, 0, 0], "axis_dir": [0, 0, 0], "angle_deg": 90},
     "axis_dir.*nonzero"),
    *[
        ({"kind": "rotation", "axis_point_m": [0, 0, 0], "axis_dir": [0, 0, 1], "angle_deg": angle},
         "multiple of 360")
        for angle in (0, 360, -720)
    ],
])
def test_invalid_rigid_transform_is_rejected(job, transform, message):
    job["periodic_pairs"]["cold_pitch"]["transform"] = transform
    with pytest.raises(ValueError, match=message):
        plan_cad_job(job)


@pytest.mark.parametrize("count", [3, 25])
def test_explicit_layer_heights_are_preserved(job, count):
    target = [1e-7 * 1.1**index for index in range(count)]
    job["boundary_layers"] = {"hot_walls": {
        "domain": "hot_fluid", "mode": "explicit", "target_heights_m": target,
        "relative_tolerance": 0.025,
    }}
    layers = plan_cad_job(job)["boundary_layers"]["hot_walls"]
    assert layers["target_heights_m"] == target
    assert layers["relative_tolerance"] == 0.025


@pytest.mark.parametrize("heights", [[1.0, 2.0], [1.0] * 26, [1, 0, 1], [1, True, 1],
                                    [1, math.nan, 1], [1e308] * 3])
def test_bad_explicit_height_contract_fails(job, heights):
    job["boundary_layers"] = {"hot_walls": {
        "domain": "hot_fluid", "mode": "explicit", "target_heights_m": heights,
    }}
    with pytest.raises(ValueError, match="target_heights_m"):
        plan_cad_job(job)


def test_warning_preserves_requested_stack_and_copies_advice(job):
    old_result = plan_cad_job(job)["boundary_layers"]["cold_walls"]["physics_result"]
    job["boundary_layers"]["cold_walls"]["bl_request"]["min_gap_m"] = (
        2 * old_result["total_bl_thickness_m"] / 0.55
    )
    plan = plan_cad_job(job)
    result = plan["boundary_layers"]["cold_walls"]["physics_result"]
    assert plan["status"] == "planned"
    assert result["status"] == "warning"
    assert result["target_heights_m"] == old_result["target_heights_m"]
    assert result["recommendation"]["first_cell_height_m"] == old_result["first_cell_height_m"]


def test_physics_collision_rejects_whole_plan_and_retains_precheck(job):
    clean = plan_cad_job(job)
    job["boundary_layers"]["cold_walls"]["bl_request"]["min_gap_m"] = 1e-6
    plan = plan_cad_job(job)
    assert plan["status"] == "rejected"
    assert plan["rejections"] == [{"group": "cold_walls", "reason": "collision_rejected"}]
    result = plan["boundary_layers"]["cold_walls"]["physics_result"]
    assert result["status"] == "collision_rejected"
    assert result["first_cell_height_m"] == clean["boundary_layers"]["cold_walls"]["target_heights_m"][0]


def test_gmsh_metrics_stay_native_and_exact(job):
    selection = {"backend": "gmsh", "thresholds": {"minSJ": 0.15, "minSICN": 0.2}}
    job["quality_gates"] = selection
    planned = plan_cad_job(job)["quality_gates"]
    assert planned["backend"] == selection["backend"]
    assert planned["thresholds"] == selection["thresholds"]
    assert planned["metric_rules"] == {
        "minSJ": {"direction": "at_least", "units": "1"},
        "minSICN": {"direction": "at_least", "units": "1"},
    }


@pytest.mark.parametrize(("backend", "thresholds", "message"), [
    ("fluent", {"minSJ": 0.2}, "native fluent metric"),
    ("gmsh", {"orthogonal_quality": 0.1}, "native gmsh metric"),
    ("fluent", {"orthogonal_quality": 1.1}, "native range"),
    ("gmsh", {"minSJ": -1.1}, "native range"),
    ("gmsh", {"minSICN": True}, "finite number"),
    ("gmsh", {}, "at least one native metric"),
    ("openfoam", {"max_nonorthogonality": 70}, "backend"),
])
def test_rejects_cross_backend_unknown_or_invalid_metrics(job, backend, thresholds, message):
    job["quality_gates"] = {"backend": backend, "thresholds": thresholds}
    with pytest.raises(ValueError, match=message):
        plan_cad_job(job)


def test_cli_outputs_success_rejection_receipt_and_input_diagnostic(job, tmp_path):
    command = [sys.executable, "-B", "-X", "utf8", str(SCRIPT)]
    planned = subprocess.run(command + [str(EXAMPLE)], capture_output=True, text=True, encoding="utf-8")
    assert planned.returncode == 0, planned.stderr
    assert json.loads(planned.stdout)["status"] == "planned"

    failed_job = deepcopy(job)
    failed_job["boundary_layers"]["cold_walls"]["bl_request"]["min_gap_m"] = 1e-6
    source = tmp_path / "rejected.json"
    source.write_text(json.dumps(failed_job), encoding="utf-8")
    receipt = tmp_path / "out" / "plan.json"
    rejected = subprocess.run(command + [str(source), "--out", str(receipt)],
                              capture_output=True, text=True, encoding="utf-8")
    assert rejected.returncode == 1, rejected.stderr
    assert json.loads(receipt.read_text(encoding="utf-8"))["status"] == "rejected"

    source.write_text('{"schema":"am08-cad-job/v1","schema":"other"}', encoding="utf-8")
    invalid = subprocess.run(command + [str(source)], capture_output=True, text=True, encoding="utf-8")
    assert invalid.returncode == 2
    assert "duplicate JSON key: schema" in invalid.stderr
    assert not invalid.stdout
