"""Test the AM-08 state envelope, layer sizing, and gap precheck."""

import json
import math
from pathlib import Path
import subprocess
import sys

import pytest


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "auto-meshing/scripts/am08_bl_physics.py"
EXAMPLE = ROOT / "examples/future/am08-supercritical-cryogenic-bl.json"
sys.path.insert(0, str(SCRIPT.parent))

from am08_bl_physics import calculate_boundary_layer  # noqa: E402


def request_for(**changes):
    return {
        "schema": "am08-bl-request/v1",
        "states": [
            {"label": "bulk", "density_kg_m3": 100.0, "dynamic_viscosity_pa_s": 1e-5}
        ],
        "velocity_m_s": 10.0,
        "hydraulic_diameter_m": 0.001,
        "min_gap_m": 0.001,
        **changes,
    }


def test_supercritical_cryogenic_example_uses_smallest_full_height():
    result = calculate_boundary_layer(json.loads(EXAMPLE.read_text(encoding="utf8")))
    liquid, gas = result["states"]
    assert liquid["reynolds_number"] == pytest.approx(169363.63636363635)
    assert gas["reynolds_number"] == pytest.approx(246857.14285714286)
    assert gas["first_cell_height_m"] < liquid["first_cell_height_m"]
    assert result["governing_state_label"] == "gas_like_near_wall"
    assert result["first_cell_centroid_m"] == gas["first_cell_centroid_m"]
    assert result["first_cell_height_m"] == 2 * result["first_cell_centroid_m"]
    assert result["target_heights_m"][0] == result["first_cell_height_m"]
    assert len(result["target_heights_m"]) == 12
    assert result["top_layer_height_m"] == result["target_heights_m"][-1]
    expected_total = result["first_cell_height_m"] * (1.15**12 - 1) / (1.15 - 1)
    assert result["total_bl_thickness_m"] == pytest.approx(expected_total)


def test_state_velocity_overrides_default_and_can_govern():
    request = request_for()
    request["states"].append({**request["states"][0], "label": "fast wall", "velocity_m_s": 20})
    result = calculate_boundary_layer(request)
    assert [state["velocity_m_s"] for state in result["states"]] == [10, 20]
    assert result["governing_state_index"] == 1
    assert result["reynolds_number"] == pytest.approx(200_000)

    del request["velocity_m_s"]
    request["states"] = request["states"][1:]
    assert calculate_boundary_layer(request)["reynolds_number"] == pytest.approx(200_000)


@pytest.mark.parametrize(("correlation", "darcy", "fanning", "shear", "u_tau", "centroid"), [
    # Reference values for Re = 100000, rho = 100, U = 10, mu = 1e-5 and y+ = 0.8.
    ("petukhov", 0.01799202754421233, 0.004498006886053082, 22.49003443026541,
     0.47423659106257726, 1.6869217075964455e-7),
    ("blasius", 0.017792479529022645, 0.004448119882255661, 22.240599411278307,
     0.4715994000343756, 1.6963549994798268e-7),
    ("gnielinski_smooth", 0.017777777777777778, 0.0044444444444444444, 22.22222222222222,
     0.4714045207910317, 1.697056274847714e-7),
    ("flat_plate_schlichting", 0.02339878389024186, 0.005849695972560465, 29.248479862802323,
     0.5408186374636356, 1.4792389621627855e-7),
])
def test_turbulent_correlation_and_shear_convention(correlation, darcy, fanning, shear, u_tau,
                                                    centroid):
    result = calculate_boundary_layer(request_for(correlation=correlation, target_y_plus=0.8))
    (state,) = result["states"]
    assert state["friction_model"] == correlation
    assert state["darcy_friction_factor"] == pytest.approx(darcy)
    assert state["fanning_skin_friction_cf"] == pytest.approx(fanning)
    assert state["wall_shear_stress_pa"] == pytest.approx(shear)
    assert state["friction_velocity_m_s"] == pytest.approx(u_tau)
    assert state["first_cell_centroid_m"] == pytest.approx(centroid, rel=1e-10)
    assert state["first_cell_height_m"] == pytest.approx(2 * centroid, rel=1e-10)
    assert result["darcy_friction_factor"] == state["darcy_friction_factor"]
    assert result["fanning_skin_friction_cf"] == state["fanning_skin_friction_cf"]


def test_blasius_warns_above_nominal_upper_re_limit():
    within = calculate_boundary_layer(request_for(correlation="blasius"))
    outside = calculate_boundary_layer(request_for(correlation="blasius", velocity_m_s=10.1))
    assert within["reynolds_number"] == pytest.approx(100_000)
    assert outside["reynolds_number"] > 100_000
    assert not any("extrapolated" in warning for warning in within["warnings"])
    assert any("blasius" in warning and "extrapolated" in warning for warning in outside["warnings"])


def test_laminar_branch_uses_fanning_even_when_turbulent_formula_requested():
    result = calculate_boundary_layer(request_for(velocity_m_s=0.1, correlation="blasius"))
    (state,) = result["states"]
    assert state["reynolds_number"] == pytest.approx(1000)
    assert state["darcy_friction_factor"] == pytest.approx(0.064)
    assert state["fanning_skin_friction_cf"] == pytest.approx(0.016)
    assert state["wall_shear_stress_pa"] == pytest.approx(0.008)
    assert state["friction_velocity_m_s"] == pytest.approx(0.00894427190999916)
    assert state["first_cell_centroid_m"] == pytest.approx(1.1180339887498948e-5)
    assert state["first_cell_height_m"] == pytest.approx(2.2360679774997896e-5)
    assert state["friction_model"] == "laminar_16_over_re"


def test_pipe_correlation_applies_at_re_2300_with_extrapolation_warning():
    result = calculate_boundary_layer(
        request_for(
            states=[{"label": "transition", "density_kg_m3": 1, "dynamic_viscosity_pa_s": 1}],
            velocity_m_s=2300,
            hydraulic_diameter_m=1,
        )
    )
    assert result["states"][0]["friction_model"] == "petukhov"
    assert any("extrapolated" in warning for warning in result["warnings"])


@pytest.mark.parametrize(("eta", "status"), [
    (0.45, "pass"),
    (0.450001, "warning"),
    (0.70, "warning"),
    (0.700001, "collision_rejected"),
    (1.0, "collision_rejected"),
    (1.1, "collision_rejected"),
])
def test_gap_thresholds_and_remaining_core(eta, status):
    total = calculate_boundary_layer(request_for())["total_bl_thickness_m"]
    gap = 2 * total / eta
    result = calculate_boundary_layer(request_for(min_gap_m=gap))
    assert result["gap_occupancy_ratio"] == pytest.approx(eta)
    assert result["remaining_core_gap_m"] == pytest.approx(gap - 2 * total)
    assert result["status"] == status
    assert (result["recommendation"] is None) == (status == "pass")


@pytest.mark.parametrize(("eta", "status"), [(0.60, "warning"), (0.90, "collision_rejected")])
def test_gap_advice_prefers_fewer_layers_and_preserves_y1(eta, status):
    initial = calculate_boundary_layer(request_for())
    gap = 2 * initial["total_bl_thickness_m"] / eta
    result = calculate_boundary_layer(request_for(min_gap_m=gap))
    suggestion = result["recommendation"]
    assert result["status"] == status
    assert result["layer_count"] == 12
    assert result["target_heights_m"] == initial["target_heights_m"]
    assert suggestion["status"] == "available"
    assert suggestion["first_cell_height_m"] == initial["first_cell_height_m"]
    assert suggestion["target_heights_m"][0] == initial["first_cell_height_m"]
    assert 3 <= suggestion["layer_count"] < 12
    assert suggestion["growth_ratio"] == initial["growth_ratio"]
    assert suggestion["gap_occupancy_ratio"] <= 0.45
    rerun = calculate_boundary_layer(request_for(
        min_gap_m=gap,
        layer_count=suggestion["layer_count"],
        growth_ratio=suggestion["growth_ratio"],
    ))
    assert rerun["status"] == "pass"
    assert rerun["target_heights_m"] == suggestion["target_heights_m"]


def test_gap_advice_reduces_growth_when_layer_count_already_minimum():
    settings = {"layer_count": 3, "growth_ratio": 1.35}
    initial = calculate_boundary_layer(request_for(**settings))
    result = calculate_boundary_layer(request_for(
        min_gap_m=2 * initial["total_bl_thickness_m"] / 0.51, **settings
    ))
    suggestion = result["recommendation"]
    assert result["status"] == "warning"
    assert suggestion["status"] == "available"
    assert suggestion["layer_count"] == 3
    assert 1.05 <= suggestion["growth_ratio"] < 1.35
    assert suggestion["gap_occupancy_ratio"] <= 0.45
    assert suggestion["first_cell_height_m"] == initial["first_cell_height_m"]


def test_gap_advice_does_not_offer_invalid_stack_when_infeasible():
    result = calculate_boundary_layer(request_for(min_gap_m=1e-9))
    suggestion = result["recommendation"]
    assert result["status"] == "collision_rejected"
    assert result["remaining_core_gap_m"] < 0
    assert suggestion["status"] == "infeasible"
    assert suggestion["first_cell_height_m"] == result["first_cell_height_m"]
    assert suggestion["minimum_gap_occupancy_ratio"] > 0.45
    assert "target_heights_m" not in suggestion


def test_core_transition_ratio_warns_independently_of_gap_status():
    top = calculate_boundary_layer(request_for())["top_layer_height_m"]
    acceptable = calculate_boundary_layer(request_for(core_cell_size_m=2.9 * top))
    excessive = calculate_boundary_layer(request_for(core_cell_size_m=3.1 * top))
    assert acceptable["core_to_top_ratio"] == pytest.approx(2.9)
    assert excessive["core_to_top_ratio"] == pytest.approx(3.1)
    assert excessive["status"] == acceptable["status"] == "pass"
    assert not any("core_to_top_ratio" in warning for warning in acceptable["warnings"])
    assert any("core_to_top_ratio" in warning for warning in excessive["warnings"])


def test_supported_maxima_and_y_plus_warning():
    result = calculate_boundary_layer(request_for(
        target_y_plus=5, layer_count=25, growth_ratio=1.35
    ))
    assert result["target_y_plus"] == 5
    assert len(result["target_heights_m"]) == 25
    assert any("exceeds" in warning and "target_y_plus" in warning for warning in result["warnings"])


@pytest.mark.parametrize(("field", "value"), [
    ("schema", "unknown/v2"),
    ("states", []),
    ("states", {}),
    ("hydraulic_diameter_m", 0),
    ("hydraulic_diameter_m", True),
    ("min_gap_m", -0.001),
    ("min_gap_m", math.inf),
    ("velocity_m_s", 0),
    ("target_y_plus", 0),
    ("target_y_plus", 5.01),
    ("target_y_plus", math.nan),
    ("layer_count", 2),
    ("layer_count", 26),
    ("layer_count", 12.0),
    ("layer_count", True),
    ("growth_ratio", 1.049),
    ("growth_ratio", 1.351),
    ("growth_ratio", "1.15"),
    ("correlation", "unknown"),
    ("correlation", []),
    ("core_cell_size_m", -0.001),
    ("core_cell_size_m", None),
])
def test_invalid_request_fields_rejected(field, value):
    with pytest.raises(ValueError, match=field):
        calculate_boundary_layer(request_for(**{field: value}))


@pytest.mark.parametrize(("field", "value"), [
    ("label", " "),
    ("density_kg_m3", False),
    ("density_kg_m3", 0),
    ("dynamic_viscosity_pa_s", math.nan),
    ("dynamic_viscosity_pa_s", -1),
    ("velocity_m_s", None),
])
def test_invalid_material_state_fields_rejected(field, value):
    request = request_for()
    request["states"][0][field] = value
    with pytest.raises(ValueError, match=rf"states\[0\]\.{field}"):
        calculate_boundary_layer(request)


def test_missing_velocity_and_derived_overflow_are_rejected():
    request = request_for()
    del request["velocity_m_s"]
    with pytest.raises(ValueError, match="velocity_m_s"):
        calculate_boundary_layer(request)
    request["velocity_m_s"] = 1e308
    with pytest.raises(ValueError, match="Reynolds number"):
        calculate_boundary_layer(request)


def test_cli_emits_example_result_and_reports_bad_input(tmp_path):
    output = tmp_path / "out" / "result.json"
    command = [sys.executable, "-B", "-X", "utf8", str(SCRIPT)]
    success = subprocess.run([*command, str(EXAMPLE), "--out", str(output)],
                             capture_output=True, text=True, check=False)
    assert success.returncode == 0, success.stderr
    result = json.loads(output.read_text(encoding="utf8"))
    assert result["schema"] == "am08-bl-result/v1"
    assert result["governing_state_label"] == "gas_like_near_wall"

    invalid = tmp_path / "bad-request.json"
    invalid.write_text(json.dumps(request_for(min_gap_m=0)), encoding="utf8")
    failure = subprocess.run([*command, str(invalid)], capture_output=True, text=True, check=False)
    assert failure.returncode != 0
    assert "min_gap_m" in failure.stderr
    assert not failure.stdout

    invalid.write_text(json.dumps(request_for(min_gap_m=math.nan)), encoding="utf8")
    failure = subprocess.run([*command, str(invalid)], capture_output=True, text=True, check=False)
    assert failure.returncode != 0
    assert "NaN is not a valid JSON number" in failure.stderr
