"""Behavior checks for the fixed-mass-flux phase boundary-layer adapter."""

import copy
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = REPO_ROOT / "auto-meshing" / "scripts"
sys.path.insert(0, str(SCRIPTS))

from am08_bl_physics import calculate_boundary_layer
from am11_phase_bl import calculate_phase_boundary_layer


def airfoil_request():
    return {
        "schema": "am11-phase-bl-request/v1",
        "physics_regime": "phase_change_vof_or_boiling",
        "mass_flux_kg_m2_s": 250.0,
        "hydraulic_diameter_m": 0.001411765,
        "min_gap_m": 0.0009,
        "min_curvature_radius_m": 0.0001322,
        "min_edge_angle_deg": 27.2,
        "layer_count": 6,
        "growth_ratio": 1.15,
        "states": [
            {"label": "subcooled_liquid", "density_kg_m3": 720, "dynamic_viscosity_pa_s": 1e-4},
            {"label": "pseudocritical_or_two_phase", "density_kg_m3": 120, "dynamic_viscosity_pa_s": 2.4e-5},
            {"label": "superheated_vapor", "density_kg_m3": 18, "dynamic_viscosity_pa_s": 1.25e-5},
        ],
    }


class PhaseBoundaryLayerTests(unittest.TestCase):
    def test_mass_flux_resolves_all_three_velocities_into_frozen_calculator(self):
        request = airfoil_request()
        original = copy.deepcopy(request)
        report = calculate_phase_boundary_layer(request)
        states = report["states"]
        self.assertEqual(report["schema"], "am11-phase-bl-result/v1")
        self.assertEqual(original, request)
        self.assertEqual([state["velocity_source"] for state in states], ["mass_flux"] * 3)
        self.assertEqual([state["resolved_mass_flux_kg_m2_s"] for state in states], [250.0] * 3)
        frozen_input = {"schema": "am08-bl-request/v1", "states": []}
        for field in ("layer_count", "growth_ratio", "hydraulic_diameter_m", "min_gap_m"):
            frozen_input[field] = request[field]
        for state, supplied in zip(states, request["states"]):
            rho, mu = supplied["density_kg_m3"], supplied["dynamic_viscosity_pa_s"]
            velocity = 250 / rho
            self.assertAlmostEqual(state["velocity_m_s"], velocity)
            self.assertAlmostEqual(state["reynolds_number"], 250 * request["hydraulic_diameter_m"] / mu)
            self.assertAlmostEqual(state["darcy_friction_factor"] / 4, state["fanning_skin_friction_cf"])
            self.assertAlmostEqual(state["wall_shear_stress_pa"],
                                   0.5 * state["fanning_skin_friction_cf"] * rho * velocity**2)
            frozen_input["states"].append({**supplied, "velocity_m_s": velocity})
        self.assertEqual(report["am08_boundary_layer"], calculate_boundary_layer(frozen_input))
        self.assertEqual(report["governing_state_label"], "superheated_vapor")
        first = report["first_cell_height_m"]
        self.assertEqual(first, min(state["first_cell_height_m"] for state in states))
        self.assertEqual(first, 2 * report["first_cell_centroid_m"])
        self.assertEqual(first, report["target_heights_m"][0])
        self.assertEqual(len(report["target_heights_m"]), 6)

    def test_same_viscosity_fixed_flux_isolates_density_effect(self):
        request = airfoil_request()
        for state in request["states"]:
            state["dynamic_viscosity_pa_s"] = 2.4e-5
        liquid, _, gas = calculate_phase_boundary_layer(request)["states"]
        self.assertAlmostEqual(gas["wall_shear_stress_pa"] / liquid["wall_shear_stress_pa"], 40.0)
        self.assertAlmostEqual(gas["first_cell_height_m"] / liquid["first_cell_height_m"], 1.0)

    def test_velocity_override_reports_its_own_flux(self):
        request = airfoil_request()
        request["states"][2]["velocity_m_s"] = 2.0
        report = calculate_phase_boundary_layer(request)
        self.assertEqual(report["states"][2]["velocity_source"], "explicit_override")
        self.assertEqual(report["states"][2]["velocity_m_s"], 2.0)
        self.assertEqual(report["states"][2]["resolved_mass_flux_kg_m2_s"], 36.0)
        self.assertEqual(report["states"][1]["velocity_source"], "mass_flux")
        del request["mass_flux_kg_m2_s"]
        with self.assertRaisesRegex(ValueError, "needs velocity_m_s"):
            calculate_phase_boundary_layer(request)
        for state in request["states"]:
            state["velocity_m_s"] = 2.0
        report = calculate_phase_boundary_layer(request)
        self.assertIsNone(report["mass_flux_kg_m2_s"])
        self.assertTrue(all(state["velocity_source"] == "explicit_override" for state in report["states"]))

    def test_curvature_cutoffs_reference_unchanged_physical_stack(self):
        request = airfoil_request()
        original = calculate_phase_boundary_layer(request)
        thickness = original["total_bl_thickness_m"]
        cases = ((0.25, "pass"), (0.3, "curvature_tight_warning"), (0.5, "curvature_collision_risk"))
        for ratio, status in cases:
            with self.subTest(ratio=ratio):
                radius = thickness / ratio
                report = calculate_phase_boundary_layer({**request, "min_curvature_radius_m": radius})
                check = report["curvature_check"]
                self.assertEqual(check["status"], status)
                self.assertAlmostEqual(check["thickness_to_radius"], ratio)
                self.assertEqual(check["recommended_min_surface_size_m"], radius / 4)
                self.assertEqual(check["fluent_curvature_normal_angle_deg_range"], [8.0, 12.0])
                self.assertEqual(report["target_heights_m"], original["target_heights_m"])
                if status != "pass":
                    self.assertIn(status, report["issues"])

    def test_gap_rejection_remains_distinct_from_curvature_risk(self):
        request = airfoil_request()
        thickness = calculate_phase_boundary_layer(request)["total_bl_thickness_m"]
        result = calculate_phase_boundary_layer({**request, "min_gap_m": thickness, "min_curvature_radius_m": thickness})
        self.assertEqual(result["status"], "collision_rejected")
        self.assertEqual(result["am08_boundary_layer"]["status"], "collision_rejected")
        self.assertEqual(result["curvature_check"]["status"], "curvature_collision_risk")

    def test_sharp_edge_and_fluent_regime_specific_targets(self):
        request = airfoil_request()
        result = calculate_phase_boundary_layer(request)
        sharp = result["sharp_edge_check"]
        self.assertEqual(sharp["status"], "sharp_edge_stair_step_risk")
        self.assertGreaterEqual(sharp["recommended_min_proximity_cells_per_gap"], 4)
        self.assertIn("skewness", sharp["recommended_local_monitoring"])
        self.assertEqual(calculate_phase_boundary_layer({**request, "min_edge_angle_deg": 45})[
            "sharp_edge_check"]["status"], "pass")
        for regime in ("supercritical_variable_property", "phase_change_vof_or_boiling"):
            with self.subTest(regime=regime):
                selected = {**request, "physics_regime": regime, "growth_ratio": 1.25}
                baseline = calculate_phase_boundary_layer(selected)
                new = calculate_phase_boundary_layer({**selected, "core_cell_size_m": 2.75 * baseline["top_layer_height_m"]})
                gates = new["fluent_quality_gates"]
                self.assertEqual(gates["status"], "requires_native_validation")
                self.assertEqual(gates["min_orthogonal_quality"], 0.15)
                self.assertEqual(gates["hard_min_orthogonal_quality"], 0.10)
                self.assertEqual(gates["max_skewness"], 0.85)
                self.assertEqual(gates["max_core_to_top_ratio"], 2.5)
                self.assertEqual(gates["growth_ratio_range"], [1.08, 1.20])
                self.assertIn("growth_ratio_outside_recommended_range", new["issues"])
                self.assertIn("core_to_top_ratio_above_recommended_limit", new["issues"])
        single = calculate_phase_boundary_layer({**request, "physics_regime": "single_phase"})["fluent_quality_gates"]
        self.assertEqual(single["min_orthogonal_quality"], 0.10)
        self.assertIsNone(single["max_skewness"])

    def test_invalid_input_rejected(self):
        cases = (
            ("schema", "wrong-version"), ("physics_regime", "unknown"),
            ("mass_flux_kg_m2_s", False), ("mass_flux_kg_m2_s", 0),
            ("min_curvature_radius_m", math.inf), ("min_edge_angle_deg", 181),
            ("hydraulic_diameter_m", math.nan), ("min_gap_m", -1), ("target_y_plus", 1.01),
            ("states", []),
        )
        for field, value in cases:
            with self.subTest(field=field, value=value), self.assertRaisesRegex(ValueError, field):
                calculate_phase_boundary_layer({**airfoil_request(), field: value})
        request = airfoil_request()
        request["states"][1]["velocity_m_s"] = True
        with self.assertRaisesRegex(ValueError, "velocity_m_s"):
            calculate_phase_boundary_layer(request)

    def test_cli_writes_valid_report_and_rejects_duplicate_fields(self):
        root = REPO_ROOT / "runs" / "am11-01-20261207"
        root.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="phase-bl-test-", dir=root) as folder:
            directory = Path(folder)
            source, output = directory / "request.json", directory / "report.json"
            source.write_text(json.dumps(airfoil_request()), encoding="utf8")
            args = [sys.executable, "-B", "-X", "utf8", str(SCRIPTS / "am11_phase_bl.py"),
                    str(source), "--out", str(output)]
            completed = subprocess.run(args, capture_output=True, text=True, timeout=30)
            self.assertEqual(completed.returncode, 0, completed.stderr)
            before = output.read_bytes()
            self.assertEqual(json.loads(before)["schema"], "am11-phase-bl-result/v1")
            source.write_text('{"schema":"am11-phase-bl-request/v1","schema":"duplicate"}', encoding="utf8")
            completed = subprocess.run(args, capture_output=True, text=True, timeout=30)
            self.assertEqual(completed.returncode, 2)
            self.assertIn("duplicate key", completed.stderr)
            self.assertEqual(output.read_bytes(), before)


if __name__ == "__main__":
    unittest.main()
