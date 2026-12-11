"""Route selection and real OCC STEP imports for the heat-exchanger triage."""

import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "auto-meshing/scripts"
RUNS = ROOT / "runs/am13-20261211"
sys.path.insert(0, str(SCRIPTS))

from am11_airfoil_fin import phase_request
from am12_step_triage import HYBRID, REVIEW, SCHEMA, STRUCTURED, WATERTIGHT, decide_triage, diagnose_step


def diagnosis(*, orthogonal=False, extruded=True, radius=None, angle=90.0, closed=True):
    return {
        "entity_counts": {"volumes": 1, "faces": 6},
        "total_volume_m3": 1e-8,
        "minimum_curvature_radius_m": radius,
        "minimum_edge_angle_deg": angle,
        "geometry_features": {"closed_solid_shells": closed, "orthogonal": orthogonal,
                              "extruded_2p5d": extruded, "curved_face_count": int(radius is not None)},
    }


def stack(thickness=1e-4, status="pass"):
    return {"status": status, "total_bl_thickness_m": thickness}


class TriageDecisionTests(unittest.TestCase):
    def test_orthogonal_planar_without_physics_is_provisional(self):
        result = decide_triage(diagnosis(orthogonal=True))
        self.assertEqual(result["route"], STRUCTURED)
        self.assertEqual(result["decision_status"], "provisional")
        self.assertEqual(result["curvature_to_layer_stack_status"], "not_applicable_planar")

    def test_exact_threshold_belongs_to_structured_route(self):
        result = decide_triage(diagnosis(radius=1e-4, angle=45), stack())
        self.assertEqual(result["route"], STRUCTURED)
        self.assertEqual(result["curvature_to_layer_stack_status"], "radius_at_least_layer_stack")
        self.assertFalse(result["sharp_edge"])

    def test_sharp_or_tight_extrusion_gets_hybrid_route(self):
        for report in (diagnosis(angle=44.999), diagnosis(radius=9.999e-5)):
            with self.subTest(report=report):
                self.assertEqual(decide_triage(report, stack())["route"], HYBRID)

    def test_nonextruded_curved_geometry_gets_watertight_recommendation(self):
        result = decide_triage(diagnosis(extruded=False, angle=30, radius=4e-5), stack())
        self.assertEqual(result["route"], WATERTIGHT)
        self.assertIn("am11_fluent_cfd_gate_strict_and_singularity_aware_tracks", result["recommended_gates"])

    def test_gap_collision_and_invalid_geometry_override_backend(self):
        for report, bl, reason in (
            (diagnosis(), stack(status="collision_rejected"), "boundary_layer_gap_collision"),
            (diagnosis(closed=False), stack(), "closed_solid_shells_not_established"),
            (diagnosis(orthogonal=True, radius=1e-3), stack(), "inconsistent_curvature_or_shape_evidence"),
            (diagnosis(angle=0), stack(), "invalid_or_zero_edge_opening"),
            ({**diagnosis(), "entity_counts": {"faces": 3, "volumes": 0}}, None, "no_positive_volume_solid"),
            (diagnosis(angle=None), stack(), "insufficient_evidence_for_swept_mesh"),
        ):
            with self.subTest(reason=reason):
                result = decide_triage(report, bl)
                self.assertEqual(result["route"], REVIEW)
                self.assertIn(reason, result["reason_codes"])

    def test_tampered_step_hash_rejected_before_gmsh_import(self):
        RUNS.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=RUNS) as directory:
            path = Path(directory) / "case.step"
            path.write_bytes(b"ISO-10303-21;\nEND-ISO-10303-21;\n")
            with self.assertRaisesRegex(ValueError, "STEP SHA-256 mismatch"):
                diagnose_step(path, expected_sha256="0" * 64)


@unittest.skipUnless(importlib.util.find_spec("gmsh"), "requires native Gmsh 4.15.2")
class TriageNativeTests(unittest.TestCase):
    def setUp(self):
        RUNS.mkdir(parents=True, exist_ok=True)
        self.tmp = tempfile.TemporaryDirectory(dir=RUNS, prefix="triage-")
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)

    def export_step(self, kind):
        import gmsh

        path = self.root / f"{kind}.step"
        gmsh.initialize([], readConfigFiles=False)
        try:
            gmsh.option.setNumber("General.Terminal", 0)
            gmsh.model.add(kind)
            occ = gmsh.model.occ
            if kind == "box":
                occ.addBox(0, 0, 0, 8, 2, 1)
            elif kind == "cylinder":
                occ.addCylinder(0, 0, 0, 0, 0, 2, 0.12)
            elif kind == "wedge":
                points = [occ.addPoint(x, y, 0) for x, y in [(0, 0), (3, 0), (0, 0.6)]]
                edges = [occ.addLine(a, b) for a, b in zip(points, points[1:] + points[:1])]
                face = occ.addPlaneSurface([occ.addCurveLoop(edges)])
                occ.extrude([(2, face)], 0, 0, 1)
            elif kind == "sphere":
                occ.addSphere(0, 0, 0, 0.12)
            elif kind == "shell":
                occ.addRectangle(0, 0, 0, 8, 2)
            occ.synchronize()
            gmsh.write(str(path))
        finally:
            gmsh.finalize()
        return path

    def test_real_box_disk_cli_and_planar_phase_coupling(self):
        path = self.export_step("box")
        request = phase_request()
        request.pop("min_curvature_radius_m")
        phase = self.root / "phase.json"
        phase.write_text(json.dumps(request), encoding="utf-8")
        out = self.root / "triage.json"
        process = subprocess.run(
            [sys.executable, "-B", "-X", "utf8", str(SCRIPTS / "am12_step_triage.py"),
             "--step", str(path), "--bl-request", str(phase), "--out", str(out)],
            capture_output=True, text=True, encoding="utf-8", timeout=45,
        )
        self.assertEqual(process.returncode, 0, process.stderr)
        result = json.loads(out.read_text(encoding="utf-8"))
        self.assertEqual(result["schema"], SCHEMA)
        self.assertEqual(len(result["step_sha256"]), 64)
        self.assertEqual(result["route"], STRUCTURED)
        self.assertEqual(result["diagnostics"]["geometry_features"]["planar_face_fraction"], 1)
        self.assertAlmostEqual(result["minimum_edge_angle_deg"], 90)
        self.assertGreater(result["total_bl_thickness_m"], 0)
        self.assertEqual(result["diagnostics"]["phase_bl"]["curvature_check"]["status"], "not_applicable_planar")
        self.assertNotIn(str(self.root), out.read_text(encoding="utf-8"))

    def test_real_cylinder_has_translated_caps_and_measured_curvature(self):
        result = diagnose_step(self.export_step("cylinder"))
        features = result["diagnostics"]["geometry_features"]
        self.assertTrue(features["closed_solid_shells"], features)
        self.assertTrue(features["extruded_2p5d"], features)
        self.assertFalse(features["orthogonal"])
        self.assertAlmostEqual(result["minimum_curvature_radius_m"], 0.12e-3, places=10)
        self.assertEqual(result["route"], STRUCTURED)
        self.assertEqual(result["decision_status"], "provisional")

    def test_real_sharp_prism_routes_to_hybrid(self):
        wedge = diagnose_step(self.export_step("wedge"))
        self.assertEqual(wedge["route"], HYBRID)
        self.assertAlmostEqual(wedge["minimum_edge_angle_deg"], 11.309932474, places=7)
        self.assertTrue(wedge["diagnostics"]["geometry_features"]["extruded_2p5d"])

    def test_sphere_is_nonextruded_and_open_sheet_requires_review(self):
        request = phase_request()
        request.pop("min_edge_angle_deg")
        sphere = diagnose_step(self.export_step("sphere"), phase_request=request)
        self.assertGreater(sphere["total_bl_thickness_m"], 0)
        self.assertEqual(sphere["route"], WATERTIGHT, sphere["reason_codes"])
        sheet = diagnose_step(self.export_step("shell"))
        self.assertEqual(sheet["route"], REVIEW)
        self.assertIn("closed_solid_shells_not_established", sheet["reason_codes"])


if __name__ == "__main__":
    unittest.main()
