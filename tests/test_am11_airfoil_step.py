"""Offline contracts and real disk STEP/save/reopen for the airfoil benchmark."""

from hashlib import file_digest
import importlib.util
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "auto-meshing/scripts"
RUNS = ROOT / "runs/am11-01-20261207"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import am11_airfoil_fin as workflow
from am11_airfoil_geometry import airfoil_spec
from am11_phase_bl import calculate_phase_boundary_layer


def read(path):
    return json.loads(path.read_bytes())


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def run_python(path, *args, isolated=False):
    flags = ["-S"] if isolated else []
    return subprocess.run([sys.executable, "-B", "-X", "utf8", *flags, str(path), *map(str, args)],
                          capture_output=True, text=True, encoding="utf8", timeout=300)


class AirfoilContractTests(unittest.TestCase):
    def test_closed_profile_and_portable_boundary_selectors(self):
        foil = airfoil_spec()
        self.assertEqual(foil["channel_dimensions_mm"], [8., 2.4, 1.])
        self.assertEqual(foil["chord_mm"], 3.)
        self.assertEqual(foil["thickness_ratio"], .2)
        self.assertAlmostEqual(foil["leading_edge_radius_mm"], .132224415)
        self.assertAlmostEqual(foil["trailing_edge_wedge_deg"], 27.235130556, places=8)
        self.assertEqual(foil["step_unit"], "mm")
        self.assertEqual(foil["mesh_unit"], "m")
        selectors = workflow.boundary_semantics("a" * 64)
        self.assertEqual(selectors["step_sha256"], "a" * 64)
        self.assertEqual(selectors["step_file"], workflow.STEP_NAME)
        self.assertEqual(selectors["outlet"]["coordinate_mm"], 8.)
        self.assertEqual(selectors["airfoil_wall"]["axis_extent_mm"]["x"], [2.5, 5.5])

    def test_published_phase_request_uses_fixed_mass_flux_and_six_layers(self):
        request = workflow.phase_request()
        outcome = calculate_phase_boundary_layer(request)
        self.assertEqual(outcome["governing_state_label"], "superheated_vapor")
        self.assertEqual(outcome["target_y_plus"], 1)
        self.assertEqual(len(outcome["target_heights_m"]), 6)
        self.assertEqual(outcome["curvature_check"]["status"], "pass")
        self.assertEqual(outcome["sharp_edge_check"]["status"], "sharp_edge_stair_step_risk")
        for row in outcome["states"]:
            self.assertAlmostEqual(row["velocity_m_s"] * row["density_kg_m3"], 250.)
        self.assertGreater(outcome["first_cell_height_m"], 0)

    def test_external_step_sha_mismatch_rejected_without_native_package(self):
        RUNS.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=RUNS, prefix="airfoil-offline-") as path:
            step = Path(path) / "external.step"
            step.write_bytes(b"ISO-10303-21;\nEND-ISO-10303-21;\n")
            result = run_python(SCRIPTS / "am11_cad_diagnostics.py", step,
                                "--expected-sha256", "0" * 64, isolated=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("STEP SHA-256 mismatch", result.stderr)


@unittest.skipUnless(importlib.util.find_spec("gmsh"), "requires native Gmsh 4.15.2")
class AirfoilNativeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        RUNS.mkdir(parents=True, exist_ok=True)
        cls.temp = tempfile.TemporaryDirectory(dir=RUNS, prefix="airfoil-live-test-")
        cls.addClassCleanup(cls.temp.cleanup)
        cls.folder = Path(cls.temp.name) / "workflow"
        proc = run_python(workflow.SCRIPT, "--out-root", cls.folder, "--python", sys.executable)
        if proc.returncode:
            logs = "\n".join(log.read_text(encoding="utf8", errors="replace")[-2000:]
                             for log in cls.folder.glob("*.log"))
            raise AssertionError(f"{proc.stdout}\n{proc.stderr}\n{logs}")
        cls.summary = read(cls.folder / workflow.ACCEPTANCE_NAME)
        cls.export = read(cls.folder / "export.json")
        cls.cad = read(cls.folder / "cad-diagnostics.json")
        cls.saved = read(cls.folder / "mesh-producer.json")
        cls.reopened = read(cls.folder / "inspection.json")

    def test_step_labels_and_independent_hash_bound_disk_chain(self):
        step = self.folder / workflow.STEP_NAME
        mesh = self.folder / workflow.MESH_NAME
        for report in (self.export, self.cad, self.saved, self.reopened, self.summary):
            self.assertEqual(report["step_sha256"], digest(step))
        self.assertEqual(self.saved["saved_sha256"], self.reopened["read_sha256"])
        self.assertEqual(self.saved["saved_sha256"], digest(mesh))
        ids = {proc["worker_pid"] for proc in self.summary["stages"].values()}
        self.assertEqual(len(ids), 4)
        self.assertTrue(all(proc["cleanup_verified"] for proc in self.summary["stages"].values()))
        self.assertTrue(step.read_bytes().startswith(b"ISO-10303-21;"))
        step_text = step.read_text(encoding="utf8")
        names = re.findall(r"ADVANCED_FACE\('([^']+)'", step_text)
        self.assertCountEqual(names, ["inlet", "outlet", "airfoil_wall", "airfoil_wall",
                                     "top_bottom_wall", "top_bottom_wall", "side_walls", "side_walls"])

    def test_sampled_radius_wedge_and_coupled_phase_request(self):
        cad = self.cad
        self.assertEqual(cad["schema"], "am11-cad-diagnostics/v1")
        self.assertEqual(cad["entity_counts"], {"volumes": 1, "faces": 8, "edges": 18, "vertices": 12})
        self.assertAlmostEqual(cad["minimum_curvature_radius_m"] * 1000, .1322, delta=.006)
        self.assertAlmostEqual(cad["minimum_edge_angle_deg"], 27.2351, delta=.2)
        self.assertTrue(any(math.isclose(row.get("minimum_edge_angle_deg") or 0., 90., abs_tol=.2)
                            for row in cad["edges"]))
        self.assertAlmostEqual(cad["total_volume_m3"] * 1e9, 17.974410, places=5)
        physics = cad["phase_bl"]
        self.assertEqual(physics["curvature_check"]["min_curvature_radius_m"], cad["minimum_curvature_radius_m"])
        self.assertEqual(physics["sharp_edge_check"]["min_edge_angle_deg"], cad["minimum_edge_angle_deg"])
        self.assertEqual(self.saved["target_heights_m"], physics["target_heights_m"])

    def test_reopened_mesh_checks_complete_geometry_and_measured_six_layer_coverage(self):
        row = self.reopened
        self.assertEqual(set(row["cell_families"]), {"hex8", "prism6"})
        self.assertEqual(sum(row["cell_families"].values()), row["cell_count"])
        self.assertEqual(row["fluid_components"], 1)
        self.assertEqual(set(row["boundary_faces"]), set(airfoil_spec()["boundary_names"]))
        self.assertTrue(all(v > 0 for v in row["boundary_faces"].values()))
        self.assertEqual(row["geometry_fidelity"]["status"], "pass")
        self.assertEqual(row["native_quality"]["volume"]["below_gate_cells"], 0)
        self.assertGreater(row["native_quality"]["volume"]["minimum"], 0)
        self.assertEqual(row["native_quality"]["minSICN"]["evaluated_cells"], row["cell_count"])
        for name in ("airfoil_wall", "top_bottom_wall", "side_walls", "leading_edge", "trailing_edge"):
            with self.subTest(wall=name):
                group = row["wall_sequence_check"]["groups"][name]
                self.assertGreater(group["faces"], 0)
                self.assertEqual(group["verified_full_stack_faces"], group["faces"])
        failed = any(row["native_quality"][name]["below_gate_cells"] for name in ("minSJ","minSICN"))
        if failed:
            self.assertEqual(row["status"], "limited")
            self.assertIn("native_quality", row["failed_gates"])
        else:
            self.assertEqual(row["status"], "accepted")
        self.assertEqual(row["status"], self.summary["status"])


if __name__ == "__main__":
    unittest.main()
