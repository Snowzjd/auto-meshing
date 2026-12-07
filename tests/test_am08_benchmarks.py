"""Offline contracts and live Gmsh save/reopen for the AM-08 benchmark matrix."""

import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch


REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "auto-meshing" / "scripts"
RUNTIME = REPO / "runs" / "am08-03-20261206"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from am08_benchmark_producer import CASES, benchmark_plan, case_contract, produce
from am08_bl_physics import calculate_boundary_layer
from am08_cad_contract import plan_cad_job
from am08_runner import ACCEPTANCE_FILE, run_matrix


def _read(path):
    return json.loads(path.read_text(encoding="utf-8"))


class BenchmarkContractTests(unittest.TestCase):
    def test_case_inventory_and_declared_topology(self):
        self.assertEqual(CASES, ("MC-CHT", "FIN-CHT", "TPMS-CELL", "CPLX-FLOW"))
        jobs = {case: case_contract(case) for case in CASES}
        self.assertEqual(
            {row["name"]: row["kind"] for row in jobs["MC-CHT"]["domains"]},
            {"cold_fluid": "fluid", "hot_fluid": "fluid", "solid_wall": "solid"},
        )
        self.assertEqual(len(jobs["MC-CHT"]["interfaces"]), 2)
        self.assertTrue(jobs["MC-CHT"]["periodic_pairs"])
        self.assertEqual(
            {row["name"]: row["kind"] for row in jobs["FIN-CHT"]["domains"]},
            {"fluid": "fluid", "solid_fin": "solid"},
        )
        self.assertTrue(jobs["FIN-CHT"]["interfaces"])
        self.assertTrue(jobs["TPMS-CELL"]["periodic_pairs"])
        roles = [row["role"] for row in jobs["CPLX-FLOW"]["ports"].values()]
        self.assertEqual(roles.count("inlet"), 1)
        self.assertTrue(set(roles) & {"outlet", "pressure_outlet"})

    def test_all_layers_derive_from_declared_physics(self):
        for case in CASES:
            with self.subTest(case=case):
                job, plan, physics = benchmark_plan(case)
                self.assertEqual(job, case_contract(case))
                self.assertEqual(job["geometry"]["source_unit"], "m")
                self.assertEqual(job["mesh_family"], "all_hex")
                self.assertEqual(job["quality_gates"],
                                 {"backend": "gmsh", "thresholds": {"minSJ": 0.2, "minSICN": 0.2}})
                self.assertEqual(plan, plan_cad_job(job))
                self.assertEqual(plan["status"], "planned")
                self.assertTrue(job["boundary_layers"])
                for name, group in job["boundary_layers"].items():
                    self.assertEqual(group["mode"], "physics")
                    expected = calculate_boundary_layer(group["bl_request"])
                    actual = plan["boundary_layers"][name]
                    self.assertEqual(actual["physics_result"], expected)
                    self.assertEqual(actual["target_heights_m"], expected["target_heights_m"])
                    self.assertGreaterEqual(len(actual["target_heights_m"]), 6)
                    self.assertLessEqual(expected["target_y_plus"], 1.0)
                    self.assertEqual(expected["status"], "pass")
                self.assertIsNotNone(physics)

    def test_reject_existing_output_before_launch(self):
        existing = Path(__file__).resolve()
        with patch("am08_runner._child") as launch:
            with self.assertRaises(FileExistsError):
                run_matrix(existing)
            launch.assert_not_called()
        with self.assertRaises(FileExistsError):
            produce(CASES[0], existing)

    def test_runner_keeps_failed_stage_and_cannot_pass_missing_producer_receipt(self):
        RUNTIME.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="offline-runner-", dir=RUNTIME) as temp:
            out_root = Path(temp) / "matrix"
            with patch("am08_runner._child", return_value={"status": "pass", "pid": 100}) as run:
                summary = run_matrix(out_root)
            self.assertEqual(run.call_count, len(CASES))
            self.assertEqual(summary, _read(out_root / ACCEPTANCE_FILE))
            self.assertEqual(summary["status"], "fail")
            self.assertEqual(summary["cases_accepted"], 0)
            self.assertTrue(all(row["reason"] == "invalid_producer_receipt" for row in summary["cases"]))
            self.assertTrue(all("reader_process" not in row for row in summary["cases"]))


@unittest.skipUnless(importlib.util.find_spec("gmsh"), "gmsh Python package is not installed")
class LiveBenchmarkTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        RUNTIME.mkdir(parents=True, exist_ok=True)
        cls.work = Path(tempfile.mkdtemp(prefix="benchmark-test-", dir=RUNTIME))
        cls.matrix = cls.work / "matrix"
        cls.run_result = subprocess.run(
            [sys.executable, "-B", "-X", "utf8", str(SCRIPTS / "am08_runner.py"),
             "--out-root", str(cls.matrix), "--python", sys.executable],
            capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=2400,
        )

    def test_native_matrix_reopens_in_distinct_processes_and_passes_all_gates(self):
        self.assertEqual(self.run_result.returncode, 0,
                         f"{self.run_result.stdout}\n{self.run_result.stderr}\nSee {self.matrix}")
        matrix = _read(self.matrix / ACCEPTANCE_FILE)
        self.assertEqual(matrix["status"], "pass")
        self.assertEqual(matrix["cases_accepted"], 4)
        self.assertEqual(tuple(row["case"] for row in matrix["cases"]), CASES)
        self.assertEqual(matrix["backend"]["version"], "4.15.2")
        for row in matrix["cases"]:
            with self.subTest(case=row["case"]):
                self.assertEqual(row["status"], "pass")
                self.assertEqual(row["mesh_family"], "all_hex")
                self.assertGreater(row["cell_count"], 0)
                self.assertGreaterEqual(row["n_layers"], 6)
                self.assertGreater(row["target_wall_faces"], 0)
                self.assertEqual(row["verified_faces"], row["target_wall_faces"])
                self.assertEqual(row["violated_faces"], 0)
                self.assertEqual(row["unknown_faces"], 0)
                self.assertLessEqual(row["max_layer_relative_error"], 0.05)
                self.assertLessEqual(row["max_total_height_relative_error"], 0.05)
                self.assertGreaterEqual(row["minSJ"], 0.20)
                self.assertGreaterEqual(row["minSICN"], 0.20)
                self.assertEqual(row["read_sha256"], row["saved_sha256"])
                self.assertNotEqual(row["reader_code_sha256"], row["producer_code_sha256"])
                self.assertEqual(len({os.getpid(), row["producer_process"]["worker_pid"],
                                      row["reader_process"]["worker_pid"]}), 3)
                self.assertTrue(row["producer_process"]["cleanup_verified"])
                self.assertTrue(row["reader_process"]["cleanup_verified"])
                if row["case"] in {"MC-CHT", "FIN-CHT"}:
                    self.assertGreater(row["paired_interface_faces"], 0)
                if row["case"] in {"MC-CHT", "TPMS-CELL"}:
                    self.assertGreater(row["matched_periodic_faces"], 0)

    def test_native_reader_rejects_mesh_byte_tamper(self):
        source = self.matrix / "MC-CHT"
        dest = self.work / "tampered"
        dest.mkdir(exist_ok=False)
        manifest = _read(source / "producer-manifest.json")
        for name in ("producer-manifest.json", manifest["mesh_file"], manifest["job_file"]):
            shutil.copyfile(source / name, dest / name)
        mesh = dest / manifest["mesh_file"]
        original_size = mesh.stat().st_size
        with mesh.open("r+b") as stream:
            original = stream.read(1)
            self.assertTrue(original)
            stream.seek(0)
            stream.write(bytes([original[0] ^ 0x01]))
        self.assertEqual(mesh.stat().st_size, original_size)
        report = dest / "inspection.json"
        process = subprocess.run(
            [sys.executable, "-B", "-X", "utf8", str(SCRIPTS / "am08_benchmark_inspector.py"),
             str(dest / "producer-manifest.json"), "--out", str(report)],
            capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=60,
        )
        self.assertNotEqual(process.returncode, 0)
        self.assertTrue(report.is_file(), process.stderr)
        measured = _read(report)
        self.assertEqual(measured["status"], "fail")
        self.assertIn("mesh_hash_mismatch", {issue["code"] for issue in measured["issues"]})


if __name__ == "__main__":
    unittest.main()
