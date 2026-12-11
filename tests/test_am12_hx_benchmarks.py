"""Contract and native save/reopen tests for the AM-12 heat exchanger matrix."""

from hashlib import file_digest
import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "auto-meshing" / "scripts"
RUNTIME = REPO / "runs" / "am12-02-20261211"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from am08_bl_physics import calculate_boundary_layer
from am08_cad_contract import plan_cad_job
from am12_hx_benchmarks import CASES, case_contract, inspect, run_matrix


EXPECTED_DOMAINS = {
    "ZIGZAG-PCHE": {"fluid": "fluid", "solid_plate": "solid"},
    "DOUBLE-PIPE-CHT": {"inner_fluid": "fluid", "tube_wall": "solid", "annulus_fluid": "fluid"},
    "CHEVRON-PLATE": {"fluid": "fluid"},
}
EXPECTED_INTERFACES = {"ZIGZAG-PCHE": 1, "DOUBLE-PIPE-CHT": 2, "CHEVRON-PLATE": 0}


def _read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def _digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


class HeatExchangerContractTests(unittest.TestCase):
    def test_case_contracts_freeze_all_hex_domains_and_native_thresholds(self):
        self.assertEqual(tuple(CASES), tuple(EXPECTED_DOMAINS))
        for case in CASES:
            with self.subTest(case=case):
                job = case_contract(case)
                plan = plan_cad_job(job)
                self.assertEqual(plan["status"], "planned")
                self.assertEqual(job["geometry"]["source_unit"], "m")
                self.assertEqual(job["mesh_family"], "all_hex")
                self.assertEqual(plan["quality_gates"]["backend"], "gmsh")
                self.assertEqual(plan["quality_gates"]["thresholds"], {"minSJ": 0.2, "minSICN": 0.2})
                domains = {row["name"]: row["kind"] for row in plan["domains"]}
                self.assertEqual(domains, EXPECTED_DOMAINS[case])
                self.assertEqual(len(plan["interfaces"]), EXPECTED_INTERFACES[case])
                for row in plan["interfaces"].values():
                    self.assertIs(row["conformal"], True)
                    self.assertEqual({domains[row["left_domain"]], domains[row["right_domain"]]},
                                     {"fluid", "solid"})
                pairs = plan["periodic_pairs"]
                self.assertEqual(len(pairs), int(case == "CHEVRON-PLATE"))
                for pair in pairs.values():
                    self.assertEqual(pair["transform"]["kind"], "translation")
                    self.assertTrue(any(pair["transform"]["vector_m"]))
                    self.assertEqual(domains[pair["domain"]], "fluid")

    def test_all_fluid_layer_groups_resolve_six_heights_from_physics(self):
        for case in CASES:
            with self.subTest(case=case):
                job = case_contract(case)
                plan = plan_cad_job(job)
                fluid = {name for name, kind in EXPECTED_DOMAINS[case].items() if kind == "fluid"}
                declared = job["boundary_layers"]
                self.assertEqual({spec["domain"] for spec in declared.values()}, fluid)
                for group, spec in declared.items():
                    self.assertEqual(spec["mode"], "physics")
                    physics = calculate_boundary_layer(spec["bl_request"])
                    self.assertEqual(physics["status"], "pass")
                    self.assertLessEqual(physics["target_y_plus"], 1.0)
                    heights = physics["target_heights_m"]
                    self.assertEqual(len(heights), 6)
                    self.assertTrue(all(height > 0 for height in heights))
                    resolved = plan["boundary_layers"][group]
                    self.assertEqual(resolved["target_heights_m"], heights)
                    self.assertLessEqual(resolved["relative_tolerance"], 0.05)

    def test_existing_output_is_rejected_before_running_workers(self):
        with self.assertRaises(FileExistsError):
            run_matrix(Path(__file__).resolve(), sys.executable)

    def test_unknown_case_is_rejected(self):
        with self.assertRaises(ValueError):
            case_contract("unknown-hx-case")


@unittest.skipUnless(importlib.util.find_spec("gmsh"), "gmsh Python package is not installed")
class NativeHeatExchangerTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        RUNTIME.mkdir(parents=True, exist_ok=True)
        cls.work = Path(tempfile.mkdtemp(prefix="hx-test-", dir=RUNTIME))
        cls.matrix = cls.work / "matrix"
        cls.process = subprocess.run(
            [sys.executable, "-B", "-X", "utf8", str(SCRIPTS / "am12_hx_benchmarks.py"),
             "--out-root", str(cls.matrix), "--python", sys.executable],
            capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=900,
        )

    def _acceptance(self):
        self.assertEqual(self.process.returncode, 0,
                         f"{self.process.stdout}\n{self.process.stderr}\nRun directory: {self.matrix}")
        return _read(self.matrix / "acceptance.json")

    def test_three_cases_pass_independent_gmsh_reopen_and_fluent_conservation(self):
        acceptance = self._acceptance()
        self.assertEqual(acceptance["status"], "pass")
        self.assertEqual(tuple(row["case"] for row in acceptance["cases"]), tuple(CASES))
        for result in acceptance["cases"]:
            case = result["case"]
            with self.subTest(case=case):
                case_dir = self.matrix / case
                self.assertEqual(result["status"], "pass")
                row = result["summary"]
                self.assertEqual(row["mesh_family"], "all_hex")
                self.assertGreater(row["cell_count"], 0)
                self.assertLess(row["cell_count"], 100_000)
                self.assertEqual(row["n_layers"], 6)
                self.assertGreater(row["target_wall_faces"], 0)
                self.assertEqual(row["verified_faces"], row["target_wall_faces"])
                self.assertEqual(row["violated_faces"], 0)
                self.assertEqual(row["unknown_faces"], 0)
                self.assertLessEqual(row["max_layer_relative_error"], 0.05)
                self.assertLessEqual(row["max_total_height_relative_error"], 0.05)
                self.assertGreaterEqual(row["minSJ"], 0.20)
                self.assertGreaterEqual(row["minSICN"], 0.20)
                self.assertGreater(row["min_cell_volume_m3"], 0)
                self.assertGreater(row["min_det_jacobian_m3"], 0)
                self.assertEqual(row["positive_volume_and_jacobian_cells"], row["cell_count"])
                manifest = _read(case_dir / "producer-manifest.json")
                inspection = _read(case_dir / "inspection.json")
                self.assertEqual(inspection["status"], "pass")
                self.assertEqual(inspection["gmsh_version"], "4.15.2")
                source = case_dir / manifest["mesh_file"]
                with source.open("rb") as stream:
                    self.assertEqual(stream.readline().strip(), b"$MeshFormat")
                    self.assertEqual(stream.readline().split()[0], b"4.1")
                self.assertEqual(inspection["read_sha256"], manifest["saved_sha256"])
                self.assertEqual(inspection["read_sha256"], _digest(source))
                worker_ids = [result[name] for name in ("producer_pid", "reader_pid", "bridge_pid")]
                self.assertTrue(all(type(pid) is int and pid > 0 for pid in worker_ids))
                self.assertEqual(len(set(worker_ids)), 3)
                self.assertEqual(manifest["producer_pid"], result["producer_pid"])
                self.assertEqual(inspection["reader_pid"], result["reader_pid"])
                for role in ("producer", "reader", "bridge"):
                    self.assertTrue(result["stages"][role]["cleanup_verified"])
                bridge = _read(case_dir / "bridge-manifest.json")
                self.assertEqual(bridge["status"], "pass")
                self.assertEqual(bridge["bridge_pid"], result["bridge_pid"])
                self.assertEqual(bridge["source_sha256"], inspection["read_sha256"])
                self.assertEqual(bridge["cell_count"], row["cell_count"])
                self.assertEqual(bridge["node_count"], row["node_count"])
                self.assertEqual(bridge["fluent_sha256"], _digest(case_dir / bridge["fluent_file"]))
                domains = bridge["domain_zones"]
                self.assertEqual({name: zone["kind"] for name, zone in domains.items()}, EXPECTED_DOMAINS[case])
                self.assertEqual(sum(zone["cell_count"] for zone in domains.values()), row["cell_count"])
                next_cell = 1
                for zone in sorted(domains.values(), key=lambda zone: zone["first_cell"]):
                    self.assertEqual(zone["first_cell"], next_cell)
                    self.assertEqual(zone["last_cell"] - next_cell + 1, zone["cell_count"])
                    self.assertGreater(zone["source_volume_m3"], 0)
                    relative_error = abs(zone["target_volume_m3"] / zone["source_volume_m3"] - 1.0)
                    self.assertLessEqual(relative_error, 1e-12)
                    next_cell = zone["last_cell"] + 1
                self.assertEqual(next_cell - 1, row["cell_count"])
                self.assertEqual(sum(zone["face_count"] for zone in bridge["face_zones"].values()),
                                 bridge["face_count"])
                self.assertEqual(len(bridge["interfaces"]), EXPECTED_INTERFACES[case])
                self.assertEqual(sum(i["face_count"] for i in bridge["interfaces"].values()),
                                 row["paired_interface_faces"])
                self.assertEqual(sum(i["face_count"] for i in bridge["periodic_pairs"].values()),
                                 row["matched_periodic_faces"])
                if case == "CHEVRON-PLATE":
                    self.assertGreater(row["matched_periodic_faces"], 0)
                else:
                    self.assertGreater(row["paired_interface_faces"], 0)

    def test_independent_reader_rejects_one_changed_msh_byte(self):
        self._acceptance()
        source = self.matrix / "ZIGZAG-PCHE"
        manifest = _read(source / "producer-manifest.json")
        dest = self.work / "tampered"
        dest.mkdir()
        for name in ("producer-manifest.json", manifest["mesh_file"], manifest["job_file"]):
            shutil.copyfile(source / name, dest / name)
        mesh = dest / manifest["mesh_file"]
        self.assertEqual(_digest(mesh), manifest["saved_sha256"])
        with mesh.open("r+b") as stream:
            initial = stream.read(1)
            self.assertTrue(initial)
            stream.seek(0)
            stream.write(bytes([initial[0] ^ 1]))
        self.assertEqual(mesh.stat().st_size, (source / mesh.name).stat().st_size)
        self.assertNotEqual(_digest(mesh), manifest["saved_sha256"])
        with self.assertRaisesRegex(ValueError, "Native MSH SHA-256 mismatch"):
            inspect(dest / "producer-manifest.json")


if __name__ == "__main__":
    unittest.main()
