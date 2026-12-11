"""Offline contracts and native Gmsh save/reopen tests for the GCI triad."""

from copy import deepcopy
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

SCRIPTS = Path(__file__).resolve().parents[1] / "auto-meshing" / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import am09_gci_triad as triad

RUNS = SCRIPTS.parents[1] / "runs" / "am09-gci-20261206"


def _fixture():
    locked = [1.0e-5 * 1.08**i for i in range(6)]
    return {
        level: {
            "label": level,
            "status": "pass",
            "cell_count": 250 * 8**i,
            "contract_sha256": "f" * 64,
            "mesh_sha256": str(i) * 64,
            "target_heights_m": locked.copy(),
            "first_cell_height_m": locked[0],
            "measured_layers": [{"min_m": h, "mean_m": h, "max_m": h} for h in locked],
        }
        for i, level in enumerate(triad.LEVELS)
    }, locked


class TriadContractTests(unittest.TestCase):
    def test_geometry_pitch_changes_density_and_preserves_bounds_and_targets(self):
        self.assertEqual(triad._source_identity(), triad.GEOMETRY_TEXT_SHA256)
        for case in triad.CASES:
            with self.subTest(case=case):
                heights = triad._physics(case)
                snapshot = heights.copy()
                coarse = triad._geometry_at_pitch(case, heights, "coarse")
                medium = triad._geometry_at_pitch(case, heights, "medium")
                self.assertGreater(len(medium["cells"]), len(coarse["cells"]))
                self.assertEqual(heights, snapshot)
                self.assertEqual(len(heights), 6)
                self.assertEqual(set(coarse["surfaces"]), set(medium["surfaces"]))
                for axis in (0, 1):
                    coordinates = [tuple(point[axis] for point in mesh["nodes"].values())
                                   for mesh in (coarse, medium)]
                    self.assertEqual((min(coordinates[0]), max(coordinates[0])),
                                     (min(coordinates[1]), max(coordinates[1])))

    def test_checks_ratios_and_fixed_near_wall_identity(self):
        grids, locked = _fixture()
        result = triad.triad_checks(grids, locked)
        self.assertEqual(result["status"], "pass")
        self.assertAlmostEqual(result["r21"], 2.0)
        self.assertAlmostEqual(result["r32"], 2.0)
        self.assertEqual(result["first_height_cross_grid_drift"]["max_m"], 0.0)

    def test_checks_refuse_duplicate_identities_target_changes_and_small_ratio(self):
        original, locked = _fixture()
        cases = (
            ("nonunique_mesh_identity", lambda g: g["fine"].update(mesh_sha256="1" * 64)),
            ("changed_layer_contract", lambda g: g["fine"]["target_heights_m"].__setitem__(5, 2e-5)),
            ("changed_domain_contract", lambda g: g["fine"].update(contract_sha256="a"*64)),
            ("nonincreasing_cell_count", lambda g: g["fine"].update(cell_count=2000)),
            ("insufficient_refinement_ratio", lambda g: g["fine"].update(cell_count=3000)),
            ("measured_y1_drift_exceeds_limit", lambda g: g["fine"]["measured_layers"][0].update(
                max_m=1.02 * locked[0])),
        )
        for issue, mutate in cases:
            with self.subTest(issue=issue):
                grids = deepcopy(original)
                mutate(grids)
                result = triad.triad_checks(grids, locked)
                self.assertEqual(result["status"], "fail")
                self.assertIn(issue, result["issues"])

    def test_stop_after_failed_level_and_record_rejection(self):
        RUNS.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="triad-offline-", dir=RUNS) as folder:
            target = Path(folder) / "rejected"
            with patch.object(triad, "_level", return_value={
                    "label": "coarse", "status": "fail", "reason": "simulated_failure"}) as run:
                manifest = triad.run_triad("MC-CHT", target)
                self.assertEqual(run.call_count, 1)
                self.assertEqual(manifest["status"], "fail")
                self.assertEqual(manifest["grids"]["medium"]["reason"], "previous_level_failed")
                self.assertEqual(manifest["issues"], ["incomplete_triad"])
                self.assertEqual(manifest, json.loads((target / triad.MANIFEST).read_text()))
                with self.assertRaises(FileExistsError):
                    triad.run_triad("MC-CHT", target)
                self.assertEqual(run.call_count, 1)


@unittest.skipUnless(importlib.util.find_spec("gmsh"), "native Gmsh is not installed")
class TriadLiveTests(unittest.TestCase):
    def test_native_fixed_height_triads_reopen_and_bind_synthetic_gci(self):
        from am09_gci_math import calculate_gci
        RUNS.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="triad-native-test-", dir=RUNS) as folder:
            for case in triad.CASES:
                with self.subTest(case=case):
                    target = Path(folder) / case
                    manifest = triad.run_triad(case, target)
                    self.assertEqual(manifest["status"], "pass", json.dumps(manifest, indent=2))
                    self.assertGreaterEqual(min(manifest["r21"], manifest["r32"]), 1.3)
                    grids = manifest["grids"]
                    fine_cells = grids["fine"]["cell_count"]
                    self.assertEqual(len({row["mesh_sha256"] for row in grids.values()}), 3)
                    self.assertEqual(len({row["first_cell_height_m"] for row in grids.values()}), 1)
                    self.assertLessEqual(max(manifest["first_height_cross_grid_drift"].values()), .01)
                    request_grids = {}
                    for label, row in grids.items():
                        self.assertEqual(row["verified_faces"], row["target_wall_faces"])
                        self.assertGreater(row["verified_faces"], 0)
                        self.assertEqual(row["violated_faces"], 0)
                        self.assertEqual(row["unknown_faces"], 0)
                        self.assertGreaterEqual(min(row["minSJ"], row["minSICN"]), 0.2)
                        self.assertEqual(row["target_heights_m"], manifest["target_heights_m"])
                        self.assertGreater(row["matched_periodic_faces"], 0)
                        if case == "MC-CHT":
                            self.assertGreater(row["paired_interface_faces"], 0)
                        self.assertNotEqual(row["producer_process"]["worker_pid"],
                                            row["reader_process"]["worker_pid"])
                        self.assertEqual(triad.producer.file_sha256(target / row["mesh_file"]),
                                         row["mesh_sha256"])
                        keys = ("label", "cell_count", "mesh_sha256", "first_cell_height_m", "dimension")
                        request_grids[label] = {k: row[k] for k in keys}
                        request_grids[label]["metrics"] = {
                            "synthetic_wall_heat": 4.0 + 0.08 * (fine_cells / row["cell_count"])**(2 / 3)}
                    report = calculate_gci({"schema": "am09-gci-request/v1",
                                            "metric_origin": "synthetic_verification_only",
                                            "grids": request_grids})
                    self.assertEqual(report["metric_origin"], "synthetic_verification_only")
                    metric = report["metrics"]["synthetic_wall_heat"]
                    self.assertEqual(metric["classification"], "monotonic_convergence")
                    self.assertAlmostEqual(metric["apparent_order_p"], 2.0, places=7)
                    self.assertAlmostEqual(metric["richardson_extrapolated_21"], 4.0, places=7)


if __name__ == "__main__":
    unittest.main()
