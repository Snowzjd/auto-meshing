import copy
import importlib.util
import json
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("planner", ROOT / "auto-meshing/scripts/plan_job.py")
planner = importlib.util.module_from_spec(spec)
spec.loader.exec_module(planner)

class PlanningTests(unittest.TestCase):
    def setUp(self):
        self.job = json.loads((ROOT / "examples/job.json").read_text())

    def test_plan_preserves_contract_without_claiming_execution(self):
        original = copy.deepcopy(self.job)
        result = planner.plan(self.job)
        self.assertEqual(self.job, original)
        self.assertEqual(result["job"], original)
        self.assertFalse(result["runtime_verified"])
        self.assertEqual(set(result["validation"].values()), {"not_run"})
        self.assertTrue(result["execution_blockers"])

    def test_all_hex_cannot_silently_become_hybrid(self):
        self.job["mesh_family"] = "all_hex"
        with self.assertRaises(ValueError):
            planner.plan(self.job)

    def test_unsupported_backend_is_not_accepted(self):
        self.job["backend"] = "independent_future"
        with self.assertRaises(ValueError):
            planner.plan(self.job)

    def test_missing_units_are_rejected(self):
        del self.job["geometry"]["units"]
        with self.assertRaises(ValueError):
            planner.plan(self.job)

    def test_misspelled_top_level_constraint_is_rejected(self):
        self.job["constrants"] = self.job.pop("constraints")
        with self.assertRaises(ValueError):
            planner.plan(self.job)

    def test_bad_check_does_not_disappear(self):
        self.job["acceptance"]["checks"].append("quailty")
        with self.assertRaises(ValueError):
            planner.plan(self.job)

if __name__ == "__main__":
    unittest.main()
