"""Check the public CI workflow's offline/native separation and entry points."""

from pathlib import Path
import unittest

REPO = Path(__file__).resolve().parents[1]
WORKFLOW = REPO / ".github" / "workflows" / "ci.yml"

try:
    import yaml
except ImportError:
    yaml = None


@unittest.skipIf(yaml is None, "PyYAML is installed in the CI offline job")
class CIWorkflowTests(unittest.TestCase):
    def test_workflow_checks_public_release_and_executes_native_tests(self):
        # BaseLoader reads "on" literally, as used by GitHub Actions.
        workflow = yaml.load(WORKFLOW.read_text(encoding="utf8"), Loader=yaml.BaseLoader)
        self.assertIn("pull_request", workflow["on"])
        self.assertIn("push", workflow["on"])
        self.assertEqual(workflow["permissions"], {"contents": "read"})
        offline = workflow["jobs"]["offline"]
        native = workflow["jobs"]["native-gmsh"]
        for job in (offline, native):
            self.assertTrue(job["runs-on"].startswith("ubuntu-"))
            self.assertIn("actions/checkout@", "\n".join(step.get("uses", "") for step in job["steps"]))
        offline_commands = "\n".join(step.get("run", "") for step in offline["steps"])
        native_commands = "\n".join(step.get("run", "") for step in native["steps"])
        for expected in ("requirements-dev.txt", "pytest tests -q", "plan_job.py examples/job.json", "tools/prepare_release.py"):
            with self.subTest(offline=expected):
                self.assertIn(expected, offline_commands)
        self.assertNotIn("requirements-gmsh.txt", offline_commands)
        for expected in ("libglu1-mesa", "requirements-gmsh.txt", "import gmsh", "4.15.2",
                         "test_am06_gmsh_backend.py", "test_am08_step_workflow.py",
                         "test_am09_gci_triad.py", "test_am10_cli.py", "am10_gmsh_f01_eval.py"):
            with self.subTest(native=expected):
                self.assertIn(expected, native_commands)


if __name__ == "__main__":
    unittest.main()
