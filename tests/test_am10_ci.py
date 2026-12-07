"""Check the public CI workflow's offline/native separation and entry points."""

import json
from pathlib import Path
from types import SimpleNamespace
import unittest

import pytest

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
        self.assertIn("tools/prepare_release.py --output-dir ", offline_commands)
        self.assertEqual(
            {part for part in offline_commands.split() if part.startswith("--deselect=")},
            {
                "--deselect=tests/test_am05_legacy_entry.py::test_nested_legacy_cleanup_deferred_to_owned_job",
                "--deselect=tests/test_am05_legacy_entry.py::test_scoped_ssd_override_rebinds_only_the_private_child",
            },
        )
        for commands in (offline_commands, native_commands):
            install = [line for line in commands.splitlines() if "pip install" in line]
            self.assertTrue(any("psutil==" in line for line in install))
        for expected in ("libglu1-mesa", "requirements-gmsh.txt", "import gmsh", "4.15.2",
                         "test_am06_gmsh_backend.py", "test_am08_step_workflow.py",
                         "test_am09_gci_triad.py", "test_am10_cli.py", "am10_gmsh_f01_eval.py"):
            with self.subTest(native=expected):
                self.assertIn(expected, native_commands)


def test_f01_native_quality_counts_serialize_with_numpy(monkeypatch):
    np = pytest.importorskip("numpy")
    monkeypatch.syspath_prepend(str(REPO / "auto-meshing" / "scripts"))
    from am10_gmsh_f01_eval import quality

    cells = [
        {"id": tag, "type": "hex8", "node_ids": [tag]}
        for tag in (1, 2)
    ]
    nodes = {1: (0., 0., 0.), 2: (1., 0., 0.)}
    mesh = SimpleNamespace(getElementQualities=lambda *_: np.array([0.1, 0.9]))
    gmsh = SimpleNamespace(model=SimpleNamespace(mesh=mesh))

    report = quality(gmsh, cells, nodes)
    assert json.loads(json.dumps(report))["minSJ"]["below_threshold_cells"] == 1
    assert type(report["minSICN"]["below_threshold_cells"]) is int


if __name__ == "__main__":
    unittest.main()
