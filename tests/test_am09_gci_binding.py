"""Exercise file-level GCI binding without claiming a CFD solve."""

from hashlib import sha256
import json
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "auto-meshing" / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from am09_gci_binding import LEVELS, bind_gci_request


class BindingTests(unittest.TestCase):
    def setUp(self):
        run = ROOT / "runs" / "am09-gci-20261206"
        run.mkdir(parents=True, exist_ok=True)
        temporary = tempfile.TemporaryDirectory(dir=run, prefix="binding-test-")
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.triad_path = self.root / "triad.json"
        self.obs_path = self.root / "metrics.json"
        self.grids = {}
        self.obs = {
            "schema": "am09-gci-observations/v1",
            "metric_origin": "synthetic_verification_only",
            "grids": {},
        }
        for level, count in zip(LEVELS, (800, 400, 100)):
            mesh = f"{level}.msh"
            payload = f"fixture representing {level} identity\n".encode()
            (self.root / mesh).write_bytes(payload)
            digest = sha256(payload).hexdigest()
            self.grids[level] = {"mesh_file": mesh, "label": level, "cell_count": count,
                                 "mesh_sha256": digest, "first_cell_height_m": 1e-5, "dimension": 3}
            self.obs["grids"][level] = {"mesh_sha256": digest, "metrics": {"q": count / 100}}
        self._write(self.triad_path, {"schema": "am09-triad-manifest/v1",
                                       "status": "pass", "grids": self.grids})

    @staticmethod
    def _write(path, value):
        path.write_text(json.dumps(value), encoding="utf-8")

    def bind(self):
        self._write(self.obs_path, self.obs)
        return bind_gci_request(self.triad_path, self.obs_path)

    def test_bind_synthetic_observations_keeps_the_explicit_origin_and_content_hashes(self):
        request = self.bind()
        self.assertEqual(request["metric_origin"], "synthetic_verification_only")
        self.assertEqual(request["grids"]["medium"]["metrics"], {"q": 4.0})
        self.assertEqual(request["binding"]["observations_sha256"],
                         sha256(self.obs_path.read_bytes()).hexdigest())
        self.assertTrue(request["binding"]["mesh_files_verified"])
        self.assertNotIn("mesh_file", request["grids"]["fine"])

    def test_reject_metric_for_another_mesh(self):
        self.obs["grids"]["fine"]["mesh_sha256"] = self.grids["medium"]["mesh_sha256"]
        with self.assertRaisesRegex(ValueError, "refers to another mesh"):
            self.bind()

    def test_reject_changed_saved_mesh(self):
        (self.root / "fine.msh").write_bytes(b"modified mesh bytes")
        with self.assertRaisesRegex(ValueError, "saved mesh SHA-256 mismatch"):
            self.bind()

    def test_verified_source_needs_a_hash_pinned_receipt_for_each_mesh(self):
        self.obs["metric_origin"] = "solver_verified"
        with self.assertRaisesRegex(ValueError, "must use a solver receipt"):
            self.bind()
        for level in LEVELS:
            mesh = self.grids[level]["mesh_sha256"]
            artifact = self.root / f"solver-{level}.json"
            self._write(artifact, {"schema": "am09-solver-metrics/v1", "status": "pass",
                                   "mesh_sha256": mesh, "metrics": {"q": 12.5}})
            self.obs["grids"][level] = {"mesh_sha256": mesh, "solver_receipt": {
                "path": artifact.name, "sha256": sha256(artifact.read_bytes()).hexdigest()}}
        result = self.bind()
        self.assertEqual(result["metric_origin"], "solver_verified")
        self.assertEqual(result["grids"]["fine"]["metrics"], {"q": 12.5})
        self.assertEqual(set(result["binding"]["solver_receipt_sha256_by_grid"]), set(LEVELS))
        with (self.root / "solver-fine.json").open("ab") as stream:
            stream.write(b" ")
        with self.assertRaisesRegex(ValueError, "solver receipt SHA-256 mismatch"):
            self.bind()


if __name__ == "__main__":
    unittest.main()
