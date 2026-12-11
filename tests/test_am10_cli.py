"""AM-10 route selection, persistent stage integrity and native Gmsh smoke."""

from hashlib import sha256
from importlib import metadata
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "auto-meshing" / "scripts"
RUNS = ROOT / "runs" / "am10-20261207"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import am10_cli as cli
from am08_step_workflow import _job as step_job


def _write(path, data):
    path.write_text(json.dumps(data) + "\n", encoding="utf8", newline="\n")


def _has_gmsh():
    try:
        return metadata.version("gmsh") == cli.GMSH_VERSION
    except metadata.PackageNotFoundError:
        return False


class RouteTests(unittest.TestCase):
    def setUp(self):
        RUNS.mkdir(parents=True, exist_ok=True)
        temp = tempfile.TemporaryDirectory(prefix="cli-", dir=RUNS)
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.job = self.root / "job.json"

    def configure(self, backend, **fields):
        _write(self.job, {"schema": "am10-job/v1", "backend": backend, **fields})

    def test_offline_routes_cover_all_verified_benchmark_cases(self):
        for workflow, cases in (("am06", cli.AM06_CASES), ("am08", cli.AM08_CASES)):
            for name in cases:
                with self.subTest(workflow=workflow, case=name):
                    self.configure("gmsh", workflow=workflow, case=name)
                    result = cli.plan_job(self.job)
                    self.assertEqual(result["schema"], cli.RESULT_SCHEMA)
                    self.assertEqual(result["status"], "planned")
                    self.assertEqual(result["route"], {"workflow": workflow, "case": name})
        self.configure("gmsh", workflow="am06", case="F01")
        with self.assertRaisesRegex(cli.Rejected, "unsupported Gmsh case"):
            cli.plan_job(self.job)

    def test_nested_step_route_rejects_bytes_changed_since_task_pin(self):
        cad = self.root / "cad"
        cad.mkdir()
        source = cad / "reference.step"
        source.write_bytes(b"plan-only bytes; not a native STEP fixture\n")
        digest = sha256(source.read_bytes()).hexdigest()
        _write(cad / "job.json", step_job("PCHE-2F1S", source.name, digest, {}))
        self.configure("gmsh", workflow="am08_step", step_job="cad/job.json", level="coarse")
        result = cli.plan_job(self.job)
        self.assertEqual(result["route"]["bound_step_sha256"], digest)
        self.assertEqual(result["route"]["step_name"], "cad/reference.step")
        output = self.root / "run"
        stopped = cli.run_job(self.job, output, stop_after="prepare")
        self.assertEqual(stopped["stage"], "prepare")
        self.assertEqual((output / "inputs/cad/reference.step").read_bytes(), source.read_bytes())
        source.write_bytes(source.read_bytes() + b" ")
        with self.assertRaisesRegex(ValueError, "STEP SHA-256 mismatch"):
            cli.resume_job(output / "checkpoint.json", stop_after="prepare")

    def test_unverified_fluent_opt_in_never_launches_fluent(self):
        self.configure("fluent", version="V241", mesh_family="hexcore")
        with patch("am10_fluent_versions.discover_fluent_installations", return_value=[]):
            self.assertEqual(cli.plan_job(self.job)["status"], "rejected")
            result = cli.plan_job(self.job, allow_unverified_version=True)
            self.assertEqual(result["status"], "planned")
            self.assertEqual(result["capability_status"], "unverified")
            output = self.root / "no-fluent"
            with patch("am10_cli._execute") as execute:
                run = cli.run_job(self.job, output, allow_unverified_version=True)
                self.assertEqual(run["status"], "rejected")
                self.assertEqual(run["execution"], "offline_only")
                execute.assert_not_called()
            self.assertFalse(output.exists())

    def test_openfoam_deferred_and_probe_inventory_restricted(self):
        self.configure("openfoam")
        with patch("am10_cli._openfoam_probe", return_value={"capability_status": "candidate_deferred",
                                                            "available": False}):
            result = cli.plan_job(self.job)
            self.assertEqual(result["status"], "rejected")
            self.assertEqual(result["capability_status"], "candidate_deferred")
        installation = {"version": "V221", "executable": str(self.root / "fluent"),
                        "capability_status": "verified_limited_public_cases"}
        with patch("am10_fluent_versions.discover_fluent_installations", return_value=[installation]), \
                patch("am10_cli._openfoam_probe", return_value={"available": False}):
            probe = cli.probe()
            self.assertTrue(probe["read_only"])
            self.assertNotIn("executable", probe["backends"]["fluent"]["installations"][0])

    def test_checkpoint_rejects_resealed_timestamp_and_task_drift(self):
        self.configure("gmsh", workflow="am08", case="MC-CHT")
        work = self.root / "run"
        stopped = cli.run_job(self.job, work, stop_after="prepare")
        checkpoint = work / stopped["checkpoint"]
        self.assertEqual(cli.resume_job(checkpoint, stop_after="prepare")["status"], "checkpointed")
        self.assertFalse((work / "mesh").exists())
        original = checkpoint.read_bytes()
        record = json.loads(original)
        record["stage_utc"] = "2026-01-01T00:00:00+00:00"
        _write(checkpoint, record)
        seal = checkpoint.with_suffix(".sha256")
        seal.write_bytes(sha256(checkpoint.read_bytes()).hexdigest().encode() + b"\n")
        with self.assertRaisesRegex(cli.Rejected, "differ from the committed stage"):
            cli.resume_job(checkpoint, stop_after="prepare")
        checkpoint.write_bytes(original)
        seal.write_bytes(sha256(original).hexdigest().encode() + b"\n")
        self.job.write_bytes(self.job.read_bytes() + b" ")
        with self.assertRaisesRegex(cli.Rejected, "task SHA-256 drift"):
            cli.resume_job(checkpoint, stop_after="prepare")


@unittest.skipUnless(_has_gmsh(), "requires native Gmsh 4.15.2")
class NativeCheckpointTests(unittest.TestCase):
    def test_stop_after_save_resume_reopens_real_mesh_and_rejects_tampering(self):
        RUNS.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="cli-live-", dir=RUNS) as temp:
            folder = Path(temp)
            job = folder / "native.json"
            work = folder / "run"
            _write(job, {"schema": "am10-job/v1", "backend": "gmsh", "workflow": "am08", "case": "MC-CHT"})

            def call(*args, code=0):
                proc = subprocess.run([sys.executable, "-B", "-X", "utf8", str(cli.SCRIPT),
                                       *map(str, args)], capture_output=True, encoding="utf8", timeout=120)
                self.assertEqual(proc.returncode, code, proc.stdout + proc.stderr)
                return json.loads(proc.stdout)

            stopped = call("run", job, "--out-root", work, "--stop-after", "save")
            self.assertEqual((stopped["status"], stopped["stage"]), ("checkpointed", "save"))
            checkpoint = work / stopped["checkpoint"]
            self.assertEqual(checkpoint.name, "checkpoint.json")
            mesh = work / "mesh" / "mesh.msh"
            inspection = work / "inspection.json"
            original_mesh = mesh.read_bytes()
            saved = sha256(original_mesh).hexdigest()
            self.assertEqual(stopped["mesh_sha256"], saved)
            self.assertFalse(inspection.exists())
            tampered = work / "mesh" / "producer-manifest.json"
            original_manifest = tampered.read_bytes()
            tampered.write_bytes(original_manifest + b" ")
            self.assertIn("artifact SHA-256 mismatch", call("resume", checkpoint, code=1)["reason"])
            tampered.write_bytes(original_manifest)
            with mesh.open("r+b") as stream:
                stream.write(bytes([original_mesh[0] ^ 1]))
            self.assertIn("artifact SHA-256 mismatch", call("resume", checkpoint, code=1)["reason"])
            mesh.write_bytes(original_mesh)
            self.assertFalse(inspection.exists())
            result = call("--resume", checkpoint)
            self.assertEqual(result["status"], "accepted")
            self.assertEqual(result["mesh_sha256"], saved)
            self.assertEqual(json.loads(inspection.read_bytes())["read_sha256"], saved)
            self.assertEqual(result["metrics"]["verified_faces"], result["metrics"]["target_wall_faces"])
            self.assertEqual(result["producer_process"], stopped["producer_process"])
            self.assertNotEqual(result["producer_process"]["worker_pid"], result["reader_process"]["worker_pid"])
            self.assertEqual(call("resume", checkpoint), result)
            self.assertEqual({p.stem for p in (work / "checkpoints").glob("*.json")}, set(cli.STAGES))


if __name__ == "__main__":
    unittest.main()
