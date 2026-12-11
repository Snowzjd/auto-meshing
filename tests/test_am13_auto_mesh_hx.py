"""Product command routing, solver package integrity, and native handoff tests."""

from contextlib import redirect_stderr, redirect_stdout
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch


REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "auto-meshing" / "scripts"
RUNS = REPO / "runs" / "am13-20261211"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import auto_mesh_hx
from am08_cad_contract import plan_cad_job
from am13_solver_handoff import build_handoff, verify_handoff
from plan_job import plan as plan_legacy


def _json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def _sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _gci_request():
    grids = {}
    for index, (level, cells, value) in enumerate(
        (("fine", 512, 10.03125), ("medium", 64, 10.125), ("coarse", 8, 10.5)), 1
    ):
        grids[level] = {
            "label": level,
            "cell_count": cells,
            "first_cell_height_m": 1e-6,
            "mesh_sha256": str(index) * 64,
            "metrics": {"Nu_avg": value},
        }
    return {
        "schema": "am09-gci-request/v1",
        "metric_origin": "synthetic_verification_only",
        "grids": grids,
    }


class ProductCommandTests(unittest.TestCase):
    def setUp(self):
        workspace = tempfile.TemporaryDirectory(prefix="auto-mesh-hx-")
        self.addCleanup(workspace.cleanup)
        self.work = Path(workspace.name)

    def invoke(self, *arguments, expected=0):
        stdout, stderr = io.StringIO(), io.StringIO()
        with redirect_stdout(stdout), redirect_stderr(stderr):
            status = auto_mesh_hx.main(list(map(str, arguments)))
        self.assertEqual(status, expected, f"{stdout.getvalue()}\n{stderr.getvalue()}")
        return stdout.getvalue()

    def test_catalog_json_and_text_list_public_presets(self):
        expected = {"BASE", "C00", "C01", "CHT", "F03", "F02", "MC-CHT", "FIN-CHT",
                    "TPMS-CELL", "CPLX-FLOW", "ZIGZAG-PCHE", "DOUBLE-PIPE-CHT", "CHEVRON-PLATE"}
        catalog = json.dumps(json.loads(self.invoke("catalog")))
        table = self.invoke("catalog", "--format", "text")
        for case in sorted(expected):
            with self.subTest(case=case):
                self.assertIn(f'"{case}"', catalog)
                self.assertIn(case, table)
        self.assertIn("4.15.2", catalog)

    def test_plan_preserves_both_contracts(self):
        examples = REPO / "examples"
        for source, planner in (
            (examples / "job.json", plan_legacy),
            (examples / "future" / "am08-two-fluid-cht-periodic.json", plan_cad_job),
        ):
            with self.subTest(source=source.name):
                output = self.work / "plan.json"
                self.invoke("plan", source, "--out", output)
                self.assertEqual(_json(output), planner(_json(source)))

    def test_diagnose_delegates_step_and_physics_request(self):
        source = self.work / "geometry.step"
        source.write_text("offline delegation fixture", encoding="utf-8")
        request = self.work / "physics.json"
        physics = {"schema": "am11-phase-bl-request/v1"}
        request.write_text(json.dumps(physics), encoding="utf-8")
        report = self.work / "triage.json"
        triage = {
            "schema": "am12-step-triage/v1",
            "status": "pass",
            "route": "gmsh_structured_all_hex_to_fluent_bridge",
        }
        with patch.object(auto_mesh_hx, "diagnose_step", return_value=triage) as diagnose:
            self.invoke("diagnose", "--step", source, "--bl-request", request, "--out", report)
        args, kwargs = diagnose.call_args
        self.assertEqual(Path(args[0]), source)
        self.assertEqual(kwargs["phase_request"], physics)
        self.assertEqual(_json(report), triage)

    def test_mesh_delegates_a_named_preset_and_bridge_flag(self):
        out_root = self.work / "mesh"
        result = {"status": "pass", "preset": "ZIGZAG-PCHE"}
        with patch.object(auto_mesh_hx, "run_preset", return_value=result) as run:
            self.invoke("mesh", "--preset", "ZIGZAG-PCHE", "--out-root", out_root,
                        "--bridge-fluent", "--python", sys.executable)
        args, kwargs = run.call_args
        self.assertEqual(args[0], "ZIGZAG-PCHE")
        self.assertEqual(Path(args[1]), out_root)
        self.assertIs(kwargs["bridge_fluent"], True)
        self.assertEqual(Path(kwargs["python"]), Path(sys.executable))

    def test_gci_reports_analysis_and_exports_three_table_formats(self):
        source = self.work / "gci-request.json"
        source.write_text(json.dumps(_gci_request()), encoding="utf-8")
        report = self.work / "gci-report.json"
        md, csv, tex = [self.work / f"gci.{suffix}" for suffix in ("md", "csv", "tex")]
        self.invoke("gci", source, "--out", report, "--md", md, "--csv", csv, "--tex", tex)
        result = _json(report)
        self.assertEqual(result["status"], "pass")
        self.assertEqual(result["metric_origin"], "synthetic_verification_only")
        self.assertAlmostEqual(result["metrics"]["Nu_avg"]["apparent_order_p"], 2)
        for path in (md, csv, tex):
            self.assertIn("Nu", path.read_text(encoding="utf-8"))
        self.assertIn(r"\toprule", tex.read_text(encoding="utf-8"))

    def write_mesh(self):
        source = self.work / "example.msh"
        source.write_bytes(b'(0 "offline Fluent format fixture")\n(2 3)\n')
        return source

    def test_package_cli_writes_relative_files_and_gnu_checksums(self):
        source = self.write_mesh()
        inspection = self.work / "inspection.json"
        inspection.write_text(json.dumps({
            "status": "accepted", "mesh_sha256": _sha256(source),
            "summary": {"cell_count": 24},
        }), encoding="utf-8")
        package = self.work / "package"
        self.invoke("package-handoff", "--mesh", source, "--out-dir", package,
                    "--inspection", inspection, "--case-name", "public-test")
        result = verify_handoff(package)
        self.assertEqual(result["status"], "pass")
        self.assertEqual(result["mesh_sha256"], _sha256(source))
        self.assertEqual(result["manifest"]["schema"], "am13-solver-handoff/v1")
        self.assertEqual(result["manifest"]["case_name"], "public-test")
        checksums = (package / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
        delivery_names = {path.name for path in package.iterdir()} - {"SHA256SUMS"}
        self.assertEqual(result["files_verified"], len(delivery_names))
        self.assertEqual(set(checksums), {f"{_sha256(package / name)}  {name}" for name in delivery_names})
        journal = (package / "fluent_check_mesh.jou").read_text(encoding="utf-8")
        self.assertIn("/mesh/check", journal)
        self.assertIn("/report/summary", journal)
        self.assertIn("/exit", journal)
        text_names = ("fluent_check_mesh.jou", "handoff-manifest.json", "SHA256SUMS")
        for name in text_names:
            content = (package / name).read_text(encoding="utf-8")
            self.assertNotIn(self.work.as_posix(), content)
            self.assertNotIn(str(self.work).replace("\\", "\\\\"), content)
        if checksum_tool := shutil.which("sha256sum"):
            checked = subprocess.run(
                [checksum_tool, "-c", "SHA256SUMS"], cwd=package,
                capture_output=True, text=True, timeout=30,
            )
            self.assertEqual(checked.returncode, 0, checked.stdout + checked.stderr)

    def test_package_rejects_byte_tamper_and_existing_destination(self):
        source = self.write_mesh()
        package = self.work / "package"
        build_handoff(source, package)
        with self.assertRaises((ValueError, FileExistsError)):
            build_handoff(source, package)
        packaged_mesh = next(package.glob("*.msh"))
        with packaged_mesh.open("r+b") as stream:
            first = stream.read(1)
            stream.seek(0)
            stream.write(bytes((first[0] ^ 1,)))
        with self.assertRaises(ValueError):
            verify_handoff(package)

    def test_package_rejects_an_inspection_bound_to_different_mesh_bytes(self):
        source = self.write_mesh()
        inspection = self.work / "inspection.json"
        inspection.write_text(json.dumps({"status": "pass", "mesh_sha256": "0" * 64}),
                              encoding="utf-8")
        destination = self.work / "package"
        with self.assertRaises(ValueError):
            build_handoff(source, destination, inspection=inspection)
        self.assertFalse(destination.exists())

    def test_package_rejects_manifest_drift_even_after_checksum_update(self):
        source = self.write_mesh()
        destination = self.work / "package"
        build_handoff(source, destination)
        manifest = destination / "handoff-manifest.json"
        original_hash = _sha256(manifest)
        record = _json(manifest)
        expected_hash = _sha256(source)
        self.assertIn(expected_hash, json.dumps(record))
        manifest.write_text(json.dumps(record).replace(expected_hash, "0" * 64), encoding="utf-8")
        sums = destination / "SHA256SUMS"
        sums.write_text(sums.read_text(encoding="utf-8").replace(original_hash, _sha256(manifest)),
                        encoding="utf-8")
        with self.assertRaises(ValueError):
            verify_handoff(destination)


@unittest.skipUnless(importlib.util.find_spec("gmsh"), "gmsh Python package is not installed")
class NativeProductHandoffTests(unittest.TestCase):
    def invoke(self, *args):
        result = subprocess.run(
            [sys.executable, "-B", "-X", "utf8", str(SCRIPTS / "auto_mesh_hx.py"),
             *map(str, args)], capture_output=True, encoding="utf-8", errors="replace", timeout=900,
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        return result.stdout

    def test_zigzag_native_mesh_bridge_and_solver_handoff(self):
        RUNS.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="hx-product-test-", dir=RUNS) as name:
            root = Path(name)
            mesh_run = root / "mesh-run"
            self.invoke("mesh", "--preset", "ZIGZAG-PCHE", "--out-root", mesh_run,
                        "--bridge-fluent", "--python", sys.executable)
            inspection_report = mesh_run / "mesh-result.json"
            case = mesh_run / "ZIGZAG-PCHE"
            receipt = case / "bridge-manifest.json"
            bridge = _json(receipt)
            mesh = case / bridge["fluent_file"]
            self.assertEqual(bridge["status"], "pass")
            self.assertEqual(bridge["fluent_sha256"], _sha256(mesh))
            package = root / "package"
            self.invoke("package-handoff", "--mesh", mesh, "--out-dir", package,
                        "--inspection", inspection_report, "--case-name", "ZIGZAG-PCHE")
            result = verify_handoff(package)
            self.assertEqual(result["status"], "pass")
            self.assertEqual(result["mesh_sha256"], bridge["fluent_sha256"])
            inspection = result["manifest"]["inspection"]
            self.assertEqual(inspection["scope"], "offline_bridge_conservation")
            self.assertEqual(inspection["summary"]["cell_count"], bridge["cell_count"])
            self.assertEqual(inspection["source_mesh_sha256"], bridge["source_sha256"])
            self.assertEqual(len(inspection["interfaces"]), 1)
            quality = inspection["native_quality"]["gmsh_source"]
            self.assertGreaterEqual(quality["minSJ"], 0.20)
            self.assertGreaterEqual(quality["minSICN"], 0.20)
            layers = inspection["boundary_layers"]["gmsh_source"]
            self.assertEqual(layers["n_layers"], 6)
            self.assertGreater(layers["target_wall_faces"], 0)
            self.assertEqual(layers["verified_faces"], layers["target_wall_faces"])
            self.assertEqual(layers["violated_faces"], 0)
            self.assertEqual(layers["unknown_faces"], 0)



    def test_warped_tpms_hex_export_conserves_bilinear_volume(self):
        RUNS.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="hx-tpms-test-", dir=RUNS) as name:
            mesh_run = Path(name) / "mesh-run"
            self.invoke("mesh", "--preset", "TPMS-CELL", "--out-root", mesh_run,
                        "--bridge-fluent", "--python", sys.executable)
            result = _json(mesh_run / "mesh-result.json")
            audit = result["bridge"]["audit"]
            self.assertEqual(audit["topology_audit"]["status"], "pass")
            self.assertEqual(audit["source_sha256"], result["mesh_sha256"])
            self.assertEqual(audit["node_count"], result["evidence"]["summary"]["node_count"])
            self.assertEqual(set(audit["periodic_pairs"]), {"cell_x", "cell_y"})
            self.assertAlmostEqual(audit["target_volume_m3"] / audit["source_volume_m3"], 1.0, places=12)


if __name__ == "__main__":
    unittest.main()
