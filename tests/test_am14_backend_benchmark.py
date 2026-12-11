"""Public evidence comparison and cross-backend CLI integration."""

import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from tools.prepare_release import scan_text


ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "auto-meshing" / "scripts"
EVIDENCE = ROOT / "docs" / "evidence"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from am14_backend_benchmark import METRICS, build_comparison


def _write_fixture(path):
    data = {
        "schema": "am14-openfoam-inspection/v1", "backend": "openfoam",
        "case": "Synthetic duct_1 & 20% | #2", "version": "OpenFOAM test fixture",
        "cell_family": "snappy_hex_dominant", "status": "accepted",
        "metrics": {"cells_total": 1200, "max_non_orthogonality_deg": 27.4,
                    "max_skewness": 0.57, "min_cell_volume_m3": 8.2e-11},
    }
    path.write_text(json.dumps(data), encoding="utf-8")
    return path


class BackendComparisonTests(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.work = Path(work.name)

    def test_public_evidence_metrics_preserve_backend_and_family(self):
        result = build_comparison([
            EVIDENCE / "am06-gmsh-4.15.2-2026-12-01.json",
            EVIDENCE / "am11-03-gmsh-to-fluent-airfoil-2026-12-07.json",
            EVIDENCE / "am12-01-cht-bridge-mc-cht-2026-12-11.json",
            _write_fixture(self.work / "example.json"),
        ], out_dir=self.work / "reports")
        self.assertEqual(result["schema"], "am14-backend-comparison/v1")
        rows = result["rows"]
        self.assertEqual(len(rows), 9)
        for row in rows:
            for kind, keys in METRICS.items():
                for key in keys:
                    self.assertEqual(row[key] is not None, kind == row["backend"], (row["case"], key))
        self.assertEqual(rows[0]["cell_family"], "all_hex")
        self.assertEqual(rows[-3]["cell_family"], "hybrid_hex8_prism6")
        self.assertEqual(rows[-3]["fluent_min_oq"], 0.231594)
        self.assertEqual(rows[-2]["fluent_min_oq"], 0.707626)
        self.assertEqual(rows[-2]["fluent_max_skewness"], 0.5)
        self.assertEqual(rows[-1]["openfoam_max_non_ortho_deg"], 27.4)
        self.assertEqual(rows[-1]["openfoam_min_cell_volume_m3"], 8.2e-11)

        out = self.work / "reports"
        self.assertEqual(json.loads((out / "comparison.json").read_bytes()), result)
        md = (out / "comparison.md").read_text(encoding="utf8")
        self.assertIn(r"20% \| #2", md)
        self.assertIn("—", md)
        tex = (out / "comparison.tex").read_text(encoding="utf8")
        for token in (r"\begin{table*}", r"\toprule", r"\midrule", r"\bottomrule",
                      r"duct\_1", r"\&", r"20\%", r"\textbar{}", r"\#2"):
            self.assertIn(token, tex)
        for file in out.iterdir():
            self.assertEqual(list(scan_text(file.read_bytes())), [], file.name)
        with self.assertRaises(FileExistsError):
            build_comparison([self.work / "example.json"], out_dir=out)

    def test_all_public_schema_extractors_and_limited_statuses(self):
        report = build_comparison(sorted(EVIDENCE.glob("am*.json")))
        self.assertEqual(len(report["rows"]), 27)
        self.assertEqual({row["backend"] for row in report["rows"]}, {"gmsh", "fluent"})
        self.assertEqual(sum(row["status"] == "limited" for row in report["rows"]), 4)
        self.assertEqual(sum(row["evidence_schema"] == "am12-02-hx-benchmarks-evidence/v1"
                             and row["backend"] == "gmsh" for row in report["rows"]), 3)

    def test_rejects_unknown_schema_nonfinite_and_cross_backend_quality(self):
        path = self.work / "invalid.json"
        path.write_text('{"schema":"invented/v1"}', encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "schema"):
            build_comparison([path])
        fixture = json.loads(_write_fixture(path).read_bytes())
        fixture["metrics"] = {"max_skewness": float("nan")}
        path.write_text(json.dumps(fixture), encoding="utf-8")
        with self.assertRaises(ValueError):
            build_comparison([path])
        fixture["metrics"] = {"minimum_orthogonal_quality": 0.9}
        path.write_text(json.dumps(fixture), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "native quality"):
            build_comparison([path])

    def cli(self, *args):
        run = subprocess.run([sys.executable, "-B", "-X", "utf8", str(SCRIPTS / "auto_mesh_hx.py"),
                              *map(str, args)], capture_output=True, encoding="utf-8", timeout=60)
        self.assertEqual(run.returncode, 0, run.stderr)
        return json.loads(run.stdout)

    def test_cli_three_commands_write_portable_artifacts(self):
        foam = self.work / "foam"
        report = self.cli("export-openfoam", "--preset", "BASE", "--layers", "4", "--out-dir", foam)
        self.assertEqual(report["schema"], "am14-openfoam-case/v1")
        self.assertTrue((foam / "system" / "snappyHexMeshDict").is_file())
        adapter = self.work / "adapter"
        report = self.cli("fluent-adapter", "--version", "V222", "--interface", "pyfluent_grpc",
                          "--out-dir", adapter)
        self.assertEqual(report["verification_status"], "unverified_adapter_candidate")
        artifact = adapter / report["artifact_name"]
        self.assertEqual(artifact.read_text(encoding="utf-8"), report["artifact_content"])
        self.assertEqual(json.loads((adapter / "adapter.json").read_bytes()), report)
        output = self.work / "comparison"
        evidence = _write_fixture(self.work / "synthetic.json")
        result = self.cli("compare", "--evidence", evidence, "--out-dir", output)
        self.assertEqual(result["rows"][0]["evidence_sha256"], hashlib.sha256(evidence.read_bytes()).hexdigest())
        for directory in (foam, adapter, output):
            for artifact in directory.rglob("*"):
                if artifact.is_file():
                    self.assertEqual(list(scan_text(artifact.read_bytes())), [], artifact.name)


if __name__ == "__main__":
    unittest.main()
