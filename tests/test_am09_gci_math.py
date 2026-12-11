"""Analytic reference cases, failure boundaries, and report CLI tests."""

import csv
from copy import deepcopy
import io
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "auto-meshing" / "scripts"
SCRIPT = SCRIPTS / "am09_gci_math.py"
RUNS = REPO / "runs" / "am09-gci-20261206"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from am09_gci_math import calculate_gci, render_csv, render_latex, render_markdown


LEVELS = ("fine", "medium", "coarse")


def request(values=(10.03125, 10.125, 10.5), counts=(512, 64, 8), dimension=3, volume=None):
    grids = {}
    for index, (level, cells, value) in enumerate(zip(LEVELS, counts, values), 1):
        row = {"label": f"Mesh {index}", "cell_count": cells, "dimension": dimension,
               "mesh_sha256": f"{index:x}" * 64, "first_cell_height_m": 1e-6,
               "metrics": {"Nu_avg": value}}
        if volume is not None:
            row["domain_volume_m3"] = volume
        grids[level] = row
    return {"schema": "am09-gci-request/v1", "metric_origin": "synthetic_verification_only", "grids": grids}


class CelikMathTests(unittest.TestCase):
    def test_equal_refinement_power_law_reference(self):
        case = request()
        result = calculate_gci(case)
        self.assertEqual(result["status"], "pass")
        self.assertEqual(result["schema"], "am09-gci-report/v1")
        self.assertEqual(result["metric_origin"], "synthetic_verification_only")
        self.assertEqual(result["equivalent_h_units"], "dimensionless")
        self.assertEqual((result["r21"], result["r32"]), (2.0, 2.0))
        self.assertAlmostEqual(result["grids"]["fine"]["equivalent_h"], 0.125, places=15)
        m = result["metrics"]["Nu_avg"]
        self.assertEqual(m["classification"], "monotonic_convergence")
        self.assertEqual(m["celik_branch"], "equal_refinement")
        self.assertAlmostEqual(m["apparent_order_p"], 2.0, places=13)
        self.assertLess(m["equation_residual"], 1e-10)
        self.assertAlmostEqual(m["richardson_extrapolated_21"], 10.0, places=13)
        self.assertAlmostEqual(m["relative_error_21"], 0.09375 / 10.03125, places=14)
        self.assertAlmostEqual(m["extrapolated_relative_error_21"], 0.03125 / 10.0, places=14)
        self.assertAlmostEqual(m["gci_fine_21"], 1.25*0.09375/10.03125/3, places=14)
        self.assertAlmostEqual(m["gci_medium_32"], 1.25*0.375/10.125/3, places=14)
        self.assertAlmostEqual(m["asymptotic_ratio"], 10.03125/10.125, places=13)

    def test_unequal_refinement_non_integer_power_and_negative_metric(self):
        counts = (900, 225, 100)
        h = [math.sqrt(100.0/n) for n in counts]
        expected_order = 2.3
        values = [-2.0 + 0.4*s**expected_order for s in h]
        result = calculate_gci(request(values, counts, dimension=2, volume=100.0))
        self.assertEqual(result["dimension"], 2)
        self.assertEqual(result["equivalent_h_units"], "m^(3/2)")
        a, b = result["r21"], result["r32"]
        self.assertAlmostEqual(a, 2.0)
        self.assertAlmostEqual(b, 1.5)
        m = result["metrics"]["Nu_avg"]
        self.assertAlmostEqual(m["apparent_order_p"], expected_order, places=12)
        self.assertAlmostEqual(m["richardson_extrapolated_21"], -2.0, places=13)
        self.assertGreater(m["gci_fine_21"], 0)
        e21, e32 = values[1]-values[0], values[2]-values[1]
        rhs = abs(math.log(abs(e32/e21)) + math.log((a**expected_order-1)/(b**expected_order-1))) / math.log(a)
        self.assertLess(abs(m["apparent_order_p"] - rhs), 1e-10)
        self.assertAlmostEqual(m["asymptotic_ratio"], m["gci_medium_32"]/a**expected_order/m["gci_fine_21"])

    def test_oscillation_at_unequal_refinement(self):
        p, a, b = 2.5, 2.0, 3.0
        e21 = 0.0625
        e32 = -e21 * a**p * (b**p + 1)/(a**p + 1)
        result = calculate_gci(request((10.0, 10.0+e21, 10.0+e21+e32), (216, 27, 1)))
        m = result["metrics"]["Nu_avg"]
        self.assertEqual(m["classification"], "oscillatory_convergence")
        self.assertAlmostEqual(m["apparent_order_p"], p, places=12)
        self.assertLess(m["equation_residual"], 1e-10)
        self.assertAlmostEqual(m["richardson_extrapolated_21"], 10.0 - e21/(a**p-1), places=13)

    def test_unique_negative_signed_branch_satisfies_literal_equation(self):
        result = calculate_gci(request((10.0, 11.0, 12.2), (216, 27, 1)))
        m = result["metrics"]["Nu_avg"]
        p, a, b = m["apparent_order_p"], result["r21"], result["r32"]
        self.assertEqual(m["classification"], "monotonic_convergence")
        self.assertEqual(m["celik_branch"], "negative")
        signed_rhs = math.log(1.2) + math.log(math.expm1(p*math.log(a))/math.expm1(p*math.log(b)))
        self.assertLess(signed_rhs, 0)
        self.assertLess(abs(p - abs(signed_rhs)/math.log(a)), 1e-10)

    def test_exact_zero_change_and_divergence_never_report_gci(self):
        examples = [((10.0, 11.0, 12.0), "divergent"),
                    ((10.0, 14.0, 13.0), "divergent"),
                    ((10.0, 10.0, 12.0), "exact_zero_change"),
                    ((10.0, 12.0, 12.0), "exact_zero_change"),
                    ((10.0, 10.0, 10.0), "exact_zero_change")]
        for values, classification in examples:
            with self.subTest(values=values):
                result = calculate_gci(request(values))
                m = result["metrics"]["Nu_avg"]
                self.assertEqual(result["status"], "inconclusive")
                self.assertEqual(m["classification"], classification)
                for key in ("apparent_order_p", "gci_fine_21", "gci_medium_32", "asymptotic_ratio"):
                    self.assertIsNone(m[key])

    def test_no_root_and_multiple_roots_are_inconclusive(self):
        # Independent reference: r21=2, r32=8. For positive k=4 the
        # literal equation has p about 0.202776 and 1.388484; k=2.5 has no root.
        examples = [((10, 11, 15), "ambiguous"),
                    ((10, 11, 13.5), "no positive"),
                    ((10, 11, 7), "ambiguous")]
        for values, reason in examples:
            with self.subTest(values=values):
                result = calculate_gci(request(values, (4096, 512, 1)))
                m = result["metrics"]["Nu_avg"]
                self.assertEqual(m["status"], "unresolved_order")
                self.assertIsNone(m["apparent_order_p"])
                self.assertIsNone(m["gci_fine_21"])
                self.assertIn(reason, " ".join(m["warnings"]))

    def test_zero_reference_and_extrapolate_denominators_are_null(self):
        zero_fine = calculate_gci(request((0.0, 1.0, 5.0)))["metrics"]["Nu_avg"]
        self.assertIsNone(zero_fine["gci_fine_21"])
        self.assertIsNotNone(zero_fine["gci_medium_32"])
        self.assertEqual(zero_fine["status"], "partial")
        zero_extrapolate = calculate_gci(request((1.0, 4.0, 16.0)))["metrics"]["Nu_avg"]
        self.assertAlmostEqual(zero_extrapolate["richardson_extrapolated_21"], 0.0, places=13)
        self.assertIsNone(zero_extrapolate["extrapolated_relative_error_21"])

    def test_low_ratios_and_non_asymptotic_warning(self):
        values = (0.01, 1.0, 3.0)
        result = calculate_gci(request(values, (17424, 14400, 10000), dimension=2))
        self.assertTrue(any("r21 is below" in w for w in result["warnings"]))
        self.assertTrue(any("r32 is below" in w for w in result["warnings"]))
        m = result["metrics"]["Nu_avg"]
        self.assertFalse(0.85 <= m["asymptotic_ratio"] <= 1.15)
        self.assertTrue(any("outside [0.85, 1.15]" in warning for warning in m["warnings"]))

    def test_array_input_normalizes_by_level_and_retains_binding(self):
        case = request(volume=2.0)
        link = {"triad_manifest_sha256": "a"*64, "observations_sha256": "b"*64,
                "mesh_files_verified": True}
        mapping = case["grids"]
        case["grids"] = [{**mapping[level], "level": level} for level in reversed(LEVELS)]
        case["binding"] = link
        result = calculate_gci(case)
        self.assertEqual(result["binding"], link)
        self.assertEqual(result["equivalent_h_units"], "m")
        self.assertEqual(result["grids"]["fine"]["label"], mapping["fine"]["label"])
        self.assertAlmostEqual(result["grids"]["fine"]["equivalent_h"], (2/512)**(1/3))

    def test_pairwise_height_drift_and_hash_and_count_rejections(self):
        base = request()
        fields = [
            ("medium", "first_cell_height_m", 1.010001e-6, "drift"),
            ("coarse", "mesh_sha256", "a"*63, "SHA-256"),
            ("coarse", "mesh_sha256", "1"*64, "distinct"),
            ("fine", "cell_count", 64, "fine > medium > coarse"),
            ("fine", "cell_count", 64.0, "positive integer"),
            ("coarse", "cell_count", True, "positive integer"),
            ("fine", "dimension", 2, "same"),
            ("fine", "domain_volume_m3", 1, "identical"),
            ("medium", "metrics", {"other": 1.0}, "same names"),
            ("medium", "metrics", {"Nu_avg": math.inf}, "finite"),
        ]
        for level, field, value, message in fields:
            with self.subTest(level=level, field=field, value=value):
                case = deepcopy(base)
                case["grids"][level][field] = value
                with self.assertRaisesRegex(ValueError, message):
                    calculate_gci(case)
        case = deepcopy(base)
        case["grids"]["medium"]["first_cell_height_m"] = 1.01e-6
        self.assertEqual(calculate_gci(case)["status"], "pass")
        case["grids"]["fine"]["first_cell_height_m"] = 0.995e-6
        case["grids"]["medium"]["first_cell_height_m"] = 1.005e-6
        with self.assertRaisesRegex(ValueError, "drift"):
            calculate_gci(case)

    def test_provenance_and_safety_factor_validated(self):
        case = request()
        for invalid in (None, "synthetic", True):
            case["metric_origin"] = invalid
            with self.assertRaisesRegex(ValueError, "metric_origin"):
                calculate_gci(case)
        case["metric_origin"] = "solver_verified"
        for invalid in (0, True, math.nan):
            case["safety_factor"] = invalid
            with self.assertRaisesRegex(ValueError, "safety_factor"):
                calculate_gci(case)
        case["safety_factor"] = 1.5
        self.assertEqual(calculate_gci(case)["metric_origin"], "solver_verified")


class ReportExportTests(unittest.TestCase):
    def test_writers_label_origin_units_and_escape_metric_name(self):
        case = request()
        name = "Nu_%&|avg"
        for row in case["grids"].values():
            row["metrics"][name] = row["metrics"].pop("Nu_avg")
        report = calculate_gci(case)
        md = render_markdown(report)
        tex = render_latex(report)
        csv_rows = list(csv.DictReader(io.StringIO(render_csv(report))))
        self.assertIn("Nu_%&amp;\\|avg", md)
        self.assertIn("synthetic_verification_only", md)
        self.assertIn(r"Nu\_\%\&|avg", tex)
        self.assertIn(r"\toprule", tex)
        self.assertIn(r"\bottomrule", tex)
        self.assertEqual(tex.count(r"\toprule"), 2)
        self.assertIn("Fine / medium / coarse cells: 512 / 64 / 8", tex)
        self.assertIn("synthetic_verification_only", tex)
        self.assertEqual(csv_rows[0]["Metric"], name)
        self.assertEqual(csv_rows[0]["Metric origin"], "synthetic_verification_only")
        self.assertAlmostEqual(float(csv_rows[0]["GCI fine21 (%)"]), 100*report["metrics"][name]["gci_fine_21"])

    def test_cli_all_outputs_negative_receipt_and_duplicate_path_rejection(self):
        RUNS.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="gci-cli-", dir=RUNS) as folder:
            section = Path(folder)
            source = section / "input.json"

            def invoke(*flags):
                return subprocess.run([sys.executable, "-B", "-X", "utf8", str(SCRIPT), str(source), *flags],
                                      capture_output=True, text=True, encoding="utf-8", timeout=30)

            paths = [section/f"table.{ext}" for ext in ("json", "md", "csv", "tex")]
            source.write_text(json.dumps(request()), encoding="utf-8")
            flags = [value for key, path in zip(("--out", "--md", "--csv", "--tex"), paths)
                     for value in (key, str(path))]
            result = invoke(*flags)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertTrue(all(path.is_file() for path in paths))
            self.assertEqual(json.loads(paths[0].read_text(encoding="utf-8"))["status"], "pass")
            self.assertIn("synthetic_verification_only", paths[1].read_text(encoding="utf-8"))
            self.assertIn("GCI fine21 (%)", paths[2].read_text(encoding="utf-8"))
            self.assertIn(r"\midrule", paths[3].read_text(encoding="utf-8"))
            conflict = invoke("--out", str(source))
            self.assertEqual(conflict.returncode, 2)
            self.assertIn("distinct", conflict.stderr)
            self.assertEqual(json.loads(source.read_text(encoding="utf-8"))["schema"], "am09-gci-request/v1")
            source.write_text(json.dumps(request((1.0, 3.0, 4.0))), encoding="utf-8")
            inconclusive = invoke("--out", str(paths[0]))
            self.assertEqual(inconclusive.returncode, 1, inconclusive.stderr)
            self.assertEqual(json.loads(paths[0].read_text(encoding="utf-8"))["status"], "inconclusive")
            source.write_text('{"schema":"am09-gci-request/v1","schema":"duplicate"}', encoding="utf-8")
            malformed = invoke()
            self.assertEqual(malformed.returncode, 2)
            self.assertIn("duplicate JSON field", malformed.stderr)


if __name__ == "__main__":
    unittest.main()
