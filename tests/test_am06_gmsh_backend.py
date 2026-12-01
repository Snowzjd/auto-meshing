"""Behavior tests for the AM-06 independent Gmsh 4.15.2 backend."""

import importlib.util
import json
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPTS_DIR = Path(__file__).resolve().parents[1] / "auto-meshing" / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from am06_gmsh_inspector import (  # noqa: E402
    HEX8_FACES,
    _hex8_min_corner_det,
    _poly_signed_volume,
    _same_cyclic_orientation,
    inspect_mesh,
)
from am06_gmsh_producer import (  # noqa: E402
    SUPPORTED_CASES,
    UNSUPPORTED_CASES,
    case_contract,
    produce,
)
from am06_runner import run_gmsh_case  # noqa: E402

HAS_GMSH = importlib.util.find_spec("gmsh") is not None


class Am06GmshUnitTests(unittest.TestCase):
    def test_case_contracts_and_unsupported_scope(self):
        self.assertEqual(SUPPORTED_CASES, ("BASE", "C00", "C01", "CHT", "F03", "F02"))
        self.assertIn("F01", UNSUPPORTED_CASES)
        cht = case_contract("CHT")
        self.assertEqual(cht["regions"], ["fluid", "solid"])
        self.assertEqual(cht["interfaces"], {"interface_fluid_solid": ["fluid", "solid"]})
        self.assertEqual(set(cht["layer_walls"]), {"fluid_outer_wall", "interface_fluid_solid"})
        with self.assertRaises(ValueError):
            case_contract("F01")

    def test_runner_reports_unsupported_case_without_fabricating_pass(self):
        with tempfile.TemporaryDirectory() as tmp:
            res = run_gmsh_case("F01", Path(tmp) / "F01")
        self.assertEqual(res["phase"], "unsupported")
        self.assertIn("bifurcation", res["reason"].lower())

    def test_producer_rejects_existing_output_directory(self):
        with tempfile.TemporaryDirectory() as tmp:
            existing = Path(tmp) / "BASE"
            existing.mkdir()
            with self.assertRaises(FileExistsError):
                produce("BASE", existing)

    def test_hex8_signed_volume_and_orientation_math(self):
        unit_cube = {
            0: (0.0, 0.0, 0.0),
            1: (1.0, 0.0, 0.0),
            2: (1.0, 1.0, 0.0),
            3: (0.0, 1.0, 0.0),
            4: (0.0, 0.0, 1.0),
            5: (1.0, 0.0, 1.0),
            6: (1.0, 1.0, 1.0),
            7: (0.0, 1.0, 1.0),
        }
        nodes = list(range(8))
        self.assertAlmostEqual(_poly_signed_volume(unit_cube, nodes, HEX8_FACES), 1.0, places=12)
        self.assertAlmostEqual(_hex8_min_corner_det(unit_cube, nodes), 1.0, places=12)

        # Inverted hex8 (swap bottom and top planes) must produce negative volume & det
        inverted = [4, 5, 6, 7, 0, 1, 2, 3]
        self.assertAlmostEqual(_poly_signed_volume(unit_cube, inverted, HEX8_FACES), -1.0, places=12)
        self.assertLess(_hex8_min_corner_det(unit_cube, inverted), 0.0)

        self.assertIs(_same_cyclic_orientation((1, 2, 3, 4), (2, 3, 4, 1)), True)
        self.assertIs(_same_cyclic_orientation((1, 2, 3, 4), (4, 3, 2, 1)), False)
        self.assertIsNone(_same_cyclic_orientation((1, 2, 3, 4), (1, 2, 3, 5)))


@unittest.skipUnless(HAS_GMSH, "gmsh Python package not installed in active interpreter")
class Am06GmshLiveTests(unittest.TestCase):
    def test_live_base_produce_reopen_and_tamper_rejection(self):
        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp) / "BASE"
            manifest = produce("BASE", out_dir)
            self.assertEqual(manifest["format"], "gmsh-msh-4.1")
            inspection = inspect_mesh(out_dir / "producer-manifest.json")
            self.assertTrue(inspection["live_accepted"])
            self.assertEqual(inspection["cell_family_summary"], {"fluid": {"hex8": 19360}})
            self.assertEqual(inspection["layers"]["duct_wall"]["violated_faces"], 0)
            self.assertGreaterEqual(inspection["minSJ"], 0.99)

            # Tamper with saved_sha256 in manifest: independent reopen gate must reject!
            mpath = out_dir / "producer-manifest.json"
            tampered = json.loads(mpath.read_text(encoding="utf-8"))
            tampered["saved_sha256"] = "0" * 64
            mpath.write_text(json.dumps(tampered), encoding="utf-8")
            rejected = inspect_mesh(mpath)
            self.assertFalse(rejected["live_accepted"])
            self.assertEqual(rejected["contract_evaluation"]["gates"]["reopen"]["status"], "fail")

    def test_live_cht_conformal_interface_and_layers(self):
        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp) / "CHT"
            produce("CHT", out_dir)
            inspection = inspect_mesh(out_dir / "producer-manifest.json")
            self.assertTrue(inspection["live_accepted"])
            iface = inspection["interfaces"]["interface_fluid_solid"]
            self.assertTrue(iface["perfect_pairing"])
            self.assertTrue(iface["opposite_orientation"])
            self.assertEqual(iface["paired_face_count"], 880)
            self.assertEqual(inspection["layers"]["interface_fluid_solid"]["violated_faces"], 0)


if __name__ == "__main__":
    unittest.main()
