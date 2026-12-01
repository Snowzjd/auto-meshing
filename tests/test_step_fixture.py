"""Contract and topology checks for the dependency-free STEP generator."""

from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / "auto-meshing" / "scripts" / "generate_step_fixture.py"
STEP = "duct_40x10x10mm.step"
CONTRACT = "duct_40x10x10mm.step.json"
NAMES = {"inlet", "outlet", "wall_ymin", "wall_ymax", "wall_zmin", "wall_zmax"}


def generate(path):
    return subprocess.run([sys.executable, str(SCRIPT), "--output-dir", str(path)],
                          capture_output=True, text=True, check=False)


class StepFixtureTests(unittest.TestCase):
    def test_step_topology_and_contract(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            result = generate(root)
            self.assertEqual(result.returncode, 0, result.stderr)
            content = (root / STEP).read_bytes()
            text = content.decode("ascii")
            contract = json.loads((root / CONTRACT).read_text(encoding="ascii"))
            self.assertTrue(text.startswith("ISO-10303-21;"))
            self.assertTrue(text.endswith("END-ISO-10303-21;\n"))
            self.assertIn("FILE_SCHEMA(('CONFIG_CONTROL_DESIGN'))", text)
            entities = dict(re.findall(r"^(#\d+)=(.*);$", text, re.MULTILINE))
            self.assertTrue(entities)
            for value in entities.values():
                self.assertTrue(all(ref in entities for ref in re.findall(r"#\d+", value)), value)
            faces = [value for value in entities.values() if value.startswith("ADVANCED_FACE(")]
            names = [re.match(r"ADVANCED_FACE\('([^']+)'", face).group(1) for face in faces]
            self.assertEqual(len(names), 6)
            self.assertEqual(set(names), NAMES)
            self.assertEqual(set(contract["expected_boundary_names"]), NAMES)
            self.assertEqual(contract["input_file"], STEP)
            self.assertEqual(contract["input_sha256"], hashlib.sha256(content).hexdigest())
            self.assertEqual(contract["dimensions"], {"x": 40, "y": 10, "z": 10})
            self.assertEqual(contract["units"], {"length": "mm", "area": "mm^2", "volume": "mm^3"})
            self.assertEqual(contract["total_surface_area"], 1800)
            self.assertEqual(contract["enclosed_volume"], 4000)
            self.assertIn("SI_UNIT(.MILLI.,.METRE.)", text)
            self.assertEqual(sum(v.startswith("MANIFOLD_SOLID_BREP(") for v in entities.values()), 1)
            self.assertEqual(sum(v.startswith("CLOSED_SHELL(") for v in entities.values()), 1)
            loops = [v for v in entities.values() if v.startswith("EDGE_LOOP(")]
            self.assertEqual(len(loops), 6)
            orientations = defaultdict(list)
            for loop in loops:
                oriented_ids = re.findall(r"#\d+", loop)
                self.assertEqual(len(oriented_ids), 4)
                for oriented in oriented_ids:
                    match = re.fullmatch(r"ORIENTED_EDGE\('',\*,\*,(#\d+),(\.T\.|\.F\.)\)", entities[oriented])
                    self.assertIsNotNone(match)
                    edge, sense = match.groups()
                    self.assertTrue(entities[edge].startswith("EDGE_CURVE("))
                    orientations[edge].append(sense)
            self.assertEqual(len(orientations), 12)
            for senses in orientations.values():
                self.assertEqual(Counter(senses), Counter({".T.": 1, ".F.": 1}))

    def test_determinism_and_collisions(self):
        with tempfile.TemporaryDirectory() as temp:
            first, second = Path(temp) / "first", Path(temp) / "second"
            for directory in (first, second):
                result = generate(directory)
                self.assertEqual(result.returncode, 0, result.stderr)
            for name in (STEP, CONTRACT):
                self.assertEqual((first / name).read_bytes(), (second / name).read_bytes())
                with self.subTest(name=name), tempfile.TemporaryDirectory() as collision:
                    directory = Path(collision)
                    (directory / name).write_bytes(b"keep this")
                    result = generate(directory)
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn("already exists", result.stderr)
                    self.assertEqual((directory / name).read_bytes(), b"keep this")
                    self.assertEqual({p.name for p in directory.iterdir()}, {name})


if __name__ == "__main__":
    unittest.main()
