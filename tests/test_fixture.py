"""Behavioral checks for the public geometry fixture; no Ansys required."""

from collections import Counter, defaultdict
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / "auto-meshing" / "scripts" / "generate_fixture.py"
STL_NAME = "duct_40x10x10mm.stl"
JSON_NAME = "duct_40x10x10mm.json"
NAMES = {"inlet", "outlet", "wall_ymin", "wall_ymax", "wall_zmin", "wall_zmax"}


def cross(a, b):
    return (a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0])


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def subtract(a, b):
    return tuple(x-y for x, y in zip(a, b))


def parse_stl(data):
    faces = defaultdict(list)
    name = None
    normal = None
    vertices = []
    for line in data.decode("ascii").splitlines():
        words = line.split()
        if words[0] == "solid":
            if name is not None or len(words) != 2 or words[1] in faces:
                raise ValueError("invalid or duplicate solid")
            name = words[1]
            faces[name]  # retain empty solids for validation
        elif words[0:2] == ["facet", "normal"]:
            normal = tuple(map(float, words[2:]))
            vertices = []
        elif words[0] == "vertex":
            vertices.append(tuple(map(float, words[1:])))
        elif words[0] == "endfacet":
            if name is None or normal is None or len(vertices) != 3:
                raise ValueError("invalid facet")
            faces[name].append((normal, tuple(vertices)))
        elif words[0] == "endsolid":
            if words[1:] != [name]:
                raise ValueError("mismatched solid")
            name = None
    if name is not None:
        raise ValueError("unclosed solid")
    return faces


def run_generator(directory):
    return subprocess.run([sys.executable, str(SCRIPT), "--output-dir", str(directory)],
                          capture_output=True, text=True, check=False)


class FixtureTests(unittest.TestCase):
    def test_geometry_and_contract(self):
        with tempfile.TemporaryDirectory() as temp:
            directory = Path(temp)
            result = run_generator(directory)
            self.assertEqual(result.returncode, 0, result.stderr)
            data = (directory / STL_NAME).read_bytes()
            contract = json.loads((directory / JSON_NAME).read_text(encoding="ascii"))
            faces = parse_stl(data)
            self.assertEqual(set(faces), NAMES)
            self.assertEqual(set(contract["expected_boundary_names"]), NAMES)
            self.assertEqual(len(contract["expected_boundary_names"]), 6)
            self.assertEqual(contract["input_file"], STL_NAME)
            self.assertEqual(contract["input_sha256"], hashlib.sha256(data).hexdigest())
            self.assertEqual(contract["units"], {"length": "mm", "area": "mm^2", "volume": "mm^3"})
            self.assertEqual(contract["dimensions"], {"x": 40, "y": 10, "z": 10})
            self.assertEqual(contract["bounds"], {"min": [0, 0, 0], "max": [40, 10, 10]})
            planes = {"inlet": (0, 0, (-1, 0, 0)), "outlet": (0, 40, (1, 0, 0)),
                      "wall_ymin": (1, 0, (0, -1, 0)), "wall_ymax": (1, 10, (0, 1, 0)),
                      "wall_zmin": (2, 0, (0, 0, -1)), "wall_zmax": (2, 10, (0, 0, 1))}
            edges = Counter()
            signed_volume = 0.0
            areas = {}
            for name, triangles in faces.items():
                self.assertEqual(len(triangles), 2)
                areas[name] = 0.0
                for normal, (a, b, c) in triangles:
                    axis, position, expected_normal = planes[name]
                    self.assertEqual(normal, expected_normal)
                    self.assertTrue(all(vertex[axis] == position for vertex in (a, b, c)))
                    winding = cross(subtract(b, a), subtract(c, a))
                    self.assertGreater(dot(winding, normal), 0)
                    centroid = tuple((a[i] + b[i] + c[i]) / 3 for i in range(3))
                    self.assertGreater(dot(winding, subtract(centroid, (20, 5, 5))), 0)
                    areas[name] += math.sqrt(dot(winding, winding)) / 2
                    signed_volume += dot(a, cross(b, c)) / 6
                    for u, v in ((a, b), (b, c), (c, a)):
                        edges[tuple(sorted((u, v)))] += 1
            self.assertTrue(all(count == 2 for count in edges.values()), edges)
            self.assertEqual(len(edges), 18)
            self.assertEqual(areas, {"inlet": 100, "outlet": 100, "wall_ymin": 400,
                                     "wall_ymax": 400, "wall_zmin": 400, "wall_zmax": 400})
            self.assertEqual(areas, contract["boundary_areas"])
            self.assertEqual(sum(areas.values()), contract["total_surface_area"])
            self.assertAlmostEqual(signed_volume, 4000)
            self.assertAlmostEqual(signed_volume, contract["enclosed_volume"])
            self.assertEqual(sum(map(len, faces.values())), contract["triangles"])

    def test_deterministic_bytes(self):
        with tempfile.TemporaryDirectory() as temp:
            first, second = Path(temp) / "a", Path(temp) / "b"
            for directory in (first, second):
                result = run_generator(directory)
                self.assertEqual(result.returncode, 0, result.stderr)
            for name in (STL_NAME, JSON_NAME):
                self.assertEqual((first / name).read_bytes(), (second / name).read_bytes())

    def test_either_collision_refuses_and_preserves_existing_files(self):
        for name in (STL_NAME, JSON_NAME):
            with self.subTest(name=name), tempfile.TemporaryDirectory() as temp:
                directory = Path(temp)
                (directory / name).write_bytes(b"do not overwrite")
                result = run_generator(directory)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("already exists", result.stderr)
                self.assertEqual((directory / name).read_bytes(), b"do not overwrite")
                self.assertEqual({p.name for p in directory.iterdir()}, {name})


if __name__ == "__main__":
    unittest.main()
