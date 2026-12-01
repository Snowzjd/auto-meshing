"""Independent checks of the generated Fluent ASCII surface fixture."""

from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / 'auto-meshing' / 'scripts' / 'generate_surface_fixture.py'
MESH = 'duct_40x10x10mm_surface.msh'
CONTRACT = 'duct_40x10x10mm_surface.msh.json'
PLANES = {'inlet': (0, 0, (-1, 0, 0)), 'outlet': (0, .04, (1, 0, 0)),
          'wall_ymin': (1, 0, (0, -1, 0)), 'wall_ymax': (1, .01, (0, 1, 0)),
          'wall_zmin': (2, 0, (0, 0, -1)), 'wall_zmax': (2, .01, (0, 0, 1))}


def run(directory):
    return subprocess.run([sys.executable, str(SCRIPT), '--output-dir', str(directory)],
                          capture_output=True, text=True, check=False)


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def subtract(a, b):
    return tuple(x-y for x, y in zip(a, b))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


class SurfaceFixtureTests(unittest.TestCase):
    def test_geometry_zones_units_and_contract(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            result = run(root)
            self.assertEqual(result.returncode, 0, result.stderr)
            raw = (root / MESH).read_bytes()
            text = raw.decode('ascii')
            contract = json.loads((root / CONTRACT).read_text(encoding='ascii'))
            self.assertIn('(2 3)', text)
            self.assertNotRegex(text, r'(?m)^\(12\s')
            self.assertIn('(10 (0 1 8 0 3))', text)
            node_match = re.search(r'\(10 \(1 1 8 1 3\)\(\n(.*?)\n\)\)', text, re.S)
            self.assertIsNotNone(node_match)
            nodes = [tuple(map(float, row.split())) for row in node_match.group(1).splitlines()]
            self.assertEqual(len(nodes), 8)
            self.assertEqual(len(set(nodes)), 8)
            self.assertEqual(tuple(max(v[i] for v in nodes) for i in range(3)), (.04, .01, .01))
            self.assertEqual(tuple(min(v[i] for v in nodes) for i in range(3)), (0, 0, 0))
            zones = {int(zone, 16): name for zone, name in re.findall(r'\(45 \(([0-9a-f]+) wall ([a-z_]+)\)\(\)\)', text)}
            self.assertEqual(set(zones.values()), set(PLANES))
            self.assertEqual(len(zones), 6)
            sections = re.findall(r'\(13 \(([0-9a-f]+) ([0-9a-f]+) ([0-9a-f]+) 3 3\)\(\n(.*?)\n\)\)', text, re.S)
            self.assertEqual(len(sections), 6)
            self.assertIn('(13 (0 1 c 0))', text)
            edges, face_ids, areas, signed_volume = Counter(), set(), {}, 0
            for zone, first, last, body in sections:
                zone = int(zone, 16)
                name = zones[zone]
                first, last = int(first, 16), int(last, 16)
                self.assertEqual(last-first+1, 2)
                self.assertFalse(face_ids.intersection(range(first, last+1)))
                face_ids.update(range(first, last+1))
                rows = body.splitlines()
                self.assertEqual(len(rows), 2)
                area = 0
                for row in rows:
                    values = [int(item, 16) for item in row.split()]
                    self.assertEqual(values[3:], [0, 0])
                    indices = values[:3]
                    self.assertTrue(all(1 <= i <= 8 for i in indices))
                    a, b, c = (nodes[i-1] for i in indices)
                    axis, position, normal = PLANES[name]
                    self.assertTrue(all(v[axis] == position for v in (a, b, c)))
                    winding = cross(subtract(b, a), subtract(c, a))
                    self.assertGreater(dot(winding, normal), 0)
                    area += math.sqrt(dot(winding, winding))/2
                    signed_volume += dot(a, cross(b, c))/6
                    for u, v in ((indices[0], indices[1]), (indices[1], indices[2]), (indices[2], indices[0])):
                        edges[tuple(sorted((u, v)))] += 1
                areas[name] = area
                self.assertAlmostEqual(area, contract['boundary_areas'][name])
            self.assertEqual(face_ids, set(range(1, 13)))
            self.assertEqual(len(edges), 18)
            self.assertTrue(all(value == 2 for value in edges.values()))
            self.assertAlmostEqual(signed_volume, .000004)
            self.assertAlmostEqual(sum(areas.values()), .0018)
            self.assertEqual(contract['input_sha256'], hashlib.sha256(raw).hexdigest())
            self.assertEqual(contract['units'], {'length': 'm', 'area': 'm^2', 'volume': 'm^3'})
            self.assertEqual(set(contract['expected_boundary_names']), set(PLANES))
            self.assertEqual(contract['volume_cells'], 0)

    def test_determinism_and_collisions(self):
        with tempfile.TemporaryDirectory() as temp:
            first, second = Path(temp) / 'first', Path(temp) / 'second'
            for directory in (first, second):
                result = run(directory)
                self.assertEqual(result.returncode, 0, result.stderr)
            for name in (MESH, CONTRACT):
                self.assertEqual((first / name).read_bytes(), (second / name).read_bytes())
                with self.subTest(name=name), tempfile.TemporaryDirectory() as collision:
                    directory = Path(collision)
                    (directory / name).write_bytes(b'existing')
                    result = run(directory)
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn('already exists', result.stderr)
                    self.assertEqual((directory / name).read_bytes(), b'existing')
                    self.assertEqual({p.name for p in directory.iterdir()}, {name})


if __name__ == '__main__':
    unittest.main()
