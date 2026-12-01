"""Independent geometry, topology and output-safety checks for CHT fixture."""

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

SCRIPT = Path(__file__).resolve().parents[1] / 'auto-meshing' / 'scripts' / 'generate_cht_fixture.py'
MESH = 'cht_40x10x10_40x2x10mm_surface.msh'
CONTRACT = MESH + '.json'
INTERFACE = 'fluid_solid_interface'
FLUID = {'inlet', 'outlet', 'fluid_ymax', 'fluid_zmin', 'fluid_zmax', INTERFACE}
SOLID = {'solid_xmin', 'solid_xmax', 'solid_ymin', 'solid_zmin', 'solid_zmax', INTERFACE}
PLANES = {
    'inlet': (0, 0, (-1, 0, 0)), 'outlet': (0, .04, (1, 0, 0)),
    'fluid_ymax': (1, .01, (0, 1, 0)), 'fluid_zmin': (2, 0, (0, 0, -1)),
    'fluid_zmax': (2, .01, (0, 0, 1)), 'solid_xmin': (0, 0, (-1, 0, 0)),
    'solid_xmax': (0, .04, (1, 0, 0)), 'solid_ymin': (1, -.002, (0, -1, 0)),
    'solid_zmin': (2, 0, (0, 0, -1)), 'solid_zmax': (2, .01, (0, 0, 1)),
    INTERFACE: (1, 0, (0, -1, 0)),
}
AREAS = {'inlet': .0001, 'outlet': .0001, 'fluid_ymax': .0004,
         'fluid_zmin': .0004, 'fluid_zmax': .0004, 'solid_xmin': .00002,
         'solid_xmax': .00002, 'solid_ymin': .0004, 'solid_zmin': .00008,
         'solid_zmax': .00008, INTERFACE: .0004}


def run(directory):
    return subprocess.run([sys.executable, str(SCRIPT), '--output-dir', str(directory)],
                          capture_output=True, text=True, check=False)


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def edge_counts(faces):
    edges, oriented = Counter(), Counter()
    for a, b, c in faces:
        for u, v in ((a, b), (b, c), (c, a)):
            edges[tuple(sorted((u, v)))] += 1
            oriented[(u, v)] += 1
    return edges, oriented


class ChtFixtureTests(unittest.TestCase):
    def test_mesh_topology_orientation_and_contract(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            result = run(root)
            self.assertEqual(result.returncode, 0, result.stderr)
            raw = (root / MESH).read_bytes()
            text = raw.decode('ascii')
            contract = json.loads((root / CONTRACT).read_text(encoding='ascii'))
            self.assertIn('(2 3)', text)
            self.assertNotRegex(text, r'(?m)^\(12\s')
            self.assertIn('(10 (0 1 c 0 3))', text)
            match = re.search(r'\(10 \(1 1 c 1 3\)\(\n(.*?)\n\)\)', text, re.S)
            self.assertIsNotNone(match)
            nodes = [tuple(map(float, row.split())) for row in match.group(1).splitlines()]
            self.assertEqual(len(nodes), 12)
            self.assertEqual(len(set(nodes)), 12)
            self.assertEqual(set(nodes), {(x, y, z) for x in (0, .04) for y in (-.002, 0, .01) for z in (0, .01)})
            zones = {int(z, 10): name for z, name in re.findall(r'\(45 \(([0-9]+) wall ([a-z_]+)\)\(\)\)', text)}
            self.assertEqual(len(zones), 11)
            self.assertEqual({z: zones[z] for z in (10, 11, 12)},
                             {10: 'solid_zmin', 11: 'solid_zmax', 12: INTERFACE})
            self.assertEqual(set(zones.values()), set(PLANES))
            sections = re.findall(r'\(13 \(([0-9a-f]+) ([0-9a-f]+) ([0-9a-f]+) 3 3\)\(\n(.*?)\n\)\)', text, re.S)
            self.assertIn('(13 (0 1 16 0))', text)
            self.assertEqual(len(sections), 11)
            face_ids, faces_by_zone = set(), {}
            for zone, first, last, body in sections:
                name = zones[int(zone, 16)]
                self.assertNotIn(name, faces_by_zone)
                first, last = int(first, 16), int(last, 16)
                self.assertEqual(last-first+1, 2)
                self.assertFalse(face_ids.intersection(range(first, last+1)))
                face_ids.update(range(first, last+1))
                rows = body.splitlines()
                self.assertEqual(len(rows), 2)
                faces_by_zone[name], area = [], 0
                for row in rows:
                    values = [int(item, 16) for item in row.split()]
                    self.assertEqual(len(values), 5)
                    self.assertEqual(values[3:], [0, 0])
                    face = tuple(values[:3])
                    self.assertEqual(len(set(face)), 3)
                    self.assertTrue(all(1 <= i <= len(nodes) for i in face))
                    a, b, c = (nodes[i-1] for i in face)
                    axis, position, normal = PLANES[name]
                    self.assertTrue(all(p[axis] == position for p in (a, b, c)))
                    winding = cross(sub(b, a), sub(c, a))
                    self.assertGreater(dot(winding, normal), 0)
                    area += math.sqrt(dot(winding, winding)) / 2
                    faces_by_zone[name].append(face)
                self.assertAlmostEqual(area, AREAS[name], places=12)
                self.assertAlmostEqual(area, contract['boundary_areas'][name], places=12)
            self.assertEqual(face_ids, set(range(1, 23)))
            self.assertEqual(set(faces_by_zone), set(PLANES))
            all_faces = [f for faces in faces_by_zone.values() for f in faces]
            self.assertEqual(len({tuple(sorted(f)) for f in all_faces}), 22)
            edges, _ = edge_counts(all_faces)
            self.assertEqual(Counter(edges.values()), {2: 27, 3: 4})
            for (u, v), count in edges.items():
                if count == 3:
                    self.assertEqual(nodes[u-1][1], 0)
                    self.assertEqual(nodes[v-1][1], 0)
            for region, names, volume in [('fluid', FLUID, 4e-6), ('solid', SOLID, 8e-7),
                                          ('union', (FLUID | SOLID) - {INTERFACE}, 4.8e-6)]:
                with self.subTest(region=region):
                    faces = [tuple(reversed(f)) if region == 'solid' and name == INTERFACE else f
                             for name in names for f in faces_by_zone[name]]
                    edges, oriented = edge_counts(faces)
                    self.assertTrue(all(count == 2 for count in edges.values()))
                    for (u, v), count in oriented.items():
                        self.assertEqual(count, oriented[(v, u)])
                    signed_volume = sum(dot(nodes[a-1], cross(nodes[b-1], nodes[c-1])) / 6
                                        for a, b, c in faces)
                    self.assertAlmostEqual(signed_volume, volume, places=12)
            self.assertEqual(contract['input_sha256'], hashlib.sha256(raw).hexdigest())
            self.assertEqual(contract['input_file'], MESH)
            self.assertEqual(contract['units'], {'length': 'm', 'area': 'm^2', 'volume': 'm^3'})
            self.assertEqual(set(contract['expected_boundary_names']), set(PLANES))
            self.assertEqual(contract['regions']['fluid']['bounds'], {'min': [0, 0, 0], 'max': [.04, .01, .01]})
            self.assertEqual(contract['regions']['solid']['bounds'], {'min': [0, -.002, 0], 'max': [.04, 0, .01]})
            self.assertEqual(contract['regions']['fluid']['volume'], 4e-6)
            self.assertEqual(contract['regions']['solid']['volume'], 8e-7)
            self.assertEqual(set(contract['interface']['incident_regions']), {'fluid', 'solid'})
            self.assertEqual(contract['interface']['zone'], INTERFACE)
            self.assertEqual(contract['interface']['triangles'], 2)
            self.assertAlmostEqual(contract['union_exterior_area'], sum(AREAS.values()) - AREAS[INTERFACE])
            self.assertAlmostEqual(contract['unique_surface_area'], sum(AREAS.values()))
            self.assertEqual((contract['nodes'], contract['triangles'], contract['volume_cells']), (12, 22, 0))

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
