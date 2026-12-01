import hashlib
from pathlib import Path
import sys

import h5py
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'auto-meshing' / 'scripts'))

from am0402_interface import (InvalidTopology, Mesh, _check_cell_signature, _rectangle, inspect_interface, main,
                              verify_preservation)
from inspect_cht_mesh import INTERFACE, SPECS


def write_mesh(path, *, renumber=False, split_nodes=False, reverse_face=False, wrong_thread=False,
               solver='ANSYS_FLUENT_MESHING', integer_dtype=np.int64, append_external_link=False):
    points, zone_faces = {}, {name: [] for name in (*SPECS, 'interior--fluid', 'interior--solid')}
    faces = {}
    for cell, (region, xmin, xmax, ymin, ymax) in enumerate((
        ('fluid', 0, 20, 0, 10), ('fluid', 20, 40, 0, 10),
        ('solid', 0, 20, -2, 0), ('solid', 20, 40, -2, 0),
    ), 1):
        prefix = region + '_'
        specs = (
            (0, xmin, -1, ('inlet' if region == 'fluid' else 'solid_xmin') if xmin == 0 else 'interior--' + region),
            (0, xmax, 1, ('outlet' if region == 'fluid' else 'solid_xmax') if xmax == 40 else 'interior--' + region),
            (1, ymin, -1, INTERFACE if region == 'fluid' else 'solid_ymin'),
            (1, ymax, 1, 'fluid_ymax' if region == 'fluid' else INTERFACE),
            (2, 0, -1, prefix + 'zmin'), (2, 10, 1, prefix + 'zmax'),
        )
        for axis, at, direction, name in specs:
            ranges = ((xmin, xmax), (ymin, ymax), (0, 10))
            ring = []
            for step, next_step in ((0, 0), (1, 0), (1, 1), (0, 1)):
                xyz = [None] * 3
                xyz[axis] = at
                xyz[(axis + 1) % 3] = ranges[(axis + 1) % 3][step]
                xyz[(axis + 2) % 3] = ranges[(axis + 2) % 3][next_step]
                key = (*xyz, 'solid') if split_nodes and region == 'solid' and xyz[1] == 0 else tuple(xyz)
                ring.append(points.setdefault(key, len(points) + 1))
            if direction > 0:
                ring.reverse()
            key = (name, tuple(sorted(ring)))
            if key in faces:
                faces[key][2] = cell
            else:
                faces[key] = [ring, cell, 0]
                zone_faces[name].append(faces[key])
    coordinate_rows = [key[:3] for key in points]
    if renumber:
        coordinate_rows.reverse()
    ordered = []
    spans = []
    for name, items in zone_faces.items():
        first = len(ordered) + 1
        for ring, owner0, owner1 in items:
            if renumber:
                ring = [len(points) + 1 - node for node in ring]
            if reverse_face and name == INTERFACE and not any(prev[0] == INTERFACE for prev in spans) and len(ordered) == first - 1:
                ring = ring[::-1]
            ordered.append((ring, owner0, owner1))
        spans.append((name, first, len(ordered)))

    def dataset(where, name, values, dtype=np.int64):
        return where.create_dataset(name, data=np.asarray(values, dtype=dtype))

    def section(where, name, values):
        where.attrs['nSections'] = 1
        child = dataset(where, name, values, integer_dtype)
        child.attrs.update(minId=1, maxId=len(values))

    def zones(where, rows):
        where.attrs['nZones'] = len(rows)
        where['name'] = ';'.join(row[0] for row in rows).encode()
        for index, key in enumerate(('id', 'minId', 'maxId'), 1):
            dataset(where, key, [row[index] for row in rows])

    with h5py.File(path, 'w') as handle:
        settings = handle.create_group('settings')
        settings['Version'] = b'22.1'
        settings['Solver'] = solver.encode()
        settings['Cortex Variables'] = b'(meshing-to-solver-scaling-factor 0.001)'
        mesh = handle.create_group('meshes/1')
        mesh.attrs.update(version=2, dimension=3, units=np.bytes_(b'mm'), nodeOffset=0,
                          faceOffset=0, cellOffset=0, nodeCount=len(points), faceCount=len(ordered), cellCount=4)
        coordinates = dataset(mesh, 'nodes/coords/1', coordinate_rows, float)
        coordinates.attrs.update(minId=1, maxId=len(points))
        zones(mesh.create_group('nodes/zoneTopology'), [('node', 100, 1, len(points))])
        cell_zone = mesh.create_group('cells/zoneTopology')
        zones(cell_zone, [('fluid', 101, 1, 2), ('solid', 102, 3, 4)])
        dataset(cell_zone, 'childZoneId', [0, 0])
        mesh.create_group('cells/ctype').attrs['nSections'] = 1
        mesh.create_group('cells/ctype/1').attrs.update(minId=1, maxId=4, elementType=4)
        section(mesh.create_group('faces/c0'), '1', [item[1] for item in ordered])
        section(mesh.create_group('faces/c1'), '1', [item[2] for item in ordered])
        mesh.create_group('faces/nodes').attrs['nSections'] = 1
        rings = mesh.create_group('faces/nodes/1')
        rings.attrs.update(minId=1, maxId=len(ordered))
        dataset(rings, 'nnodes', [len(item[0]) for item in ordered])
        dataset(rings, 'nodes', [node for item in ordered for node in item[0]])
        face_zone = mesh.create_group('faces/zoneTopology')
        zones(face_zone, [(name, zone, first, last) for zone, (name, first, last) in enumerate(spans, 200)])
        types = [SPECS[name][0] if name in SPECS else 2 for name, _, _ in spans]
        for key, values in dict(zoneType=types, faceType=[4]*len(spans), childZoneId=[0]*len(spans),
                                shadowZoneId=[0]*len(spans)).items():
            dataset(face_zone, key, values)
        threads = ['(39 (101 fluid fluid)(', '(39 (102 solid solid)(']
        face_types = {2: 'interior', 3: 'wall', 5: 'pressure-outlet', 10: 'velocity-inlet'}
        for zone, (name, _, _) in enumerate(spans, 200):
            kind = 'wall' if wrong_thread and name == 'inlet' else face_types[types[zone - 200]]
            threads.append(f'(39 ({zone} {kind} {name})(')
        settings['Thread Variables'] = '\n'.join(threads).encode()
        if append_external_link:
            mesh['escape'] = h5py.ExternalLink('missing.h5', '/')
    return path


def test_reads_actual_native_sections_and_volume(tmp_path):
    source = write_mesh(tmp_path / 'valid.msh.h5')
    result = inspect_interface(source)
    assert result['passed'], result.get('reason')
    assert result['source']['sha256'] == hashlib.sha256(source.read_bytes()).hexdigest()
    assert result['interface_boundary_node_ids'] and len(result['interface_boundary_node_ids']) == 6
    assert result['interfaces']['cross_region_faces'] == len(result['interface_faces']) == 2
    assert {tuple((face['c0'], face['c1'])) for face in result['interface_faces']} == {(1, 3), (2, 4)}
    assert result['surfaces'][INTERFACE]['area_m2'] == pytest.approx(4e-4)
    assert result['signed_cell_volumes']['fluid']['min_m3'] == pytest.approx(2e-6)
    assert result['signed_cell_volumes']['solid']['total_m3'] == pytest.approx(8e-7)
    assert main([str(source), '--out', str(tmp_path / 'output.json')]) == 0


@pytest.mark.parametrize(('kwargs', 'status', 'reason'), [
    ({'split_nodes': True}, 'failed', 'no_duplicate_interface_coordinates'),
    ({'reverse_face': True}, 'failed', 'wrong orientation'),
    ({'wrong_thread': True}, 'failed', 'Face thread metadata mismatch'),
    ({'solver': 'ANSYS_FLUENT'}, 'needs_review', 'Solver wall/shadow'),
    ({'integer_dtype': np.float64}, 'needs_review', 'Invalid integer encoding'),
    ({'append_external_link': True}, 'needs_review', 'non-hard HDF5 link'),
])
def test_rejects_bad_native_evidence(tmp_path, kwargs, status, reason):
    report = inspect_interface(write_mesh(tmp_path / 'bad.msh.h5', **kwargs))
    assert report['status'] == status, report
    assert reason in report['reason']


def test_rejects_counts_that_legacy_reader_would_truncate(tmp_path):
    source = write_mesh(tmp_path / 'fractional-count.msh.h5')
    with h5py.File(source, 'r+') as handle:
        handle['meshes/1'].attrs['dimension'] = 3.5
    report = inspect_interface(source)
    assert report['status'] == 'needs_review'
    assert 'Invalid integer attribute dimension' in report['reason']


def test_rejects_hex_mesh_mislabeled_as_tetrahedra(tmp_path):
    source = write_mesh(tmp_path / 'mislabelled.msh.h5')
    with h5py.File(source, 'r+') as handle:
        handle['meshes/1/cells/ctype/1'].attrs['elementType'] = 2
    for report in (inspect_interface(source), verify_preservation(source, source)):
        assert report['status'] == 'failed'
        assert 'encoded tetrahedron does not match incident face/node topology' in report['reason']


@pytest.mark.parametrize(('ctype', 'rings'), [
    (2, [(1, 2, 3), (1, 4, 2), (2, 4, 3), (3, 4, 1)]),
    (5, [(1, 2, 3, 4), (1, 5, 2), (2, 5, 3), (3, 5, 4), (4, 5, 1)]),
    (6, [(1, 2, 3), (4, 6, 5), (1, 4, 5, 2), (2, 5, 6, 3), (3, 6, 4, 1)]),
    (7, [(1, 2, 3, 4, 5), (6, 10, 9, 8, 7), (1, 6, 7, 2), (2, 7, 8, 3),
         (3, 8, 9, 4), (4, 9, 10, 5), (5, 10, 6, 1)]),
])
def test_accepts_valid_fixed_and_polygonal_cell_signatures(ctype, rings):
    _check_cell_signature(1, ctype, rings)


@pytest.mark.parametrize(('faces', 'reason'), [
    ([(1, 2, 3, 4), (3, 4, 1, 2)], 'duplicate face ring'),
    ([(1, 2, 3, 4), (5, 6, 7)], 'coincident projected coordinates'),
    ([(1, 2, 3)], 'does not lie on one rectangle side'),
    ([(1, 3, 4, 2, 8)], 'intersecting or overlapping'),
])
def test_rejects_invalid_planar_complex(faces, reason):
    projected = [(0, 0), (.01, 0), (.01, .04), (0, .04),
                 (0, 0), (.009, .002), (.002, .004), (.005, .04), (.006, .005)]
    xyz = np.array([(x, 0, z) for z, x in projected])
    count = len(faces)
    mesh = Mesh(xyz, [np.asarray(face[::-1]) for face in faces], np.full(count, 2), np.full(count, 1),
                np.array([4, 4]), ['fluid', 'solid'], [])
    with pytest.raises(InvalidTopology, match=reason):
        _rectangle(mesh, range(count), INTERFACE)


def test_preservation_requires_complete_digest_bound_mapping(tmp_path):
    source = write_mesh(tmp_path / 'source.msh.h5')
    target = write_mesh(tmp_path / 'renumbered.msh.h5', renumber=True)
    exact = verify_preservation(source, source)
    assert exact['passed'], exact.get('reason')
    rejected = verify_preservation(source, target)
    assert rejected['status'] == 'failed', rejected.get('reason')
    with h5py.File(source, 'r') as handle:
        mesh = handle['meshes/1']
        xyz = mesh['nodes/coords/1'][:]
        owners = tuple(mesh[f'faces/{name}/1'][:] for name in ('c0', 'c1'))
        solid_faces = np.flatnonzero((owners[0] >= 3) | (owners[1] >= 3)) + 1
    mapping = dict(schema='am0402.preservation-map.v1',
                   scaffold_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                   candidate_sha256=hashlib.sha256(target.read_bytes()).hexdigest(),
                   nodes={str(index): len(xyz) + 1 - index for index, point in enumerate(xyz, 1) if point[1] <= 0},
                   faces={str(face): int(face) for face in solid_faces},
                   solid_cells={'3': 3, '4': 4}, interface_fluid_cells={'1': 1, '2': 2})
    accepted = verify_preservation(source, target, mapping)
    assert accepted['passed'], accepted.get('reason')
    assert accepted['preserved_counts'] == dict(nodes=12, faces=11, solid_cells=2, interface_fluid_cells=2)
    mapping['faces'].pop(next(iter(mapping['faces'])))
    assert verify_preservation(source, target, mapping)['status'] == 'failed'
    mapping['candidate_sha256'] = '0' * 64
    assert verify_preservation(source, target, mapping)['status'] == 'needs_review'
