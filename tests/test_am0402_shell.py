"""Offline retained-shell replay with oriented, synthetic Fluent rings."""
import hashlib

import h5py
import numpy as np
import pytest

from test_am0402_layers import _fixture, _hdf
from am0402_interface import InvalidTopology, inspect_interface
from inspect_cht_mesh import SPECS
from inspect_fluent_mesh import UnsupportedMesh
import am0402_shell as shell


def _arrays(defect='first'):
    xyz, rows, types = _fixture(defect)
    xyz = np.asarray(xyz) * 1000
    regions = ['fluid'] * (len(types) - 2) + ['solid', 'solid']
    incident = [set() for _ in range(len(types)+1)]
    for group in rows.values():
        for ring, owners in group:
            for owner in owners:
                incident[owner].update(ring)
    centers = [xyz[sorted(ids)].mean(axis=0) if ids else None for ids in incident]
    rings, c0, c1, zones = [], [], [], []
    for zone_id, (name, group) in enumerate(rows.items(), 100):
        first = len(rings)+1
        for ring, owners in group:
            p = xyz[list(ring)]
            normal = np.cross(p[1]-p[0], p[2]-p[0])
            sign = normal @ (centers[owners[0]]-p.mean(axis=0))
            assert sign != 0
            rings.append([node+1 for node in (ring if sign > 0 else ring[::-1])])
            c0.append(owners[0])
            c1.append(owners[1] if len(owners) == 2 else 0)
        zones.append(dict(name=name, zone_id=zone_id, first=first, last=len(rings),
                          zone_type=SPECS.get(name, (2,))[0], face_type=0))
    return xyz, rings, c0, c1, types, regions, zones


def _indices(zones, name):
    zone = next(zone for zone in zones if zone['name'] == name)
    return range(zone['first']-1, zone['last'])


def _swap(rings, c0, c1, face):
    c0[face], c1[face] = c1[face], c0[face]
    rings[face].reverse()


@pytest.mark.parametrize('fluid_in_c0', [False, True])
def test_replays_solid_and_corrects_all_three_layers(fluid_in_c0):
    xyz, rings, c0, c1, types, regions, zones = arrays = _arrays()
    if fluid_in_c0:
        for face in _indices(zones, 'fluid_solid_interface'):
            _swap(rings, c0, c1, face)
    # Exercise reversal when a third cap originally points into the removed core.
    core = 25
    third = [i for i in _indices(zones, 'fluid_interior') if c1[i] == core]
    _swap(rings, c0, c1, third[0])
    result = shell.construct_shell(*arrays)
    assert result == shell.construct_shell(*arrays)
    assert result['status'] == 'open_cavity'
    assert result['cavity_ready'] is result['engineering_acceptance'] is False
    assert result['removed_source_fluid_cells'] == [core]
    maps = {k: {int(i): j for i, j in v.items()} for k, v in result['source_to_output'].items()}
    block = result['block']
    for kind, seq in [('node', 'xyz_mm'), ('face', 'faces'), ('cell', 'cells')]:
        assert sorted(maps[kind].values()) == list(range(1, len(block[seq])+1))
    for cell in (26, 27):
        target = maps['cell'][cell]
        assert block['cells'][target-1] == dict(region='solid', ctype=types[cell-1])
        source_incident = [i for i in range(len(rings)) if cell in (c0[i], c1[i])]
        assert block['cell_face_ids'][target-1] == [maps['face'][i+1] for i in source_incident]
        for i in source_incident:
            face = block['faces'][maps['face'][i+1]-1]
            assert face['ring'] == [maps['node'][node] for node in rings[i]]
            assert (face['c0'], face['c1']) == (maps['cell'].get(c0[i], 0), maps['cell'].get(c1[i], 0))
    for node in result['solid_protected_source_nodes']:
        assert block['xyz_mm'][maps['node'][node]-1] == xyz[node-1].tolist()
    assert len(result['chains']) == 8
    for chain in result['chains']:
        for vertex in chain['vertices']:
            assert vertex['before_mm'][0] == pytest.approx(.110)
            assert vertex['after_mm'] == pytest.approx([.100, .120, .144])
    front = result['front']
    assert len(front['caps']) == len(third) == 8
    for i in third:
        face = block['faces'][maps['face'][i+1]-1]
        assert face['c1'] == 0
        order = rings[i][::-1] if c0[i] == core else rings[i]
        assert face['ring'] == [maps['node'][node] for node in order]
    assert set(front['open_rims']) == {'inlet', 'outlet'}
    for name, x in [('inlet', 0), ('outlet', 40)]:
        assert len(set(front['open_rims'][name])) == 4
        assert all(block['xyz_mm'][i-1][0] == x for i in front['open_rims'][name])
    assert front['endcap_faces'] == [] and not front['fill_permitted']


@pytest.mark.parametrize('defect, reason', [
    ('duplicate', 'duplicate source face ring'), ('one_owner', 'invalid owners'),
    ('winding', 'wrong face winding'), ('missing_solid_face', 'Incomplete source face zone census'),
])
def test_rejects_invalid_source(defect, reason):
    _, rings, c0, c1, _, _, zones = arrays = _arrays()
    interface = list(_indices(zones, 'fluid_solid_interface'))
    if defect == 'duplicate':
        rings[interface[1]] = rings[interface[0]].copy()
    elif defect == 'one_owner':
        c1[interface[0]] = 0
    elif defect == 'winding':
        rings[next(iter(_indices(zones, 'fluid_interior')))].reverse()
    else:
        assert zones[-1]['name'] == 'solid_interior'
        zones.pop()
    with pytest.raises(shell.InvalidShell, match=reason):
        shell.construct_shell(*arrays)


def _native(tmp_path):
    path = _hdf(tmp_path / 'scaffold.msh.h5', 'first')
    xyz, rings, c0, c1, _, _, _ = _arrays()
    with h5py.File(path, 'r+') as h:
        h['settings/Solver'] = b'ANSYS_FLUENT_MESHING'
        m = h['meshes/1']
        topology = m['faces/zoneTopology']
        labels = {2: 'interior', 3: 'wall', 5: 'pressure-outlet', 10: 'velocity-inlet'}
        names = topology['name'][()].decode().split(';')
        threads = [h['settings/Thread Variables'][()]]
        threads.extend(f'(39 ({zone_id} {labels[kind]} {name}))'.encode()
                       for zone_id, kind, name in zip(topology['id'], topology['zoneType'], names))
        del h['settings/Thread Variables']
        h['settings/Thread Variables'] = b'\n'.join(threads)
        node_zones = m.create_group('nodes/zoneTopology')
        node_zones.attrs['nZones'] = 1
        node_zones['name'] = b'nodes'
        node_zones['id'], node_zones['minId'], node_zones['maxId'] = [1], [1], [len(xyz)]
        m['faces/nodes/1/nodes'][:] = [i for ring in rings for i in ring]
        m['faces/c0/1'][:] = c0
        m['faces/c1/1'][:] = c1
    return path


def test_native_binds_bytes_and_retains_mm_coordinates(tmp_path):
    path = _native(tmp_path)
    result = shell.construct_from_hdf(path)
    assert result['source']['artifact']['sha256'] == hashlib.sha256(path.read_bytes()).hexdigest()
    assert result['source']['artifact']['format'] == 'fluent_v221_meshing_hdf_mm'
    assert result['block']['xyz_mm'][0] == [0., 0., 0.]
    assert result['status'] == 'open_cavity'


def test_native_rejects_conflicting_interface_thread(tmp_path):
    path = _native(tmp_path)
    assert inspect_interface(path)['passed']
    with h5py.File(path, 'r+') as h:
        threads = h['settings/Thread Variables'][()]
        old = b' wall fluid_solid_interface)'
        assert threads.count(old) == 1
        del h['settings/Thread Variables']
        h['settings/Thread Variables'] = threads.replace(old, b' pressure-outlet fluid_solid_interface)')
    with pytest.raises(InvalidTopology, match='Face thread metadata mismatch: fluid_solid_interface'):
        shell.construct_from_hdf(path)


def test_native_rejects_source_changed_during_construction(tmp_path, monkeypatch):
    path = _native(tmp_path)
    real_construct = shell._construct

    def changed(*args):
        result = real_construct(*args)
        with path.open('ab') as stream:
            stream.write(b'changed')
        return result

    monkeypatch.setattr(shell, '_construct', changed)
    with pytest.raises(UnsupportedMesh, match='changed during inspection'):
        shell.construct_from_hdf(path)


@pytest.mark.parametrize('defect, reason', [
    ('protected', 'touches a solid or interface node'), ('corner', 'Conflicting layer path'),
])
def test_recovery_rejects_inconsistent_handoff(defect, reason, monkeypatch):
    # Inject an inconsistent inspector handoff to test the constructor's own
    # guard independently of the upstream topology checker's rejection.
    arrays = _arrays()
    xyz, faces, cells, _, zones, protected, *_ = shell._source_mesh(*arrays)
    real_inspect = shell._inspect_arrays

    def inconsistent(*args):
        report = real_inspect(*args)
        faces = report['walls']['fluid_zmin']['faces']
        a = list(faces[0]['vertices'].values())
        if defect == 'protected':
            a[0]['node_ids'][1] = min(protected)
        else:
            a[1]['node_ids'][1] = a[0]['node_ids'][1]
        return report

    monkeypatch.setattr(shell, '_inspect_arrays', inconsistent)
    with pytest.raises(shell.InvalidShell, match=reason):
        shell._recover(xyz, faces, cells, zones, protected)
