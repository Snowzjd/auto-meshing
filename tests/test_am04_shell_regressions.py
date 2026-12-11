"""Shell and lineage regressions; the small meshes are not acceptance evidence."""
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'auto-meshing' / 'scripts'))
import am04_geometry as gmod
import am04_lineage as lineage
import am04_shell as s


def test_balanced_ascii_round_trip_preserves_face_ids_cycles_and_owners(tmp_path):
    xyz = np.arange(30, dtype=float).reshape(-1, 3) * .001
    groups = {}
    for i, name in enumerate(reversed(s.ZONES)):
        v = (i, (i + 3) % 10, (i + 1) % 10)
        owners = (0, 0) if name in s.ENDS else (2, 1) if name == 'interior' else (1, 0)
        groups[name] = [(v, *owners, i + 1, 0)]
    groups['interior'].append(((6, 4, 3, 2), 1, 2, 11, 0))
    path = tmp_path / 'shell.msh'
    s.c.write_ascii(path, xyz, groups, 2)
    pts, faces, a, b, labels, counts = lineage._shell_ascii(path, 2)
    np.testing.assert_array_equal(pts, xyz)
    expected = [(tuple(u + 1 for u in v), c0, c1, name)
                for name, rows in groups.items() for v, c0, c1, _, _ in rows]
    assert dict(enumerate(zip(faces, a, b, labels), 1)) == dict(enumerate(expected, 1))
    assert counts == {name: len(rows) for name, rows in groups.items()}


def _duct(outlet_delta=0.):
    """In-memory native-loader fields: eight stacks, a core, and active triangles."""
    lo = np.array([2.**-49, -2.**-48, 2.**-50])
    hi = np.array([40. + outlet_delta, 7.5, 12.5])
    measured_hi = [np.nextafter(40., np.inf), 7.5, 12.5]
    geometry = dict(bounds_mm=[0., 0., 0., *measured_hi], dimensions_mm=measured_hi,
                    planes={name: [axis, 0. if sign < 0 else measured_hi[axis]]
                            for name, (axis, sign) in s.OUTSIDE.items()})
    v = np.array([[x, y, z] for x in (lo[0], hi[0]) for z in (lo[2], hi[2])
                  for y in (lo[1], hi[1])])
    quads = dict(zip(s.OUTSIDE, [(0, 2, 3, 1), (4, 5, 7, 6), (0, 4, 6, 2),
                                (1, 3, 7, 5), (0, 1, 5, 4), (2, 6, 7, 3)]))
    xyz = np.vstack([v, *(np.c_[v[:, 0], v[:, 1:] + np.where(v[:, 1:] == lo[1:], d, -d)]
                         for d in (.08, .17, .27))])
    cad = np.vstack([v, *(v[list(quads[name])].mean(axis=0) for name in s.ENDS)])
    faces, c0, c1, boundary, index, active = [], [], [], {}, {}, {}
    cells = [[] for _ in range(25)]
    bases = {name: [] for name in s.WALLS}
    rim = {frozenset(edge): name for name in s.ENDS for edge in s.r.edges(quads[name])}

    def face(cycle, cell, name=None):
        key = frozenset(cycle)
        if key not in index:
            f = index[key] = len(faces)
            faces.append(list(cycle))
            c0.append(cell)
            c1.append(-1)
            if name is not None:
                boundary[f] = s._plane(geometry, name)
        else:
            f = index[key]
            assert name is None and f not in boundary and c1[f] == -1
            assert lineage._same_cycle(tuple(cycle), tuple(reversed(faces[f])))
            c1[f] = cell
        cells[cell].append(f)
        return f

    fid = 1
    for name, (a, b, c, d) in quads.items():
        if name in s.ENDS:
            middle = 8 + list(s.ENDS).index(name)
            triangles = [(u, w, middle) for u, w in s.r.edges((a, b, c, d))]
            face(tuple(u + 24 for u in (d, c, b, a)), 24, name)
        else:
            triangles = [(a, b, c), (a, c, d)]
            for root in triangles:
                start = 3 * sum(map(len, bases.values()))
                for k in range(3):
                    cell = start + k
                    bottom = tuple(u + 8 * k for u in root)
                    top = tuple(u + 8 * (k + 1) for u in root)
                    f = face(bottom[::-1], cell, name if k == 0 else None)
                    if k == 0:
                        bases[name].append(f)
                    face(top, cell)
                    for u, w in s.r.edges(root):
                        face((u + 8*k, w + 8*k, w + 8*(k+1), u + 8*(k+1)),
                             cell, rim.get(frozenset((u, w))))
                face(top[::-1], 24)
        active[name] = [(fid + i, tri) for i, tri in enumerate(triangles)]
        fid += len(triangles)
    mesh = (xyz, [xyz], faces, cells, np.asarray(c0), np.asarray(c1), boundary,
            bases, np.array([6] * 24 + [4]))
    return mesh, cad, active, geometry


def test_construct_and_replay_use_connected_frame_with_cad_roundoff(tmp_path):
    mesh, cad, active, geometry = _duct()
    xyz, _, faces, cells, a, b, boundary, bases, types = mesh
    counts, by_xyz = s._wall_census(xyz, faces, bases, cad, active)
    digest = s.geometry_digest(geometry)
    meta = s._construct_mesh(mesh, cad, active, counts, by_xyz, tmp_path, geometry)
    assert meta['acceptance'] is False
    assert s.geometry_digest(geometry) == digest
    recovered = s.recover(faces, cells, a, b, boundary, bases, types, geometry)
    sx, nm, _, _, _, _, endmap, _ = lineage._replay_shell(
        tmp_path / 'shell.msh', tmp_path / 'lineage.npz', recovered, mesh, cad, active, by_xyz, geometry)

    lo, hi = xyz.min(axis=0), xyz.max(axis=0)
    assert np.all(lo != 0.)
    assert np.nextafter(hi[0], np.inf) == geometry['planes']['outlet'][1]
    np.testing.assert_array_equal(sx[[nm[u] - 1 for u in range(8)]], xyz[:8] * .001)
    np.testing.assert_array_equal(sx.min(axis=0), lo * .001)
    np.testing.assert_array_equal(sx.max(axis=0), hi * .001)
    first = s.DEPTHS[0]
    np.testing.assert_array_equal(sx[nm[8] - 1], np.r_[lo[0], lo[1:] + first] * .001)
    # Use the prescribed affine operation order, not the analytic high-side subtraction.
    d = s.DEPTHS[-1]
    span = hi[1:] - lo[1:]
    expected_high = lo[1:] + (d + (1 - 2 * d / span) * span)
    np.testing.assert_array_equal(sx[nm[31] - 1], np.r_[hi[0], expected_high] * .001)
    for u in range(8):
        assert endmap[u] == nm[u + 24]
    assert all(endmap[u] not in nm.values() for u in (8, 9))

    # A one-ULP edit to the transfer still violates exact descendant lineage.
    path = tmp_path / 'shell.msh'
    rows = path.read_text(encoding='ascii').splitlines()
    j = nm[8] - 1
    point = sx[j].copy()
    point[1] = np.nextafter(point[1], np.inf)
    rows[4 + j] = ' '.join(format(q, '.17g') for q in point)
    path.write_text('\n'.join(rows) + '\n', encoding='ascii')
    with pytest.raises(ValueError, match='exact native wall and affine descendant'):
        lineage._replay_shell(path, tmp_path / 'lineage.npz', recovered, mesh, cad, active, by_xyz, geometry)


def test_native_scaffold_outside_cad_dimensional_tolerance():
    mesh, cad, active, geometry = _duct(outlet_delta=2 * gmod.CAD_LENGTH_TOL_MM)
    with pytest.raises(ValueError, match='Connected mesh bounds disagree'):
        s._verified_frame(mesh, cad, active, geometry)


def test_surface_must_agree_with_scaffold_even_inside_cad_tolerance():
    mesh, cad, active, geometry = _duct()
    cad[cad[:, 0] == 40., 0] = np.nextafter(40., np.inf)
    with pytest.raises(ValueError, match='surface and scaffold connected native planes disagree'):
        s._verified_frame(mesh, cad, active, geometry)


def test_front_winding_is_relative_to_traced_owner():
    mesh, cad, active, geometry = _duct()
    frame = s._verified_frame(mesh, cad, active, geometry)
    xyz = s.affine(mesh[0][:8], s.DEPTHS[0], frame)
    name = 'wall_ymin'
    faces = [list(v) for _, v in active[name]]
    c0, c1 = [10, 11], [20, 21]
    fronts = [{name: [(0, 10), (1, 11)]}]
    s._check_fronts(xyz, faces, c0, fronts, frame)
    faces[0].reverse()
    with pytest.raises(ValueError, match='folded'):
        s._check_fronts(xyz, faces, c0, fronts, frame)
    c0[0], c1[0] = c1[0], c0[0]
    s._check_fronts(xyz, faces, c0, fronts, frame)


@pytest.mark.parametrize('source, raw, final_owner_is_c0, accepted', [
    ((2, 5, 9), (5, 9, 2), True, True),
    ((2, 5, 9), (2, 9, 5), True, False),
    ((2, 5, 9, 6), (9, 6, 2, 5), True, True),
    ((2, 5, 9, 6), (9, 5, 2, 6), False, True),
    ((2, 5, 9, 6), (9, 6, 2, 5), False, False),
    ((2, 5, 9, 6), (2, 9, 5, 6), True, False),
])
def test_final_face_keys_do_not_replace_owner_relative_cycles(source, raw, final_owner_is_c0, accepted):
    assert sorted(source) == sorted(raw)
    if accepted:
        lineage._check_final_cycle(source, raw, True, final_owner_is_c0, 17)
    else:
        with pytest.raises(ValueError, match='cyclic connectivity changed: source face 17'):
            lineage._check_final_cycle(source, raw, True, final_owner_is_c0, 17)


def test_geometry_file_boundary_propagates_provenance_rejection(tmp_path, monkeypatch):
    geometry = {}
    for name in ('cad', 'native_report'):
        path = tmp_path / name
        path.write_bytes(name.encode('ascii'))
        geometry[name] = s._reference(path)

    def reject(contract):
        assert contract is geometry
        raise ValueError('test provenance rejection')

    monkeypatch.setattr(gmod, 'verify_geometry_provenance', reject)
    with pytest.raises(ValueError, match='test provenance rejection'):
        s._geometry_files(geometry)
