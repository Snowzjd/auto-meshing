"""Geometry/topology helper tests; no synthetic fixture is used for acceptance."""
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'auto-meshing' / 'scripts'))
import am04_shell as shell


def geometry(length=31., width=7.5, height=12.5):
    # The pure helpers need only the measured geometric fields, not artifact refs.
    return dict(dimensions_mm=[length, width, height], bounds_mm=[0., 0., 0., length, width, height],
                planes={'inlet': [0, 0.], 'outlet': [0, length],
                        'wall_ymin': [1, 0.], 'wall_ymax': [1, width],
                        'wall_zmin': [2, 0.], 'wall_zmax': [2, height]})


@pytest.mark.parametrize('length', [31., 53.])
def test_affine_uses_separate_cross_section_spans_without_moving_x(length):
    g = geometry(length)
    p = np.array([[0., 0., 0.], [length, 7.5, 12.5], [.77 * length, 1.1, 9.7]])
    before = p.copy()
    d = .364
    q = shell.affine(p, d, g)
    np.testing.assert_array_equal(q[:, 0], before[:, 0])
    np.testing.assert_allclose(q[:, 1], d + (1 - 2 * d / 7.5) * before[:, 1], rtol=0, atol=1e-14)
    np.testing.assert_allclose(q[:, 2], d + (1 - 2 * d / 12.5) * before[:, 2], rtol=0, atol=1e-14)
    assert q[2, 1] == pytest.approx(1.1 + d * (1 - 2 * 1.1 / 7.5))
    assert q[2, 2] == pytest.approx(9.7 + d * (1 - 2 * 9.7 / 12.5))
    assert not np.shares_memory(p, q)
    np.testing.assert_array_equal(p, before)


@pytest.mark.parametrize('l,w,h', [(31., 7.5, 12.5), (53., 12.5, 7.5)])
def test_each_wall_keeps_physical_incremental_layer_heights(l, w, h):
    g = geometry(l, w, h)
    p = np.array([[.3 * l, 0., .4 * h], [.3 * l, w, .4 * h],
                  [l, .2 * w, 0.], [0., .2 * w, h]])
    axes = [1, 1, 2, 2]
    previous = p
    for depth, increment in zip(shell.DEPTHS, (.100, .120, .144)):
        q = shell.affine(p, depth, g)
        movement = (q - previous)[np.arange(4), axes] * [1, -1, 1, -1]
        np.testing.assert_allclose(movement, increment, rtol=0, atol=1e-14)
        previous = q


def _box_mesh():
    xyz = np.array([[0, 0, 0], [0, 7.5, 0], [0, 0, 12.5], [0, 7.5, 12.5],
                    [31, 0, 0], [31, 7.5, 0], [31, 0, 12.5], [31, 7.5, 12.5],
                    [900, 900, 900]], dtype=float)
    faces = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 4, 6, 2], [1, 3, 7, 5],
             [0, 1, 5, 4], [2, 6, 7, 3]]
    return xyz, faces


def test_bounds_census_rejects_same_volume_swapped_width_and_height_and_wrong_length():
    xyz, faces = _box_mesh()
    boundary = {i: tuple(p) for i, p in enumerate(geometry()['planes'].values())}
    shell._bounds_census(xyz, faces, boundary, geometry())
    with pytest.raises(ValueError, match='bounds'):
        shell._bounds_census(xyz, faces, boundary, geometry(width=12.5, height=7.5))
    with pytest.raises(ValueError, match='bounds'):
        shell._bounds_census(xyz, faces, boundary, geometry(length=53.))


def test_bounds_census_rejects_wrong_face_plane_even_with_correct_global_bounds():
    xyz, faces = _box_mesh()
    # Deliberately classify the inlet as an outlet while retaining correct extents.
    with pytest.raises(ValueError, match='off its measured CAD plane'):
        shell._bounds_census(xyz, faces, {0: (0, 31.)}, geometry())


def test_wall_census_is_not_just_a_node_or_face_count_check():
    xyz, quads = _box_mesh()
    faces, cad, bases = [], {}, {}
    for name, (a, b, c, d) in zip(shell.WALLS, quads[2:]):
        i = len(faces)
        faces.extend([(a, b, c), (a, c, d)])
        bases[name] = range(i, i + 2)
        cad[name] = [(i + 1, faces[i]), (i + 2, faces[i + 1])]
    counts, _ = shell._wall_census(xyz, faces, bases, xyz, cad)
    assert counts == dict.fromkeys(shell.WALLS, 2)
    name = next(iter(shell.WALLS))
    a, b, c, d = quads[2]
    # Same rectangle, same four nodes, same two triangles by count, wrong diagonal.
    cad[name] = [(1, (a, b, d)), (2, (b, c, d))]
    with pytest.raises(ValueError, match='triangle multiset differs'):
        shell._wall_census(xyz, faces, bases, xyz, cad)


def test_geometry_content_hash_is_order_independent_and_not_volume_based():
    g = geometry()
    assert shell.geometry_digest(g) == shell.geometry_digest(dict(reversed(list(g.items()))))
    assert shell.geometry_digest(g) != shell.geometry_digest(geometry(width=12.5, height=7.5))
