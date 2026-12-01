import sys
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'auto-meshing/scripts'))
from construct_native_affine_shell import affine, closed, DEPTHS

def test_affine_offsets_preserve_origin_and_join_corner_lineages():
    origins = np.array([[0., 0., 0.], [40., 10., 10.], [12., 0., 4.], [12., 4., 0.]])
    before = origins.copy()
    previous = before.copy()
    for d, h in zip(DEPTHS, (.1, .12, .144)):
        moved = affine(origins, d)
        assert np.array_equal(moved[:, 0], origins[:, 0])
        assert np.allclose(moved[0, 1:], [d, d], atol=1e-14, rtol=0)
        assert np.allclose(moved[1, 1:], [10-d, 10-d], atol=1e-14, rtol=0)
        assert np.isclose(moved[2, 1]-previous[2, 1], h, atol=1e-14, rtol=0)
        assert np.isclose(moved[3, 2]-previous[3, 2], h, atol=1e-14, rtol=0)
        assert moved[2, 2] > d and moved[3, 1] > d
        previous = moved
    assert np.array_equal(origins, before)

def test_closed_cavity_rejects_missing_face_and_disconnected_shells():
    tetra = [(0, 2, 1), (0, 1, 3), (1, 2, 3), (2, 0, 3)]
    closed(tetra, cavity=True)
    with pytest.raises(ValueError):
        closed(tetra[:-1], cavity=True)
    with pytest.raises(ValueError):
        closed(tetra + [tuple(v+4 for v in f) for f in tetra], cavity=True)

def test_closed_cavity_rejects_inconsistent_winding():
    with pytest.raises(ValueError):
        closed([(0, 1, 2), (0, 1, 3), (1, 2, 3), (2, 0, 3)], cavity=True)
