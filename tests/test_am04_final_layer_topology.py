"""Final-artifact tracing regressions with synthetic face and owner arrays."""
from collections import Counter
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'auto-meshing/scripts'))

from am04_geometry import SIDES, fresh_height_contract
from am04_inspect import _check_layer_node_maps, _layer_reports


def _layer_fixture(split_side):
    width = .010
    xyz = [(x, y, z) for d in (0., .000100, .000220, .000364) for x in (0., .04)
           for y, z in ((d, d), (width - d, d), (width - d, width - d), (d, width - d))]
    rows, lookup = [], {}

    def add(cycle, cell, name=None):
        key = tuple(sorted(cycle))
        if key in lookup:
            row = rows[lookup[key]]
            assert row[1] is None and name is None
            row[2].append(cell)
        else:
            lookup[key] = len(rows)
            rows.append((cycle, name, [cell]))

    cell = 0
    for i, name in enumerate(('wall_zmin', 'wall_ymax', 'wall_zmax', 'wall_ymin')):
        j = (i + 1) % 4
        for root in ((i, i + 4, j + 4), (i, j + 4, j)):
            for depth in range(3):
                base = [u + 8 * depth for u in root]
                cap = [u + 8 for u in base]
                add(base, cell, name if depth == 0 else None)
                add(cap, cell)
                for u, v in zip(base, base[1:] + base[:1]):
                    end = None
                    if u % 8 < 4 and v % 8 < 4:
                        end = 'inlet'
                    elif u % 8 >= 4 and v % 8 >= 4:
                        end = 'outlet'
                    add([u, v, v + 8, u + 8], cell, end)
                cell += 1
    core = cell
    for cycle, name, owners in rows:
        if name is None and len(owners) == 1:
            assert len(cycle) == 3
            owners.append(core)
    if split_side:
        cycle, name, owners = next(row for row in rows if row[1] is None and len(row[0]) == 4)
        second = owners.pop()
        owners.append(core + 1)
        rows.append((cycle[::-1], name, [second, core + 2]))

    ids, counts, c0, c1, boundaries = [], [], [], [], []
    for name in (None, *SIDES):
        first = len(counts) + 1
        for cycle, zone, owners in rows:
            if zone == name:
                counts.append(len(cycle))
                ids.extend(u + 1 for u in cycle)
                c0.append(owners[0] + 1)
                c1.append(owners[1] + 1 if len(owners) == 2 else 0)
        if name is None:
            last = len(counts)
        else:
            boundaries.append(dict(name=name, first=first, last=len(counts)))
    ncore = 3 if split_side else 1
    data = dict(xyz=np.asarray(xyz), ids=np.array(ids), c0=np.array(c0), c1=np.array(c1),
                ct=np.array([6] * core + [4] * ncore), nface=len(counts), ncell=core + ncore,
                interior_last=last, boundaries=boundaries)
    geometry = dict(planes={name: [axis, 40. if axis == 0 and end else 10. * end]
                            for name, (_, axis, end) in SIDES.items()})
    return data, np.r_[0, np.cumsum(counts)], geometry


@pytest.mark.parametrize('split_side', [False, True])
def test_two_copies_of_lateral_quad_cannot_replace_shared_face(split_side):
    data, offsets, geometry = _layer_fixture(split_side)
    walls, topology, passed = _layer_reports(data, offsets, 3, fresh_height_contract(), geometry)
    assert all(wall['height_contract']['all_faces_satisfied'] for wall in walls.values())
    assert topology['distinct_third_caps'] == topology['expected_third_caps'] == 8
    assert topology['distinct_wedges'] == topology['expected_wedges'] == 24
    assert passed is not split_side
    assert topology['violations'] == ({'nonconforming_layer_side': 1} if split_side else {})


@pytest.mark.parametrize('other,expected', [
    ([1, 3, 5, 7], {}),
    ([1, 2, 5, 7], {'noninjective_layer_node_map': 1}),
    ([1, 0, 5, 7], {'overlapping_layer_node_maps': 1}),
    ([1, 3, 2, 7], {'overlapping_layer_node_maps': 1}),
])
def test_distinct_roots_require_injective_disjoint_depth_maps(other, expected):
    violations = Counter()
    _check_layer_node_maps({0: [0, 2, 4, 6], 1: other}, 3, violations)
    assert dict(violations) == expected
