import sys
from pathlib import Path
import pytest
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'auto-meshing/scripts'))
from repair_native_duct_offsets import topology_step, add_constraint, coverage

WEDGE = [[0, 1, 2], [3, 5, 4], [0, 3, 4, 1], [1, 4, 5, 2], [2, 5, 3, 0]]

def test_topological_construction_has_unique_node_lineage():
    cap, mapping = topology_step(0, range(5), WEDGE)
    assert cap == 1 and mapping == {0: 3, 1: 4, 2: 5}
    assert topology_step(1, range(5), WEDGE) == (0, {3: 0, 4: 1, 5: 2})

def test_broken_cross_edge_connectivity_is_rejected():
    broken = [x[:] for x in WEDGE]
    broken[2] = [0, 4, 3, 1]
    with pytest.raises(ValueError):
        topology_step(0, range(5), broken)

def test_collapsed_side_is_rejected():
    broken = [x[:] for x in WEDGE]
    broken[2] = [0, 3, 1]
    with pytest.raises(ValueError):
        topology_step(0, range(5), broken)

def test_corner_constraints_keep_both_wall_equations():
    c = {}
    add_constraint(c, 7, 1, .22)
    add_constraint(c, 7, 2, 9.78)
    assert c == {(7, 1): .22, (7, 2): 9.78}
    with pytest.raises(ValueError):
        add_constraint(c, 7, 1, .364)

def test_native_coverage_failure_cannot_be_truthy_dict_pass():
    class Native:
        @staticmethod
        def wall_coverage(a, b):
            assert a == {'original': 1} and b == {'final': 1}
            return {'passed': False}
    with pytest.raises(ValueError):
        coverage(Native, {'wall_nodes_id_xyz_mm': {'original': 1}},
                 {'wall_nodes_id_xyz_mm': {'final': 1}})
