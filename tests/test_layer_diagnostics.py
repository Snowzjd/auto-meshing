"""Synthetic checks for diagnostic-only lateral node merge recognition."""
import sys
import unittest
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'auto-meshing/scripts'))
from diagnose_layer_cells import merged_edge_cell


class LayerDiagnosticTests(unittest.TestCase):
    def geometry(self):
        xyz=np.array([(0,0,0),(.5,0,0),(1,0,0),(1,0,1),(0,0,1),
                      (.25,1,0),(1,1,0),(1,1,1),(0,1,1)],dtype=float)
        faces=[[0,1,2,3,4],[5,6,7,8],[0,1,5],[1,2,6,5],
               [2,3,7,6],[3,4,8,7],[4,0,5,8]]
        return xyz,faces,list(range(len(faces)))

    def test_one_edge_merge_has_measured_positive_heights(self):
        xyz,faces,cell=self.geometry(); result=merged_edge_cell(0,cell,faces,xyz,1,1)
        self.assertEqual(result['classification'],'lateral_edge_merge_topology_verified')
        self.assertEqual(result['merged_base_node_ids'],[1,2]); self.assertEqual(result['merged_cap_node_id'],6)
        self.assertEqual(result['normal_height_range_m'],[1.,1.]); self.assertEqual(result['merged_base_edge_length_m'],.5)

    def test_broken_topology_and_wrong_direction_are_unknown(self):
        xyz,faces,cell=self.geometry()
        self.assertIsNone(merged_edge_cell(0,cell[:-1],faces,xyz,1,1))
        self.assertIsNone(merged_edge_cell(0,cell,faces,xyz,1,-1))
        faces[3]=[1,3,6,5]
        self.assertIsNone(merged_edge_cell(0,cell,faces,xyz,1,1))


if __name__ == '__main__': unittest.main()
