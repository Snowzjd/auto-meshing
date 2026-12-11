"""Behavior tests for conservative wall-normal prism identification."""
import hashlib
import sys
import tempfile
import unittest
from unittest.mock import patch
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'auto-meshing/scripts'))
from inspect_boundary_layers import (inspect_layers, prism_step, _height_contract_result,
                                     _prism_step_details, _validate_height_contract)
from test_mesh_inspector import fixture
from inspect_fluent_mesh import UnsupportedMesh


def stack():
    # Four square caps and three hexagonal-prism cells with heights 1, 1.5, 2.
    xyz=np.array([(x,y,z) for y in (0.,1.,2.5,4.5)
                  for x,z in ((0.,0.),(1.,0.),(1.,1.),(0.,1.))])
    faces=[[4*j+i for i in range(4)] for j in range(4)]
    cells=[]
    for j in range(3):
        sides=[]
        for i in range(4):
            k=(i+1)%4; sides.append(len(faces))
            faces.append([4*j+i,4*j+k,4*(j+1)+k,4*(j+1)+i])
        cells.append([j,j+1]+sides)
    return xyz,faces,cells


def walk(xyz,faces,cells,sign=1):
    base=0; heights=[]
    for cell in cells:
        cap,h,reason=prism_step(base,cell,faces,xyz,1,sign)
        if reason: return heights,reason
        heights.append(h); base=cap
    return heights,None


class BoundaryLayerTests(unittest.TestCase):
    def test_explicit_solver_evidence_cannot_fall_back_to_mesher_units(self):
        with tempfile.TemporaryDirectory() as td:
            mesh=Path(td)/'duct.h5';fixture(mesh)
            # This mesh has valid intrinsic mm units for the original reader.
            self.assertIn('walls',inspect_layers(mesh))
            with self.assertRaises(UnsupportedMesh):
                inspect_layers(mesh,solver_evidence=Path(td)/'missing.json')

    def test_solver_layer_inspection_rejects_mesh_changed_after_structure_gate(self):
        with tempfile.TemporaryDirectory() as td:
            mesh=Path(td)/'duct.h5';mesh.write_bytes(b'checked')
            structure={'passed':True,'source':{'sha256':hashlib.sha256(b'checked').hexdigest()}}
            def changed(_):
                mesh.write_bytes(b'changed')
                return {}  # Must reject before using any geometry.
            with patch('inspect_v221_solver_mesh.inspect_solver_mesh',return_value=structure), \
                 patch('inspect_v221_solver_mesh.read_solver_mesh',side_effect=changed):
                with self.assertRaisesRegex(UnsupportedMesh,'mesh changed'):
                    inspect_layers(mesh,solver_evidence=Path(td)/'evidence.json')

    def test_three_prisms_and_measured_growth(self):
        xyz,faces,cells=stack(); heights,reason=walk(xyz,faces,cells)
        self.assertIsNone(reason); np.testing.assert_allclose(heights,[1.,1.5,2.])
        np.testing.assert_allclose(np.array(heights[1:])/heights[:-1],[1.5,4/3])

    def test_missing_third_layer_cannot_be_counted(self):
        xyz,faces,cells=stack(); cells[2]=cells[2][:-1]
        heights,reason=walk(xyz,faces,cells)
        self.assertEqual(len(heights),2); self.assertIsNotNone(reason)

    def test_wrong_side_connectivity_rejected(self):
        xyz,faces,cells=stack()
        # Same number of faces and vertices, but crossed edges are not a prism.
        faces[4]=[0,2,6,4]
        heights,reason=walk(xyz,faces,cells)
        self.assertEqual(heights,[]); self.assertIsNotNone(reason)

    def test_wrong_inward_direction_rejected(self):
        xyz,faces,cells=stack(); heights,reason=walk(xyz,faces,cells,sign=-1)
        self.assertEqual(heights,[]); self.assertIsNotNone(reason)

    def test_contract_uses_linked_vertex_paths_not_face_mean(self):
        contract=_validate_height_contract({'first_height_m': 1., 'growth_rate': 1.5,
                                            'total_height_m': 4.75, 'relative_tolerance': 0.05}, 3)
        # Mean of the first-layer heights is exactly 1, but two corners fail.
        status, failures=_height_contract_result({0:[.9,1.5,2.25],1:[1.1,1.5,2.25]},3,3,contract)
        self.assertEqual(status,'violated'); self.assertEqual(failures['layer_1_height'],2)
        self.assertIn('layer_1_to_2_growth', failures)
        self.assertNotIn('total_height', failures)
        self.assertEqual(_height_contract_result({0:[1.,1.5,2.25]},3,3,contract),('satisfied',{}))
        self.assertEqual(_height_contract_result({0:[1.,1.5]},2,3,contract),('unknown',{}))
        self.assertEqual(_height_contract_result({0:[.5]},1,3,contract)[0],'violated')

    def test_mapping_follows_cap_vertices_and_all_heights(self):
        xyz,faces,cells=stack(); cap,mean,reason,mapping=_prism_step_details(0,cells[0],faces,xyz,1,1)
        self.assertIsNone(reason); self.assertEqual(cap,1); self.assertEqual(mean,1.)
        self.assertEqual(mapping,{0:(4,1.),1:(5,1.),2:(6,1.),3:(7,1.)})

    def test_contract_rejects_incomplete_inconsistent_or_invalid_inputs(self):
        with self.assertRaises(ValueError): _validate_height_contract({'first_height_m':1},3)
        contract={'first_height_m':1.,'growth_rate':1.5,'total_height_m':4.75,'relative_tolerance':.05}
        for key,value in [('total_height_m',4.),('relative_tolerance',1.),('growth_rate',float('nan'))]:
            with self.subTest(key=key), self.assertRaises(ValueError):
                _validate_height_contract(dict(contract,**{key:value}),3)

    def test_height_contract_does_not_pass_unknown_depth(self):
        contract={'first_height_m': .01, 'growth_rate':1., 'total_height_m':.03, 'relative_tolerance':.05}
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'duct.h5'; fixture(path)
            result=inspect_layers(path,3,contract)
            for wall in result['walls'].values():
                outcome=wall['height_contract']
                self.assertFalse(outcome['all_faces_satisfied'])
                self.assertEqual(sum(outcome['face_count_by_status'].values()),wall['wall_face_count'])
                self.assertEqual(outcome['face_count_by_status']['satisfied'],0)

    def test_real_hdf_fixture_integrates_and_no_false_three_stack(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'duct.h5'; fixture(path)
            result=inspect_layers(path,3)
            self.assertEqual(set(result['walls']), {'wall_ymin','wall_ymax','wall_zmin','wall_zmax'})
            for wall in result['walls'].values():
                self.assertEqual(wall['identifiable_stack_face_count'],0)
                self.assertEqual(sum(wall['face_count_by_identifiable_depth'].values()),wall['wall_face_count'])
                self.assertEqual(wall['unresolved_face_count'],2)
                self.assertFalse(wall['examples_truncated'])
            wall=result['walls']['wall_ymin']
            self.assertEqual([e['face_id'] for e in wall['unresolved_face_examples']],[3,4])
            first=wall['unresolved_face_examples'][0]
            np.testing.assert_allclose(first['centroid_m'],[0.01,0.0,0.005])
            self.assertEqual(first['identifiable_depth'],1)
            self.assertEqual(first['termination_reason'],'boundary_or_cycle_before_requested_depth')

if __name__ == '__main__': unittest.main()
