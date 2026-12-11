"""Behavior checks with a two-cell, independently constructed duct HDF5 fixture."""
import importlib.util
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import h5py
import numpy as np

SCRIPT = Path(__file__).resolve().parents[1] / 'auto-meshing/scripts/inspect_fluent_mesh.py'
spec = importlib.util.spec_from_file_location('mesh_inspector', SCRIPT)
inspector = importlib.util.module_from_spec(spec)
spec.loader.exec_module(inspector)


def fixture(path):
    # Two adjacent hexes in the x direction, coordinates stored in mm.
    xyz = [(x,y,z) for x in (0,20,40) for y,z in ((0,0),(10,0),(10,10),(0,10))]
    groups = [
        ('inlet',10,[[1,2,3,4]],[1],[0]),
        ('outlet',5,[[9,10,11,12]],[2],[0]),
        ('wall_ymin',3,[[1,5,8,4],[5,9,12,8]],[1,2],[0,0]),
        ('wall_ymax',3,[[2,6,7,3],[6,10,11,7]],[1,2],[0,0]),
        ('wall_zmin',3,[[1,2,6,5],[5,6,10,9]],[1,2],[0,0]),
        ('wall_zmax',3,[[4,3,7,8],[8,7,11,12]],[1,2],[0,0]),
        ('interior--fluid',2,[[5,6,7,8]],[1],[2]),
    ]
    with h5py.File(path,'w') as f:
        m=f.create_group('meshes/1')
        m.attrs.update({'dimension':[3], 'version':[2], 'units':np.bytes_('mm'), 'nodeOffset':[0], 'faceOffset':[0], 'cellOffset':[0], 'nodeCount':[13], 'faceCount':[11], 'cellCount':[2]})
        f.create_dataset('settings/Version',data=[np.bytes_('22.1')])
        f.create_dataset('settings/Cortex Variables',data=[np.bytes_('(meshing-to-solver-scaling-factor 0.001)')])
        cells=m.create_group('cells/zoneTopology'); cells.attrs['nZones']=[1]
        for k,v in {'name':[np.bytes_('fluid')],'minId':[1],'maxId':[2]}.items(): cells.create_dataset(k,data=v)
        ct=m.create_group('cells/ctype');ct.attrs['nSections']=[1];s=ct.create_group('1');s.attrs.update({'minId':[1],'maxId':[2]});s.create_dataset('cell-types',data=[4,7])
        coords=m.create_dataset('nodes/coords/1',data=xyz+[(3,4,5)]);coords.attrs.update({'minId':[1],'maxId':[13]})
        fg=m.create_group('faces'); zone=fg.create_group('zoneTopology');zone.attrs['nZones']=[7]
        for k,vals in {'name':[np.bytes_(';'.join(g[0] for g in groups))], 'id':list(range(1,8)), 'zoneType':[g[1] for g in groups], 'faceType':[5]*6+[0], 'childZoneId':[0]*7,'shadowZoneId':[0]*7}.items(): zone.create_dataset(k,data=vals)
        for k in ('c0','c1','nodes'): fg.create_group(k).attrs['nSections']=[7]
        starts=[]; ends=[]; pos=1
        for i,(_,_,polygons,c0,c1) in enumerate(groups,1):
            lo=pos;hi=lo+len(polygons)-1;pos=hi+1;starts.append(lo);ends.append(hi)
            for k,arr in [('c0',c0),('c1',c1)]:
                ds=fg[k].create_dataset(str(i),data=arr);ds.attrs.update({'minId':[lo],'maxId':[hi]})
            g=fg['nodes'].create_group(str(i));g.attrs.update({'minId':[lo],'maxId':[hi]})
            g.create_dataset('nnodes',data=[4]*len(polygons));g.create_dataset('nodes',data=np.array(polygons).ravel())
        zone.create_dataset('minId',data=starts);zone.create_dataset('maxId',data=ends)


class InspectorTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup)
        self.mesh=Path(self.temp.name)/'duct.h5';fixture(self.mesh)

    def test_valid_fixture_geometry_types_and_counts(self):
        r=inspector.inspect_mesh(self.mesh)
        self.assertTrue(r['passed'],r['checks'])
        self.assertEqual(r['counts']['stored_nodes'],13)
        self.assertEqual(r['counts']['used_face_nodes'],12)
        self.assertEqual(r['counts']['encoded_cell_types'],{'4':1,'7':1})
        self.assertEqual(r['adjacency']['connected_components'],1)
        self.assertAlmostEqual(r['boundaries']['inlet']['area_m2'],.0001)
        self.assertAlmostEqual(r['boundaries']['wall_ymin']['area_m2'],.0004)
        self.assertEqual(len(r['source']['sha256']),64)

    def test_bad_interior_adjacency_detects_range_and_disconnection(self):
        with h5py.File(self.mesh,'r+') as f: f['meshes/1/faces/c1/7'][0]=3
        r=inspector.inspect_mesh(self.mesh)
        for name in ('adjacency_ids_in_range','interior_two_distinct_cells','single_cell_component','no_isolated_cells'):
            self.assertFalse(r['checks'][name],name)
        self.assertFalse(r['passed'])

    def test_boundary_must_be_one_sided_and_names_exact(self):
        with h5py.File(self.mesh,'r+') as f:
            f['meshes/1/faces/c1/1'][0]=2
            ds=f['meshes/1/faces/zoneTopology/name']; ds[0]=np.bytes_('wrong;outlet;wall_ymin;wall_ymax;wall_zmin;wall_zmax;interior--fluid')
        r=inspector.inspect_mesh(self.mesh)
        self.assertFalse(r['checks']['boundary_one_sided'])
        self.assertFalse(r['checks']['boundary_names_exact'])
        self.assertFalse(r['passed'])

    def test_wrong_scale_is_not_silently_interpreted(self):
        with h5py.File(self.mesh,'r+') as f: f['settings/Cortex Variables'][0]=np.bytes_('(meshing-to-solver-scaling-factor 0.002)')
        r=inspector.inspect_mesh(self.mesh)
        self.assertFalse(r['checks']['scale_and_units'])
        self.assertFalse(r['checks']['used_node_bounds'])
        self.assertFalse(r['checks']['boundary_planes_and_areas'])

    def test_standard_3d_cell_codes_are_read_from_encoding(self):
        for code, label in ((2, 'tetrahedron'), (4, 'hexahedron'),
                            (5, 'pyramid'), (6, 'wedge'), (7, 'polyhedron')):
            with self.subTest(code=code):
                with h5py.File(self.mesh, 'r+') as f:
                    f['meshes/1/cells/ctype/1/cell-types'][0] = code
                r = inspector.inspect_mesh(self.mesh)
                self.assertTrue(r['passed'])
                self.assertEqual(r['cell_type_labels'][str(code)], label)
                self.assertIn(str(code), r['counts']['encoded_cell_types'])

    def test_fixed_face_types_must_match_encoded_node_counts(self):
        with h5py.File(self.mesh, 'r+') as f:
            types = f['meshes/1/faces/zoneTopology/faceType']
            types[0] = 4  # Fixture inlet is a quadrilateral.
        self.assertTrue(inspector.inspect_mesh(self.mesh)['checks']['fixed_face_types_match_node_counts'])
        with h5py.File(self.mesh, 'r+') as f:
            f['meshes/1/faces/zoneTopology/faceType'][0] = 3
        r = inspector.inspect_mesh(self.mesh)
        self.assertFalse(r['checks']['fixed_face_types_match_node_counts'])
        self.assertFalse(r['passed'])

    def test_unknown_face_type_fails_closed(self):
        with h5py.File(self.mesh, 'r+') as f:
            f['meshes/1/faces/zoneTopology/faceType'][0] = 99
        with self.assertRaises(inspector.UnsupportedMesh):
            inspector.inspect_mesh(self.mesh)

    def test_unknown_cell_type_fails_closed(self):
        with h5py.File(self.mesh,'r+') as f: f['meshes/1/cells/ctype/1/cell-types'][0]=3
        with self.assertRaises(inspector.UnsupportedMesh): inspector.inspect_mesh(self.mesh)

    def test_cli_refuses_overwrite(self):
        out=Path(self.temp.name)/'evidence.json';out.write_text('sentinel',encoding='utf-8')
        env=os.environ.copy();env['PYTHONPATH']=os.pathsep.join(sys.path)
        p=subprocess.run([sys.executable,str(SCRIPT),str(self.mesh),'--out',str(out)],capture_output=True,text=True,env=env)
        self.assertNotEqual(p.returncode,0)
        self.assertEqual(out.read_text(encoding='utf-8'),'sentinel')


if __name__=='__main__': unittest.main()
