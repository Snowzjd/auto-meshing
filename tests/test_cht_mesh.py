"""Independent small HDF fixture and corruption tests for CHT inspector."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'auto-meshing' / 'scripts'))
import inspect_cht_mesh as inspector

SCRIPT = ROOT / 'auto-meshing/scripts/inspect_cht_mesh.py'


def fixture(path):
    # Four hex cells: two x subdivisions in each y region. Node 19 is an
    # unused duplicate of node 3, used in the duplicate-node corruption test.
    xyz = [(x, y, z) for x in (0, 20, 40) for y in (-2, 0, 10) for z in (0, 10)]
    def n(x, y, z):
        return (x * 3 + y) * 2 + z + 1
    def yz(x, a, b): return [n(x,a,0),n(x,b,0),n(x,b,1),n(x,a,1)]
    def xz(x, y): return [n(x,y,0),n(x+1,y,0),n(x+1,y,1),n(x,y,1)]
    def xy(x, a, b, z): return [n(x,a,z),n(x+1,a,z),n(x+1,b,z),n(x,b,z)]
    groups = [
        ('inlet',10,[yz(0,1,2)],[1],[0]), ('outlet',5,[yz(2,1,2)],[2],[0]),
        ('fluid_ymax',3,[xz(0,2),xz(1,2)],[1,2],[0,0]),
        ('fluid_zmin',3,[xy(0,1,2,0),xy(1,1,2,0)],[1,2],[0,0]),
        ('fluid_zmax',3,[xy(0,1,2,1),xy(1,1,2,1)],[1,2],[0,0]),
        ('solid_xmin',3,[yz(0,0,1)],[3],[0]), ('solid_xmax',3,[yz(2,0,1)],[4],[0]),
        ('solid_ymin',3,[xz(0,0),xz(1,0)],[3,4],[0,0]),
        ('solid_zmin',3,[xy(0,0,1,0),xy(1,0,1,0)],[3,4],[0,0]),
        ('solid_zmax',3,[xy(0,0,1,1),xy(1,0,1,1)],[3,4],[0,0]),
        ('fluid_solid_interface',3,[xz(0,1),xz(1,1)],[1,2],[3,4]),
        ('interior-fluid',2,[yz(1,1,2)],[1],[2]),
        ('interior-solid',2,[yz(1,0,1)],[3],[4]),
    ]
    count = sum(len(g[2]) for g in groups)
    with h5py.File(path,'w') as f:
        m=f.create_group('meshes/1')
        m.attrs.update({'dimension':[3], 'version':[2], 'units':np.bytes_('mm'), 'nodeOffset':[0], 'faceOffset':[0], 'cellOffset':[0], 'nodeCount':[19], 'faceCount':[count], 'cellCount':[4]})
        f.create_dataset('settings/Version',data=[np.bytes_('22.1')])
        f.create_dataset('settings/Cortex Variables',data=[np.bytes_('(meshing-to-solver-scaling-factor 0.001)')])
        f.create_dataset('settings/Thread Variables', data=['(39 (100 fluid zone_a)(\n))\n(39 (101 solid zone_b)(\n))'], dtype=h5py.string_dtype())
        cells=m.create_group('cells/zoneTopology'); cells.attrs['nZones']=[2]
        for k,v in {'name':[np.bytes_('zone_a;zone_b')],'id':[100,101], 'minId':[1,3], 'maxId':[2,4], 'childZoneId':[0,0]}.items(): cells.create_dataset(k,data=v)
        ct=m.create_group('cells/ctype'); ct.attrs['nSections']=[2]
        s=ct.create_group('1'); s.attrs.update({'minId':[1],'maxId':[2],'elementType':[0]}); s.create_dataset('cell-types',data=[4,4])
        s=ct.create_group('2'); s.attrs.update({'minId':[3],'maxId':[4],'elementType':[7]})
        coords=m.create_dataset('nodes/coords/1',data=xyz+[xyz[2]]);coords.attrs.update({'minId':[1],'maxId':[19]})
        fg=m.create_group('faces'); zone=fg.create_group('zoneTopology');zone.attrs['nZones']=[len(groups)]
        for k,vals in {'name':[';'.join(g[0] for g in groups)], 'id':list(range(1,14)), 'zoneType':[g[1] for g in groups], 'faceType':[4]*13, 'childZoneId':[0]*13, 'shadowZoneId':[0]*13}.items():
            zone.create_dataset(k,data=vals,**({'dtype':h5py.string_dtype()} if k=='name' else {}))
        for k in ('c0','c1','nodes'): fg.create_group(k).attrs['nSections']=[13]
        starts=[]; ends=[]; pos=1
        for i,(_,_,polygons,c0,c1) in enumerate(groups,1):
            lo=pos;hi=lo+len(polygons)-1;pos=hi+1;starts.append(lo);ends.append(hi)
            for k,arr in [('c0',c0),('c1',c1)]:
                ds=fg[k].create_dataset(str(i),data=arr);ds.attrs.update({'minId':[lo],'maxId':[hi]})
            g=fg['nodes'].create_group(str(i));g.attrs.update({'minId':[lo],'maxId':[hi]})
            g.create_dataset('nnodes',data=[4]*len(polygons));g.create_dataset('nodes',data=np.array(polygons).ravel())
        zone.create_dataset('minId',data=starts);zone.create_dataset('maxId',data=ends)


class ChtInspectorTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup)
        self.mesh=Path(self.temp.name)/'mesh.h5';fixture(self.mesh)

    def test_valid(self):
        r=inspector.inspect_cht_mesh(self.mesh)
        self.assertTrue(r['passed'], r['checks'])
        self.assertEqual(r['counts']['encoded_cell_types'], {'4':2,'7':2})
        self.assertEqual(r['interfaces']['per_region_components'], {'fluid':1,'solid':1})
        self.assertEqual(r['interfaces']['combined_components'],1)
        self.assertEqual(r['interfaces']['faces'],2)
        self.assertAlmostEqual(r['surfaces']['fluid_solid_interface']['area_m2'],.0004)

    def test_bad_interface_connectivity_and_range(self):
        with h5py.File(self.mesh,'r+') as f: f['meshes/1/faces/c1/11'][0]=2
        r=inspector.inspect_cht_mesh(self.mesh)
        self.assertFalse(r['checks']['interface_two_distinct_cross_region_cells'])
        self.assertFalse(r['passed'])
        with h5py.File(self.mesh,'r+') as f: f['meshes/1/faces/c1/11'][0]=9
        r=inspector.inspect_cht_mesh(self.mesh)
        self.assertFalse(r['checks']['adjacency_ids_in_range'])
        self.assertFalse(r['checks']['interface_two_distinct_cross_region_cells'])

    def test_disjoint_coincident_interface_node(self):
        with h5py.File(self.mesh,'r+') as f:
            ds=f['meshes/1/faces/nodes/1/nodes']
            self.assertEqual(ds[0],3)
            ds[0]=19
        r=inspector.inspect_cht_mesh(self.mesh)
        self.assertFalse(r['checks']['no_duplicate_interface_coordinates'])
        self.assertFalse(r['checks']['all_interface_plane_nodes_shared'])
        self.assertFalse(r['passed'])

    def test_wrong_region_type_and_missing_boundary(self):
        with h5py.File(self.mesh,'r+') as f:
            f['settings/Thread Variables'][0]='(39 (100 solid zone_a)())\n(39 (101 solid zone_b)())'
        r=inspector.inspect_cht_mesh(self.mesh)
        self.assertFalse(r['checks']['cell_region_types_exact'])
        self.assertFalse(r['passed'])
        fixture(self.mesh)
        with h5py.File(self.mesh,'r+') as f:
            ds=f['meshes/1/faces/zoneTopology/name'];ds[0]=ds[0].decode().replace('solid_zmax','missing')
        r=inspector.inspect_cht_mesh(self.mesh)
        self.assertFalse(r['checks']['surface_names_exact'])
        self.assertFalse(r['passed'])

    def test_no_cross_region_exterior_or_broken_region_graph(self):
        with h5py.File(self.mesh,'r+') as f:
            f['meshes/1/faces/c1/1'][0]=3
            f['meshes/1/faces/c1/12'][0]=0
        r=inspector.inspect_cht_mesh(self.mesh)
        self.assertFalse(r['checks']['no_other_cross_region_faces'])
        self.assertFalse(r['checks']['each_region_one_component'])
        self.assertFalse(r['passed'])

    def test_explicit_collision_names_and_cli_no_overwrite(self):
        with h5py.File(self.mesh,'r+') as f:
            ds=f['meshes/1/faces/zoneTopology/name']; ds[0]=ds[0].decode().replace('fluid_ymax','fluid_ymax:1').replace('solid_ymin','solid_ymin:1')
        r=inspector.inspect_cht_mesh(self.mesh)
        self.assertTrue(r['passed'],r['checks'])
        self.assertIn('fluid_ymax:1',r['surfaces'])
        out=Path(self.temp.name)/'out.json';out.write_text('sentinel',encoding='utf-8')
        env=os.environ.copy();env['PYTHONPATH']=os.pathsep.join(sys.path)
        p=subprocess.run([sys.executable,str(SCRIPT),str(self.mesh),'--out',str(out)],capture_output=True,text=True,env=env)
        self.assertNotEqual(p.returncode,0)
        self.assertEqual(out.read_text(encoding='utf-8'),'sentinel')


if __name__=='__main__': unittest.main()
