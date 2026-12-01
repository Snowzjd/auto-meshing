"""Synthetic tests of the explicit solver-SI evidence and normalized schema."""
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest

import h5py
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'auto-meshing/scripts'))
from inspect_v221_solver_mesh import inspect_solver_mesh,read_solver_mesh,UnsupportedMesh


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def fixture(path):
    xyz=[(x,y,z) for x in (0,.02,.04) for y,z in ((0,0),(.01,0),(.01,.01),(0,.01))]
    groups=[('interior-20',2,[[5,6,7,8]],[1],[2]),
            ('inlet',10,[[1,2,3,4]],[1],[0]),('outlet',5,[[9,10,11,12]],[2],[0]),
            ('wall_ymin',3,[[1,5,8,4],[5,9,12,8]],[1,2],[0,0]),
            ('wall_ymax',3,[[2,6,7,3],[6,10,11,7]],[1,2],[0,0]),
            ('wall_zmin',3,[[1,2,6,5],[5,6,10,9]],[1,2],[0,0]),
            ('wall_zmax',3,[[4,3,7,8],[8,7,11,12]],[1,2],[0,0])]
    with h5py.File(path,'w') as f:
        m=f.create_group('meshes/1');m.attrs.update({'dimension':[3],'version':[2],
           'nodeOffset':[0],'faceOffset':[0],'cellOffset':[0],'nodeCount':[12],'faceCount':[11],'cellCount':[2]})
        f.create_dataset('settings/Version',data=[np.bytes_('22.1')])
        f.create_dataset('settings/Solver',data=[np.bytes_('ANSYS_FLUENT')])
        f.create_dataset('settings/Thread Variables',data=[np.bytes_('(39 (2290 fluid fluid 1)(\n))')])
        cz=m.create_group('cells/zoneTopology');cz.attrs['nZones']=[1]
        for k,v in {'name':[np.bytes_('fluid')],'id':[2290],'minId':[1],'maxId':[2],
                    'zoneType':[1],'childZoneId':[0]}.items():cz.create_dataset(k,data=v)
        ct=m.create_group('cells/ctype');ct.attrs['nSections']=[1];sec=ct.create_group('1')
        sec.attrs.update({'minId':[1],'maxId':[2],'elementType':[4]})
        coords=m.create_dataset('nodes/coords/1',data=xyz);coords.attrs.update({'minId':[1],'maxId':[12]})
        fg=m.create_group('faces');zone=fg.create_group('zoneTopology');zone.attrs['nZones']=[7]
        for key,values in {'name':[np.bytes_(';'.join(g[0] for g in groups))],
                           'id':list(range(1,8)),'zoneType':[g[1] for g in groups],
                           'faceType':[4]*7,'childZoneId':[0]*7,'shadowZoneId':[0]*7,
                           'c0':[2290]*7,'c1':[2290]+[0]*6}.items():zone.create_dataset(key,data=values)
        polygons=[p for group in groups for p in group[2]]
        c0=[x for group in groups for x in group[3]]
        starts=[];ends=[];pos=1
        for g in groups:
            starts.append(pos);pos+=len(g[2]);ends.append(pos-1)
        zone.create_dataset('minId',data=starts);zone.create_dataset('maxId',data=ends)
        for key,values in [('c0',c0),('c1',[2])]:
            g=fg.create_group(key);g.attrs['nSections']=[1]
            d=g.create_dataset('1',data=values);d.attrs.update({'minId':[1],'maxId':[len(values)]})
        g=fg.create_group('nodes');g.attrs['nSections']=[1];s=g.create_group('1');s.attrs.update({'minId':[1],'maxId':[11]})
        s.create_dataset('nnodes',data=[4]*11);s.create_dataset('nodes',data=np.array(polygons).ravel())


class SolverInspectorTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup)
        self.directory=Path(self.temp.name);self.mesh=self.directory/'case.cas.h5';fixture(self.mesh)
        self.save=self.directory/'save.trn';self.reopen=self.directory/'reopen.trn';self.manifest=self.directory/'evidence.json'
        self.save.write_text(f'Welcome to ANSYS Fluent 2022 R1\n> /file/write-case "{self.mesh}"\nWriting mesh ... Done.\n')
        self.reopen.write_text(f'''Welcome to ANSYS Fluent 2022 R1
> /file/read-case "{self.mesh}"
  2 cells, 1 cell zones ...
> /mesh/check
 x-coordinate: min (m) = 0, max (m) = 4.000000e-02
 y-coordinate: min (m) = 0, max (m) = 1.000000e-02
 z-coordinate: min (m) = 0, max (m) = 1.000000e-02
 minimum volume (m3): 2e-6
 total volume (m3): 4e-6
 Checking mesh....
Done.
> /mesh/quality
 Minimum Orthogonal Quality = 1
 Maximum Aspect Ratio = 2
> /define/boundary-conditions/list-zones
2290 fluid fluid air cell
1 interior-20 interior face
2 inlet velocity-inlet face
3 outlet pressure-outlet face
4 wall_ymin wall air face
5 wall_ymax wall air face
6 wall_zmin wall air face
7 wall_zmax wall air face
> /exit yes
''')
        self.refresh_manifest()

    def refresh_manifest(self):
        data={'schema':'v221-solver-si-evidence-v1','mesh_path':str(self.mesh),
              'mesh_sha256_before_reopen':sha(self.mesh),'mesh_sha256_after_reopen':sha(self.mesh),
              'coordinate_unit':'m','coordinate_scale':1,
              'save_transcript':{'path':str(self.save),'sha256':sha(self.save)},
              'reopen_transcript':{'path':str(self.reopen),'sha256':sha(self.reopen)}}
        self.manifest.write_text(json.dumps(data))

    def inspect(self):return inspect_solver_mesh(self.mesh,self.manifest)
    def mutate(self,fn):
        with h5py.File(self.mesh,'r+') as f:fn(f)
        self.refresh_manifest()

    def test_valid_si_fixture_and_constant_cell_type(self):
        r=self.inspect();self.assertTrue(r['passed']);self.assertEqual(r['counts']['cell_types'],{'4':2})
        self.assertEqual(r['cell_components'],1);self.assertAlmostEqual(r['boundaries']['inlet']['union_area_m2'],.0001)

    def test_wrong_unit_or_scale_rejected(self):
        for key,value in [('coordinate_unit','mm'),('coordinate_scale',.001)]:
            with self.subTest(key=key):
                self.refresh_manifest();m=json.loads(self.manifest.read_text());m[key]=value;self.manifest.write_text(json.dumps(m))
                with self.assertRaises(UnsupportedMesh):self.inspect()

    def test_wrong_mesh_hash_rejected(self):
        m=json.loads(self.manifest.read_text());m['mesh_sha256_after_reopen']='0'*64;self.manifest.write_text(json.dumps(m))
        with self.assertRaises(UnsupportedMesh):self.inspect()

    def test_contradictory_hdf_units_and_scale_rejected(self):
        self.mutate(lambda f:f['meshes/1'].attrs.__setitem__('units',np.bytes_('mm')))
        with self.assertRaises(UnsupportedMesh):self.inspect()
        def wrong_scale(f):
            del f['meshes/1'].attrs['units']
            f.create_dataset('settings/Cortex Variables',data=[np.bytes_('(meshing-to-solver-scaling-factor 0.001)')])
        self.mutate(wrong_scale)
        with self.assertRaises(UnsupportedMesh):self.inspect()

    def test_transcript_hash_and_path_required(self):
        self.reopen.write_text(self.reopen.read_text()+'changed')
        with self.assertRaises(UnsupportedMesh):self.inspect()

    def test_native_interior_reported_wall_rejected(self):
        self.reopen.write_text(self.reopen.read_text().replace('1 interior-20 interior face','1 interior-20 wall face'))
        self.refresh_manifest()
        with self.assertRaises(UnsupportedMesh):self.inspect()

    def test_save_warning_must_be_disclosed(self):
        warning='Reading a case file as a mesh file results in loss of boundary conditions.'
        self.save.write_text(self.save.read_text()+warning+'\n');self.refresh_manifest()
        with self.assertRaises(UnsupportedMesh):self.inspect()
        manifest=json.loads(self.manifest.read_text());manifest['save_notices']=[warning]
        self.manifest.write_text(json.dumps(manifest));self.assertTrue(self.inspect()['passed'])

    def test_mesher_hdf_full_c1_encoding(self):
        def mesher_schema(f):
            del f['settings/Solver'];f.create_dataset('settings/Solver',data=[np.bytes_('ANSYS_FLUENT_MESHING')])
            del f['meshes/1/cells/zoneTopology/zoneType']
            zone=f['meshes/1/faces/zoneTopology'];del zone['c0'];del zone['c1']
            group=f['meshes/1/faces/c1'];del group['1'];item=group.create_dataset('1',data=[2]+[0]*10)
            item.attrs.update({'minId':[1],'maxId':[11]})
        self.mutate(mesher_schema)
        result=read_solver_mesh(self.mesh)
        self.assertEqual(result['native_format'],'ANSYS_FLUENT_MESHING')
        self.assertEqual(result['c1'].tolist(),[2]+[0]*10)
        self.refresh_manifest();self.reopen.write_text(self.reopen.read_text().replace(str(self.mesh),str(self.mesh)+'x'));self.refresh_manifest()
        with self.assertRaises(UnsupportedMesh):self.inspect()

    def test_unknown_boundary_name_rejected(self):
        self.mutate(lambda f:f['meshes/1/faces/zoneTopology/name'].__setitem__(0,np.bytes_('interior-20;wrong;outlet;wall_ymin;wall_ymax;wall_zmin;wall_zmax')))
        with self.assertRaises(UnsupportedMesh):self.inspect()

    def test_wrong_interior_adjacency_rejected(self):
        self.mutate(lambda f:f['meshes/1/faces/c1/1'].__setitem__(0,3))
        with self.assertRaises(UnsupportedMesh):self.inspect()

    def test_unsupported_parent_tree_rejected(self):
        self.mutate(lambda f:f['meshes/1/faces'].create_group('tree'))
        with self.assertRaises(UnsupportedMesh):self.inspect()

    def test_wrong_boundary_polygon_rejected(self):
        self.mutate(lambda f:f['meshes/1/nodes/coords/1'].__setitem__((0,0),.001))
        with self.assertRaises(UnsupportedMesh):self.inspect()

    def test_overlapping_boundary_faces_rejected(self):
        def overlap(f):
            ids=f['meshes/1/faces/nodes/1/nodes'];ids[16:20]=ids[12:16]
        self.mutate(overlap)
        with self.assertRaises(UnsupportedMesh):self.inspect()

    def test_missing_interior_c1_rejected(self):
        def truncate(f):
            del f['meshes/1/faces/c1/1']
        self.mutate(truncate)
        with self.assertRaises(UnsupportedMesh):self.inspect()

    def test_mixed_cell_type_section(self):
        def modify(f):
            g=f['meshes/1/cells/ctype/1'];g.attrs['elementType']=[0];g.create_dataset('cell-types',data=[4,2])
        self.mutate(modify);self.assertEqual(self.inspect()['counts']['cell_types'],{'2':1,'4':1})


if __name__=='__main__':unittest.main()
