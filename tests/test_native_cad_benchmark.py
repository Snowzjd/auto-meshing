import copy
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'auto-meshing'/'scripts'))
from inspect_cht_mesh import SPECS
from run_v221_native_cad_benchmark import validate_cad_reports,acceptance_checks
from run_v221_benchmark import NATIVE,write_journals


def report(model,phase):
    return {'status':'passed','phase':phase,'model':str(model),'force_share_tolerance_m':1e-6,
        'snapshot':{'bodies':{'fluid':{'bbox_mm':[0,0,0,40,10,10],'volume_mm3':4000,'face_count':6},
                             'solid':{'bbox_mm':[0,-2,0,40,0,10],'volume_mm3':800,'face_count':6}},
                    'groups':{name:{'count':2 if name=='fluid_solid_interface' else 1,
                        'face_bbox_mm':[[1000*v for corner in spec[2] for v in corner]]*
                                      (2 if name=='fluid_solid_interface' else 1)}
                              for name,spec in SPECS.items()}}}


class NativeCadTests(unittest.TestCase):
    def test_reports_require_identity_geometry_and_membership_after_reopen(self):
        model=Path('public-fixture.scdoc').resolve()
        built=report(model,'build');opened=report(model,'independent_reopen')
        self.assertTrue(all(validate_cad_reports(built,opened,model).values()))
        for mutation in [lambda r:r.update(status='failed'),
                         lambda r:r.update(model=str(model.with_name('other.scdoc'))),
                         lambda r:r.update(phase='build'),
                         lambda r:r['snapshot']['bodies']['fluid'].update(volume_mm3=400),
                         lambda r:r['snapshot']['groups']['inlet'].update(count=2),
                         lambda r:r['snapshot']['groups']['outlet']['face_bbox_mm'][0].__setitem__(0,0)]:
            bad=copy.deepcopy(opened);mutation(bad)
            with self.assertRaises(ValueError):validate_cad_reports(built,bad,model)

    def test_native_mesh_requires_exact_names_not_surface_fixture_aliases(self):
        metrics={'cells':9238,'cell_zones':2,'minimum_orthogonal_quality':.43,
                 'minimum_volume_m3':4e-11,'total_volume_m3':4.8e-6}
        topology={'passed':True,'counts':{'cells':9238,'encoded_cell_types':{'4':1538,'7':7700}},
                  'surfaces':dict.fromkeys(SPECS),
                  'cell_regions':[{'name':'fluid','type':'fluid'},{'name':'solid','type':'solid'}]}
        self.assertTrue(all(acceptance_checks(metrics,topology).values()))
        topology['surfaces']['fluid_ymax:1']=topology['surfaces'].pop('fluid_ymax')
        self.assertFalse(acceptance_checks(metrics,topology)['output_name_contract'])

    def test_native_workflow_writes_stay_in_run_directory_after_cad_changes_cwd(self):
        class Value:
            def __init__(self,value):self.value=value
            def getState(self):return self.value
            def setState(self,value):self.value=value
        class Task:
            def __init__(self,name,target):
                self.name=name;self.target=target
                self.Arguments=Value({});self.State=Value('Up-to-date');self.Errors=Value(None)
            def Execute(self):
                if self.name=='Import Geometry':os.chdir(self.target)
            def UpdateChildTasks(self,**kwargs):pass
        class Tasks(dict):
            def __init__(self,target):self.target=target
            def __missing__(self,name):self[name]=Task(name,self.target);return self[name]
            def getState(self):return {'test':'path isolation only'}
        class Workflow:
            def __init__(self,target):self.TaskObject=Tasks(target)
            def InitializeWorkflow(self,**kwargs):pass
        original=Path.cwd()
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);run=root/'run with spaces';cad=root/'cad input'
            run.mkdir();cad.mkdir()
            (run/'config.json').write_text(json.dumps({'fixture':'cht','geometry_format':'scdoc',
                'input':str(cad/'fixture.scdoc'),'size_mm':1,'layers':0,'family':'poly-hexcore'}))
            try:
                os.chdir(run)
                exec(NATIVE,{'workflow':Workflow(cad)})
            finally:os.chdir(original)
            self.assertTrue((run/'tasks.json').is_file())
            self.assertTrue((run/'workflow-state.json').is_file())
            self.assertEqual(list(cad.iterdir()),[])
            write_journals(run)
            self.assertIn('"'+(run/'mesh.msh.h5').resolve().as_posix()+'"',(run/'generate.jou').read_text())


if __name__=='__main__':unittest.main()
