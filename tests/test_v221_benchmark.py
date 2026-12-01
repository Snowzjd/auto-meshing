import copy
import hashlib
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'auto-meshing'/'scripts'))
from run_v221_benchmark import acceptance_checks, parse_reopen, layer_coverage_complete, assess_layers, require_mesh_identity, contains_fluent_error, require_orthogonal_diagnostic_evidence, write_journals


class BenchmarkTests(unittest.TestCase):
    def test_native_tui_error_embedded_in_echo_is_rejected(self):
        self.assertTrue(contains_fluent_error('> /mesh/scoped/ginvalid command [scoped-prisms]\nrowth-options\n'))
        self.assertTrue(contains_fluent_error('  Error: failed\n'))
        self.assertFalse(contains_fluent_error('AUTO_MESH_GENERATED\n/mesh/check\nDone.\n'))

    def test_orthogonal_diagnostic_requires_pre_and_post_confirmation(self):
        value='prism/orthogonal-layers         = 3\n'
        readback='> /mesh/prism/list-parameters\n'+value
        start='> (%py-exec "exec(open(\'volume.py\').read())")\n'
        end='AUTO_MESH_GENERATED\n'
        good=readback+start+end+readback
        require_orthogonal_diagnostic_evidence(good)
        for text in [value, readback*2+start+end, start+end+readback*2,
                     readback+end+start+readback, readback+start+end,
                     good+readback, good+end, good.replace('= 3','= 0',1)]:
            with self.assertRaises(RuntimeError):
                require_orthogonal_diagnostic_evidence(text)
        with tempfile.TemporaryDirectory() as td:
            directory=Path(td)
            write_journals(directory,3)
            journal=(directory/'generate.jou').read_text()
            self.assertIn('/mesh/prism/controls/normal/orthogonal-layers 3',journal)
            self.assertEqual(journal.count('/mesh/prism/list-parameters'),2)
            self.assertTrue((directory/'before-volume.py').is_file())
            self.assertTrue((directory/'volume.py').is_file())

    def test_artifact_identity_rejects_same_size_mutation_and_wrong_path(self):
        with tempfile.TemporaryDirectory() as td:
            mesh=Path(td)/'mesh';mesh.write_bytes(b'original')
            source={'path':str(mesh),'bytes':8,'sha256':hashlib.sha256(b'original').hexdigest()}
            self.assertEqual(require_mesh_identity(mesh,source),source['sha256'])
            other=mesh.with_name('other');other.write_bytes(b'original')
            with self.assertRaises(RuntimeError):require_mesh_identity(other,source)
            mesh.write_bytes(b'modified')
            with self.assertRaises(RuntimeError):require_mesh_identity(mesh,source)

    def test_requested_layers_require_runtime_and_full_wall_evidence(self):
        evidence={'walls':{name:{'wall_face_count':10,'identifiable_stack_face_count':10}
                          for name in ['wall_ymin','wall_ymax','wall_zmin','wall_zmax']}}
        self.assertTrue(layer_coverage_complete('Generating Prisms...\n',evidence))
        # Ordinary structured stacks plus a start marker must never certify inflation.
        self.assertEqual(assess_layers('Generating Prisms...\n',evidence)['status'],'needs_review')
        with self.assertRaises(ValueError):
            layer_coverage_complete('Created Scoped Prism: duct_layers',evidence)
        evidence['walls']['wall_ymin']['identifiable_stack_face_count']=9
        self.assertFalse(layer_coverage_complete('Generating Prisms...\n',evidence))
        del evidence['walls']['wall_ymax']
        with self.assertRaises(ValueError):
            layer_coverage_complete('Generating Prisms...\n',evidence)
    def test_reopen_requires_complete_metrics_and_mesh_check(self):
        text = '''> /file/read-case mesh.msh.h5
6777 cells, 1 cell zone
> /mesh/check
minimum volume (m3): 7.179385e-11
total volume (m3): 4.000000e-06
Checking mesh.....................................
Done.
> /mesh/quality
Minimum Orthogonal Quality = 4.11048e-01
Maximum Aspect Ratio = 4.44322e+00
> /define/boundary-conditions/list-zones
> /exit yes
'''
        self.assertEqual(parse_reopen(text)['cells'],6777)
        two_zones = text.replace('1 cell zone','2 cell zones')
        self.assertEqual(parse_reopen(two_zones,expected_cell_zones=2)['cell_zones'],2)
        with self.assertRaises(ValueError):
            parse_reopen(two_zones)
        with self.assertRaises(ValueError):
            parse_reopen(text.replace('Done.',''))
        with self.assertRaises(ValueError):
            parse_reopen(text.replace('Minimum Orthogonal Quality','unavailable'))
        for extra in ['Warning: mesh check failed, negative volumes detected\n',
                      'minimum volume (m3): -1e-10\n',
                      'Minimum Orthogonal Quality = 1e-4\n',text]:
            with self.assertRaises(ValueError):
                parse_reopen(text+extra)
        with self.assertRaises(ValueError):
            parse_reopen(text.replace('Checking mesh','Warning: suspicious cell\nChecking mesh'))

    def test_rejects_limit_quality_volume_and_disagreement(self):
        metrics={'cells':6777,'minimum_orthogonal_quality':.411,
                 'minimum_volume_m3':1e-10,'total_volume_m3':4e-6}
        evidence={'passed':True,'counts':{'cells':6777,'encoded_cell_types':{'4':1488,'7':5289}}}
        self.assertTrue(all(acceptance_checks(metrics,evidence).values()))
        for field,value in [('cells',1000000),('minimum_orthogonal_quality',.09),
                            ('minimum_volume_m3',0),('total_volume_m3',4000)]:
            bad=dict(metrics); bad[field]=value
            self.assertFalse(all(acceptance_checks(bad,evidence).values()))
        bad=copy.deepcopy(evidence); bad['counts']['encoded_cell_types']={'7':6777}
        self.assertFalse(acceptance_checks(metrics,bad)['encoded_hexahedra_present'])
        bad=copy.deepcopy(evidence); bad['counts']['cells']=6776
        self.assertFalse(acceptance_checks(metrics,bad)['cell_count_agrees'])


if __name__=='__main__':
    unittest.main()
