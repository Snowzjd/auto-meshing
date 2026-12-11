"""Checks for the bounded public repair route; no Fluent required."""
import hashlib
from pathlib import Path
import sys
import subprocess
import re
import tempfile
import unittest
from unittest.mock import patch
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'auto-meshing/scripts'))
from generate_mixed_surface_fixture import generate, verify
from repair_planar_duct_layers import run as repair
from run_v221_repaired_layer_benchmark import compare_paths, zone_names, validate_generation_log, require_identity


class PublicRepairTests(unittest.TestCase):
    def test_fixture_geometry_and_no_overwrite(self):
        with tempfile.TemporaryDirectory() as d:
            out=Path(d)/'fixture';path=generate(out);report=verify(path)
            self.assertEqual(report['sha256'],'e24c853dfc9a0faa051cdd0e5c1db856404ca35c3fc415ce2f41ec1b4bf30902')
            self.assertEqual(report['node_count'],8002)
            self.assertEqual(set(report['faces_by_zone'].values()),{1600})
            with self.assertRaises(FileExistsError): generate(out)
            self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(),report['sha256'])

    def test_fixture_rejects_zone_type_and_face_id_tampering(self):
        with tempfile.TemporaryDirectory() as d:
            path=generate(Path(d)/'fixture'); original=path.read_text()
            variants=[original.replace('(45 (2 velocity-inlet inlet)', '(45 (2 wall inlet)',1),
                      original.replace('(13 (2 1 640 a 3)(', '(13 (2 1 640 3 3)(',1),
                      original.replace('(13 (2 1 640 a 3)(', '(13 (2 2 640 a 3)(',1),
                      re.sub(r'(\(13 \(2 1 640 a 3\)\(\n)[0-9a-f]+',r'\g<1>0',original,count=1),
                      original.replace('(10 (0 1 1f42 0 3))','(10 (0 1 1f43 0 3))',1),
                      original.replace('(10 (1 1 1f42 1 3)(','(10 (1 1 1f43 1 3)(',1)]
            for data in variants:
                self.assertNotEqual(data,original)
                path.write_text(data)
                with self.assertRaises(AssertionError): verify(path)

    def test_repair_rejects_wrong_hash_and_preserves_source(self):
        with tempfile.TemporaryDirectory() as d:
            source=Path(d)/'source.msh.h5';source.write_bytes(b'not a mesh')
            before=source.read_bytes();out=Path(d)/'repair'
            with self.assertRaisesRegex(ValueError,'source SHA-256'):
                repair(source,out,'0'*64,'1'*64)
            self.assertEqual(source.read_bytes(),before)
            self.assertTrue((out/'failure.json').is_file())
            self.assertFalse((out/'mesh-coordinate-repair.msh.h5').exists())
            with self.assertRaises(FileExistsError):repair(source,out,'0'*64,'1'*64)

    def test_path_comparison_rejects_missing_or_moved_paths(self):
        a={('wall_ymin',0.,0.,0.):np.zeros((3,3))}
        with patch('run_v221_repaired_layer_benchmark.extract_layer_paths',side_effect=[a,{}]):
            with self.assertRaisesRegex(RuntimeError,'paths differ'):compare_paths('a','b')
        moved={k:v.copy() for k,v in a.items()};moved[next(iter(moved))][1,1]=1e-6
        with patch('run_v221_repaired_layer_benchmark.extract_layer_paths',side_effect=[a,moved]):
            with self.assertRaisesRegex(RuntimeError,'coordinates moved'):compare_paths('a','b')

    def test_surface_identity_rejects_modification(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'surface.msh';p.write_bytes(b'original')
            digest=hashlib.sha256(p.read_bytes()).hexdigest()
            require_identity(p,digest,'surface')
            p.write_bytes(b'modified')
            with self.assertRaisesRegex(RuntimeError,'surface identity changed'):
                require_identity(p,digest,'surface')

    def test_optimized_python_cannot_bypass_validation(self):
        scripts=Path(__file__).resolve().parents[1]/'auto-meshing/scripts'
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);source=root/'source.msh.h5';source.write_bytes(b'unchanged')
            for script,args,out in (
                ('generate_mixed_surface_fixture.py',['--out-dir',str(root/'fixture')],root/'fixture'),
                ('repair_planar_duct_layers.py',['--input',str(source),'--out-dir',str(root/'repair'),
                 '--source-sha256','0'*64,'--surface-sha256','1'*64],root/'repair')):
                result=subprocess.run([sys.executable,'-O',str(scripts/script),*args],capture_output=True,text=True)
                self.assertNotEqual(result.returncode,0)
                self.assertIn('Optimized Python disables required',result.stderr)
                self.assertFalse(out.exists())
                self.assertEqual(source.read_bytes(),b'unchanged')

    def test_generation_requires_ordered_layer_evidence(self):
        good=('> /mesh/prism/list-parameters\nprism/orthogonal-layers = 3\n'
              '> /mesh/prism/create yes\nPrism Layer 1:\nPrism Layer 2:\nPrism Layer 3:\n'
              '19200 hexahedral cells created in new zone prism-cells-18.\n'
              '> /mesh/prism/list-parameters\nprism/orthogonal-layers = 3\n'
              '> /mesh/auto-mesh\nMerging Domains...\nQuality Measure has been changed to Orthogonal Quality.\n')
        validate_generation_log(good)
        variants=(good.replace('Prism Layer 2:', ''),good+'\nPrism Layer 1:',
                  good.replace('Prism Layer 1:', 'Prism Layer 3:'),
                  good.replace('> /mesh/prism/create yes','> /mesh/prism/create no'),
                  good.replace('> /mesh/auto-mesh\nMerging Domains...', 'Merging Domains...\n> /mesh/auto-mesh'),
                  good.replace('prism/orthogonal-layers = 3', 'prism/orthogonal-layers = 2',1),
                  good+'prism/orthogonal-layers = 2\n',good+'prism/orthogonal-layers = 3\n')
        for text in variants:
            with self.subTest(text=text), self.assertRaises(RuntimeError): validate_generation_log(text)

    def test_zone_selection_fails_closed_on_missing_or_ambiguous_name(self):
        rows=''' 2290 fluid-2290 fluid air cell
          18 prism-cells-18 fluid air cell
          2 inlet velocity-inlet face
          31 inlet-quad:31 velocity-inlet face
          3 outlet pressure-outlet face
          32 outlet-quad:32 pressure-outlet face
          4 wall_ymin wall air face
          5 wall_ymax wall air face
          6 wall_zmin wall air face
          7 wall_zmax wall air face\n'''
        self.assertEqual(zone_names(rows)['core'],'fluid-2290')
        with self.assertRaises(RuntimeError):zone_names(rows.replace('wall_zmax','other'))
        with self.assertRaises(RuntimeError):zone_names(rows+' 2300 fluid-2300 fluid air cell\n')

if __name__=='__main__':unittest.main()
