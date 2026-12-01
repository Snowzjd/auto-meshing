"""Offline AM-04-02 CAD gate checks. No SpaceClaim or Fluent launch."""
import ast
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'auto-meshing' / 'scripts'))
import am0402_cad as gate


def synthetic_observation(nonce, cad, script):
    bodies, face_ids, interface_edges = [], {}, {}
    for role, bounds in gate.BOUNDS.items():
        spans = [bounds[i + 3] - bounds[i] for i in range(3)]
        body = {'name': role, 'bbox_mm': list(bounds), 'volume_mm3': spans[0] * spans[1] * spans[2],
                'is_closed': True, 'root_owned': True, 'parent_part_type': 'offline-part',
                'center_mm': [bounds[i] + spans[i] / 2 for i in range(3)], 'faces': []}
        bodies.append(body)
        for axis in range(3):
            for end in range(2):
                key = f'{role}-{axis}-{end}'
                face_ids[role, axis, end] = {'id': key, 'owner': role}
                face_bounds = gate._face_bounds(bounds, axis, end)
                edges = []
                for segment, edge_bounds in gate._edge_specs(face_bounds, axis).items():
                    edge_key = role + '-edge-' + ','.join(str(v) for v in edge_bounds)
                    edges.append({'id': edge_key, 'bbox_mm': edge_bounds, 'curve_type': 'Line'})
                    if axis == 1 and end == (role == 'solid'):
                        interface_edges.setdefault(segment, []).append({'id': edge_key, 'owner': role})
                tangents = [spans[i] for i in range(3) if i != axis]
                body['faces'].append({'id': key, 'bbox_mm': face_bounds, 'surface_type': 'Plane',
                                      'plane_origin_mm': face_bounds[:3],
                                      'plane_normal': [int(i == axis) for i in range(3)],
                                      'is_reversed': end == 0, 'area_mm2': tangents[0] * tangents[1],
                                      'edges': edges})
    groups = [{'name': name, 'members': [face_ids[pos].copy() for pos in positions]}
              for name, positions in gate.GROUPS.items()]
    shared_face = [face_ids[pos].copy() for pos in gate.GROUPS[gate.INTERFACE]]
    return {'schema': gate.NATIVE_SCHEMA, 'phase': gate.PHASE, 'nonce': nonce, 'status': 'passed',
            'units': gate.UNITS.copy(), 'analysis_api': gate.ANALYSIS_API,
            'cad_before': cad.copy(), 'cad_after': cad.copy(),
            'script_before': script.copy(), 'script_after': script.copy(),
            'snapshot': {'root_part_type': 'offline-part', 'bodies': bodies, 'named_groups': groups, 'shared_face_groups': [shared_face],
                         'shared_edge_groups': list(interface_edges.values())}}


def source_values(script):
    tree = ast.parse(script.read_text(encoding='ascii'))
    return {node.targets[0].id: ast.literal_eval(node.value) for node in tree.body if isinstance(node, ast.Assign)}


class NativeCadGateTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.cad = self.root / 'fixture.scdoc'
        self.cad.write_bytes(b'Offline synthetic fixture identity only')
        self.executable = self.root / 'SpaceClaim.exe'
        self.executable.write_bytes(b'Not a native executable. Mock launcher only')
        self.run_dir = self.root / 'new run'

    def fake_launch(self, mutate=None, modify_cad=False, modify_script=False,
                    post_write=None, launch_error=False):
        def launch(executable, script, raw, timeout):
            constants = source_values(script)
            self.assertEqual((executable, timeout), (self.executable, 180))
            self.assertEqual(Path(constants['CAD']), self.cad)
            self.assertEqual(Path(constants['SCRIPT']), script)
            self.assertEqual(Path(constants['REPORT']), raw)
            result = synthetic_observation(constants['NONCE'], gate.file_ref(self.cad), gate.file_ref(script))
            if mutate:
                mutate(result)
            if modify_cad:
                self.cad.write_bytes(b'changed CAD')
            if modify_script:
                script.write_text('changed script', encoding='ascii')
            raw.write_text(json.dumps(result), encoding='utf-8')
            if post_write:
                post_write(raw)
            if launch_error:
                raise RuntimeError('Offline mocked process failure')
            return result
        return launch

    def run_mocked(self, **options):
        with patch.object(gate, '_launch', self.fake_launch(**options)):
            return gate.run_gate(self.cad, self.executable, self.run_dir, 180)

    def test_offline_geometry_and_native_observation_identity_contract(self):
        result = self.run_mocked()
        self.assertEqual(result['status'], 'passed')
        self.assertEqual(result['cad_before'], result['cad_after'])
        self.assertEqual(result['script_before'], result['script_after'])
        self.assertEqual(result['native_observation'], result['native_observation_after'])
        self.assertEqual(result['measurements']['signed_normal_clearance_mm'], 0)
        self.assertEqual(result['measurements']['signed_body_bbox_clearance_mm'], 0)
        self.assertEqual(result['measurements']['shared_edge_group_count'], 4)
        self.assertEqual(result['measurements']['interface_outward_normals'],
                         {'fluid': (0, -1, 0), 'solid': (0, 1, 0)})
        source = (self.run_dir / 'native-reopen.py').read_text(encoding='ascii')
        self.assertIn('DocumentOpen.Execute(CAD)', source)
        self.assertIn('analysis.SharedFaceGroups', source)
        self.assertIn('analysis.SharedEdgeGroups', source)
        self.assertNotIn('DocumentSave', source)
        self.assertNotIn('ForceShare', source)
        with self.assertRaises(FileExistsError):
            self.run_mocked()

    def test_coincident_match_without_native_sharing_fails(self):
        result = self.run_mocked(mutate=lambda r: r['snapshot'].update(shared_face_groups=[]))
        self.assertEqual(result['status'], 'failed')
        self.assertIn('one native shared face group', result['error'])
        self.assertTrue(Path(result['native_observation']['path']).is_file())

    def test_bad_measurements_and_membership(self):
        def body(r, i=0):
            return r['snapshot']['bodies'][i]

        def face(r):
            return body(r)['faces'][2]

        def shared(r):
            return r['snapshot']['shared_face_groups'][0]

        mutations = {
            'same-side normal': lambda r: face(r).update(is_reversed=False),
            'open body': lambda r: body(r).update(is_closed=False),
            'foreign body parent': lambda r: body(r).update(root_owned=False),
            'same-name bodies': lambda r: body(r, 1).update(name='fluid'),
            'duplicate named groups': lambda r: r['snapshot']['named_groups'][1].update(name='inlet'),
            'duplicate shared face': lambda r: shared(r).__setitem__(1, shared(r)[0]),
            'foreign shared face': lambda r: shared(r)[1].update(id='foreign-face'),
            'same owner shared face': lambda r: shared(r)[1].update(owner='fluid'),
            'duplicate face id': lambda r: face(r).update(id=body(r)['faces'][0]['id']),
            'foreign named selection': lambda r: r['snapshot']['named_groups'][0]['members'][0].update(id=None),
            'wrong shared perimeter': lambda r: r['snapshot']['shared_edge_groups'][0][1].update(id='another-edge'),
            'missing shared perimeter': lambda r: r['snapshot'].update(shared_edge_groups=[]),
            'missing area': lambda r: face(r).update(area_mm2=40),
            'units': lambda r: r['units'].update(native_volume='mm3'),
            'volume': lambda r: body(r).update(volume_mm3=4e-6),
            'infinite volume': lambda r: body(r).update(volume_mm3=float('inf')),
            'bool volume': lambda r: body(r).update(volume_mm3=True),
            'NaN center': lambda r: body(r)['center_mm'].__setitem__(0, float('nan')),
            'microscopic gap': lambda r: body(r)['bbox_mm'].__setitem__(1, 1e-6),
            'microscopic overlap': lambda r: body(r)['bbox_mm'].__setitem__(1, -1e-6),
            'wrong nonce': lambda r: r.update(nonce='other run'),
            'native failed acquisition': lambda r: r.update(status='failed'),
            'fake CAD hash': lambda r: r['cad_before'].update(sha256='0' * 64),
            'fake script hash': lambda r: r['script_after'].update(sha256='0' * 64),
        }
        cad = gate.file_ref(self.cad)
        script = gate.file_ref(self.executable)
        for name, mutate in mutations.items():
            with self.subTest(name=name):
                observation = synthetic_observation('nonce', cad, script)
                mutate(observation)
                with self.assertRaises(ValueError):
                    gate.validate_observation(observation, 'nonce', cad, script)

    def test_interface_plane_clearance_uses_both_measured_planes(self):
        cad = gate.file_ref(self.cad)
        script = gate.file_ref(self.executable)
        for sign in (-1, 1):
            observation = synthetic_observation('nonce', cad, script)
            fluid, solid = observation['snapshot']['bodies']
            fluid_plane = fluid['faces'][2]['plane_origin_mm']
            solid_plane = solid['faces'][3]['plane_origin_mm']
            with self.subTest(sign=sign):
                offset = sign * 0.3 * gate.CONTACT_TOL_MM
                fluid_plane[1], solid_plane[1] = offset, -offset
                measured = gate.validate_observation(observation, 'nonce', cad, script)
                self.assertEqual(measured['signed_normal_clearance_mm'], 2 * offset)
                self.assertEqual(measured['signed_body_bbox_clearance_mm'], 0)
                fluid_plane[1], solid_plane[1] = 2 * offset, -2 * offset
                with self.assertRaisesRegex(ValueError, 'Native interface plane clearance'):
                    gate.validate_observation(observation, 'nonce', cad, script)

    def test_shared_edge_identity_cannot_be_reused_by_a_remote_segment(self):
        cad = gate.file_ref(self.cad)
        script = gate.file_ref(self.executable)
        observation = synthetic_observation('nonce', cad, script)
        snapshot = observation['snapshot']
        fluid = snapshot['bodies'][0]
        interface_id = fluid['faces'][2]['edges'][0]['id']
        remote_id = fluid['faces'][3]['edges'][1]['id']
        for face in fluid['faces']:
            for edge in face['edges']:
                if edge['id'] == interface_id:
                    edge['id'] = remote_id
        for group in snapshot['shared_edge_groups']:
            for edge in group:
                if edge['id'] == interface_id:
                    edge['id'] = remote_id
        with self.assertRaisesRegex(ValueError, 'native edge identities'):
            gate.validate_observation(observation, 'nonce', cad, script)

    def test_adjacent_faces_must_identify_the_same_perimeter_edge(self):
        cad = gate.file_ref(self.cad)
        script = gate.file_ref(self.executable)
        observation = synthetic_observation('nonce', cad, script)
        observation['snapshot']['bodies'][0]['faces'][3]['edges'][0]['id'] = 'split-native-edge'
        with self.assertRaisesRegex(ValueError, 'native edge identities'):
            gate.validate_observation(observation, 'nonce', cad, script)

    def test_preserve_failed_acquisition_and_file_identity(self):
        result = self.run_mocked(launch_error=True)
        self.assertEqual(result['status'], 'failed')
        self.assertIn('process failure', result['error'])
        self.assertTrue(Path(result['native_observation_path']).is_file())
        self.assertEqual(result['cad_before'], result['cad_after'])

    def test_changed_cad_detected_outside_native_report(self):
        result = self.run_mocked(modify_cad=True)
        self.assertEqual(result['status'], 'failed')
        self.assertNotEqual(result['cad_before'], result['cad_after'])
        self.assertIn('cad file identity', result['identity_error'])

    def test_changed_script_detected_outside_native_report(self):
        result = self.run_mocked(modify_script=True)
        self.assertEqual(result['status'], 'failed')
        self.assertNotEqual(result['script_before'], result['script_after'])
        self.assertIn('script file identity', result['identity_error'])

    def test_forged_json_different_from_launcher_return_fails(self):
        def tamper(raw):
            text = raw.read_text(encoding='utf-8')
            raw.write_text(text.replace('4000', '4001'), encoding='utf-8')

        result = self.run_mocked(post_write=tamper)
        self.assertEqual(result['status'], 'failed')
        self.assertIn('report changed', result['error'])

    def test_launcher_integer_cannot_bind_to_boolean_in_reread_report(self):
        def use_integer(report):
            report['snapshot']['bodies'][0]['is_closed'] = 1

        def use_boolean(raw):
            report = json.loads(raw.read_text(encoding='utf-8'))
            report['snapshot']['bodies'][0]['is_closed'] = True
            raw.write_text(json.dumps(report), encoding='utf-8')

        result = self.run_mocked(mutate=use_integer, post_write=use_boolean)
        self.assertEqual(result['status'], 'failed')
        self.assertIn('report changed', result['error'])

    def test_forged_json_with_duplicate_key_fails(self):
        def tamper(raw):
            text = raw.read_text(encoding='utf-8')
            raw.write_text('{"status":"passed",' + text[1:], encoding='utf-8')

        result = self.run_mocked(post_write=tamper)
        self.assertEqual(result['status'], 'failed')
        self.assertIn('Duplicate JSON key', result['error'])


if __name__ == '__main__':
    unittest.main()
