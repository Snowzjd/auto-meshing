#!/usr/bin/env python3
"""Independently reopen the AM-04-02 two-block fixture in SpaceClaim V21."""
import argparse
import json
from pathlib import Path
import uuid

from am04_geometry import (CAD_AREA_TOL_MM2, CAD_LENGTH_TOL_MM, CAD_VOLUME_TOL_MM3,
                           NORMAL_TOL, file_ref, near, number, read_json_record, vector)

NATIVE_SCHEMA = 'am04-02-native-cad-observation-v1'
GATE_SCHEMA = 'am04-02-native-cad-gate-v1'
PHASE = 'independent_read_only_reopen'
UNITS = {'native_length': 'm', 'native_area': 'm2', 'native_volume': 'm3',
         'length_to_mm': 1e3, 'area_to_mm2': 1e6, 'volume_to_mm3': 1e9}
ANALYSIS_API = 'Part.Analysis.SharedFaceGroups/SharedEdgeGroups'
# Tighten contact comparison to numerical roundoff; bbox dimension tolerance
# must not accept a physically separated or intersecting pair of planes.
CONTACT_TOL_MM = 1e-8
BOUNDS = {'fluid': (0, 0, 0, 40, 10, 10), 'solid': (0, -2, 0, 40, 0, 10)}
INTERFACE = 'fluid_solid_interface'
GROUPS = {
    'inlet': [('fluid', 0, 0)], 'outlet': [('fluid', 0, 1)],
    'fluid_ymax': [('fluid', 1, 1)], 'fluid_zmin': [('fluid', 2, 0)],
    'fluid_zmax': [('fluid', 2, 1)], 'solid_xmin': [('solid', 0, 0)],
    'solid_xmax': [('solid', 0, 1)], 'solid_ymin': [('solid', 1, 0)],
    'solid_zmin': [('solid', 2, 0)], 'solid_zmax': [('solid', 2, 1)],
    INTERFACE: [('fluid', 1, 0), ('solid', 1, 1)],
}

NATIVE = r'''
import hashlib
import json
import math
import traceback
from System.IO import FileAccess, FileMode, FileStream, StreamWriter
from SpaceClaim.Api.V21 import *


def file_record(path):
    digest = hashlib.sha256()
    size = 0
    with open(path, 'rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(chunk)
            size += len(chunk)
    if not size:
        raise ValueError('Empty file: ' + path)
    return dict(path=path, bytes=size, sha256=digest.hexdigest())


def finite(raw):
    value = float(raw)
    if math.isnan(value) or math.isinf(value):
        raise ValueError('Nonfinite native measurement')
    return value


def xyz(point, scale):
    return [finite(v * scale) for v in (point.X, point.Y, point.Z)]


def bbox(shape):
    try:
        box = shape.GetBoundingBox(Matrix.Identity, True)
    except TypeError:
        box = shape.GetBoundingBox(Matrix.Identity)
    return xyz(box.MinCorner, 1e3) + xyz(box.MaxCorner, 1e3)


def match_objects(objects, value, owner):
    # Identity is local to this document. Never match by names or coordinates.
    return [key for native, parent, key in objects if native == value and parent == owner]


def member_ref(objects, member):
    owner = getattr(member, 'Parent', None)
    matches = match_objects(objects, member, owner)
    return {'id': matches[0] if len(matches) == 1 else None,
            'owner': str(getattr(owner, 'Name', ''))}


def geometry(root, snapshot):
    faces, edges = [], []
    for body_index, body in enumerate(root.GetAllBodies()):
        shape = body.Shape
        parent = body.Parent
        record = {'name': str(body.Name), 'bbox_mm': bbox(shape),
                  'is_closed': bool(shape.IsClosed), 'root_owned': parent == root,
                  'parent_part_type': str(parent.GetType().FullName),
                  'center_mm': xyz(body.MassProperties.PrincipleAxes.Origin, 1e3),
                  'volume_mm3': finite(shape.Volume * 1e9), 'faces': []}
        snapshot['bodies'].append(record)
        for face_index, face in enumerate(body.Faces):
            key = 'b%d.f%d' % (body_index, face_index)
            faces.append((face, body, key))
            shape = face.Shape
            plane = shape.Geometry
            surface = str(plane.GetType().Name)
            result = {'id': key, 'surface_type': surface, 'bbox_mm': bbox(shape),
                      'area_mm2': finite(shape.Area * 1e6), 'edges': []}
            record['faces'].append(result)
            if surface == 'Plane':
                result['plane_origin_mm'] = xyz(plane.Frame.Origin, 1e3)
                result['plane_normal'] = xyz(plane.Frame.DirZ, 1.0)
                result['is_reversed'] = bool(shape.IsReversed)
            for edge in face.Edges:
                matches = match_objects(edges, edge, body)
                if len(matches) > 1:
                    raise ValueError('Nonunique native edge identity')
                if matches:
                    edge_key = matches[0]
                else:
                    edge_key = 'b%d.e%d' % (body_index, len(edges))
                    edges.append((edge, body, edge_key))
                edge_shape = edge.Shape
                result['edges'].append({'id': edge_key, 'bbox_mm': bbox(edge_shape),
                                        'curve_type': str(edge_shape.Geometry.GetType().Name)})
    return faces, edges


def read_open_document(snapshot):
    if list(GetRootPart().GetAllBodies()) or list(WindowHelper.GetGroups()):
        raise ValueError('Expected a fresh, empty SpaceClaim session')
    opened = DocumentOpen.Execute(CAD)
    if opened is not None and not opened.Success:
        raise RuntimeError('SpaceClaim DocumentOpen failed')
    root = GetRootPart()
    snapshot['root_part_type'] = str(root.GetType().FullName)
    faces, edges = geometry(root, snapshot)
    for named in WindowHelper.GetGroups():
        snapshot['named_groups'].append({'name': str(named.Name), 'members':
                                        [member_ref(faces, member) for member in named.Members]})
    analysis = root.Analysis
    snapshot['shared_face_groups'] = [[member_ref(faces, member) for member in group]
                                      for group in analysis.SharedFaceGroups]
    snapshot['shared_edge_groups'] = [[member_ref(edges, member) for member in group]
                                      for group in analysis.SharedEdgeGroups]


def run():
    report = {'schema': SCHEMA, 'phase': PHASE, 'status': 'failed', 'nonce': NONCE,
              'units': UNITS, 'analysis_api': ANALYSIS_API, 'snapshot':
              {'bodies': [], 'named_groups': [], 'shared_face_groups': None, 'shared_edge_groups': None}}
    try:
        report['cad_before'] = file_record(CAD)
        report['script_before'] = file_record(SCRIPT)
        read_open_document(report['snapshot'])
    except Exception:
        report['error'] = traceback.format_exc()
    try:
        report['cad_after'] = file_record(CAD)
        report['script_after'] = file_record(SCRIPT)
        if (report['cad_after'] != report['cad_before'] or report['script_after'] != report['script_before']):
            raise ValueError('CAD or script changed during native reopen')
    except Exception:
        report['identity_error'] = traceback.format_exc()
    if 'error' not in report and 'identity_error' not in report:
        # Existing run_spaceclaim launcher requires passed. Only acquisition
        # passed at this point. The host separately decides the CAD gate.
        report['status'] = 'passed'
    stream = FileStream(REPORT, FileMode.CreateNew, FileAccess.Write)
    try:
        writer = StreamWriter(stream)
        try:
            writer.Write(json.dumps(report, indent=2, sort_keys=True, allow_nan=False))
        finally:
            writer.Dispose()
    finally:
        stream.Dispose()
    if report['status'] != 'passed':
        raise RuntimeError(report.get('error', report.get('identity_error')))


run()
'''


def _face_bounds(bounds, axis, end):
    result = list(bounds)
    result[axis] = result[axis + 3] = bounds[axis + end * 3]
    return result


def _edge_specs(face_bounds, axis):
    tangents = [i for i in range(3) if i != axis]
    return {(i, end): _face_bounds(face_bounds, i, end) for i in tangents for end in (0, 1)}


def _single_match(bounds, options, label):
    matches = [key for key, expected in options.items()
               if all(abs(a - b) <= CAD_LENGTH_TOL_MM for a, b in zip(bounds, expected))]
    if len(matches) != 1:
        raise ValueError('Missing or ambiguous ' + label)
    return matches[0]


def _key(record, label):
    key = record['id']
    if type(key) is not str or not key:
        raise ValueError('Missing or foreign native ' + label + ' reference')
    return key


def _measure_body(body):
    name = body['name']
    if body['is_closed'] is not True or body['root_owned'] is not True:
        raise ValueError(name + ' must be a closed solid in the native analysis part')
    bounds = vector(body['bbox_mm'], 6, name + ' bbox')
    near(bounds, BOUNDS[name], name + ' bbox vs fixture')
    spans = [bounds[i + 3] - bounds[i] for i in range(3)]
    center = vector(body['center_mm'], 3, name + ' native center')
    near(center, [bounds[i] + spans[i] / 2 for i in range(3)], name + ' center')
    volume = number(body['volume_mm3'], name + ' volume', positive=True)
    near([volume], [spans[0] * spans[1] * spans[2]], name + ' rectangular volume', CAD_VOLUME_TOL_MM3)
    if len(body['faces']) != 6:
        raise ValueError(name + ' requires six native faces')
    faces, edge_incidence = {}, {}
    targets = {(axis, end): _face_bounds(bounds, axis, end) for axis in range(3) for end in (0, 1)}
    for face in body['faces']:
        key = _key(face, 'face')
        if face['surface_type'] != 'Plane' or type(face['is_reversed']) is not bool:
            raise ValueError('Expected a plane with native orientation: ' + key)
        face_bounds = vector(face['bbox_mm'], 6, key + ' bbox')
        axis, end = _single_match(face_bounds, targets, key + ' rectangle')
        position = (name, axis, end)
        if position in faces:
            raise ValueError('Duplicate native face side: ' + key)
        orientation = -1 if face['is_reversed'] else 1
        normal = tuple(orientation * v for v in vector(face['plane_normal'], 3, key + ' plane normal'))
        near(normal, [2 * end - 1 if i == axis else 0 for i in range(3)],
             key + ' outward normal', NORMAL_TOL)
        origin = vector(face['plane_origin_mm'], 3, key + ' plane origin')
        near([origin[axis]], [face_bounds[axis]], key + ' plane coordinate', CONTACT_TOL_MM)
        area = number(face['area_mm2'], key + ' area', positive=True)
        tangents = [spans[i] for i in range(3) if i != axis]
        near([area], [tangents[0] * tangents[1]], key + ' area', CAD_AREA_TOL_MM2)
        edges, edge_specs = {}, _edge_specs(face_bounds, axis)
        for edge in face['edges']:
            edge_key = _key(edge, 'edge')
            edge_bounds = vector(edge['bbox_mm'], 6, edge_key + ' bbox')
            segment = _single_match(edge_bounds, edge_specs, edge_key + ' full perimeter edge')
            if edge['curve_type'] != 'Line' or segment in edges or edge_key in edges.values():
                raise ValueError('Wrong or duplicate perimeter edge: ' + edge_key)
            edges[segment] = edge_key
            incident_sides = frozenset(((axis, end), segment))
            edge_incidence.setdefault(edge_key, []).append(incident_sides)
        if set(edges) != set(edge_specs):
            raise ValueError('Incomplete perimeter: ' + key)
        faces[position] = {'id': key, 'normal': normal, 'plane_mm': origin[axis],
                           'bbox_mm': face_bounds, 'area_mm2': area, 'edges': edges}
    if len(edge_incidence) != 12 or any(len(pairs) != 2 or pairs[0] != pairs[1]
                                       for pairs in edge_incidence.values()):
        raise ValueError(name + ' native edge identities must match each pair of incident face sides')
    return bounds, faces


def _members(actual, expected, label):
    members = [(_key(member, label), member['owner']) for member in actual]
    if len(members) != len(expected) or set(members) != set(expected):
        raise ValueError('Wrong, duplicate or foreign members for ' + label)


def _topology(snapshot, faces):
    if len(snapshot['named_groups']) != len(GROUPS):
        raise ValueError('Expected exactly eleven native named groups')
    groups = {group['name']: group['members'] for group in snapshot['named_groups']}
    if set(groups) != set(GROUPS):
        raise ValueError('Missing, duplicate or wrong native named groups')
    for group, positions in GROUPS.items():
        _members(groups[group], [(faces[pos]['id'], pos[0]) for pos in positions], group)
    fluid, solid = [faces[pos] for pos in GROUPS[INTERFACE]]
    shared_faces = snapshot['shared_face_groups']
    if type(shared_faces) is not list or len(shared_faces) != 1:
        raise ValueError('Expected exactly one native shared face group')
    _members(shared_faces[0], [(fluid['id'], 'fluid'), (solid['id'], 'solid')], 'shared face')
    shared_edges = snapshot['shared_edge_groups']
    if type(shared_edges) is not list or len(shared_edges) != 4:
        raise ValueError('Expected exactly four native shared edge groups')
    expected_edges = {frozenset(((fluid['edges'][segment], 'fluid'), (solid['edges'][segment], 'solid')))
                      for segment in fluid['edges']}
    for group in shared_edges:
        pair = frozenset((_key(member, 'shared edge'), member['owner']) for member in group)
        if len(group) != 2 or pair not in expected_edges:
            raise ValueError('Wrong, duplicate or foreign native shared edge group')
        expected_edges.remove(pair)
    return fluid, solid


def _canonical_json(data):
    return json.dumps(data, sort_keys=True, separators=(',', ':'), allow_nan=False)


def validate_observation(report, nonce, cad, script):
    """Check geometry and topology for this run's specific source files."""
    try:
        _canonical_json(report)
        if (report['schema'] != NATIVE_SCHEMA or report['phase'] != PHASE or report['nonce'] != nonce
                or report['units'] != UNITS or report['analysis_api'] != ANALYSIS_API
                or report['status'] != 'passed' or {'error', 'identity_error'} & set(report)):
            raise ValueError('Wrong native observation schema, run, units, API or acquisition status')
        for label, expected in [('cad', cad), ('script', script)]:
            if any(report[label + '_' + when] != expected for when in ('before', 'after')):
                raise ValueError(label + ' identity mismatch in native observation')
        snapshot = report['snapshot']
        bodies = snapshot['bodies']
        if len(bodies) != 2 or {body['name'] for body in bodies} != set(BOUNDS):
            raise ValueError('Expected two independently named bodies fluid and solid')
        bounds, faces = {}, {}
        for body in bodies:
            if body['parent_part_type'] != snapshot['root_part_type']:
                raise ValueError('Native body parent type differs from the queried analysis part')
            bounds[body['name']], body_faces = _measure_body(body)
            faces.update(body_faces)
        if len({face['id'] for face in faces.values()}) != 12:
            raise ValueError('Duplicate native face identity')
        fluid, solid = _topology(snapshot, faces)
        near(fluid['bbox_mm'], (0, 0, 0, 40, 0, 10), 'fluid interface extent')
        near(fluid['bbox_mm'], solid['bbox_mm'], 'coincident interface extent', CONTACT_TOL_MM)
        near([fluid['area_mm2'], solid['area_mm2']], [400, 400], 'interface areas', CAD_AREA_TOL_MM2)
        near(fluid['normal'], [-v for v in solid['normal']], 'opposed interface normals', NORMAL_TOL)
        plane_gap = fluid['plane_mm'] - solid['plane_mm']
        body_gap = bounds['fluid'][1] - bounds['solid'][4]
        near([plane_gap], [0], f'Native interface plane clearance ({plane_gap:.12g} mm)', CONTACT_TOL_MM)
        near([body_gap], [0], f'Native body bbox clearance ({body_gap:.12g} mm)', CONTACT_TOL_MM)
        near([fluid['plane_mm'], solid['plane_mm']], [0, 0], 'y=0 contact', CONTACT_TOL_MM)
        return {'classification': 'Exact CAD body names fluid/solid plus verified rectangular geometry, '
                                  'named face ownership and native shared topology',
                'body_names': sorted(bounds), 'named_groups': sorted(GROUPS),
                'shared_face_group_count': 1, 'shared_edge_group_count': 4,
                'interface_area_mm2': {'fluid': fluid['area_mm2'], 'solid': solid['area_mm2']},
                'interface_plane_mm': {'fluid_y': fluid['plane_mm'], 'solid_y': solid['plane_mm']},
                'interface_outward_normals': {'fluid': fluid['normal'], 'solid': solid['normal']},
                'signed_normal_clearance_mm': plane_gap, 'signed_body_bbox_clearance_mm': body_gap,
                'contact_tolerance_mm': CONTACT_TOL_MM,
                'geometry_contact': 'touching rectangular blocks without gap or volume overlap '
                                    'within the reported contact tolerance'}
    except (AttributeError, IndexError, KeyError, TypeError, OverflowError) as exc:
        raise ValueError('Malformed native observation: ' + str(exc)) from exc


def _script_text(cad, script, report, nonce):
    values = {'CAD': str(cad), 'SCRIPT': str(script), 'REPORT': str(report), 'NONCE': nonce,
              'SCHEMA': NATIVE_SCHEMA, 'PHASE': PHASE, 'UNITS': UNITS, 'ANALYSIS_API': ANALYSIS_API}
    # Unicode literals keep non-ASCII path components intact in IronPython 2.
    literals = [name + ' = ' + ('u' + ascii(value) if type(value) is str else repr(value))
                for name, value in values.items()]
    return '# SpaceClaim V21 / IronPython 2.7\n' + '\n'.join(literals) + '\n' + NATIVE


def _launch(executable, script, report, timeout):
    # The existing launcher imports the Fluent-side project dependencies.
    from run_v221_native_cad_benchmark import run_spaceclaim
    return run_spaceclaim(executable, script, report, timeout)


def run_gate(cad, executable, run_dir, timeout):
    paths = [Path(path) for path in (cad, executable, run_dir)]
    if any(not path.is_absolute() for path in paths) or type(timeout) is not int or timeout < 1:
        raise ValueError('CAD, executable and run directory must be absolute; timeout must be a positive integer')
    cad, executable, run_dir = (path.resolve() for path in paths)
    if cad.suffix.lower() != '.scdoc' or not cad.is_file() or not executable.is_file():
        raise ValueError('Expected an existing native .scdoc and SpaceClaim executable')
    run_dir.mkdir(parents=True, exist_ok=False)
    script = run_dir / 'native-reopen.py'
    raw = run_dir / 'native-observation.json'
    nonce = uuid.uuid4().hex
    result = {'schema': GATE_SCHEMA, 'status': 'failed', 'phase': PHASE, 'nonce': nonce,
              'spaceclaim': str(executable), 'native_observation_path': str(raw)}
    try:
        result['cad_before'] = file_ref(cad)
        with script.open('x', encoding='ascii', newline='\n') as stream:
            stream.write(_script_text(cad, script, raw, nonce))
        result['script_before'] = file_ref(script)
        native = _launch(executable, script, raw, timeout)
        observation, result['native_observation'] = read_json_record(raw)
        if _canonical_json(observation) != _canonical_json(native):
            raise ValueError('Native report changed between process return and validation')
        result['measurements'] = validate_observation(observation, nonce, result['cad_before'], result['script_before'])
    except Exception as exc:
        result['error'] = type(exc).__name__ + ': ' + str(exc)
    identity_errors = []
    for label, path in [('cad', cad), ('script', script), ('native_observation', raw)]:
        try:
            prior = result.get(label + '_before', result.get(label))
            if path.is_file():
                current = result[label + '_after'] = file_ref(path)
                if prior is not None and current != prior:
                    raise ValueError(label + ' file identity changed during gate')
            elif prior is not None:
                raise ValueError(label + ' disappeared during gate')
        except (OSError, ValueError) as exc:
            identity_errors.append(type(exc).__name__ + ': ' + str(exc))
    if identity_errors:
        result['identity_error'] = '\n'.join(identity_errors)
    if 'measurements' in result and 'error' not in result and 'identity_error' not in result:
        result['status'] = 'passed'
    with (run_dir / 'cad-gate.json').open('x', encoding='utf-8') as stream:
        json.dump(result, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write('\n')
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cad', type=Path, required=True)
    parser.add_argument('--spaceclaim', type=Path, required=True)
    parser.add_argument('--run-dir', type=Path, required=True)
    parser.add_argument('--timeout', type=int, default=180)
    args = parser.parse_args()
    try:
        result = run_gate(args.cad, args.spaceclaim, args.run_dir, args.timeout)
    except (OSError, ValueError) as exc:
        parser.exit(2, str(exc) + '\n')
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0 if result['status'] == 'passed' else 1


if __name__ == '__main__':
    raise SystemExit(main())
