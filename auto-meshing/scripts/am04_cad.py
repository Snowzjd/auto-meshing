#!/usr/bin/env python3
'''Emit V21 build/reopen scripts; issue a contract only from checked reopen measurements.

No CAD host is launched here. The five returned paths have the legacy names
and can be used with the existing host's independent run_spaceclaim calls.
'''
import argparse
import json
from pathlib import Path

from am04_geometry import (CAD_AREA_TOL_MM2, CAD_LENGTH_TOL_MM, CAD_VOLUME_TOL_MM3,
                           NORMAL_TOL, SCHEMA, SIDES, file_ref, near, number,
                           read_json_record, validate_geometry, validate_ref, vector)

REPORT_SCHEMA = 'am04-v21-native-measurement-v1'
API_UNITS = {'native_length': 'm', 'native_area': 'm2', 'native_volume': 'm3',
             'length_to_mm': 1e3, 'area_to_mm2': 1e6, 'volume_to_mm3': 1e9,
             'mass_at_unit_density_to_mm3': 1e9}

# IronPython 2.7 source. Shape values are SI even when the document displays mm.
COMMON = r'''
import hashlib
import json
import math
import os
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
    if size == 0:
        raise ValueError('Empty file: ' + path)
    return dict(path=path, bytes=size, sha256=digest.hexdigest())


def finite(value):
    value = float(value)
    if math.isnan(value) or math.isinf(value):
        raise ValueError('Nonfinite native measurement')
    return value


def xyz(point, scale):
    return [finite(v * scale) for v in (float(point.X), float(point.Y), float(point.Z))]


def bbox(shape):
    try:
        box = shape.GetBoundingBox(Matrix.Identity, True)
    except TypeError:
        box = shape.GetBoundingBox(Matrix.Identity)
    return xyz(box.MinCorner, 1000.0) + xyz(box.MaxCorner, 1000.0)


def midpoint(bounds):
    return [bounds[i] + (bounds[i + 3] - bounds[i]) / 2.0 for i in range(3)]


def close(a, b):
    return len(a) == len(b) and all(abs(v - w) <= LENGTH_TOL for v, w in zip(a, b))


def only_body():
    bodies = list(GetRootPart().GetAllBodies())
    if len(bodies) != 1:
        raise ValueError('Expected one body')
    return bodies[0]


def measure_faces(body, bounds):
    faces = list(body.Faces)
    if len(faces) != 6:
        raise ValueError('Expected six faces')
    by_name, measures = {}, {}
    for face in faces:
        shape = face.Shape
        plane = shape.Geometry
        if plane.GetType().Name != 'Plane':
            raise ValueError('Only actual native planes are supported')
        normal = xyz(plane.Frame.DirZ, 1.0)
        origin = xyz(plane.Frame.Origin, 1000.0)
        axis = max(range(3), key=lambda i: abs(normal[i]))
        if (abs(abs(normal[axis]) - 1.0) > NORMAL_TOL or
                any(abs(normal[i]) > NORMAL_TOL for i in range(3) if i != axis)):
            raise ValueError('Noncardinal native plane')
        bounds_face = bbox(shape)
        candidates = []
        for name, (_, side_axis, end) in SIDES.items():
            if side_axis != axis:
                continue
            coordinate = bounds[axis + 3 * end]
            expected = list(bounds)
            expected[axis] = expected[axis + 3] = coordinate
            if close(bounds_face, expected) and close([origin[axis]], [coordinate]):
                candidates.append(name)
        if len(candidates) != 1 or candidates[0] in by_name:
            raise ValueError('Missing, duplicate, partial or ambiguous rectangular face')
        name = candidates[0]
        edges = list(face.Edges)
        if len(edges) != 4:
            raise ValueError('Expected four edges: ' + name)
        edge_details = []
        for edge in edges:
            edge_shape = edge.Shape
            curve_type = str(edge_shape.Geometry.GetType().Name)
            if curve_type != 'Line':
                raise ValueError('Nonlinear rectangle edge: ' + name)
            edge_details.append({'curve_type': curve_type, 'bbox_mm': bbox(edge_shape)})
        by_name[name] = face
        measures[name] = {'surface_type': 'Plane', 'normal': normal,
                          'plane_origin_mm': origin, 'bbox_mm': bounds_face,
                          'area_mm2': finite(float(shape.Area) * 1e6),
                          'bbox_center_mm': midpoint(bounds_face), 'edges': edge_details}
    return by_name, measures


def snapshot():
    body = only_body()
    if body.Name != 'fluid':
        raise ValueError('Body must be named fluid')
    shape = body.Shape
    bounds = bbox(shape)
    by_name, measures = measure_faces(body, bounds)
    groups = list(WindowHelper.GetGroups())
    named = dict((g.Name, g) for g in groups)
    if len(groups) != len(SIDES) or set(named) != set(SIDES):
        raise ValueError('Incorrect named face groups')
    for name, group in named.items():
        members = list(group.Members)
        if len(members) != 1 or set(members) != set([by_name[name]]):
            raise ValueError('Incorrect face membership: ' + name)
        measures[name]['count'] = len(members)
    mass = body.MassProperties
    return {'bodies': {'fluid': {'bbox_mm': bounds, 'face_count': len(by_name),
                                 'dimensions_mm': [bounds[i + 3] - bounds[i] for i in range(3)],
                                 'volume_mm3': finite(float(shape.Volume) * 1e9),
                                 'mass_at_unit_density_mm3': finite(float(mass.Mass) * 1e9),
                                 'center_mm': xyz(mass.PrincipleAxes.Origin, 1000.0),
                                 'bbox_center_mm': midpoint(bounds)}},
            'groups': measures}


def run(action, phase):
    if os.path.exists(REPORT):
        raise ValueError('Refusing to overwrite a native report')
    report = {'schema': REPORT_SCHEMA, 'phase': phase, 'model': MODEL,
              'status': 'failed', 'units': API_UNITS}
    try:
        script = file_record(SCRIPT)
        if list(GetRootPart().GetAllBodies()) or list(WindowHelper.GetGroups()):
            raise ValueError('Expected a fresh empty document')
        report['snapshot'], report['cad'] = action()
        if file_record(SCRIPT) != script:
            raise ValueError('Script changed during native operation')
        report['script'] = script
        report['status'] = 'passed'
    except Exception:
        report['error'] = traceback.format_exc()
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
        raise RuntimeError(report['error'])
'''

BUILD = r'''
def build():
    if os.path.exists(MODEL):
        raise ValueError('Refusing to overwrite native CAD')
    xyz_m = [value * 0.001 for value in REQUEST_MM]
    result = BlockBody.Create(Point.Create(0.0, 0.0, 0.0),
                              Point.Create(*xyz_m), ExtrudeType.ForceIndependent)
    if not result.Success or result.CreatedBody is None:
        raise RuntimeError('Block creation failed')
    body = only_body()
    if not RenameObject.Execute(BodySelection.Create(body), 'fluid').Success:
        raise RuntimeError('Body rename failed')
    faces, _ = measure_faces(body, bbox(body.Shape))
    for name in sorted(faces):
        group = NamedSelection.Create(FaceSelection.Create(faces[name]), Selection.Empty())
        if not group.Success or group.CreatedNamedSelection is None:
            raise RuntimeError('Group creation failed: ' + name)
        if not NamedSelection.Rename(group.CreatedNamedSelection.Name, name).Success:
            raise RuntimeError('Group rename failed: ' + name)
    measured = snapshot()
    if not close(measured['bodies']['fluid']['dimensions_mm'], REQUEST_MM):
        raise ValueError('Native build spans disagree with request')
    if os.path.exists(MODEL):
        raise ValueError('Refusing to overwrite native CAD')
    DocumentSave.Execute(MODEL)
    return measured, file_record(MODEL)


run(build, 'build')
'''

REOPEN = r'''
def reopen():
    before = file_record(MODEL)
    opened = DocumentOpen.Execute(MODEL)
    if opened is not None and not opened.Success:
        raise RuntimeError('Native open failed')
    measured = snapshot()
    if file_record(MODEL) != before:
        raise ValueError('Native CAD changed during independent reopen')
    return measured, before


run(reopen, 'independent_reopen')
'''


def generate(output_dir, dimensions_mm):
    requested = vector(dimensions_mm, 3, 'requested dimensions_mm', positive=True)
    output = Path(output_dir).resolve()
    output.mkdir(parents=True, exist_ok=False)
    paths = {'model': output / 'single_duct.scdoc'}
    for phase, text in (('build', BUILD), ('reopen', REOPEN)):
        paths[phase + '_script'] = script = output / (phase + '.py')
        paths[phase + '_report'] = report = output / (phase + '-report.json')
        with script.open('x', encoding='ascii') as out:
            out.write('# SpaceClaim V21 / IronPython 2.7\n')
            for name, path in (('MODEL', paths['model']), ('SCRIPT', script), ('REPORT', report)):
                out.write(name + ' = u' + json.dumps(path.as_posix(), ensure_ascii=True) + '\n')
            for name, value in (('SIDES', SIDES), ('API_UNITS', API_UNITS), ('REPORT_SCHEMA', REPORT_SCHEMA),
                                ('LENGTH_TOL', CAD_LENGTH_TOL_MM), ('NORMAL_TOL', NORMAL_TOL)):
                out.write(name + ' = ' + repr(value) + '\n')
            if phase == 'build':
                out.write('REQUEST_MM = ' + repr(requested) + '\n')
            out.write(COMMON + text)
    return paths


def _match_ref(observed, expected, label):
    validate_ref(observed, label)
    if (Path(observed['path']).resolve() != Path(expected['path']) or
            any(observed[k] != expected[k] for k in ('sha256', 'bytes'))):
        raise ValueError(label + ' file identity mismatch')


def _midpoint(bounds):
    return tuple(bounds[i] + (bounds[i + 3] - bounds[i]) / 2 for i in range(3))


def _rect_edges(edges, face_bounds, axis, label):
    if type(edges) is not list or len(edges) != 4:
        raise ValueError('Expected four native edges: ' + label)
    desired = {}
    for ax in range(3):
        if ax != axis:
            for end in (0, 1):
                edge = list(face_bounds)
                edge[ax] = edge[ax + 3] = face_bounds[ax + end * 3]
                desired[ax, end] = edge
    matched = {}
    for edge in edges:
        if edge['curve_type'] != 'Line':
            raise ValueError('Nonlinear edge: ' + label)
        actual = vector(edge['bbox_mm'], 6, label + ' edge bbox')
        hits = [k for k, target in desired.items()
                if all(abs(a - b) <= CAD_LENGTH_TOL_MM for a, b in zip(actual, target))]
        if len(hits) != 1 or hits[0] in matched:
            raise ValueError('Incomplete, duplicate or ambiguous rectangle edge: ' + label)
        ax = hits[0][0]
        along = next(i for i in range(3) if i not in (axis, ax))
        if actual[along + 3] <= actual[along]:
            raise ValueError('Zero-span native edge: ' + label)
        matched[hits[0]] = actual
    return matched


def _native_geometry(report, report_ref, phase, cad, script, requested):
    if (report['schema'] != REPORT_SCHEMA or report['phase'] != phase or report['status'] != 'passed'
            or report['units'] != API_UNITS):
        raise ValueError('Wrong native report schema, phase, units or status: ' + phase)
    model = Path(report['model'])
    if not model.is_absolute() or model.resolve() != Path(cad['path']):
        raise ValueError('Native report model path mismatch')
    _match_ref(report['cad'], cad, phase + ' CAD')
    _match_ref(report['script'], script, phase + ' script')
    snapshot = report['snapshot']
    if set(snapshot['bodies']) != {'fluid'} or set(snapshot['groups']) != set(SIDES):
        raise ValueError('Expected one fluid body and six named groups')
    body = snapshot['bodies']['fluid']
    bounds = vector(body['bbox_mm'], 6, 'body bbox')
    dims = vector(body['dimensions_mm'], 3, 'measured dimensions', positive=True)
    near(bounds, (0., 0., 0., *requested), 'native bbox vs requested')
    near(dims, requested, 'native spans vs requested')
    if type(body['face_count']) is not int or body['face_count'] != 6:
        raise ValueError('Expected six native faces')
    volume = body['volume_mm3']
    native_mass = number(body['mass_at_unit_density_mm3'], 'native unit-density mass', positive=True)
    near((native_mass,), (number(volume, 'native volume', positive=True),),
         'mass-equivalent volume vs shape volume', CAD_VOLUME_TOL_MM3)
    bbox_center = vector(body['bbox_center_mm'], 3, 'body bbox center')
    near(bbox_center, _midpoint(bounds), 'body bbox center')
    g = {'schema': SCHEMA, 'coordinate_unit': 'mm', 'dimensions_mm': list(dims),
         'bounds_mm': list(bounds), 'volume_mm3': volume, 'center_mm': body['center_mm'],
         'planes': {}, 'areas_mm2': {}, 'cad': cad, 'native_report': report_ref}
    face_details = {}
    for name, (_, axis, end) in SIDES.items():
        face = snapshot['groups'][name]
        if (type(face['count']) is not int or face['count'] != 1 or face['surface_type'] != 'Plane'):
            raise ValueError('Wrong native group membership or face geometry: ' + name)
        normal = vector(face['normal'], 3, name + ' normal')
        near(tuple(abs(v) for v in normal), tuple(float(i == axis) for i in range(3)),
             name + ' cardinal normal', NORMAL_TOL)
        plane = vector(face['plane_origin_mm'], 3, name + ' plane origin')[axis]
        nominal = bounds[axis + 3 * end]
        observed = vector(face['bbox_mm'], 6, name + ' bbox')
        target = list(bounds)
        target[axis] = target[axis + 3] = nominal
        near(observed, target, name + ' complete face bounds')
        near((observed[axis], observed[axis + 3]), (plane, plane), name + ' measured plane vs face bbox')
        center = vector(face['bbox_center_mm'], 3, name + ' bbox center')
        near(center, _midpoint(observed), name + ' bbox center')
        face_details[name] = (observed, center, _rect_edges(face['edges'], target, axis, name))
        g['planes'][name] = [axis, plane]
        g['areas_mm2'][name] = face['area_mm2']
    validate_geometry(g)
    return g, bbox_center, native_mass, face_details


def validate_reports(paths, requested):
    '''Check both native reports and their byte bindings; issue only reopened values.''' 
    requested = vector(requested, 3, 'requested dimensions_mm', positive=True)
    try:
        cad = file_ref(paths['model'])
        build_source, reopen_source = (file_ref(paths[key + '_script']) for key in ('build', 'reopen'))
        build, build_ref = read_json_record(paths['build_report'])
        reopen, reopen_ref = read_json_record(paths['reopen_report'])
        records = (cad, build_source, reopen_source, build_ref, reopen_ref)
        if len({r['path'] for r in records}) != len(records):
            raise ValueError('CAD, scripts and reports must be distinct files')
        bg, bc, bm, bf = _native_geometry(build, build_ref, 'build', cad, build_source, requested)
        rg, rc, rm, rf = _native_geometry(reopen, reopen_ref, 'independent_reopen', cad, reopen_source, requested)
        for field in ('dimensions_mm', 'bounds_mm', 'center_mm'):
            near(bg[field], rg[field], 'build/reopen ' + field)
        near(bc, rc, 'build/reopen bbox center')
        near((bg['volume_mm3'], bm), (rg['volume_mm3'], rm), 'build/reopen native volumes', CAD_VOLUME_TOL_MM3)
        for name in SIDES:
            near(bg['planes'][name], rg['planes'][name], 'build/reopen plane ' + name)
            near((bg['areas_mm2'][name],), (rg['areas_mm2'][name],), 'build/reopen area ' + name, CAD_AREA_TOL_MM2)
            bb, cb, be = bf[name]
            rb, cr, re = rf[name]
            near(bb, rb, 'build/reopen face bbox ' + name)
            near(cb, cr, 'build/reopen face bbox center ' + name)
            for edge in be:
                near(be[edge], re[edge], 'build/reopen rectangle edge ' + name)
        for record in records:
            if file_ref(record['path']) != record:
                raise ValueError('Native CAD, report or source changed during validation: ' + record['path'])
        return rg
    except (KeyError, TypeError, IndexError, AttributeError, OverflowError) as exc:
        raise ValueError('Malformed native CAD evidence: ' + str(exc)) from exc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--dimensions-mm', type=float, nargs=3, required=True, metavar=('L', 'W', 'H'))
    args = parser.parse_args()
    paths = generate(args.output_dir, args.dimensions_mm)
    print(json.dumps({k: str(v) for k, v in paths.items()}, indent=2))


if __name__ == '__main__':
    main()
