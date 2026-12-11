#!/usr/bin/env python3
"""Emit separate SpaceClaim V21 build and reopen scripts for the public duct."""
import argparse
import json
from pathlib import Path

BOUNDS = (0, 0, 0, 40, 10, 10)
PLANES = {'inlet': (0, 0), 'outlet': (0, 40),
          'wall_ymin': (1, 0), 'wall_ymax': (1, 10),
          'wall_zmin': (2, 0), 'wall_zmax': (2, 10)}


def face_bounds(name):
    axis, plane = PLANES[name]
    bounds = list(BOUNDS)
    bounds[axis] = bounds[axis + 3] = plane
    return bounds


COMMON = r'''
import json
import os
import traceback
from SpaceClaim.Api.V21 import *


def bbox(shape):
    try:
        box = shape.GetBoundingBox(Matrix.Identity, True)
    except TypeError:
        box = shape.GetBoundingBox(Matrix.Identity)
    return [float(v) * 1000.0 for p in (box.MinCorner, box.MaxCorner)
            for v in (p.X, p.Y, p.Z)]


def near(values, target):
    return len(values) == len(target) and all(abs(a - b) <= 0.0001
                                              for a, b in zip(values, target))


def duct_body():
    bodies = list(GetRootPart().GetAllBodies())
    if len(bodies) != 1:
        raise ValueError('Expected one body')
    body = bodies[0]
    volume = float(body.Shape.Volume) * 1e9
    if (not near(bbox(body.Shape), BOUNDS) or not abs(volume - 4000.0) <= 0.001
            or len(list(body.Faces)) != 6):
        raise ValueError('Duct body geometry mismatch')
    return body


def select_face(body, name):
    expected = list(BOUNDS)
    axis, coordinate = PLANES[name]
    expected[axis] = expected[axis + 3] = coordinate
    matches = [face for face in body.Faces if near(bbox(face.Shape), expected)]
    if len(matches) != 1:
        raise ValueError('Missing or ambiguous face: ' + name)
    return matches[0]


def snapshot():
    body = duct_body()
    if body.Name != 'fluid':
        raise ValueError('Body must be named fluid')
    groups = list(WindowHelper.GetGroups())
    by_name = dict((g.Name, g) for g in groups)
    if len(groups) != 6 or set(by_name) != set(PLANES):
        raise ValueError('Incorrect named face groups')
    details = {}
    for name in sorted(PLANES):
        members = list(by_name[name].Members)
        if len(members) != 1 or set(members) != set([select_face(body, name)]):
            raise ValueError('Incorrect face membership: ' + name)
        details[name] = {'count': 1, 'face_bbox_mm': [bbox(members[0].Shape)]}
    return {'bodies': {'fluid': {'bbox_mm': bbox(body.Shape),
                                 'volume_mm3': float(body.Shape.Volume) * 1e9,
                                 'face_count': len(list(body.Faces))}},
            'groups': details}


def run(action, phase):
    report = {'phase': phase, 'model': MODEL, 'status': 'failed'}
    try:
        if list(GetRootPart().GetAllBodies()) or list(WindowHelper.GetGroups()):
            raise ValueError('Expected a fresh empty document')
        report['snapshot'] = action()
        report['status'] = 'passed'
    except Exception:
        report['error'] = traceback.format_exc()
    with open(REPORT, 'w') as stream:
        json.dump(report, stream, indent=2, sort_keys=True)
    if report['status'] != 'passed':
        raise RuntimeError(report['error'])
'''

BUILD = r'''
def build():
    if os.path.exists(MODEL):
        raise ValueError('Refusing to overwrite native CAD')
    result = BlockBody.Create(Point.Create(0.0, 0.0, 0.0),
                              Point.Create(0.040, 0.010, 0.010),
                              ExtrudeType.ForceIndependent)
    if not result.Success or result.CreatedBody is None:
        raise RuntimeError('Block creation failed')
    body = duct_body()
    if not RenameObject.Execute(BodySelection.Create(body), 'fluid').Success:
        raise RuntimeError('Body rename failed')
    for name in sorted(PLANES):
        group = NamedSelection.Create(FaceSelection.Create(select_face(body, name)),
                                      Selection.Empty())
        if not group.Success or group.CreatedNamedSelection is None:
            raise RuntimeError('Group creation failed: ' + name)
        if not NamedSelection.Rename(group.CreatedNamedSelection.Name, name).Success:
            raise RuntimeError('Group rename failed: ' + name)
    result = snapshot()
    DocumentSave.Execute(MODEL)
    if not os.path.isfile(MODEL) or os.path.getsize(MODEL) == 0:
        raise RuntimeError('Native save produced no model')
    return result


run(build, 'build')
'''

REOPEN = r'''
def reopen():
    if not os.path.isfile(MODEL):
        raise ValueError('Native model does not exist')
    opened = DocumentOpen.Execute(MODEL)
    if opened is not None and not opened.Success:
        raise RuntimeError('Native open failed')
    return snapshot()


run(reopen, 'independent_reopen')
'''


def generate(output_dir):
    output = Path(output_dir).resolve()
    output.mkdir(parents=True, exist_ok=False)
    paths = {'model': output / 'single_duct.scdoc'}
    for phase, script in [('build', BUILD), ('reopen', REOPEN)]:
        paths[phase + '_script'] = target = output / (phase + '.py')
        paths[phase + '_report'] = report = output / (phase + '-report.json')
        header = ('# SpaceClaim V21 / IronPython 2.7\n'
                  'MODEL = u' + json.dumps(paths['model'].as_posix()) + '\n'
                  'REPORT = u' + json.dumps(report.as_posix()) + '\n'
                  'BOUNDS = ' + repr(BOUNDS) + '\nPLANES = ' + repr(PLANES) + '\n')
        with target.open('x', encoding='ascii') as stream:
            stream.write(header + COMMON + script)
    return paths


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, required=True)
    paths = generate(parser.parse_args().output_dir)
    print(json.dumps({k: str(v) for k, v in paths.items()}, indent=2))


if __name__ == '__main__':
    main()
