#!/usr/bin/env python3
"""Fail-closed public native-CAD duct benchmark; requires licensed V221."""
import argparse
from collections import Counter
from contextlib import contextmanager
import hashlib
import json
import math
import os
from pathlib import Path
import re
import sys
import time

from generate_single_duct_scdoc import BOUNDS, PLANES, face_bounds, generate

WALLS = set(PLANES) - {'inlet', 'outlet'}
ZONE_TYPES = {name: {'inlet': 10, 'outlet': 5}.get(name, 3) for name in PLANES}
NATIVE_TYPES = {10: 'velocity-inlet', 5: 'pressure-outlet', 3: 'wall'}
HEIGHT = {'first_height_m': .0001, 'growth_rate': 1.2, 'total_height_m': .000364,
          'relative_tolerance': .05}
TASKS = ('Import Geometry', 'Add Local Sizing', 'Generate the Surface Mesh',
         'Describe Geometry', 'Update Boundaries', 'Update Regions', 'duct_layers',
         'Generate the Volume Mesh')
SURFACE = 'cad-surface.msh.h5'
MESH = 'mesh.msh.h5'
INSPECTION = 'surface-inspection.json'
REQUIRED_STAGES = (
    'setup', 'cad_build', 'cad_reopen', 'native_generation', 'surface_geometry',
    'final_preflight', 'fresh_solver_reopen', 'mesh_structure', 'quality_and_volume',
    'layer_inspection', 'original_wall_nodes', 'strict_layers', 'layer_attribution',
    'source_integrity', 'artifact_integrity', 'artifact_inventory',
)
CAD_ARTIFACTS = {'cad_model', 'cad_build_script', 'cad_reopen_script',
                 'cad_build_report', 'cad_reopen_report', 'cad_build_console',
                 'cad_reopen_console'}
REQUIRED_ARTIFACTS = (CAD_ARTIFACTS | {
    'criteria.json', 'config.json', 'before-volume.py', 'volume.py', 'seal.py',
    'generate.jou', 'reopen.jou', 'generate-console.txt', 'generation.trn',
    'tasks.json', 'surface-tasks.json', 'final-tasks.json', 'native-inputs.json',
    'native-seal.json', SURFACE, MESH, INSPECTION, 'final-preflight.json',
    'reopen-console.txt', 'reopen.trn', 'reopen-metrics.json',
    'reopen-zones-and-bounds.json', 'topology.json', 'boundary-layers.json',
    'wall-node-coverage.json', 'layer-paths.json',
})
PROMPT = r'^(?:Meshing)?>[ \t]*'
ORTHO_SET = '/mesh/prism/controls/normal/orthogonal-layers'
ORTHO_LIST = '/mesh/prism/list-parameters'

# One embedded interpreter and one in-memory workflow. Do not export/reimport
# the surface as meshing input. The journal export precedes the volume task.
BEFORE = '''import hashlib, json, os, subprocess
with open(CONFIG, 'r') as stream:
    cfg = json.load(stream)
def artifact(name):
    return os.path.join(OUTPUT, name).replace(chr(92), '/')
def native_source(path):
    if not os.path.isabs(path) or os.path.islink(path) or not os.path.isfile(path):
        raise RuntimeError('Not an absolute plain native artifact: ' + path)
    h, size = hashlib.sha256(), 0
    with open(path, 'rb') as stream:
        for chunk in iter(lambda: stream.read(1024*1024), b''):
            h.update(chunk)
            size += len(chunk)
    return {'path': path.replace(chr(92), '/'), 'bytes': size, 'sha256': h.hexdigest()}
def native_same(actual, expected):
    def local(value):
        if not os.path.isabs(value):
            raise RuntimeError('Relative native identity path')
        return os.path.normcase(os.path.realpath(value))
    return (local(actual['path']) == local(expected['path']) and
            type(expected['bytes']) is int and actual['bytes'] == expected['bytes'] and
            actual['sha256'] == expected['sha256'])
def source_sha():
    current = native_source(cfg['cad']['path'])
    if not native_same(current, cfg['cad']):
        raise RuntimeError('Native CAD bytes changed')
    return current['sha256']
def save_evidence(name, value):
    with open(artifact(name), 'x') as stream:
        json.dump(value, stream, indent=2)
def snapshot(names):
    rows = []
    for name in names:
        task = workflow.TaskObject[name]
        rows.append({'task': name, 'state': task.State.getState(),
                     'errors': task.Errors.getState(),
                     'arguments': task.Arguments.getState()})
    return rows
def layer_parent_snapshot(task):
    record = {}
    for field in ('State', 'Errors', 'Arguments', 'TaskList', 'InactiveTaskList'):
        try:
            record[field] = getattr(task, field).getState()
        except Exception as exc:
            record[field + '_unavailable'] = str(exc)
    return record
args = cfg['arguments']
events = []
def run(name):
    task = workflow.TaskObject[name]
    if name in args and name != 'duct_layers':
        task.Arguments.setState(args[name])
    task.Execute()
    state = task.State.getState()
    errors = task.Errors.getState()
    events.append({'task': name, 'state': state, 'errors': errors,
                   'arguments': task.Arguments.getState()})
    with open(artifact('tasks.json'), 'w') as stream:
        json.dump(events, stream, indent=2)
    print('AUTO_MESH_TASK', name, state, errors)
    if errors or state != 'Up-to-date':
        raise RuntimeError('Task did not complete: ' + name)
workflow.InitializeWorkflow(WorkflowType='Watertight Geometry')
import_before = source_sha()
print('AUTO_NATIVE_IMPORT_BEGIN')
run('Import Geometry')
print('AUTO_NATIVE_IMPORT_END')
import_after = source_sha()
run('Add Local Sizing')
run('Generate the Surface Mesh')
workflow.TaskObject['Describe Geometry'].UpdateChildTasks(SetupTypeChanged=False)
run('Describe Geometry')
workflow.TaskObject['Describe Geometry'].UpdateChildTasks(SetupTypeChanged=True)
run('Update Boundaries')
run('Update Regions')
surface_tasks = snapshot(SURFACE_TASKS)
save_evidence('surface-tasks.json', surface_tasks)
if any(row['state'] != 'Up-to-date' or row['errors'] for row in surface_tasks[:-1]):
    raise RuntimeError('Surface dependencies are not current')
volume_state = surface_tasks[-1]['state']
if not isinstance(volume_state, str) or not volume_state.strip() or volume_state == 'Up-to-date' or surface_tasks[-1]['errors']:
    raise RuntimeError('Volume task must not be current at surface export')
print('AUTO_NATIVE_SURFACE_READY')
'''

VOLUME = '''surface = artifact(SURFACE_NAME)
inspection_path = artifact(INSPECTION_NAME)
source_sha()
exported = native_source(surface)
if not exported['bytes']:
    raise RuntimeError('Native surface save was empty')
host_env = os.environ.copy()
host_env.pop('PYTHONHOME', None)
host_env['PYTHONPATH'] = cfg['host_pythonpath']
subprocess.check_call([cfg['host_python'], cfg['host_checker'], '--check-surface', surface,
                       '--out', inspection_path], timeout=cfg['host_timeout'], env=host_env)
inspection = native_source(inspection_path)
with open(inspection_path, 'rb') as stream:
    inspected_bytes = stream.read()
if len(inspected_bytes) != inspection['bytes'] or hashlib.sha256(inspected_bytes).hexdigest() != inspection['sha256']:
    raise RuntimeError('Surface inspection changed during native readback')
checked_surface = json.loads(inspected_bytes.decode('utf-8'))
if checked_surface.get('status') != 'passed' or not native_same(exported, checked_surface['source']):
    raise RuntimeError('Host did not pass the exported surface bytes')
parent = workflow.TaskObject['Add Boundary Layers']
parent.Arguments.setState(args['duct_layers'])
parent.AddChildToTask()
parent.InsertCompoundChildTask()
run('duct_layers')
if not native_same(native_source(inspection_path), inspection):
    raise RuntimeError('Surface inspection changed before volume generation')
before_volume = native_source(surface)
if not native_same(before_volume, exported):
    raise RuntimeError('Checked surface changed before volume generation')
inputs = {'cad_path': cfg['cad']['path'], 'cad_before_import': import_before,
          'cad_after_import': import_after, 'cad_before_volume': source_sha(),
          'surface_path': before_volume['path'], 'surface_sha256_before_volume': before_volume['sha256'],
          'surface_bytes_before_volume': before_volume['bytes'], 'surface_inspection': inspection}
save_evidence('native-inputs.json', inputs)
print('AUTO_NATIVE_VOLUME_BEGIN')
run('Generate the Volume Mesh')
save_evidence('final-tasks.json', {'tasks': snapshot(FINAL_TASKS),
                                   'layer_parent': layer_parent_snapshot(parent)})
source_sha()
print('AUTO_MESH_GENERATED')
'''

SEAL = '''cad_final = native_source(cfg['cad']['path'])
surface_final = native_source(artifact(SURFACE_NAME))
mesh_final = native_source(artifact(MESH_NAME))
save_evidence('native-seal.json', {'cad': cad_final, 'surface': surface_final, 'mesh': mesh_final})
if not native_same(cad_final, cfg['cad']) or not native_same(surface_final, before_volume) or not mesh_final['bytes']:
    raise RuntimeError('Native final identity chain did not hold')
print('AUTO_NATIVE_FINAL_SEALED')
'''


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def write_json(path, data):
    with path.open('x', encoding='utf-8') as stream:
        json.dump(data, stream, indent=2, allow_nan=False)
        stream.write('\n')


def read_json(path):
    return json.loads(path.read_text(encoding='utf-8'))


def local_path(value):
    path = Path(value)
    require(path.is_absolute() and (os.name != 'nt' or re.fullmatch(r'[A-Za-z]:', path.drive)),
            'Not an absolute local path: ' + str(path))
    return path


def same_path(a, b):
    try:
        return local_path(a).resolve() == local_path(b).resolve()
    except (OSError, RuntimeError, TypeError, ValueError):
        return False


def plain_local_file(path):
    path = local_path(path)
    require(not path.is_symlink() and path.is_file(), 'Not a plain artifact: ' + str(path))
    return local_path(path.resolve(strict=True))


def source(path):
    path = plain_local_file(path)
    digest = hashlib.sha256()
    size = 0
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            size += len(chunk)
            digest.update(chunk)
    return {'path': path.as_posix(), 'bytes': size, 'sha256': digest.hexdigest()}


def same_source(actual, expected):
    try:
        a, b = (plain_local_file(row['path']) for row in (actual, expected))
        return (a == b and type(actual['bytes']) is type(expected['bytes']) is int and
                actual['bytes'] == expected['bytes'] >= 0 and
                actual['sha256'] == expected['sha256'] and
                bool(re.fullmatch(r'[0-9a-f]{64}', expected['sha256'])))
    except (KeyError, OSError, RuntimeError, TypeError, ValueError):
        return False


def unchanged(record):
    require(same_source(source(record['path']), record), 'Artifact changed: ' + record['path'])


def frozen_bytes(record):
    data = plain_local_file(record['path']).read_bytes()
    require(len(data) == record['bytes'] and hashlib.sha256(data).hexdigest() == record['sha256'],
            'Frozen artifact read mismatch: ' + record['path'])
    return data


def frozen_json(record):
    return json.loads(frozen_bytes(record).decode('utf-8'))


def close_list(actual, expected, tolerance):
    return len(actual) == len(expected) and all(
        math.isclose(x, y, rel_tol=0, abs_tol=tolerance) for x, y in zip(actual, expected))


def validate_cad(report, phase, model):
    require(report['phase'] == phase and report['status'] == 'passed'
            and same_path(report['model'], model), 'Wrong CAD phase, status or model')
    snapshot = report['snapshot']
    require(set(snapshot['bodies']) == {'fluid'} and set(snapshot['groups']) == set(PLANES),
            'Incorrect CAD body or group names')
    body = snapshot['bodies']['fluid']
    require(close_list(body['bbox_mm'], BOUNDS, .0001) and body['face_count'] == 6
            and math.isclose(body['volume_mm3'], 4000, rel_tol=0, abs_tol=.001),
            'Incorrect CAD body bounds, face count or volume')
    for name, group in snapshot['groups'].items():
        require(group['count'] == 1 and len(group['face_bbox_mm']) == 1 and
                close_list(group['face_bbox_mm'][0], face_bounds(name), .0001),
                'Incorrect CAD face group: ' + name)


def recipe(cad):
    return {'cad': cad, 'arguments': {
        'Import Geometry': {'FileFormat': 'CAD', 'FileName': cad['path'], 'LengthUnit': 'mm'},
        'Add Local Sizing': {'AddChild': 'no'},
        'Generate the Surface Mesh': {'CFDSurfaceMeshControls': {
            'MinSize': .25, 'MaxSize': .5, 'GrowthRate': 1.2}},
        'Describe Geometry': {'SetupType': 'The geometry consists of only fluid regions with no voids',
                              'CappingRequired': 'No', 'InvokeShareTopology': 'No', 'NonConformal': 'No'},
        'duct_layers': {'AddChild': 'yes', 'BLControlName': 'duct_layers', 'NumberOfLayers': 3,
                        'OffsetMethodType': 'uniform', 'FirstHeight': .1, 'Rate': 1.2,
                        'FaceScope': {'GrowOn': 'only-walls', 'RegionsType': 'fluid-regions'}},
        # Preserve the V221 dynamic PrismLayers default; overriding it can
        # bypass the scoped child. The size target is the max cell length.
        'Generate the Volume Mesh': {'VolumeFill': 'hexcore', 'MeshSolidRegions': True,
                                     'VolumeFillControls': {'HexMinCellLength': .25,
                                                            'HexMaxCellLength': .5}}}}


def quoted(path):
    value = path.as_posix()
    require(path.is_absolute() and not any(c in value for c in '\r\n"\\'),
            'Unsafe or non-absolute journal path')
    return '"' + value + '"'


def py_exec(path):
    return '(%py-exec ' + json.dumps('exec(open(' + ascii(path.as_posix()) + ').read())') + ')'


def journal_commands(root, orthogonal):
    require(orthogonal in (0, 3), 'Unsupported orthogonal diagnostic')
    return [py_exec(root / 'before-volume.py'), '/file/write-mesh ' + quoted(root / SURFACE)] + (
        [ORTHO_SET + ' 3', ORTHO_LIST] if orthogonal else []) + [py_exec(root / 'volume.py')] + (
        [ORTHO_LIST] if orthogonal else []) + ['/file/write-mesh ' + quoted(root / MESH)]


def write_recipe(root, cfg, orthogonal):
    commands = journal_commands(root, orthogonal)
    # Recipe-only callers can inspect the journal skeleton; VOLUME cannot run
    # without the host checker configuration. Every executable recipe is sealed.
    live = 'host_checker' in cfg
    tail = [py_exec(root / 'seal.py')] if live else []
    files = {'before-volume.py': 'CONFIG = ' + ascii((root / 'config.json').as_posix())
             + '\nOUTPUT = ' + ascii(root.as_posix())
             + '\nSURFACE_TASKS = ' + repr(TASKS[:-2] + TASKS[-1:]) + '\n' + BEFORE,
             'volume.py': 'SURFACE_NAME = ' + repr(SURFACE) + '\nINSPECTION_NAME = ' + repr(INSPECTION)
             + '\nFINAL_TASKS = ' + repr(TASKS) + '\n' + VOLUME,
             'generate.jou': '\n'.join(['/file/start-transcript ' + quoted(root / 'generation.trn')]
                                       + commands + ['/mesh/check-mesh'] + tail + ['/exit yes', '']),
             'reopen.jou': '\n'.join(['/file/start-transcript ' + quoted(root / 'reopen.trn'),
                                     '/file/read-case ' + quoted(root / MESH), '/mesh/check',
                                     '/mesh/quality', '/define/boundary-conditions/list-zones',
                                     '/exit yes', ''])}
    if live:
        files['seal.py'] = 'MESH_NAME = ' + repr(MESH) + '\n' + SEAL
    write_json(root / 'config.json', cfg)
    for name, content in files.items():
        with (root / name).open('x', encoding='utf-8') as stream:
            stream.write(content)
    return [root / name for name in ('config.json', *files)]


def spelling(value):
    value = value.replace('\\', '/')
    return value.casefold() if os.name == 'nt' else value


def readback_matches(actual, expected):
    if isinstance(expected, dict):
        return isinstance(actual, dict) and all(
            k in actual and (isinstance(actual[k], str) and same_path(actual[k], v)
                             if k == 'FileName' else readback_matches(actual[k], v))
            for k, v in expected.items())
    if type(expected) in (int, float):
        return type(actual) in (int, float) and actual == expected
    return type(actual) is type(expected) and actual == expected


def validate_tasks(events, cfg):
    require([event['task'] for event in events] == list(TASKS), 'Wrong native task sequence')
    for event in events:
        name = event['task']
        require(event['state'] == 'Up-to-date' and not event['errors'], 'Task failed: ' + name)
        if name in cfg['arguments']:
            require(readback_matches(event['arguments'], cfg['arguments'][name]),
                    'Task argument readback mismatch: ' + name)


def validate_surface_tasks(rows, cfg):
    require([row['task'] for row in rows] == list(TASKS[:-2] + TASKS[-1:]),
            'Wrong surface-stage task snapshot')
    for row in rows[:-1]:
        name = row['task']
        require(row['state'] == 'Up-to-date' and not row['errors'], 'Stale surface task: ' + name)
        if name in cfg['arguments']:
            require(readback_matches(row['arguments'], cfg['arguments'][name]),
                    'Surface-stage argument mismatch: ' + name)
    state = rows[-1]['state']
    require(isinstance(state, str) and bool(state.strip()) and state != 'Up-to-date' and
            not rows[-1]['errors'], 'Volume task was current or unknown at surface export')


def scoped_layer_gaps(snapshot):
    parent = snapshot['layer_parent']
    gaps = []
    if parent.get('TaskList') != ['duct_layers'] or 'Errors' not in parent or parent['Errors']:
        gaps.append('Unique active duct_layers child not established')
    if 'InactiveTaskList' in parent and parent['InactiveTaskList'] != []:
        gaps.append('Unexpected inactive layer children')
    args = snapshot['tasks'][-2]['arguments']
    scope = args.get('FaceScope')
    for key, expected in [('BLZoneList', WALLS), ('BLRegionList', {'fluid'})]:
        values = [state[key] for state in (args, scope) if isinstance(state, dict) and key in state]
        if not values or not all(isinstance(value, list) and all(isinstance(v, str) for v in value)
                                 and len(value) == len(expected) and set(value) == expected
                                 for value in values):
            gaps.append('Missing or mismatched ' + key)
    return gaps


def positions(text, pattern):
    return [m.start() for m in re.finditer(pattern, text, re.M)]


def echo_positions(text, command):
    suffix = ''
    if command.startswith('/file/write-mesh '):
        suffix = r'(?:Writing[ \t]+"(?P<file>[^"\r\n]+)"[ \t]*(?:\.\.\.)?)?'
    elif command.startswith('/file/read-case '):
        suffix = (r'(?:(?:Reading[ \t]+"(?P<file>[^"\r\n]+)"|'
                  r'Fast-loading[ \t]+"[^"\r\n]+" )[ \t]*(?:\.\.\.)?)?').replace('" )', '")')
    pattern = PROMPT + re.escape(command) + r'[ \t]*' + suffix + r'[ \t\r]*$'
    result = []
    for match in re.finditer(pattern, text, re.M):
        target = match.groupdict().get('file')
        if target is None or same_path(target, command.split('"', 2)[1]):
            result.append(match.start())
    return result


def one(found, label):
    require(len(found) == 1, 'Missing or ambiguous log evidence: ' + label)
    return found[0]


def validate_generation(text, root, cad, orthogonal):
    cmd = journal_commands(root, orthogonal)
    def marker(name):
        return one(positions(text, '^' + name + r'[ \t\r]*$'), name)
    def echo(command):
        return one(echo_positions(text, command), command)
    start = echo(cmd[0])
    imp, imported = marker('AUTO_NATIVE_IMPORT_BEGIN'), marker('AUTO_NATIVE_IMPORT_END')
    ready = marker('AUTO_NATIVE_SURFACE_READY')
    saved_surface = echo(cmd[1])
    vol = echo(cmd[-3] if orthogonal else cmd[-2])
    begin, done = marker('AUTO_NATIVE_VOLUME_BEGIN'), marker('AUTO_MESH_GENERATED')
    saved_mesh, checked = echo(cmd[-1]), echo('/mesh/check-mesh')
    require(start < imp < imported < ready < saved_surface < vol < begin < done < saved_mesh < checked,
            'Native import, surface save, volume or final save is out of order')
    require(len(positions(text, PROMPT + r'/file/write-mesh(?:[ \t]|$)')) == 2,
            'Unexpected native mesh-write count')
    # This is a journal-shape diagnostic. The live gate below additionally
    # requires the actual PartMgr record, not a generic path mention.
    path_pattern = r'(?<![\w./-])' + re.escape(spelling(cad['path'])) + r'(?![\w./-])'
    require(any(not re.match(PROMPT, line) and re.search(path_pattern, spelling(line))
                for line in text[imp:imported].splitlines()), 'Native CAD import path not logged')
    require(re.search(r'(?m)^[ \t]*Generating Prisms\.\.\.[ \t\r]*$', text[begin:done]),
            'No prism-generation evidence in native volume task')
    surface_end = vol
    if orthogonal:
        setting = echo(ORTHO_SET + ' 3')
        lists = echo_positions(text, ORTHO_LIST)
        values = list(re.finditer(r'(?m)^prism/orthogonal-layers\s*=\s*(\d+)[ \t\r]*$', text))
        require(len(lists) == 2 and [m.group(1) for m in values] == ['3', '3'] and
                saved_surface < setting < lists[0] < values[0].start() < vol < done <
                lists[1] < values[1].start() < saved_mesh,
                'Orthogonal diagnostic not read back before and after volume generation')
        surface_end = setting
    for lo, hi in [(saved_surface, surface_end), (saved_mesh, checked)]:
        require(re.search(r'(?ims)(?:writing mesh\s*\.\.\.|writing\s+\d+\s+face zones|'
                          r'Writing[ \t]+"[^"\r\n]+"[ \t]*(?:\.\.\.)?).*?^[ \t]*Done\.[ \t\r]*$',
                          text[lo:hi]), 'Native mesh write did not report completion')


def validate_generation_evidence(text, root, cad, orthogonal):
    validate_generation(text, root, cad, orthogonal)
    def marker(name):
        return one(positions(text, '^' + name + r'[ \t\r]*$'), name)
    imp, imported = marker('AUTO_NATIVE_IMPORT_BEGIN'), marker('AUTO_NATIVE_IMPORT_END')
    prefix = 'importing meshing model from PartMgr from file '
    lines = [m for m in re.finditer(r'^[ \t]*' + re.escape(prefix) + r'[^\r\n]*', text, re.M)
             if imp < m.start() < imported]
    row = lines[0] if len(lines) == 1 else None
    native = re.fullmatch(r"[ \t]*" + re.escape(prefix) + r"'([^'\r\n]+)'[ \t]+\.\.\.[ \t]*",
                          row.group() if row else '')
    require(native and imp < row.start() < imported and same_path(native.group(1), cad['path']),
            'Native PartMgr import path missing, extra, or mismatched')
    require(not positions(text, PROMPT + r'/file/read-[^ \t\r\n]+'),
            'Unexpected file read in native generation session')
    check = one(echo_positions(text, '/mesh/check-mesh'), 'native check command')
    seal = one(echo_positions(text, py_exec(root / 'seal.py')), 'native seal command')
    exit_pos = one(positions(text, PROMPT + r'/exit(?:[ \t\r]|$)'), 'mesher exit')
    require(check < seal < marker('AUTO_NATIVE_FINAL_SEALED') < exit_pos,
            'Native final seal is out of order')
    begin, done = marker('AUTO_NATIVE_VOLUME_BEGIN'), marker('AUTO_MESH_GENERATED')
    return [line for line in ('processing scoped prisms...', 'Generating Prisms...', 'Merging Domains...')
            if not positions(text[begin:done], r'^[ \t]*' + re.escape(line) + r'[ \t\r]*$')]


def validate_native_inputs(native, cad, surface, inspection=None):
    require(same_path(native['cad_path'], cad['path']) and
            all(native[key] == cad['sha256'] for key in
                ('cad_before_import', 'cad_after_import', 'cad_before_volume')) and
            same_source({'path': native['surface_path'], 'bytes': native['surface_bytes_before_volume'],
                         'sha256': native['surface_sha256_before_volume']}, surface),
            'Native CAD or pre-volume surface identity mismatch')
    if inspection is not None:
        require(same_source(native.get('surface_inspection'), inspection),
                'Native surface inspection identity mismatch')


def check_hdf_storage(group, seen):
    """Do not let links or external/virtual data bypass the artifact hash."""
    import h5py

    address = h5py.h5o.get_info(group.id).addr
    require(address not in seen, 'Unexpected HDF group alias or cycle')
    seen.add(address)
    for name in group:
        require(isinstance(group.get(name, getlink=True), h5py.HardLink), 'Nonlocal HDF link')
        item = group[name]
        if isinstance(item, h5py.Group):
            check_hdf_storage(item, seen)
        elif isinstance(item, h5py.Dataset):
            require(not item.is_virtual and not item.external, 'Nonlocal HDF dataset')
        else:
            raise ValueError('Unsupported HDF object')


def integer_attr(attrs, name):
    import numpy as np
    from inspect_fluent_mesh import _scalar

    require(np.asarray(attrs[name]).dtype.kind in 'iu', 'Noninteger HDF header: ' + name)
    return _scalar(attrs, name)


def hdf_layout(hdf, out):
    """Capture the actual layout; Solver is an observation, not a guessed token."""
    import h5py
    import numpy as np

    def visit(name, obj):
        row = {'attrs': {k: {'dtype': str(np.asarray(v).dtype), 'shape': list(np.shape(v)),
                             'value': repr(v)} for k, v in obj.attrs.items()}}
        if isinstance(obj, h5py.Dataset):
            row.update(dtype=str(obj.dtype), shape=obj.shape)
            if obj.size == 1 and name in ('settings/Solver', 'settings/Version', 'settings/Cortex Variables'):
                row['value'] = repr(obj[()])
        out['/' + name] = row
    visit('', hdf)
    hdf.visititems(visit)


def hdf_header(hdf, layout, *, surface_only=False):
    from inspect_fluent_mesh import _text

    check_hdf_storage(hdf, set())
    if layout is not None:
        hdf_layout(hdf, layout)
    require(set(hdf['meshes']) == {'1'} and _text(hdf['settings/Version']) == '22.1',
            'Not a supported V221 HDF')
    mesh = hdf['meshes/1']
    attrs = mesh.attrs
    require(integer_attr(attrs, 'dimension') == 3 and integer_attr(attrs, 'version') == 2 and
            all(integer_attr(attrs, k) == 0 for k in ('nodeOffset', 'faceOffset', 'cellOffset')),
            'Unsupported HDF mesh header')
    unit = attrs['units']
    if isinstance(unit, bytes):
        unit = unit.decode('ascii')
    nnode, nface, cells = (integer_attr(attrs, k) for k in ('nodeCount', 'faceCount', 'cellCount'))
    cortex = _text(hdf['settings/Cortex Variables'])
    key = r'\(\s*meshing-to-solver-scaling-factor(?=[\s()]|$)'
    entries = re.findall(key, cortex)
    values = re.findall(key + r'\s+([^\s()]+)\s*\)', cortex)
    reason = 'Missing or contradictory intrinsic mm metadata'
    require(isinstance(unit, str) and unit == 'mm' and len(entries) == len(values) <= 1, reason)
    scale = None
    if values:
        try:
            scale = float(values[0])
        except ValueError as exc:
            raise ValueError(reason) from exc
        require(scale == .001, reason)
    else:
        require(surface_only and cells == 0 and 'settings/Solver' in hdf and
                _text(hdf['settings/Solver']) == 'ANSYS_FLUENT_MESHING', reason)
    require(nnode > 0 and nface > 0, 'Empty shell')
    return mesh, nnode, nface, cells, scale


def raw_sections(group, count, kind):
    import h5py

    require(isinstance(group, h5py.Group), 'Expected HDF section group')
    if kind != 'coords':
        require(integer_attr(group.attrs, 'nSections') == len(group), 'Incorrect HDF section count')
    items = sorted((integer_attr(item.attrs, 'minId'), integer_attr(item.attrs, 'maxId'), name)
                   for name, item in group.items())
    pos = 1
    for lo, hi, name in items:
        require(lo == pos and lo <= hi <= count, 'Invalid HDF section ranges: ' + group.name)
        item, span = group[name], hi - lo + 1
        if kind == 'nodes':
            nn, ids = item['nnodes'], item['nodes']
            require(nn.dtype.kind in 'iu' and ids.dtype.kind in 'iu' and nn.shape == (span,) and
                    ids.ndim == 1, 'Noninteger or malformed face connectivity')
            yield nn, ids
        else:
            data = item['cell-types'] if kind == 'cell-types' else item
            shape, kinds = ((span, 3), 'f') if kind == 'coords' else ((span,), 'iu')
            require(isinstance(data, h5py.Dataset) and data.dtype.kind in kinds and data.shape == shape,
                    'Invalid raw dtype or shape: ' + data.name)
            yield data
        pos = hi + 1
    require(pos == count + 1, 'Incomplete HDF section ranges: ' + group.name)


def check_raw_faces(mesh, nnode, nface):
    import numpy as np

    faces = mesh['faces']
    require('tree' not in faces, 'Face tree unsupported')
    for _ in raw_sections(mesh['nodes/coords'], nnode, 'coords'):
        pass
    table = faces['zoneTopology']
    integer_attr(table.attrs, 'nZones')
    for key in ('id', 'minId', 'maxId', 'zoneType', 'faceType', 'childZoneId', 'shadowZoneId'):
        require(table[key].dtype.kind in 'iu', 'Noninteger face-zone table')
    for nn, ids in raw_sections(faces['nodes'], nface, 'nodes'):
        nn, ids = nn[:], ids[:]
        require(np.all((3 <= nn) & (nn <= len(ids))) and sum(map(int, nn)) == len(ids) and
                np.all((1 <= ids) & (ids <= nnode)), 'Invalid raw face connectivity')


def preflight_final(path, layout=None):
    import h5py
    import numpy as np
    from inspect_fluent_mesh import CELL_TYPE_LABELS

    record = source(path)
    with h5py.File(path, 'r') as hdf:
        mesh, nnode, nface, ncell, _ = hdf_header(hdf, layout)
        require(0 < ncell < 1000000, 'Volume mesh outside cell-count contract')
        for key in ('c0', 'c1'):
            for section in raw_sections(mesh['faces/' + key], nface, 'array'):
                raw = section[:]
                require(np.all((0 <= raw) & (raw <= ncell)), 'Invalid raw adjacency IDs: ' + key)
        for section in raw_sections(mesh['cells/ctype'], ncell, 'cell-types'):
            require(np.isin(section[:], list(CELL_TYPE_LABELS)).all(), 'Unsupported raw cell type')
        zone = mesh['cells/zoneTopology']
        require(integer_attr(zone.attrs, 'nZones') == 1, 'Expected one cell zone')
        for key in ('minId', 'maxId', 'id', 'zoneType', 'cellType', 'childZoneId', 'shadowZoneId'):
            if key in ('minId', 'maxId') or key in zone:
                require(zone[key].dtype.kind in 'iu' and zone[key].shape == (1,),
                        'Invalid raw cell-zone column: ' + key)
        require(zone['minId'][0] == 1 and zone['maxId'][0] == ncell, 'Invalid cell-zone ID range')
        check_raw_faces(mesh, nnode, nface)
    unchanged(record)
    return {'source': record, 'cells': ncell, 'nodes': nnode, 'faces': nface}


def write_inspection(path, out, inspector):
    local_path(path)
    local_path(out)
    layout = {}
    try:
        result = inspector(path, layout)
    except Exception as exc:
        write_json(out, {'status': 'failed', 'input': path.as_posix(),
                         'error': f'{type(exc).__name__}: {exc}', 'hdf_layout': layout})
        raise
    write_json(out, dict(result, status='passed', hdf_layout=layout))


def inspect_shell(path, surface_only, layout=None):
    """Read raw mesher mm coordinates; validate planar polygons and shell edges."""
    import h5py
    import numpy as np
    from shapely.geometry import Polygon, box
    from shapely.ops import unary_union
    from inspect_fluent_mesh import _coords, _sections, _zone_table

    record = source(path)
    with h5py.File(path, 'r') as hdf:
        mesh, nnode, nface, cells, scale = hdf_header(hdf, layout, surface_only=surface_only)
        faces = mesh['faces']
        require('tree' not in faces, 'Face tree unsupported')
        if surface_only:
            require(cells == 0 and ('cells' not in mesh or
                    isinstance(mesh['cells'], h5py.Group) and len(mesh['cells']) == 0),
                    'Surface artifact contains cell payload')
        else:
            require(0 < cells < 1000000, 'Volume mesh outside cell-count contract')
        check_raw_faces(mesh, nnode, nface)
        xyz = _coords(mesh['nodes/coords'], nnode)
        require(np.isfinite(xyz).all(), 'Nonfinite shell coordinates')
        nn, ids = _sections(faces['nodes'], nface, 'nodes')
        zones = _zone_table(faces['zoneTopology'], nface)
        native_schema = surface_only and (scale is None or any(
            z['zone_type'] == 40 or z['name'].startswith('origin-') for z in zones))
        if surface_only and (native_schema or 'c0' in faces or 'c1' in faces):
            for key in ('c0', 'c1'):
                require(key in faces, 'Missing surface cell adjacency: ' + key)
                for values in raw_sections(faces[key], nface, 'array'):
                    require(np.all(values[:] == 0), 'Surface artifact has cell adjacency')
    require(np.all((1 <= ids) & (ids <= nnode)), 'Shell node ID outside storage range')
    references = []
    if surface_only:
        used_face_nodes = int(np.unique(ids).size)
        require(np.all(nn == 3) and (native_schema or used_face_nodes == nnode),
                'Invalid triangular surface or unused nodes outside native CAD schema')
        next_face = 1
        for zone in sorted(zones, key=lambda z: z['first']):
            require(zone['first'] == next_face <= zone['last'] <= nface,
                    'Invalid surface face-zone ranges')
            next_face = zone['last'] + 1
        require(next_face == nface + 1, 'Incomplete surface face-zone ranges')
    if native_schema:
        boundaries = [z for z in zones if z['name'] in PLANES]
        references = [z for z in zones if z['name'] not in PLANES]
    else:
        boundaries = zones if surface_only else [z for z in zones if z['zone_type'] != 2]
    require(len(boundaries) == 6 and {z['name'] for z in boundaries} == set(PLANES),
            'Incorrect shell zone names')
    if native_schema:
        require(len(references) == 6 and {z['name'] for z in references} ==
                {'origin-' + name for name in PLANES}, 'Incorrect CAD reference zone names')
    offsets = np.r_[0, np.cumsum(nn)]
    edges = Counter()
    walls, details, reference_details = {}, {}, {}
    active_nodes = set()
    for zone in boundaries + references:
        name = zone['name']
        reference = name.startswith('origin-')
        if reference:
            require(zone['zone_type'] == 40, 'Wrong CAD reference zone type: ' + name)
            require(zone['face_type'] == 3 and zone['last'] - zone['first'] == 1,
                    'CAD reference zone must contain exactly two triangles: ' + name)
        else:
            require(zone['zone_type'] == ZONE_TYPES[name], 'Wrong shell zone type: ' + name)
        axis, plane = PLANES[name[len('origin-'):] if reference else name]
        axes = [i for i in range(3) if i != axis]
        polygons, used = [], set()
        for i in range(zone['first'] - 1, zone['last']):
            local = ids[offsets[i]:offsets[i + 1]].tolist()
            require(len(local) == len(set(local)) and
                    (zone['face_type'] not in (3, 4) or len(local) == zone['face_type']),
                    'Invalid boundary face connectivity: ' + name)
            points = xyz[np.asarray(local) - 1]
            require(np.allclose(points[:, axis], plane, atol=1e-5, rtol=0),
                    'Boundary face is off its named plane: ' + name)
            poly = Polygon(points[:, axes])
            require(poly.is_valid and poly.area > 0, 'Invalid boundary polygon: ' + name)
            polygons.append(poly)
            used.update(local)
            if not reference:
                edges.update(tuple(sorted((a, b))) for a, b in zip(local, local[1:] + local[:1]))
        require(bool(polygons), 'Empty boundary: ' + name)
        union = unary_union(polygons)
        target = box(*(tuple(BOUNDS[i] for i in axes) + tuple(BOUNDS[i + 3] for i in axes)))
        overlap = sum(p.area for p in polygons) - union.area
        delta = union.symmetric_difference(target).area
        require(overlap <= 1e-4 and delta <= 1e-4, 'Boundary coverage or overlap failed: ' + name)
        (reference_details if reference else details)[name] = {
            'faces': len(polygons), 'zone_type': zone['zone_type'], 'union_area_mm2': union.area,
            'overlap_mm2': overlap, 'symmetric_difference_mm2': delta}
        if surface_only and not reference:
            active_nodes.update(used)
        if name in WALLS:
            walls[name] = [[i, *xyz[i - 1].tolist()] for i in sorted(used)]
    require(bool(edges) and set(edges.values()) == {2}, 'Shell edges are not paired exactly twice')
    unchanged(record)
    result = {'source': record, 'coordinate_unit': 'mm', 'meshing_to_solver_scale': scale,
              'cells': cells, 'nodes': nnode, 'faces': nface, 'paired_edges': len(edges),
              'boundaries': details, 'wall_nodes_id_xyz_mm': walls}
    if surface_only:
        result.update(cad_reference_zones=reference_details, active_nodes=len(active_nodes),
                      reference_only_nodes=used_face_nodes - len(active_nodes),
                      unused_storage_nodes=nnode - used_face_nodes)
    return result


def wall_coverage(original, final):
    require(set(original) == set(final) == WALLS, 'Wall-node evidence must contain exactly four walls')
    result, forward, reverse = {}, {}, {}
    for wall in sorted(WALLS):
        def index(rows):
            require(bool(rows), 'Empty wall-node evidence: ' + wall)
            by_xyz, duplicates, ids = {}, set(), set()
            for node, x, y, z in rows:
                coord = (x, y, z)
                require(node not in ids and all(map(math.isfinite, coord)), 'Invalid wall-node row')
                ids.add(node)
                if coord in by_xyz:
                    duplicates.add(coord)
                by_xyz[coord] = node
            return by_xyz, duplicates
        old, old_dups = index(original[wall])
        new, new_dups = index(final[wall])
        missing = old.keys() - new.keys()
        matches, conflicts = {}, []
        for coord in sorted((old.keys() & new.keys()) - old_dups - new_dups):
            a, b = old[coord], new[coord]
            if forward.setdefault(a, b) != b or reverse.setdefault(b, a) != a:
                conflicts.append([a, b])
            matches[str(a)] = b
        result[wall] = {'original_count': len(original[wall]), 'final_count': len(final[wall]),
                        'matches_original_to_final': matches, 'missing_or_moved_count': len(missing),
                        'missing_or_moved_examples': sorted(missing)[:20],
                        'ambiguous_coordinate_count': len(old_dups | new_dups),
                        'ambiguous_coordinate_examples': sorted(old_dups | new_dups)[:20],
                        'cross_wall_conflicts': conflicts,
                        'passed': len(matches) == len(original[wall]) and
                        not (missing or old_dups or new_dups or conflicts)}
    return {'match_rule': 'exact stored mm coordinates per wall; IDs may be renumbered',
            'walls': result, 'passed': all(row['passed'] for row in result.values())}


def strict_layer_checks(evidence, shell):
    walls = evidence['walls']
    require(evidence['requested_layers'] == 3 and evidence['height_contract'] == HEIGHT
            and set(walls) == WALLS, 'Wrong layer contract or wall scope')
    checks = {}
    for name in sorted(WALLS):
        wall = walls[name]
        count = wall['wall_face_count']
        height = wall['height_contract']
        checks[name] = (count == shell['boundaries'][name]['faces'] and count > 0 and
                        wall['identifiable_stack_face_count'] == count and
                        wall['unresolved_face_count'] == 0 and height['all_faces_satisfied'] is True and
                        height['face_count_by_status'] == {'satisfied': count, 'violated': 0, 'unknown': 0})
    return checks


def trace_wall_paths(path, expected, coverage):
    """Trace the three requested steps; topology alone does not identify inflation."""
    import h5py
    import numpy as np
    from inspect_boundary_layers import WALLS as directions, _height_contract_result, _prism_step_details
    from inspect_fluent_mesh import _coords, _sections, _zone_table

    record = source(path)
    require(same_source(record, expected), 'Path trace source mismatch')
    with h5py.File(path, 'r') as hdf:
        mesh, nnode, nface, ncell, _ = hdf_header(hdf, None)
        xyz = _coords(mesh['nodes/coords'], nnode) * .001
        nn, ids = _sections(mesh['faces/nodes'], nface, 'nodes')
        c0, c1 = (_sections(mesh['faces/' + key], nface, 'array').astype(np.int64) - 1
                  for key in ('c0', 'c1'))
        zones = _zone_table(mesh['faces/zoneTopology'], nface)
    off = np.r_[0, np.cumsum(nn)]
    faces = [(ids[off[i]:off[i + 1]] - 1).tolist() for i in range(nface)]
    cells = [[] for _ in range(ncell)]
    for fid, pair in enumerate(zip(c0, c1)):
        for cell in pair:
            if cell >= 0:
                cells[cell].append(fid)
    walls = {}
    for zone in zones:
        name = zone['name']
        if name not in WALLS:
            continue
        axis, sign = directions[name]
        by_final, conflicts, failures = {}, set(), Counter()
        for fid in range(zone['first'] - 1, zone['last']):
            base, cell = fid, int(max(c0[fid], c1[fid]))
            visited, depth, reason = set(), 0, None
            paths = {node: [node] for node in faces[fid]}
            heights = {node: [] for node in paths}
            for _ in range(3):
                if cell < 0 or cell in visited:
                    reason = 'boundary_or_cycle_before_requested_depth'
                    break
                visited.add(cell)
                cap, _, reason, mapping = _prism_step_details(base, cells[cell], faces, xyz, axis, sign)
                if reason:
                    break
                a, b = int(c0[cap]), int(c1[cap])
                if cell not in (a, b):
                    reason = 'inconsistent_cap_adjacency'
                    break
                for origin, chain in paths.items():
                    vertex, height = mapping[chain[-1]]
                    chain.append(vertex)
                    heights[origin].append(height)
                depth += 1
                base, cell = cap, b if a == cell else a
            status, violations = _height_contract_result(heights, depth, 3, HEIGHT)
            if status != 'satisfied':
                failures[status] += 1
                failures.update(violations)
            if reason:
                failures[reason] += 1
            for origin, chain in paths.items():
                row = {'final_node_ids': [node + 1 for node in chain],
                       'normal_heights_m': heights[origin]}
                if by_final.setdefault(origin + 1, row) != row:
                    conflicts.add(origin + 1)
        matched = coverage['walls'][name]
        by_original = {old: by_final[new] for old, new in matched['matches_original_to_final'].items()
                       if new in by_final and new not in conflicts and
                       len(by_final[new]['normal_heights_m']) == 3}
        walls[name] = {'paths_by_original_node': by_original, 'failure_counts': dict(failures),
                       'conflicting_final_node_ids': sorted(conflicts),
                       'expected_original_nodes': matched['original_count'],
                       'passed': not failures and not conflicts and
                       len(by_original) == matched['original_count'] > 0}
    unchanged(record)
    return {'source': record, 'walls': walls,
            'passed': set(walls) == WALLS and all(row['passed'] for row in walls.values())}


def validate_reopen_log(text, mesh):
    read = one(echo_positions(text, '/file/read-case ' + quoted(mesh)), 'absolute final mesh reopen')
    require(len(positions(text, PROMPT + r'/file/read-[^ \t\r\n]+')) == 1,
            'Unexpected extra solver file read')
    check = one(echo_positions(text, '/mesh/check'), 'solver mesh check')
    quality = one(echo_positions(text, '/mesh/quality'), 'solver quality')
    zones = one(echo_positions(text, '/define/boundary-conditions/list-zones'), 'solver zones')
    exit_pos = one(positions(text, PROMPT + r'/exit(?:[ \t]|$)'), 'solver exit')
    require(read < check < quality < zones < exit_pos, 'Solver reopen log is out of order')
    bounds = [[], []]
    for axis in 'xyz':
        rows = re.findall(rf'{axis}-coordinate:\s*min\s*\(m\)\s*=\s*([\d.eE+\-]+),\s*'
                          r'max\s*\(m\)\s*=\s*([\d.eE+\-]+)', text[check:quality], re.I)
        require(len(rows) == 1, 'Missing or ambiguous solver SI bounds: ' + axis)
        for corner, value in zip(bounds, rows[0]):
            corner.append(float(value))
    require(close_list(bounds[0] + bounds[1], [v * .001 for v in BOUNDS], 1e-8),
            'Solver SI bounds do not match CAD')
    rows = re.findall(r'(?m)^[ \t]*(\d+)[ \t]+(\S+)[ \t]+(\S+)[ \t]+[^\r\n]*?\b(cell|face)[ \t\r]*$',
                      text[zones:exit_pos])
    expected = {('fluid', 'fluid', 'cell'), ('interior--fluid', 'interior', 'face')}
    expected.update((name, NATIVE_TYPES[typ], 'face') for name, typ in ZONE_TYPES.items())
    require(len(rows) == len(expected) == len({int(row[0]) for row in rows}) and
            {tuple(row[1:]) for row in rows} == expected, 'Wrong solver fluid or face-zone contract')
    return {'bounds_m': bounds, 'zones': rows}


@contextmanager
def gate(report, name):
    report['stages'][name] = {'status': 'running'}
    try:
        yield
    except BaseException as exc:
        report['first_failed_gate'] = name
        report['stages'][name] = {'status': 'failed', 'error': f'{type(exc).__name__}: {exc}'}
        raise
    else:
        report['stages'][name] = {'status': 'passed'}


def execute(args, root, report):
    frozen = {}
    def freeze(path, key=None, allow_empty=False):
        record = source(path)
        rel = Path(record['path']).relative_to(root).as_posix()
        key = key or rel
        require(allow_empty or record['bytes'] > 0, 'Empty artifact: ' + str(path))
        require(key not in frozen, 'Artifact already frozen: ' + str(path))
        frozen[key] = record
        return record

    with gate(report, 'setup'):
        require(os.name == 'nt' and args.timeout > 0, 'Local Windows host and positive timeout required')
        spaceclaim = plain_local_file(args.spaceclaim.resolve(strict=True))
        fluent = plain_local_file(args.fluent.resolve(strict=True))
        host_python = plain_local_file(Path(sys.executable).resolve(strict=True))
        host_checker = plain_local_file(Path(__file__).resolve(strict=True))
        from run_v221_native_cad_benchmark import run_spaceclaim
        from run_v221_benchmark import acceptance_checks, parse_reopen, run_fluent
        from inspect_fluent_mesh import inspect_mesh
        from inspect_boundary_layers import inspect_layers
        from shapely.ops import unary_union  # Fail before launching licensed tools if unavailable.
        execution_sources = [source(p) for p in sorted(Path(__file__).resolve().parent.glob('*.py'))]
        report['execution_sources_before'] = execution_sources
        write_json(root / 'source-hashes-before.json', execution_sources)
        freeze(root / 'source-hashes-before.json')
        paths = generate(root / 'cad')
        write_json(root / 'criteria.json', {'cell_limit_exclusive': 1000000,
                   'minimum_orthogonal_quality': .1, 'positive_minimum_volume': True,
                   'volume_m3': 4e-6, 'volume_relative_tolerance': 1e-6,
                   'fluid_regions': 1, 'family': 'hexcore', 'layer_count': 3,
                   'target_surface_and_core_mm': .5, 'height_contract': HEIGHT,
                   'diagnostic_orthogonal_layers': args.diagnostic_orthogonal_layers,
                   'native_skewness': 'unmeasured'})
        freeze(root / 'criteria.json')
        freeze(paths['build_script'], 'cad_build_script')
        freeze(paths['reopen_script'], 'cad_reopen_script')
    with gate(report, 'cad_build'):
        unchanged(frozen['cad_build_script'])
        run_spaceclaim(spaceclaim, paths['build_script'], paths['build_report'], args.timeout)
        cad = freeze(paths['model'], 'cad_model')
        report['binding']['cad'] = cad
        built = freeze(paths['build_report'], 'cad_build_report')
        freeze(paths['build_script'].with_suffix('.console.txt'), 'cad_build_console', allow_empty=True)
        validate_cad(frozen_json(built), 'build', paths['model'])
    with gate(report, 'cad_reopen'):
        unchanged(cad)
        unchanged(frozen['cad_reopen_script'])
        run_spaceclaim(spaceclaim, paths['reopen_script'], paths['reopen_report'], args.timeout)
        unchanged(cad)
        reopened = freeze(paths['reopen_report'], 'cad_reopen_report')
        freeze(paths['reopen_script'].with_suffix('.console.txt'), 'cad_reopen_console', allow_empty=True)
        validate_cad(frozen_json(reopened), 'independent_reopen', paths['model'])
    with gate(report, 'native_generation'):
        cfg = recipe(cad)
        cfg.update(host_python=host_python.as_posix(), host_checker=host_checker.as_posix(),
                   host_timeout=min(args.timeout, 300), host_pythonpath=os.environ.get('PYTHONPATH', ''))
        for path in write_recipe(root, cfg, args.diagnostic_orthogonal_layers):
            freeze(path)
        unchanged(cad)
        run_fluent(fluent, root, 'generate.jou', True, args.timeout)
        surface, mesh = freeze(root / SURFACE), freeze(root / MESH)
        report['binding'].update(surface=surface, mesh=mesh)
        seal = freeze(root / 'native-seal.json')
        report['binding']['native-seal.json'] = seal
        native_final = frozen_json(seal)
        require(set(native_final) == {'cad', 'surface', 'mesh'} and
                all(same_source(native_final[key], expected) for key, expected in
                    [('cad', cad), ('surface', surface), ('mesh', mesh)]),
                'Native final seal differs from first host freeze')
        unchanged(cad)
        for name in ('generate-console.txt', 'generation.trn', 'tasks.json', 'native-inputs.json',
                     'surface-tasks.json', 'final-tasks.json', INSPECTION):
            report['binding'][name] = freeze(root / name)
        log_gaps = []
        for name in ('generate-console.txt', 'generation.trn'):
            text = frozen_bytes(frozen[name]).decode('utf-8', errors='replace')
            missing = validate_generation_evidence(text, root, cad, args.diagnostic_orthogonal_layers)
            log_gaps.extend(name + ': missing ' + line for line in missing)
        validate_tasks(frozen_json(frozen['tasks.json']), cfg)
        validate_surface_tasks(frozen_json(frozen['surface-tasks.json']), cfg)
        final_tasks = frozen_json(frozen['final-tasks.json'])
        validate_tasks(final_tasks['tasks'], cfg)
        gaps = log_gaps + scoped_layer_gaps(final_tasks)
        report['layer_attribution'] = {'status': 'pending', 'missing': gaps}
        validate_native_inputs(frozen_json(frozen['native-inputs.json']), cad, surface, frozen[INSPECTION])
    with gate(report, 'surface_geometry'):
        original = frozen_json(frozen[INSPECTION])
        require(original['status'] == 'passed' and same_source(original['source'], surface),
                'Host checker did not pass the frozen CAD-derived surface')
        unchanged(surface)
    with gate(report, 'final_preflight'):
        unchanged(mesh)
        write_inspection(root / MESH, root / 'final-preflight.json', preflight_final)
        preflight = frozen_json(freeze(root / 'final-preflight.json'))
        require(preflight['status'] == 'passed' and same_source(preflight['source'], mesh),
                'Preflight source mismatch')
    with gate(report, 'fresh_solver_reopen'):
        unchanged(cad)
        unchanged(mesh)
        unchanged(frozen['reopen.jou'])
        run_fluent(fluent, root, 'reopen.jou', False, args.timeout)
        unchanged(mesh)
        unchanged(cad)
        for name in ('reopen-console.txt', 'reopen.trn'):
            report['binding'][name] = freeze(root / name)
        reopened = frozen_bytes(frozen['reopen-console.txt']).decode('utf-8', errors='replace')
        metrics = parse_reopen(reopened, expected_cell_zones=1)
        require(metrics['cells'] == preflight['cells'], 'Fresh solver and raw HDF cell counts differ')
        metrics['native_skewness'] = 'unmeasured'
        report['metrics'] = metrics
        write_json(root / 'reopen-metrics.json', metrics)
        write_json(root / 'reopen-zones-and-bounds.json', validate_reopen_log(reopened, root / MESH))
        freeze(root / 'reopen-metrics.json')
        freeze(root / 'reopen-zones-and-bounds.json')
    with gate(report, 'mesh_structure'):
        unchanged(mesh)
        require(0 < metrics['cells'] < 1000000, 'Solver cell count outside the benchmark limit')
        final = inspect_shell(root / MESH, surface_only=False)
        topology = inspect_mesh(root / MESH)  # Default mesher-mm inspector; no SI fallback.
        write_json(root / 'topology.json', topology)
        freeze(root / 'topology.json')
        require(same_source(final['source'], mesh) and same_source(topology['source'], mesh),
                'Volume inspection source mismatch')
        unchanged(mesh)
        require(topology['passed'] is True, 'Mesh topology rejected: ' +
                ', '.join(k for k, v in topology['checks'].items() if not v))
    with gate(report, 'quality_and_volume'):
        checks = acceptance_checks(metrics, topology)
        report['quality_and_volume_checks'] = checks
        require(bool(checks) and all(checks.values()), 'Mesh count, hexcore, quality or volume rejected')
    with gate(report, 'layer_inspection'):
        unchanged(mesh)
        layers = inspect_layers(root / MESH, 3, HEIGHT)  # Same saved bytes; no coordinate repair.
        write_json(root / 'boundary-layers.json', layers)
        freeze(root / 'boundary-layers.json')
        require(same_source(layers['source'], mesh), 'Layer inspection source mismatch')
        unchanged(mesh)
    with gate(report, 'original_wall_nodes'):
        unchanged(surface)
        coverage = wall_coverage(original['wall_nodes_id_xyz_mm'], final['wall_nodes_id_xyz_mm'])
        write_json(root / 'wall-node-coverage.json', coverage)
        freeze(root / 'wall-node-coverage.json')
        require(coverage['passed'], 'Missing, moved or ambiguously matched original wall nodes')
    with gate(report, 'strict_layers'):
        checks = strict_layer_checks(layers, final)
        report['strict_layer_checks'] = checks
        traced = trace_wall_paths(root / MESH, mesh, coverage)
        write_json(root / 'layer-paths.json', traced)
        freeze(root / 'layer-paths.json')
        require(all(checks.values()) and traced['passed'],
                'Unknown, discontinuous or nonconforming per-node layer paths')
    with gate(report, 'layer_attribution'):
        require(not gaps, 'Scoped prism attribution pending: ' + '; '.join(gaps))
        report['layer_attribution']['status'] = 'supported'
    with gate(report, 'source_integrity'):
        after = [source(row['path']) for row in execution_sources]
        write_json(root / 'source-hashes-after.json', after)
        freeze(root / 'source-hashes-after.json')
        require(after == execution_sources, 'Execution source changed during native run')
    with gate(report, 'artifact_integrity'):
        for record in frozen.values():
            unchanged(record)
    return frozen


def validate_completion(root, stages, frozen, artifacts):
    require(tuple(stages) == REQUIRED_STAGES and all(
        stages[name]['status'] == 'passed' for name in REQUIRED_STAGES[:-1]),
        'Wrong or incomplete required stage set')
    require(isinstance(frozen, dict) and REQUIRED_ARTIFACTS <= frozen.keys(),
            'Missing required frozen artifacts')
    seen = set()
    for key, record in frozen.items():
        rel = plain_local_file(record['path']).relative_to(root).as_posix()
        require(rel not in seen and (key in CAD_ARTIFACTS or key == rel),
                'Wrong frozen artifact role: ' + key)
        seen.add(rel)
        require(same_source(artifacts.get(rel), record), 'Final inventory differs: ' + rel)
        unchanged(record)


def run_benchmark(args):
    root = args.run_dir.resolve()
    root.mkdir(parents=True, exist_ok=False)
    start = time.monotonic()
    report = {'status': 'failed', 'first_failed_gate': None, 'stages': {}, 'binding': {},
              'layer_attribution': {'status': 'pending', 'missing': ['Native and structural gates incomplete']},
              'surface_gate_timing': 'same mesher session; host check after native surface save, before layer or volume task',
              'scope': 'public single duct only; no CFD or general CAD validation'}
    completed = False
    try:
        frozen = execute(args, root, report)
        completed = True
    except BaseException:
        report['first_failed_gate'] = report['first_failed_gate'] or 'runner'
        raise
    finally:
        # Keep partial artifacts and the original exception. Do not write into
        # existing run directories, including on argument or mkdir failure.
        try:
            eligible = completed and report['first_failed_gate'] is None
            with gate(report, 'artifact_inventory') if eligible else _passthrough():
                artifacts = {}
                report['artifacts'] = artifacts
                for path in sorted(root.rglob('*')):
                    if path.is_file() or path.is_symlink():
                        key = path.relative_to(root).as_posix()
                        try:
                            artifacts[key] = source(path)
                        except (OSError, ValueError) as exc:
                            artifacts[key] = {'hash_error': str(exc)}
                            if eligible:
                                raise
                if eligible:
                    validate_completion(root, report['stages'], frozen, artifacts)
        except Exception as exc:
            if eligible:
                raise
            report['inventory_error'] = f'{type(exc).__name__}: {exc}'
        finally:
            if report.get('execution_sources_before'):
                try:
                    after = [source(row['path']) for row in report['execution_sources_before']]
                    report['execution_sources_unchanged'] = after == report['execution_sources_before']
                    if not report['execution_sources_unchanged']:
                        report['first_failed_gate'] = report['first_failed_gate'] or 'source_integrity'
                except (OSError, ValueError):
                    report['execution_sources_unchanged'] = False
                    report['first_failed_gate'] = report['first_failed_gate'] or 'source_integrity'
            if (completed and report['first_failed_gate'] is None and
                    tuple(report['stages']) == REQUIRED_STAGES and
                    all(row['status'] == 'passed' for row in report['stages'].values())):
                report['status'] = 'validated'
            else:
                report['first_failed_gate'] = report['first_failed_gate'] or 'runner'
            report['elapsed_seconds'] = time.monotonic() - start
            write_json(root / 'result.json', report)
    require(report['status'] == 'validated', 'Run did not validate; see result.json')
    return report


@contextmanager
def _passthrough():
    yield


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--spaceclaim', type=Path)
    parser.add_argument('--fluent', type=Path)
    parser.add_argument('--run-dir', type=Path)
    parser.add_argument('--check-surface', type=Path)
    parser.add_argument('--out', type=Path)
    parser.add_argument('--timeout', type=int, default=900)
    parser.add_argument('--diagnostic-orthogonal-layers', type=int, choices=[3], default=0)
    args = parser.parse_args()
    if args.check_surface is not None:
        if args.out is None or any((args.spaceclaim, args.fluent, args.run_dir)):
            parser.error('--check-surface requires --out and no native launch arguments')
        write_inspection(args.check_surface, args.out,
                         lambda path, layout: inspect_shell(path, surface_only=True, layout=layout))
        return
    if args.out is not None or not all((args.spaceclaim, args.fluent, args.run_dir)):
        parser.error('Native run requires --spaceclaim, --fluent and --run-dir')
    report = run_benchmark(args)
    print(json.dumps({'status': report['status'], 'result': str(args.run_dir / 'result.json')}))


if __name__ == '__main__':
    main()
