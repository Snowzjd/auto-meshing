"""Write the version-specific native Fluent 2022 R1 airfoil journals.

All CAD and artifact references are resolved at runtime. The CAD importer may
change the native working directory during the Watertight Geometry workflow.
"""
import json
import math
from pathlib import Path


# This script executes inside Fluent's embedded Python interpreter.
WORKFLOW = """import json
import os
import re
import traceback

folder = os.path.dirname(config_path)
with open(config_path) as stream:
    cfg = json.load(stream)
state = {'complete': False, 'events': []}

def persist():
    with open(os.path.join(folder, 'workflow-state.json'), 'w') as stream:
        json.dump(state, stream, indent=2)

def apply(name, arguments=None):
    state['current_task'] = name
    persist()
    task = workflow.TaskObject[name]
    if arguments is not None:
        task.Arguments.setState(arguments)
    task.Execute()
    result = {'task': name, 'state': task.State.getState(),
              'errors': task.Errors.getState(), 'arguments': task.Arguments.getState()}
    state['events'].append(result)
    persist()
    if result['errors'] or result['state'] != 'Up-to-date':
        raise RuntimeError('Native workflow task failed: ' + name)
    return result['arguments']

def compound(parent, name, args):
    state['current_task'] = parent + ' / ' + name
    persist()
    task = workflow.TaskObject[parent]
    task.Arguments.setState(args)
    task.AddChildToTask()
    task.InsertCompoundChildTask()
    return apply(name)

def generate():
    workflow.InitializeWorkflow(WorkflowType='Watertight Geometry')
    apply('Import Geometry', {'FileFormat': 'CAD', 'FileName': cfg['cad'], 'LengthUnit': 'mm'})
    walls = ['airfoil_wall', 'side_walls', 'top_bottom_wall']
    for kind, label, selected, control in [
            ('Curvature', 'fin_curvature', ['airfoil_wall'], {'BOICurvatureNormalAngle': 10.0}),
            ('Proximity', 'wall_gap', walls, {'BOICellsPerGap': 4.0})]:
        args = {'AddChild': 'yes', 'BOIControlName': label, 'BOIExecution': kind,
                'BOIZoneorLabel': 'label', 'BOIFaceLabelList': selected, 'BOIScopeTo': 'faces',
                'BOIMinSize': cfg['surface_min_mm'], 'BOIMaxSize': cfg['surface_max_mm'],
                'BOIGrowthRate': 1.18}
        if kind == 'Curvature':
            args.update(BOIMinSize=cfg['airfoil_min_mm'], BOIMaxSize=cfg['airfoil_max_mm'])
        args.update(control)
        actual = compound('Add Local Sizing', label, args)
        if set(actual.get('BOIFaceLabelList', [])) != set(selected):
            raise RuntimeError('Native sizing label mismatch: ' + label)
    surface = apply('Generate the Surface Mesh', {
        'CFDSurfaceMeshControls': {
            'MinSize': cfg['surface_min_mm'], 'MaxSize': cfg['surface_max_mm'],
            'GrowthRate': 1.18, 'SizeFunctions': 'Curvature & Proximity',
            'CurvatureNormalAngle': 10.0, 'CellsPerGap': 4.0, 'ScopeProximityTo': 'faces-and-edges'},
        'SurfaceMeshPreferences': {'ShowSurfaceMeshPreferences': True, 'SelfIntersectCheck': 'yes'}})
    zones = ['inlet', 'outlet'] + walls
    if set(surface.get('OriginalZones', [])) != set(zones):
        raise RuntimeError('Surface mesh boundary zones do not match CAD names')
    describe = workflow.TaskObject['Describe Geometry']
    describe.UpdateChildTasks(SetupTypeChanged=False)
    apply('Describe Geometry', {'SetupType': 'The geometry consists of only fluid regions with no voids',
          'CappingRequired': 'No', 'InvokeShareTopology': 'No', 'NonConformal': 'No'})
    describe.UpdateChildTasks(SetupTypeChanged=True)
    # V221 assigns inlet and outlet from their exact labels during Describe Geometry.
    # Resubmitting the table without the GUI's internal row state fails on this release.
    # The independent reopened zone table verifies the actual persisted boundary types.
    apply('Update Boundaries')
    apply('Update Regions')
    layers = {'AddChild': 'yes', 'BLControlName': 'airfoil_layers', 'OffsetMethodType': 'uniform',
              'NumberOfLayers': cfg['layers'], 'FirstHeight': cfg['first_height_mm'], 'Rate': cfg['growth_rate'],
              'FaceScope': {'GrowOn': 'only-walls', 'RegionsType': 'fluid-regions'}}
    actual = compound('Add Boundary Layers', 'airfoil_layers', layers)
    if set(actual.get('BLZoneList', [])) != set(walls):
        raise RuntimeError('Native prism growth scope does not match all three wall groups')
    apply('Generate the Volume Mesh', {'VolumeFill': 'poly-hexcore', 'MeshSolidRegions': False,
          'VolumeFillControls': {'HexMinCellLength': cfg['core_min_mm'], 'HexMaxCellLength': cfg['core_max_mm']}})
    state['generated'] = True
    persist()

def improve():
    if state.get('generated') is not True:
        raise RuntimeError('The native volume generation did not complete')
    with open(os.path.join(folder, 'generation.trn'), 'rb') as stream:
        generation = stream.read()
    counts = re.findall(rb'(?im)^[- ]+([0-9]+) cells were created in[ ]*:', generation)
    if len(counts) != 1 or not 0 < int(counts[0]) < 1000000:
        raise RuntimeError('Missing, ambiguous or excessive native volume cell count')
    state['generated_cells'] = int(counts[0])
    state['current_task'] = 'Improve Volume Mesh'
    persist()
    improved = meshing.VolumeMeshImprove(CellQualityLimit=0.20)
    state['events'].append({'task': 'Improve Volume Mesh', 'result': improved,
                            'arguments': {'CellQualityLimit': 0.20}})
    if improved is not True:
        raise RuntimeError('VolumeMeshImprove did not return success')
    state['complete'] = True
    persist()
    print('AM11_WATERTIGHT_WORKFLOW_COMPLETE')

try:
    if native_stage == 'generate':
        generate()
    elif native_stage == 'improve':
        with open(os.path.join(folder, 'workflow-state.json')) as stream:
            state = json.load(stream)
        improve()
    else:
        raise ValueError('Unknown embedded stage')
except Exception:
    if 'error' not in state:
        state['error'] = traceback.format_exc()
    persist()
    raise
"""


def _path(value):
    path = Path(value).resolve().as_posix()
    if any(c in path for c in ('"', '\n', '\r')):
        raise ValueError("Path is not valid in a native journal")
    return path


def _write(path, text):
    with path.open("x", encoding="utf-8", newline="\n") as stream:
        stream.write(text)
    return path


def write_meshing_journal(directory, cad_path, *, first_height_mm, growth_rate=1.15, layers=6,
                          surface_min_mm=0.025, surface_max_mm=0.16, core_min_mm=0.08, core_max_mm=0.20,
                          airfoil_min_mm=None, airfoil_max_mm=None):
    directory = Path(directory).resolve(strict=True)
    if not Path(cad_path).is_file():
        raise ValueError("The external CAD artifact must exist")
    airfoil_min_mm = surface_min_mm if airfoil_min_mm is None else airfoil_min_mm
    airfoil_max_mm = surface_max_mm if airfoil_max_mm is None else airfoil_max_mm
    sizes = (first_height_mm, growth_rate, surface_min_mm, surface_max_mm, core_min_mm, core_max_mm,
             airfoil_min_mm, airfoil_max_mm)
    if any(isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v) or v <= 0 for v in sizes):
        raise ValueError("Meshing lengths and growth rate must be finite and positive")
    if (surface_min_mm > 0.03 or surface_min_mm > surface_max_mm or core_min_mm > core_max_mm
            or airfoil_min_mm > 0.03 or airfoil_min_mm > airfoil_max_mm
            or layers != 6 or not 1.08 <= growth_rate <= 1.2):
        raise ValueError("Airfoil sizing or layer settings outside the benchmark contract")
    cfg = _write(directory / "meshing-input.json", json.dumps({
        'cad': _path(cad_path), 'first_height_mm': first_height_mm, 'growth_rate': growth_rate,
        'layers': layers, 'surface_min_mm': surface_min_mm, 'surface_max_mm': surface_max_mm,
        'core_min_mm': core_min_mm, 'core_max_mm': core_max_mm,
        'airfoil_min_mm': airfoil_min_mm, 'airfoil_max_mm': airfoil_max_mm}, indent=2))
    script = _write(directory / "native-workflow.py", "config_path = " + repr(_path(cfg)) + "\n" + WORKFLOW)
    expression = "exec(open(" + repr(_path(script)) + ").read())"
    # An embedded Python exception alone does not abort a Fluent Scheme journal.
    # The explicit completion file gates the native mesh save.
    ready = directory / "ready-to-save"
    if ready.exists() or (directory / "mesh.msh.h5").exists():
        raise FileExistsError("Native generation artifacts already exist")
    with script.open("a", encoding="utf-8", newline="\n") as stream:
        stream.write("if state['complete']:\n    with open(" + repr(_path(ready)) +
                     ", 'x') as witness: witness.write('complete')\n")
    save = '/file/write-mesh "' + _path(directory / "mesh.msh.h5") + '"'
    text = '/file/start-transcript "' + _path(directory / "generation.trn") + '"\n'
    text += '(%py-exec ' + json.dumps("native_stage = 'generate'; " + expression) + ')\n'
    # Closing the native transcript flushes its census before the save decision.
    text += '/file/stop-transcript\n/file/start-transcript "' + _path(directory / "improvement.trn") + '"\n'
    text += '(%py-exec ' + json.dumps("native_stage = 'improve'; " + expression) + ')\n'
    text += '(if (file-exists? ' + json.dumps(_path(ready)) + ') (begin (ti-menu-load-string "/mesh/check-mesh") '
    text += '(ti-menu-load-string ' + json.dumps(save) + ')))\n/exit yes\n'
    return _write(directory / "generate.jou", text)


def write_solver_journal(directory, mesh_path):
    directory = Path(directory).resolve(strict=True)
    text = '/file/start-transcript "' + _path(directory / "reopen.trn") + '"\n'
    text += '/file/read-case "' + _path(mesh_path) + '"\n'
    text += '/mesh/check\n/mesh/check-verbosity 2\n/mesh/quality\n/define/boundary-conditions/list-zones\n/exit yes\n'
    return _write(directory / "reopen.jou", text)


def write_skewness_journal(directory, mesh_path):
    directory = Path(directory).resolve(strict=True)
    text = '/file/start-transcript "' + _path(directory / "skew.trn") + '"\n'
    text += '/file/read-mesh "' + _path(mesh_path) + '"\n'
    text += '/report/quality-method skewness volume\n/report/cell-quality-limits fluid ()\n/exit yes\n'
    return _write(directory / "skew.jou", text)
