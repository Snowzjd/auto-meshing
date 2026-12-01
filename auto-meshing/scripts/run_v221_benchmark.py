#!/usr/bin/env python3
"""Run a public single-fluid duct benchmark using native Fluent V221 journals.

Requires a licensed Fluent 2022 R1 executable, numpy and h5py. This is a
fixture-specific development harness, not an arbitrary CAD/batch adapter.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import time

from generate_surface_fixture import generate


NATIVE = '''import json, os
run_directory = os.path.dirname(os.path.abspath('config.json'))
def artifact(name):
    return os.path.join(run_directory,name)
with open('config.json') as stream:
    cfg = json.load(stream)
events = []
def capture(name):
    task = workflow.TaskObject[name]
    state = task.State.getState()
    errors = task.Errors.getState()
    events.append({'task':name, 'state':state, 'errors':errors,
                   'arguments':task.Arguments.getState()})
    with open(artifact('tasks.json'),'w') as stream:
        json.dump(events,stream,indent=2)
    print('AUTO_MESH_TASK',name,state,errors)
    if errors or state != 'Up-to-date':
        raise RuntimeError('Task did not complete: '+name)
def run(name, args=None):
    task = workflow.TaskObject[name]
    if args: task.Arguments.setState(args)
    task.Execute()
    capture(name)
workflow.InitializeWorkflow(WorkflowType='Watertight Geometry')
native_cad = cfg.get('geometry_format') == 'scdoc'
if native_cad:
    run('Import Geometry',{'FileFormat':'CAD','FileName':cfg['input'],'LengthUnit':'mm'})
else:
    run('Import Geometry',{'FileFormat':'Mesh','MeshFileName':cfg['input'],
                          'MeshUnit':'m','LengthUnit':'mm'})
run('Add Local Sizing',{'AddChild':'no'})
run('Generate the Surface Mesh',{'CFDSurfaceMeshControls':{
    'MinSize':cfg['size_mm']/2,'MaxSize':cfg['size_mm'],'GrowthRate':1.2}})
workflow.TaskObject['Describe Geometry'].UpdateChildTasks(SetupTypeChanged=False)
setup_type = ('The geometry consists of both fluid and solid regions and/or voids'
              if cfg.get('fixture') == 'cht' else
              'The geometry consists of only fluid regions with no voids')
run('Describe Geometry',{'SetupType':setup_type,
    'CappingRequired':'No','InvokeShareTopology':'No','NonConformal':'No'})
workflow.TaskObject['Describe Geometry'].UpdateChildTasks(SetupTypeChanged=True)
run('Update Boundaries')
if cfg.get('fixture') == 'cht':
    run('Create Regions')
    run('Update Regions',{'OldRegionNameList':['fluid','solid'] if native_cad else ['fluid_ymax','solid_ymin'],
        'RegionNameList':['fluid','solid'],'RegionTypeList':['fluid','solid']})
else:
    run('Update Regions')
if cfg['layers']:
    task = workflow.TaskObject['Add Boundary Layers']
    layer_args = {'AddChild':'yes','BLControlName':'duct_layers',
        'NumberOfLayers':3,'OffsetMethodType':'smooth-transition','Rate':1.2,
        'FaceScope':{'GrowOn':'only-walls','RegionsType':'fluid-regions'}}
    if cfg.get('layer_profile') == 'uniform-0.1mm':
        layer_args.update({'OffsetMethodType':'uniform','FirstHeight':0.1})
    task.Arguments.setState(layer_args)
    task.AddChildToTask()
    task.InsertCompoundChildTask()
    run('duct_layers')
else:
    run('Add Boundary Layers',{'AddChild':'no'})
volume_args = {'VolumeFill':cfg['family'],'MeshSolidRegions':True,'VolumeFillControls':{
    'HexMaxCellLength':cfg['size_mm'],'HexMinCellLength':cfg['size_mm']/2}}
# In V221, explicitly overriding PrismLayers=True bypassed the scoped control
# in the measured regression. Let the workflow resolve this dynamic default.
if not cfg['layers']:
    volume_args['PrismLayers'] = False
run('Generate the Volume Mesh',volume_args)
with open(artifact('workflow-state.json'),'w') as stream:
    json.dump(workflow.TaskObject.getState(),stream,indent=2)
print('AUTO_MESH_GENERATED')
'''


def write_json(path, data):
    with Path(path).open('x', encoding='utf-8') as stream:
        json.dump(data, stream, indent=2, ensure_ascii=False, allow_nan=False)
        stream.write('\n')


def require_mesh_identity(path, source):
    """Bind inspection and reopen evidence to the same saved artifact bytes."""
    path = Path(path).resolve()
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if (Path(source['path']).resolve() != path or source['bytes'] != path.stat().st_size
            or source['sha256'] != digest):
        raise RuntimeError('Mesh identity changed between evidence stages')
    return digest


def write_journals(directory, diagnostic_orthogonal_layers=0):
    """CAD import changes Fluent's cwd: bind all artifact commands absolutely."""
    directory = Path(directory).resolve()
    def quoted(name): return '"'+(directory/name).as_posix()+'"'
    if diagnostic_orthogonal_layers not in (0, 3):
        raise ValueError('Only the three-layer diagnostic is supported')
    if diagnostic_orthogonal_layers:
        marker = "run('Generate the Volume Mesh',volume_args)"
        before, after = NATIVE.split(marker)
        (directory/'before-volume.py').write_text(before, encoding='ascii')
        (directory/'volume.py').write_text(marker+after, encoding='ascii')
        generation = ('(%py-exec "exec(open(\'before-volume.py\').read())")\n'
                      '/mesh/prism/controls/normal/orthogonal-layers 3\n'
                      '/mesh/prism/list-parameters\n'
                      '(%py-exec "exec(open(\'volume.py\').read())")\n'
                      '/mesh/prism/list-parameters\n')
    else:
        generation = '(%py-exec "exec(open(\'workflow.py\').read())")\n'
    (directory/'generate.jou').write_text(
        '/file/start-transcript '+quoted('generation.trn')+'\n'
        +generation+
        '/file/write-mesh '+quoted('mesh.msh.h5')+'\n/mesh/check-mesh\n/exit yes\n',encoding='utf-8')
    (directory/'reopen.jou').write_text(
        '/file/start-transcript '+quoted('reopen.trn')+'\n/file/read-case '+quoted('mesh.msh.h5')+'\n'
        '/mesh/check\n/mesh/quality\n/define/boundary-conditions/list-zones\n/exit yes\n',encoding='utf-8')


def contains_fluent_error(content):
    # Fluent sometimes inserts this message in the middle of an echoed TUI
    # command rather than at the start of a line, while still exiting with 0.
    return bool(re.search(r'(?im)^\s*(?:Error:|Traceback|Fatal error|Error Object:)', content)
                or re.search(r'(?i)invalid command\s*\[', content))


def require_orthogonal_diagnostic_evidence(content):
    values = list(re.finditer(r'(?m)^prism/orthogonal-layers\s*=\s*(\d+)\s*$', content))
    lists = list(re.finditer(r'(?m)^>\s*/mesh/prism/list-parameters\s*$',content))
    volume_command = '> (%py-exec "exec(open(\'volume.py\').read())")'
    starts = list(re.finditer(r'(?m)^'+re.escape(volume_command)+r'\s*$',content))
    ends = list(re.finditer(r'(?m)^AUTO_MESH_GENERATED\s*$',content))
    if ([v.group(1) for v in values] != ['3','3'] or len(lists)!=2 or
        len(starts)!=1 or len(ends)!=1 or not
        lists[0].start() < values[0].start() < starts[0].start() < ends[0].start()
            < lists[1].start() < values[1].start()):
        raise RuntimeError('Orthogonal diagnostic setting not confirmed before and after generation')


def run_fluent(executable, directory, journal, meshing, timeout):
    command = [str(executable), '3ddp']
    if meshing:
        command.append('-meshing')
    command += ['-g', '-t2', '-i', journal]
    output = directory / (Path(journal).stem + '-console.txt')
    with output.open('xb') as stream:
        proc = subprocess.Popen(command, cwd=directory, stdout=stream,
                                stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL)
        try:
            code = proc.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            # Only the launched process tree; never kill unrelated Fluent jobs.
            if os.name == 'nt':
                subprocess.run(['taskkill', '/PID', str(proc.pid), '/T', '/F'],
                               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            else:
                proc.kill()
            proc.wait(timeout=30)
            raise RuntimeError('Fluent timed out; launched process tree stopped')
    content = output.read_text(encoding='utf-8', errors='replace')
    if code or contains_fluent_error(content):
        raise RuntimeError('Fluent failed; inspect '+output.name)
    if 'Welcome to ANSYS Fluent 2022 R1' not in content:
        raise RuntimeError('This harness only verifies V221 (2022 R1)')
    return content


def parse_reopen(text, expected_cell_zones=1):
    # These journals issue each command once. Reject combined/stale sessions
    # instead of choosing the first plausible number from a console dump.
    commands = ['/file/read-case','/mesh/check','/mesh/quality',
                '/define/boundary-conditions/list-zones','/exit']
    positions = []
    for command in commands:
        found = list(re.finditer(r'(?m)^>\s*'+re.escape(command)+r'(?:\s|$)',text))
        if len(found) != 1:
            raise ValueError('Missing or repeated reopen command: '+command)
        positions.append(found[0].start())
    if positions != sorted(positions):
        raise ValueError('Unexpected reopen command order')
    read, check, quality, zones = [text[a:b] for a,b in zip(positions,positions[1:])]
    if contains_fluent_error(text):
        raise ValueError('Reopen console contains a runtime error')
    if re.search(r'(?im)^\s*(?:warning|error|fatal)\b',check+quality):
        raise ValueError('Mesh check or quality emitted a diagnostic')
    if re.search(r'(?i)(?:mesh check failed|negative volumes? detected|invalid mesh|non-positive volumes? detected)',text):
        raise ValueError('Reopen console contains a mesh failure diagnostic')
    def metric(pattern, section):
        all_found = re.findall(pattern,text,re.I)
        found = re.findall(pattern,section,re.I)
        if len(all_found) != 1 or len(found) != 1:
            raise ValueError('Missing, misplaced or ambiguous reopen metric: '+pattern)
        value = float(found[0])
        if not math.isfinite(value):
            raise ValueError('Non-finite reopen metric')
        return value
    if not re.search(r'Checking mesh\.*\s*Done\.', check):
        raise ValueError('No completed solver mesh/check')
    counts = re.findall(r'([0-9]+) cells,\s+([0-9]+) cell zones?', read)
    if len(counts) != 1 or int(counts[0][1]) != expected_cell_zones:
        raise ValueError('Missing or unexpected solver cell-zone count')
    return {
        'cells': int(counts[0][0]),
        'cell_zones': int(counts[0][1]),
        'minimum_orthogonal_quality': metric(r'Minimum Orthogonal Quality\s*=\s*([\d.eE+\-]+)',quality),
        'maximum_aspect_ratio': metric(r'Maximum Aspect Ratio\s*=\s*([\d.eE+\-]+)',quality),
        'minimum_volume_m3': metric(r'minimum volume \(m3\):\s*([\d.eE+\-]+)',check),
        'total_volume_m3': metric(r'total volume \(m3\):\s*([\d.eE+\-]+)',check),
        'mesh_check_completed': True,
    }


def acceptance_checks(metrics, evidence):
    return {
        'topology':evidence['passed'],
        'cell_limit':0 < metrics['cells'] < 1000000,
        'cell_count_agrees':metrics['cells'] == evidence['counts']['cells'],
        'encoded_hexahedra_present':evidence['counts']['encoded_cell_types'].get('4',0) > 0,
        'quality':metrics['minimum_orthogonal_quality'] >= 0.1,
        'positive_volume':metrics['minimum_volume_m3'] > 0,
        'physical_volume':abs(metrics['total_volume_m3']/4e-6-1) <= 1e-6,
    }


def layer_coverage_complete(generated, evidence):
    if not re.search(r'(?m)^Generating Prisms\.\.\.',generated):
        raise ValueError('Requested layers have no prism-generation evidence')
    expected = {'wall_ymin','wall_ymax','wall_zmin','wall_zmax'}
    walls = evidence['walls']
    if set(walls) != expected:
        raise ValueError('Boundary-layer evidence is missing a wall')
    return all(v['wall_face_count'] > 0 and
               v['identifiable_stack_face_count'] == v['wall_face_count']
               for v in walls.values())


def assess_layers(generated,evidence):
    return {'status':'needs_review',
            'all_faces_have_identifiable_stacks':layer_coverage_complete(generated,evidence),
            'reason':'Topology and a generation-start marker do not certify layer attribution or a prescribed height profile.'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fluent', type=Path, required=True)
    parser.add_argument('--run-dir', type=Path, required=True)
    parser.add_argument('--family', choices=['poly-hexcore', 'hexcore'], default='poly-hexcore')
    parser.add_argument('--size-mm', type=float, choices=[0.5, 1.0], default=1.0)
    parser.add_argument('--layers', type=int, choices=[0, 3], default=0)
    parser.add_argument('--layer-profile',choices=['smooth-transition','uniform-0.1mm'],default='smooth-transition')
    parser.add_argument('--diagnostic-orthogonal-layers',type=int,choices=[3],default=0,
                        help='Experimental three-layer orthogonality diagnostic, not a certified layer profile')
    parser.add_argument('--timeout', type=int, default=900, help='Seconds per Fluent process')
    args = parser.parse_args()
    if not args.fluent.is_file() or args.timeout < 1:
        parser.error('An existing Fluent executable and positive timeout are required')
    if args.layer_profile != 'smooth-transition' and args.layers != 3:
        parser.error('The uniform height profile requires --layers 3')
    if args.diagnostic_orthogonal_layers and (args.layers != 3 or args.layer_profile != 'uniform-0.1mm'):
        parser.error('The orthogonal diagnostic requires the frozen three-layer uniform-height contract')
    # Fail early if the inspection dependencies are unavailable.
    from inspect_fluent_mesh import inspect_mesh
    directory = args.run_dir.resolve()
    directory.mkdir(parents=True, exist_ok=False)
    mesh, _ = generate(directory / 'input')
    config = {'input':mesh.resolve().as_posix(), 'family':args.family,
              'size_mm':args.size_mm, 'layers':args.layers,'layer_profile':args.layer_profile}
    if args.diagnostic_orthogonal_layers:
        config['diagnostic_orthogonal_layers'] = args.diagnostic_orthogonal_layers
    height_contract = ({'first_height_m':.0001,'growth_rate':1.2,
                        'total_height_m':.000364,'relative_tolerance':.05}
                       if args.layer_profile == 'uniform-0.1mm' else None)
    criteria = {'cell_limit_exclusive':1000000, 'minimum_orthogonal_quality':0.1,
                'positive_minimum_volume':True, 'expected_volume_m3':4e-6,
                'volume_relative_tolerance':1e-6, 'connected_components':1,
                'requested_layers':args.layers,
                'height_contract':height_contract,
                'layer_coverage_validation':'report identifiable stacks; inflation attribution/profile still needs_review even if all faces identifiable'}
    write_json(directory/'config.json',config)
    write_json(directory/'criteria.json',criteria)
    (directory/'workflow.py').write_text(NATIVE,encoding='ascii')
    write_journals(directory,args.diagnostic_orthogonal_layers)
    start = time.monotonic()
    try:
        generated = run_fluent(args.fluent.resolve(),directory,'generate.jou',True,args.timeout)
        if 'AUTO_MESH_GENERATED' not in generated:
            raise RuntimeError('Generation completion marker missing')
        if args.diagnostic_orthogonal_layers:
            require_orthogonal_diagnostic_evidence(generated)
        output = directory/'mesh.msh.h5'
        if not output.is_file() or output.stat().st_size == 0:
            raise RuntimeError('Mesh output missing or empty')
        evidence = inspect_mesh(output)
        write_json(directory/'topology.json',evidence)
        require_mesh_identity(output,evidence['source'])
        reopened = run_fluent(args.fluent.resolve(),directory,'reopen.jou',False,args.timeout)
        metrics = parse_reopen(reopened)
        write_json(directory/'reopen-metrics.json',metrics)
        checks = acceptance_checks(metrics,evidence)
        if not all(checks.values()):
            raise RuntimeError('Acceptance checks failed: '+str(checks))
        layer_evidence = None
        complete_layers = True
        layer_assessment = None
        if args.layers:
            from inspect_boundary_layers import inspect_layers
            layer_evidence = inspect_layers(output,args.layers,height_contract)
            write_json(directory/'boundary-layers.json',layer_evidence)
            layer_assessment = assess_layers(generated,layer_evidence)
            complete_layers = layer_assessment['all_faces_have_identifiable_stacks']
            require_mesh_identity(output,layer_evidence['source'])
        mesh_sha = require_mesh_identity(output,evidence['source'])
        checks['mesh_identity'] = True
        report = {'status':layer_assessment['status'] if layer_assessment else 'validated',
                  'scope':'public single-fluid duct; no multi-region interface or CFD validation',
                  'mesh_path':str(output),'bytes':output.stat().st_size,
                  'sha256':mesh_sha,
                  'metrics':metrics,'checks':checks,'elapsed_seconds':time.monotonic()-start,
                  'boundary_layer_coverage':('complete identifiable stacks' if complete_layers else
                     'partial identifiable stacks; unresolved faces retained') if args.layers else 'not requested',
                  'layer_inspection_file':'boundary-layers.json' if args.layers else None}
        report['layer_assessment'] = layer_assessment
        if height_contract:
            report['height_contract_passed'] = all(w['height_contract']['all_faces_satisfied']
                                                   for w in layer_evidence['walls'].values())
            if any(w['height_contract']['face_count_by_status']['violated']
                   for w in layer_evidence['walls'].values()):
                report['status'] = 'failed'
                report['failure_reason'] = 'Measured boundary-layer heights violate the frozen contract'
        write_json(directory/'result.json',report)
        print(json.dumps(report,ensure_ascii=False,indent=2))
        if report['status'] == 'failed':
            raise SystemExit(2)
    except Exception as exc:
        write_json(directory/'failure.json',{'status':'failed','error':str(exc),
                                           'elapsed_seconds':time.monotonic()-start})
        raise


if __name__ == '__main__':
    main()
