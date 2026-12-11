"""Produce one V221 native AM-04-02 scaffold for subsequent inspection."""
import argparse
import inspect
import json
from pathlib import Path
import re
import traceback
import uuid

from am04_geometry import read_json_record
from am0402_cad import GATE_SCHEMA, PHASE, validate_observation
from inspect_cht_mesh import inspect_cht_mesh
from run_v221_benchmark import contains_fluent_error, run_fluent
from run_v221_native_layer_benchmark import (
    echo_positions, frozen_json, hdf_header, local_path, one, plain_local_file,
    py_exec, quoted, readback_matches, require, same_path, same_source, source,
    unchanged, write_json,
)

SURFACE, VOLUME = "surface.msh.h5", "volume.msh.h5"
PHASES = ("prepare", "volume", "seal")
REGIONS = ["fluid", "solid"]
ZONES = ["fluid_ymax", "fluid_zmin", "fluid_zmax", "fluid_solid_interface"]
MESH_CHECK = "/mesh/check-mesh"
LAYER, GENERATE = "duct_layers", "Generate the Volume Mesh"

def region_mapping_matches(actual):
    if not isinstance(actual, dict):
        return False
    columns = [actual.get(key) for key in ("OldRegionNameList", "RegionNameList", "RegionTypeList")]
    if not all(isinstance(col, list) and len(col) == 2 and all(isinstance(v, str) for v in col)
               for col in columns):
        return False
    return set(zip(*columns)) == {("fluid", "fluid", "fluid"), ("solid", "solid", "solid")}


def scope_mismatch(actual, zones):
    nested = actual.get("FaceScope")
    for key, expected in (("BLZoneList", zones), ("BLRegionList", ["fluid"])):
        values = [state[key] for state in (actual, nested) if isinstance(state, dict) and key in state]
        if not values or not all(isinstance(value, list) and all(isinstance(v, str) for v in value)
                                 and sorted(value) == sorted(expected) for value in values):
            return key
    return None


def layer_child_matches(parent, topology, expected):
    child_ids = parent.get("TaskList")
    workflow = topology.get("workflow")
    if not (isinstance(child_ids, list) and len(child_ids) == 1 and isinstance(child_ids[0], str)
            and "InactiveTaskList" in parent and parent["InactiveTaskList"] in (None, [])
            and isinstance(workflow, dict)):
        return False
    child = workflow.get(child_ids[0])
    return isinstance(child, dict) and child.get("_name_") == expected


def task_completed(row):
    return (row.get("State") == "Up-to-date" and "Errors" in row and not row["Errors"]
            and isinstance(row.get("Arguments"), dict))


def describe_tree_matches(snapshot):
    workflow = snapshot.get("workflow")
    if not isinstance(workflow, dict):
        return False
    names = ("Describe Geometry", "Update Boundaries", "Create Regions", "Update Regions")
    tasks = {name: [] for name in names}
    for state in workflow.values():
        if isinstance(state, dict) and state.get("_name_") in names:
            tasks[state["_name_"]].append(state)
    row = snapshot["task"]
    return all(len(records) == 1 for records in tasks.values()) and all(
        key in tasks["Describe Geometry"][0] and tasks["Describe Geometry"][0][key] == row[key]
        for key in ("State", "Errors", "Arguments")
    )


# Embedded Fluent Python has no repository imports. Use the exact same readback
# predicates in the generated phases and the independent host reader.
NATIVE_PREDICATES = (region_mapping_matches, scope_mismatch, layer_child_matches,
                     task_completed, describe_tree_matches)
NATIVE = "\n\n".join(inspect.getsource(fn) for fn in NATIVE_PREDICATES) + r'''
import hashlib, json, os, traceback
with open(CONFIG, encoding='utf-8') as stream:
    cfg = json.load(stream)
root = os.path.dirname(CONFIG)
args = cfg['arguments']

def path(name):
    return os.path.join(root, name).replace(chr(92), '/')

def need(ok, reason):
    if not ok:
        raise RuntimeError(reason)

def dump(name, value):
    with open(path(name), 'x', encoding='utf-8') as stream:
        json.dump(value, stream, indent=2, allow_nan=False)

def identity(p):
    need(os.path.isabs(p) and not os.path.islink(p) and os.path.isfile(p), 'Not a plain file: ' + p)
    h, n = hashlib.sha256(), 0
    with open(p, 'rb') as stream:
        for block in iter(lambda: stream.read(1048576), b''):
            h.update(block)
            n += len(block)
    return {'path': p, 'sha256': h.hexdigest(), 'bytes': n}

def expect(ref):
    need(identity(ref['path']) == ref, 'Changed: ' + ref['path'])

def bindings():
    for ref in cfg['bindings']:
        expect(ref)

def field(row, key, getter):
    value = None
    try:
        value = getter()
        json.dumps(value, allow_nan=False)
        row[key] = value
    except Exception as exc:
        row[key + '_unavailable'] = {'error': repr(exc), 'value_repr': repr(value)}

def task_state(name):
    row = {}
    fields = ('State', 'Errors', 'Arguments')
    if name == 'Add Boundary Layers':
        fields += ('TaskList', 'InactiveTaskList')
    for key in fields:
        field(row, key, lambda: getattr(workflow.TaskObject[name], key).getState())
    return row

def snapshot(name):
    row = {}
    field(row, 'workflow', lambda: workflow.TaskObject.getState())
    if name:
        row['task'] = task_state(name)
    return row

def step(label, action, name=None):
    row = {'before': snapshot(name)}
    try:
        result = action()
    except Exception:
        row['error'] = traceback.format_exc()
        raise
    finally:
        row['after'] = snapshot(name)
        dump('step-' + label + '.json', row)
    return result, row['after']

def completed(row, name):
    need(task_completed(row), 'Missing or failed task readback: ' + name)
    return row['Arguments']

def run(name, label=None, set_arguments=True):
    def execute():
        task = workflow.TaskObject[name]
        if set_arguments and name in args and name != 'duct_layers':
            task.Arguments.setState(args[name])
        task.Execute()
    _, after = step(label or name, execute, name)
    completed(after['task'], name)
    return after

def describe_geometry():
    name = 'Describe Geometry'
    task = workflow.TaskObject[name]
    step('describe-children-False', lambda: task.UpdateChildTasks(SetupTypeChanged=False), name)
    run(name)
    _, current = step('describe-children-True', lambda: task.UpdateChildTasks(SetupTypeChanged=True), name)
    row = current['task']
    need('Errors' in row and not row['Errors'], 'Describe Geometry child-tree update failed')
    if row.get('State') == 'Out-of-date':
        current = run(name, 'describe-reexecute', set_arguments=False)
        row = current['task']
    actual = completed(row, name)
    need(all(actual.get(key) == value for key, value in args[name].items()),
         'Describe Geometry arguments changed after child-tree update')
    need(describe_tree_matches(current), 'Describe Geometry and latest child tree do not agree')
    dump('describe-current.json', current)

def prepare():
    for output in (cfg['surface'], cfg['mesh']):
        need(not os.path.lexists(path(output)), 'Output already exists: ' + output)
    step('initialize', lambda: workflow.InitializeWorkflow(WorkflowType='Watertight Geometry'))
    cad = identity(cfg['cad']['path'])
    need(cad == cfg['cad'], 'CAD changed before import')
    print('AUTO_NATIVE_IMPORT_BEGIN')
    try:
        run('Import Geometry')
    finally:
        after = identity(cad['path'])
        dump('cad-import.json', {'before': cad, 'after': after})
    need(after == cad, 'CAD changed during import')
    print('AUTO_NATIVE_IMPORT_END')
    run('Add Local Sizing')
    run('Generate the Surface Mesh')
    describe_geometry()
    run('Update Boundaries')
    run('Create Regions')
    regions = run('Update Regions')['task']['Arguments']
    need(region_mapping_matches(regions), 'Unexpected native Update Regions mapping')
    pending = task_state('Generate the Volume Mesh')
    state = pending.get('State')
    need(isinstance(state, str) and state.strip() and state != 'Up-to-date'
         and 'Errors' in pending and not pending['Errors'],
         'Volume task must not be up-to-date at surface save')
    dump('surface-ready.json', {'volume_task': pending})
    return {'cad': cad}

def prior(phase):
    with open(path(phase + '-phase.json'), encoding='utf-8') as stream:
        row = json.load(stream)
    need(row['nonce'] == cfg['nonce'] and row['phase'] == phase, 'Wrong predecessor phase')
    return row

def verify_scope(parent_name):
    region = task_state('Update Regions')
    layer = task_state('duct_layers')
    parent = task_state(parent_name)
    topology = snapshot(None)
    dump('pre-volume-scope.json', {'regions': region, 'layer': layer,
                                  'parent': parent, 'topology': topology})
    need(region_mapping_matches(completed(region, 'Update Regions')),
         'Unexpected native Update Regions mapping')
    actual = completed(layer, 'duct_layers')
    for key, expected in args['duct_layers'].items():
        if key == 'FaceScope':
            scope = actual.get(key) or {}
            need(all(scope.get(k) == v for k, v in expected.items()), 'Unexpected FaceScope controls')
        else:
            need(actual.get(key) == expected, 'Unexpected layer argument: ' + key)
    mismatch = scope_mismatch(actual, cfg['zones'])
    need(mismatch is None, 'Unexpected executed layer scope: ' + str(mismatch))
    completed(parent, parent_name)
    need(layer_child_matches(parent, topology, 'duct_layers'),
         'Could not identify the unique active boundary-layer child')


def volume():
    need(prior('prepare')['cad'] == cfg['cad'], 'Wrong import identity')
    surface = identity(path(cfg['surface']))
    dump('surface-save.json', surface)
    need(surface['bytes'] > 0 and not os.path.lexists(path(cfg['mesh'])), 'Invalid save boundary')
    name = 'Add Boundary Layers'
    def insert():
        parent = workflow.TaskObject[name]
        parent.Arguments.setState(args['duct_layers'])
        parent.AddChildToTask()
        parent.InsertCompoundChildTask()
    step('insert-layer', insert, name)
    run('duct_layers')
    verify_scope(name)
    expect(surface)
    print('AUTO_NATIVE_VOLUME_BEGIN')
    run('Generate the Volume Mesh')
    print('AUTO_NATIVE_VOLUME_END')
    expect(surface)
    return {'surface': surface}

def seal():
    surface = prior('volume')['surface']
    mesh = identity(path(cfg['mesh']))
    dump('volume-save.json', mesh)
    expect(surface)
    need(mesh['bytes'] > 0 and mesh['sha256'] != surface['sha256'], 'Missing or duplicate volume save')
    return {'cad': identity(cfg['cad']['path']), 'surface': surface, 'mesh': mesh}

def execute_phase():
    bindings()
    result = {'prepare': prepare, 'volume': volume, 'seal': seal}[STAGE]()
    bindings()
    return result

result, _ = step('phase-' + STAGE, execute_phase)
result.update(phase=STAGE, nonce=cfg['nonce'])
dump(STAGE + '-phase.json', result)
print('AM0402_NATIVE_' + cfg['nonce'] + '_' + STAGE)
'''


def load_gate(cad, report_path):
    gate, report = read_json_record(plain_local_file(report_path))
    fields = {
        "schema", "status", "phase", "nonce", "spaceclaim", "native_observation_path",
        "cad_before", "cad_after", "script_before", "script_after", "native_observation",
        "native_observation_after", "measurements",
    }
    require(isinstance(gate, dict) and set(gate) == fields and gate["schema"] == GATE_SCHEMA
            and gate["status"] == "passed" and gate["phase"] == PHASE
            and isinstance(gate["nonce"], str) and re.fullmatch(r"[0-9a-f]{32}", gate["nonce"]),
            "Not a passed independent CAD host gate")
    local_path(gate["spaceclaim"])
    raw, observation = read_json_record(plain_local_file(gate["native_observation_path"]))
    script = source(gate["script_before"]["path"])
    for current, keys in (
        (cad, ("cad_before", "cad_after")), (script, ("script_before", "script_after")),
        (observation, ("native_observation", "native_observation_after")),
    ):
        require(all(same_source(current, gate[key]) for key in keys), "Stale CAD gate: " + keys[0])
    measured = validate_observation(raw, gate["nonce"], gate["cad_before"], gate["script_before"])
    require(json.dumps(measured, sort_keys=True) == json.dumps(gate["measurements"], sort_keys=True),
            "Gate measurements do not match the native observation")
    for ref in (report, observation, script):
        unchanged(ref)
    return (report, observation, script)


def arguments(cad):
    return {
        "Import Geometry": {"FileFormat": "CAD", "FileName": cad["path"], "LengthUnit": "mm"},
        "Add Local Sizing": {"AddChild": "no"},
        "Generate the Surface Mesh": {"CFDSurfaceMeshControls": {
            "MinSize": .25, "MaxSize": .5, "GrowthRate": 1.2}},
        "Describe Geometry": {
            "SetupType": "The geometry consists of both fluid and solid regions and/or voids",
            "CappingRequired": "No", "InvokeShareTopology": "No", "NonConformal": "No"},
        "Update Regions": dict.fromkeys(("OldRegionNameList", "RegionNameList", "RegionTypeList"), REGIONS),
        LAYER: {"AddChild": "yes", "BLControlName": LAYER, "NumberOfLayers": 3,
                "OffsetMethodType": "uniform", "FirstHeight": .1, "Rate": 1.2,
                "FaceScope": {"GrowOn": "only-walls", "RegionsType": "fluid-regions"}},
        GENERATE: {"VolumeFill": "hexcore", "MeshSolidRegions": True,
                   "VolumeFillControls": {"HexMinCellLength": .25, "HexMaxCellLength": .4}},
    }


def journal_commands(root):
    return (
        "/file/start-transcript " + quoted(root / "scaffold.trn"),
        py_exec(root / "prepare.py"),
        "/file/write-mesh " + quoted(root / SURFACE),
        py_exec(root / "volume.py"),
        "/file/write-mesh " + quoted(root / VOLUME),
        MESH_CHECK,
        py_exec(root / "seal.py"),
        "/exit yes",
    )


def verify_mesh_check(section):
    diagnostic = r"\b(?:invalid command|unknown command|command not found|mesh check failed)\b"
    require(not contains_fluent_error(section) and not re.search(diagnostic, section, re.I),
            "Native mesh check reported an error")
    lines = [line.strip() for line in section.splitlines() if line.strip()]
    markers = ("Domain extents.", "Volume statistics.", "Checking number of nodes per cell.", "Done.")
    require(all(lines.count(mark) == 1 for mark in markers) and lines[-1:] == ["Done."],
            "Native mesh check did not report completion")
    positions = [lines.index(mark) for mark in markers]
    require(positions == sorted(positions), "Native mesh-check output was out of order")


def verify_console(root, cfg, console):
    def marker(name):
        pattern = r"^" + re.escape(name) + r"[ \t\r]*$"
        return one([match.start() for match in re.finditer(pattern, console, re.M)], name)

    commands = journal_commands(root)
    offsets = [one(echo_positions(console, cmd), cmd) for cmd in commands[1:-1]]
    nonce = cfg["nonce"]
    ready, volume, seal = (marker(f"AM0402_NATIVE_{nonce}_{name}") for name in PHASES)
    import_start, import_end = map(marker, ("AUTO_NATIVE_IMPORT_BEGIN", "AUTO_NATIVE_IMPORT_END"))
    volume_start, volume_end = map(marker, ("AUTO_NATIVE_VOLUME_BEGIN", "AUTO_NATIVE_VOLUME_END"))
    prepare_cmd, surface_save, volume_cmd, mesh_save, mesh_check, seal_cmd = offsets
    require(prepare_cmd < import_start < import_end < ready < surface_save < volume_cmd
            < volume_start < volume_end < volume < mesh_save < mesh_check < seal_cmd < seal,
            "Unexpected native import, save or check order")
    imported = re.findall(r"^\s*importing meshing model from PartMgr from file '([^'\r\n]+)'",
                          console[import_start:import_end], re.M)
    require(len(imported) == 1 and same_path(imported[0], cfg["cad"]["path"]),
            "Native PartMgr CAD import was not confirmed")
    require(re.search(r"(?m)^\s*Generating Prisms\.\.\.[ \t\r]*$", console[volume_start:volume_end]),
            "Native volume task had no prism generation marker")
    for lo, hi in ((surface_save, volume_cmd), (mesh_save, mesh_check)):
        require(re.search(r"(?m)^\s*Done\.[ \t\r]*$", console[lo:hi]),
                "Native mesh save did not report completion")
    verify_mesh_check(console[mesh_check:seal_cmd])


def verify_native(root, cfg, console):
    def read(name):
        return frozen_json(source(root / (name + ".json")))

    verify_console(root, cfg, console)
    phases = {phase: read(phase + "-phase") for phase in PHASES}
    for phase, row in phases.items():
        require(row["phase"] == phase and row["nonce"] == cfg["nonce"], "Wrong native phase record")
    cad, seal = cfg["cad"], phases["seal"]
    require(read("cad-import") == {"before": cad, "after": cad}
            and phases["prepare"]["cad"] == seal["cad"] == cad, "Native CAD identity chain failed")
    for name in (*cfg["arguments"], "Update Boundaries", "Create Regions"):
        snapshot = read("describe-current") if name == "Describe Geometry" else read("step-" + name)["after"]
        row = snapshot["task"]
        require(task_completed(row), "Native task did not complete: " + name)
        if name == "Describe Geometry":
            require(describe_tree_matches(snapshot), "Saved Describe Geometry child tree does not agree")
        actual = row["Arguments"]
        if name == "Update Regions":
            require(region_mapping_matches(actual), "Wrong native Update Regions mapping")
        else:
            require(readback_matches(actual, cfg["arguments"].get(name, {})),
                    "Native task readback mismatch: " + name)
    scope = read("pre-volume-scope")
    verify_saved_scope(scope, cfg)
    surface, mesh = source(root / SURFACE), source(root / VOLUME)
    require(surface == seal["surface"] == phases["volume"]["surface"] == read("surface-save")
            and mesh == seal["mesh"] == read("volume-save") and surface["bytes"] > 0 and mesh["bytes"] > 0
            and surface["sha256"] != mesh["sha256"], "Native mesh save identity chain failed")
    return surface, mesh


def verify_saved_scope(scope, cfg):
    regions, layer, parent = (scope[key] for key in ("regions", "layer", "parent"))
    require(all(task_completed(row) for row in (regions, layer, parent)),
            "Incomplete saved pre-volume task readback")
    require(region_mapping_matches(regions["Arguments"]), "Wrong pre-volume region mapping")
    actual = layer["Arguments"]
    require(readback_matches(actual, cfg["arguments"][LAYER]),
            "Wrong pre-volume layer controls")
    mismatch = scope_mismatch(actual, cfg["zones"])
    require(mismatch is None, "Wrong saved pre-volume layer scope: " + str(mismatch))
    require(layer_child_matches(parent, scope["topology"], LAYER),
            "Could not verify the saved unique active boundary-layer child")



def check_saved_evidence(evidence, mesh):
    interface, checks = evidence["interfaces"], evidence["checks"]
    regions = [(row["name"], row["type"]) for row in evidence["cell_regions"]]
    require(same_source(evidence["source"], mesh)
            and sorted(regions) == [("fluid", "fluid"), ("solid", "solid")]
            and all(checks[key] is True for key in ("interface_two_distinct_cross_region_cells",
                                                   "no_other_cross_region_faces",
                                                   "interface_nodes_shared_by_both_regions"))
            and interface["zone"] == ZONES[-1] and interface["faces"] == interface["cross_region_faces"] > 0
            and interface["shared_node_count"] > 0, "Saved mesh lacks required CHT scaffold evidence")


def experiment(opts, root):
    cad = source(opts.cad)
    require(cad["bytes"] > 0 and local_path(cad["path"]).suffix.lower() == ".scdoc", "Expected native CAD")
    fluent = plain_local_file(opts.fluent)
    gate_refs = load_gate(cad, opts.cad_report)
    config = root / "config.json"
    scripts = [root / (p + ".py") for p in PHASES]
    for phase, script in zip(PHASES, scripts):
        with script.open("x", encoding="ascii") as stream:
            stream.write("CONFIG = " + ascii(config.as_posix()) + "\nSTAGE = " + repr(phase) + "\n" + NATIVE)
    journal = root / "scaffold.jou"
    with journal.open("x", encoding="ascii") as stream:
        stream.write("\n".join((*journal_commands(root), "")))
    modules = ("am0402_cad.py", "am04_geometry.py", "inspect_cht_mesh.py",
               "inspect_fluent_mesh.py", "run_v221_benchmark.py", "run_v221_native_layer_benchmark.py")
    runner_source = Path(__file__).resolve()
    host_refs = [source(path) for path in (runner_source, *(runner_source.with_name(m) for m in modules))]
    bindings = [cad, *gate_refs, *(source(p) for p in (*scripts, journal))]
    cfg = {"cad": cad, "bindings": bindings, "arguments": arguments(cad), "zones": ZONES,
           "nonce": uuid.uuid4().hex, "surface": SURFACE, "mesh": VOLUME}
    write_json(config, cfg)
    watched = [*bindings, *host_refs, source(config)]
    for ref in watched:
        unchanged(ref)
    try:
        console = run_fluent(fluent, root, journal.name, True, opts.timeout)
    finally:
        for ref in watched:
            unchanged(ref)
    surface, mesh = verify_native(root, cfg, console)
    try:
        import h5py

        with h5py.File(root / SURFACE, "r") as hdf:
            _, nodes, faces, cells, _ = hdf_header(hdf, None, surface_only=True)
        require(cells == 0, "Surface checkpoint contains volume cells")
        write_json(root / "surface-header.json", {"source": surface, "nodes": nodes, "faces": faces,
                                                "cells": cells})
        evidence = inspect_cht_mesh(root / VOLUME)
        write_json(root / "inspection.json", evidence)
    finally:
        for ref in (*watched, surface, mesh):
            unchanged(ref)
    check_saved_evidence(evidence, mesh)
    return {"status": "scaffold_generated_unqualified", "cad": cad,
            "surface": surface, "mesh": mesh, "inspection": source(root / "inspection.json"),
            "generated_recipe": watched}


def run_scaffold(opts):
    root = local_path(opts.run_dir)
    root.mkdir(parents=True, exist_ok=False)
    root = root.resolve(strict=True)
    try:
        require(type(opts.timeout) is int and opts.timeout > 0, "Timeout must be a positive integer")
        result = experiment(opts, root)
    except Exception as exc:
        result = {"status": "failed", "error": str(exc), "traceback": traceback.format_exc()}
        write_json(root / "failure.json", result)
    else:
        write_json(root / "result.json", result)
    return result


def main():
    parser = argparse.ArgumentParser()
    for option in ("cad", "cad-report", "fluent", "run-dir"):
        parser.add_argument("--" + option, required=True, type=local_path)
    parser.add_argument("--timeout", required=True, type=int)
    opts = parser.parse_args()
    try:
        result = run_scaffold(opts)
    except (OSError, ValueError) as exc:
        parser.exit(2, str(exc) + "\n")
    print(json.dumps(result, indent=2, allow_nan=False))
    return 1 if result["status"] == "failed" else 0


if __name__ == "__main__":
    raise SystemExit(main())
