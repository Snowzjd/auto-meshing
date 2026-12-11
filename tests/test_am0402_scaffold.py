"""Offline scaffold controls and failure retention. Launchers are mocked."""
from argparse import Namespace
import json

import pytest

from test_am0402_cad import source_values, synthetic_observation

import am0402_cad as cad_gate
import am0402_scaffold as scaffold


@pytest.fixture
def inputs(tmp_path, monkeypatch):
    cad = tmp_path / 'fixture.scdoc'
    cad.write_bytes(b'Offline CAD identity only')
    executable = tmp_path / 'Fluent.exe'
    executable.write_bytes(b'Offline launcher identity only')

    def fake_cad_launch(_, script, raw, __):
        observation = synthetic_observation(source_values(script)['NONCE'], cad_gate.file_ref(cad),
                                            cad_gate.file_ref(script))
        raw.write_text(json.dumps(observation), encoding='utf-8')
        return observation

    monkeypatch.setattr(cad_gate, '_launch', fake_cad_launch)
    cad_dir = tmp_path / 'gate'
    assert cad_gate.run_gate(cad, executable, cad_dir, 30)['status'] == 'passed'
    return Namespace(cad=cad, cad_report=cad_dir / 'cad-gate.json', fluent=executable,
                     run_dir=tmp_path / 'scaffold', timeout=30)


def overwrite_report(path, **changes):
    report = json.loads(path.read_text(encoding='utf-8'))
    report.update(changes)
    path.write_text(json.dumps(report), encoding='utf-8')


@pytest.mark.parametrize('change', ['failed gate', 'different CAD', 'tampered CAD',
                                    'tampered observation', 'tampered reopen script'])
def test_gate_rejection_stops_before_fluent(inputs, monkeypatch, change):
    if change == 'failed gate':
        overwrite_report(inputs.cad_report, status='failed')
    elif change == 'different CAD':
        original = inputs.cad
        inputs.cad = original.with_name('same-bytes-different-cad.scdoc')
        inputs.cad.write_bytes(original.read_bytes())
    elif change == 'tampered CAD':
        inputs.cad.write_bytes(b'Edited after CAD validation')
    elif change == 'tampered observation':
        raw = inputs.cad_report.parent / 'native-observation.json'
        raw.write_bytes(raw.read_bytes() + b' ')
    elif change == 'tampered reopen script':
        script = inputs.cad_report.parent / 'native-reopen.py'
        script.write_bytes(script.read_bytes() + b' ')

    monkeypatch.setattr(scaffold, 'run_fluent', lambda *args: pytest.fail('Fluent launched'))
    assert scaffold.run_scaffold(inputs)['status'] == 'failed'
    assert not list(inputs.run_dir.glob('*.jou'))


def test_run_directory_is_exclusive(inputs, monkeypatch):
    inputs.run_dir.mkdir()
    existing = inputs.run_dir / 'do-not-overwrite.txt'
    existing.write_bytes(b'previous run')
    monkeypatch.setattr(scaffold, 'run_fluent', lambda *args: pytest.fail('Fluent launched'))
    with pytest.raises(FileExistsError):
        scaffold.run_scaffold(inputs)
    assert existing.read_bytes() == b'previous run'


def test_exact_cad_gate_reaches_native_launcher_and_retains_failure(inputs, monkeypatch):
    def interrupted(_, root, journal, meshing, timeout):
        assert root == inputs.run_dir
        assert journal == 'scaffold.jou' and meshing is True and timeout == 30
        (root / 'partial-probe.txt').write_bytes(b'retained')
        raise RuntimeError('Offline simulated process failure')

    monkeypatch.setattr(scaffold, 'run_fluent', interrupted)
    result = scaffold.run_scaffold(inputs)
    assert result['status'] == 'failed'
    assert result['error'] == 'Offline simulated process failure'
    assert (inputs.run_dir / 'partial-probe.txt').read_bytes() == b'retained'
    assert json.loads((inputs.run_dir / 'failure.json').read_text(encoding='utf-8')) == result
    assert not (inputs.run_dir / 'result.json').exists()


def test_input_tamper_detected_after_launcher_returns(inputs, monkeypatch):
    def tamper(*_):
        inputs.cad_report.write_bytes(b'CAD report changed during launch')
        return ''

    monkeypatch.setattr(scaffold, 'run_fluent', tamper)
    result = scaffold.run_scaffold(inputs)
    assert result['status'] == 'failed'
    assert 'Artifact changed' in result['error']


class Value:
    def __init__(self, value):
        self.value = value

    def getState(self):
        return self.value

    def setState(self, value):
        self.value = value


class ThrowingValue(Value):
    def getState(self):
        raise RuntimeError('Offline inactive list readback unavailable')


class Task:
    def __init__(self, arguments, **fields):
        self.State = Value('Up-to-date')
        self.Errors = Value(None)
        self.Arguments = Value(arguments)
        self.executed = False
        for key, value in fields.items():
            setattr(self, key, Value(value))

    def AddChildToTask(self):
        pass

    def InsertCompoundChildTask(self):
        pass

    def Execute(self):
        self.executed = True


class TaskCollection(dict):
    def getState(self):
        return {'TaskObject731': {'_name_': scaffold.LAYER}}


@pytest.mark.parametrize('fault', ['none', 'missing interface', 'solid wall', 'solid region',
                                  'duplicates', 'conflicting nested scope', 'region types swapped',
                                  'region rows permuted', 'inactive getter throws'])
def test_native_volume_requires_actual_scoped_layer_and_region_readback(tmp_path, fault):
    root = tmp_path
    arguments = scaffold.arguments({'path': 'mock.scdoc'})
    region = json.loads(json.dumps(arguments['Update Regions']))
    layer = json.loads(json.dumps(arguments[scaffold.LAYER]))
    layer.update(BLZoneList=scaffold.ZONES.copy(), BLRegionList=['fluid'])
    if fault == 'missing interface':
        layer['BLZoneList'].remove(scaffold.ZONES[-1])
    elif fault == 'solid wall':
        layer['BLZoneList'][0] = 'solid_ymin'
    elif fault == 'solid region':
        layer['BLRegionList'].append('solid')
    elif fault == 'duplicates':
        layer['BLZoneList'][0] = layer['BLZoneList'][1]
    elif fault == 'conflicting nested scope':
        layer['FaceScope']['BLRegionList'] = ['solid']
    elif fault == 'region types swapped':
        region['RegionTypeList'].reverse()
    elif fault == 'region rows permuted':
        for column in region.values():
            column.reverse()

    volume = Task({})
    parent = Task({}, TaskList=['TaskObject731'], InactiveTaskList=None)
    if fault == 'inactive getter throws':
        parent.InactiveTaskList = ThrowingValue(None)
    tasks = TaskCollection({'Update Regions': Task(region), scaffold.LAYER: Task(layer),
                            'Add Boundary Layers': parent, scaffold.GENERATE: volume})
    cfg = {'cad': {}, 'bindings': [], 'arguments': arguments, 'zones': scaffold.ZONES,
           'nonce': 'offline', 'surface': scaffold.SURFACE, 'mesh': scaffold.VOLUME}
    config = root / 'config.json'
    config.write_text(json.dumps(cfg), encoding='utf-8')
    (root / 'prepare-phase.json').write_text(
        json.dumps({'nonce': 'offline', 'phase': 'prepare', 'cad': {}}), encoding='utf-8')
    (root / scaffold.SURFACE).write_bytes(b'Offline surface artifact identity')
    namespace = {'CONFIG': config.as_posix(), 'STAGE': 'volume',
                 'workflow': Namespace(TaskObject=tasks)}

    if fault in ('none', 'region rows permuted'):
        exec(compile(scaffold.NATIVE, '<offline Fluent phase>', 'exec'), namespace)
        assert volume.executed
        assert 'PrismLayers' not in volume.Arguments.getState()
        assert (root / 'volume-phase.json').is_file()
        path = root / 'pre-volume-scope.json'
        saved = scaffold.frozen_json(scaffold.source(path))
        scaffold.verify_saved_scope(saved, cfg)
        for mutation, message in (
            (lambda state: state['layer']['Arguments']['BLZoneList'].remove(scaffold.ZONES[-1]),
             'saved pre-volume layer scope'),
            (lambda state: state['parent'].pop('InactiveTaskList'), 'unique active boundary-layer child'),
            (lambda state: state['parent']['TaskList'].__setitem__(0, 'TaskObject763'),
             'unique active boundary-layer child'),
            (lambda state: state['regions']['Arguments']['RegionTypeList'].reverse(), 'region mapping'),
        ):
            changed = json.loads(json.dumps(saved))
            mutation(changed)
            path.write_text(json.dumps(changed), encoding='utf-8')
            with pytest.raises(ValueError, match=message):
                scaffold.verify_saved_scope(scaffold.frozen_json(scaffold.source(path)), cfg)
    else:
        with pytest.raises(RuntimeError, match='scope|Update Regions|unique active boundary-layer child'):
            exec(compile(scaffold.NATIVE, '<offline Fluent phase>', 'exec'), namespace)
        assert not volume.executed
        saved = json.loads((root / 'pre-volume-scope.json').read_text(encoding='utf-8'))
        if fault == 'inactive getter throws':
            assert 'InactiveTaskList' not in saved['parent']
            assert 'InactiveTaskList_unavailable' in saved['parent']
        assert not (root / 'volume-phase.json').exists()


@pytest.mark.parametrize('fault', ['none', 'changed hash', 'same-region faces', 'nodes distinct'])
def test_saved_interface_requires_same_hash_and_real_cross_region_owners(tmp_path, fault):
    mesh = tmp_path / scaffold.VOLUME
    mesh.write_bytes(b'Offline mesh identity')
    ref = scaffold.source(mesh)
    evidence = {
        'source': ref.copy(),
        'cell_regions': [{'name': 'solid', 'type': 'solid', 'zone_id': 13},
                         {'name': 'fluid', 'type': 'fluid', 'zone_id': 77}],
        'interfaces': {'zone': scaffold.ZONES[-1], 'faces': 3, 'cross_region_faces': 3,
                       'shared_node_count': 5},
        'checks': dict(interface_two_distinct_cross_region_cells=True,
                       no_other_cross_region_faces=True, interface_nodes_shared_by_both_regions=True),
    }
    if fault == 'none':
        scaffold.check_saved_evidence(evidence, ref)
        return
    if fault == 'changed hash':
        evidence['source']['sha256'] = '0' * 64
    elif fault == 'same-region faces':
        evidence['checks']['interface_two_distinct_cross_region_cells'] = False
    elif fault == 'nodes distinct':
        evidence['checks']['interface_nodes_shared_by_both_regions'] = False
    with pytest.raises(ValueError, match='required CHT scaffold evidence'):
        scaffold.check_saved_evidence(evidence, ref)


@pytest.mark.parametrize('effect', ['current', 'stale', 'changed setup', 'missing child'])
def test_native_prepare_revalidates_describe_after_final_child_update(tmp_path, effect):
    trace = []

    class PrepareTasks(dict):
        def getState(self):
            return {
                f'TaskObject{slot + 10}': {
                    '_name_': name, 'State': task.State.getState(), 'Errors': task.Errors.getState(),
                    'Arguments': task.Arguments.getState(),
                }
                for slot, (name, task) in enumerate(self.items())
            }

    class Describe(Task):
        def UpdateChildTasks(self, SetupTypeChanged):
            trace.append(('update', SetupTypeChanged))
            if SetupTypeChanged:
                assert self.executed
                if effect == 'stale':
                    self.State.setState('Out-of-date')
                if effect == 'changed setup':
                    self.Arguments.setState({'SetupType': 'Unexpected setup'})
                for name in ('Update Boundaries', 'Create Regions', 'Update Regions'):
                    if effect != 'missing child' or name != 'Create Regions':
                        tasks[name] = Task({})

        def Execute(self):
            trace.append(('execute', self.State.getState()))
            self.State.setState('Up-to-date')
            super().Execute()

    cad_path = tmp_path / 'fixture.scdoc'
    cad_path.write_bytes(b'Offline CAD identity')
    cad = scaffold.source(cad_path)
    pending = Task({})
    pending.State.setState('Out-of-date')
    tasks = PrepareTasks({'Import Geometry': Task({}), 'Add Local Sizing': Task({}),
                          'Generate the Surface Mesh': Task({}), 'Describe Geometry': Describe({}),
                          scaffold.GENERATE: pending})
    cfg = {'cad': cad, 'bindings': [], 'arguments': scaffold.arguments(cad),
           'nonce': 'offline', 'surface': scaffold.SURFACE, 'mesh': scaffold.VOLUME}
    config = tmp_path / 'config.json'
    config.write_text(json.dumps(cfg), encoding='utf-8')
    namespace = {'CONFIG': config.as_posix(), 'STAGE': 'prepare',
                 'workflow': Namespace(TaskObject=tasks, InitializeWorkflow=lambda **kw: None)}
    compiled = compile(scaffold.NATIVE, '<offline Fluent prepare>', 'exec')

    if effect in ('changed setup', 'missing child'):
        with pytest.raises(RuntimeError, match='Describe Geometry'):
            exec(compiled, namespace)
        assert not tasks['Update Boundaries'].executed
        assert not (tmp_path / 'prepare-phase.json').exists()
        return

    exec(compiled, namespace)
    expected_order = [('update', False), ('execute', 'Up-to-date'), ('update', True)]
    if effect == 'stale':
        expected_order.append(('execute', 'Out-of-date'))
    assert trace == expected_order
    assert tasks['Update Regions'].executed
    saved = json.loads((tmp_path / 'describe-current.json').read_text(encoding='utf-8'))
    assert scaffold.describe_tree_matches(saved)
    assert saved['task']['State'] == 'Up-to-date'


@pytest.mark.parametrize('effect', ['complete', 'invalid command', 'bare_failure', 'without done', 'done only'])
def test_console_rejects_echo_without_actual_mesh_check(tmp_path, effect):
    cad = tmp_path / 'fixture.scdoc'
    cfg = {'nonce': 'offline', 'cad': {'path': cad.as_posix()}}
    start, prepare, surface, volume, final, check, seal, end = scaffold.journal_commands(tmp_path)
    check_lines = ['Domain extents.', 'Volume statistics.', 'Checking number of nodes per cell.',
                   'Done.']
    if effect == 'invalid command':
        check_lines.insert(-1, 'Error: invalid command [check-mesh]')
    elif effect == 'bare_failure':
        check_lines.insert(-1, 'mesh check failed')
    elif effect == 'without done':
        check_lines.pop()
    elif effect == 'done only':
        check_lines = ['Done.']
    console = '\n'.join((
        '> ' + start, '> ' + prepare, 'AUTO_NATIVE_IMPORT_BEGIN',
        f"    importing meshing model from PartMgr from file '{cad.as_posix()}' ...",
        'AUTO_NATIVE_IMPORT_END', 'AM0402_NATIVE_offline_prepare',
        '> ' + surface, 'Done.', '> ' + volume, 'AUTO_NATIVE_VOLUME_BEGIN',
        'Generating Prisms...', 'AUTO_NATIVE_VOLUME_END', 'AM0402_NATIVE_offline_volume',
        '> ' + final, 'Done.', '> ' + check, *check_lines,
        '> ' + seal, 'AM0402_NATIVE_offline_seal', '> ' + end,
    ))
    if effect == 'complete':
        scaffold.verify_console(tmp_path, cfg, console)
    else:
        with pytest.raises(ValueError, match='mesh check'):
            scaffold.verify_console(tmp_path, cfg, console)


def test_imported_write_json_creates_only_once(tmp_path):
    path = tmp_path / 'record.json'
    scaffold.write_json(path, {'first': True})
    previous = scaffold.source(path)
    with pytest.raises(FileExistsError):
        scaffold.write_json(path, {'next': True})
    scaffold.unchanged(previous)


def test_actual_imported_hdf_header_accepts_native_surface_metadata(tmp_path):
    import h5py

    path = tmp_path / 'header-only.msh.h5'
    with h5py.File(path, 'w') as hdf:
        mesh = hdf.create_group('meshes/1')
        mesh.attrs.update(dimension=3, version=2, nodeOffset=0, faceOffset=0, cellOffset=0,
                          units='mm', nodeCount=3, faceCount=1, cellCount=0)
        settings = hdf.create_group('settings')
        settings['Version'] = '22.1'
        settings['Solver'] = 'ANSYS_FLUENT_MESHING'
        settings['Cortex Variables'] = ''
    with h5py.File(path, 'r') as hdf:
        mesh, nodes, faces, cells, scale = scaffold.hdf_header(hdf, None, surface_only=True)
        assert mesh.name == '/meshes/1'
        assert (nodes, faces, cells, scale) == (3, 1, 0, None)
