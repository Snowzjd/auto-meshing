import hashlib
import json
from argparse import Namespace
from copy import deepcopy
from pathlib import Path

import pytest


@pytest.fixture
def runner(monkeypatch):
    root = Path(__file__).resolve().parents[1]
    script = next(root.glob('*/*/am04_run.py'), root / 'am04_run.py')
    monkeypatch.syspath_prepend(str(script.parent))
    import am04_run
    return am04_run


@pytest.fixture
def baseline(tmp_path, monkeypatch, runner):
    project = tmp_path.resolve() / 'project'
    base, scripts = project / 'runs/am03', project / 'runs/scripts'
    base.mkdir(parents=True)
    scripts.mkdir()
    monkeypatch.setattr(runner, 'PROJECT', project)
    monkeypatch.setattr(runner, 'SCRIPTS', scripts)
    mesh, notes, legacy = base / 'final.msh.h5', project / 'am03.txt', scripts / 'legacy.py'
    # Byte fixtures only; no native mesh is created or read.
    for path, data in ((mesh, b'fake mesh'), (notes, b'notes'), (legacy, b'# locked\n')):
        path.write_bytes(data)

    def digest(path):
        return hashlib.sha256(path.read_bytes()).hexdigest()

    originals = (mesh, notes)
    lock = dict(baseline=base.relative_to(project).as_posix(),
                original_files=[dict(path=p.relative_to(project).as_posix(),
                                     bytes=p.stat().st_size, sha256=digest(p)) for p in originals],
                official_mesh_sha256=digest(mesh),
                execution_sources={legacy.name: digest(legacy)})
    path = project / 'baseline-lock.json'
    path.write_text(json.dumps(lock), encoding='utf-8')
    return path, lock, originals, legacy


def test_baseline_lock_pins_inventory(runner, baseline):
    lock_path, _, originals, legacy = baseline
    base, pins = runner.baseline_lock(lock_path)
    assert base == originals[0].parent
    assert pins == {str(p): runner.file_ref(p) for p in (*originals, legacy, lock_path)}


@pytest.mark.parametrize(('change', 'message'), [
    ('legacy', 'Locked legacy source changed'),
    ('original', 'AM03 original changed'),
    ('official', 'Official AM03 mesh is not frozen'),
    ('baseline-escape', 'Unsafe lock path'),
    ('original-escape', 'Unsafe lock path'),
])
def test_baseline_lock_rejects_invalid_input(runner, baseline, change, message):
    lock_path, lock, originals, legacy = baseline
    if change == 'legacy':
        legacy.write_bytes(b'# tampered\n')
    elif change == 'original':
        originals[0].write_bytes(b'x' * originals[0].stat().st_size)
    elif change == 'official':
        lock['official_mesh_sha256'] = '0' * 64
    elif change == 'baseline-escape':
        lock['baseline'] = '../am03'
    else:
        lock['original_files'][0]['path'] = '../final.msh.h5'
    lock_path.write_text(json.dumps(lock), encoding='utf-8')
    with pytest.raises(RuntimeError, match=message):
        runner.baseline_lock(lock_path)


@pytest.mark.parametrize(('changes', 'hdf_cells', 'failed'), [
    pytest.param({}, 999_999, None, id='quality-floor-below-cell-cap'),
    pytest.param({'minimum_orthogonal_quality': .09}, 999_999, 'quality', id='low-quality'),
    pytest.param({'minimum_orthogonal_quality': float('nan')}, 999_999, 'quality', id='nan-quality'),
    pytest.param({'minimum_volume_m3': 0}, 999_999, 'volume', id='zero-minimum-volume'),
    pytest.param({'minimum_volume_m3': -1e-9}, 999_999, 'volume', id='negative-minimum-volume'),
    pytest.param({'total_volume_m3': .004}, 999_999, 'volume', id='wrong-total-volume'),
    pytest.param({'cell_zones': 2}, 999_999, 'cell_count', id='multiple-cell-regions'),
    pytest.param({'cells': 999_998}, 999_999, 'cell_count', id='count-disagrees-with-mesh'),
    pytest.param({'cells': 1_000_000}, 1_000_000, 'cell_count', id='at-cell-cap'),
])
def test_native_final_metric_gates(runner, changes, hdf_cells, failed):
    from am04_core import metric_gates

    metrics = dict(cells=999_999, cell_zones=1, minimum_volume_m3=1e-9,
                   total_volume_m3=.003, minimum_orthogonal_quality=.1)
    metrics.update(changes)
    expected = {f'final_{gate}': gate != failed for gate in ('cell_count', 'volume', 'quality')}
    assert metric_gates('final', metrics, hdf_cells, 1, .003) == expected


def test_cad_launch_passes_report_path(runner, monkeypatch, tmp_path):
    import run_v221_native_cad_benchmark as original

    exe, build, report = (tmp_path / name for name in ('SpaceClaim.exe', 'build.py', 'build-report.json'))
    token = object()

    def launch(executable, script, report_path, timeout):
        assert (executable, script, report_path, timeout) == (exe, build, report, 17)
        report_path.write_text('{}', encoding='utf-8')
        return token

    monkeypatch.setattr(original, 'run_spaceclaim', launch)
    assert runner.launch_cad(exe, build, report, 17) is token
    assert report.read_text(encoding='utf-8') == '{}'


@pytest.mark.parametrize('passed', [True, False])
def test_independent_requires_overall_layer_pass(runner, monkeypatch, tmp_path, passed):
    import am04_inspect
    import am04_lineage

    counts = dict.fromkeys(runner.WALL_NAMES, 1)
    contract = dict(all_faces_satisfied=True, face_count_by_status=dict(satisfied=1, violated=0, unknown=0))
    wall = dict(wall_face_count=1, identifiable_stack_face_count=1, unresolved_face_count=0, height_contract=contract)
    layers = dict(passed=passed, requested_layers=runner.LAYERS, height_contract=runner.height_contract,
                  walls=dict.fromkeys(counts, wall))
    structure = dict(passed=True, counts=dict(encoded_cell_types={'4': 1}, cells=1))
    monkeypatch.setattr(am04_inspect, 'inspect_solver_mesh', lambda *args: structure)
    monkeypatch.setattr(am04_inspect, 'inspect_layers', lambda *args: layers)
    monkeypatch.setattr(am04_lineage, 'verify',
                        lambda *args: dict(status='passed', maximum_node_displacement_m=0.0))
    child = dict(metrics=dict(cells=1))
    for key in ('final_mesh', 'manifest'):
        path = tmp_path / key
        path.write_bytes(b'fixture')
        child[key] = runner.file_ref(path)
    result = dict(durations_s={})
    args = (tmp_path, child, tmp_path / 'source', tmp_path / 'construction', {}, counts, {}, result)
    if passed:
        runner.independent(*args)
        assert set(result['strict_wall_statuses']) == set(counts)
    else:
        with pytest.raises(RuntimeError, match='Fixed layer contract mismatch'):
            runner.independent(*args)
        assert 'strict_wall_statuses' not in result


@pytest.fixture
def trial_defaults(runner, monkeypatch):
    b0 = dict(strategy='B0', geometry_sha256='0' * 64, production_verified=False,
              surface_min_mm=.2125, surface_max_mm=.425,
              scaffold_hex_min_mm=.25, scaffold_hex_max_mm=.34,
              final_core_max_mm=.425, final_tui_core_max_m=.000425,
              requested_layers=3, normal_layer_heights_mm=[.100, .120, .144],
              height_contract=deepcopy(runner.height_contract),
              preflight={'actual_cells_exclusive_limit': 1_000_000})
    defaults = {'B0': b0, 'A': dict(b0, strategy='A', surface_min_mm=.25, surface_max_mm=.5,
                                   scaffold_hex_max_mm=.40, final_core_max_mm=.5,
                                   final_tui_core_max_m=.0005)}
    monkeypatch.setattr(runner, 'provisional_controls', lambda geometry, strategy: deepcopy(defaults[strategy]))
    return defaults


@pytest.mark.parametrize('strategy', ['A', 'B0'])
def test_mesh_controls_without_override(runner, trial_defaults, strategy):
    controls, metadata = runner.mesh_controls({}, Namespace(strategy=strategy))
    assert controls == trial_defaults[strategy]
    assert metadata == {}


@pytest.mark.parametrize(('override', 'expected_changes'), [
    ({'scaffold_hex_max_mm': .40}, {'scaffold_hex_max_mm': {'old': .34, 'new': .40}}),
    ({'scaffold_hex_max_mm': .25}, {'scaffold_hex_max_mm': {'old': .34, 'new': .25}}),
    ({'final_core_max_mm': .50}, {'final_core_max_mm': {'old': .425, 'new': .50},
                                  'final_tui_core_max_m': {'old': .000425, 'new': .0005}}),
    pytest.param({'surface_max_mm': .500}, {'surface_max_mm': {'old': .425, 'new': .500}},
                 id='W01-T02-from-B0'),
    pytest.param({'surface_max_mm': .2125}, {'surface_max_mm': {'old': .425, 'new': .2125}},
                 id='surface-maximum-equals-minimum'),
])
def test_mesh_controls_changes_only_selected_maximum(runner, trial_defaults, override, expected_changes):
    hypothesis = 'Changing the selected maximum may reduce incomplete stacks.'
    controls, metadata = runner.mesh_controls({}, Namespace(strategy='B0', trial_hypothesis=hypothesis,
                                                            **override))
    assert set(metadata) == {'engineering_trial_override', 'research_variant_id',
                             'trial_hypothesis', 'parameter_changes'}
    assert metadata['engineering_trial_override'] is True
    field, maximum = next(iter(override.items()))
    assert metadata['research_variant_id'] == f'B0:{field}:{maximum.hex()}'
    assert metadata['trial_hypothesis'] == hypothesis
    assert metadata['parameter_changes'] == expected_changes
    assert {key: controls[key] for key in metadata} == metadata
    actual = {key: value for key, value in controls.items() if key not in metadata}
    expected = dict(trial_defaults['B0'], **{key: change['new'] for key, change in expected_changes.items()})
    assert actual == expected
    normal, _ = runner.mesh_controls({}, Namespace(strategy='B0'))
    assert normal == trial_defaults['B0']
    assert normal['scaffold_hex_max_mm'] == .34 and normal['final_core_max_mm'] == .425


def test_research_variant_id_distinguishes_strategy_field_and_exact_value(runner, trial_defaults):
    def variant(strategy='B0', field='scaffold_hex_max_mm', value=.41, hypothesis='First hypothesis'):
        _, metadata = runner.mesh_controls({}, Namespace(strategy=strategy, trial_hypothesis=hypothesis,
                                                        **{field: value}))
        return metadata['research_variant_id']

    base = variant()
    assert base and base == variant(hypothesis='Reworded hypothesis')
    assert len({base, variant(strategy='A'), variant(field='final_core_max_mm'),
                variant(value=.41000000000000003)}) == 4


@pytest.mark.parametrize(('overrides', 'message'), [
    ({'scaffold_hex_max_mm': .40, 'trial_hypothesis': None}, '--trial-hypothesis'),
    ({'final_core_max_mm': .50, 'trial_hypothesis': ' \t '}, '--trial-hypothesis'),
    ({'scaffold_hex_max_mm': True}, 'finite number'),
    ({'final_core_max_mm': True}, 'finite number'),
    ({'scaffold_hex_max_mm': float('nan')}, 'finite and positive'),
    ({'final_core_max_mm': float('inf')}, 'finite and positive'),
    ({'scaffold_hex_max_mm': 0}, 'finite and positive'),
    ({'scaffold_hex_max_mm': .24}, 'at least scaffold_hex_min_mm'),
    ({'scaffold_hex_max_mm': .34}, 'no-op'),
    ({'final_core_max_mm': .425}, 'no-op'),
    ({'surface_max_mm': .500, 'trial_hypothesis': None}, '--trial-hypothesis'),
    ({'surface_max_mm': .500, 'trial_hypothesis': ' \t '}, '--trial-hypothesis'),
    ({'surface_max_mm': .500, 'trial_hypothesis': 1}, '--trial-hypothesis'),
    ({'surface_max_mm': True}, 'finite number'),
    ({'surface_max_mm': '0.500'}, 'finite number'),
    ({'surface_max_mm': float('nan')}, 'finite and positive'),
    ({'surface_max_mm': float('inf')}, 'finite and positive'),
    ({'surface_max_mm': 0}, 'finite and positive'),
    ({'surface_max_mm': -.500}, 'finite and positive'),
    ({'surface_max_mm': .2124}, 'at least surface_min_mm'),
    ({'surface_max_mm': .425}, 'no-op'),
    ({'scaffold_hex_max_mm': .40, 'final_core_max_mm': .50}, 'mutually exclusive'),
])
def test_mesh_controls_rejects_invalid_trials(runner, trial_defaults, overrides, message):
    args = Namespace(**dict({'strategy': 'B0', 'trial_hypothesis': 'Test a single sizing control.'}, **overrides))
    with pytest.raises(ValueError, match=message):
        runner.mesh_controls({}, args)


@pytest.mark.parametrize(('flags', 'message'), [
    (['--scaffold-hex-max-mm', '0.40', '--final-core-max-mm', '0.50'], 'mutually exclusive'),
    (['--scaffold-hex-max-mm', '0.40', '--surface-max-mm', '0.500'], 'mutually exclusive'),
    (['--final-core-max-mm', '0.50', '--surface-max-mm', '0.500'], 'mutually exclusive'),
    (['--scaffold-hex-max-mm', '0.40', '--final-core-max-mm', '0.50',
      '--surface-max-mm', '0.500'], 'mutually exclusive'),
    (['--surface-max-mm', 'not-a-number'], 'invalid float value'),
    (['--surface-max-mm', 'nan'], 'finite and positive'),
])
def test_cli_rejects_malformed_or_conflicting_overrides(runner, monkeypatch, capsys, flags, message):
    monkeypatch.setattr(runner, 'mesh', lambda args: pytest.fail('Invalid trial reached mesh'))
    argv = ['mesh', '--strategy', 'B0', '--cad-dir', 'cad', '--fluent', 'Fluent.exe',
            '--run-dir', 'out', '--baseline-lock', 'baseline-lock.json',
            '--trial-hypothesis', 'Test a single sizing control.', *flags]
    with pytest.raises(SystemExit) as exc:
        runner.main(argv)
    assert exc.value.code == 2
    assert message in capsys.readouterr().err


@pytest.mark.parametrize(('flag', 'field', 'maximum', 'hypothesis'), [
    ('--scaffold-hex-max-mm', 'scaffold_hex_max_mm', '0.40',
     'A 0.40 mm scaffold maximum reduces depth-3 failures at fixed surface sizing.'),
    ('--surface-max-mm', 'surface_max_mm', '0.500',
     'A coarser wall triangulation may reduce the third-layer nonwedge fraction.'),
])
def test_cli_trial_records_variant_before_native_execution(runner, baseline, trial_defaults,
                                                           monkeypatch, tmp_path, capsys,
                                                           flag, field, maximum, hypothesis):
    lock_path, _, _, _ = baseline
    out, exe = tmp_path / 'research-run', tmp_path / 'Fluent.exe'
    exe.write_bytes(b'version fixture')
    monkeypatch.setattr(runner, 'version_paths', lambda executable: [executable])
    monkeypatch.setattr(runner, 'load_cad', lambda folder, pins: ({}, (40., 7.5, 10.)))
    finished, received, scaffold_pins = {}, {}, {}

    def stop_at_scaffold(root, executable, geometry, gref, controls, timeout, pins):
        received.update(controls)
        scaffold_pins.update(pins)
        raise RuntimeError('Stop before native execution')

    monkeypatch.setattr(runner, 'scaffold', stop_at_scaffold)
    monkeypatch.setattr(runner, 'finish', lambda root, result, pins, start: finished.update(result))
    argv = ['mesh', '--strategy', 'B0', '--cad-dir', str(tmp_path / 'cad'), '--fluent', str(exe),
            '--run-dir', str(out), '--baseline-lock', str(lock_path), flag, maximum]
    with pytest.raises(SystemExit) as exc:
        runner.main(argv)
    assert exc.value.code == 2
    assert '--trial-hypothesis' in capsys.readouterr().err
    assert not out.exists()

    assert runner.main([*argv, '--trial-hypothesis', hypothesis]) == 1
    path = out / 'controls.json'
    assert finished['status'] == 'unqualified' and finished['strategy'] == 'B0'
    assert finished['controls'] == scaffold_pins[str(path)] == runner.file_ref(path)
    assert json.loads(path.read_text(encoding='utf-8')) == received
    value = float(maximum)
    expected_metadata = dict(engineering_trial_override=True,
                             research_variant_id=f'B0:{field}:{value.hex()}',
                             trial_hypothesis=hypothesis,
                             parameter_changes={field: dict(old=trial_defaults['B0'][field], new=value)})
    expected_controls = dict(trial_defaults['B0'], **{field: value}, **expected_metadata)
    assert received == expected_controls
    assert {key: finished[key] for key in expected_metadata} == expected_metadata
