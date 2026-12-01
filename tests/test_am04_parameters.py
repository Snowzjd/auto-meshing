'''AM04 B2 unit fixtures with invented native evidence; not mesh acceptance tests.'''
import json
import math
from argparse import Namespace
from pathlib import Path

import pytest


POINTS = ((40., 10., 10.), (30., 10., 10.), (50., 10., 10.), (40., 7.5, 10.),
          (40., 12.5, 10.), (40., 10., 7.5), (40., 10., 12.5))


@pytest.fixture
def modules(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / 'auto-meshing/scripts'))
    import am04_parameters as p
    import am04_run as runner
    return p, runner


def write_json(path, obj):
    path.write_text(json.dumps(obj), encoding='utf-8')
    return path


@pytest.fixture
def invented_bundle(modules, tmp_path, monkeypatch):
    import am04_cad
    from am04_geometry import SIDES

    _, runner = modules
    reports = {}

    def report_fixture(paths, requested):
        # Stand in only for native report parsing; use both real provenance loaders.
        nominal, measurement = reports[paths['model'].parent]
        assert requested == nominal
        return measurement

    monkeypatch.setattr(runner, 'validate_reports', report_fixture)
    monkeypatch.setattr(am04_cad, 'validate_reports', report_fixture)

    def make(nominal=POINTS[0], *, measured=None, name='invented-cad'):
        folder = (tmp_path / name).resolve()
        folder.mkdir()
        paths = {key: folder / name for key, name in runner.CAD_FILES.items()}
        paths['build_script'].write_text('REQUEST_MM = ' + repr(nominal) + '\n', encoding='ascii')
        for key, path in paths.items():
            if key != 'build_script':
                path.write_bytes(('invented fixture: ' + key).encode('ascii'))
        refs = {key: runner.file_ref(path) for key, path in paths.items()}
        dims = measured if measured is not None else nominal
        geometry = dict(
            schema='am04-actual-duct-v1', coordinate_unit='mm', dimensions_mm=list(dims),
            bounds_mm=[0., 0., 0., *dims], volume_mm3=math.prod(dims),
            center_mm=[d / 2 for d in dims], cad=refs['model'], native_report=refs['reopen_report'],
            planes={side: [axis, dims[axis] if end else 0.] for side, (_, axis, end) in SIDES.items()},
            areas_mm2={side: math.prod(d for i, d in enumerate(dims) if i != axis)
                       for side, (_, axis, _) in SIDES.items()})
        reports[folder] = nominal, geometry
        gpath = write_json(folder / 'geometry.json', geometry)
        write_json(folder / 'cad-result.json', dict(
            status='passed', requested_dimensions_mm=nominal, files=refs, cad=refs['model'],
            geometry=runner.file_ref(gpath), geometry_sha256=runner.geometry_sha256(geometry)))
        return dict(schema='am04-parameter-request-v1', cad_file=str(paths['model']),
                    cad_bundle=str(folder), dimensions_mm=list(nominal), mesh_goal='hexcore-hybrid',
                    boundary_layers=dict(layers=3, first_height_mm=.1, growth_rate=1.2,
                                         total_height_mm=.364, relative_tolerance=.05),
                    quality=dict(minimum_orthogonal_quality=.1, max_cells_exclusive=1_000_000,
                                 positive_volume=True, violated_faces=0, unknown_faces=0))

    return make


@pytest.mark.parametrize('raw,expected', [(.8, 1.), (1., 1.), (1.1, 1.1), (1.2, 1.15)])
def test_scale_clip_including_cap_outside_the_admitted_points(modules, raw, expected):
    p, _ = modules
    assert p._clip_scale(raw) == expected


@pytest.mark.parametrize('dims', POINTS)
def test_seven_exact_points_have_consistent_controls_and_estimates(modules, invented_bundle, dims):
    p, runner = modules
    report = p.issue(invented_bundle(dims))
    length, width, height = dims
    a, b = width - .728, height - .728
    d = 2 * a * b / (a + b)
    s = min(1.15, max(1., d / 9.272))
    c = report['controls']
    assert c['net_cross_section_mm'] == pytest.approx([a, b])
    assert c['net_characteristic_length_mm'] == pytest.approx(d)
    assert c['unclipped_b2_scale'] == pytest.approx(d / 9.272)
    assert c['scale'] == c['clipped_b2_scale'] == pytest.approx(s)
    assert not any('b0' in key for key in c)
    assert c['normal_layer_heights_mm'] == [.100, .120, .144]
    assert c['requested_layers'] == 3 and c['height_contract'] == runner.height_contract
    assert c['surface_min_mm'] == pytest.approx(.25 * s)
    assert c['surface_max_mm'] == c['final_core_max_mm'] == pytest.approx(.5 * s)
    assert c['scaffold_hex_min_mm'] == .25
    assert c['scaffold_hex_max_mm'] == pytest.approx(.4 * s)
    assert report['final_core_control']['maximum_tui_m'] == pytest.approx(.0005 * s)
    args = report['native_workflow']['arguments']
    assert args['Import Geometry']['LengthUnit'] == 'mm'
    surface = args['Generate the Surface Mesh']['CFDSurfaceMeshControls']
    assert (surface['MinSize'], surface['MaxSize']) == (c['surface_min_mm'], c['surface_max_mm'])
    scaffold = args['Generate the Volume Mesh']['VolumeFillControls']
    assert (scaffold['HexMinCellLength'], scaffold['HexMaxCellLength']) == (.25, c['scaffold_hex_max_mm'])
    layers = args['duct_layers']
    assert (layers['NumberOfLayers'], layers['FirstHeight'], layers['Rate']) == (3, .1, 1.2)
    preflight = c['preflight']
    wall = math.ceil((2 * length * (width + height)) / (math.sqrt(3) * c['surface_min_mm'] ** 2 / 4))
    core = math.ceil((length * a * b) / c['final_core_max_mm'] ** 3)
    assert preflight['wall_triangle_proxy'] == wall
    assert preflight['core_cell_proxy'] == core
    assert preflight['minimum_net_span_mm'] == pytest.approx(min(a, b))
    assert preflight['clearance_passed'] is True
    assert preflight['estimated_final_cells'] == 3 * wall + core
    assert preflight['estimate_at_or_above_limit'] is (3 * wall + core >= 1_000_000)
    assert preflight['estimate_is_acceptance_evidence'] is False
    assert report['policy_version'] == 'B2-v1' and report['applicability'] == 'exact-point-only'
    assert report['runtime_acceptance'] == 'not_run' and c['production_verified'] is False
    assert c['execution_evidence'] is None


def test_sizing_uses_the_bound_measurement_not_the_nominal_point(modules, invented_bundle):
    p, _ = modules
    nominal = (40., 12.5, 10.)
    measured = (40., 12.500001, 10.)
    contract = p.issue(invented_bundle(nominal, measured=measured))
    assert contract['request']['dimensions_mm'] == list(nominal)
    assert contract['measured_geometry']['dimensions_mm'] == list(measured)
    a, b = measured[1] - .728, measured[2] - .728
    assert contract['controls']['scale'] == pytest.approx(2 * a * b / (a + b) / 9.272, rel=1e-12)


@pytest.mark.parametrize(('group', 'key', 'bad'), [
    (None, 'schema', 'other'), (None, 'mesh_goal', 'tet'), (None, 'coordinate_unit', 'm'),
    (None, 'cad_file', 'relative.scdoc'), (None, 'cad_bundle', 'relative'),
    (None, 'dimensions_mm', [40., 9., 10.]),
    (None, 'dimensions_mm', [40., 7.5, 12.5]),
    (None, 'dimensions_mm', [40., 10., 10.000001]),
    (None, 'dimensions_mm', [True, 10., 10.]),
    (None, 'dimensions_mm', [40., float('inf'), 10.]),
    ('boundary_layers', 'layers', 4), ('boundary_layers', 'first_height_mm', .09),
    ('boundary_layers', 'growth_rate', 1.1), ('boundary_layers', 'total_height_mm', .363),
    ('boundary_layers', 'relative_tolerance', .04), ('boundary_layers', 'extra', 0),
    ('boundary_layers', 'first_height_mm', True), ('boundary_layers', 'growth_rate', float('nan')),
    ('quality', 'minimum_orthogonal_quality', .2), ('quality', 'max_cells_exclusive', 999_999),
    ('quality', 'positive_volume', False), ('quality', 'positive_volume', 1),
    ('quality', 'violated_faces', 1), ('quality', 'unknown_faces', 1), ('quality', 'unknown_faces', False),
])
def test_reject_unsupported_request_values(modules, invented_bundle, group, key, bad):
    p, _ = modules
    request = invented_bundle()
    (request[group] if group else request)[key] = bad
    with pytest.raises(ValueError):
        p.issue(request)


@pytest.mark.parametrize('group', [None, 'boundary_layers', 'quality'])
def test_reject_missing_request_keys(modules, invented_bundle, group):
    p, _ = modules
    request = invented_bundle()
    obj = request[group] if group else request
    obj.pop(next(iter(obj)))
    with pytest.raises(ValueError, match='exactly the supported keys'):
        p.issue(request)


def test_same_volume_width_height_swap_is_a_different_request(modules, invented_bundle):
    p, _ = modules
    request = invented_bundle((40., 7.5, 10.))
    request['dimensions_mm'] = [40., 10., 7.5]
    with pytest.raises(ValueError, match='native bundle request'):
        p.issue(request)


@pytest.mark.parametrize('file', ['geometry.json', 'single_duct.scdoc', 'reopen-report.json'])
def test_real_cad_loader_rejects_changed_bound_files(modules, invented_bundle, file):
    p, _ = modules
    request = invented_bundle()
    path = Path(request['cad_bundle']) / file
    path.write_bytes(path.read_bytes() + b' ')
    with pytest.raises(RuntimeError, match='CAD checkpoint file binding mismatch'):
        p.issue(request)


def test_real_provenance_rejects_checkpoint_rebinding_the_build_request(modules, invented_bundle):
    p, runner = modules
    request = invented_bundle()
    folder = Path(request['cad_bundle'])
    checkpoint = folder / 'cad-result.json'
    changed = folder / 'build.py'
    changed.write_text('REQUEST_MM = (50.0, 10.0, 10.0)\n', encoding='ascii')
    obj = json.loads(checkpoint.read_text(encoding='utf-8'))
    obj['files']['build_script'] = runner.file_ref(changed)
    write_json(checkpoint, obj)
    with pytest.raises(ValueError, match='request differs from bound build script'):
        p.issue(request)


def test_missing_bundle_and_wrong_explicit_cad(modules, invented_bundle, tmp_path):
    p, _ = modules
    request = invented_bundle()
    with pytest.raises(FileNotFoundError):
        p.issue(dict(request, cad_bundle=str(tmp_path / 'missing')))
    copy = tmp_path / 'same-bytes-different-cad.scdoc'
    copy.write_bytes(Path(request['cad_file']).read_bytes())
    with pytest.raises(ValueError, match='CAD file identity'):
        p.issue(dict(request, cad_file=str(copy)))


@pytest.fixture
def issued(modules, invented_bundle, tmp_path):
    p, runner = modules
    request = invented_bundle((40., 10., 7.5))
    contract = p.issue(request)
    path = write_json(tmp_path / 'proposal.json', contract)
    folder = Path(request['cad_bundle'])
    pins = {}
    geometry, requested = runner.load_cad(folder, pins)
    return path, contract, folder, geometry, requested, pins


@pytest.mark.parametrize('change', ['control', 'native_argument', 'gate_type', 'extra_key', 'cad_file'])
def test_reissue_rejects_contract_tampering(modules, issued, tmp_path, change):
    _, runner = modules
    path, contract, folder, geometry, requested, pins = issued
    if change == 'control':
        contract['controls']['surface_min_mm'] = .24
    elif change == 'native_argument':
        contract['native_workflow']['arguments']['duct_layers']['NumberOfLayers'] = 4
    elif change == 'gate_type':
        contract['acceptance_requirements']['positive_volume'] = 1
    elif change == 'extra_key':
        contract['production_verified'] = True
    else:
        copy = tmp_path / 'wrong.scdoc'
        copy.write_bytes(Path(contract['request']['cad_file']).read_bytes())
        contract['request']['cad_file'] = str(copy)
    write_json(path, contract)
    with pytest.raises(ValueError, match='reissued content|CAD file identity'):
        runner.mesh_controls(geometry, Namespace(strategy='B2', parameter_contract=path),
                             folder=folder, requested=requested, pins=pins)
    assert str(path) not in pins


def test_valid_contract_cannot_bind_another_loaded_cad_or_geometry(modules, issued, invented_bundle):
    p, runner = modules
    path, _, folder, geometry, requested, pins = issued
    other = invented_bundle((40., 7.5, 10.), name='other-cad')
    other_folder = Path(other['cad_bundle'])
    other_pins = {}
    other_g, other_dims = runner.load_cad(other_folder, other_pins)
    assert other_g['volume_mm3'] == geometry['volume_mm3']
    for binding in [(other_folder, other_g, other_dims, other_pins),
                    (folder, other_g, requested, pins), (folder, geometry, other_dims, pins)]:
        with pytest.raises(ValueError, match='loaded CAD geometry and request'):
            p.validate_contract(path, *binding)
    with pytest.raises(ValueError, match='runner CAD pins'):
        p.validate_contract(path, folder, geometry, requested, {})


@pytest.mark.parametrize('field', ['surface_max_mm', 'scaffold_hex_max_mm', 'final_core_max_mm', 'trial_hypothesis'])
def test_b2_rejects_all_research_flags(modules, field):
    _, runner = modules
    args = Namespace(strategy='B2', parameter_contract=Path('not-opened.json'), **{field: 'set'})
    with pytest.raises(ValueError, match='research overrides'):
        runner.mesh_controls({}, args)


@pytest.mark.parametrize('strategy', ['A', 'B0'])
def test_legacy_controls_unchanged_and_reject_contract_flag(modules, issued, strategy):
    _, runner = modules
    path, _, _, geometry, _, _ = issued
    expected = runner.provisional_controls(geometry, strategy)
    assert runner.mesh_controls(geometry, Namespace(strategy=strategy)) == (expected, {})
    with pytest.raises(ValueError, match='only supported for B2'):
        runner.mesh_controls(geometry, Namespace(strategy=strategy, parameter_contract=path))


def test_b2_cli_requires_contract_before_touching_run_inputs(modules, monkeypatch, capsys):
    _, runner = modules
    monkeypatch.setattr(runner, 'mesh', lambda args: pytest.fail('Invalid request reached mesh'))
    with pytest.raises(SystemExit) as exc:
        runner.main(['mesh', '--strategy', 'B2', '--cad-dir', 'cad', '--fluent', 'fixture.exe',
                     '--run-dir', 'out', '--baseline-lock', 'lock.json'])
    assert exc.value.code == 2
    assert 'requires --parameter-contract' in capsys.readouterr().err


def test_runner_freezes_source_contract_and_rejects_byte_change(modules, issued, monkeypatch, tmp_path):
    _, runner = modules
    import am04_shell

    path, contract, folder, _, _, _ = issued
    ref = runner.file_ref(path)
    exe = tmp_path / 'fixture.exe'
    exe.write_bytes(b'invented executable bytes; never launched')
    lock = write_json(tmp_path / 'lock.json', {'unit_fixture': True})
    monkeypatch.setattr(runner, 'baseline_lock', lambda path: (tmp_path / 'baseline', {}))
    monkeypatch.setattr(runner, 'version_paths', lambda path: [path])
    finished, execution_pins = {}, {}
    reached = []
    constructed = []

    def scaffold_fixture(root, executable, geometry, gref, controls, timeout, pins):
        reached.append((controls, pins[str(path)]))
        root.mkdir()
        surface, scaffold = root / 'surface.msh', root / 'scaffold.msh'
        for artifact in (surface, scaffold):
            artifact.write_bytes(b'invented artifact')
        # Same resolved JSON, different source bytes after the native stage starts.
        path.write_bytes(path.read_bytes() + b'\n')
        return surface, scaffold, {}

    def finish_fixture(root, result, pins, start):
        finished.update(result)
        execution_pins.update(pins)

    def construct_fixture(*args):
        constructed.append(True)
        raise RuntimeError('Unit fixture must stop before construction')

    monkeypatch.setattr(runner, 'scaffold', scaffold_fixture)
    monkeypatch.setattr(runner, 'finish', finish_fixture)
    monkeypatch.setattr(am04_shell, 'run', construct_fixture)
    assert runner.main(['mesh', '--strategy', 'B2', '--parameter-contract', str(path),
                        '--cad-dir', str(folder), '--fluent', str(exe),
                        '--run-dir', str(tmp_path / 'run'), '--baseline-lock', str(lock)]) == 1
    assert reached == [(contract['controls'], ref)], finished.get('error')
    assert not constructed
    assert finished['status'] == 'unqualified' and finished['strategy'] == 'B2'
    assert finished['parameter_contract'] == execution_pins[str(path)] == ref
    assert runner.file_ref(path) != ref


@pytest.mark.parametrize('tamper', [None, 'mesh/result.json', 'independent-structure.json',
                                    'task-contract.json'],
                         ids=['unchanged', 'native-result', 'independent-report', 'task-contract'])
def test_runner_pins_acceptance_evidence_during_inspection(modules, issued, monkeypatch, tmp_path, tamper):
    import am04_inspect
    import am04_lineage
    import am04_shell
    import run_v221_benchmark
    import run_v221_native_layer_benchmark as native

    _, runner = modules
    proposal, _, folder, _, _, _ = issued
    out, exe = tmp_path / 'run', tmp_path / 'fixture.exe'
    exe.write_bytes(b'invented executable bytes; never launched')
    lock = write_json(tmp_path / 'lock.json', {'unit_fixture': True})
    monkeypatch.setattr(runner, 'baseline_lock', lambda path: (tmp_path / 'baseline', {}))
    monkeypatch.setattr(runner, 'version_paths', lambda path: [path])

    counts = dict.fromkeys(runner.WALL_NAMES, 1)
    wall = dict(wall_face_count=1, identifiable_stack_face_count=1, unresolved_face_count=0,
                height_contract=dict(all_faces_satisfied=True,
                                     face_count_by_status=dict(satisfied=1, violated=0, unknown=0)))
    layers = dict(passed=True, requested_layers=runner.LAYERS, height_contract=runner.height_contract,
                  walls=dict.fromkeys(counts, wall))
    structure = dict(passed=True, counts=dict(encoded_cell_types={'4': 1}, cells=1))
    finished, execution_pins, seen = {}, {}, {}
    real_scaffold = runner.scaffold

    class StopBeforeNative(Exception):
        pass

    def stop_at_recipe(*args):
        raise StopBeforeNative

    def scaffold_fixture(root, *args):
        # Exercise real task-contract emission, then stop before native generation.
        with pytest.raises(StopBeforeNative):
            real_scaffold(root, *args)
        seen['task_contract'] = runner.file_ref(root.parent / 'task-contract.json')
        surface, mesh = root / native.SURFACE, root / native.MESH
        for path in (surface, mesh):
            path.write_bytes(b'invented scaffold artifact')
        return surface, mesh, counts

    def construct_fixture(source, surface, source_sha, surface_sha, construction, geometry):
        construction.mkdir()
        for name in ('shell.msh', 'construction.json', 'lineage.npz'):
            (construction / name).write_bytes(b'invented construction artifact')

    def core_fixture(shell, construction, root, *args):
        root.mkdir()
        final = root / 'final.msh.h5'
        final.write_bytes(b'invented final mesh')
        manifest = write_json(root / 'manifest.json', {})
        child = dict(status='native_gates_pass_pending_inspection', metrics=dict(cells=1),
                     gates=dict(fixture=True), final_mesh=runner.file_ref(final),
                     manifest=runner.file_ref(manifest))
        child['result_ref'] = runner.file_ref(write_json(root / 'result.json', child))
        return child

    def verify_fixture(*args):
        # Both the structure and layer reports have been written by this point.
        seen['lineage'] = True
        if tamper is not None:
            path = out / tamper
            before = path.read_bytes()
            seen['original_ref'] = runner.file_ref(path)
            path.write_bytes(before + b'\n')
            assert json.loads(path.read_bytes()) == json.loads(before)
        return dict(status='passed', maximum_node_displacement_m=0.0)

    def finish_fixture(root, result, pins, start):
        finished.update(result)
        execution_pins.update(pins)

    monkeypatch.setattr(native, 'write_recipe', stop_at_recipe)
    monkeypatch.setattr(run_v221_benchmark, 'run_fluent', lambda *args: pytest.fail('Unexpected Fluent launch'))
    monkeypatch.setattr(runner, 'scaffold', scaffold_fixture)
    monkeypatch.setattr(am04_shell, 'run', construct_fixture)
    monkeypatch.setattr(runner, 'fill_core', core_fixture)
    monkeypatch.setattr(am04_inspect, 'inspect_solver_mesh', lambda *args: structure)
    monkeypatch.setattr(am04_inspect, 'inspect_layers', lambda *args: layers)
    monkeypatch.setattr(am04_lineage, 'verify', verify_fixture)
    monkeypatch.setattr(runner, 'finish', finish_fixture)

    rc = runner.mesh(Namespace(run_dir=out, cad_dir=folder, fluent=exe, baseline_lock=lock,
                               strategy='B2', parameter_contract=proposal, timeout=17))
    assert seen.get('lineage') is True, finished.get('error')
    assert finished['independent_errors'] == {}
    reports = finished['independent_evidence']
    assert set(reports) == {'structure', 'layers', 'lineage'}
    if tamper is None:
        assert rc == 0 and finished['status'] == 'passed', finished.get('error')
    else:
        assert rc == 1 and finished['status'] == 'unqualified'
        assert 'in assert_refs' in finished['error']
        ref = seen['original_ref']
        assert execution_pins[ref['path']] == ref != runner.file_ref(out / tamper)
    for ref in (seen['task_contract'], finished['native_result'], *reports.values()):
        assert execution_pins[ref['path']] == ref


def test_propose_exclusive_output(modules, invented_bundle, tmp_path):
    p, _ = modules
    request = write_json(tmp_path / 'request.json', invented_bundle())
    out = tmp_path / 'contract.json'
    argv = ['propose', '--request', str(request), '--out', str(out)]
    assert p.main(argv) == 0
    before = out.read_bytes()
    assert json.loads(before)['runtime_acceptance'] == 'not_run'
    with pytest.raises(SystemExit) as exc:
        p.main(argv)
    assert exc.value.code == 2
    assert out.read_bytes() == before

