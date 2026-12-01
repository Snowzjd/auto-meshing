#!/usr/bin/env python3
'''Prepare and qualify one measured AM04 duct per invocation.''' 
import sys
sys.dont_write_bytecode = True

import argparse
import inspect
import os
import re
import time
import traceback
from pathlib import Path

from am04_cad import generate, validate_reports
from am04_core import (assert_refs, finish, identity, require, run as fill_core, save,
                       snapshot, version_paths)
from am04_geometry import (LAYERS, WALL_NAMES, dimensions_supported, file_ref, geometry_sha256,
                           height_contract, number, provisional_controls, read_json_record,
                           validate_ref, vector)

SCRIPTS = Path(__file__).resolve().parent
PROJECT = SCRIPTS.parents[1]
CAD_FILES = dict(model='single_duct.scdoc', build_script='build.py', reopen_script='reopen.py',
                 build_report='build-report.json', reopen_report='reopen-report.json')


def bound_json(ref, label):
    validate_ref(ref, label)
    obj, actual = read_json_record(ref['path'])
    require(actual == ref, label + ' changed')
    return obj


def check_surface(argv):
    from am04_surface import inspect_shell
    import run_v221_native_layer_benchmark as n

    parser = argparse.ArgumentParser()
    parser.add_argument('--check-surface', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args(argv)
    surface, out = args.check_surface.resolve(), args.out.resolve()
    require(surface.name == n.SURFACE and out == surface.parent / n.INSPECTION,
            'Unexpected scaffold surface or inspection path')
    cfg, cfg_ref = read_json_record(surface.parent / 'config.json')
    ref = cfg['geometry']
    geometry = bound_json(ref, 'scaffold geometry')
    digest = geometry_sha256(geometry)
    require(digest == cfg['geometry_sha256'] and n.same_source(cfg['cad'], geometry['cad']),
            'Scaffold CAD/geometry binding mismatch')
    before = file_ref(surface)
    pins = [cfg_ref, ref, before, geometry['cad'], geometry['native_report']]
    assert_refs(pins)
    report = inspect_shell(surface, True, geometry)
    require(report['geometry_sha256'] == digest and n.same_source(report['source'], before),
            'Surface inspection did not bind the requested bytes')
    assert_refs(pins)
    save(out, dict(report, status='passed', geometry=ref))
    return 0


def launch_cad(exe, script, report, timeout):
    from run_v221_native_cad_benchmark import run_spaceclaim
    return run_spaceclaim(exe, script, report, timeout)


def timed(result, name, function, *args, **kwargs):
    start = time.monotonic()
    try:
        return function(*args, **kwargs)
    finally:
        result['durations_s'][name] = time.monotonic() - start


def prepare(args):
    import run_v221_native_layer_benchmark as n

    root, exe = args.cad_dir.resolve(), args.spaceclaim.resolve()
    requested = vector(args.dimensions_mm, 3, 'requested CAD dimensions', positive=True)
    paths = generate(root, requested)  # owns creation of the new directory
    start = time.monotonic()
    result = dict(status='unqualified', requested_dimensions_mm=requested, durations_s={})
    before = {}
    try:
        before = snapshot([*version_paths(exe), paths['build_script'], paths['reopen_script']])
        live = list(before.values())
        for phase in ('build', 'reopen'):
            assert_refs(live)
            timed(result, phase, launch_cad, exe, paths[phase + '_script'],
                  paths[phase + '_report'], args.timeout)
            assert_refs(live)
            if phase == 'build':
                live.extend(file_ref(paths[k]) for k in ('model', 'build_report'))
        files = {key: file_ref(path) for key, path in paths.items()}
        geometry = timed(result, 'validate_reports', validate_reports, paths, requested)
        assert_refs([*live, *files.values()])
        save(root / 'geometry.json', geometry)
        result.update(status='passed', files=files, cad=files['model'],
                      geometry=file_ref(root / 'geometry.json'), geometry_sha256=geometry_sha256(geometry))
    except BaseException:
        result.update(status='unqualified', error=traceback.format_exc())
    finish(root, result, before, start, 'cad-result.json')
    return int(result['status'] != 'passed')


def relative_under(root, value):
    rel = Path(value)
    require(not rel.anchor and '..' not in rel.parts and bool(rel.parts), 'Unsafe lock path: ' + value)
    path = (root / rel).resolve()
    require(root in path.parents, 'Lock path escaped its root: ' + value)
    return path


def baseline_lock(path):
    lock, ref = read_json_record(path)
    base = relative_under(PROJECT, lock['baseline'])
    locked = lock['original_files']
    require(type(locked) is list and bool(locked), 'Missing AM03 original file inventory')
    originals = {}
    for row in locked:
        p = relative_under(PROJECT, row['path'])
        require(str(p) not in originals and type(row['bytes']) is int, 'Invalid original inventory')
        actual = identity(p)
        require(actual['bytes'] == row['bytes'] and actual['sha256'] == row['sha256'],
                'AM03 original changed: ' + str(p))
        originals[str(p)] = actual
    require(any(Path(p).name == 'final.msh.h5' and r['sha256'] == lock['official_mesh_sha256']
                for p, r in originals.items()), 'Official AM03 mesh is not frozen')
    code = lock['execution_sources']
    require(type(code) is dict and code, 'Missing locked AM03 code inventory')
    for name, sha in code.items():
        require(Path(name).name == name and name.endswith('.py') and not name.startswith('am04_'),
                'Invalid locked legacy source name')
        actual = file_ref(SCRIPTS / name)
        require(actual['sha256'] == sha, 'Locked legacy source changed: ' + name)
        originals[actual['path']] = actual
    return base, dict(originals, **{ref['path']: ref})


def load_cad(folder, pins):
    issued, issued_ref = read_json_record(folder / 'cad-result.json')
    pins[issued_ref['path']] = issued_ref
    require(issued['status'] == 'passed', 'CAD preparation was not qualified')
    requested = vector(issued['requested_dimensions_mm'], 3, 'frozen requested dimensions', positive=True)
    require(dimensions_supported(requested), 'Requested CAD is not an AM04 matrix point')
    paths = {key: folder / name for key, name in CAD_FILES.items()}
    refs = {key: file_ref(path) for key, path in paths.items()}
    g, gref = read_json_record(folder / 'geometry.json')
    pins.update({r['path']: r for r in [gref, *refs.values()]})
    require(all(Path(r['path']).parent == folder for r in [gref, *refs.values()])
            and refs == issued['files'] and refs['model'] == issued['cad']
            and gref == issued['geometry'] and geometry_sha256(g) == issued['geometry_sha256'],
            'CAD checkpoint file binding mismatch')
    require(validate_reports(paths, requested) == g, 'Stored geometry differs from native CAD measurements')
    assert_refs(pins.values())
    return g, requested


def scaffold(root, exe, geometry, gref, controls, timeout, pins):
    import run_v221_native_layer_benchmark as n
    from am04_parameters import scaffold_recipe
    from am04_surface import inspect_shell
    from run_v221_benchmark import run_fluent

    root.mkdir()
    cad = n.source(Path(geometry['cad']['path']))
    cfg = scaffold_recipe(n, cad, controls)
    python_paths = [SCRIPTS, *(Path(p or '.').resolve() for p in sys.path)]
    if (PROJECT / 'runs/deps').is_dir():
        python_paths.append(PROJECT / 'runs/deps')
    cfg.update(host_python=Path(sys.executable).resolve().as_posix(),
               host_checker=Path(__file__).resolve().as_posix(),
               host_pythonpath=os.pathsep.join(map(str, dict.fromkeys(python_paths))),
               host_timeout=timeout, geometry=gref, geometry_sha256=controls['geometry_sha256'])
    task_contract = root.parent / 'task-contract.json'
    save(task_contract, dict(tasks=n.TASKS, arguments=cfg['arguments'],
                             requested_layers=LAYERS, height_contract=height_contract,
                             orthogonal_layers=LAYERS, geometry=gref))
    r = file_ref(task_contract)
    pins[r['path']] = r
    pins.update(snapshot(n.write_recipe(root, cfg, LAYERS)))
    assert_refs(pins.values())
    text = run_fluent(exe, root, 'generate.jou', True, timeout)
    surface, mesh, inspected = (root / name for name in (n.SURFACE, n.MESH, n.INSPECTION))
    sr, mr, ir = map(n.source, (surface, mesh, inspected))
    pins.update(snapshot([surface, mesh, inspected, *(root / name for name in (
        'tasks.json', 'surface-tasks.json', 'final-tasks.json', 'native-inputs.json',
        'native-seal.json', 'generation.trn'))]))
    require(n.validate_generation_evidence(text, root, cad, LAYERS) == [], 'Native generation evidence failed')
    for check in (n.validate_tasks(n.read_json(root / 'tasks.json'), cfg),
                  n.validate_surface_tasks(n.read_json(root / 'surface-tasks.json'), cfg),
                  n.validate_native_inputs(n.read_json(root / 'native-inputs.json'), cad, sr, ir)):
        require(check is not False, 'Native scaffold task or input evidence failed')
    seal = n.read_json(root / 'native-seal.json')
    for key, actual in (('cad', cad), ('surface', sr), ('mesh', mr)):
        require(n.same_source(seal[key], actual), 'Native scaffold seal mismatch: ' + key)
    checked = bound_json(file_ref(inspected), 'host surface inspection')
    require(checked['status'] == 'passed' and checked['geometry'] == gref
            and checked['geometry_sha256'] == cfg['geometry_sha256'] and n.same_source(checked['source'], sr),
            'Host surface inspection not bound to this scaffold')
    a, b = inspect_shell(surface, True, geometry), inspect_shell(mesh, False, geometry)
    require(a['wall_face_counts'] == b['wall_face_counts'] == checked['wall_face_counts'],
            'Active CAD surface and native scaffold wall counts disagree')
    assert_refs(pins.values())
    return surface, mesh, a['wall_face_counts']


def independent(root, child, source, construction, geometry, counts, pins, result):
    from am04_inspect import inspect_layers, inspect_solver_mesh
    from am04_lineage import verify

    final, manifest = (Path(child[k]['path']) for k in ('final_mesh', 'manifest'))
    for k in ('final_mesh', 'manifest'):
        r = child[k]
        pins[r['path']] = r
    assert_refs(pins.values())
    calls = {'structure': (inspect_solver_mesh, (final, manifest, geometry)),
             'layers': (inspect_layers, (final, LAYERS, height_contract, manifest, geometry)),
             'lineage': (verify, (source, construction, final, manifest, geometry))}
    reports, errors = {}, {}
    result.update(independent_evidence={}, independent_errors=errors)
    for name, (fn, args) in calls.items():
        path = root / ('independent-' + name + '.json')
        try:
            report = timed(result, name, fn, *args)
            save(path, report)
            r = file_ref(path)
            pins[r['path']] = r
            reports[name] = report
            result['independent_evidence'][name] = r
        except Exception:
            errors[name] = traceback.format_exc()
    assert_refs(pins.values())
    require(not errors, 'Independent inspection failed: ' + ', '.join(errors))
    s, layers, lineage = (reports[k] for k in ('structure', 'layers', 'lineage'))
    require(s['passed'] is True and int(s['counts']['encoded_cell_types'].get('4', 0)) > 0
            and s['counts']['cells'] == child['metrics']['cells'], 'Final structure, hex or cell census failed')
    require(layers['passed'] is True and layers['requested_layers'] == LAYERS and layers['height_contract'] == height_contract
            and set(layers['walls']) == set(counts) == set(WALL_NAMES), 'Fixed layer contract mismatch')
    statuses = {}
    for name, count in counts.items():
        wall = layers['walls'][name]
        hc = wall['height_contract']
        statuses[name] = hc['face_count_by_status']
        require(count > 0 and wall['wall_face_count'] == wall['identifiable_stack_face_count'] == count
                and wall['unresolved_face_count'] == 0 and hc['all_faces_satisfied'] is True
                and statuses[name] == dict(satisfied=count, violated=0, unknown=0),
                'Final layer census or height failed: ' + name)
    displacement = lineage['maximum_node_displacement_m']
    require(lineage['status'] == 'passed' and type(displacement) in (int, float) and displacement == 0.0,
            'Exact shell layer coordinates or native wedge incidence not established')
    result['strict_wall_statuses'] = statuses


def research_override(args):
    overrides = [(field, getattr(args, field, None)) for field in
                 ('scaffold_hex_max_mm', 'final_core_max_mm', 'surface_max_mm')]
    active = [(field, value) for field, value in overrides if value is not None]
    if not active:
        return None
    if len(active) > 1:
        raise ValueError('Scaffold, final-core and surface maximum overrides are mutually exclusive')
    hypothesis = getattr(args, 'trial_hypothesis', None)
    if type(hypothesis) is not str or not hypothesis.strip():
        raise ValueError('--trial-hypothesis must be nonblank for a research override')
    field, value = active[0]
    return field, number(value, field, positive=True), hypothesis


def parameter_contract_path(args):
    path = getattr(args, 'parameter_contract', None)
    if args.strategy == 'B2':
        if path is None:
            raise ValueError('B2 requires --parameter-contract')
        if any(getattr(args, field, None) is not None for field in
               ('scaffold_hex_max_mm', 'final_core_max_mm', 'surface_max_mm', 'trial_hypothesis')):
            raise ValueError('B2 does not support research overrides or --trial-hypothesis')
    elif path is not None:
        raise ValueError('--parameter-contract is only supported for B2')
    return path


def mesh_controls(geometry, args, *, folder=None, requested=None, pins=None):
    path = parameter_contract_path(args)
    if path is not None:
        from am04_parameters import validate_contract
        controls, ref = validate_contract(path, folder, geometry, requested, pins)
        return controls, {'parameter_contract': ref}

    request = research_override(args)
    controls = provisional_controls(geometry, args.strategy)
    if request is None:
        return controls, {}

    field, maximum, hypothesis = request
    if field == 'scaffold_hex_max_mm' and maximum < controls['scaffold_hex_min_mm']:
        raise ValueError('scaffold_hex_max_mm must be at least scaffold_hex_min_mm')
    if field == 'surface_max_mm' and maximum < controls['surface_min_mm']:
        raise ValueError('surface_max_mm must be at least surface_min_mm')
    if maximum == controls[field]:
        raise ValueError(field + ' override is a no-op')

    values = {field: maximum}
    if field == 'final_core_max_mm':
        si_maximum = number(maximum * 0.001, 'final_tui_core_max_m', positive=True)
        if si_maximum == controls['final_tui_core_max_m']:
            raise ValueError(field + ' override is a no-op after SI conversion')
        values['final_tui_core_max_m'] = si_maximum
    metadata = dict(engineering_trial_override=True,
                    research_variant_id=f'{args.strategy}:{field}:{maximum.hex()}',
                    trial_hypothesis=hypothesis,
                    parameter_changes={key: dict(old=controls[key], new=value)
                                       for key, value in values.items()})
    controls.update(values)
    controls.update(metadata)
    return controls, metadata


def mesh(args):
    from am04_shell import run as construct

    root, folder, exe = (p.resolve() for p in (args.run_dir, args.cad_dir, args.fluent))
    base, locked = baseline_lock(args.baseline_lock)
    require(all(root != p and p not in root.parents and root not in p.parents for p in (folder, base)),
            'Run directory must be separate from CAD inputs and the AM03 baseline')
    root.mkdir(parents=True, exist_ok=False)
    start = time.monotonic()
    result = dict(status='unqualified', strategy=args.strategy, durations_s={})
    pins = dict(locked)
    try:
        current = snapshot(version_paths(exe))
        require(all(current.get(p, r) == r for p, r in locked.items()), 'Locked code changed')
        pins.update(current)
        g, requested = timed(result, 'cad_revalidation', load_cad, folder, pins)
        controls, control_metadata = mesh_controls(g, args, folder=folder, requested=requested, pins=pins)
        result.update(control_metadata)
        save(root / 'geometry.json', g)
        save(root / 'controls.json', controls)
        gref, cref = (file_ref(root / name) for name in ('geometry.json', 'controls.json'))
        pins.update({r['path']: r for r in (gref, cref)})
        result.update(geometry=gref, geometry_sha256=controls['geometry_sha256'], controls=cref,
                      requested_dimensions_mm=requested, baseline_lock=file_ref(args.baseline_lock))
        surface, source, counts = timed(result, 'scaffold', scaffold, root / 'scaffold', exe,
                                        g, gref, controls, args.timeout, pins)
        sr, mr = file_ref(surface), file_ref(source)
        construction = root / 'construction'
        assert_refs(pins.values())
        timed(result, 'construction', construct, source, surface, mr['sha256'], sr['sha256'], construction, g)
        shell = construction / 'shell.msh'
        proof, lineage = (file_ref(construction / n) for n in ('construction.json', 'lineage.npz'))
        handoff = construction / 'core-inputs.json'
        save(handoff, dict(construction=proof, shell=file_ref(shell), lineage=lineage,
                           surface=sr, scaffold=mr, wall_face_counts=counts, geometry=gref, controls=cref))
        pins.update(snapshot([shell, handoff, proof['path'], lineage['path']]))
        assert_refs(pins.values())
        child = timed(result, 'core', fill_core, shell, construction, root / 'mesh', exe, gref,
                      controls, args.timeout)
        r = child['result_ref']
        pins[r['path']] = r
        result.update(native_result=r, metrics=child.get('metrics'),
                      raw_metrics=child.get('raw_metrics'), native_gates=child['gates'])
        if child.get('manifest') and child.get('final_mesh'):
            result.update(final=child['final_mesh'], manifest=child['manifest'])
            independent(root, child, source, construction, g, counts, pins, result)
        require(child['status'] == 'native_gates_pass_pending_inspection'
                and bool(result.get('strict_wall_statuses')), 'Native or independent gates did not pass')
        assert_refs(pins.values())
        result['status'] = 'passed'
    except BaseException:
        result.update(status='unqualified', error=traceback.format_exc())
    finish(root, result, pins, start)
    return int(result['status'] != 'passed')


def main(argv=None):
    require(__debug__, 'Optimized Python is unsupported')
    os.environ['PYTHONDONTWRITEBYTECODE'] = '1'
    argv = sys.argv[1:] if argv is None else argv
    if argv and argv[0] == '--check-surface':
        return check_surface(argv)
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest='mode', required=True)
    p, m = modes.add_parser('prepare-cad'), modes.add_parser('mesh')
    for sub in (p, m):
        sub.add_argument('--cad-dir', type=Path, required=True)
        sub.add_argument('--timeout', type=int, default=900)
    p.add_argument('--dimensions-mm', type=float, nargs=3, required=True, metavar=('L', 'W', 'H'))
    p.add_argument('--spaceclaim', type=Path, required=True)
    for flag in ('fluent', 'run-dir', 'baseline-lock'):
        m.add_argument('--' + flag, type=Path, required=True)
    m.add_argument('--strategy', choices=('A', 'B0', 'B2'), required=True)
    m.add_argument('--parameter-contract', type=Path, help='Required B2 parameter proposal')
    m.add_argument('--scaffold-hex-max-mm', type=float, help='Explicit scaffold maximum trial override')
    m.add_argument('--final-core-max-mm', type=float, help='Explicit engineering trial override')
    m.add_argument('--surface-max-mm', type=float, help='Explicit surface maximum trial override')
    m.add_argument('--trial-hypothesis', help='Required for any explicit research override')
    args = parser.parse_args(argv)
    if args.timeout <= 0:
        parser.error('--timeout must be positive')
    try:
        if args.mode == 'prepare-cad':
            return prepare(args)
        if parameter_contract_path(args) is None:
            research_override(args)  # Reject malformed trial requests before touching run inputs.
        return mesh(args)
    except Exception as exc:
        parser.exit(2, str(exc) + '\n')


if __name__ == '__main__':
    raise SystemExit(main())
