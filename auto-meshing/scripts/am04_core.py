#!/usr/bin/env python3
'''Execute the V221 shell-to-Hexcore stages; leave qualification to am04_run.''' 
import hashlib
import json
import math
import os
import re
import sys
import time
import traceback
from pathlib import Path

import h5py
import numpy as np

from am04_geometry import (CELL_LIMIT, LAYERS, WALL_NAMES, file_ref, geometry_sha256, number,
                           read_json_record, validate_ref)
from inspect_fluent_mesh import _scalar, _sections
from run_native_affine_hexcore import check_native, observed, retired_prism_cap_id, validate_zones
from run_v221_benchmark import parse_reopen
from run_v221_repaired_layer_benchmark import merge, quoted, stage, zone_names

RINGS = ('inlet-quad:1', 'outlet-quad:1')
PRISMS = 'prism-cells-1'
CHECK = '\n/mesh/check\n/mesh/quality\n/define/boundary-conditions/list-zones'


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def save(path, obj):
    payload = json.dumps(obj, indent=2, allow_nan=False) + '\n'
    with Path(path).open('x', encoding='utf-8') as stream:
        stream.write(payload)


def identity(path):
    path = Path(path).resolve(strict=True)
    if path.stat().st_size:
        return file_ref(path)
    require(path.is_file() and path.read_bytes() == b'', 'Invalid empty artifact: ' + str(path))
    return dict(path=str(path), bytes=0, sha256=hashlib.sha256(b'').hexdigest())


def snapshot(paths):
    refs = [identity(p) for p in sorted(map(Path, paths))]
    return {r['path']: r for r in refs}


def assert_refs(refs):
    for r in refs:
        require(identity(r['path']) == r, 'Identity changed: ' + r['path'])


def version_paths(exe):
    paths = [exe, Path(sys.executable), *Path(__file__).resolve().parent.glob('*.py')]
    configured = os.environ.get('AM04_PYTHON_BOOTSTRAP')
    if configured is None:
        return paths

    bootstrap = Path(configured)
    require(bootstrap.is_absolute(), 'AM04_PYTHON_BOOTSTRAP must be an absolute path')
    require(bootstrap.is_file(), 'AM04_PYTHON_BOOTSTRAP must point to a file')
    bootstrap = bootstrap.resolve(strict=True)
    loaded = sys.modules.get('sitecustomize')
    loaded_file = getattr(loaded, '__file__', None)
    require(isinstance(loaded_file, str) and Path(loaded_file).is_absolute()
            and Path(loaded_file).resolve() == bootstrap,
            'Loaded sitecustomize does not match AM04_PYTHON_BOOTSTRAP')
    require(os.environ.get('AM04_DISABLE_WMI') == '1'
            and getattr(loaded, 'AM04_WMI_DISABLED', False) is True
            and '_wmi' in sys.modules and sys.modules['_wmi'] is None,
            'AM04 WMI bootstrap is not enabled')
    return [*paths, bootstrap]


def finish(out, result, before, start, name='result.json'):
    def current(path):
        try:
            return identity(path)
        except (OSError, RuntimeError, ValueError):
            return None

    after = {p: current(p) for p in before}
    if after != before:
        result.update(status='unqualified', changed_inputs=[p for p in before if before[p] != after[p]])
    result.update(source_hashes_before={p: r['sha256'] for p, r in before.items()},
                  source_hashes_after={p: r['sha256'] if r else None for p, r in after.items()},
                  durations_s=dict(result['durations_s'], total=time.monotonic() - start))
    artifacts = {p.relative_to(out).as_posix(): current(p) for p in sorted(out.rglob('*')) if p.is_file()}
    if any(r is None for r in artifacts.values()):
        result['status'] = 'unqualified'
    result['artifacts'] = artifacts
    save(out / name, result)


def zone_ranges(mesh, kind):
    z = mesh[kind + '/zoneTopology']
    n = _scalar(mesh.attrs, 'faceCount' if kind == 'faces' else 'cellCount')
    names = [name for value in z['name'][:].reshape(-1)
             for name in value.decode('ascii').rstrip('\0;').split(';')]
    lo, hi = (z[k][:].reshape(-1) for k in ('minId', 'maxId'))
    require(len(names) == len(set(names)) == len(lo) == len(hi) and all(names), 'Invalid ' + kind + ' zones')
    ranges = {name: (int(a), int(b)) for name, a, b in zip(names, lo, hi)}
    start = 1
    for a, b in sorted(ranges.values()):
        require(a == start <= b <= n, 'Invalid or overlapping ' + kind + ' zone range')
        start = b + 1
    require(start == n + 1, 'Incomplete ' + kind + ' zone ranges')
    return ranges


def zone_sizes(path, kind):
    with h5py.File(path, 'r') as h:
        return {name: b - a + 1 for name, (a, b) in zone_ranges(h['meshes/1'], kind).items()}


def cap_linkage(path, core, expected, prism_count):
    with h5py.File(path, 'r') as h:
        m = h['meshes/1']
        faces, cells = zone_ranges(m, 'faces'), zone_ranges(m, 'cells')
        require(set(cells) == {PRISMS, core}, 'Raw HDF cell zones differ from solver zones')
        p0, p1 = cells[PRISMS]
        k0, k1 = cells[core]
        lo, hi = faces['prism-cap']
        nf = _scalar(m.attrs, 'faceCount')
        require(hi - lo + 1 == expected and p1 - p0 + 1 == prism_count, 'Raw cap or prism census mismatch')
        a, b = (_sections(m['faces/' + side], nf, 'array')[lo - 1:hi] for side in ('c0', 'c1'))
        pa, pb = (p0 <= a) & (a <= p1), (p0 <= b) & (b <= p1)
        ka, kb = (k0 <= a) & (a <= k1), (k0 <= b) & (b <= k1)
        require(a.shape == b.shape == (expected,) and np.all((pa & kb) | (pb & ka)),
                'Raw cap lacks a native prism owner and a distinct native core owner')
        require(np.unique(np.where(pa, a, b)).size == expected, 'Raw cap reuses a prism owner')
    return dict(shared_cap_faces=expected, prism_cells=prism_count,
                all_faces_have_distinct_prism_and_core_owners=True)


def solver_metrics(text, zones, result, key):
    metrics = parse_reopen(text, expected_cell_zones=zones)
    metrics = {k: (None if isinstance(v, float) and not math.isfinite(v) else v)
               for k, v in metrics.items()}
    result[key] = metrics
    totals = re.findall(r'(?im)^\s*total volume\s*\(m3\)\s*:\s*(\S+)[ \t]*$', text)
    if len(totals) == 1:
        volume = float(totals[0])
        metrics['total_volume_m3'] = volume if math.isfinite(volume) else None
    return metrics


def metric_gates(label, metrics, hdf_cells, zones, volume):
    def finite(x):
        return type(x) in (int, float) and math.isfinite(x)

    count, low, total, quality = (metrics.get(k) for k in (
        'cells', 'minimum_volume_m3', 'total_volume_m3', 'minimum_orthogonal_quality'))
    return {label + '_cell_count': finite(count) and 0 < count == hdf_cells < CELL_LIMIT
            and metrics.get('cell_zones') == zones,
            label + '_volume': finite(low) and low > 0 and finite(total) and total > 0
            and abs(total / volume - 1) <= 1e-6,
            label + '_quality': finite(quality) and quality >= .1}


def merged(text, target, donor):
    expected = ['/mesh/modify-zones/merge-zones', f'Zone(1) [()] {target}',
                f'Zone(2) [()] {donor}', 'Zone(3) [()]', f'merged zones into {target}.']
    return any([line.strip() for line in b.splitlines() if line.strip()][:len(expected)] == expected
               for b in re.split(r'(?m)^>[ \t]*', text)[1:])


def run(shell, construction, out_dir, fluent, geometry, controls, timeout=900):
    '''Read construction.json plus the parent's explicit core-inputs.json handoff.

    Geometry may be the measured object, its JSON path, or a strict file reference.
    The handoff binds the shell to the scaffold, surface, controls and lineage bytes.
    '''
    out, shell, folder, exe = (Path(p).resolve() for p in (out_dir, shell, construction, fluent))
    if folder.name == 'construction.json':
        folder = folder.parent
    out.mkdir(parents=True, exist_ok=False)
    start = time.monotonic()
    result = dict(status='unqualified', gates={}, durations_s={}, native_evidence={})
    sources, products = {}, {}
    evidence, gates = result['native_evidence'], result['gates']
    try:
        require(type(timeout) is int and timeout > 0, 'Invalid native timeout')
        gref = None
        if not isinstance(geometry, dict) or 'schema' not in geometry:
            given = validate_ref(geometry, 'geometry') if isinstance(geometry, dict) else file_ref(geometry)
            geometry, gref = read_json_record(given['path'])
            require(gref == given, 'Geometry bytes changed')
        digest = geometry_sha256(geometry)
        maximum = number(controls['final_tui_core_max_m'], 'maximum core length in m', positive=True)
        require(controls['geometry_sha256'] == digest, 'Controls belong to a different geometry')
        handoff, href = read_json_record(folder / 'core-inputs.json')
        proof, pref = read_json_record(folder / 'construction.json')
        sr = file_ref(shell)
        require(handoff['construction'] == pref and handoff['shell'] == sr
                and handoff['lineage'] == file_ref(folder / 'lineage.npz'), 'Construction handoff mismatch')
        for key, expected in (('geometry', geometry), ('controls', controls)):
            record = validate_ref(handoff[key], key)
            obj, ref = read_json_record(record['path'])
            require(ref == record and obj == expected, 'Unbound ' + key + ' handoff')
        require(gref is None or gref == handoff['geometry'], 'Geometry checkpoint mismatch')
        surface, scaffold = (validate_ref(handoff[k], k) for k in ('surface', 'scaffold'))
        known = [href, pref, sr, surface, scaffold, geometry['cad'], geometry['native_report'],
                 *(handoff[k] for k in ('controls', 'geometry', 'lineage'))]
        sources = snapshot(version_paths(exe))
        sources.update({r['path']: r for r in known})
        assert_refs(sources.values())
        expected = dict(schema='am04-shell-construction-v1', status='unqualified_candidate',
                        geometry_sha256=digest, candidate_sha256=sr['sha256'], retained_core_cells=0,
                        source_sha256=scaffold['sha256'], surface_sha256=surface['sha256'])
        require(all(proof[k] == v for k, v in expected.items()), 'Construction proof mismatch')
        surface_sizes = zone_sizes(surface['path'], 'faces')
        counts = {w: surface_sizes[w] for w in WALL_NAMES}
        cap_count, prism_count = sum(counts.values()), proof['prism_cells']
        require(counts == handoff['wall_face_counts'] and type(prism_count) is int
                and prism_count == LAYERS * cap_count > 0, 'Surface and construction census disagree')
        result.update(geometry_sha256=digest, wall_face_counts=counts)

        def native(name, commands, meshing, product=None, retired=(), metric_key=None, cell_zones=None):
            entry = evidence[name] = {}
            tick = time.monotonic()
            try:
                assert_refs([*sources.values(), *products.values()])
                require(product is None or not product.exists(), 'Refusing native overwrite')
                text = stage(exe, out, name, commands, meshing, timeout)
                console = out / (name + '-console.txt')
                ref = file_ref(console)
                entry['console'] = ref
                products[ref['path']] = ref
                if not meshing:
                    entry['zones'] = observed(text)
                if metric_key:
                    solver_metrics(text, cell_zones, result, metric_key)
                check_native(text, console.read_text(encoding='utf-8', errors='replace'),
                             '/mesh/check-mesh' if meshing else '/mesh/check', name == 'mesh-transfer', entry, retired)
                if product is not None:
                    entry['product'] = file_ref(product)
                    products[entry['product']['path']] = entry['product']
                return text
            finally:
                result['durations_s'][name] = time.monotonic() - tick
                assert_refs([*sources.values(), *products.values()])

        saved, raw, converted, case, transfer, final = (out / name for name in (
            'native-shell.msh.h5', 'raw.msh.h5', 'hanging-converted.cas.h5', 'normalized.cas.h5',
            'mesh-transfer.msh.h5', 'final.msh.h5'))

        def mesh_save(name, source, target, retired=()):
            native(name, '/file/read-mesh ' + quoted(source) + '\n/mesh/check-mesh\n/file/write-mesh '
                   + quoted(target), True, target, retired)

        mesh_save('shell-save', shell, saved)
        sizes = evidence['shell_face_zone_counts'] = zone_sizes(saved, 'faces')
        require(set((*WALL_NAMES, *RINGS, 'inlet', 'outlet', 'prism-cap')) <= sizes.keys()
                and {w: sizes[w] for w in WALL_NAMES} == counts and sizes['prism-cap'] == cap_count
                and zone_sizes(saved, 'cells') == {PRISMS: prism_count}, 'Saved native shell census mismatch')
        fill = native('core-fill', '/file/read-mesh ' + quoted(saved) +
                      '\n/mesh/hexcore/controls/octree-hexcore? no' +
                      f'\n/mesh/hexcore/controls/maximum-cell-length {maximum:.17g}' +
                      '\n/mesh/auto-mesh\n\npyramids\nhexcore\nyes\nyes\n/file/write-mesh ' + quoted(raw) +
                      '\n/mesh/check-mesh', True, raw)
        require(re.search(r'(?m)^>\s*/mesh/auto-mesh\s*$', fill) and 'Merging Domains...' in fill,
                'Native Hexcore execution not established')
        pre = native('raw-reopen', '/file/read-case ' + quoted(raw) + CHECK, False,
                     metric_key='raw_metrics', cell_zones=2)
        rows = evidence['raw-reopen']['zones']
        z = zone_names(pre)
        core = z['core']
        require((z['prisms'], z['inlet_extra'], z['outlet_extra']) == (PRISMS, *RINGS), 'Raw zone names mismatch')
        validate_zones(rows, (core, PRISMS), RINGS, cap_pair=True)
        evidence['cap_linkage_before_normalization'] = cap_linkage(raw, core, cap_count, prism_count)
        volume = geometry['volume_mm3'] * 1e-9
        gates.update(metric_gates('raw', result['raw_metrics'], sum(zone_sizes(raw, 'cells').values()), 2, volume))

        text = native('normalize', '/file/read-case ' + quoted(raw) +
                      '\n/define/boundary-conditions/zone-type\nprism-cap\ninterior\n' + merge(core, PRISMS) +
                      '/mesh/modify-zones/zone-name\n' + core + '\nfluid\n' +
                      merge('inlet', RINGS[0]) + merge('outlet', RINGS[1]) +
                      '/mesh/polyhedra/convert-hanging-nodes' + CHECK + '\n/file/write-case ' + quoted(converted),
                      False, converted)
        require('Converting cells with hanging nodes and edges to polyhedra' in text and
                all(merged(text, end, ring) for end, ring in zip(('inlet', 'outlet'), RINGS)),
                'Hanging-node conversion or native end-ring merges not established')
        cv = evidence['normalize']['zones']
        validate_zones(cv, ('fluid',))
        interiors = [(i, n) for i, n, t, k in cv if (t, k) == ('interior', 'face')]
        others = [(i, n) for i, n in interiors if n != 'prism-cap']
        require(others and any(n == 'prism-cap' for _, n in interiors), 'Missing converted interiors')
        target_id, target = max(others)
        require(target_id > max(i for i, _, t, k in cv if k == 'face' and t != 'interior'),
                'Interior target cannot be normalized to the leading range')
        text = native('interior-normalize', '/file/read-case ' + quoted(converted) + '\n' +
                      merge(target, 'prism-cap') + ''.join(merge(target, n) for _, n in others if n != target) +
                      CHECK + '\n/file/write-case ' + quoted(case), False, case)
        normalized = evidence['interior-normalize']['zones']
        validate_zones(normalized, ('fluid',))
        require([r for r in normalized if r[2:] == ('interior', 'face')]
                == [(target_id, target, 'interior', 'face')], 'Wrong normalized interior zone')
        retired = tuple(i for i, n, _, _ in rows if n in RINGS)
        require(len(retired) == 2 and not set(retired) & {i for i, *_ in cv + normalized},
                'Raw end-ring ID retirement not established')
        cap_id = retired_prism_cap_id(rows, cv, normalized, text, target)
        evidence['retired_transfer_ids'] = (*retired, cap_id)
        mesh_save('mesh-transfer', case, transfer, (*retired, cap_id))
        mesh_save('mesh-save', transfer, final)
        final_ref = evidence['mesh-save']['product']
        result['final_mesh'] = final_ref
        native('final-reopen', '/file/read-case ' + quoted(final) + CHECK, False,
               metric_key='metrics', cell_zones=1)
        final_rows = evidence['final-reopen']['zones']
        validate_zones(final_rows, ('fluid',))
        require(sum(r[2:] == ('interior', 'face') for r in final_rows) == 1, 'Final interior zone mismatch')
        require(not evidence['mesh-save']['notices'] and not evidence['final-reopen']['notices'],
                'Final save and independent reopen must be notice-free')
        gates.update(metric_gates('final', result['metrics'], zone_sizes(final, 'cells')['fluid'], 1, volume),
                     full_native_checks=True, native_zones=True, cap_linkage=True, clean_save_and_reopen=True)

        def transcript(name):
            return {k: evidence[name]['console'][k] for k in ('path', 'sha256')}

        manifest = out / 'solver-si-evidence.json'
        data = dict(schema='v221-solver-si-evidence-v1', mesh_path=str(final),
                    mesh_sha256_before_reopen=final_ref['sha256'], mesh_sha256_after_reopen=file_ref(final)['sha256'],
                    coordinate_unit='m', coordinate_scale=1, save_transcript=transcript('mesh-save'),
                    reopen_transcript=transcript('final-reopen'), save_notices=evidence['mesh-save']['notices'],
                    geometry_sha256=digest, source_hashes={p: r['sha256'] for p, r in sources.items()},
                    metrics=result['metrics'], raw_metrics=result['raw_metrics'])
        if gref is not None:
            data['geometry'] = gref
        save(manifest, data)
        result['manifest'] = file_ref(manifest)
        assert_refs([*sources.values(), *products.values(), result['manifest']])
        if all(gates.values()):
            result['status'] = 'native_gates_pass_pending_inspection'
    except BaseException:
        result.update(status='unqualified', error=traceback.format_exc())
    finish(out, result, sources, start)
    result['result_ref'] = file_ref(out / 'result.json')
    return result
