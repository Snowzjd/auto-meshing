#!/usr/bin/env python3
'''Measured rectangular-duct contract and provisional AM04 trial policy.'''
import hashlib
import json
import math
import re
from pathlib import Path

SCHEMA = 'am04-actual-duct-v1'
CAD_LENGTH_TOL_MM = 1e-4
CAD_VOLUME_TOL_MM3 = 1e-3
CAD_AREA_TOL_MM2 = 1e-4
NORMAL_TOL = 1e-8
CELL_LIMIT = 1_000_000
LAYERS = 3
_HEIGHT_CONTRACT = (('first_height_m', 0.000100), ('growth_rate', 1.2),
                    ('total_height_m', 0.000364), ('relative_tolerance', 0.05))


def fresh_height_contract():
    '''Return a JSON-compatible copy of the authoritative layer values.'''
    return dict(_HEIGHT_CONTRACT)


height_contract = fresh_height_contract()

# name -> (Fluent zone type, normal axis, which end of the axis)
SIDES = {'inlet': (10, 0, 0), 'outlet': (5, 0, 1),
         'wall_ymin': (3, 1, 0), 'wall_ymax': (3, 1, 1),
         'wall_zmin': (3, 2, 0), 'wall_zmax': (3, 2, 1)}
WALL_NAMES = tuple(name for name, (kind, _, _) in SIDES.items() if kind == 3)
BASE = (40.0, 10.0, 10.0)
TRIAL_RANGES_MM = ((30.0, 50.0), (7.5, 12.5), (7.5, 12.5))
MATRIX = frozenset((BASE, (30., 10., 10.), (50., 10., 10.),
                    (40., 7.5, 10.), (40., 12.5, 10.),
                    (40., 10., 7.5), (40., 10., 12.5)))


def scaffold_boundary_side(name, kind):
    '''Return the physical scaffold side, or None for an interior zone.'''
    if name in SIDES:
        if kind != SIDES[name][0]:
            raise ValueError('Scaffold boundary name/type mismatch: ' + name)
        return name
    for end in ('inlet', 'outlet'):
        if kind == SIDES[end][0]:
            return end
    if kind == 2:
        return None
    raise ValueError('Unsupported scaffold zone: ' + name)


def number(value, label, *, positive=False):
    '''Accept only finite built-in JSON numbers, not bool, strings or coercions.'''
    if type(value) not in (int, float):
        raise ValueError(label + ' must be a finite number')
    try:
        result = float(value)
    except OverflowError as exc:
        raise ValueError(label + ' must be a finite number') from exc
    if not math.isfinite(result) or (positive and result <= 0):
        raise ValueError(label + (' must be finite and positive' if positive else ' must be finite'))
    return result


def vector(values, length, label, *, positive=False):
    if type(values) not in (list, tuple) or len(values) != length:
        raise ValueError(label + ' must have length ' + str(length))
    return tuple(number(v, label, positive=positive) for v in values)


def near(actual, expected, label, tol=CAD_LENGTH_TOL_MM):
    if len(actual) != len(expected) or any(not math.isclose(a, b, rel_tol=0, abs_tol=tol)
                                          for a, b in zip(actual, expected)):
        raise ValueError(label + ' mismatch')


def validate_ref(ref, label):
    if (type(ref) is not dict or set(ref) != {'path', 'bytes', 'sha256'}
            or type(ref['path']) is not str or '\x00' in ref['path']
            or not Path(ref['path']).is_absolute()
            or type(ref['bytes']) is not int or ref['bytes'] <= 0
            or type(ref['sha256']) is not str or not re.fullmatch('[0-9a-f]{64}', ref['sha256'])):
        raise ValueError('Invalid absolute file reference: ' + label)
    return ref


def file_ref(path):
    path = Path(path).resolve()
    digest = hashlib.sha256()
    size = 0
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            size += len(chunk)
            digest.update(chunk)
    return validate_ref({'path': str(path), 'bytes': size, 'sha256': digest.hexdigest()}, str(path))


def _json_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError('Duplicate JSON key: ' + key)
        result[key] = value
    return result


def _bad_constant(value):
    raise ValueError('Non-finite JSON literal: ' + value)


def read_json_record(path):
    path = Path(path).resolve()
    payload = path.read_bytes()
    ref = validate_ref({'path': str(path), 'bytes': len(payload),
                        'sha256': hashlib.sha256(payload).hexdigest()}, str(path))
    obj = json.loads(payload.decode('utf-8'), object_pairs_hook=_json_object,
                     parse_constant=_bad_constant)
    return obj, ref


def validate_geometry(g):
    '''Validate values and reference syntax; file identity is checked at issuance/use.''' 
    keys = {'schema', 'dimensions_mm', 'bounds_mm', 'volume_mm3', 'center_mm',
            'planes', 'areas_mm2', 'coordinate_unit', 'cad', 'native_report'}
    if type(g) is not dict or set(g) != keys or g['schema'] != SCHEMA or g['coordinate_unit'] != 'mm':
        raise ValueError('Expected the AM04 measured mm geometry contract')
    dims = vector(g['dimensions_mm'], 3, 'dimensions_mm', positive=True)
    b = vector(g['bounds_mm'], 6, 'bounds_mm')
    near(b[:3], (0., 0., 0.), 'duct origin')
    spans = tuple(b[i + 3] - b[i] for i in range(3))
    if any(not math.isfinite(v) or v <= 0 for v in spans):
        raise ValueError('Nonpositive or nonfinite CAD span')
    near(dims, spans, 'dimension and bounds')
    center = vector(g['center_mm'], 3, 'center_mm')
    if not all(b[i] < center[i] < b[i + 3] for i in range(3)):
        raise ValueError('Mass-properties center is outside the box interior')
    near(center, tuple(b[i] + spans[i] / 2 for i in range(3)), 'mass-properties center')
    if type(g['volume_mm3']) is not float:
        raise ValueError('volume_mm3 must be a native float')
    volume = number(g['volume_mm3'], 'volume_mm3', positive=True)
    # Check both representations, rather than letting the linear tolerance hide
    # a large inconsistency in volume or area at a different length scale.
    near((volume, volume), (math.prod(spans), math.prod(dims)), 'native volume', CAD_VOLUME_TOL_MM3)
    for field in ('planes', 'areas_mm2'):
        if type(g[field]) is not dict or set(g[field]) != set(SIDES):
            raise ValueError('Incorrect named faces in ' + field)
    for name, (_, axis, end) in SIDES.items():
        pair = g['planes'][name]
        _, plane = vector(pair, 2, name + ' plane')
        if type(pair[0]) is not int or pair[0] != axis:
            raise ValueError('Incorrect plane axis: ' + name)
        if abs(plane - b[axis + 3 * end]) >= spans[axis] / 2:
            raise ValueError('Ambiguous min/max plane: ' + name)
        near((plane,), (b[axis + 3 * end],), name + ' plane')
        axes = [i for i in range(3) if i != axis]
        area = number(g['areas_mm2'][name], name + ' area', positive=True)
        near((area, area), (math.prod(spans[i] for i in axes), math.prod(dims[i] for i in axes)),
             name + ' native area', CAD_AREA_TOL_MM2)
    validate_ref(g['cad'], 'cad')
    validate_ref(g['native_report'], 'native_report')
    return g


def geometry_sha256(g):
    '''Canonical object hash, distinct from the SHA-256 of a JSON file's bytes.''' 
    validate_geometry(g)
    payload = json.dumps(g, sort_keys=True, separators=(',', ':'), ensure_ascii=True, allow_nan=False)
    return hashlib.sha256(payload.encode('ascii')).hexdigest()


def verify_geometry_provenance(g):
    '''Reissue the contract from its bound native evidence and require an exact match.'''
    digest = geometry_sha256(g)
    # Import at use: the issuer calls validate_geometry, not this verifier.
    from am04_cad import validate_reports

    reopen = Path(g['native_report']['path'])
    # The native generator writes the two reports and their scripts together.
    paths = {'model': Path(g['cad']['path']), 'reopen_report': reopen,
             'build_report': reopen.with_name('build-report.json'),
             'build_script': reopen.with_name('build.py'),
             'reopen_script': reopen.with_name('reopen.py')}
    try:
        issued, issued_ref = read_json_record(reopen.with_name('cad-result.json'))
        recorded, recorded_ref = read_json_record(reopen.with_name('geometry.json'))
        refs = {key: file_ref(path) for key, path in paths.items()}
        if (issued['status'] != 'passed' or issued['geometry_sha256'] != digest
                or issued['geometry'] != recorded_ref or geometry_sha256(recorded) != digest
                or issued['files'] != refs or issued['cad'] != refs['model']
                or refs['model'] != g['cad'] or refs['reopen_report'] != g['native_report']):
            raise ValueError('Geometry provenance mismatch with CAD preparation checkpoint')
        requested = vector(issued['requested_dimensions_mm'], 3,
                           'checkpoint requested dimensions_mm', positive=True)
        # The generated build source also binds the nominal request, independently
        # of the measured spans and of the checkpoint's request field.
        with paths['build_script'].open(encoding='ascii') as stream:
            assignments = [line.rstrip('\n') for line in stream if line.startswith('REQUEST_MM = ')]
        if assignments != ['REQUEST_MM = ' + repr(requested)]:
            raise ValueError('CAD checkpoint request differs from bound build script')
        measured = validate_reports(paths, requested)
        if any(file_ref(ref['path']) != ref for ref in (issued_ref, recorded_ref, *refs.values())):
            raise ValueError('CAD checkpoint or evidence changed during revalidation')
    except (OSError, ValueError, KeyError, TypeError) as exc:
        raise ValueError('Invalid geometry provenance: ' + str(exc)) from exc
    if geometry_sha256(measured) != digest:
        raise ValueError('Geometry provenance mismatch with native reopen contract')
    return measured


def specs(g, scale=1):
    '''Return named zone, axis, plane and projected (lo0,lo1,hi0,hi1).'''
    validate_geometry(g)
    scale = number(scale, 'geometry unit conversion', positive=True)
    b = g['bounds_mm']
    result = {}
    for name, (kind, axis, _) in SIDES.items():
        axes = [i for i in range(3) if i != axis]
        rect = tuple(number(b[i + shift] * scale, name + ' projected bounds')
                     for shift in (0, 3) for i in axes)
        if rect[0] >= rect[2] or rect[1] >= rect[3]:
            raise ValueError('Collapsed projection after unit conversion: ' + name)
        plane = number(g['planes'][name][1] * scale, name + ' converted plane')
        result[name] = kind, axis, plane, rect
    return result


def dimensions_supported(dimensions_mm):
    '''Only exact requested matrix points; membership is NOT an empirical pass.'''
    try:
        return vector(dimensions_mm, 3, 'dimensions_mm', positive=True) in MATRIX
    except ValueError:
        return False


def in_engineering_envelope(dimensions_mm):
    '''Trial applicability, allowing native roundoff at nominal values and endpoints.'''
    try:
        dims = vector(dimensions_mm, 3, 'dimensions_mm', positive=True)
    except ValueError:
        return False
    eps = CAD_LENGTH_TOL_MM
    return (all(lo - eps <= d <= hi + eps for d, (lo, hi) in zip(dims, TRIAL_RANGES_MM))
            and sum(abs(d - base) > eps for d, base in zip(dims, BASE)) <= 1)


def provisional_controls(g, strategy):
    '''Freeze A/B0 control values, not a meshing recipe or production recommendation.''' 
    validate_geometry(g)
    if type(strategy) is not str or strategy not in ('A', 'B0'):
        raise ValueError('Expected strategy A or B0')
    length, width, height = g['dimensions_mm']
    contract = fresh_height_contract()
    t = contract['total_height_m'] * 1000
    a, b = width - 2 * t, height - 2 * t
    if a <= 0 or b <= 0:
        raise ValueError('Layer clearance requires W and H strictly greater than twice the total layer thickness')
    if not in_engineering_envelope(g['dimensions_mm']):
        raise ValueError('Outside the AM04 one-variable engineering envelope')
    d = 2 * a * b / (a + b)
    raw = d / 9.272
    b0 = min(1.15, max(0.85, raw))
    s = 1.0 if strategy == 'A' else b0
    surface_min, surface_max = 0.25 * s, 0.50 * s
    hex_min, hex_max = 0.25, 0.40 * s
    final_max = 0.50 * s
    if not (0 < surface_min <= surface_max and 0 < hex_min <= hex_max and final_max > 0):
        raise ValueError('Invalid stage sizing order')
    core_volume = length * a * b
    # Only a sizing proxy. Replace the wall term with active census when it
    # exists; neither estimate bounds actual Hexcore/transition cell counts.
    wall_proxy = math.ceil(sum(g['areas_mm2'][w] for w in WALL_NAMES) /
                           (math.sqrt(3) * surface_min ** 2 / 4))
    core_proxy = math.ceil(core_volume / final_max ** 3)
    estimate = LAYERS * wall_proxy + core_proxy
    return {'strategy': strategy, 'production_verified': False, 'execution_evidence': None,
            'dimensions_mm': list(g['dimensions_mm']), 'geometry_sha256': geometry_sha256(g),
            'net_cross_section_mm': [a, b], 'net_characteristic_length_mm': d,
            'reference_characteristic_length_mm': 9.272, 'unclipped_b0_scale': raw,
            'clipped_b0_scale': b0, 'scale': s,
            'surface_min_mm': surface_min, 'surface_max_mm': surface_max,
            'scaffold_hex_min_mm': hex_min, 'scaffold_hex_max_mm': hex_max,
            'final_core_max_mm': final_max, 'final_tui_core_max_m': final_max * 0.001,
            'requested_layers': LAYERS, 'normal_layer_heights_mm': [0.100, 0.120, 0.144],
            'height_contract': contract,
            'preflight': {'net_core_volume_mm3': core_volume, 'wall_triangle_proxy': wall_proxy,
                          'core_cell_proxy': core_proxy, 'estimated_final_cells': estimate,
                          'actual_cells_exclusive_limit': CELL_LIMIT,
                          'estimate_at_or_above_limit': estimate >= CELL_LIMIT,
                          'estimate_is_acceptance_evidence': False}}
