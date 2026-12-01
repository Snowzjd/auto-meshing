#!/usr/bin/env python3
'''Issue and revalidate an exact-point AM04 B2 parameter proposal. No native launches.'''
import argparse
import json
import math
from pathlib import Path

from am04_core import assert_refs
from am04_geometry import (CELL_LIMIT, LAYERS, SIDES, WALL_NAMES, dimensions_supported,
                           file_ref, geometry_sha256, near, number, provisional_controls,
                           read_json_record, vector, verify_geometry_provenance)

REQUEST_SCHEMA = 'am04-parameter-request-v1'
CONTRACT_SCHEMA = 'am04-parameter-contract-v1'
_SCALE_LIMITS = (1.0, 1.15)
_LAYER_REQUEST = dict(layers=LAYERS, first_height_mm=.100, growth_rate=1.2,
                      total_height_mm=.364, relative_tolerance=.05)
_QUALITY_REQUEST = dict(minimum_orthogonal_quality=.1, max_cells_exclusive=CELL_LIMIT,
                        positive_volume=True, violated_faces=0, unknown_faces=0)
_REQUEST_KEYS = {'schema', 'cad_file', 'cad_bundle', 'dimensions_mm', 'mesh_goal',
                 'boundary_layers', 'quality'}


def _keys(obj, expected, label):
    if type(obj) is not dict or set(obj) != set(expected):
        raise ValueError(label + ' must have exactly the supported keys')


def _fixed(obj, expected, label):
    _keys(obj, expected, label)
    for key, value in expected.items():
        field = label + '.' + key
        actual = obj[key]
        if type(value) is float:
            actual = number(actual, field)
        if type(actual) is not type(value) or actual != value:
            raise ValueError('Unsupported ' + field)
    return dict(expected)


def _absolute(value, label):
    if type(value) is not str or '\x00' in value or not Path(value).is_absolute():
        raise ValueError(label + ' must be an explicit absolute path')
    return str(Path(value).resolve())


def normalize_request(request):
    _keys(request, _REQUEST_KEYS, 'request')
    if request['schema'] != REQUEST_SCHEMA:
        raise ValueError('Expected ' + REQUEST_SCHEMA)
    if request['mesh_goal'] != 'hexcore-hybrid':
        raise ValueError('Unsupported mesh_goal')
    if type(request['dimensions_mm']) is not list:
        raise ValueError('dimensions_mm must be a JSON array')
    dims = vector(request['dimensions_mm'], 3, 'dimensions_mm', positive=True)
    if not dimensions_supported(dims):
        raise ValueError('Requested dimensions are not an exact AM04 matrix point')
    layers = _fixed(request['boundary_layers'], _LAYER_REQUEST, 'boundary_layers')
    quality = _fixed(request['quality'], _QUALITY_REQUEST, 'quality')
    return dict(schema=REQUEST_SCHEMA, mesh_goal='hexcore-hybrid', dimensions_mm=list(dims),
                boundary_layers=layers, quality=quality,
                cad_file=_absolute(request['cad_file'], 'cad_file'),
                cad_bundle=_absolute(request['cad_bundle'], 'cad_bundle'))


def _clip_scale(raw):
    lo, hi = _SCALE_LIMITS
    return min(hi, max(lo, raw))


def _controls(geometry):
    # Reuse the duct/envelope validation, measured clearance and fixed layers.
    controls = provisional_controls(geometry, 'A')
    del controls['unclipped_b0_scale'], controls['clipped_b0_scale']
    raw = (controls['net_characteristic_length_mm'] /
           controls['reference_characteristic_length_mm'])
    s = _clip_scale(raw)
    surface_min, maximum = .25 * s, .50 * s
    controls.update(strategy='B2', unclipped_b2_scale=raw, clipped_b2_scale=s, scale=s,
                    surface_min_mm=surface_min, surface_max_mm=maximum,
                    scaffold_hex_max_mm=.40 * s, final_core_max_mm=maximum,
                    final_tui_core_max_m=maximum * .001)
    preflight = controls['preflight']
    wall = math.ceil(sum(geometry['areas_mm2'][name] for name in WALL_NAMES) /
                     (math.sqrt(3) * surface_min ** 2 / 4))
    core = math.ceil(preflight['net_core_volume_mm3'] / maximum ** 3)
    estimate = LAYERS * wall + core
    preflight.update(opposing_layer_thickness_mm=2 * _LAYER_REQUEST['total_height_mm'],
                     minimum_net_span_mm=min(controls['net_cross_section_mm']),
                     clearance_passed=True, wall_triangle_proxy=wall, core_cell_proxy=core,
                     estimated_final_cells=estimate, estimate_at_or_above_limit=estimate >= CELL_LIMIT)
    return controls


def scaffold_recipe(native, cad, controls):
    '''Build the same task arguments for a proposal and for native execution.'''
    cfg = native.recipe(cad)
    args = cfg['arguments']
    args['Generate the Surface Mesh']['CFDSurfaceMeshControls'].update(
        MinSize=controls['surface_min_mm'], MaxSize=controls['surface_max_mm'])
    args['Generate the Volume Mesh']['VolumeFillControls'].update(
        HexMinCellLength=controls['scaffold_hex_min_mm'],
        HexMaxCellLength=controls['scaffold_hex_max_mm'])
    return cfg


def issue(request):
    '''Resolve a request against frozen native CAD evidence, not a new measurement.'''
    from am04_run import CAD_FILES, load_cad
    import run_v221_native_layer_benchmark as native

    request = normalize_request(request)
    folder = Path(request['cad_bundle'])
    pins = {}
    stored, requested = load_cad(folder, pins)
    if list(requested) != request['dimensions_mm']:
        raise ValueError('Request dimensions differ from the native bundle request')
    if file_ref(request['cad_file']) != stored['cad']:
        raise ValueError('Explicit CAD file identity differs from the native bundle CAD')
    # Also check the nominal request against the bound build source. Use only
    # values reissued by the existing native-report validator for sizing.
    geometry = verify_geometry_provenance(stored)
    near(geometry['dimensions_mm'], requested, 'measured and requested dimensions')
    controls = _controls(geometry)
    names = dict(CAD_FILES, checkpoint='cad-result.json', geometry='geometry.json')
    refs = {key: pins[str((folder / name).resolve())] for key, name in names.items()}
    cfg = scaffold_recipe(native, native.source(Path(geometry['cad']['path'])), controls)
    assert_refs(pins.values())

    acceptance = dict(
        request['quality'], min_cells_exclusive=0, mesh_goal='hexcore-hybrid',
        positive_hex_cell_count=True, connected_fluid_regions=1, fluid_cell_zones=1,
        boundary_count=len(SIDES), boundary_names=list(SIDES),
        boundary_layers=request['boundary_layers'], layer_heights_mm=controls['normal_layer_heights_mm'],
        layer_scope=list(WALL_NAMES), unresolved_wall_faces=0,
        maximum_lineage_node_displacement_m=0.0,
        cad_total_volume_m3=geometry['volume_mm3'] * 1e-9,
        required_existing_gates=[
            'hash-bound CAD and unchanged execution inputs',
            'native scaffold generation, task arguments, input evidence and seals',
            'CAD boundary coverage and matching positive active wall face censuses',
            'shell construction and inlet/outlet cap checks',
            'native core fill, mesh checks and metric/census agreement',
            'final save and fresh solver reopen with mesh, quality and zone checks',
            'independent final structure, identifiable wall stacks and height checks',
            'exact shell coordinates and native wedge incidence lineage',
        ])
    return dict(
        schema=CONTRACT_SCHEMA, policy_version='B2-v1', applicability='exact-point-only',
        runtime_acceptance='not_run', request=request,
        native_bundle=dict(directory=str(folder), files=refs),
        measurement_basis='revalidated_bound_native_cad_reports', measured_geometry=geometry,
        formula=dict(a='W - 2*t', b='H - 2*t', t_mm=_LAYER_REQUEST['total_height_mm'],
                     D='2*a*b/(a+b)', s='clip(D / reference_characteristic_length_mm, lo, hi)',
                     scale_limits=list(_SCALE_LIMITS)),
        controls=controls,
        classifications=dict(
            physical=['measured_dimensions_mm_unscaled', 'normal_layer_heights_mm', 'height_contract'],
            adapted=['surface_min_mm', 'surface_max_mm', 'scaffold_hex_max_mm',
                     'final_core_max_mm', 'final_tui_core_max_m'],
            fixed_mesh_control=['scaffold_hex_min_mm'],
            parameter_computed=['net_cross_section_mm', 'net_characteristic_length_mm', 'scale', 'preflight'],
            generator_computed=['realized_surface_mesh', 'core_and_transition_connectivity', 'actual_cell_counts']),
        native_workflow=dict(tasks=list(native.TASKS), arguments=cfg['arguments'], orthogonal_layers=LAYERS),
        final_core_control=dict(maximum_mm=controls['final_core_max_mm'],
                                maximum_tui_m=controls['final_tui_core_max_m']),
        acceptance_requirements=acceptance)


def _json(obj):
    # Unlike Python container equality, this distinguishes bools from numbers
    # and checks every serialized member, including tags and native arguments.
    return json.dumps(obj, sort_keys=True, separators=(',', ':'), allow_nan=False)


def validate_contract(path, folder, geometry, requested, pins):
    '''Reissue the whole contract, bind it to the runner's CAD, then pin its bytes.'''
    if folder is None or requested is None or pins is None:
        raise ValueError('B2 validation requires the runner CAD binding and execution pins')
    record, ref = read_json_record(path)
    if type(record) is not dict or 'request' not in record:
        raise ValueError('Expected an AM04 parameter contract with an embedded request')
    resolved = issue(record['request'])
    if _json(record) != _json(resolved):
        raise ValueError('B2 parameter contract differs from its reissued content')
    request = resolved['request']
    if (Path(request['cad_bundle']) != folder or request['dimensions_mm'] != list(requested)
            or geometry_sha256(geometry) != resolved['controls']['geometry_sha256']):
        raise ValueError('B2 parameter contract does not bind the loaded CAD geometry and request')
    if any(pins.get(r['path']) != r for r in resolved['native_bundle']['files'].values()):
        raise ValueError('B2 native evidence differs from the runner CAD pins')
    if pins.get(ref['path'], ref) != ref:
        raise ValueError('B2 parameter contract conflicts with an execution pin')
    assert_refs([*pins.values(), ref])
    pins[ref['path']] = ref
    return resolved['controls'], ref


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest='mode', required=True)
    propose = modes.add_parser('propose')
    propose.add_argument('--request', type=Path, required=True)
    propose.add_argument('--out', type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        request, _ = read_json_record(args.request)
        content = _json(issue(request)) + '\n'
        with args.out.open('x', encoding='utf-8', newline='\n') as stream:
            stream.write(content)
    except Exception as exc:
        parser.exit(2, str(exc) + '\n')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
