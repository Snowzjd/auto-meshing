import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "auto-meshing/scripts"))
"""Unit regressions using invented contract records and mesh arrays, not native acceptance evidence."""

import numpy as np
import pytest

from am04_geometry import (fresh_height_contract, height_contract, provisional_controls,
                           read_json_record, specs, validate_geometry)
from am04_inspect import _check_si_bounds, _layer_parameters
from am04_surface import _planar_zone
from inspect_boundary_layers import _height_contract_result
from inspect_fluent_mesh import UnsupportedMesh


HEIGHT_CONTRACT = {
    'first_height_m': 0.000100,
    'growth_rate': 1.2,
    'total_height_m': 0.000364,
    'relative_tolerance': 0.05,
}
SIZE_FIELDS = (
    'surface_min_mm', 'surface_max_mm', 'scaffold_hex_min_mm',
    'scaffold_hex_max_mm', 'final_core_max_mm', 'final_tui_core_max_m',
)


@pytest.fixture
def invented_geometry(tmp_path):
    def make(length=40., width=10., height=10.):
        # Invented references for syntax checks only; no native files are opened.
        cad = dict(path=str(tmp_path / 'invented.scdoc'), bytes=1, sha256='a' * 64)
        report = dict(path=str(tmp_path / 'invented.json'), bytes=1, sha256='b' * 64)
        return dict(
            schema='am04-actual-duct-v1', coordinate_unit='mm', cad=cad, native_report=report,
            dimensions_mm=[length, width, height], bounds_mm=[0., 0., 0., length, width, height],
            volume_mm3=float(length * width * height), center_mm=[length / 2, width / 2, height / 2],
            planes=dict(inlet=[0, 0.], outlet=[0, length], wall_ymin=[1, 0.],
                        wall_ymax=[1, width], wall_zmin=[2, 0.], wall_zmax=[2, height]),
            areas_mm2=dict(inlet=width * height, outlet=width * height,
                           wall_ymin=length * height, wall_ymax=length * height,
                           wall_zmin=length * width, wall_zmax=length * width),
        )
    return make


@pytest.mark.parametrize('field,key,bad,match', [
    ('dimensions_mm', 1, True, 'dimensions_mm.*finite'),
    ('dimensions_mm', 1, '10', 'dimensions_mm.*finite'),
    ('dimensions_mm', 1, 8., 'dimension and bounds mismatch'),
    ('bounds_mm', 5, float('inf'), 'bounds_mm.*finite'),
    ('center_mm', 1, float('nan'), 'center_mm.*finite'),
    ('center_mm', 1, 6., 'mass-properties center mismatch'),
    ('volume_mm3', None, float('nan'), 'volume_mm3.*finite'),
    ('volume_mm3', None, 4000, 'native float'),
    ('volume_mm3', None, 4001., 'native volume mismatch'),
    ('coordinate_unit', None, 'm', 'mm geometry contract'),
    ('planes', 'wall_zmax', [2, 0.], 'Ambiguous min/max plane'),
    ('areas_mm2', 'inlet', 99., 'inlet native area mismatch'),
])
def test_geometry_rejects_invalid_record(invented_geometry, field, key, bad, match):
    geometry = invented_geometry()
    if key is None:
        geometry[field] = bad
    else:
        geometry[field][key] = bad
    with pytest.raises(ValueError, match=match):
        validate_geometry(geometry)


@pytest.mark.parametrize('field', ['planes', 'areas_mm2'])
def test_geometry_requires_exact_face_names(invented_geometry, field):
    geometry = invented_geometry()
    geometry[field]['Inlet'] = geometry[field].pop('inlet')
    with pytest.raises(ValueError, match='Incorrect named faces in ' + field):
        validate_geometry(geometry)


@pytest.mark.parametrize('literal', ['NaN', 'Infinity', '-Infinity'])
def test_json_rejects_nonfinite_literals(tmp_path, literal):
    path = tmp_path / 'invented-record.json'
    path.write_text('{"volume_mm3": ' + literal + '}', encoding='utf-8')
    with pytest.raises(ValueError, match='Non-finite JSON literal'):
        read_json_record(path)


@pytest.fixture
def swapped_width_height(invented_geometry):
    expected = invented_geometry(40., 7.5, 10.)
    swapped = invented_geometry(40., 10., 7.5)
    assert expected['volume_mm3'] == swapped['volume_mm3']
    assert expected['areas_mm2']['inlet'] == swapped['areas_mm2']['inlet']
    return expected, swapped


def test_si_bounds_reject_same_volume_width_height_swap(swapped_width_height):
    expected, swapped = swapped_width_height
    good = np.asarray(expected['bounds_mm']).reshape(2, 3) * 0.001
    bad = np.asarray(swapped['bounds_mm']).reshape(2, 3) * 0.001
    _check_si_bounds(good, expected, 'HDF used-node')
    for bounds in (bad, good * 1000):
        with pytest.raises(UnsupportedMesh, match='HDF used-node geometry bounds mismatch'):
            _check_si_bounds(bounds, expected, 'HDF used-node')


def _inlet_nodes(geometry):
    _, w, h = geometry['dimensions_mm']
    return np.array([(0., 0., 0.), (0., w, 0.), (0., w, h), (0., 0., h)])


def _inspect_inlet(geometry, xyz, faces=((1, 2, 3), (1, 3, 4)), *, native_area=None):
    area = geometry['areas_mm2']['inlet'] if native_area is None else native_area
    zone = dict(name='inlet', first=1, last=len(faces), face_type=3)
    return _planar_zone(xyz, np.asarray(faces).ravel(), np.arange(len(faces) + 1) * 3,
                        zone, specs(geometry)['inlet'], area, plane_tol=1e-5, area_tol=1e-4)


def test_surface_checks_footprint_even_when_inlet_area_matches(swapped_width_height):
    expected, swapped = swapped_width_height
    good = _inlet_nodes(expected)
    count, area, overlap, delta, _ = _inspect_inlet(expected, good)
    assert count == 2
    assert (area, overlap, delta) == pytest.approx((75., 0., 0.))
    for nodes in (_inlet_nodes(swapped), good * 0.001):
        with pytest.raises(UnsupportedMesh, match='Boundary coverage.*inlet'):
            _inspect_inlet(expected, nodes)
    with pytest.raises(UnsupportedMesh, match='native area.*inlet'):
        _inspect_inlet(expected, good, native_area=76.)


def test_surface_rejects_duplicate_triangle_with_different_node_ids(invented_geometry):
    geometry = invented_geometry()
    nodes = _inlet_nodes(geometry)
    xyz = np.vstack([nodes, nodes[[2, 1, 0]]])
    with pytest.raises(UnsupportedMesh, match='Duplicate projected triangle: inlet'):
        _inspect_inlet(geometry, xyz, ((1, 2, 3), (1, 3, 4), (5, 6, 7)))


def test_surface_rejects_overlap_even_with_complete_coverage(invented_geometry):
    geometry = invented_geometry()
    xyz = np.vstack([_inlet_nodes(geometry), (0., 2., 1.)])
    with pytest.raises(UnsupportedMesh, match='overlap failed: inlet'):
        _inspect_inlet(geometry, xyz, ((1, 2, 3), (1, 3, 4), (1, 2, 5)))


@pytest.mark.parametrize('strategy,scale', [('A', 1.), ('B0', 0.85)])
def test_narrow_trial_retains_layer_contract(invented_geometry, strategy, scale):
    controls = provisional_controls(invented_geometry(40., 7.5, 10.), strategy)
    assert controls['unclipped_b0_scale'] < 0.85
    assert controls['clipped_b0_scale'] == 0.85
    assert controls['scale'] == scale
    assert [controls[k] for k in SIZE_FIELDS] == pytest.approx([
        0.25 * scale, 0.50 * scale, 0.25, 0.40 * scale, 0.50 * scale, 0.00050 * scale,
    ])
    assert controls['normal_layer_heights_mm'] == [0.100, 0.120, 0.144]
    assert controls['requested_layers'] == 3
    assert controls['height_contract'] == HEIGHT_CONTRACT
    assert _layer_parameters(controls['requested_layers'], controls['height_contract']) == HEIGHT_CONTRACT
    assert controls['production_verified'] is False
    assert controls['execution_evidence'] is None


@pytest.mark.parametrize('strategy', ['A', 'B0'])
def test_length_only_changes_volume_not_size(invented_geometry, strategy):
    base = provisional_controls(invented_geometry(), strategy)
    assert base['scale'] == pytest.approx(1.)
    for length in (30., 50.):
        trial = provisional_controls(invented_geometry(length), strategy)
        assert [trial[k] for k in ('scale', *SIZE_FIELDS)] == [base[k] for k in ('scale', *SIZE_FIELDS)]
        assert trial['preflight']['net_core_volume_mm3'] == pytest.approx(
            base['preflight']['net_core_volume_mm3'] * length / 40.)


@pytest.mark.parametrize('strategy', ['A', 'B0'])
@pytest.mark.parametrize('dims,match', [
    ((50.01, 10., 10.), 'one-variable engineering envelope'),
    ((40., 9., 11.), 'one-variable engineering envelope'),
    ((40., 0.70, 10.), 'Layer clearance'),
    ((40., 10., 0.728), 'Layer clearance'),
])
def test_preflight_rejects_unsupported_or_thin_duct(invented_geometry, strategy, dims, match):
    geometry = validate_geometry(invented_geometry(*dims))
    with pytest.raises(ValueError, match=match):
        provisional_controls(geometry, strategy)


def test_exported_height_dictionary_cannot_weaken_acceptance(monkeypatch, invented_geometry):
    monkeypatch.setitem(height_contract, 'relative_tolerance', 0.50)
    with pytest.raises(ValueError, match='height contract was changed'):
        _layer_parameters(3, height_contract)
    controls = provisional_controls(invented_geometry(), 'A')
    checked = _layer_parameters(3, controls['height_contract'])
    assert checked == HEIGHT_CONTRACT
    controls['height_contract']['relative_tolerance'] = 0.90
    assert fresh_height_contract() == HEIGHT_CONTRACT
    status, _ = _height_contract_result({1: [0.0001051, 0.000120, 0.000144]}, 3, 3, checked)
    assert status == 'violated'


@pytest.mark.parametrize('factor,expected', [(1.049, 'satisfied'), (1.051, 'violated')])
def test_legacy_height_helper_checks_single_node_against_five_percent(factor, expected):
    nominal = [0.000100, 0.000120, 0.000144]
    paths = {1: nominal[:], 2: nominal[:], 3: [nominal[0] * factor, *nominal[1:]]}
    # Averaging the face would hide the violation at the third node.
    assert np.mean([path[0] for path in paths.values()]) < nominal[0] * 1.05
    status, violations = _height_contract_result(paths, 3, 3, HEIGHT_CONTRACT)
    assert status == expected
    assert bool(violations) == (expected == 'violated')
