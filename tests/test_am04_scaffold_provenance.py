"""Synthetic mesh and report regressions, not evidence of a native pass.

The shell path reaches provenance verification via audited_inputs/inspect_shell.
The separately scoped am04_shell._geometry_files hook is not edited here.
"""
import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'auto-meshing/scripts'))

import am04_cad as cad
import am04_inspect as final
import am04_shell as shell
import am04_surface as surface
import inspect_fluent_mesh as fluent
import run_v221_native_layer_benchmark as native
from am04_geometry import (SIDES, file_ref, geometry_sha256, validate_geometry,
                           verify_geometry_provenance)
from am04_inspect import inspect_solver_mesh


def _snapshot(bounds):
    bounds = list(bounds)
    dims = [bounds[i + 3] - bounds[i] for i in range(3)]
    midpoint = [bounds[i] + d / 2 for i, d in enumerate(dims)]
    volume = float(np.prod(dims))
    groups = {}
    for name, (_, axis, end) in SIDES.items():
        face = bounds.copy()
        face[axis] = face[axis + 3] = bounds[axis + 3 * end]
        center = [(face[i] + face[i + 3]) / 2 for i in range(3)]
        tangents = [i for i in range(3) if i != axis]
        edges = []
        for tangent in tangents:
            for side in (0, 1):
                edge = face.copy()
                edge[tangent] = edge[tangent + 3] = face[tangent + 3 * side]
                edges.append(dict(curve_type='Line', bbox_mm=edge))
        groups[name] = dict(count=1, surface_type='Plane', bbox_mm=face,
                            normal=[int(i == axis) * (2 * end - 1) for i in range(3)],
                            plane_origin_mm=center, bbox_center_mm=center, edges=edges,
                            area_mm2=dims[tangents[0]] * dims[tangents[1]])
    return dict(groups=groups, bodies={'fluid': dict(
        bbox_mm=bounds, dimensions_mm=dims, face_count=6, volume_mm3=volume,
        mass_at_unit_density_mm3=volume, center_mm=midpoint, bbox_center_mm=midpoint)})


def _issue_fixture(directory, dims, *, build_bounds=None, reopen_bounds=None):
    paths = cad.generate(directory, dims)
    paths['model'].write_bytes(b'Unit-test placeholder, not a SpaceClaim document.')
    for stage, phase, bounds in [('build', 'build', build_bounds),
                                 ('reopen', 'independent_reopen', reopen_bounds)]:
        snapshot = _snapshot([0., 0., 0., *dims] if bounds is None else bounds)
        record = dict(schema=cad.REPORT_SCHEMA, status='passed', phase=phase, units=cad.API_UNITS,
                      model=str(paths['model']), cad=file_ref(paths['model']),
                      script=file_ref(paths[stage + '_script']), snapshot=snapshot)
        paths[stage + '_report'].write_text(json.dumps(record), encoding='utf-8')
    geometry = cad.validate_reports(paths, dims)
    stored = directory / 'geometry.json'
    stored.write_text(json.dumps(geometry), encoding='utf-8')
    files = {key: file_ref(path) for key, path in paths.items()}
    issued = dict(status='passed', requested_dimensions_mm=dims, files=files, cad=files['model'],
                  geometry=file_ref(stored), geometry_sha256=geometry_sha256(geometry))
    (directory / 'cad-result.json').write_text(json.dumps(issued), encoding='utf-8')
    return geometry


@pytest.fixture
def width_geometry(tmp_path):
    return _issue_fixture(tmp_path / 'w-plus', (40., 12.5, 10.))


@pytest.fixture
def scaffold_reader(monkeypatch):
    # Adapt only the legacy storage readers for this small HDF unit fixture.
    # AM04 zone selection, projected coverage, edge counts, bounds and provenance all run.
    def header(_native, hdf, surface_only):
        assert not surface_only
        mesh = hdf['mesh']
        return mesh, len(mesh['nodes/coords/1']), len(mesh['faces/nodes/nn']), 2, 0.001

    monkeypatch.setattr(surface, '_header', header)
    monkeypatch.setattr(native, 'check_raw_faces', lambda mesh, nnode, nface: None)
    monkeypatch.setattr(fluent, '_coords', lambda coords, count: coords['1'][:])
    monkeypatch.setattr(fluent, '_sections', lambda nodes, count, label: (nodes['nn'][:], nodes['ids'][:]))
    monkeypatch.setattr(fluent, '_zone_table', lambda table, count: json.loads(table.attrs['zones']))
    monkeypatch.setattr(native, 'hdf_header',
                        lambda hdf, layout, *, surface_only: header(native, hdf, surface_only))
    monkeypatch.setattr(native, 'raw_sections', lambda group, count, label:
                        [(group['nn'], group['ids'])] if label == 'nodes' else [group['1']])
    monkeypatch.setattr(shell, '_zones', lambda mesh, count: [
        (z['first'], z['last'], z['zone_type'], z['name'])
        for z in fluent._zone_table(mesh['faces/zoneTopology'], count)])


def _write_scaffold(path, dims, *, overlap=False, connected_x=None,
                    ring_name='inlet-quad:1', shift_y=0.):
    length, width, height = dims
    yz = [(0., 0.), (width, 0.), (width, height), (0., height)]
    xyz = [(x, y, z) for x in (0., length) for y, z in yz]
    xyz += [(0., width * y, height * z) for y, z in ((.2, .2), (.8, .2), (.8, .8), (.2, .8))]
    xyz += [(length / 2 if connected_x is None else connected_x, width / 2, height / 2),
            (-500., 0., 0.)]  # The last stored node has no face incidence.

    def tris(a, b, c, d):
        return [(a, b, c), (a, c, d)]

    ring = [(i + 1, j + 1, j + 9, i + 9) for i in range(4) for j in [(i + 1) % 4]]
    if overlap:
        # This quad adds no gap or within-ring overlap, but covers the separate patch.
        ring.append((9, 10, 11, 12))
    parts = [('interior', 2, 3, [(1, 6, 13)]), ('inlet', 10, 3, tris(9, 10, 11, 12)),
             (ring_name, 10, 4, ring), ('outlet', 5, 3, tris(5, 6, 7, 8)),
             ('wall_ymin', 3, 3, tris(4, 1, 5, 8)), ('wall_ymax', 3, 3, tris(2, 3, 7, 6)),
             ('wall_zmin', 3, 3, tris(1, 2, 6, 5)), ('wall_zmax', 3, 3, tris(3, 4, 8, 7))]
    faces, zones = [], []
    for name, kind, arity, rows in parts:
        first = len(faces) + 1
        # C0 boundary winding is inward. The inlet rows already wind inward.
        faces.extend(row[::-1] if name == 'outlet' or name in shell.WALLS else row for row in rows)
        zones.append(dict(name=name, zone_type=kind, face_type=arity, first=first, last=len(faces),
                          zone_id=len(zones) + 3))
    xyz = np.asarray(xyz)
    xyz[:-1, 1] += shift_y
    with h5py.File(path, 'w') as hdf:
        mesh = hdf.create_group('mesh')
        mesh['nodes/coords/1'] = xyz
        mesh['faces/nodes/nn'] = np.array([len(f) for f in faces])
        mesh['faces/nodes/ids'] = np.array([u for f in faces for u in f])
        mesh['faces/c0/1'] = np.ones(len(faces), dtype=int)
        mesh['faces/c1/1'] = np.r_[2, np.zeros(len(faces) - 1, dtype=int)]
        mesh.create_group('faces/zoneTopology').attrs['zones'] = json.dumps(zones)
        cells = mesh.create_group('cells/zoneTopology')
        cells.attrs['nZones'] = 1
        cells['minId'], cells['maxId'], cells['name'] = [1], [2], [b'fluid']
        mesh['cells/ctype/1'] = [4, 4]
    return path


@pytest.mark.parametrize('ring_name', ['inlet-quad:1', 'inlet-quad:2', 'end-partition'])
def test_scaffold_aggregates_split_end(width_geometry, scaffold_reader, tmp_path, ring_name):
    mesh = _write_scaffold(tmp_path / 'split.msh.h5', width_geometry['dimensions_mm'], ring_name=ring_name)
    report = surface.inspect_shell(mesh, False, width_geometry)
    boundary = shell.load_mesh(mesh, width_geometry)[6]
    assert list(boundary.values()).count(tuple(width_geometry['planes']['inlet'])) == 6
    assert set(report['boundaries']) == set(SIDES)
    assert report['boundaries']['inlet']['faces'] == 6
    assert report['boundaries']['inlet']['union_area_mm2'] == pytest.approx(125.)
    assert report['boundaries']['inlet']['overlap_mm2'] == pytest.approx(0.)
    assert report['total_wall_faces'] == 8


def test_scaffold_rejects_overlap_between_ring_and_patch(width_geometry, scaffold_reader, tmp_path):
    mesh = _write_scaffold(tmp_path / 'overlap.msh.h5', width_geometry['dimensions_mm'],
                           overlap=True, ring_name='inlet-quad:2')
    with pytest.raises(fluent.UnsupportedMesh, match='overlap failed: inlet'):
        surface.inspect_shell(mesh, False, width_geometry)


def test_scaffold_coverage_uses_connected_rectangle_after_cad_check(scaffold_reader, tmp_path):
    geometry = _issue_fixture(tmp_path / 'base', (40., 10., 10.))
    path = _write_scaffold(tmp_path / 'translated.msh.h5', (40., 10., 10.), shift_y=6e-6)
    before = file_ref(path)
    report = surface.inspect_shell(path, False, geometry)
    assert report['boundaries']['inlet']['union_area_mm2'] == pytest.approx(100.)
    assert report['boundaries']['inlet']['symmetric_difference_mm2'] == pytest.approx(0.)
    assert min(row[2] for row in report['wall_nodes_id_xyz_mm']['wall_ymin']) == 6e-6
    assert file_ref(path) == before


@pytest.mark.parametrize('width,shift_y,match', [
    (10., 6e-6, None),
    (10., 11e-6, 'HDF used-node geometry bounds mismatch'),
    (10. + 6e-6, 0., 'native area or overlap failed: wall_zmin'),
])
def test_final_coverage_keeps_cad_bounds_and_native_area_checks(tmp_path, monkeypatch, width, shift_y, match):
    geometry = _issue_fixture(tmp_path / 'base', (40., 10., 10.))
    path = _write_scaffold(tmp_path / 'solver-fixture.h5', (40., width, 10.), shift_y=shift_y)
    # Adapt the fixture to the normalized reader contract: one mixed inlet
    # zone, solver SI coordinates, and a two-cell interior adjacency.
    with h5py.File(path, 'r') as hdf:
        mesh = hdf['mesh']
        xyz = mesh['nodes/coords/1'][:] * .001
        nn, ids = (mesh['faces/nodes/' + k][:] for k in ('nn', 'ids'))
        c0, c1 = (mesh['faces/' + k + '/1'][:] for k in ('c0', 'c1'))
        zones = json.loads(mesh['faces/zoneTopology'].attrs['zones'])
    zones[1].update(last=zones[2]['last'], face_type=0)
    del zones[2]
    data = dict(xyz=xyz, nn=nn, ids=ids, c0=c0, c1=c1, ct=np.array([4, 4]), zones=zones,
                node_count=len(xyz), face_count=len(nn), cell_count=2,
                nnode=len(xyz), nface=len(nn), ncell=2,
                interior_last=1, boundaries=zones[1:], fluid_zone_id=1)
    native_zones = [dict(zone_id=1, name='fluid', type='fluid', kind='cell')]
    native_zones.extend(dict(zone_id=z['zone_id'], name=z['name'],
                             type=final.ZONE_TYPES[z['zone_type']], kind='face') for z in zones)
    evidence = dict(native_cell_count=2, native_zones=native_zones, mesh_sha256=file_ref(path)['sha256'])
    monkeypatch.setattr(final, 'read_solver_mesh', lambda _path: data)
    monkeypatch.setattr(final, '_evidence', lambda *_: evidence)
    manifest = tmp_path / 'unused-manifest.json'
    if match is not None:
        with pytest.raises(fluent.UnsupportedMesh, match=match):
            inspect_solver_mesh(path, manifest, geometry)
    else:
        original = xyz.copy()
        report = inspect_solver_mesh(path, manifest, geometry)
        assert report['boundaries']['inlet']['union_area_m2'] == pytest.approx(1e-4)
        assert report['boundaries']['inlet']['symmetric_difference_m2'] < 1e-14
        np.testing.assert_array_equal(xyz, original)


def test_scaffold_rejects_out_of_bounds_interior_only_node(width_geometry, scaffold_reader, tmp_path):
    mesh = _write_scaffold(tmp_path / 'outside.msh.h5', width_geometry['dimensions_mm'], connected_x=41.)
    with pytest.raises(fluent.UnsupportedMesh, match='Scaffold face-referenced bounds'):
        surface.inspect_shell(mesh, False, width_geometry)


def test_equal_volume_references_do_not_bind_width_fields(width_geometry, scaffold_reader, tmp_path):
    height_geometry = _issue_fixture(tmp_path / 'h-plus', (40., 10., 12.5))
    assert width_geometry['volume_mm3'] == height_geometry['volume_mm3']
    forged = dict(width_geometry, cad=height_geometry['cad'], native_report=height_geometry['native_report'])
    validate_geometry(forged)
    mesh = _write_scaffold(tmp_path / 'width.msh.h5', width_geometry['dimensions_mm'])
    assert surface.inspect_shell(mesh, False, width_geometry)['total_wall_faces'] == 8
    with pytest.raises(ValueError, match='geometry provenance'):
        surface.inspect_shell(mesh, False, forged)
    # Solver inspection must reject at the geometry boundary, before reading the SI manifest.
    with pytest.raises(ValueError, match='geometry provenance'):
        inspect_solver_mesh(mesh, tmp_path / 'unused-manifest.json', forged)


def test_provenance_compares_reissued_values_not_only_validation_tolerance(width_geometry):
    assert verify_geometry_provenance(width_geometry) == width_geometry
    altered = dict(width_geometry, planes=dict(width_geometry['planes'], outlet=[0, 40.000001]))
    validate_geometry(altered)
    with pytest.raises(ValueError, match='Geometry provenance mismatch'):
        verify_geometry_provenance(altered)


def test_provenance_uses_bound_request_at_native_tolerance_corner(tmp_path):
    directory = tmp_path / 'corner'
    geometry = _issue_fixture(directory, (40., 10., 10.),
                              build_bounds=(.000098, 0., 0., 40.000098, 10., 10.),
                              reopen_bounds=(.000098, 0., 0., 40.000093, 10., 10.))
    assert geometry['dimensions_mm'][0] == pytest.approx(39.999995, rel=0, abs=1e-12)
    assert verify_geometry_provenance(geometry) == geometry

    checkpoint = directory / 'cad-result.json'
    issued = json.loads(checkpoint.read_text(encoding='utf-8'))
    # Still inside the numeric tolerance, but not the request in the bound source.
    issued['requested_dimensions_mm'][0] = 40.000001
    checkpoint.write_text(json.dumps(issued), encoding='utf-8')
    with pytest.raises(ValueError, match='checkpoint request differs from bound build script'):
        verify_geometry_provenance(geometry)


def test_provenance_rejects_changed_checkpoint_evidence_bytes(width_geometry):
    build = Path(width_geometry['native_report']['path']).with_name('build-report.json')
    # The report still parses identically, but is no longer the issued evidence.
    build.write_bytes(build.read_bytes() + b'\n')
    with pytest.raises(ValueError, match='Geometry provenance mismatch with CAD preparation checkpoint'):
        verify_geometry_provenance(width_geometry)
