#!/usr/bin/env python3
'''Inspect raw V221 surface/scaffold boundary geometry against measured CAD.'''
import argparse
from collections import Counter
import inspect
import json
from pathlib import Path

import numpy as np
from shapely.geometry import Polygon, box
from shapely.ops import unary_union

from am04_geometry import (CAD_LENGTH_TOL_MM, CELL_LIMIT, WALL_NAMES, geometry_sha256,
                           number, read_json_record, scaffold_boundary_side, specs,
                           verify_geometry_provenance)
from inspect_fluent_mesh import UnsupportedMesh


def _planar_zone(xyz, ids, offsets, zone, spec, native_area, *, plane_tol, area_tol,
                 edges=None, connectivity=None, partitions=(), coverage_bounds=None):
    '''Check one physical boundary, including coverage across any scaffold partitions.'''
    name = zone['name']
    _, axis, plane, rect = spec
    axes = [i for i in range(3) if i != axis]
    if coverage_bounds is not None:
        # Only the coverage rectangle changes; plane and area checks stay CAD-bound.
        rect = tuple(coverage_bounds[:, axes].ravel())
    polygons, used, triangles = [], set(), set()
    rows = ((i, part) for part in (zone, *partitions)
            for i in range(part['first'] - 1, part['last']))
    for i, part in rows:
        local = ids[offsets[i]:offsets[i + 1]].tolist()
        if (len(local) < 3 or len(local) != len(set(local)) or
                (part['face_type'] in (3, 4) and len(local) != part['face_type'])):
            raise UnsupportedMesh('Invalid boundary face connectivity: ' + part['name'])
        points = xyz[np.asarray(local) - 1]
        if not np.allclose(points[:, axis], plane, rtol=0, atol=plane_tol):
            raise UnsupportedMesh('Boundary face off its named plane: ' + name)
        projected = points[:, axes]
        poly = Polygon(projected)
        if not poly.is_valid or not np.isfinite(poly.area) or poly.area <= 0:
            raise UnsupportedMesh('Invalid boundary polygon: ' + name)
        if len(local) == 3:
            key = tuple(sorted(map(tuple, projected)))
            if key in triangles:
                raise UnsupportedMesh('Duplicate projected triangle: ' + name)
            triangles.add(key)
        polygons.append(poly)
        used.update(local)
        if connectivity is not None:
            connectivity.append([i + 1, *local])
        if edges is not None:
            edges.update(tuple(sorted((a, b))) for a, b in zip(local, local[1:] + local[:1]))
    if not polygons:
        raise UnsupportedMesh('Empty boundary: ' + name)
    union = unary_union(polygons)
    overlap = sum(p.area for p in polygons) - union.area
    delta = union.symmetric_difference(box(*rect)).area
    if (not np.isfinite([union.area, overlap, delta]).all() or overlap > area_tol or delta > area_tol
            or abs(union.area - native_area) > area_tol):
        raise UnsupportedMesh('Boundary coverage, native area or overlap failed: ' + name)
    return len(polygons), union.area, overlap, delta, used


def _header(n, hdf, surface_only):
    # Use the frozen shell entry point's layout default, not a layout inferred
    # from coordinates, filenames, or a separately maintained schema table.
    param = inspect.signature(n.inspect_shell).parameters.get('layout')
    if param is not None and param.default is not inspect.Parameter.empty:
        return n.hdf_header(hdf, param.default, surface_only=surface_only)
    param = inspect.signature(n.hdf_header).parameters.get('layout')
    if param is None or param.default is not inspect.Parameter.empty:
        return n.hdf_header(hdf, surface_only=surface_only)
    raise UnsupportedMesh('Frozen HDF helper exposes no default shell layout')


def inspect_shell(path, surface_only, geometry):
    '''Legacy shell fields plus an active wall census and, for surfaces, connectivity.''' 
    import h5py
    import run_v221_native_layer_benchmark as n
    from inspect_fluent_mesh import _coords, _sections, _zone_table

    if type(surface_only) is not bool:
        raise ValueError('surface_only must be a bool')
    geometry = verify_geometry_provenance(geometry)
    planes = specs(geometry)
    digest = geometry_sha256(geometry)
    path = Path(path).resolve()
    record = n.source(path)
    with h5py.File(path, 'r') as hdf:
        mesh, nnode, nface, cells, scale = _header(n, hdf, surface_only)
        faces = mesh['faces']
        n.require('tree' not in faces, 'Face tree unsupported')
        if surface_only:
            n.require(cells == 0 and ('cells' not in mesh or
                      isinstance(mesh['cells'], h5py.Group) and len(mesh['cells']) == 0),
                      'Surface artifact contains cell payload')
        else:
            n.require(0 < cells < CELL_LIMIT, 'Volume mesh outside cell-count contract')
        n.check_raw_faces(mesh, nnode, nface)
        xyz = _coords(mesh['nodes/coords'], nnode)
        n.require(np.isfinite(xyz).all(), 'Nonfinite shell coordinates')
        nn, ids = _sections(faces['nodes'], nface, 'nodes')
        zones = _zone_table(faces['zoneTopology'], nface)
        native_schema = surface_only and (scale is None or any(
            z['zone_type'] == 40 or z['name'].startswith('origin-') for z in zones))
        if scale is None:
            n.require(native_schema, 'Missing mesher-to-solver scale outside native CAD surface schema')
        else:
            scale = number(scale, 'raw mesher scale', positive=True)
            n.require(scale == 0.001, 'Raw mesher scale is not mm-to-m')
        if surface_only and (native_schema or 'c0' in faces or 'c1' in faces):
            for key in ('c0', 'c1'):
                n.require(key in faces, 'Missing surface cell adjacency: ' + key)
                for values in n.raw_sections(faces[key], nface, 'array'):
                    n.require(np.all(values[:] == 0), 'Surface artifact has cell adjacency')
    n.require(np.all((1 <= ids) & (ids <= nnode)), 'Shell node ID outside storage range')
    references, partitions = [], {}
    if surface_only:
        used_face_nodes = int(np.unique(ids).size)
        n.require(np.all(nn == 3) and (native_schema or used_face_nodes == nnode),
                  'Invalid triangular surface or unused nodes outside native CAD schema')
    label = 'surface' if surface_only else 'scaffold'
    next_face = 1
    for zone in sorted(zones, key=lambda z: z['first']):
        n.require(zone['first'] == next_face <= zone['last'] <= nface,
                  'Invalid ' + label + ' face-zone ranges')
        next_face = zone['last'] + 1
    n.require(next_face == nface + 1, 'Incomplete ' + label + ' face-zone ranges')
    if native_schema:
        boundaries = [z for z in zones if z['name'] in planes]
        references = [z for z in zones if z['name'] not in planes]
        n.require(len(references) == 6 and {z['name'] for z in references} ==
                  {'origin-' + name for name in planes}, 'Incorrect CAD reference zone names')
    elif surface_only:
        boundaries = zones
    else:
        n.require(len({z['name'] for z in zones}) == len(zones), 'Duplicate scaffold zone name')
        grouped = {}
        for zone in zones:
            try:
                side = scaffold_boundary_side(zone['name'], zone['zone_type'])
            except ValueError as exc:
                raise UnsupportedMesh(str(exc)) from exc
            if side is not None:
                grouped.setdefault(side, []).append(zone)
        n.require(set(grouped) == set(planes) and all(len(grouped[name]) == 1 for name in WALL_NAMES),
                  'Incomplete scaffold boundary census')
        boundaries = []
        for name, parts in grouped.items():
            boundaries.append(dict(parts[0], name=name))
            partitions[name] = parts[1:]
    n.require(len(boundaries) == 6 and {z['name'] for z in boundaries} == set(planes),
              'Incorrect shell zone names')
    offsets = np.r_[0, np.cumsum(nn)]
    # Include interior incidence for the scaffold, but exclude CAD reference
    # zones and unused storage nodes from the active surface frame.
    frame_ids = (np.concatenate([ids[offsets[z['first'] - 1]:offsets[z['last']]] for z in boundaries])
                 if surface_only else ids)
    connected = xyz[np.unique(frame_ids) - 1]
    bounds_error = label.capitalize() + ' face-referenced bounds disagree with measured CAD'
    if not len(connected):
        raise UnsupportedMesh(bounds_error)
    mesh_bounds = np.array([connected.min(axis=0), connected.max(axis=0)])
    if not np.allclose(mesh_bounds, np.asarray(geometry['bounds_mm']).reshape(2, 3),
                       rtol=0, atol=1e-5 if surface_only else CAD_LENGTH_TOL_MM):
        raise UnsupportedMesh(bounds_error)
    edges, walls, details, reference_details = Counter(), {}, {}, {}
    active_nodes = set()
    wall_faces = {name: [] for name in WALL_NAMES} if surface_only else {}
    for zone in boundaries + references:
        name = zone['name']
        reference = name.startswith('origin-')
        base_name = name[len('origin-'):] if reference else name
        spec = planes[base_name]
        if reference:
            n.require(zone['zone_type'] == 40, 'Wrong CAD reference zone type: ' + name)
            n.require(zone['face_type'] == 3 and zone['last'] - zone['first'] == 1,
                      'CAD reference zone must contain exactly two triangles: ' + name)
        else:
            n.require(zone['zone_type'] == spec[0], 'Wrong shell zone type: ' + name)
        count, area, overlap, delta, used = _planar_zone(
            xyz, ids, offsets, zone, spec, geometry['areas_mm2'][base_name],
            plane_tol=1e-5, area_tol=1e-4, edges=None if reference else edges,
            connectivity=wall_faces.get(name), partitions=partitions.get(name, ()),
            coverage_bounds=None if reference else mesh_bounds)
        (reference_details if reference else details)[name] = {
            'faces': count, 'zone_type': zone['zone_type'], 'union_area_mm2': area,
            'overlap_mm2': overlap, 'symmetric_difference_mm2': delta}
        if surface_only and not reference:
            active_nodes.update(used)
        if name in WALL_NAMES:
            walls[name] = [[i, *xyz[i - 1].tolist()] for i in sorted(used)]
    n.require(bool(edges) and set(edges.values()) == {2}, 'Shell edges are not paired exactly twice')
    n.unchanged(record)
    counts = {name: details[name]['faces'] for name in WALL_NAMES}
    result = {'source': record, 'geometry_sha256': digest, 'coordinate_unit': 'mm',
              'meshing_to_solver_scale': scale, 'cells': cells, 'nodes': nnode, 'faces': nface,
              'paired_edges': len(edges), 'boundaries': details, 'wall_nodes_id_xyz_mm': walls,
              'wall_face_counts': counts, 'total_wall_faces': sum(counts.values())}
    if surface_only:
        result.update(cad_reference_zones=reference_details, active_nodes=len(active_nodes),
                      reference_only_nodes=used_face_nodes - len(active_nodes),
                      unused_storage_nodes=nnode - used_face_nodes, wall_faces_id_nodes=wall_faces)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inspect-surface', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--geometry', type=Path, required=True)
    args = parser.parse_args()
    try:
        geometry, ref = read_json_record(args.geometry)
        result = inspect_shell(args.inspect_surface, True, geometry)
        result['geometry'] = ref
        with args.out.open('x', encoding='utf-8') as stream:
            json.dump(result, stream, indent=2, allow_nan=False)
            stream.write('\n')
    except (OSError, ValueError, RuntimeError) as exc:
        parser.exit(2, 'surface inspection failed: ' + str(exc) + '\n')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
