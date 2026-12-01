"""Offline AM-04-02 interface and solid checks for V221 Meshing volume meshes."""

import argparse
from collections import Counter, defaultdict
from contextlib import contextmanager
from dataclasses import dataclass
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import re
import tempfile

import h5py
import numpy as np

from am0402_layers import _read_native_arrays
from inspect_cht_mesh import ALIASES, INTERFACE, SPECS
from inspect_fluent_mesh import CELL_TYPE_LABELS, UnsupportedMesh, _text


GEOM_TOL_M = 1e-10
AREA_TOL_M2 = 1e-12
EXPECTED_VOLUME_M3 = {'fluid': 4e-6, 'solid': 8e-7}
FACE_THREADS = {2: 'interior', 3: 'wall', 5: 'pressure-outlet', 10: 'velocity-inlet'}
FIXED_CELL_SIGNATURES = {
    # Encoded type: (face arities, counts of per-vertex incident face arities).
    2: ({3: 4}, {(3, 3, 3): 4}),
    4: ({4: 6}, {(4, 4, 4): 8}),
    5: ({3: 4, 4: 1}, {(3, 3, 4): 4, (3, 3, 3, 3): 1}),
    6: ({3: 2, 4: 3}, {(3, 4, 4): 6}),
}
READ_ERRORS = (OSError, ValueError, KeyError, TypeError, IndexError, OverflowError, RuntimeError)


class InvalidTopology(ValueError):
    """An interpreted mesh violates the acceptance contract."""


def _check(condition, reason):
    if not condition:
        raise InvalidTopology(reason)


@dataclass
class Mesh:
    xyz: np.ndarray
    faces: list
    c0: np.ndarray
    c1: np.ndarray
    ct: np.ndarray
    regions: list
    zones: list


def _stream_identity(source, target=None):
    digest, size = hashlib.sha256(), 0
    with source.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(chunk)
            size += len(chunk)
            if target is not None:
                target.write(chunk)
    return {'bytes': size, 'sha256': digest.hexdigest()}


@contextmanager
def _snapshot(path, record):
    source = Path(path).resolve(strict=True)
    with tempfile.TemporaryDirectory(prefix='am0402-interface-') as directory:
        image = Path(directory) / 'mesh.msh.h5'
        with image.open('xb') as target:
            identity = _stream_identity(source, target)
        record['source'] = {'path': str(source), **identity}
        if _stream_identity(image) != identity or _stream_identity(source) != identity:
            raise UnsupportedMesh('Snapshot does not match the source bytes')
        yield image
        if _stream_identity(image) != identity or _stream_identity(source) != identity:
            raise UnsupportedMesh('Mesh source or private snapshot changed during inspection')


def _preflight(path):
    with h5py.File(path, 'r') as handle:
        def check_link(_, link):
            if not isinstance(link, h5py.HardLink):
                return 'Mesh contains a non-hard HDF5 link'

        def check_dataset(_, item):
            if isinstance(item, h5py.Dataset) and (item.external or item.is_virtual):
                return 'Mesh contains unbound HDF5 dataset storage'

        if not callable(getattr(handle, 'visititems_links', None)):
            raise UnsupportedMesh('HDF5 link audit requires h5py 3.11 or newer')
        issue = handle.visititems_links(check_link) or handle.visititems(check_dataset)
        if issue:
            raise UnsupportedMesh(issue)
        if _text(handle['settings/Solver']) != 'ANSYS_FLUENT_MESHING':
            raise UnsupportedMesh('Expected native Fluent Meshing; Solver wall/shadow is unsupported')
        mesh = handle['meshes/1']

        def scalar(item, key):
            value = np.asarray(item.attrs[key])
            if value.size != 1 or value.dtype.kind not in 'iu':
                raise UnsupportedMesh(f'Invalid integer attribute {key}: {item.name}')
            return int(value.item())

        for key in ('dimension', 'version', 'nodeOffset', 'faceOffset', 'cellOffset',
                    'nodeCount', 'faceCount', 'cellCount'):
            scalar(mesh, key)

        def integer(dataset):
            if dataset.dtype.kind not in 'iu' or dataset.ndim != 1:
                raise UnsupportedMesh(f'Expected a one-dimensional integer dataset: {dataset.name}')
            return dataset[:]

        for path in ('nodes/zoneTopology', 'cells/zoneTopology', 'faces/zoneTopology'):
            table = mesh[path]
            keys = ['id', 'minId', 'maxId']
            if path.startswith('cells'):
                keys.append('childZoneId')
            if path.startswith('faces'):
                keys.extend(('zoneType', 'faceType', 'childZoneId', 'shadowZoneId'))
            columns = [integer(table[key]) for key in keys]
            names = _text(table['name']).split(';')
            count = scalar(table, 'nZones')
            if (any(len(col) != count for col in columns) or len(names) != count
                    or len(set(names)) != count or len(set(columns[0])) != count
                    or any(not name for name in names) or np.any(columns[0] <= 0)):
                raise UnsupportedMesh(f'Invalid zone identities or columns: {table.name}')
            covered = 0
            for first, last in sorted(zip(map(int, columns[1]), map(int, columns[2]))):
                if first != covered + 1 or last < first:
                    raise UnsupportedMesh(f'Non-partitioning zone ID ranges: {table.name}')
                covered = last
            expected = scalar(mesh, {'nodes': 'nodeCount', 'cells': 'cellCount',
                                     'faces': 'faceCount'}[path.split('/')[0]])
            if covered != expected:
                raise UnsupportedMesh(f'Incomplete zone coverage: {table.name}')
        for path in ('faces/c0', 'faces/c1', 'faces/nodes', 'cells/ctype'):
            group = mesh[path]
            scalar(group, 'nSections')
            for item in group.values():
                scalar(item, 'minId')
                scalar(item, 'maxId')
                if path == 'cells/ctype':
                    scalar(item, 'elementType')
                datasets = (item,) if isinstance(item, h5py.Dataset) else (
                    child for child in item.values() if child.name.rsplit('/', 1)[-1]
                    in ('nnodes', 'nodes', 'cell-types'))
                for dataset in datasets:
                    if dataset.dtype.kind not in 'iu' or dataset.ndim != 1:
                        raise UnsupportedMesh(f'Invalid integer encoding: {dataset.name}')
        for item in mesh['nodes/coords'].values():
            scalar(item, 'minId')
            scalar(item, 'maxId')
            if not isinstance(item, h5py.Dataset) or item.dtype.kind != 'f':
                raise UnsupportedMesh(f'Invalid coordinate encoding: {item.name}')


def _pairs(ring):
    return zip(ring, (*ring[1:], ring[0]))


def _canonical(ring):
    start = ring.index(min(ring))
    return ring[start:] + ring[:start]


def _face_from_owner(mesh, index, cell):
    ring = tuple(map(int, mesh.faces[index]))
    return ring if int(mesh.c1[index]) == cell else ring[::-1]


def _cross(start, end, point):
    return (end[0] - start[0]) * (point[1] - start[1]) - (end[1] - start[1]) * (point[0] - start[0])


def _orient(start, end, point):
    value = _cross(start, end, point)
    limit = GEOM_TOL_M * math.dist(start, end)
    return 0 if abs(value) <= limit else (1 if value > 0 else -1)


def _in_box(point, start, end):
    return all(min(a, b) - GEOM_TOL_M <= v <= max(a, b) + GEOM_TOL_M
               for v, a, b in zip(point, start, end))


def _edges_conflict(left, right, points):
    shared = set(left) & set(right)
    start, end = (points[node] for node in left)
    other_start, other_end = (points[node] for node in right)
    sfirst, ssecond = _orient(start, end, other_start), _orient(start, end, other_end)
    tfirst, tsecond = _orient(other_start, other_end, start), _orient(other_start, other_end, end)
    if sfirst * ssecond < 0 and tfirst * tsecond < 0:
        return True
    return any(sign == 0 and node not in shared and _in_box(points[node], lower, upper)
               for sign, node, lower, upper in ((sfirst, right[0], start, end),
                                                 (ssecond, right[1], start, end),
                                                 (tfirst, left[0], other_start, other_end),
                                                 (tsecond, left[1], other_start, other_end)))


def _rectangle(mesh, indices, name):
    _, role, bounds, expected_area = SPECS[name]
    axis = next(axis for axis in range(3) if bounds[0][axis] == bounds[1][axis])
    axes = ((axis + 1) % 3, (axis + 2) % 3)
    low, high = [tuple(row[dim] for dim in axes) for row in bounds]
    outward = 1 if name in ('fluid_ymax', 'fluid_zmax', 'solid_zmax', 'solid_xmax', 'outlet') else -1
    region = role or 'fluid'
    incidences, areas, rings, points = defaultdict(list), [], set(), {}
    for index in indices:
        owner = next(int(owner) for owner in (mesh.c0[index], mesh.c1[index])
                     if owner and mesh.regions[owner - 1] == region)
        ring = _face_from_owner(mesh, index, owner)
        if outward < 0:
            ring = ring[::-1]
        klass = min(_canonical(ring), _canonical(ring[::-1]))
        _check(klass not in rings, f'{name}: duplicate face ring at {index + 1}')
        rings.add(klass)
        for node in ring:
            if node not in points:
                xyz = mesh.xyz[node - 1]
                point = tuple(float(xyz[dim]) for dim in axes)
                _check(abs(xyz[axis] - bounds[0][axis]) <= GEOM_TOL_M and _in_box(point, low, high),
                       f'{name}: node {node} outside rectangle')
                points[node] = point
        origin = points[ring[0]]
        area = math.fsum(_cross(origin, points[start], points[end]) for start, end in _pairs(ring)) / 2
        _check(area > GEOM_TOL_M ** 2, f'{name}: face {index + 1} has zero area or wrong orientation')
        areas.append(area)
        for start, end in _pairs(ring):
            edge = tuple(sorted((start, end)))
            incidences[edge].append((start, end))

    ordered_nodes = sorted(points, key=points.get)
    active = []
    for node in ordered_nodes:
        point = points[node]
        active = [other for other in active if point[0] - points[other][0] <= GEOM_TOL_M]
        _check(all(math.dist(point, points[other]) > GEOM_TOL_M for other in active),
               f'{name}: distinct node IDs have coincident projected coordinates at node {node}')
        active.append(node)

    boundary, incoming, sides = {}, Counter(), defaultdict(list)
    sweep = []
    for edge, uses in incidences.items():
        start, end = edge
        first, second = points[start], points[end]
        sweep.append((min(first[0], second[0]), max(first[0], second[0]),
                      min(first[1], second[1]), max(first[1], second[1]), edge))
        if len(uses) == 2:
            _check(uses[0] == uses[1][::-1], f'{name}: internal edge {edge} is not used in opposite directions')
        else:
            _check(len(uses) == 1, f'{name}: non-manifold edge {edge}')
            origin, target = uses[0]
            _check(origin not in boundary, f'{name}: boundary branches at node {origin}')
            boundary[origin] = target
            incoming[target] += 1

    active = []
    for minx, maxx, minz, maxz, edge in sorted(sweep):
        active = [item for item in active if item[0] + GEOM_TOL_M >= minx]
        for _, other_minz, other_maxz, other in active:
            if maxz + GEOM_TOL_M >= other_minz and other_maxz + GEOM_TOL_M >= minz:
                _check(not _edges_conflict(edge, other, points),
                       f'{name}: intersecting or overlapping edges {edge} and {other}')
        active.append((maxx, minz, maxz, edge))

    for origin, target in boundary.items():
        first, second = points[origin], points[target]
        side = [(dim, bound[dim]) for bound in (low, high) for dim in (0, 1)
                if abs(first[dim] - bound[dim]) <= GEOM_TOL_M
                and abs(second[dim] - bound[dim]) <= GEOM_TOL_M]
        _check(len(side) == 1, f'{name}: open edge {(origin, target)} does not lie on one rectangle side')
        dim = 1 - side[0][0]
        sides[side[0]].append(abs(first[dim] - second[dim]))

    _check(boundary and incoming == Counter({node: 1 for node in boundary}),
           f'{name}: boundary is not a directed cycle')
    first = min(boundary)
    node, cycle = first, []
    while not cycle or node != first:
        cycle.append(node)
        node = boundary[node]
    _check(len(cycle) == len(boundary), f'{name}: boundary contains multiple cycles')
    _check(len(sides) == 4 and all(abs(math.fsum(lengths) - (high[1-dim] - low[1-dim])) <= GEOM_TOL_M
                                  for (dim, _), lengths in sides.items()),
           f'{name}: incomplete rectangle perimeter')
    _check(len(points) - len(incidences) + len(areas) == 1, f'{name}: surface is not a topological disk')
    area = math.fsum(areas)
    _check(abs(area - expected_area) <= AREA_TOL_M2, f'{name}: surface area {area} differs from {expected_area}')
    return {'area_m2': area, 'faces': len(areas), 'nodes': len(points), 'boundary_edges': len(cycle)}, cycle


def _check_cell_signature(cell, encoded_type, rings):
    vertex_faces = defaultdict(list)
    for ring in rings:
        for node in ring:
            vertex_faces[node].append(len(ring))
    if encoded_type == 7:
        # A polyhedron can have polygonal faces, including the same arities as a
        # fixed element. It still needs a connected, closed, positive-volume shell.
        _check(len(vertex_faces) >= 4, f'Cell {cell}: polyhedron has fewer than four distinct nodes')
        return

    label = CELL_TYPE_LABELS[encoded_type]
    expected_faces, expected_vertices = FIXED_CELL_SIGNATURES[encoded_type]
    faces = Counter(map(len, rings))
    vertices = Counter(tuple(sorted(arity)) for arity in vertex_faces.values())
    _check(faces == expected_faces and vertices == expected_vertices,
           f'Cell {cell}: encoded {label} does not match incident face/node topology '
           f'({len(vertex_faces)} nodes, face arities {dict(sorted(faces.items()))})')
    # Two faces of a fixed element may share one vertex or one complete edge.
    # Counting arities alone would also admit faces sharing nonadjacent vertices.
    edge_sets = [{frozenset(edge) for edge in _pairs(ring)} for ring in rings]
    node_sets = list(map(set, rings))
    for left, right in combinations(range(len(rings)), 2):
        shared = node_sets[left] & node_sets[right]
        _check(len(shared) <= 1 or (len(shared) == 2 and shared in edge_sets[left] & edge_sets[right]),
               f'Cell {cell}: encoded {label} faces do not intersect at a single vertex or edge')


def _volume_evidence(mesh):
    uses = [[] for _ in mesh.regions]
    for index, (first, second) in enumerate(zip(mesh.c0, mesh.c1)):
        for cell in (first, second):
            if cell:
                uses[cell - 1].append(index)
    volumes = defaultdict(list)
    for cell, incident in enumerate(uses, 1):
        _check(len(incident) >= 4, f'Cell {cell}: fewer than four incident faces')
        rings = [_canonical(_face_from_owner(mesh, index, cell)) for index in incident]
        _check_cell_signature(cell, int(mesh.ct[cell - 1]), rings)
        edges = {}
        for face, ring in enumerate(rings):
            for pair in _pairs(ring):
                _check(pair not in edges, f'Cell {cell}: oriented edge is used repeatedly')
                edges[pair] = face
        _check(all((end, start) in edges and edges[end, start] != face
                   for (start, end), face in edges.items()),
               f'Cell {cell}: face rings do not form a consistently oriented closed shell')
        neighbors = defaultdict(set)
        for (start, end), face in edges.items():
            neighbors[face].add(edges[end, start])
        seen, pending = {0}, [0]
        while pending:
            adjacent = neighbors[pending.pop()] - seen
            seen.update(adjacent)
            pending.extend(adjacent)
        _check(len(seen) == len(rings), f'Cell {cell}: incident faces do not form one shell')
        origin = mesh.xyz[rings[0][0] - 1]
        parts = []
        for ring in rings:
            points = mesh.xyz[np.asarray(ring) - 1] - origin
            for index in range(1, len(ring) - 1):
                parts.append(float(np.dot(points[0], np.cross(points[index], points[index + 1]))) / 6)
        volume = math.fsum(parts)
        _check(math.isfinite(volume) and volume > 0, f'Cell {cell}: non-positive signed volume {volume}')
        volumes[mesh.regions[cell - 1]].append(volume)
    evidence = {}
    for name, values in volumes.items():
        total = math.fsum(values)
        _check(math.isclose(total, EXPECTED_VOLUME_M3[name], rel_tol=1e-6, abs_tol=0),
               f'{name}: unexpected signed volume total {total}')
        evidence[name] = {'min_m3': min(values), 'total_m3': total, 'cells': len(values)}
    return evidence


def _load(path, record):
    _preflight(path)
    cht, arrays = _read_native_arrays(path)
    if any(cht['source'][key] != record['source'][key] for key in ('bytes', 'sha256')):
        raise UnsupportedMesh('Legacy reader did not inspect the bound snapshot')
    mesh = Mesh(*arrays)
    record.update(units=cht['units'], counts=cht['counts'], cell_regions=cht['cell_regions'],
                  legacy_checks=cht['checks'], interfaces=cht['interfaces'])
    failed = [name for name, passed in cht['checks'].items() if not passed]
    _check(not failed, f'Native topology checks failed: {", ".join(failed)}')
    with h5py.File(path, 'r') as handle:
        text = _text(handle['settings/Thread Variables'])
        threads = {int(zid): (kind, name) for zid, kind, name in re.findall(
            r'\(39\s+\((\d+)\s+([^\s()]+)\s+([^\s()]+)\)', text)}
    surfaces, interface_cycle, interface_faces = {}, [], []
    for zone in mesh.zones:
        indices = range(zone['first'] - 1, zone['last'])
        name = ALIASES.get(zone['name'], zone['name'])
        expected_thread = (FACE_THREADS[zone['zone_type']], zone['name'])
        _check(threads.get(zone['zone_id']) == expected_thread, f'Face thread metadata mismatch: {name}')
        if name != INTERFACE:
            for index in indices:
                _check(not np.all(np.abs(mesh.xyz[mesh.faces[index] - 1, 1]) <= GEOM_TOL_M),
                       f'Face {index + 1} lies on the interface plane outside its zone')
        if name in SPECS:
            surfaces[name], cycle = _rectangle(mesh, indices, name)
            if name == INTERFACE:
                interface_cycle = cycle
                for index in indices:
                    interface_faces.append({'face_id': index + 1, 'node_ids': list(map(int, mesh.faces[index])),
                                            'c0': int(mesh.c0[index]), 'c1': int(mesh.c1[index])})
    record.update(surfaces=surfaces, interface_boundary_node_ids=interface_cycle,
                  interface_faces=interface_faces,
                  signed_cell_volumes=_volume_evidence(mesh))
    return mesh


def _result():
    return {'schema': 'am0402.interface.v1', 'status': 'needs_review', 'passed': False,
            'scope': 'native V221 Meshing complete dual-owner volume mesh',
            'not_assessed': ['CAD gate', 'layers', 'quality (including orthogonal quality)',
                             'Solver reopen or Fluent cell volumes', 'same-run provenance',
                             'interior face planarity or cell self-intersection'],
            'tolerances': {'distance_m': GEOM_TOL_M, 'area_m2': AREA_TOL_M2, 'region_volume_rtol': 1e-6}}


def inspect_interface(path):
    """Return native topology and geometry evidence for one SHA-bound mesh."""
    record = _result()
    try:
        with _snapshot(path, record) as image:
            _load(image, record)
        record.update(status='passed', passed=True)
    except InvalidTopology as exc:
        record.update(status='failed', reason=str(exc))
    except READ_ERRORS as exc:
        record['reason'] = str(exc)
    return record


def _protected(mesh):
    solid_cells = {cell for cell, region in enumerate(mesh.regions, 1) if region == 'solid'}
    faces, nodes, fluid_cells = set(), set(), set()
    for face, (first, second) in enumerate(zip(mesh.c0, mesh.c1), 1):
        if first in solid_cells or second in solid_cells:
            faces.add(face)
            nodes.update(map(int, mesh.faces[face - 1]))
            fluid_cells.update(int(cell) for cell in (first, second) if cell and cell not in solid_cells)
    return dict(nodes=nodes, faces=faces, solid_cells=solid_cells, interface_fluid_cells=fluid_cells)


def _mapped_ids(raw, source, target, name):
    if raw is None:
        _check(source == target, f'{name}: native ID sets differ; supply a source mapping')
        return {key: key for key in source}
    if not isinstance(raw, dict) or any(
        (type(key) is not int and (not isinstance(key, str) or not key.isascii()
                                  or not key.isdecimal() or key.startswith('0')))
        or type(value) is not int for key, value in raw.items()
    ):
        raise UnsupportedMesh(f'{name}: expected source ID keys and integer target IDs')
    normalized = {int(key): value for key, value in raw.items()}
    _check(len(normalized) == len(raw) and set(normalized) == source and set(normalized.values()) == target
           and len(set(normalized.values())) == len(normalized), f'{name}: mapping is not a complete bijection')
    return normalized


def _face_names(mesh):
    return {face: (ALIASES.get(zone['name'], zone['name']) if zone['zone_type'] != 2 else 'interior')
            for zone in mesh.zones for face in range(zone['first'], zone['last'] + 1)}


def _check_preservation(source, target, mapping, source_sha, target_sha):
    protected_source, protected_target = _protected(source), _protected(target)
    groups = tuple(protected_source)
    if mapping is not None:
        if (not isinstance(mapping, dict) or set(mapping) != {'schema', 'scaffold_sha256', 'candidate_sha256', *groups}
                or mapping['schema'] != 'am0402.preservation-map.v1'
                or any(not isinstance(mapping[name], dict) for name in groups)
                or mapping['scaffold_sha256'] != source_sha or mapping['candidate_sha256'] != target_sha):
            raise UnsupportedMesh('Expected complete am0402.preservation-map.v1 bound to both source SHAs')
    maps = {name: _mapped_ids(None if mapping is None else mapping[name],
                              protected_source[name], protected_target[name], name) for name in groups}
    for first, second in maps['nodes'].items():
        _check(np.array_equal(source.xyz[first - 1], target.xyz[second - 1]),
               f'Protected node {first} changed coordinates')
    for first, second in maps['solid_cells'].items():
        _check(source.ct[first - 1] == target.ct[second - 1], f'Solid cell {first} changed encoded type')
    cells = {0: 0, **maps['solid_cells'], **maps['interface_fluid_cells']}
    names, target_names = _face_names(source), _face_names(target)
    for first, second in maps['faces'].items():
        owners = tuple(int(array[first - 1]) for array in (source.c0, source.c1))
        mapped_owners = tuple(cells[owner] for owner in owners)
        target_owners = tuple(int(array[second - 1]) for array in (target.c0, target.c1))
        _check(names[first] == target_names[second] and set(mapped_owners) == set(target_owners),
               f'Protected face {first} changed semantic zone or owners')
        mapped = tuple(maps['nodes'][node] for node in source.faces[first - 1])
        observed = tuple(map(int, target.faces[second - 1]))
        if mapped_owners != target_owners:
            observed = observed[::-1]
        _check(_canonical(mapped) == _canonical(observed), f'Protected face {first} changed oriented node ring')
    return {name: len(ids) for name, ids in maps.items()}


def verify_preservation(scaffold, candidate, mapping=None):
    """Verify completed-mesh solid and interface topology under exact IDs or a supplied ID map."""
    record = _result()
    record.update(schema='am0402.preservation.v1', identity_mode='exact_ids' if mapping is None else 'explicit_map',
                  scaffold=_result(), candidate=_result())
    try:
        with _snapshot(scaffold, record['scaffold']) as first, _snapshot(candidate, record['candidate']) as second:
            source = _load(first, record['scaffold'])
            target = _load(second, record['candidate'])
            record['preserved_counts'] = _check_preservation(source, target, mapping,
                                                              record['scaffold']['source']['sha256'],
                                                              record['candidate']['source']['sha256'])
        for key in ('scaffold', 'candidate'):
            record[key].update(status='passed', passed=True)
        record.update(status='passed', passed=True)
    except InvalidTopology as exc:
        record.update(status='failed', reason=str(exc))
    except READ_ERRORS as exc:
        record['reason'] = str(exc)
    return record


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mesh', help='V221 Meshing .msh.h5 candidate')
    parser.add_argument('--scaffold', help='Compare the candidate against this completed source mesh')
    parser.add_argument('--mapping', type=Path, help='SHA-bound JSON ID mapping, requires --scaffold')
    parser.add_argument('--out', type=Path, help='Write JSON to a new file instead of stdout')
    args = parser.parse_args(argv)
    if args.mapping and not args.scaffold:
        parser.error('--mapping requires --scaffold')
    try:
        mapping = json.loads(args.mapping.read_text(encoding='utf-8'), object_pairs_hook=_unique_object) if args.mapping else None
        if args.mapping and mapping is None:
            raise ValueError('Mapping must be an object, not null')
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    report = (verify_preservation(args.scaffold, args.mesh, mapping) if args.scaffold
              else inspect_interface(args.mesh))
    text = json.dumps(report, indent=2, allow_nan=False) + '\n'
    if args.out:
        with args.out.open('x', encoding='utf-8') as stream:
            stream.write(text)
    else:
        print(text, end='')
    return 0 if report['passed'] else 1 if report['status'] == 'failed' else 2


def _unique_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f'Duplicate mapping key: {key}')
        result[key] = value
    return result


if __name__ == '__main__':
    raise SystemExit(main())
