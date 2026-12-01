"""Construct a replayable AM-04-02 retained block and open fluid cavity in mm."""
import argparse
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

import h5py
import numpy as np

from am0402_layers import DEPTH, ENDS, WALLS, _inspect_arrays
from am04_geometry import fresh_height_contract
from inspect_cht_mesh import ALIASES, INTERFACE, SPECS
from inspect_fluent_mesh import CELL_TYPE_LABELS, _coords


SCHEMA = 'am0402.retained-shell.v1'
EPS = 1e-7
CELL_SHAPES = {2: (4, [3] * 4), 4: (8, [4] * 6),
               5: (5, [3] * 4 + [4]), 6: (6, [3, 3, 4, 4, 4])}


class InvalidShell(ValueError):
    """The source cannot establish the required retained topology."""


def _need(condition, message):
    if not condition:
        raise InvalidShell(message)


def _digest(value):
    digest = hashlib.sha256()
    encoder = json.JSONEncoder(sort_keys=True, separators=(',', ':'), allow_nan=False)
    for piece in encoder.iterencode(value):
        digest.update(piece.encode('utf-8'))
    return digest.hexdigest()


def _integers(values, count, low, high, label):
    array = np.asarray(values)
    _need(array.shape == (count,) and array.dtype.kind in 'iu'
          and np.all((array >= low) & (array <= high)), f'Invalid {label} array')
    return list(map(int, array))


def _pairs(ring):
    return zip(ring, (*ring[1:], ring[0]))


def _outward(row, cell):
    return row['ring'][::-1] if row['c0'] == cell else row['ring']


def _points(xyz, ring):
    return xyz[np.asarray(ring) - 1]


def _fan(points):
    return np.cross(points[1:-1] - points[0], points[2:] - points[0])


def _connected(neighbors):
    seen, pending = set(), [next(iter(neighbors))]
    while pending:
        node = pending.pop()
        if node not in seen:
            seen.add(node)
            pending.extend(neighbors[node] - seen)
    return len(seen) == len(neighbors)


def _volumes(xyz, faces, incident, cells):
    volumes = defaultdict(list)
    region_links = {name: {} for name in ('fluid', 'solid')}
    for cell, row in enumerate(cells, 1):
        region, kind = row['region'], row['ctype']
        rings = [_outward(faces[face - 1], cell) for face in incident[cell]]
        nodes = {node for ring in rings for node in ring}
        _need(len(rings) >= 4 and (kind not in CELL_SHAPES or
              (len(nodes), sorted(map(len, rings))) == CELL_SHAPES[kind]),
              f'Cell {cell}: incomplete faces or encoded type mismatch')
        uses = {}
        links = {index: set() for index in range(len(rings))}
        parts = []
        origin = xyz[min(nodes) - 1]
        for index, ring in enumerate(rings):
            for edge in _pairs(ring):
                _need(edge not in uses, f'Cell {cell}: repeated oriented edge; wrong face winding')
                uses[edge] = index
            # Both owners must use the same fan diagonal, even for a nonplanar face.
            pivot = ring.index(min(ring))
            points = _points(xyz, ring[pivot:] + ring[:pivot]) - origin
            parts.append(float(_fan(points).sum(axis=0) @ points[0]) / 6.)
        for (start, end), face in uses.items():
            neighbor = uses.get((end, start))
            _need(neighbor is not None and neighbor != face, f'Cell {cell}: open cell or wrong face winding')
            links[face].add(neighbor)
        _need(_connected(links) and len(nodes) - len(uses) // 2 + len(rings) == 2,
              f'Cell {cell}: incident faces do not form one spherical shell')
        volume = math.fsum(parts)
        _need(math.isfinite(volume) and volume > 1e-13 * math.fsum(map(abs, parts)),
              f'Cell {cell}: nonpositive or unresolved signed fan volume')
        volumes[region].append(volume)
        region_links[region][cell] = set()
    for row in faces:
        first, second = row['c0'], row['c1']
        if first and second and cells[first-1]['region'] == cells[second-1]['region']:
            graph = region_links[cells[first-1]['region']]
            graph[first].add(second)
            graph[second].add(first)
    _need(all(graph and _connected(graph) for graph in region_links.values()), 'Disconnected cell region')
    return {name: dict(count=len(values), min_mm3=min(values), total_mm3=math.fsum(values))
            for name, values in volumes.items()}


def _source_mesh(xyz, rings, c0, c1, ct, regions, zones):
    xyz = np.asarray(xyz)
    _need(xyz.ndim == 2 and xyz.shape[0] and xyz.shape[1] == 3 and xyz.dtype.kind in 'iuf'
          and np.isfinite(xyz).all(), 'Invalid coordinates; expected finite 3D coordinates in mm')
    xyz = np.asarray(xyz, dtype=float)
    regions = list(regions)
    _need(set(regions) == {'solid', 'fluid'}, 'Expected exact solid and fluid regions')
    count = len(rings)
    c0 = _integers(c0, count, 0, len(regions), 'c0')
    c1 = _integers(c1, count, 0, len(regions), 'c1')
    ct = _integers(ct, len(regions), min(CELL_TYPE_LABELS), max(CELL_TYPE_LABELS), 'cell type')
    _need(set(ct) <= set(CELL_TYPE_LABELS), 'Unsupported cell type')
    cells = [dict(region=region, ctype=kind) for region, kind in zip(regions, ct)]
    names, zone_ids, seen_rings, boundaries, interiors = set(), set(), set(), set(), set()
    faces, source_zones = [], []
    incident = [[] for _ in range(len(cells) + 1)]
    protected, fluid_nodes, interface = set(), set(), set()
    for zone in sorted(zones, key=lambda row: row['first']):
        name = zone['name']
        fields = dict(zone, face_type=zone.get('face_type', 0))
        keys = ('zone_id', 'first', 'last', 'zone_type', 'face_type')
        _need(isinstance(name, str) and name and all(isinstance(fields[key], (int, np.integer))
              and not isinstance(fields[key], (bool, np.bool_)) for key in keys)
              and not any(fields.get(key, 0) for key in ('child', 'shadow', 'child_zone_id', 'shadow_zone_id')),
              'Unsupported source face zone encoding')
        zone_id, first, last, zone_type, face_type = map(lambda key: int(fields[key]), keys)
        label = ALIASES.get(name, name)
        _need(label not in names and zone_id > 0 and zone_id not in zone_ids
              and first == len(faces)+1 and first <= last <= count and face_type in (0, 3, 4, 5),
              'Duplicate or invalid source face zone')
        names.add(label)
        zone_ids.add(zone_id)
        source_zones.append(dict(name=name, zone_id=zone_id, first=first, last=last,
                                 zone_type=zone_type, face_type=face_type))
        spec = SPECS.get(label)
        _need(zone_type == (spec[0] if spec else 2), f'Unsupported zone type for {name}')
        zone_regions = set()
        if spec:
            boundaries.add(label)
            _, role, bounds, expected_area = spec
            bounds = np.asarray(bounds) * 1000.
            axis = next(dim for dim in range(3) if bounds[0, dim] == bounds[1, dim])
            sign = 1 if label in ('outlet', 'solid_xmax', 'solid_zmax', 'fluid_ymax', 'fluid_zmax') else -1
            areas = []
        for face in range(first, last+1):
            ring = _integers(rings[face-1], len(rings[face-1]), 1, len(xyz), 'face ring')
            key = frozenset(ring)
            _need(len(ring) == len(key) >= 3 and (face_type in (0, 5) or len(ring) == face_type),
                  f'Face {face}: repeated or unsupported ring nodes')
            _need(key not in seen_rings, f'Face {face}: duplicate source face ring, including interface')
            seen_rings.add(key)
            first_owner, second_owner = c0[face-1], c1[face-1]
            owners = [owner for owner in (first_owner, second_owner) if owner]
            owner_regions = sorted(regions[owner-1] for owner in owners)
            expected = (['fluid', 'solid'] if label == INTERFACE else [role]) if spec else None
            _need(first_owner != second_owner and (owner_regions == expected if spec else
                  len(owner_regions) == 2 and owner_regions[0] == owner_regions[1]),
                  f'Face {face}: invalid owners for {name}')
            zone_regions.update(owner_regions)
            row = dict(ring=ring, c0=first_owner, c1=second_owner, zone_id=zone_id, zone=name, zone_type=zone_type)
            faces.append(row)
            for owner in owners:
                incident[owner].append(face)
            if 'solid' in owner_regions:
                protected.update(ring)
            if 'fluid' in owner_regions:
                fluid_nodes.update(ring)
            if label == INTERFACE:
                interface.update(ring)
            if spec:
                owner = next(owner for owner in owners if regions[owner-1] == (role or 'fluid'))
                points = _points(xyz, _outward(row, owner))
                _need(np.all(points >= bounds[0]-EPS) and np.all(points <= bounds[1]+EPS),
                      f'Face {face}: outside boundary plane or bounds for {name}')
                area = sign * float(_fan(points).sum(axis=0)[axis]) / 2.
                _need(area > EPS**2, f'Face {face}: wrong boundary face winding or zero area')
                areas.append(area)
        if spec:
            _need(math.isclose(math.fsum(areas), expected_area * 1e6, rel_tol=1e-6), f'Incomplete area for {name}')
        else:
            _need(len(zone_regions) == 1 and not interiors & zone_regions, 'Ambiguous regional interior zone')
            interiors.update(zone_regions)
    _need(len(faces) == count and boundaries == set(SPECS) and interiors == set(regions),
          'Incomplete source face zone census')
    return xyz, faces, cells, incident, source_zones, protected, fluid_nodes, interface


def _recover(xyz, faces, cells, zones, protected):
    report = _inspect_arrays(xyz / 1000., [row['ring'] for row in faces],
                             [row['c0'] for row in faces], [row['c1'] for row in faces],
                             [row['ctype'] for row in cells], [row['region'] for row in cells], zones)
    for field in ('global_errors', 'topology_errors_by_face', 'unknowns_by_face', 'node_map_counts'):
        _need(not any(report[field].values()), f'Unproved layer topology ({field}): {report[field]}')
    wedges, chains, positions, caps = set(), [], {}, {}
    for wall, evidence in report['walls'].items():
        for root in evidence['faces']:
            steps = root['chain']
            _need(len(steps) == DEPTH, 'Incomplete source wedge chain')
            wedges.update(step['cell_id'] for step in steps)
            for root_node, vertex in root['vertices'].items():
                for depth, node in enumerate(vertex['node_ids'][1:], 1):
                    _need(node not in protected, f'Layer descendant {node} touches a solid or interface node')
                    _need(positions.setdefault(node, (root_node, depth)) == (root_node, depth),
                          f'Conflicting layer path at node {node}')
            top = steps[-1]
            caps[top['cap_face_id']] = (top['cell_id'], top['next_cell_id'])
            chains.append((wall, root))
    _need(len(wedges) == report['expected_wedges'] and len(caps) == report['expected_third_caps'],
          'Inconsistent wedge or third cap census')
    return wedges, chains, positions, caps


def _rims(xyz, caps):
    edges = defaultdict(list)
    neighbors = {row['face_id']: set() for row in caps}
    for row in caps:
        for start, end in _pairs(row['ring']):
            edges[tuple(sorted((start, end)))].append((start, end, row['face_id']))
    rims = {name: {} for name in ENDS}
    for uses in edges.values():
        start, end, face = uses[0]
        if len(uses) == 2:
            second_start, second_end, neighbor = uses[1]
            _need((start, end) == (second_end, second_start), 'Third cap edge has inconsistent face winding')
            neighbors[face].add(neighbor)
            neighbors[neighbor].add(face)
        else:
            _need(len(uses) == 1, 'Third cap edge is nonmanifold')
            points = _points(xyz, [start, end])
            names = [name for name, coord in ENDS.items() if np.all(abs(points[:, 0] - coord*1000.) <= EPS)]
            _need(len(names) == 1, 'Third cap boundary is open away from a duct end')
            rim = rims[names[0]]
            _need(start not in rim, 'End rim branches')
            rim[start] = end
    _need(_connected(neighbors), 'Third caps are disconnected')
    loops = {}
    for name, rim in rims.items():
        _need(len(rim) >= 3 and Counter(rim.values()) == Counter(rim.keys()), f'{name}: unclosed edge loop')
        loop, start = [], min(rim)
        node = start
        while not loop or node != start:
            loop.append(node)
            node = rim[node]
        _need(len(loop) == len(rim), f'{name}: multiple cavity rim loops')
        loops[name] = loop
    nodes = {node for row in caps for node in row['ring']}
    _need(len(nodes) - len(edges) + len(caps) == 0, 'Third caps do not form one annulus')
    return loops


def _construct(xyz_mm, rings, c0, c1, ct, regions, zones, artifact):
    xyz, faces, cells, incident, zones, protected, fluid_nodes, interface = _source_mesh(
        xyz_mm, rings, c0, c1, ct, regions, zones)
    wedges, chains, positions, caps = _recover(xyz, faces, cells, zones, protected)
    _need(protected & fluid_nodes == interface, 'Non-interface source node shared by solid and fluid')
    plane = {node for node in protected | fluid_nodes if abs(xyz[node-1, 1]) <= EPS}
    _need(plane == interface, 'Unshared node on the interface plane')
    _need(len({tuple(xyz[node-1]) for node in interface}) == len(interface), 'Duplicate interface vertex coordinates')
    source_volumes = _volumes(xyz, faces, incident, cells)
    for name, expected in (('fluid', 4000.), ('solid', 800.)):
        _need(math.isclose(source_volumes[name]['total_mm3'], expected, rel_tol=1e-6),
              f'Unexpected source {name} signed fan volume')
    array_sha = _digest(dict(xyz_mm=xyz.tolist(), faces=faces, cells=cells, zones=zones))
    artifact = artifact or dict(format='canonical_arrays_mm.v1', sha256=array_sha)
    kept_cells = sorted(wedges | {cell for cell, row in enumerate(cells, 1) if row['region'] == 'solid'})
    kept_faces = sorted({face for cell in kept_cells for face in incident[cell]})
    kept_nodes = sorted({node for face in kept_faces for node in faces[face-1]['ring']})
    cell_map, face_map, node_map = ({source: output for output, source in enumerate(ids, 1)}
                                   for ids in (kept_cells, kept_faces, kept_nodes))
    result_xyz = xyz[np.asarray(kept_nodes)-1].copy()
    contract = fresh_height_contract()
    heights = [contract['first_height_m'] * 1000. * contract['growth_rate']**depth for depth in range(DEPTH)]
    offsets = np.cumsum([0., *heights])
    for node, (root, depth) in positions.items():
        offset = offsets[depth]
        root_xyz = xyz[root-1]
        result_xyz[node_map[node]-1] = (root_xyz[0], *(offset + (1 - 2*offset/10.) * root_xyz[1:]))

    result_faces, result_cells, result_caps = [], [cells[cell-1] for cell in kept_cells], []
    result_incident = [[] for _ in range(len(result_cells)+1)]
    for face in kept_faces:
        row = faces[face-1]
        ring = [node_map[node] for node in row['ring']]
        first, second = (cell_map.get(row[owner], 0) for owner in ('c0', 'c1'))
        flip = face in caps and not first
        if flip:
            ring = ring[::-1]
            first, second = second, first
        _need((first == cell_map[caps[face][0]] and not second) if face in caps else all(
            not row[key] or row[key] in cell_map for key in ('c0', 'c1')),
            f'Unexpected retained to removed incidence on source face {face}')
        result_faces.append(dict(row, ring=ring, c0=first, c1=second))
        for owner in (first, second):
            if owner:
                result_incident[owner].append(face_map[face])
        if face in caps:
            result_caps.append(dict(face_id=face_map[face], ring=ring, retained_cell_id=first,
                                    removed_source_core_cell_id=caps[face][1]))
        if any(node in positions for node in row['ring']):
            normals = _fan(_points(result_xyz, ring))
            normal = normals.sum(axis=0)
            original = _fan(_points(xyz, row['ring'])).sum(axis=0)
            _need(np.all(normals @ normal > 1e-12 * (normal @ normal)) and
                  (normal @ original) * (-1 if flip else 1) > 0,
                  f'Face {face}: shifted wedge face folded, reversed or degenerate')
    retained = _volumes(result_xyz, result_faces, result_incident, result_cells)
    _need(retained['solid'] == source_volumes['solid'], 'Solid signed fan volumes changed')
    rims = _rims(result_xyz, result_caps)
    result_chains = []
    for wall, root in chains:
        axis, inward = WALLS[wall]
        vertices = []
        for vertex in root['vertices'].values():
            nodes = [node_map[node] for node in vertex['node_ids']]
            achieved = inward * np.diff(_points(result_xyz, nodes)[:, axis])
            _need(np.allclose(achieved, heights, rtol=0., atol=EPS), 'Corrected vertex height differs from target')
            vertices.append(dict(node_ids=nodes, before_mm=[float(value)*1000. for value in vertex['normal_heights_m']],
                                 after_mm=achieved.tolist()))
        result_chains.append(dict(wall=wall, face_id=face_map[root['face_id']], vertices=vertices,
                                  cell_ids=[cell_map[step['cell_id']] for step in root['chain']],
                                  cap_face_ids=[face_map[step['cap_face_id']] for step in root['chain']],
                                  source_height_violations=root['height_violations']))
    block = dict(xyz_mm=result_xyz.tolist(), faces=result_faces, cells=result_cells, cell_face_ids=result_incident[1:])
    return dict(schema=SCHEMA, engineering_acceptance=False, cavity_ready=False, status='open_cavity',
                source=dict(stage='scaffold', artifact=artifact, canonical_arrays_sha256=array_sha),
                block=block, block_sha256=_digest(block),
                source_to_output={kind: {str(source): output for source, output in mapping.items()}
                                  for kind, mapping in (('node', node_map), ('face', face_map), ('cell', cell_map))},
                solid_protected_source_nodes=sorted(protected), interface_source_nodes=sorted(interface),
                removed_source_fluid_cells=sorted(set(range(1, len(cells)+1))-cell_map.keys()),
                direction='face ring normal points into c0; inner front normals point out of cavity',
                front=dict(caps=result_caps, open_rims=rims, endcap_faces=[], fill_permitted=False,
                           reason='No accepted same-source endcap construction or closed-cavity proof'),
                target_layer_heights_mm=heights, chains=result_chains,
                offline_signed_fan_volume_mm3=dict(source=source_volumes, retained=retained),
                native_mesh_quality='not_verified', native_writer='not_implemented')


def construct_shell(xyz_mm, faces, c0, c1, ct, regions, zones):
    """Recover the source chains from 1-based arrays and construct an open shell."""
    return _construct(xyz_mm, faces, c0, c1, ct, regions, zones, None)


def construct_from_hdf(path):
    """Construct from a byte-verified private V221 Meshing snapshot."""
    from am0402_interface import _load, _snapshot

    source = {}
    with _snapshot(path, source) as image:
        # Run the shared topology and face-thread checks on the exact source
        # snapshot that feeds shell recovery.
        mesh = _load(image, source)
        with h5py.File(image, 'r') as handle:
            xyz_mm = _coords(handle['meshes/1/nodes/coords'], len(mesh.xyz))
        artifact = dict(source['source'], format='fluent_v221_meshing_hdf_mm')
        return _construct(xyz_mm, mesh.faces, mesh.c0, mesh.c1, mesh.ct, mesh.regions, mesh.zones, artifact)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('scaffold', type=Path)
    parser.add_argument('--out', required=True, type=Path, help='Exclusive path for the replayable JSON block')
    args = parser.parse_args(argv)
    try:
        record = construct_from_hdf(args.scaffold)
        with args.out.open('x', encoding='utf-8') as stream:
            json.dump(record, stream, allow_nan=False, separators=(',', ':'))
            stream.write('\n')
    except (OSError, ValueError, KeyError, TypeError, IndexError, OverflowError, RuntimeError) as exc:
        parser.error(str(exc))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
