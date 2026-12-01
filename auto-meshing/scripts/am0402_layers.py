"""Read-only AM-04-02 layer evidence for native Fluent V221 Meshing HDF5."""
import argparse
import json
import shutil
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

import h5py
import numpy as np

import am0402_scaffold as scaffold
from am04_geometry import LAYERS as DEPTH, fresh_height_contract
from am04_inspect import _check_layer_node_maps
from inspect_boundary_layers import (_height_contract_result, _normal,
                                     _prism_step_details, _stats)
from inspect_cht_mesh import ALIASES, INTERFACE, SPECS, _cell_types, inspect_cht_mesh
from inspect_fluent_mesh import UnsupportedMesh, _coords, _sections, _text, _zone_table

WALLS = {INTERFACE: (1, 1), 'fluid_ymax': (1, -1),
         'fluid_zmin': (2, 1), 'fluid_zmax': (2, -1)}
ENDS = {'inlet': 0., 'outlet': .04}
LIMIT = np.array([.04, .01, .01])
EPS = 1e-8
STATES = ('passed', 'failed', 'needs_review')

def _require(ok, reason):
    if not ok:
        raise UnsupportedMesh(reason)

def _edges(ring):
    return [tuple(sorted((u, v))) for u, v in zip(ring, ring[1:] + ring[:1])]

def _inspect_arrays(xyz, faces, c0, c1, ct, regions, zones):
    """Trace the validated file's 1-based rings, owners, and zone spans in SI."""
    contract = fresh_height_contract()
    xyz, c0, c1, ct = map(np.asarray, (xyz, c0, c1, ct))
    nf, nc = len(faces), len(regions)
    _require(xyz.shape == (len(xyz), 3) and np.isfinite(xyz).all()
             and (xyz >= np.array([0, -.002, 0]) - EPS).all() and (xyz <= LIMIT + EPS).all(),
             'Invalid or out-of-bounds coordinates')
    _require(set(regions) == {'fluid', 'solid'}
             and all(a.shape == (nf,) and ((0 <= a) & (a <= nc)).all() for a in (c0, c1)),
             'Invalid owner or cell region arrays')
    _require(all(len(ring) >= 3 and min(ring) >= 1 and max(ring) <= len(xyz) for ring in faces),
             'Invalid source node IDs')
    xyz = np.vstack((np.zeros((1, 3)), xyz))
    faces = [[]] + [list(map(int, ring)) for ring in faces]
    region, owners, cell_faces = [None, *regions], [()], [[] for _ in range(nc + 1)]
    names, types, spans = [None] * (nf + 1), [None] * (nf + 1), {}
    for z in zones:
        name = ALIASES.get(z['name'], z['name'])
        lo, hi, typ = z['first'], z['last'], z['zone_type']
        names[lo:hi+1], types[lo:hi+1] = [name] * (hi-lo+1), [typ] * (hi-lo+1)
        spans.setdefault(name, []).extend(range(lo, hi+1))
    rings, end_edges, errors = defaultdict(list), defaultdict(set), Counter()
    roots, root_edges, layers, exits, node_paths = {}, defaultdict(list), defaultdict(list), defaultdict(list), defaultdict(list)
    for f, (a, b) in enumerate(zip(c0, c1), 1):
        owners.append(tuple(int(c) for c in (a, b) if c))
        for c in set(owners[f]):
            cell_faces[c].append(f)
        rings[tuple(sorted(faces[f]))].append(f)
        if names[f] in ENDS:
            for e in _edges(faces[f]):
                end_edges[names[f], e].add(f)
    duplicates = {f for group in rings.values() if len(group) > 1 for f in group}
    if duplicates:
        errors['duplicate_source_face_rings'] = len(duplicates)

    def good_ring(f):
        r = faces[f]
        return f not in duplicates and len(set(r)) == len(r) and np.linalg.norm(_normal(xyz[r])) > 1e-20

    def other(f, c):
        a = owners[f]
        return next((v for v in a if v != c), 0) if len(a) == 2 and c in a else 0

    def wedge_faces(base, cell):
        cf = cell_faces[cell]
        return (len(cf) == 5 and base in cf and len(faces[base]) == 3
                and len(set().union(*(set(faces[f]) for f in cf))) == 6
                and all(good_ring(f) for f in cf))

    for name, (axis, sign) in WALLS.items():
        for f in spans.get(name, ()):
            ring = faces[f]
            area = float(np.linalg.norm(_normal(xyz[ring])))
            bad, unknown, steps, sides = set(), set(), [], []
            seq = {v: [v] for v in ring}
            heights = {v: [] for v in ring}
            roots[f] = dict(area_m2=area, bad=bad, unknown=unknown, steps=steps,
                            sides=sides, sequences=seq, heights=heights)
            edges = _edges(ring)
            for e in set(edges):
                root_edges[e].append(f)
            if (len(ring) != 3 or not good_ring(f) or types[f] != SPECS[name][0]
                    or not np.all(abs(xyz[ring, axis] - (0 if sign > 0 else LIMIT[axis])) <= EPS)):
                bad.add('invalid_wall_triangle')
            fluid = [c for c in owners[f] if region[c] == 'fluid']
            expected = ['fluid', 'solid'] if name == INTERFACE else ['fluid']
            if sorted(region[c] for c in owners[f]) != expected:
                bad.add('invalid_wall_owners')
            if not bad:
                cell, base, seen = fluid[0], f, set()
                for depth in range(DEPTH):
                    if cell in seen:
                        bad.add('cycle_in_layer_stack')
                        break
                    if ct[cell-1] != 6:
                        unknown.add('expected_encoded_fluid_wedge')
                        break
                    cf = cell_faces[cell]
                    if not wedge_faces(base, cell):
                        unknown.add('unresolved_wedge_faces')
                        break
                    cap, _, reason, mapping = _prism_step_details(base, cf, faces, xyz, axis, sign)
                    if reason:
                        unknown.add(reason)
                        break
                    mapped = [mapping[v][0] for v in faces[base]]
                    if (np.any(xyz[mapped] < -EPS)
                            or _normal(xyz[mapped])[axis] * _normal(xyz[faces[base]])[axis] <= 0):
                        bad.add('invalid_fluid_cap_geometry')
                        break
                    side_by_ring = {frozenset(faces[s]): s for s in cf if s not in (base, cap)}
                    sides.append({(u, v): side_by_ring[frozenset((seq[u][-1], seq[v][-1],
                                  mapping[seq[u][-1]][0], mapping[seq[v][-1]][0]))] for u, v in edges})
                    for v in seq:
                        dst, h = mapping[seq[v][-1]]
                        seq[v].append(dst)
                        heights[v].append(h)
                    layers[cell].append(f)
                    seen.add(cell)
                    nxt = other(cap, cell)
                    steps.append(dict(cell_id=cell, base_face_id=base, cap_face_id=cap,
                                      side_face_ids=sorted(sides[-1].values()), next_cell_id=nxt or None))
                    if types[cap] != 2 or region[nxt] != 'fluid':
                        bad.add('cap_not_shared_with_fluid_interior')
                        break
                    if depth == DEPTH - 1:
                        exits[cap].append((f, nxt))
                    cell, base = nxt, cap
            status, violations = _height_contract_result(heights, len(steps), DEPTH, contract)
            roots[f]['height_violations'] = violations
            if status != 'satisfied':
                (bad if status == 'violated' else unknown).add('height_contract_' + status)
            for v, path in seq.items():
                node_paths[v].append((f, path))

    def flag(fs, reason, field='bad'):
        for f in fs:
            roots[f][field].add(reason)

    for group in layers.values():
        if len(group) != 1:
            flag(group, 'wedge_reused')
    for group in exits.values():
        if len(group) != 1:
            flag((f for f, _ in group), 'third_cap_reused')
        for f, c in group:
            if c in layers:
                flag([f, *layers[c]], 'third_cap_owner_in_layer')

    def end_face(f, name, cell):
        return (names[f] == name and types[f] == SPECS[name][0] and owners[f] == (cell,)
                and good_ring(f) and np.all(abs(xyz[faces[f], 0] - ENDS[name]) <= EPS))

    core_cells = {c for c in range(1, nc + 1) if region[c] == 'fluid'} - layers.keys()
    def end_fan(edge, base, cell, end):
        seen = set()
        while cell in core_cells and cell not in seen:
            seen.add(cell)
            incident = {f for f in cell_faces[cell] if edge in _edges(faces[f])}
            if base not in incident or len(incident) != 2:
                return False
            face, = incident - {base}
            if face == end:
                return True
            if types[face] != 2 or not good_ring(face):
                return False
            cell, base = other(face, cell), face
        return False

    # Core wedges can be legitimate. An extra course requires a further inward
    # mapped prism and shared quadrilateral faces across adjacent root stacks.
    continuations = {}
    for base, group in exits.items():
        for f, cell in group:
            if cell not in core_cells or not wedge_faces(base, cell):
                continue
            axis, sign = WALLS[names[f]]
            top, _, reason, mapping = _prism_step_details(base, cell_faces[cell], faces, xyz, axis, sign)
            if reason:
                continue
            dst = {v: mapping[path[-1]][0] for v, path in roots[f]['sequences'].items()}
            side_by_ring = {frozenset(faces[s]): s for s in cell_faces[cell] if s not in (base, top)}
            continuations[f] = (cell, top, dst, side_by_ring)

    for f, (cell, top, dst, side_by_ring) in continuations.items():
        def shared(edge):
            a, b = edge
            seq = roots[f]['sequences']
            side = side_by_ring[frozenset((seq[a][-1], seq[b][-1], dst[a], dst[b]))]
            adjacent = root_edges[edge]
            if len(adjacent) == 1:
                return names[side] in ENDS and end_face(side, names[side], cell)
            if len(adjacent) != 2 or types[side] != 2:
                return False
            neighbor = adjacent[1] if adjacent[0] == f else adjacent[0]
            if neighbor not in continuations:
                return False
            c, _, mapped, neighbor_sides = continuations[neighbor]
            seq_other = roots[neighbor]['sequences']
            key = frozenset((seq_other[a][-1], seq_other[b][-1], mapped[a], mapped[b]))
            return (c != cell and set(owners[side]) == {cell, c} and neighbor_sides.get(key) == side
                    and all(seq[v][-1] == seq_other[v][-1] and dst[v] == mapped[v] for v in edge))

        if (types[top] == 2 and other(top, cell) in core_cells
                and all(shared(edge) for edge in _edges(faces[f]))):
            flag([f], 'fourth_layer_continuation')
        else:
            flag([f], 'ambiguous_prism_after_third_layer', 'unknown')

    if len(exits) == len(roots) and core_cells:
        pending, seen = [min(core_cells)], set()
        while pending:
            c = pending.pop()
            if c not in seen:
                seen.add(c)
                neighbors = (other(f, c) for f in cell_faces[c] if types[f] == 2)
                pending.extend(n for n in neighbors if n in core_cells and n not in seen)
        if core_cells != seen:
            errors['disconnected_remaining_fluid_core'] = len(core_cells - seen)
    perimeter = defaultdict(list)
    for e, fs in root_edges.items():
        u, v = e
        p = xyz[list(e)]
        by_wall = defaultdict(list)
        for f in fs:
            by_wall[names[f]].append(f)
        for name, group in by_wall.items():
            axis = WALLS[name][0]
            if len(group) == 1:
                borders = [(j, end) for j in range(3) if j != axis for end in (0., LIMIT[j])
                           if np.all(abs(p[:, j] - end) <= EPS)]
                if len(borders) != 1:
                    flag(group, 'outer_edge_off_rectangle')
                else:
                    j, end = borders[0]
                    lo, hi = sorted(p[:, 3-axis-j])
                    perimeter[name, j, end].append((float(lo), float(hi), group[0]))
            elif len(group) == 2 and all(len(faces[f]) == 3 and len(set(faces[f])) == 3 for f in group):
                signs = [np.cross(xyz[v]-xyz[u], xyz[next(w for w in faces[f] if w not in e)]-xyz[u])[axis]
                         for f in group]
                if signs[0] * signs[1] >= 0:
                    flag(group, 'overlapping_wall_neighbors')
            else:
                flag(group, 'nonmanifold_wall_edge')
        if len(fs) == 2:
            for d in range(DEPTH):
                pair = [(roots[f]['sides'][d][e], roots[f]['steps'][d]['cell_id'])
                        for f in fs if len(roots[f]['steps']) > d]
                if any(types[s] != 2 or sorted(region[c] for c in owners[s]) != ['fluid', 'fluid']
                       or len(set(owners[s])) != 2 for s, _ in pair):
                    flag(fs, 'invalid_interior_layer_side')
                if len(pair) != 2:
                    flag(fs, 'unresolved_shared_side', 'unknown')
                elif pair[0][0] != pair[1][0] or set(owners[pair[0][0]]) != {c for _, c in pair}:
                    flag(fs, 'shared_side_id_or_owners_disagree')
        elif len(fs) == 1:
            f = fs[0]
            ends = [name for name, x in ENDS.items() if np.all(abs(p[:, 0] - x) <= EPS)]
            if len(ends) != 1:
                flag(fs, 'unpaired_root_edge_not_at_end')
                continue
            name, r, prev = ends[0], roots[f], set()
            seq = r['sequences']
            for d, step in enumerate(r['steps']):
                s = r['sides'][d][e]
                low = tuple(sorted((seq[u][d], seq[v][d])))
                if not end_face(s, name, step['cell_id']) or end_edges[name, low] != prev | {s}:
                    flag(fs, 'invalid_end_quad_or_end_seam')
                prev = {s}
            if len(r['steps']) == DEPTH:
                high = tuple(sorted((seq[u][DEPTH], seq[v][DEPTH])))
                neighbors = end_edges[name, high] - prev
                core = r['steps'][-1]['next_cell_id']
                cap = r['steps'][-1]['cap_face_id']
                if len(neighbors) != 1 or not all(
                        len(owners[s]) == 1 and owners[s][0] in core_cells and end_face(s, name, owners[s][0])
                        and end_fan(high, cap, core, s) for s in neighbors):
                    flag(fs, 'third_cap_not_joined_to_core_end')
        else:
            flag(fs, 'nonmanifold_root_edge')

    descendants, sequences, map_counts = defaultdict(set), {}, Counter()
    for v, entries in node_paths.items():
        longest = max((p for _, p in entries), key=len)
        sequences[v] = longest
        if any(p != longest[:len(p)] for _, p in entries):
            flag((f for f, _ in entries), 'inconsistent_shared_node_path')
        for f, p in entries:
            for d, w in enumerate(p):
                descendants[w].add((v, d, f))
    for entries in descendants.values():
        if len({(v, d) for v, d, _ in entries}) > 1:
            flag((f for _, _, f in entries), 'nonunique_layer_node_position')
    _check_layer_node_maps(sequences, DEPTH, map_counts)

    walls, topology, unresolved = {}, Counter(), Counter()
    for name, (axis, _) in WALLS.items():
        fs = spans.get(name, ())
        want_area = SPECS[name][3]
        area = sum(roots[f]['area_m2'] for f in fs)
        if not fs or not np.isclose(area, want_area, rtol=1e-6, atol=0):
            errors['wall_count_or_area_incomplete'] += 1
            flag(fs, 'wall_count_or_area_incomplete')
        for j in (k for k in range(3) if k != axis):
            for end in (0., LIMIT[j]):
                intervals = sorted(perimeter[name, j, end])
                cursor = 0.
                for lo, hi, f in intervals:
                    if abs(lo-cursor) > EPS or hi-lo <= EPS:
                        flag([f], 'rectangle_boundary_gap_or_overlap')
                    cursor = hi
                if not intervals or abs(cursor-LIMIT[3-axis-j]) > EPS:
                    errors['incomplete_rectangle_boundary'] += 1
                    flag(fs, 'incomplete_rectangle_boundary')
        counts, areas = dict.fromkeys(STATES, 0), dict.fromkeys(STATES, 0.)
        paths, records = [], []
        for f in fs:
            r = roots[f]
            status = 'failed' if r['bad'] else 'needs_review' if r['unknown'] else 'passed'
            counts[status] += 1
            areas[status] += r['area_m2']
            topology.update(r['bad'] - {'height_contract_violated'})
            unresolved.update(r['unknown'])
            vertices = {}
            for v, h in r['heights'].items():
                paths.append(h)
                vertices[v] = dict(node_ids=r['sequences'][v], normal_heights_m=h,
                                   growth=[b/a for a, b in zip(h, h[1:])],
                                   total_height_m=sum(h) if len(h) == DEPTH else None)
            records.append(dict(face_id=f, status=status, area_m2=r['area_m2'], chain=r['steps'],
                                errors=sorted(r['bad']), unknowns=sorted(r['unknown']),
                                height_violations=r['height_violations'], vertices=vertices))
        walls[name] = dict(face_count=len(fs), area_m2=area, expected_area_m2=want_area,
                           counts_by_status=counts, area_m2_by_status=areas, faces=records,
                           vertex_heights_m=[_stats([p[i] for p in paths if len(p) > i]) for i in range(DEPTH)],
                           vertex_growth=[_stats([p[i]/p[i-1] for p in paths if len(p) > i]) for i in range(1, DEPTH)],
                           vertex_total_m=_stats([sum(p) for p in paths if len(p) == DEPTH]))
    status = ('failed' if errors or any(w['counts_by_status']['failed'] for w in walls.values())
              else 'needs_review' if unresolved or map_counts else 'passed')
    return dict(status=status, strict_pass=status == 'passed', height_contract=contract,
                walls=walls, topology_errors_by_face=dict(topology), unknowns_by_face=dict(unresolved),
                global_errors=dict(errors), node_map_counts=dict(map_counts),
                recovered_wedges=len(layers), recovered_third_caps=len(exits),
                expected_wedges=DEPTH * len(roots), expected_third_caps=len(roots))

def _read_native_arrays(path):
    with h5py.File(path, 'r') as h:
        def check_link(_, link):
            _require(isinstance(link, h5py.HardLink), 'Unsupported HDF5 link')

        def check_dataset(_, obj):
            if isinstance(obj, h5py.Dataset):
                _require(not obj.is_virtual and not obj.external, 'Unbound HDF5 dataset storage')

        _require(callable(getattr(h, 'visititems_links', None)),
                 'h5py lacks visititems_links; version 3.11 or newer is required')
        h.visititems_links(check_link)
        h.visititems(check_dataset)
        m = h['meshes/1']
        z = m['faces/zoneTopology']
        _require(not np.any(z['shadowZoneId'][:]) and 'shadow' not in _text(z['name']).lower(),
                 'Shadow schema unsupported: a physical shared wall is required')
        unit = m.attrs['units']
        _require((unit.decode() if isinstance(unit, bytes) else str(unit)) == 'mm',
                 'Scope is native mm only; no matching native SI producer manifest was validated')
        cht = inspect_cht_mesh(path)
        _require(cht['checks']['scale_and_units'], 'Expected explicit mm-to-m scaling of 0.001')
        _require({(row['name'], row['type']) for row in cht['cell_regions']}
                 == {('fluid', 'fluid'), ('solid', 'solid')}, 'Expected exact fluid and solid name/type pairs')
        nn, nf, nc = (cht['counts'][k] for k in ('nodes', 'faces', 'cells'))
        regions = [None] * nc
        for row in cht['cell_regions']:
            lo, hi = row['first'], row['last']
            regions[lo-1:hi] = [row['type']] * (hi-lo+1)
        counts, ids = _sections(m['faces/nodes'], nf, 'nodes')
        faces = np.split(ids, np.cumsum(counts)[:-1])
        return cht, (_coords(m['nodes/coords'], nn) * cht['units']['meshing_to_solver_scale'], faces,
                     *(_sections(m['faces/' + k], nf, 'array') for k in ('c0', 'c1')),
                     _cell_types(m['cells/ctype'], nc), regions, _zone_table(z, nf))

def inspect_layers(path, cad_path, cad_report):
    cad = scaffold.source(cad_path)
    gate, observation, script = scaffold.load_gate(cad, cad_report)
    mesh = scaffold.source(Path(path).absolute())
    record = dict(schema='am0402.layers.v1', source=mesh, cad=cad, cad_gate=gate,
                  cad_observation=observation, cad_script=script,
                  independent_stages=dict(same_run_lineage='not_assessed',
                                          quality='not_assessed', native_solver='not_assessed'))
    try:
        with tempfile.TemporaryDirectory(prefix='am0402-layer-read-') as folder:
            snapshot = Path(folder) / 'mesh.msh.h5'
            with Path(mesh['path']).open('rb') as original, snapshot.open('xb') as copy:
                shutil.copyfileobj(original, copy)
            image = scaffold.source(snapshot)
            _require(all(image[k] == mesh[k] for k in ('bytes', 'sha256')),
                     'Private snapshot does not match original mesh identity')
            cht, arrays = _read_native_arrays(snapshot)
            _require(scaffold.same_source(cht['source'], image), 'Structural inspection input changed')
            scaffold.unchanged(image)
            record['read_image'] = {k: image[k] for k in ('bytes', 'sha256')}
        record.update(native_cht_checks=cht['checks'], units=cht['units'])
        record.update(_inspect_arrays(*arrays))
    except (OSError, ValueError, KeyError, TypeError, IndexError, OverflowError) as exc:
        record.update(status='needs_review', strict_pass=False, scope_reason=str(exc))
    if not all(record.get('native_cht_checks', {}).values()):
        record.update(status='failed', strict_pass=False)
    for ref in (cad, gate, observation, script, mesh):
        scaffold.unchanged(ref)
    return record

def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mesh')
    for key in ('cad', 'cad-report', 'out'):
        p.add_argument('--' + key, required=True)
    args = p.parse_args(argv)
    if not all(Path(s).is_absolute() for s in (args.cad, args.cad_report)):
        p.error('--cad and --cad-report must be absolute paths')
    try:
        record = inspect_layers(args.mesh, args.cad, args.cad_report)
        text = json.dumps(record, indent=2, sort_keys=True, allow_nan=False) + '\n'
        with Path(args.out).open('x', encoding='utf-8') as stream:
            stream.write(text)
    except (OSError, ValueError, KeyError, RuntimeError) as exc:
        p.error(str(exc))
    return {'passed': 0, 'failed': 1, 'needs_review': 2}[record['status']]

if __name__ == '__main__':
    raise SystemExit(main())
