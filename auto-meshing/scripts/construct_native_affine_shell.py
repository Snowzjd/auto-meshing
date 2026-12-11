#!/usr/bin/env python3
"""Construct an unqualified affine shell from the native V221 duct mesh."""
import argparse
from collections import Counter, defaultdict
from math import fsum
import re

import h5py
import numpy as np
from shapely.geometry import Polygon, box
from shapely.ops import unary_union

from inspect_fluent_mesh import _coords, _scalar, _sections, _zone_table
import repair_native_duct_offsets as r
import run_v221_native_layer_benchmark as n

require = r.require
DEPTHS = (.100, .220, .364)
EPS = 128 * np.finfo(float).eps
ENDS = {'inlet': (0., 10, 'velocity-inlet'), 'outlet': (40., 5, 'pressure-outlet')}
ZONES = {w: (3, 'wall') for w in r.WALLS}
ZONES.update({'interior': (2, 'interior'), 'prism-cap': (3, 'wall')})
for _name, (_, _bc, _kind) in ENDS.items():
    ZONES[_name + '-quad:1'] = ZONES[_name] = (_bc, _kind)


def affine(p, d):
    q = np.array(p, dtype=np.float64, copy=True)
    q[..., 1:] = d + (1 - 2 * d / 10) * q[..., 1:]
    return q


def cad_surface(path):
    with h5py.File(path, 'r') as f:
        m, nv, nf, nc, _ = n.hdf_header(f, None, surface_only=True)
        require(nc == 0, 'Expected a CAD surface')
        xyz = np.asarray(_coords(m['nodes/coords'], nv), dtype=np.float64)
        require(xyz.shape == (nv, 3) and np.isfinite(xyz).all(), 'Invalid CAD coordinates')
        table = m['faces/zoneTopology']
        zones = _zone_table(table, nf)
        require(len(zones) == _scalar(table.attrs, 'nZones'), 'Incomplete CAD zone table')
        active = [z for z in zones if z['name'] in (*r.WALLS, *ENDS)]
        require(len(active) == 6 and len({z['name'] for z in active}) == 6
                and len({z['zone_id'] for z in active}) == 6, 'Missing or ambiguous active CAD zones')
        faces = []
        for counts, ids in n.raw_sections(m['faces/nodes'], nf, 'nodes'):
            nn, vv = counts[:].astype(np.int64), ids[:].astype(np.int64)
            require(np.all(nn >= 3) and nn.sum() == len(vv)
                    and np.all((vv >= 1) & (vv <= nv)), 'Invalid CAD face-node section')
            faces.extend(tuple(v) for v in np.split(vv - 1, nn.cumsum()[:-1]))
        require(len(faces) == nf, 'Incomplete CAD face connectivity')
    by_name, seen = {}, set()
    for z in active:
        lo, hi = int(z['first']), int(z['last'])
        require(1 <= lo <= hi <= nf, 'Invalid active CAD zone range')
        rows = [(i, faces[i - 1]) for i in range(lo, hi + 1)]
        require(all(len(v) == len(set(v)) == 3 and i not in seen for i, v in rows),
                'Active CAD zones must be disjoint and triangular')
        seen.update(range(lo, hi + 1))
        by_name[z['name']] = rows
    return xyz, by_name


def recover(faces, cells, a, b, boundary, bases, types):
    roots = {f for ids in bases.values() for f in ids}
    require(len(roots) == 15140 and all(len(faces[f]) == 3 and a[f] >= 0 > b[f] for f in roots),
            'Expected 15,140 native triangular C0 wall faces')
    fronts, count = r.trace(faces, cells, a, b, boundary, bases, types, {})
    require(count == 45420, 'Incomplete native wedge block')
    layers, block, caps = [{}, {}, {}], set(), set()
    for name, ids in bases.items():
        for i, root in enumerate(ids):
            curr, base = dict(zip(faces[root], faces[root])), root
            for k, layer in enumerate(layers):
                cap, cell = fronts[k][name][i]
                actual, pairs = r.topology_step(base, cells[cell], faces)
                require(cap == actual and cell not in block, 'Native trace replay disagrees')
                block.add(cell)
                curr = {u: pairs[v] for u, v in curr.items()}
                require(all(layer.setdefault(u, v) == v for u, v in curr.items()),
                        'Conflicting shared wall lineage')
                base = cap
            caps.add(base)
    used = wall = {v for f in roots for v in faces[f]}
    for layer in layers:
        v = set(layer.values())
        require(set(layer) == wall and len(v) == len(wall) and not used & v,
                'Lineage is not a disjoint bijection at each depth')
        used = used | v
    require(len(block) == count and len(caps) == len(roots), 'Incomplete native ancestry')
    return fronts, layers, sorted(block), caps, sorted(used), wall


def closed(faces, cavity=False):
    edges = defaultdict(list)
    for i, v in enumerate(faces):
        for u, w in r.edges(v):
            edges[min(u, w), max(u, w)].append((i, u < w))
    require(edges and all(len(e) == 2 and e[0][1] != e[1][1] for e in edges.values()),
            'Open, nonmanifold or inconsistently wound face shell')
    if cavity:
        adj = [[] for _ in faces]
        for ((i, _), (j, _)) in edges.values():
            adj[i].append(j)
            adj[j].append(i)
        reached, seen = [0], {0}
        for i in reached:
            for j in adj[i]:
                if j not in seen:
                    seen.add(j)
                    reached.append(j)
        require(len(seen) == len(faces) and len({v for f in faces for v in f}) - len(edges)
                + len(faces) == 2, 'Expected one closed genus-zero core boundary')


def check_prisms(p, before, groups, count):
    by_cell = [[] for _ in range(count)]
    signed, scale = np.zeros(count), np.zeros(count)
    for size in (3, 4):
        rows = [(v, a, b) for group in groups.values() for v, a, b, fid, _ in group
                if fid and len(v) == size]
        ids = np.asarray([v for v, _, _ in rows], dtype=np.int64)
        a, b = np.asarray([(a, b) for _, a, b in rows], dtype=np.int64).T
        q, ref = p[ids], before[ids]
        fan = np.cross(q[:, 1:-1] - q[:, :1], q[:, 2:] - q[:, :1])
        area = fan.sum(axis=1)
        old = np.cross(ref[:, 1:-1] - ref[:, :1], ref[:, 2:] - ref[:, :1]).sum(axis=1)
        e2 = ((np.roll(q, -1, axis=1) - q) ** 2).sum(axis=2)
        norm = np.linalg.norm(area, axis=1)
        require(np.all(e2 > 0) and np.all(norm > EPS * e2.sum(axis=1))
                and np.all(np.einsum('nij,nj->ni', fan, area) > EPS * norm[:, None] ** 2)
                and np.all(np.einsum('ij,ij->i', area, old) > 0), 'Degenerate or reversed prism face')
        flux = np.einsum('ij,ij->i', area, q[:, 0] - r.BOX / 2)
        for ii, sense in ((a, -1), (b, 1)):
            keep = ii > 0
            signed += np.bincount(ii[keep] - 1, sense * flux[keep], minlength=count)
            scale += np.bincount(ii[keep] - 1, abs(flux[keep]), minlength=count)
        for v, c0, c1 in rows:
            by_cell[c0 - 1].append(v)
            if c1:
                by_cell[c1 - 1].append(v[::-1])
    require(np.all(signed > EPS * scale), 'Nonpositive or unresolved inward-C0 fan volume')
    for v in by_cell:
        require(sorted(map(len, v)) == [3, 3, 4, 4, 4]
                and len({u for f in v for u in f}) == 6, 'Invalid retained wedge incidence')
        closed(v)
    return float(signed.min() / 6)


def check_ends(p, groups):
    rectangle = box(0., 0., 10., 10.)
    for name, (x, _, _) in ENDS.items():
        polys = []
        for suffix in ('-quad:1', ''):
            for ids, *_ in groups[name + suffix]:
                q = p[list(ids)]
                require(np.all(q[:, 0] == x), f'Nonplanar {name} face')
                normal = r.face_vectors(q).sum(axis=0)[0]
                require(normal * (1 if (x == 0) == bool(suffix) else -1) > 0,
                        f'Wrong {name} ring or CAD patch winding')
                poly = Polygon(q[:, 1:])
                require(poly.is_valid and poly.area > 0 and rectangle.covers(poly), f'Invalid {name} polygon')
                polys.append(poly)
        union = unary_union(polys)
        require(union.equals(rectangle) and abs(fsum(poly.area for poly in polys) - union.area)
                <= EPS * rectangle.area, f'{name} has overlap, a gap or a hole')


def write_ascii(path, metres, groups, count):
    nf = sum(map(len, groups.values()))
    tmp = path.with_suffix('.tmp')
    with tmp.open('x', encoding='ascii', newline='\n') as f:
        f.write(f'(0 "Unqualified native affine prism shell; metres")\n(2 3)\n'
                f'(10 (0 1 {len(metres):x} 0 3))\n(10 (1 1 {len(metres):x} 1 3)(\n')
        np.savetxt(f, metres, fmt='%.17g')
        f.write(f'))\n(12 (0 1 {count:x} 0))\n(12 (2 1 {count:x} 1 6))\n(13 (0 1 {nf:x} 0))\n')
        first = 1
        for zid, (name, rows) in enumerate(groups.items(), 3):
            last = first + len(rows) - 1
            f.write(f'(13 ({zid:x} {first:x} {last:x} {ZONES[name][0]:x} 0)(\n')
            for v, a, b, _, _ in rows:
                f.write(' '.join(format(i, 'x') for i in (len(v), *(u + 1 for u in v), a, b)) + '\n')
            f.write('))\n')
            first = last + 1
        f.write('(45 (2 fluid prism-cells-1)())\n')
        for zid, name in enumerate(groups, 3):
            f.write(f'(45 ({zid} {ZONES[name][1]} {name})())\n')
    tmp.replace(path)


def construct(src, surface, out):
    r.coverage(n, n.inspect_shell(surface, True), n.inspect_shell(src, False))
    cad, cad_faces = cad_surface(surface)
    with h5py.File(src, 'r') as f:
        xyz, _, faces, cells, a, b, boundary, bases, types = r.load_mesh(n, f)
    fronts, layers, block, caps, nodes, wall = recover(faces, cells, a, b, boundary, bases, types)
    by_xyz = {tuple(xyz[u]): u for u in wall}
    require(len(by_xyz) == len(wall), 'Ambiguous exact native wall coordinate')
    names = {f: name for name, ids in bases.items() for f in ids}
    for name, ids in bases.items():
        axis, sign = r.WALLS[name]
        plane = 0. if sign > 0 else 10.
        require(all(np.all(xyz[faces[f], axis] == plane)
                    and sign * r.face_vectors(xyz[faces[f]])[0, axis] > 0 for f in ids),
                f'Invalid source wall plane or inward C0 winding: {name}')
        expected = Counter(tuple(sorted(faces[f])) for f in ids)
        actual = Counter(tuple(sorted(by_xyz[tuple(cad[u])] for u in v)) for _, v in cad_faces[name])
        require(actual == expected, f'Exact CAD wall triangle multiset differs: {name}')
    after = xyz.copy()
    node_id = {u: i for i, u in enumerate(nodes)}
    lineage = []
    for k, (d, layer) in enumerate(zip(DEPTHS, layers), 1):
        for u, v in sorted(layer.items()):
            after[v] = affine(xyz[u], d)
            lineage.append((u + 1, k, v + 1, node_id[v] + 1))
    r.check_fronts(after, faces, a, fronts, -1)
    cm = np.zeros(len(cells) + 1, dtype=np.int64)  # index -1 is the absent-owner sentinel
    cm[block] = np.arange(1, len(block) + 1)
    groups = {name: [] for name in ZONES}
    end_at = {x: name for name, (x, _, _) in ENDS.items()}
    for f in sorted({f for c in block for f in cells[c]}):
        c0, c1 = int(cm[a[f]]), int(cm[b[f]])
        v = tuple(node_id[u] for u in faces[f])
        if not c0:
            v, c0, c1 = v[::-1], c1, c0
        require(c0 and c0 != c1, 'Invalid retained face owners')
        if f in names:
            name = names[f]
            require(not c1 and cm[a[f]] == c0, 'Source wall adjacency changed')
        elif f in caps:
            name = 'prism-cap'
            require(not c1 and min(a[f], b[f]) >= 0 and f not in boundary and len(v) == 3,
                    'Third cap does not separate the prism block from a discarded core cell')
        elif c1:
            name = 'interior'
            require(f not in boundary, 'Boundary face has two retained owners')
        else:
            axis, x = boundary.get(f, (-1, None))
            require(axis == 0 and x in end_at and len(v) == 4, 'Unexpected exposed prism face')
            name = end_at[x] + '-quad:1'
        groups[name].append((v, c0, c1, f + 1, 0))
    points, cad_map = list(after[nodes]), {}
    for name, (x, _, _) in ENDS.items():
        for fid, v in cad_faces[name]:
            for u in v:
                q = cad[u]
                require(q[0] == x and np.all((q[1:] >= 0) & (q[1:] <= 10)), f'CAD {name} node off end plane')
                if u not in cad_map:
                    target = affine(q, DEPTHS[-1])
                    if np.any((q[1:] == 0) | (q[1:] == 10)):
                        j = node_id[layers[-1][by_xyz[tuple(q)]]]
                        require(np.array_equal(points[j], target), 'Exact affine end rim mismatch')
                    else:
                        j = len(points)
                        points.append(target)
                    cad_map[u] = j
            groups[name].append((tuple(cad_map[u] for u in v), 0, 0, 0, fid))
    p = np.asarray(points)
    rows = [row for group in groups.values() for row in group]
    require(all(groups.values()) and len({tuple(sorted(v)) for v, *_ in rows}) == len(rows),
            'Empty face zone or duplicate face')
    require(np.isfinite(p).all() and np.array_equal(p.min(axis=0), np.zeros(3))
            and np.array_equal(p.max(axis=0), r.BOX), 'Incorrect affine shell extents in mm')
    closed([row[0] for name in ('prism-cap', *ENDS) for row in groups[name]], cavity=True)
    check_ends(p, groups)
    minimum = check_prisms(p, xyz[nodes], groups, len(block))
    metres = p * .001
    require(np.array_equal(metres.max(axis=0), [.04, .01, .01])
            and len({tuple(q) for q in metres}) == len(p), 'Invalid SI transfer or coincident nodes')
    ancestry = np.asarray(lineage, dtype=np.int64)
    np.savez_compressed(out / 'lineage.npz', source_cell_id=np.asarray(block) + 1,
                        new_cell_id=cm[block], source_node_id=np.asarray(nodes) + 1,
                        new_node_id=np.arange(1, len(nodes) + 1), origin_wall_node_id=ancestry[:, 0],
                        layer=ancestry[:, 1], descendant_source_node_id=ancestry[:, 2],
                        descendant_new_node_id=ancestry[:, 3], new_face_id=np.arange(1, len(rows) + 1),
                        source_face_id=[row[3] for row in rows], cad_face_id=[row[4] for row in rows],
                        cad_end_node_id=[u + 1 for u in cad_map],
                        cad_end_new_node_id=[j + 1 for j in cad_map.values()])
    path = out / 'shell.msh'
    write_ascii(path, metres, groups, len(block))
    return dict(status='unqualified_candidate', acceptance=False, qualified=False,
                candidate_sha256=r.sha(path), input_units='mm (native HDF header, no override)',
                output_units='m (single factor of .001)', extents_m=metres.max(axis=0).tolist(),
                cumulative_depths_mm=DEPTHS, prism_cells=len(block), retained_core_cells=0,
                face_counts={name: len(v) for name, v in groups.items()},
                minimum_python_inward_c0_fan_volume_mm3=minimum,
                end_discretization_change='Native end-ring quads plus affine images of active CAD end triangles replace the old core end faces. CAD patch triangles retain outward winding with both owners zero; native auto-mesh must assign adjacency.',
                pending=['Independent native shell read and checks: positive volumes, native wedge convexity, oriented conformal cap; Python fan checks do not certify warped faces.',
                         'Only then run classic /mesh/auto-mesh: empty object, pyramids, hexcore, maximum .0005 m; no layer growth. Preserve cap nodes and wedge connectivity, and require a core neighbor at every cap.',
                         'Native save and fresh reopen, positive volumes, OQ >= 0.1, zone/connectivity preservation, unchanged strict height inspector (5%, all 15140 faces, no violations or unknowns), and fresh native-CAD reproduction.'],
                on_independent_validation_failure='Retain shell.msh and record failure.json with status unqualified and acceptance false.')


def run(source, surface, source_sha256, surface_sha256, out_dir):
    require(__debug__, 'Optimized Python disables checks in legacy helpers')
    src, surf, out = map(r.no_links, (source, surface, out_dir))
    require(src.is_file() and surf.is_file() and not src.samefile(surf), 'Expected distinct source files')
    expected = source_sha256, surface_sha256
    require(all(re.fullmatch('[0-9a-f]{64}', s) for s in expected), 'Expected lowercase SHA-256 digests')
    out.mkdir(parents=True, exist_ok=False)

    def bind():
        require((r.sha(src), r.sha(surf)) == expected, 'Source or surface SHA-256 mismatch')

    try:
        bind()
        try:
            result = construct(src, surf, out)
        finally:
            bind()
        r.report(out, 'construction.json', dict(result, source_sha256=expected[0], surface_sha256=expected[1]))
    except Exception as exc:
        r.report(out, 'failure.json', dict(status='unqualified', acceptance=False,
                 error=f'{type(exc).__name__}: {exc}', candidate_retained=(out / 'shell.msh').is_file()))
        raise


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ('input', 'surface', 'source-sha256', 'surface-sha256', 'out-dir'):
        parser.add_argument('--' + option, required=True)
    args = parser.parse_args()
    run(args.input, args.surface, args.source_sha256, args.surface_sha256, args.out_dir)
