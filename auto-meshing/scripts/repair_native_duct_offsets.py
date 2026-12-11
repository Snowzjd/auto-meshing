#!/usr/bin/env python3
"""Fixed nativeCAD duct offset experiment, not mesh acceptance.

Uses the existing, version-specific native benchmark helpers. Topology
APIs use zero-based indices; NPZ node IDs are Fluent one-based IDs.
"""
import argparse
import hashlib
import json
import os
import re
import shutil
import sys
from pathlib import Path

import h5py
import numpy as np

BOX = np.array([40., 10., 10.])
TOL = 1e-9
WALLS = {'wall_ymin': (1, 1), 'wall_ymax': (1, -1), 'wall_zmin': (2, 1), 'wall_zmax': (2, -1)}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def edges(nodes):
    return list(zip(nodes, (*nodes[1:], nodes[0])))


def topology_step(base, cell_faces, faces):
    """Return (opposite_face, {base_node: cap_node}); raise on ambiguity."""
    cf = tuple(cell_faces)
    require(base in cf and len(set(cf)) == len(cf) and min(cf) >= 0, 'Invalid cell face incidence')
    b = tuple(faces[base]); bs = set(b); be = set(map(frozenset, edges(b))) if b else set()
    require(len(b) in (3, 4) and len(bs) == len(b) and len(cf) == len(b) + 2, 'Unsupported prism base')
    valid = []
    for cap in cf:
        t = tuple(faces[cap]); ts = set(t)
        if len(t) != len(b) or len(ts) != len(t) or bs & ts:
            continue
        te = set(map(frozenset, edges(t))); used_b, used_t, pairs = set(), set(), set()
        for f in (i for i in cf if i not in (base, cap)):
            s = tuple(faces[f]); ss = set(s)
            if len(s) != 4 or len(ss & bs) != 2 or len(ss & ts) != 2:
                break
            se = set(map(frozenset, edges(s))); eb, et = se & be, se & te
            cross = {(u, v) if u in bs else (v, u) for u, v in edges(s) if (u in bs) != (v in bs)}
            if len(eb) != 1 or len(et) != 1 or eb & used_b or et & used_t or len(cross) != 2:
                break
            used_b |= eb; used_t |= et; pairs |= cross
        else:
            m = dict(pairs)
            if used_b == be and used_t == te and len(pairs) == len(b) and set(m) == bs and set(m.values()) == ts and {frozenset((m[u], m[v])) for u, v in edges(b)} == te:
                valid.append((cap, m))
    require(len(valid) == 1, f'Face {base + 1}: found {len(valid)} topological caps')
    return valid[0]


def add_constraint(constraints, node, axis, target, tolerance=1e-9):
    require(node >= 0 and axis in (0, 1, 2) and np.isfinite(target) and np.isfinite(tolerance) and tolerance >= 0, 'Invalid constraint')
    old = constraints.setdefault((node, axis), target)
    require(np.isfinite(old) and abs(old - target) <= tolerance, f'Node {node + 1}, axis {axis}: conflicting targets {old} and {target}')


def native_helper():
    import run_v221_native_layer_benchmark
    return run_v221_native_layer_benchmark


def coverage(n, original, final):
    result = n.wall_coverage(original['wall_nodes_id_xyz_mm'], final['wall_nodes_id_xyz_mm'])
    require(result['passed'] is True, 'Native wall coverage rejected the parent')


def no_links(path):
    p = Path(path).absolute()
    require(not any(q.is_symlink() for q in (*p.parents, p)), f'Symlink in {p}')
    return p.resolve()


def sha(path):
    h = hashlib.sha256()
    with no_links(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def report(out, name, data):
    (out / name).write_text(json.dumps(data, indent=2, allow_nan=False) + '\n', encoding='utf-8')


def identical(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return a.dtype == b.dtype and a.shape == b.shape and (
        all(identical(x, y) for x, y in zip(a.flat, b.flat)) if a.dtype.kind == 'O' and a.ndim
        else np.array_equal(a, b) if a.dtype.hasobject else a.tobytes() == b.tobytes())


def write_copy(src, dst, after, n):
    shutil.copyfile(src, dst)
    coord = 'meshes/1/nodes/coords'
    with h5py.File(dst, 'r+') as f:
        for d in n.raw_sections(f[coord], len(after), 'coords'):
            lo = n.integer_attr(d.attrs, 'minId') - 1
            d[:] = after[lo:lo + len(d)]
    with h5py.File(src, 'r') as a, h5py.File(dst, 'r') as b:
        pa, pb = [''], ['']; a.visit(pa.append); b.visit(pb.append)
        require(pa == pb, 'HDF object inventory changed')
        for path in pa:
            x, y = a[path or '/'], b[path or '/']
            require(type(x) is type(y) and set(x.attrs) == set(y.attrs) and all(identical(x.attrs[k], y.attrs[k]) for k in x.attrs), f'HDF metadata changed: {path}')
            if isinstance(x, h5py.Dataset):
                require(x.id.get_type() == y.id.get_type() and x.shape == y.shape, f'HDF schema changed: {path}')
                lo = n.integer_attr(x.attrs, 'minId') - 1 if path.startswith(coord + '/') else None
                expect = x[()] if lo is None else after[lo:lo + len(x)].astype(x.dtype)
                require(identical(expect, y[()]), f'HDF data mismatch: {path}')


def load_mesh(n, f):
    m, nv, nf, nc, _ = n.hdf_header(f, None, surface_only=False)
    def raw(path, count, kind='array'):
        return np.concatenate([d[:] for d in n.raw_sections(m[path], count, kind)])
    sections = list(n.raw_sections(m['nodes/coords'], nv, 'coords'))
    require(all(d.dtype.itemsize in (4, 8) for d in sections), 'Unsupported coordinate precision')
    xyz = np.concatenate([d[:].astype(np.float64) for d in sections])
    c0, c1 = (raw('faces/' + k, nf) for k in ('c0', 'c1'))
    require(nc > 0 and all(np.all(c <= nc) and np.all(c >= 0) for c in (c0, c1)) and np.all(c0 != c1), 'Invalid parent adjacency')
    c0, c1 = c0.astype(np.int64) - 1, c1.astype(np.int64) - 1
    faces = []
    for d, g in n.raw_sections(m['faces/nodes'], nf, 'nodes'):
        counts, ids = d[:], g[:]
        require(np.all((counts >= 3) & (counts <= len(ids))) and counts.sum(dtype=np.int64) == len(ids) and np.all((ids >= 1) & (ids <= nv)), 'Invalid face-node sections')
        faces.extend(v.tolist() for v in np.split(ids.astype(np.int64) - 1, np.cumsum(counts, dtype=np.int64)[:-1]))
    cz = m['cells/zoneTopology']
    require(list(cz['minId'][:]) == [1] and list(cz['maxId'][:]) == [nc]
            and cz['name'][0].decode() == 'fluid' and n.integer_attr(cz.attrs, 'nZones') == 1,
            'Expected one native fluid-named cell zone; type verified by Fluent reopen')
    z = m['faces/zoneTopology']; names = z['name'][0].decode().split(';')
    cols = [z[k][:] for k in ('minId', 'maxId', 'zoneType')]
    require(len(set(names)) == len(names) and all(len(col) == len(names) for col in cols), 'Invalid face zone table')
    boundary, bases, ends, pos = {}, {}, set(), 1
    for lo, hi, kind, name in sorted(zip(*cols, names)):
        require(pos == lo <= hi <= nf, 'Invalid face zone ranges')
        r = range(int(lo) - 1, int(hi)); pos = int(hi) + 1
        if name in WALLS and kind == 3:
            axis, sign = WALLS[name]; plane = 0. if sign > 0 else BOX[axis]; bases[name] = r
        elif kind in (5, 10) and name not in WALLS:
            axis, plane = 0, 40. if kind == 5 else 0.; ends.add(kind)
        else:
            require(kind == 2 and name not in WALLS and np.all(c0[r] >= 0) and np.all(c1[r] >= 0), f'Invalid interior zone {name}')
            continue
        require(np.all((c0[r] < 0) ^ (c1[r] < 0)), f'Invalid boundary adjacency: {name}')
        boundary.update((i, (axis, plane)) for i in r)
    require(pos == nf + 1 and set(bases) == set(WALLS) and ends == {5, 10}, 'Missing duct boundary zones')
    cells = [[] for _ in range(nc)]
    for fid, (a, b) in enumerate(zip(c0, c1)):
        require(len(set(faces[fid])) == len(faces[fid]), f'Repeated face node: {fid + 1}')
        for c in (a, b):
            if c >= 0:
                cells[c].append(fid)
    return xyz, sections, faces, cells, c0, c1, boundary, bases, raw('cells/ctype', nc, 'cell-types')


def trace(faces, cells, a, b, boundary, bases, types, constraints):
    lineage = [{}, {}, {}]; fronts = [{name: [] for name in WALLS} for _ in range(3)]
    block, shared, exits = set(), {}, []
    for name, base_ids in bases.items():
        axis, sign = WALLS[name]; plane = 0. if sign > 0 else BOX[axis]
        for root in base_ids:
            nodes = faces[root]; curr = dict(zip(nodes, nodes)); base = root; cell = max(a[root], b[root])
            for k, d in enumerate((.100, .220, .364)):
                require(cell >= 0 and cell not in block and types[cell] == {3: 6, 4: 4}.get(len(nodes)), f'Wrong or reused prism cell at wall face {root + 1}, layer {k + 1}')
                block.add(cell); cap, mapping = topology_step(base, cells[cell], faces)
                require(cell in (a[cap], b[cap]) and min(a[cap], b[cap]) >= 0, f'Cap {cap + 1} has no next cell')
                for u, v in edges(nodes):
                    quad = {curr[u], curr[v], mapping[curr[u]], mapping[curr[v]]}
                    sides = [i for i in cells[cell] if i not in (base, cap) and set(faces[i]) == quad]
                    require(len(sides) == 1, 'Nonunique prism side')
                    shared.setdefault((k, min(u, v), max(u, v)), []).append(sides[0])
                for u, v in curr.items():
                    w = mapping[v]
                    require(lineage[k].setdefault(u, w) == w, f'Inconsistent lineage from node {u + 1}')
                    add_constraint(constraints, w, axis, plane + sign * d)
                    curr[u] = w
                fronts[k][name].append((cap, cell)); cell, base = a[cap] + b[cap] - cell, cap
            exits.append(cell)
    require(not block.intersection(exits), 'Third cap returns into the recovered prism block')
    seen = set(lineage[0])
    for layer in lineage:
        nodes = set(layer.values())
        require(set(layer) == set(lineage[0]) and len(nodes) == len(layer) and not seen & nodes, 'Merged or overlapping layer lineage')
        seen |= nodes
    for (k, u, v), sides in shared.items():
        end = boundary.get(sides[0])
        require((len(sides) == 2 and sides[0] == sides[1] and end is None) or
                (len(sides) == 1 and end is not None and end[0] == 0), f'Nonconforming side at edge {(u + 1, v + 1)}, layer {k + 1}')
    return fronts, len(block)


def face_vectors(p):
    return np.cross(p[1:-1] - p[0], p[2:] - p[0])


def geometry(xyz, faces, cells, a, b, boundary, reference=None):
    eps = 128 * np.finfo(float).eps; area, flux = [], []
    for fid, v in enumerate(faces):
        p = xyz[v]; e = np.roll(p, -1, axis=0) - p; normal = face_vectors(p).sum(axis=0)
        require(np.all(np.any(e != 0, axis=1)) and np.linalg.norm(normal) > eps * np.sum(e * e), f'Collapsed edge or degenerate face {fid + 1}')
        require(reference is None or np.dot(normal, reference[0][fid]) > 0, f'Reversed face {fid + 1}')
        area.append(normal); flux.append(np.dot(normal, p[0] - BOX / 2))
    if reference is None:
        reached = [0]; visited = {0}
        for c in reached:
            incidence = {}
            for fid in cells[c]:
                other = int(a[fid] + b[fid] - c)
                if other >= 0 and other not in visited:
                    visited.add(other); reached.append(other)
                for u, v in edges(faces[fid]):
                    key = min(u, v), max(u, v); count, net = incidence.get(key, (0, 0))
                    incidence[key] = count + 1, net + (1 if (u < v) == (a[fid] == c) else -1)
            require(incidence and all(x == (2, 0) for x in incidence.values()), f'Open or misoriented cell shell {c + 1}')
        require(len(visited) == len(cells), 'Disconnected parent fluid')
    w = np.asarray(flux); ca, cb = a >= 0, b >= 0
    def sum_at(ids, mask, values):
        return np.bincount(ids[mask], weights=values[mask], minlength=len(cells))
    volume = sum_at(a, ca, w) - sum_at(b, cb, w)
    error = eps * (sum_at(a, ca, abs(w)) + sum_at(b, cb, abs(w)))
    sense = reference[1] if reference is not None else (1 if np.all(volume > error) else -1)
    require(np.all(sense * volume > error), 'Nonpositive or numerically unresolved oriented cell volume')
    for fid, (axis, plane) in boundary.items():
        require(sense * (1 if a[fid] >= 0 else -1) * (-1 if plane == 0 else 1) * area[fid][axis] > 0, f'Wrong boundary orientation: face {fid + 1}')
    return area, sense, float(np.min(sense * volume) / 6)


def check_fronts(xyz, faces, a, fronts, sense):
    # Each projected sheet must have positive oriented triangles and one
    # rectangular perimeter. Oriented edge cancellation then gives degree
    # one in its interior, excluding overlaps; sheets meet only at the rim.
    for layer in fronts:
        lo, hi = np.zeros(3), BOX.copy()
        for name, cap_cells in layer.items():
            axis, sign = WALLS[name]
            values = xyz[[v for f, _ in cap_cells for v in faces[f]], axis]
            require(np.all(values == values[0]), f'Nonplanar stored cap front: {name}')
            (lo if sign > 0 else hi)[axis] = values[0]
        require(np.all(lo < hi), 'Crossed cap planes')
        for name, cap_cells in layer.items():
            axis, sign = WALLS[name]; tangents = [j for j in range(3) if j != axis]; counts = {}; rim = {}
            for f, cell in cap_cells:
                p = xyz[faces[f]]
                require(np.all((lo[tangents] <= p[:, tangents]) & (p[:, tangents] <= hi[tangents])), 'Cap crosses its rectangular rim')
                require(np.all(sign * sense * (1 if a[f] == cell else -1) * face_vectors(p)[:, axis] > 0), f'Folded cap face {f + 1}')
                for u, v in edges(faces[f]):
                    key = min(u, v), max(u, v); counts[key] = counts.get(key, 0) + 1
            for (u, v), count in counts.items():
                require(count in (1, 2), 'Nonmanifold cap edge')
                if count == 1:
                    sides = [(j, limit) for j in tangents for limit in (lo[j], hi[j]) if xyz[u, j] == xyz[v, j] == limit]
                    require(len(sides) == 1, 'Cap perimeter edge is not on one rectangle side')
                    j, limit = sides[0]; t = next(i for i in tangents if i != j)
                    rim.setdefault((j, limit, t), []).append(tuple(sorted((xyz[u, t], xyz[v, t]))))
            require(len(rim) == 4, 'Incomplete cap perimeter')
            for (_, _, t), spans in rim.items():
                end = lo[t]
                for start, stop in sorted(spans):
                    require(start == end and stop > start, 'Cap perimeter has a gap or overlap')
                    end = stop
                require(end == hi[t], 'Short cap perimeter')


def construct(n, src, surface, out):
    original, final = n.inspect_shell(surface, True), n.inspect_shell(src, False)
    coverage(n, original, final)
    with h5py.File(surface, 'r') as f:
        m, _, nf, nc, _ = n.hdf_header(f, None, surface_only=True)
        require(nc == 0 and all(np.all(nn[:] == 3) for nn, _ in n.raw_sections(m['faces/nodes'], nf, 'nodes')), 'Expected a triangular provenance surface')
    with h5py.File(src, 'r') as f:
        xyz, sections, faces, cells, a, b, boundary, bases, types = load_mesh(n, f)
        precision = [(n.integer_attr(d.attrs, 'minId') - 1, len(d), d.dtype) for d in sections]
    flags = np.zeros(xyz.shape, dtype=bool); fixed = {}; wall_nodes = set()
    used = np.zeros(len(xyz), dtype=bool)
    used[np.unique(np.concatenate([np.asarray(f, dtype=np.int64) for f in faces]))] = True
    # V221 retains unused CAD edge nodes. They are immutable storage, not
    # interior mesh vertices; never move or classify them as layer nodes.
    for u in np.flatnonzero(~used):
        for j in range(3):
            add_constraint(fixed, int(u), j, xyz[u, j])
    for fid, (axis, plane) in boundary.items():
        v = faces[fid]; flags[v, axis] = True
        require(np.all(abs(xyz[v, axis] - plane) <= TOL), f'Off-plane source boundary face {fid + 1}')
        if axis:
            wall_nodes.update(v)
        else:
            for u in v:
                add_constraint(fixed, u, 0, xyz[u, 0])
    end_nodes = sorted({v for fid, (axis, _) in boundary.items() if axis == 0 for v in faces[fid]})
    for u in wall_nodes:
        for j in range(3):
            add_constraint(fixed, u, j, xyz[u, j])
    def inside(p):
        require(np.isfinite(p).all() and np.array_equal(p[~used], xyz[~used])
                and np.all((flags | ((p > 0) & (p < BOX)))[used]),
                'Used node outside its allowed box stratum or unused storage moved')
    inside(xyz); ref = geometry(xyz, faces, cells, a, b, boundary)
    report(out, 'preflight.json', dict(status='parent_preflight_complete', units='mm', nodes=len(xyz), faces=len(faces), cells=len(cells), source_min_oriented_volume_mm3=ref[2], provenance='caller hash-bound surface and native wall coverage; no CAD import tested'))
    constraints = dict(fixed); fronts, count = trace(faces, cells, a, b, boundary, bases, types, constraints)
    keys = sorted(constraints); u, j = np.asarray(keys, dtype=np.int64).T; targets = np.array([constraints[k] for k in keys])
    np.savez_compressed(out / 'constraints.npz', node_id=u + 1, axis=j, target_mm=targets, wall_base_id=np.array(sorted(wall_nodes)) + 1, end_node_id=np.array(end_nodes) + 1)
    after = xyz.copy(); after[u, j] = targets
    for start, size, dtype in precision:
        s = slice(start, start + size); after[s] = after[s].astype(dtype)
        hit = (u >= start) & (u < start + size)
        require(np.all(abs(after[u[hit], j[hit]] - targets[hit]) <= TOL + np.finfo(dtype).eps * abs(targets[hit])), 'Stored constraint residual exceeds precision budget')
    authorized = np.zeros(xyz.shape, dtype=bool); authorized[u, j] = True
    require(np.array_equal(after[~authorized], xyz[~authorized]) and all(after[k] == v for k, v in fixed.items()), 'Unauthorized coordinate change')
    changed = np.flatnonzero(np.any(after != xyz, axis=1))
    np.savez_compressed(out / 'changed-nodes.npz', node_id=changed + 1, before_mm=xyz[changed], after_mm=after[changed], displacement_mm=np.linalg.norm(after[changed] - xyz[changed], axis=1))
    dst = out / 'mesh-coordinate-repair.msh.h5'; write_copy(src, dst, after, n)
    inside(after); check_fronts(after, faces, a, fronts, ref[1])
    _, _, minimum = geometry(after, faces, cells, a, b, boundary, ref)
    return dict(status='coordinate_construction_only', acceptance=False, pending=['Fluent native volume and quality', 'native read/save and fresh reopen', 'unchanged strict inspector'], prism_cells=count, nodes_changed=len(changed), minimum_fan_oriented_cell_volume_mm3=minimum, candidate_sha256=sha(dst))


def run(source, surface, out_dir, source_sha256, surface_sha256, native=None):
    if not __debug__:
        raise RuntimeError('Optimized Python disables checks in legacy helpers')
    src, surf, out = map(no_links, (source, surface, out_dir))
    require(src.is_file() and surf.is_file() and not src.samefile(surf) and out not in (*src.parents, *surf.parents), 'Expected distinct inputs and a fresh output child directory')
    expected = source_sha256, surface_sha256
    require(all(re.fullmatch('[0-9a-f]{64}', s) for s in expected), 'Expected lowercase SHA-256 digests')
    out.mkdir(parents=True, exist_ok=False)
    def bind():
        require((sha(src), sha(surf)) == expected, 'Source or surface SHA-256 mismatch')
    try:
        report(out, 'preflight.json', dict(status='parent_preflight_pending', source_sha256=expected[0], surface_sha256=expected[1]))
        try:
            bind(); result = construct(native if native is not None else native_helper(), src, surf, out)
        finally:
            bind()
        result.update(source_sha256=expected[0], surface_sha256=expected[1])
        report(out, 'construction.json', result)
        return result
    except Exception as exc:
        report(out, 'failure.json', dict(status='construction_failed', acceptance=False, error=f'{type(exc).__name__}: {exc}', candidate_retained=(out / 'mesh-coordinate-repair.msh.h5').is_file()))
        raise


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ('input', 'surface', 'source-sha256', 'surface-sha256', 'out-dir'):
        parser.add_argument('--' + option, required=True)
    args = parser.parse_args()
    run(args.input, args.surface, args.out_dir, args.source_sha256, args.surface_sha256)
