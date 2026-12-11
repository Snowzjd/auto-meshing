"""Construct an unqualified SI shell from a hash-bound native mm scaffold.

Connectivity is zero-based in memory and one-based in the transfer and NPZ.
Only named active CAD faces establish the wall census. The scaffold core is
read for adjacency but is never transferred or used to set layer depths.
"""
from collections import Counter, defaultdict
import hashlib
import json
from math import fsum
from pathlib import Path
import re

import h5py
import numpy as np
from shapely.geometry import Polygon, box
from shapely.ops import unary_union

import construct_native_affine_shell as c
from am04_geometry import scaffold_boundary_side
from inspect_fluent_mesh import _zone_table
import repair_native_duct_offsets as r
import run_v221_native_layer_benchmark as native

require = r.require
WALLS = r.WALLS
ENDS = {'inlet': (10, 'velocity-inlet'), 'outlet': (5, 'pressure-outlet')}
OUTSIDE = {'inlet': (0, -1), 'outlet': (0, 1),
           **{name: (axis, -sign) for name, (axis, sign) in WALLS.items()}}
ZONES = {**{name: (3, 'wall') for name in WALLS},
         'interior': (2, 'interior'), 'prism-cap': (3, 'wall')}
for name, code in ENDS.items():
    ZONES[name + '-quad:1'] = ZONES[name] = code
DEPTHS = (.100, .220, .364)
EPS = 128 * np.finfo(float).eps


def geometry_digest(geometry):
    text = json.dumps(geometry, sort_keys=True, separators=(',', ':'),
                      ensure_ascii=True, allow_nan=False)
    return hashlib.sha256(text.encode('ascii')).hexdigest()


def _reference(path):
    path = r.no_links(path)
    require(path.is_file(), f'Not a regular input file: {path}')
    return dict(path=str(path), bytes=path.stat().st_size, sha256=r.sha(path))


def _check_reference(ref):
    require(Path(ref['path']).is_absolute(), 'Artifact reference must be absolute')
    actual = _reference(ref['path'])
    require(all(ref[k] == actual[k] for k in actual),
            f'Artifact identity mismatch: {ref["path"]}')
    return Path(actual['path'])


def _validate(geometry):
    from am04_geometry import validate_geometry

    validate_geometry(geometry)
    require(geometry['schema'] == 'am04-actual-duct-v1' and geometry['coordinate_unit'] == 'mm',
            'Expected the measured AM04 duct contract in mm')
    require(all(geometry['planes'][name][0] == axis for name, (axis, _) in OUTSIDE.items()),
            'Unexpected duct plane axes')
    require(min(geometry['dimensions_mm'][1:]) > 2 * DEPTHS[-1], 'Layer fronts cross')


def _geometry_files(geometry):
    from am04_geometry import verify_geometry_provenance

    paths = tuple(_check_reference(geometry[k]) for k in ('cad', 'native_report'))
    verify_geometry_provenance(geometry)
    return paths


def affine(p, d, geometry):
    """Return a new mm array; x stays fixed and the normal depths are physical mm."""
    q = np.array(p, dtype=np.float64, copy=True)
    lo, _ = _limits(geometry)
    wh = np.asarray(geometry['dimensions_mm'][1:], dtype=np.float64)
    origin = lo[1:]
    q[..., 1:] = origin + (d + (1 - 2 * d / wh) * (q[..., 1:] - origin))
    return q


def _limits(geometry):
    bounds = np.asarray(geometry['bounds_mm'], dtype=np.float64)
    return bounds[:3], bounds[3:]


def _plane(geometry, name):
    axis, value = geometry['planes'][name]
    return int(axis), float(value)


def _face_nodes(mesh, nf, nv):
    faces = []
    for d, g in native.raw_sections(mesh['faces/nodes'], nf, 'nodes'):
        counts, ids = d[:].astype(np.int64), g[:].astype(np.int64)
        require(counts.ndim == ids.ndim == 1 and np.all((counts >= 3) & (counts <= len(ids)))
                and counts.sum() == len(ids) and np.all((1 <= ids) & (ids <= nv)),
                'Invalid native face connectivity section')
        if len(counts):
            faces.extend(ids0.tolist() for ids0 in np.split(ids - 1, counts.cumsum()[:-1]))
    require(len(faces) == nf and all(len(v) == len(set(v)) for v in faces),
            'Incomplete native face table or repeated face node')
    return faces


def _sections_xyz(mesh, nv):
    datasets = list(native.raw_sections(mesh['nodes/coords'], nv, 'coords'))
    require(datasets and all(d.dtype.kind == 'f' and d.dtype.itemsize in (4, 8) for d in datasets),
            'Unsupported native coordinate precision')
    # Detach the sections, preserving native dtype and order; no closed HDF handles escape.
    sections = [d[:] for d in datasets]
    xyz = np.concatenate(sections).astype(np.float64)
    require(xyz.shape == (nv, 3) and np.isfinite(xyz).all(), 'Invalid native coordinates')
    return sections, xyz


def _zones(mesh, nf):
    table = mesh['faces/zoneTopology']
    zones = _zone_table(table, nf)
    kinds = dict(zip(table['minId'][:].tolist(), table['zoneType'][:].tolist()))
    require(len(zones) == len(kinds) == native.integer_attr(table.attrs, 'nZones')
            and len({z['zone_id'] for z in zones}) == len(zones)
            and len({z['name'] for z in zones}) == len(zones), 'Ambiguous native face zones')
    rows = []
    for z in zones:
        lo, hi = int(z['first']), int(z['last'])
        require(1 <= lo <= hi <= nf and lo in kinds, 'Invalid native face zone range')
        rows.append((lo, hi, kinds[lo], z['name']))
    return sorted(rows)


def _bounds_census(xyz, faces, boundary, geometry):
    """Use only connected nodes; V221 may retain unused CAD storage nodes."""
    from am04_geometry import CAD_LENGTH_TOL_MM

    cad_lo, cad_hi = _limits(geometry)
    require(len(faces) > 0, 'Missing connected mesh faces')
    used = np.unique(np.concatenate([np.asarray(f, dtype=np.int64) for f in faces]))
    require(len(used) > 0, 'Missing connected mesh nodes')
    connected = xyz[used]
    lo, hi = connected.min(axis=0), connected.max(axis=0)
    require(np.all(np.abs(lo - cad_lo) <= CAD_LENGTH_TOL_MM)
            and np.all(np.abs(hi - cad_hi) <= CAD_LENGTH_TOL_MM),
            'Connected mesh bounds disagree with measured CAD')
    for f, (axis, plane) in boundary.items():
        require(np.all(np.abs(xyz[list(faces[f]), axis] - plane) <= CAD_LENGTH_TOL_MM),
                f'Boundary face {f + 1} is off its measured CAD plane')
    return lo, hi


def _mesh_frame(xyz, faces, boundary, geometry):
    """Validate native bounds against CAD, then require one exact native box."""
    lo, hi = _bounds_census(xyz, faces, boundary, geometry)
    spans = hi - lo
    require(spans[0] > 0 and min(spans[1:]) > 2 * DEPTHS[-1], 'Invalid native working spans')
    planes = {name: (axis, float((lo if direction < 0 else hi)[axis]))
              for name, (axis, direction) in OUTSIDE.items()}
    by_cad_plane = {_plane(geometry, name): plane for name, plane in planes.items()}
    for f, side in boundary.items():
        axis, plane = by_cad_plane[side]
        require(np.all(xyz[list(faces[f]), axis] == plane),
                f'Boundary face {f + 1} does not lie on its connected native plane')
    return dict(bounds_mm=np.r_[lo, hi].tolist(), dimensions_mm=spans.tolist(),
                center_mm=(lo + spans / 2).tolist(), planes=planes)


def _surface_frame(xyz, active, geometry):
    faces, boundary = [], {}
    for name in OUTSIDE:
        plane = _plane(geometry, name)
        for _, v in active[name]:
            boundary[len(faces)] = plane
            faces.append(v)
    return _mesh_frame(xyz, faces, boundary, geometry)


def _verified_frame(mesh, cad_xyz, cad_faces, geometry):
    xyz, _, faces, _, _, _, boundary, _, _ = mesh
    source = _mesh_frame(xyz, faces, boundary, geometry)
    surface = _surface_frame(cad_xyz, cad_faces, geometry)
    require(surface['planes'] == source['planes'],
            'Active surface and scaffold connected native planes disagree')
    return source


def _cad_end_rim(rows):
    """Find the CAD patch perimeter by edge incidence, not CAD bounds."""
    edges = Counter(tuple(sorted(edge)) for _, v in rows for edge in r.edges(v))
    return {u for edge, count in edges.items() if count == 1 for u in edge}


def cad_surface(path, geometry):
    """Read the six active zones independently of any origin/reference zones."""
    with h5py.File(path, 'r') as h5:
        mesh, nv, nf, nc, _ = native.hdf_header(h5, None, surface_only=True)
        require(nc == 0, 'Expected a zero-cell CAD surface')
        _, xyz = _sections_xyz(mesh, nv)
        faces = _face_nodes(mesh, nf, nv)
        zones = _zones(mesh, nf)
    active, seen = {}, set()
    for lo, hi, kind, name in zones:
        if name not in OUTSIDE:
            continue
        require(kind == ZONES[name][0], f'Wrong active CAD zone type: {name}')
        axis, direction = OUTSIDE[name]
        rows = []
        for f in range(lo - 1, hi):
            v = faces[f]
            q = xyz[v]
            require(f not in seen and len(v) == 3
                    and direction * r.face_vectors(q)[0, axis] > 0,
                    f'Invalid active CAD triangle or winding: {name}, face {f + 1}')
            seen.add(f)
            rows.append((f + 1, tuple(v)))
        active[name] = rows
    require(set(active) == set(OUTSIDE), 'Missing active CAD duct zone')
    _surface_frame(xyz, active, geometry)
    return xyz, active


def load_mesh(path, geometry):
    """Read the legacy loader fields in their original order with measured planes."""
    with h5py.File(path, 'r') as h5:
        mesh, nv, nf, nc, _ = native.hdf_header(h5, None, surface_only=False)

        def raw(path, count, kind='array'):
            return np.concatenate([d[:] for d in native.raw_sections(mesh[path], count, kind)])

        sections, xyz = _sections_xyz(mesh, nv)
        faces = _face_nodes(mesh, nf, nv)
        a, b = (raw('faces/' + k, nf) for k in ('c0', 'c1'))
        require(nc > 0 and a.shape == b.shape == (nf,) and all(
            v.dtype.kind in 'iu' and np.all((v >= 0) & (v <= nc)) for v in (a, b))
            and np.all(a != b), 'Invalid scaffold face owners')
        a, b = a.astype(np.int64) - 1, b.astype(np.int64) - 1
        cz = mesh['cells/zoneTopology']
        require(list(cz['minId'][:]) == [1] and list(cz['maxId'][:]) == [nc]
                and cz['name'][0].decode() == 'fluid'
                and native.integer_attr(cz.attrs, 'nZones') == 1, 'Expected the native fluid cell zone')
        types = raw('cells/ctype', nc, 'cell-types')
        require(types.shape == (nc,) and types.dtype.kind in 'iu', 'Incomplete native cell types')
        zones = _zones(mesh, nf)
    boundary, bases, end_names, pos = {}, {}, set(), 1
    for lo, hi, kind, name in zones:
        require(lo == pos, 'Scaffold face zones do not partition the face table')
        pos = hi + 1
        ids = range(lo - 1, hi)
        parent = scaffold_boundary_side(name, kind)
        if parent is None:
            require(np.all(a[ids] >= 0) and np.all(b[ids] >= 0),
                    f'Invalid scaffold interior zone: {name}')
            continue
        if parent in WALLS:
            bases[parent] = ids
        else:
            end_names.add(parent)
        require(np.all((a[ids] < 0) ^ (b[ids] < 0)), f'Invalid source boundary adjacency: {name}')
        axis, plane = _plane(geometry, parent)
        for f in ids:
            q = xyz[faces[f]]
            normal = r.face_vectors(q).sum(axis=0)[axis]
            require(normal * OUTSIDE[parent][1] * (-1 if a[f] >= 0 else 1) > 0,
                    f'Wrong source boundary winding: face {f + 1}')
            boundary[f] = axis, plane
    require(pos == nf + 1 and set(bases) == set(WALLS) and end_names == set(ENDS),
            'Incomplete scaffold face-zone census')
    cells = [[] for _ in range(nc)]
    for f, owners in enumerate(zip(a, b)):
        for cell in owners:
            if cell >= 0:
                cells[cell].append(f)
    require(all(cells), 'Scaffold cell without face incidence')
    _bounds_census(xyz, faces, boundary, geometry)
    return xyz, sections, faces, cells, a, b, boundary, bases, types


def _wall_census(xyz, faces, bases, cad_xyz, cad_faces):
    """Compare exact native-mm triangles, not just wall nodes or face totals."""
    require(set(bases) == set(WALLS), 'Incomplete scaffold wall names')
    nodes = {u for ids in bases.values() for f in ids for u in faces[f]}
    by_xyz = {tuple(xyz[u]): u for u in nodes}
    require(len(by_xyz) == len(nodes), 'Ambiguous exact scaffold wall coordinates')
    counts = {}
    for name in WALLS:
        expected = Counter(tuple(sorted(faces[f])) for f in bases[name])
        require(expected and all(len(k) == 3 and n == 1 for k, n in expected.items()),
                f'Invalid scaffold wall triangle census: {name}')
        actual = Counter()
        for _, v in cad_faces[name]:
            ids = [by_xyz.get(tuple(cad_xyz[u])) for u in v]
            require(None not in ids, f'CAD wall node missing from scaffold: {name}')
            actual[tuple(sorted(ids))] += 1
        require(actual == expected, f'Exact active CAD wall triangle multiset differs: {name}')
        counts[name] = sum(actual.values())
    return counts, by_xyz


def audited_inputs(source, surface, geometry):
    from am04_surface import inspect_shell

    original = inspect_shell(surface, True, geometry)
    scaffold = inspect_shell(source, False, geometry)
    cad_xyz, cad_faces = cad_surface(surface, geometry)
    mesh = load_mesh(source, geometry)
    counts, by_xyz = _wall_census(mesh[0], mesh[2], mesh[7], cad_xyz, cad_faces)
    for evidence in (original, scaffold):
        require(evidence['wall_face_counts'] == counts and evidence['total_wall_faces'] == sum(counts.values()),
                'Surface inspector and connectivity wall censuses disagree')
    return mesh, cad_xyz, cad_faces, counts, by_xyz


def recover(faces, cells, c0, c1, boundary, bases, types, geometry):
    """Trace three distinct native wedges per root, including exact side owners."""
    require(set(bases) == set(WALLS) and all(bases.values()), 'Expected four nonempty wall zones')
    roots = [f for ids in bases.values() for f in ids]
    require(len(set(roots)) == len(roots), 'Repeated base wall face')
    wall = {u for f in roots for u in faces[f]}
    fronts = [{name: [] for name in WALLS} for _ in DEPTHS]
    layers = [{} for _ in DEPTHS]
    block, caps, exits = set(), set(), []
    shared = defaultdict(list)
    for name, ids in bases.items():
        for root in ids:
            base, cell = root, int(c0[root])
            require(len(faces[root]) == 3 and cell >= 0 and c1[root] == -1
                    and boundary.get(root) == _plane(geometry, name), 'Invalid triangular C0 wall root')
            curr = {u: u for u in faces[root]}
            for k, layer in enumerate(layers):
                require(0 <= cell < len(cells) and cell not in block and types[cell] == 6,
                        f'Wrong or reused wedge: wall face {root + 1}, layer {k + 1}')
                require(all(cell in (c0[f], c1[f]) for f in cells[cell]), 'Nonreciprocal wedge incidence')
                cap, pairs = r.topology_step(base, cells[cell], faces)
                require(cap not in boundary and min(c0[cap], c1[cap]) >= 0 and c0[cap] != c1[cap],
                        f'Layer cap {cap + 1} lacks two distinct source owners')
                block.add(cell)
                for u, v in r.edges(faces[root]):
                    quad = {curr[u], curr[v], pairs[curr[u]], pairs[curr[v]]}
                    side = [f for f in cells[cell] if f not in (base, cap) and set(faces[f]) == quad]
                    require(len(side) == 1, 'Nonunique native wedge side')
                    shared[k, min(u, v), max(u, v)].append((side[0], cell))
                curr = {u: pairs[v] for u, v in curr.items()}
                require(all(layer.setdefault(u, v) == v for u, v in curr.items()),
                        'Conflicting shared wall ancestry')
                fronts[k][name].append((cap, cell))
                base, cell = cap, int(c0[cap] + c1[cap] - cell)
            caps.add(base)
            exits.append(cell)
    require(len(block) == len(DEPTHS) * len(roots) and len(caps) == len(roots)
            and not block.intersection(exits), 'Incomplete wedge block or third cap returns into it')
    end_planes = {_plane(geometry, name) for name in ENDS}
    for edge, entries in shared.items():
        f, cell = entries[0]
        owners = {c0[f], c1[f]}
        require((len(entries) == 2 and entries[1][0] == f and f not in boundary
                 and owners == {cell, entries[1][1]} and len(owners) == 2 and min(owners) >= 0)
                or (len(entries) == 1 and boundary.get(f) in end_planes and owners == {cell, -1}),
                f'Nonconforming source layer side: {edge}')
    used = set(wall)
    for layer in layers:
        values = set(layer.values())
        require(set(layer) == wall and len(values) == len(wall) and not used & values,
                'Layer maps must be disjoint bijections from the original wall')
        used.update(values)
    return fronts, layers, sorted(block), caps, sorted(used), wall


def _check_fronts(xyz, faces, a, fronts, geometry):
    outer_lo, outer_hi = _limits(geometry)
    for d, layer in zip(DEPTHS, fronts):
        lo, hi = affine(outer_lo, d, geometry), affine(outer_hi, d, geometry)
        require(np.all(lo < hi), 'Crossed layer fronts')
        for name, rows in layer.items():
            axis, inward = WALLS[name]
            t = [j for j in range(3) if j != axis]
            plane = (lo if inward > 0 else hi)[axis]
            incidence, rim = defaultdict(list), defaultdict(list)
            for f, owner in rows:
                v = faces[f]
                q = xyz[v]
                require(np.all(q[:, axis] == plane) and np.all((q[:, t] >= lo[t]) & (q[:, t] <= hi[t]))
                        and (-inward if a[f] == owner else inward) * r.face_vectors(q)[0, axis] > 0,
                        f'Off-plane, folded or out-of-bounds front: {name}, face {f + 1}')
                owner_cycle = v if a[f] == owner else v[::-1]
                for u, w in r.edges(owner_cycle):
                    incidence[min(u, w), max(u, w)].append(u < w)
            for (u, v), winding in incidence.items():
                if len(winding) == 2 and winding[0] != winding[1]:
                    continue
                require(len(winding) == 1, 'Nonmanifold or inconsistently wound layer front')
                sides = [(j, limit) for j in t for limit in (lo[j], hi[j])
                         if xyz[u, j] == xyz[v, j] == limit]
                require(len(sides) == 1, 'Front perimeter edge is not on one rectangle side')
                j, limit = sides[0]
                other = next(k for k in t if k != j)
                rim[j, limit, other].append(tuple(sorted((xyz[u, other], xyz[v, other]))))
            require(len(rim) == 4, 'Incomplete front perimeter')
            for (_, _, other), spans in rim.items():
                end = lo[other]
                for begin, stop in sorted(spans):
                    require(begin == end and stop > begin, 'Gap or overlap in front perimeter')
                    end = stop
                require(end == hi[other], 'Short front perimeter')


def _check_prisms(p, before, groups, count, geometry):
    by_cell = [[] for _ in range(count)]
    signed, scale = np.zeros(count), np.zeros(count)
    center = np.asarray(geometry['center_mm'], dtype=float)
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
                and np.all(np.einsum('ij,ij->i', area, old) > 0), 'Degenerate or reversed wedge face')
        flux = np.einsum('ij,ij->i', area, q[:, 0] - center)
        for owner, sense in ((a, -1), (b, 1)):
            present = owner > 0
            signed += np.bincount(owner[present] - 1, sense * flux[present], minlength=count)
            scale += np.bincount(owner[present] - 1, abs(flux[present]), minlength=count)
        for v, c0, c1 in rows:
            by_cell[c0 - 1].append(v)
            if c1:
                by_cell[c1 - 1].append(v[::-1])
    require(np.all(signed > EPS * scale), 'Nonpositive or unresolved inward-C0 fan volume')
    for fs in by_cell:
        require(sorted(map(len, fs)) == [3, 3, 4, 4, 4] and len({u for v in fs for u in v}) == 6,
                'Invalid retained wedge incidence')
        c.closed(fs)
    return float(signed.min() / 6)


def _check_ends(p, groups, geometry):
    lo, hi = _limits(geometry)
    rectangle = box(lo[1], lo[2], hi[1], hi[2])
    for name in ENDS:
        x = _plane(geometry, name)[1]
        outward = OUTSIDE[name][1]
        polys = []
        for suffix in ('-quad:1', ''):
            for ids, *_ in groups[name + suffix]:
                q = p[list(ids)]
                normal = r.face_vectors(q).sum(axis=0)[0]
                require(np.all(q[:, 0] == x) and normal * outward * (-1 if suffix else 1) > 0,
                        f'Nonplanar or wrongly wound {name} ring/CAD patch')
                poly = Polygon(q[:, 1:])
                require(poly.is_valid and poly.area > 0 and rectangle.covers(poly), f'Invalid {name} polygon')
                polys.append(poly)
        union = unary_union(polys)
        require(union.equals(rectangle) and abs(fsum(p.area for p in polys) - union.area)
                <= EPS * rectangle.area, f'{name} has overlap, a gap or a hole')


def _construct(source, surface, out, geometry):
    inputs = audited_inputs(source, surface, geometry)
    return _construct_mesh(*inputs, out, geometry)


def _construct_mesh(mesh, cad, cad_faces, counts, by_xyz, out, geometry):
    frame = _verified_frame(mesh, cad, cad_faces, geometry)
    xyz, _, faces, cells, a, b, boundary, bases, types = mesh
    fronts, layers, block, caps, nodes, wall = recover(faces, cells, a, b, boundary, bases, types, geometry)
    nwall = sum(counts.values())
    require(len(caps) == nwall and len(block) == 3 * nwall and wall == set(by_xyz.values()),
            'Recovered block and active CAD census disagree')
    after = xyz.copy()
    node_id = {u: i for i, u in enumerate(nodes)}
    paths = []
    for k, (d, layer) in enumerate(zip(DEPTHS, layers), 1):
        for u, v in sorted(layer.items()):
            after[v] = affine(xyz[u], d, frame)
            paths.append((u + 1, k, v + 1, node_id[v] + 1))
    _check_fronts(after, faces, a, fronts, frame)
    cm = {cell: i for i, cell in enumerate(block, 1)}
    groups = {name: [] for name in ZONES}
    walls = {f: name for name, ids in bases.items() for f in ids}
    end_at = {_plane(geometry, name): name for name in ENDS}
    for f in sorted({f for cell in block for f in cells[cell]}):
        c0, c1 = cm.get(a[f], 0), cm.get(b[f], 0)
        v = tuple(node_id[u] for u in faces[f])
        if not c0:
            v, c0, c1 = v[::-1], c1, c0
        require(c0 and c0 != c1, 'Invalid retained face owners')
        if f in walls:
            name = walls[f]
            require(not c1 and c0 == cm[a[f]], 'Changed retained wall owner')
        elif f in caps:
            name = 'prism-cap'
            require(not c1 and f not in boundary and min(a[f], b[f]) >= 0 and len(v) == 3,
                    'Third cap must separate retained and discarded cells')
        elif c1:
            require(f not in boundary, 'Boundary face has two retained owners')
            name = 'interior'
        else:
            end = end_at.get(boundary.get(f))
            require(end is not None and len(v) == 4, 'Unexpected exposed wedge face')
            name = end + '-quad:1'
        groups[name].append((v, c0, c1, f + 1, 0))
    lo, hi = _limits(frame)
    points, endmap = list(after[nodes]), {}
    for name in ENDS:
        rim = _cad_end_rim(cad_faces[name])
        for fid, v in cad_faces[name]:
            for u in v:
                if u in endmap:
                    continue
                q = cad[u]
                require(np.all((q[1:] >= lo[1:]) & (q[1:] <= hi[1:])), f'CAD {name} node outside its rectangle')
                target = affine(q, DEPTHS[-1], frame)
                if u in rim:
                    root = by_xyz.get(tuple(q))
                    require(root is not None, 'CAD end rim node has no exact native wall ancestor')
                    j = node_id[layers[-1][root]]
                    require(np.array_equal(points[j], target), 'Exact affine end rim mismatch')
                else:
                    j = len(points)
                    points.append(target)
                endmap[u] = j
            groups[name].append((tuple(endmap[u] for u in v), 0, 0, 0, fid))
    p = np.asarray(points)
    rows = [row for group in groups.values() for row in group]
    require(all(groups.values()) and len({tuple(sorted(v)) for v, *_ in rows}) == len(rows),
            'Empty transfer group or duplicate shell face')
    require(np.isfinite(p).all() and np.array_equal(p.min(axis=0), lo)
            and np.array_equal(p.max(axis=0), hi), 'Incorrect shell bounds in mm')
    c.closed([row[0] for name in ('prism-cap', *ENDS) for row in groups[name]], cavity=True)
    _check_ends(p, groups, frame)
    minimum = _check_prisms(p, xyz[nodes], groups, len(block), frame)
    metres = p * .001
    require(np.array_equal(metres.min(axis=0), lo * .001) and np.array_equal(metres.max(axis=0), hi * .001)
            and len({tuple(q) for q in metres}) == len(p), 'Invalid SI transfer or coincident shell nodes')
    ancestry = np.asarray(paths, dtype=np.int64)
    np.savez_compressed(out / 'lineage.npz', source_cell_id=np.asarray(block) + 1,
                        new_cell_id=list(cm.values()), source_node_id=np.asarray(nodes) + 1,
                        new_node_id=np.arange(1, len(nodes) + 1), origin_wall_node_id=ancestry[:, 0],
                        layer=ancestry[:, 1], descendant_source_node_id=ancestry[:, 2],
                        descendant_new_node_id=ancestry[:, 3], new_face_id=np.arange(1, len(rows) + 1),
                        source_face_id=[row[3] for row in rows], cad_face_id=[row[4] for row in rows],
                        cad_end_node_id=[u + 1 for u in endmap],
                        cad_end_new_node_id=[j + 1 for j in endmap.values()])
    c.write_ascii(out / 'shell.msh', metres, groups, len(block))
    return dict(status='unqualified_candidate', acceptance=False, qualified=False,
                input_units='mm', output_units='m', extents_m=metres.max(axis=0).tolist(),
                cumulative_depths_mm=DEPTHS, prism_cells=len(block), retained_core_cells=0,
                total_wall_faces=nwall, wall_face_counts=counts, third_caps=len(caps),
                face_counts={name: len(v) for name, v in groups.items()},
                minimum_python_inward_c0_fan_volume_mm3=minimum,
                end_discretization_change='Native end-ring quads and inward-mapped active CAD end triangles.',
                pending=['Native shell read and quality checks', 'Core regeneration without layer growth',
                         'Fresh solver and independent layer/lineage acceptance'])


def run(source, surface, source_sha256, surface_sha256, out_dir, geometry):
    require(__debug__, 'Optimized Python disables checks in legacy dependencies')
    _validate(geometry)
    geometry_sha256 = geometry_digest(geometry)
    cad_path, report_path = _geometry_files(geometry)
    src, surf, out = map(r.no_links, (source, surface, out_dir))
    files = (src, surf, cad_path, report_path)
    require(all(p.is_file() for p in files) and not any(
        p.samefile(q) for i, p in enumerate(files) for q in files[:i]), 'Expected distinct native inputs')
    expected = source_sha256, surface_sha256
    require(all(isinstance(s, str) and re.fullmatch('[0-9a-f]{64}', s) for s in expected),
            'Expected lowercase SHA-256 input digests')
    src_ref, surf_ref = _reference(src), _reference(surf)
    require((src_ref['sha256'], surf_ref['sha256']) == expected, 'Scaffold or surface SHA-256 mismatch')
    out.mkdir(parents=True, exist_ok=False)
    try:
        try:
            result = _construct(src, surf, out, geometry)
        finally:
            require(geometry_digest(geometry) == geometry_sha256, 'Geometry changed during construction')
            _geometry_files(geometry)
            _check_reference(src_ref)
            _check_reference(surf_ref)
        shell_ref, lineage_ref = (_reference(out / name) for name in ('shell.msh', 'lineage.npz'))
        result.update(schema='am04-shell-construction-v1', geometry_sha256=geometry_sha256,
                      source=src_ref, surface=surf_ref, shell=shell_ref, lineage=lineage_ref,
                      source_sha256=source_sha256, surface_sha256=surface_sha256,
                      candidate_sha256=shell_ref['sha256'], lineage_sha256=lineage_ref['sha256'])
        r.report(out, 'construction.json', result)
        return result
    except Exception as exc:
        r.report(out, 'failure.json', dict(status='unqualified', acceptance=False,
                 error=f'{type(exc).__name__}: {exc}', candidate_retained=(out / 'shell.msh').is_file()))
        raise
