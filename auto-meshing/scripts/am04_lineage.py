"""Independently replay the active CAD surface, native shell, and final lineage.

The source-to-shell comparison is exact after the prescribed affine map and
one mm-to-m conversion. The solver comparison uses the legacy unique-node
match and its unchanged metre tolerance. No mesh is normalized or rescaled.
"""
import json
import re

import numpy as np

import am04_shell as s
from inspect_v221_solver_mesh import read_solver_mesh
import repair_native_duct_offsets as r
from verify_native_affine_lineage import (
    _mapping, _match, _rows, _topology, _unique, _verify_face_owners,
)

need = r.require
HEX = r'([0-9a-f]+)'


def _shell_ascii(path, ncell):
    """Read only the explicit Fluent transfer grammar, with no implicit zones."""
    with path.open(encoding='ascii') as stream:
        def take(pattern):
            match = re.fullmatch(pattern, stream.readline().rstrip('\r\n'))
            need(match is not None, f'Invalid shell ASCII record; expected {pattern}')
            return match.groups()

        def total(code):
            return int(take(rf'\({code} \(0 1 {HEX} 0\)\)')[0], 16)

        take(r'\(0 "[^"\r\n]*"\)')
        take(r'\(2 3\)')
        nv = int(take(rf'\(10 \(0 1 {HEX} 0 3\)\)')[0], 16)
        stored_nv = int(take(rf'\(10 \(1 1 {HEX} 1 3\)\(')[0], 16)
        need(nv == stored_nv and nv > 0, 'Inconsistent shell node headers')
        points = []
        for _ in range(nv):
            row = stream.readline().split()
            need(len(row) == 3, 'Invalid shell coordinate row')
            points.append([float(x) for x in row])
        take(r'\)\)')
        xyz = np.asarray(points, dtype=float)
        need(np.isfinite(xyz).all() and len(set(map(tuple, xyz))) == nv,
             'Nonfinite or nonunique shell coordinates')
        declared_cells = total(12)
        wedges = int(take(rf'\(12 \(2 1 {HEX} 1 6\)\)')[0], 16)
        need(declared_cells == wedges == ncell and ncell > 0, 'Wrong shell wedge census or type')
        nf = total(13)
        faces, a, b, sections, ids = [], [], [], [], set()
        for _ in s.ZONES:
            zid, lo, hi, kind = (int(x, 16) for x in take(
                rf'\(13 \({HEX} {HEX} {HEX} {HEX} 0\)\('))
            need(zid >= 3 and zid not in ids and lo == len(faces) + 1 and lo <= hi <= nf,
                 'Invalid shell face partition')
            ids.add(zid)
            sections.append((zid, lo, hi, kind))
            for _ in range(lo, hi + 1):
                tokens = stream.readline().split()
                need(all(re.fullmatch(HEX, token) for token in tokens), 'Invalid shell face integer')
                row = [int(x, 16) for x in tokens]
                need(row and row[0] in (3, 4) and len(row) == row[0] + 3, 'Invalid shell face arity')
                face, c0, c1 = tuple(row[1:-2]), row[-2], row[-1]
                need(len(set(face)) == len(face) and min(face) >= 1 and max(face) <= nv,
                     'Invalid shell face nodes')
                need(max(c0, c1) <= ncell and (c0 != c1 or c0 == 0), 'Invalid shell face owners')
                faces.append(face)
                a.append(c0)
                b.append(c1)
            take(r'\)\)')
        need(len(faces) == nf and len({tuple(sorted(f)) for f in faces}) == nf,
             'Incomplete or duplicate shell face census')
        take(r'\(45 \(2 fluid prism-cells-1\)\(\)\)')
        names, counts, group = set(), {}, [None] * nf
        for zid, lo, hi, kind in sections:
            id_text, label, name = take(r'\(45 \(([0-9]+) ([^ ()]+) ([^ ()]+)\)\(\)\)')
            need(int(id_text) == zid and name not in names and s.ZONES.get(name) == (kind, label),
                 'Wrong shell face zone identity or type')
            names.add(name)
            counts[name] = hi - lo + 1
            group[lo - 1:hi] = [name] * counts[name]
        need(names == set(s.ZONES) and not stream.read().strip(), 'Missing or trailing shell records')
    return xyz, faces, a, b, group, counts


def _same_cycle(a, b):
    return len(a) == len(b) and any(a == b[k:] + b[:k] for k in range(len(b)))


def _check_final_cycle(source, final, source_owner_is_c0, final_owner_is_c0, fid):
    """Compare raw cycles in the orientation of the same traced wedge."""
    if source_owner_is_c0 != final_owner_is_c0:
        final = final[::-1]
    need(_same_cycle(source, final), f'Final face cyclic connectivity changed: source face {fid}')


def _replay_shell(shell, lineage, recovered, mesh, cad_xyz, cad_faces, by_xyz, geometry):
    frame = s._verified_frame(mesh, cad_xyz, cad_faces, geometry)
    xyz, _, faces, cells, c0, c1, boundary, bases, _ = mesh
    _, layers, block, caps, nodes, _ = recovered
    source_faces = {f for cell in block for f in cells[cell]}
    base_names = {f: name for name, ids in bases.items() for f in ids}
    end_planes = {s._plane(geometry, name): name for name in s.ENDS}
    cad_ends = {fid: (name, face) for name in s.ENDS for fid, face in cad_faces[name]}
    expected_paths = {(u + 1, k, v + 1) for k, layer in enumerate(layers, 1) for u, v in layer.items()}
    sx, sf, sa, sb, groups, counts = _shell_ascii(shell, len(block))
    with np.load(lineage, allow_pickle=False) as data:
        cm = _mapping(data, 'cell', set(block))
        nm = _mapping(data, 'node', set(nodes))
        paths = _rows(data, 'origin_wall_node_id', 'layer', 'descendant_source_node_id',
                      'descendant_new_node_id')
        face_rows = _rows(data, 'source_face_id', 'new_face_id', 'cad_face_id')
        end_rows = _rows(data, 'cad_end_node_id', 'cad_end_new_node_id')
    need(len(paths) == len(expected_paths) and {(o, k, v) for o, k, v, _ in paths} == expected_paths
         and all(nm.get(v - 1) == j for _, _, v, j in paths), 'Recorded descendant ancestry mismatch')
    need(len(face_rows) == len(sf) and {j for _, j, _ in face_rows} == set(range(1, len(sf) + 1))
         and all((f > 0 and cad == 0) or (f == 0 and cad > 0) for f, _, cad in face_rows),
         'Invalid shell face ancestry partition')
    native_ids = [old - 1 for old, _, _ in face_rows if old]
    cad_ids = [cad for old, _, cad in face_rows if not old]
    need(len(native_ids) == len(source_faces) and set(native_ids) == source_faces
         and len(cad_ids) == len(cad_ends) and set(cad_ids) == set(cad_ends), 'Incomplete shell face ancestry')
    mm = xyz[nodes].copy()
    pos = {u: k for k, u in enumerate(nodes)}
    for d, layer in zip(s.DEPTHS, layers):
        mm[[pos[v] for v in layer.values()]] = s.affine(xyz[list(layer)], d, frame)
    need(len(sx) >= len(nm) and np.array_equal(sx[[nm[u] - 1 for u in nodes]], mm * .001),
         'Shell coordinates disagree with exact native wall and affine descendant ancestry')

    endmap = {u - 1: j for u, j in end_rows}
    expected_ends = {u for _, face in cad_ends.values() for u in face}
    shell_nodes = set(nm.values())
    need(len(endmap) == len(end_rows) == len(set(endmap.values())) and set(endmap) == expected_ends
         and shell_nodes | set(endmap.values()) == set(range(1, len(sx) + 1)),
         'Invalid CAD end-node ancestry bijection or unaccounted shell nodes')
    rim = set().union(*(s._cad_end_rim(cad_faces[name]) for name in s.ENDS))
    for u, j in endmap.items():
        q = cad_xyz[u]
        need(np.array_equal(sx[j - 1], s.affine(q, s.DEPTHS[-1], frame) * .001),
             'CAD end-node SI coordinate mismatch')
        if u in rim:
            root = by_xyz.get(tuple(q))
            need(root in layers[-1] and nm[layers[-1][root]] == j, 'CAD end rim loses native cap ancestry')
        else:
            need(j not in shell_nodes, 'CAD end interior improperly aliases a native wedge node')

    ring_names = {}
    for old, new, cad in face_rows:
        i = new - 1
        if not old:
            name, face = cad_ends[cad]
            need(groups[i] == name and sa[i] == sb[i] == 0
                 and _same_cycle(sf[i], tuple(endmap[u] for u in face)), 'CAD end-patch face ancestry mismatch')
            continue
        f = old - 1
        p, q = cm.get(c0[f], 0), cm.get(c1[f], 0)
        face = tuple(nm[u] for u in faces[f])
        if not p:
            p, q, face = q, p, face[::-1]
        if f in base_names:
            name = base_names[f]
        elif f in caps:
            name = 'prism-cap'
        elif q:
            name = 'interior'
        else:
            end = end_planes.get(boundary.get(f))
            need(end is not None and len(face) == 4, 'Unexpected exposed native wedge face')
            ring_names[f] = end
            name = end + '-quad:1'
        need(groups[i] == name and p > 0 and (sa[i], sb[i]) == (p, q) and _same_cycle(sf[i], face),
             f'Shell face winding, group, connectivity or owners changed: source face {old}')
    return sx, nm, source_faces, base_names, ring_names, cad_ends, endmap, counts


def _final_zones(mesh, nface):
    labels, interior = [None] * nface, np.zeros(nface, dtype=bool)
    for zone in mesh['zones']:
        lo, hi = int(zone['first']) - 1, int(zone['last'])
        need(0 <= lo < hi <= nface and all(x is None for x in labels[lo:hi]), 'Invalid final face-zone partition')
        labels[lo:hi] = [zone['name']] * (hi - lo)
        if zone['zone_type'] in (2, 15):
            interior[lo:hi] = True
    need(None not in labels, 'Incomplete final face-zone partition')
    return labels, interior


def verify(source_path, construction_dir, final_path, manifest_path, geometry):
    from am04_inspect import inspect_solver_mesh

    need(__debug__, 'Optimized Python disables checks in legacy dependencies')
    s._validate(geometry)
    digest = s.geometry_digest(geometry)
    geometry_files = s._geometry_files(geometry)
    source, directory, final, manifest = map(r.no_links, (source_path, construction_dir, final_path, manifest_path))
    proof, shell, lineage = (directory / filename for filename in ('construction.json', 'shell.msh', 'lineage.npz'))
    refs = {p: s._reference(p) for p in (source, proof, shell, lineage, final, manifest)}
    meta = json.loads(proof.read_text(encoding='utf-8'))
    required = dict(schema='am04-shell-construction-v1', status='unqualified_candidate',
                    geometry_sha256=digest, acceptance=False, qualified=False, retained_core_cells=0,
                    source=refs[source], shell=refs[shell], lineage=refs[lineage],
                    source_sha256=refs[source]['sha256'], candidate_sha256=refs[shell]['sha256'],
                    lineage_sha256=refs[lineage]['sha256'], cumulative_depths_mm=list(s.DEPTHS))
    need(all(meta.get(k) == v for k, v in required.items()), 'Construction proof or geometry identity mismatch')
    surface = s._check_reference(meta['surface'])
    need(meta['surface']['sha256'] == meta.get('surface_sha256'), 'Inconsistent surface binding')
    refs[surface] = meta['surface']
    inputs = [source, surface, proof, shell, lineage, final, manifest, *geometry_files]
    need(not any(p.samefile(q) for i, p in enumerate(inputs) for q in inputs[:i]),
         'Unexpected alias among lineage verification inputs')
    saved = json.loads(manifest.read_text(encoding='utf-8'))
    final_sha = refs[final]['sha256']
    need(all(saved.get(k) == final_sha for k in ('mesh_sha256_before_reopen', 'mesh_sha256_after_reopen')),
         'Final native reopen manifest does not bind the final mesh')
    need(inspect_solver_mesh(final, manifest, geometry)['passed'] is True, 'Final native inspection failed')

    native_mesh, cad_xyz, cad_faces, counts, by_xyz = s.audited_inputs(source, surface, geometry)
    _, _, faces, cells, c0, c1, boundary, bases, types = native_mesh
    recovered = s.recover(faces, cells, c0, c1, boundary, bases, types, geometry)
    _, _, block, caps, _, _ = recovered
    nwall = sum(counts.values())
    need(nwall > 0 and len(block) == 3 * nwall and len(caps) == nwall
         and meta.get('prism_cells') == len(block) and meta.get('third_caps') == len(caps)
         and meta.get('total_wall_faces') == nwall and meta.get('wall_face_counts') == counts,
         'Construction metadata and independently recovered active CAD census disagree')
    sx, nm, source_faces, base_names, ring_names, cad_ends, endmap, shell_counts = _replay_shell(
        shell, lineage, recovered, native_mesh, cad_xyz, cad_faces, by_xyz, geometry)
    need(shell_counts == meta.get('face_counts'), 'Declared and read shell face groups disagree')

    mesh = read_solver_mesh(final)
    fx, ff, cf, a, b, ct = _topology(mesh)
    ids, displacement = _match(sx, fx)

    def cycle(f):
        return tuple(ids[nm[u] - 1] for u in faces[f])

    def key(f):
        return tuple(sorted(cycle(f)))

    wedges = _unique((frozenset(u for f in cf[i] for u in ff[f]), i + 1) for i in np.flatnonzero(ct == 6))
    matched = {}
    for cell in block:
        want = sorted(key(f) for f in cells[cell])
        nodes = frozenset(u for face in want for u in face)
        j = wedges.get(nodes)
        need(len(nodes) == 6 and sorted(map(len, want)) == [3, 3, 4, 4, 4] and j is not None
             and sorted(ff[f] for f in cf[j - 1]) == want,
             f'Final wedge five-face multiset mismatch: source cell {cell + 1}')
        matched[cell] = j
    block_ids = set(matched.values())
    need(len(block_ids) == len(block), 'Final wedge matches are not injective')

    labels, interior = _final_zones(mesh, len(ff))
    observed_walls = {}
    for z in mesh['zones']:
        if z['zone_type'] in (3, '3', 'wall'):
            name = z['name']
            need(name not in observed_walls, 'Duplicate final wall zone name')
            observed_walls[name] = sorted(ff[z['first'] - 1:z['last']])
    want_walls = {name: sorted(key(f) for f in fs) for name, fs in bases.items()}
    wall_keys = [k for ks in want_walls.values() for k in ks]
    need(len(wall_keys) == len(set(wall_keys)) == nwall and observed_walls == want_walls,
         'Final wall triangle multiset differs from original active CAD walls')
    incidence = _verify_face_owners(source_faces, set(base_names), key, c0, c1, matched, ff, a, b)
    retained_keys = {key(f) for f in source_faces}
    need(len(retained_keys) == len(source_faces), 'Nonunique retained face keys')
    index = _unique((k, i) for i, k in enumerate(ff) if k in retained_keys)
    final_nodes = np.asarray(mesh['ids'])
    offsets = np.r_[0, np.cumsum(mesh['nn'], dtype=np.int64)]
    for f in source_faces:
        i = index.get(key(f))
        need(i is not None, f'Missing or duplicate final retained face: source face {f + 1}')
        owners = {matched[j] for j in (c0[f], c1[f]) if j in matched}
        got = {a[i], b[i]}
        if f in caps:
            need(interior[i] and b[i] != 0 and len(owners) == 1 and got & block_ids == owners
                 and len(got - block_ids) == 1, f'Third cap lacks its exact wedge/core owners: face {f + 1}')
        elif f in ring_names:
            need(labels[i] == ring_names[f] and len(owners) == 1 and got == owners | {0},
                 f'End-ring owner or zone changed: face {f + 1}')
        elif f not in base_names:
            need(interior[i] and len(owners) == 2 and got == owners, f'Final shared layer owner pair changed: face {f + 1}')
        owner = c0[f] if c0[f] in matched else c1[f]
        raw = tuple(final_nodes[offsets[i]:offsets[i + 1]])
        _check_final_cycle(cycle(f), raw, c0[f] == owner, a[i] == matched[owner], f + 1)
    # The final end triangulation may change. Every CAD-derived transfer node
    # must still match uniquely and be used by a face of its own final end.
    end_nodes = {name: set() for name in s.ENDS}
    for i, name in enumerate(labels):
        if name in end_nodes:
            end_nodes[name].update(ff[i])
    for name, face in cad_ends.values():
        need(all(ids[endmap[u] - 1] in end_nodes[name] for u in face), f'Lost CAD {name} node ancestry in final mesh')

    need(s.geometry_digest(geometry) == digest, 'Geometry changed during verification')
    s._geometry_files(geometry)
    for ref in refs.values():
        s._check_reference(ref)
    return dict(status='passed', scope='active CAD surface, native affine shell and final solver lineage',
                geometry_sha256=digest, face_incidence=incidence,
                verifier_sha256=r.sha(__file__), preserved_native_wedges=len(block), preserved_wall_faces=nwall,
                wall_face_counts=counts, shared_third_caps=len(caps), preserved_end_ring_faces=len(ring_names),
                matched_cad_end_nodes=len(endmap), all_caps_have_regenerated_core_neighbor=True,
                source_mesh_sha256=refs[source]['sha256'], surface_sha256=refs[surface]['sha256'],
                shell_sha256=refs[shell]['sha256'], lineage_sha256=refs[lineage]['sha256'], final_mesh_sha256=final_sha,
                maximum_node_displacement_m=displacement, unchanged_base_wall=True)
