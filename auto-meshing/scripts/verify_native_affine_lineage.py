import argparse
import json
import re
from pathlib import Path

import h5py
import numpy as np
import repair_native_duct_offsets as r
import construct_native_affine_shell as c
from inspect_v221_solver_mesh import inspect_solver_mesh, read_solver_mesh

WEDGES, CAPS, TOL = 45420, 15140, 1e-12


def _need(ok, message):
    if not ok:
        raise ValueError(message)


def _unique(pairs):
    index = {}
    for key, value in pairs:
        index[key] = None if key in index else value
    return index


def _verify_face_owners(source_faces, base_faces, key, c0, c1, matched, final_keys, a, b):
    expected = {}
    for f in source_faces | base_faces:
        owners = {matched[j] for j in (c0[f], c1[f]) if j in matched}
        if f in base_faces:
            _need(len(owners) == 1, f"Expected one recovered base wall owner: {f + 1}")
            owners.add(0)
        elif len(owners) != 2:
            continue
        expected[f] = key(f), owners

    keys = {k for k, _ in expected.values()}
    index = _unique((k, i) for i, k in enumerate(final_keys) if k in keys)
    for f, (k, owners) in expected.items():
        i = index.get(k)
        _need(i is not None, f"Missing or duplicate final face for source face {f + 1}")
        _need({a[i], b[i]} == owners, f"Final face owner mismatch for source face {f + 1}")

    return {"shared_layer_internal_faces": len(expected) - len(base_faces),
            "base_wall_owner_faces": len(base_faces),
            "unique_final_faces_and_exact_owner_pairs": True}

def _rows(data, *fields):
    arrays = [data[k] for k in fields]
    _need(all(a.ndim == 1 and a.dtype.kind in "iu" and a.shape == arrays[0].shape
              for a in arrays), f"Invalid lineage columns: {fields}")
    return list(zip(*(a.tolist() for a in arrays)))


def _mapping(data, kind, recovered):
    rows = _rows(data, f"source_{kind}_id", f"new_{kind}_id")
    result = {old - 1: new for old, new in rows}
    n = len(recovered)
    _need(len(rows) == n and result.keys() == recovered and
          set(result.values()) == set(range(1, n + 1)), f"Invalid {kind} lineage bijection")
    return result


def _topology(m):
    xyz, nn, ids, a, b, ct = (np.asarray(m[k]) for k in ("xyz", "nn", "ids", "c0", "c1", "ct"))
    nf, nc = m["nface"], m["ncell"]
    _need(xyz.ndim == 2 and xyz.shape[1] == 3 and np.isfinite(xyz).all(),
          "Invalid native coordinates")
    _need(nn.shape == a.shape == b.shape == (nf,) and ct.shape == (nc,) and
          ids.ndim == 1 and np.all(nn >= 3) and nn.sum() == len(ids) and
          np.all((ids >= 1) & (ids <= len(xyz))), "Invalid native connectivity dimensions or nodes")
    _need(np.all((a >= 1) & (a <= nc) & (b >= 0) & (b <= nc) & (a != b)),
          "Invalid native face owners")
    offsets = np.r_[0, np.cumsum(nn, dtype=np.int64)]
    keys, cell_faces = [], [[] for _ in range(nc)]
    for f, (i, j) in enumerate(zip(a, b)):
        key = tuple(sorted(ids[offsets[f]:offsets[f + 1]].tolist()))
        _need(len(set(key)) == len(key), "Repeated node on native face")
        keys.append(key)
        cell_faces[i - 1].append(f)
        if j:
            cell_faces[j - 1].append(f)
    return xyz, keys, cell_faces, a, b, ct


def _match(expected, xyz):
    exact = _unique((tuple(p), i) for i, p in enumerate(xyz, 1))
    keys = list(map(tuple, expected))
    rounded = (_unique((tuple(p), i) for i, p in enumerate(np.rint(xyz / TOL), 1))
               if any(k not in exact for k in keys) else {})
    ids = [exact[k] if k in exact else rounded.get(tuple(np.rint(p / TOL)))
           for k, p in zip(keys, expected)]
    _need(None not in ids and len(set(ids)) == len(ids), "Missing or ambiguous final layer node")
    displacement = float(np.max(np.abs(xyz[np.asarray(ids) - 1] - expected)))
    _need(displacement <= TOL, "Final layer coordinate displacement exceeds tolerance")
    return ids, displacement


def _shell_ascii(path):
    """Independently parse the small, explicit Fluent ASCII transfer schema."""
    text=path.read_text(encoding='ascii')
    coordinates=re.findall(r'\(10 \(1 1 ([0-9a-f]+) 1 3\)\(\n(.*?)\n\)\)',text,re.S)
    _need(len(coordinates)==1,'Missing unique ASCII node section')
    end,body=coordinates[0]; xyz=np.array([[float(v) for v in row.split()] for row in body.splitlines()])
    _need(xyz.shape==(int(end,16),3) and np.isfinite(xyz).all(),'ASCII node count or values')
    rows=re.findall(r'\(13 \(([0-9a-f]+) ([0-9a-f]+) ([0-9a-f]+) ([0-9a-f]+) 0\)\(\n(.*?)\n\)\)',text,re.S)
    faces=[];a=[];b=[];next_face=1;zones=set()
    for zid,lo,hi,typ,body in rows:
        lo,hi,zid=int(lo,16),int(hi,16),int(zid,16)
        entries=[[int(v,16) for v in line.split()] for line in body.splitlines()]
        _need(zid not in zones and lo==next_face and hi-lo+1==len(entries),'ASCII face partition')
        zones.add(zid);next_face=hi+1
        for row in entries:
            _need(row[0] in (3,4) and len(row)==row[0]+3,'ASCII face arity')
            face=tuple(sorted(row[1:-2]))
            _need(len(set(face))==len(face) and min(face)>=1 and max(face)<=len(xyz),'ASCII face nodes')
            faces.append(face);a.append(row[-2]);b.append(row[-1])
    total=re.findall(r'\(13 \(0 1 ([0-9a-f]+) 0\)\)',text)
    cells=re.findall(r'\(12 \(2 1 ([0-9a-f]+) 1 6\)\)',text)
    _need(len(total)==len(cells)==1 and int(total[0],16)==len(faces)
          and int(cells[0],16)==WEDGES and len(zones)==10,'ASCII totals or wedge type')
    _need(all(0<=v<=WEDGES for v in a+b),'ASCII cell owners')
    return xyz,faces,np.asarray(a),np.asarray(b)


def verify(source_path, construction_dir, final_path, manifest_path) -> dict:
    source, directory, final, manifest = map(Path, (source_path, construction_dir, final_path, manifest_path))
    proof, shell, lineage = (directory / n for n in ("construction.json", "shell.msh", "lineage.npz"))
    hashes = {p: r.sha(p) for p in (source, proof, shell, lineage, final, manifest)}
    meta = json.loads(proof.read_text(encoding="utf-8"))
    required = dict(source_sha256=hashes[source], candidate_sha256=hashes[shell], prism_cells=WEDGES,
                    retained_core_cells=0, status="unqualified_candidate")
    _need(all(meta.get(k) == v for k, v in required.items()), "Construction proof mismatch")
    surface=source.parent/r.native_helper().SURFACE
    _need(surface.is_file() and r.sha(surface)==meta['surface_sha256'], 'Source surface identity mismatch')
    hashes[surface]=meta['surface_sha256']
    saved = json.loads(manifest.read_text(encoding="utf-8"))
    _need(all(saved.get(k) == hashes[final] for k in ("mesh_sha256_before_reopen", "mesh_sha256_after_reopen")),
          "Final manifest mesh hash mismatch")
    _need(inspect_solver_mesh(final, manifest)['passed'] is True, "Final native inspection failed")

    with h5py.File(source, "r") as h5:
        xyz, _, faces, cells, c0, c1, boundary, bases, types = r.load_mesh(r.native_helper(), h5)
    _, layers, block, caps, nodes, wall = c.recover(faces, cells, c0, c1, boundary, bases, types)
    _need(len(block) == WEDGES and len(caps) == CAPS and len(layers) == len(c.DEPTHS) == 3,
          "Recovered layer counts mismatch")
    wall, nodes = set(wall), list(nodes)
    source_faces = {f for cell in block for f in cells[cell]}
    paths = {(o + 1, k, n + 1) for k, layer in enumerate(layers, 1) for o, n in layer.items()}
    descendants = {n - 1 for _, _, n in paths}
    _need(all(set(layer) == wall for layer in layers) and len(descendants) == len(paths) and
          not wall & descendants and wall | descendants == set(nodes), "Invalid recovered layer paths")
    with np.load(lineage, allow_pickle=False) as data:
        cm = _mapping(data, "cell", set(block))
        nm = _mapping(data, "node", set(nodes))
        face_rows=_rows(data,'source_face_id','new_face_id','cad_face_id')
        _need(all((old>0 and cad_id==0) or (old==0 and cad_id>0) for old,_,cad_id in face_rows),
              'Invalid face provenance tag')
        fm={old-1:new for old,new,cad_id in face_rows if old>0}
        _need(len(fm)==len(source_faces)==sum(old>0 for old,_,_ in face_rows)
              and set(fm)==source_faces and set(new for _,new,_ in face_rows)==set(range(1,len(face_rows)+1)),
              'Face ancestry mismatch')
        end_rows=_rows(data,'cad_end_node_id','cad_end_new_node_id')
        rows = _rows(data, "origin_wall_node_id", "layer", "descendant_source_node_id", "descendant_new_node_id")
    _need(len(rows) == len(paths) and {(o, k, n) for o, k, n, _ in rows} == paths and
          all(nm.get(n - 1) == new for _, _, n, new in rows), "Construction descendant lineage mismatch")

    pos = {n: i for i, n in enumerate(nodes)}
    mm = np.array(xyz[nodes], dtype=float, copy=True)
    for layer, depth in zip(layers, c.DEPTHS):
        mm[[pos[n] for n in layer.values()]] = c.affine(xyz[list(layer)], depth)
    expected = mm * .001

    sx,sf,sa,sb=_shell_ascii(shell)
    _need(len(sf)==len(face_rows),'ASCII face ancestry count')
    ordered = sx[np.array([nm[n] for n in nodes]) - 1]
    _need(np.array_equal(ordered, expected), "Constructed shell SI node lineage mismatch")
    for f, new in fm.items():
        i = new - 1
        owners = {cm[k] for k in (c0[f], c1[f]) if k in cm}
        _need(sf[i] == tuple(sorted(nm[n] for n in faces[f])) and
              ({sa[i], sb[i]} - {0}) == owners, f"Constructed shell face lineage mismatch: {f + 1}")
    cad_xyz,cad_faces=c.cad_surface(surface)
    endmap={old-1:new for old,new in end_rows}
    expected_endfaces={fid:vs for name in ('inlet','outlet') for fid,vs in cad_faces[name]}
    _need(len(endmap)==len(end_rows) and set(endmap)=={v for vs in expected_endfaces.values() for v in vs},
          'CAD end-node ancestry mismatch')
    _need(set(nm.values())|set(endmap.values())==set(range(1,len(sx)+1)),'Unaccounted ASCII nodes')
    for old,new in endmap.items():
        _need(1<=new<=len(sx) and np.array_equal(sx[new-1],c.affine(cad_xyz[old],c.DEPTHS[-1])*.001),
              'CAD end-node SI coordinate mismatch')
    observed=[]
    for old,new,cad_id in face_rows:
        if old:
            _need(cad_id==0,'Mixed source/CAD face ancestry')
        else:
            _need(cad_id in expected_endfaces and sf[new-1]==tuple(sorted(endmap[v] for v in expected_endfaces[cad_id]))
                  and sa[new-1]==sb[new-1]==0,'CAD core-end face ancestry mismatch')
            observed.append(cad_id)
    _need(len(observed)==len(expected_endfaces) and set(observed)==set(expected_endfaces),'Missing/duplicate core end face')

    mesh = read_solver_mesh(final)
    fx, ff, cf, a, b, ct = _topology(mesh)
    ids, displacement = _match(expected, fx)
    mapped = dict(zip(nodes, ids))
    key = lambda f: tuple(sorted(mapped[n] for n in faces[f]))
    wedges = _unique((frozenset(n for f in cf[i] for n in ff[f]), i + 1) for i in np.flatnonzero(ct == 6))
    matched = {}
    for cell in block:
        want = sorted(key(f) for f in cells[cell])
        vertices = frozenset(n for face in want for n in face)
        j = wedges.get(vertices)
        _need(len(vertices) == 6 and len(want) == 5 and j is not None and
              sorted(ff[f] for f in cf[j - 1]) == want, f"Final wedge incidence mismatch: {cell + 1}")
        matched[cell] = j
    block_ids = set(matched.values())
    _need(len(block_ids) == WEDGES, "Final layer cell mapping is not injective")

    walls, interior = {}, np.zeros(len(ff), dtype=bool)
    for z in mesh["zones"]:
        lo, hi, kind = z["first"] - 1, z["last"], z["zone_type"]
        _need(0 <= lo < hi <= len(ff), "Invalid final face zone bounds")
        if kind in (2,15):
            interior[lo:hi] = True
        if kind in (3, "3", "wall"):
            _need(z["name"] not in walls, "Duplicate final wall zone name")
            walls[z["name"]] = sorted(ff[lo:hi])
    base_faces = {name: [f for f in fs if set(faces[f]) <= wall] for name, fs in bases.items()}
    base = {name: sorted(key(f) for f in fs) for name, fs in base_faces.items() if fs}
    triangles = [k for keys in base.values() for k in keys]
    _need(len(triangles) == len(set(triangles)) == CAPS and all(len(k) == 3 for k in triangles)
          and walls == base, "Final base wall triangle multiset mismatch")
    face_incidence = _verify_face_owners(source_faces, {f for fs in base_faces.values() for f in fs},
                        key, c0, c1, matched, ff, a, b)

    cap_keys = {key(f) for f in caps}
    cap_index = _unique((k, i) for i, k in enumerate(ff) if k in cap_keys)
    _need(len(cap_keys) == CAPS, "Nonunique recovered cap keys")
    for f in caps:
        k = key(f)
        i = cap_index.get(k)
        owners = {matched[j] for j in (c0[f], c1[f]) if j in matched}
        _need(len(k) == 3 and i is not None and interior[i] and b[i] != 0 and len(owners) == 1
              and {a[i], b[i]} & block_ids == owners, f"Final shared cap incidence mismatch: {f + 1}")

    for path, digest in hashes.items():
        _need(r.sha(path) == digest, f"Input changed during verification: {path}")
    return dict(status="passed", scope="native affine layer lineage and final wedge, base wall, and shared cap incidence",
                face_incidence=face_incidence, verifier_sha256=r.sha(Path(__file__)),
                preserved_native_wedges=WEDGES, preserved_wall_faces=CAPS, shared_third_caps=CAPS,
                all_caps_have_regenerated_core_neighbor=True, source_mesh_sha256=hashes[source],
                shell_sha256=hashes[shell], lineage_sha256=hashes[lineage], final_mesh_sha256=hashes[final],
                maximum_node_displacement_m=displacement, unchanged_base_wall=True, graph_verified_by_inspector=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for option in ("source", "construction-dir", "mesh", "manifest", "out"):
        parser.add_argument("--" + option, type=Path, required=option != "out")
    args = parser.parse_args()
    text = json.dumps(verify(args.source, args.construction_dir, args.mesh, args.manifest), indent=2)
    if args.out is None:
        print(text)
    else:
        with args.out.open("x", encoding="utf-8") as stream:
            stream.write(text + "\n")
