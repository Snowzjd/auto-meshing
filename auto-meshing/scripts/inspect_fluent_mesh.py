#!/usr/bin/env python3
"""Inspect the observed Fluent 22.1 single-fluid synthetic-duct HDF5 schema.

This is a focused structural/geometry check, not Fluent mesh/check, a quality
assessment, a solver reopen, or evidence that a CFD solution is valid.
"""
import argparse
import hashlib
import json
import re
from pathlib import Path

import h5py
import numpy as np


CELL_TYPE_LABELS = {2: 'tetrahedron', 4: 'hexahedron', 5: 'pyramid',
                    6: 'wedge', 7: 'polyhedron'}


class UnsupportedMesh(ValueError):
    """The file cannot be interpreted within this inspector's supported schema."""


def _scalar(attrs, key):
    a = np.asarray(attrs[key]).reshape(-1)
    if len(a) != 1:
        raise UnsupportedMesh(f"expected one {key}")
    return int(a[0])


def _text(dataset):
    a = dataset[()]
    if np.asarray(a).size != 1:
        raise UnsupportedMesh(f"expected one string at {dataset.name}")
    v = np.asarray(a).reshape(-1)[0]
    return v.decode('utf-8') if isinstance(v, bytes) else str(v)


def _sections(group, count, kind):
    """Read explicit 1-based contiguous id sections; never assume section order."""
    if _scalar(group.attrs, 'nSections') != len(group):
        raise UnsupportedMesh(f"incorrect nSections in {group.name}")
    sections = []
    for item in group.values():
        lo, hi = _scalar(item.attrs, 'minId'), _scalar(item.attrs, 'maxId')
        sections.append((lo, hi, item))
    sections.sort(key=lambda t: t[0])
    pos = 1
    result = []
    for lo, hi, item in sections:
        if lo != pos or hi < lo:
            raise UnsupportedMesh(f"non-contiguous id ranges in {group.name}")
        if kind == 'nodes':
            nn = np.asarray(item['nnodes'][:], dtype=np.int64)
            ids = np.asarray(item['nodes'][:], dtype=np.int64)
            if nn.shape != (hi-lo+1,) or np.any(nn < 3) or int(nn.sum()) != len(ids):
                raise UnsupportedMesh(f"invalid face node encoding in {item.name}")
            result.append((nn, ids))
        else:
            data = np.asarray(item['cell-types'][:] if kind == 'cell-types' else item[:])
            if data.shape[0] != hi-lo+1:
                raise UnsupportedMesh(f"section length mismatch in {item.name}")
            result.append(data)
        pos = hi + 1
    if pos != count + 1:
        raise UnsupportedMesh(f"section count mismatch in {group.name}")
    if kind == 'nodes':
        return np.concatenate([v[0] for v in result]), np.concatenate([v[1] for v in result])
    return np.concatenate(result, axis=0)


def _coords(group, count):
    # Fluent's coords group has no nSections attribute in this file.
    items = sorted(group.values(), key=lambda x: _scalar(x.attrs, 'minId'))
    pos, arrays = 1, []
    for item in items:
        lo, hi = _scalar(item.attrs, 'minId'), _scalar(item.attrs, 'maxId')
        a = np.asarray(item[:], dtype=float)
        if lo != pos or hi < lo or a.shape != (hi-lo+1, 3):
            raise UnsupportedMesh('invalid coordinate sections')
        arrays.append(a); pos = hi+1
    if pos != count+1:
        raise UnsupportedMesh('coordinate count mismatch')
    return np.concatenate(arrays)


def _zone_table(group, nfaces):
    n = _scalar(group.attrs, 'nZones')
    names = _text(group['name']).split(';')
    columns = [np.asarray(group[k][:]).reshape(-1) for k in ('id', 'minId', 'maxId', 'zoneType', 'faceType', 'childZoneId', 'shadowZoneId')]
    if len(names) != n or any(len(c) != n for c in columns):
        raise UnsupportedMesh('invalid face zone table')
    zones = []
    for name, values in zip(names, zip(*columns)):
        zid, lo, hi, typ, face_type, child, shadow = map(int, values)
        if child or shadow or face_type not in (0, 3, 4, 5):
            raise UnsupportedMesh('unsupported shadow, child, or face zone type')
        zones.append(dict(name=name, zone_id=zid, first=lo, last=hi, zone_type=typ, face_type=face_type))
    if len({z['zone_id'] for z in zones}) != n:
        raise UnsupportedMesh('duplicate zone id')
    ordered = sorted(zones, key=lambda z:z['first'])
    pos = 1
    for z in ordered:
        if z['first'] != pos or z['last'] < pos:
            raise UnsupportedMesh('face zones do not partition face IDs')
        pos = z['last']+1
    if pos != nfaces+1:
        raise UnsupportedMesh('face zone count mismatch')
    return zones


def inspect_mesh(path):
    """Return evidence for a V221 single-fluid 40x10x10 mm duct; may raise UnsupportedMesh."""
    path = Path(path)
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024*1024), b''):
            digest.update(chunk)
    with h5py.File(path, 'r') as f:
        try:
            if set(f['meshes'].keys()) != {'1'}:
                raise UnsupportedMesh('expected a single mesh')
            m = f['meshes/1']
            if _text(f['settings/Version']) != '22.1':
                raise UnsupportedMesh('expected Fluent version 22.1')
            if _scalar(m.attrs, 'dimension') != 3 or _scalar(m.attrs, 'version') != 2:
                raise UnsupportedMesh('expected 3-D version 2 mesh')
            if any(_scalar(m.attrs, k) != 0 for k in ('nodeOffset','faceOffset','cellOffset')):
                raise UnsupportedMesh('nonzero ID offsets unsupported')
            nnode, nface, ncell = (_scalar(m.attrs, k) for k in ('nodeCount','faceCount','cellCount'))
            if min(nnode,nface,ncell) < 1: raise UnsupportedMesh('empty mesh')
            unit = m.attrs['units']
            unit = unit.decode() if isinstance(unit, bytes) else str(unit)
            cortex = _text(f['settings/Cortex Variables'])
            matches = re.findall(r'\(meshing-to-solver-scaling-factor\s+([^\s()]+)\)', cortex)
            if len(matches) != 1: raise UnsupportedMesh('missing or ambiguous scaling factor')
            scale = float(matches[0])
            if not np.isfinite(scale) or scale <= 0: raise UnsupportedMesh('invalid scaling factor')
            cell_zone = m['cells/zoneTopology']
            if (_scalar(cell_zone.attrs,'nZones') != 1 or _text(cell_zone['name']) != 'fluid'
                or list(cell_zone['minId'][:]) != [1] or list(cell_zone['maxId'][:]) != [ncell]):
                raise UnsupportedMesh('expected one fluid cell zone spanning all cells')
            ct = _sections(m['cells/ctype'], ncell, 'cell-types')
            if ct.ndim != 1 or not set(map(int,np.unique(ct))) <= set(CELL_TYPE_LABELS):
                raise UnsupportedMesh('unsupported encoded 3-D cell type')
            xyz = _coords(m['nodes/coords'], nnode) * scale
            nn, ids = _sections(m['faces/nodes'], nface, 'nodes')
            c0 = _sections(m['faces/c0'], nface, 'array').astype(np.int64)
            c1 = _sections(m['faces/c1'], nface, 'array').astype(np.int64)
            if c0.ndim != 1 or c1.ndim != 1: raise UnsupportedMesh('invalid adjacency dimensions')
            zones = _zone_table(m['faces/zoneTopology'], nface)
        except (KeyError, TypeError, IndexError, UnicodeError, OverflowError) as exc:
            raise UnsupportedMesh(f'missing or unsupported HDF5 structure: {exc}') from exc
    checks = {}
    def check(name, value): checks[name] = bool(value)
    check('finite_coordinates', np.isfinite(xyz).all())
    valid_nodes = (ids >= 1) & (ids <= nnode)
    check('face_node_ids_in_range', valid_nodes.all())
    valid_c0, valid_c1 = (c0>=1)&(c0<=ncell), (c1>=1)&(c1<=ncell)
    check('adjacency_ids_in_range', ((c0>=0)&(c0<=ncell)&(c1>=0)&(c1<=ncell)).all())
    specs = {'inlet':(10,0,0.0,0.0001), 'outlet':(5,0,0.04,0.0001),
             'wall_ymin':(3,1,0.0,0.0004), 'wall_ymax':(3,1,0.01,0.0004),
             'wall_zmin':(3,2,0.0,0.0004), 'wall_zmax':(3,2,0.01,0.0004)}
    check('fixed_face_types_match_node_counts', all(
        z['face_type'] not in (3, 4) or np.all(nn[z['first']-1:z['last']] == z['face_type'])
        for z in zones))
    boundary = [z for z in zones if z['zone_type'] != 2]
    interiors = [z for z in zones if z['zone_type'] == 2]
    check('boundary_names_exact', len(boundary)==6 and {z['name'] for z in boundary}==set(specs))
    check('boundary_types_exact', all(z['name'] in specs and z['zone_type']==specs[z['name']][0] for z in boundary))
    check('one_interior_zone', len(interiors)==1 and interiors[0]['name']=='interior--fluid')
    boundary_mask, interior_mask = np.zeros(nface,dtype=bool), np.zeros(nface,dtype=bool)
    for z in zones:
        (interior_mask if z['zone_type']==2 else boundary_mask)[z['first']-1:z['last']] = True
    check('boundary_one_sided', np.all((valid_c0 ^ valid_c1)[boundary_mask] & ((c0==0)|(c1==0))[boundary_mask]))
    check('interior_two_distinct_cells', np.all((valid_c0 & valid_c1 & (c0!=c1))[interior_mask]))
    edges = interior_mask & valid_c0 & valid_c1 & (c0!=c1)
    parent = np.arange(ncell)
    degree = np.zeros(ncell,dtype=np.int64)
    def root(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = int(parent[x])
        return x
    for a,b in zip(c0[edges]-1,c1[edges]-1):
        a,b = int(a),int(b); degree[a]+=1; degree[b]+=1
        ra,rb = root(a),root(b)
        if ra!=rb: parent[rb]=ra
    components = len({root(i) for i in range(ncell)})
    isolated = int(np.count_nonzero(degree==0))
    check('single_cell_component', components==1)
    check('no_isolated_cells', isolated==0)
    used = np.unique(ids[valid_nodes])-1
    bounds = None
    if len(used) and np.isfinite(xyz[used]).all(): bounds = [xyz[used].min(axis=0).tolist(),xyz[used].max(axis=0).tolist()]
    check('scale_and_units', unit=='mm' and np.isclose(scale,0.001,rtol=0,atol=1e-12))
    check('used_node_bounds', bounds is not None and np.allclose(bounds,[[0,0,0],[.04,.01,.01]],rtol=0,atol=1e-8))
    offsets = np.concatenate(([0],np.cumsum(nn)))
    surfaces = {}
    for z in boundary:
        name=z['name']; start,end=z['first']-1,z['last']; local=ids[offsets[start]:offsets[end]]
        entry={'zone_id':z['zone_id'],'zone_type':z['zone_type'],'face_type':z['face_type'],'face_count':end-start,'bounds_m':None,'area_m2':None}
        if len(local) and np.all((local>=1)&(local<=nnode)):
            points=xyz[np.unique(local)-1]; entry['bounds_m']=[points.min(axis=0).tolist(),points.max(axis=0).tolist()]
            area=0.0
            for i in range(start,end):
                p=xyz[ids[offsets[i]:offsets[i+1]]-1]
                area += .5*float(np.linalg.norm(np.cross(p,np.roll(p,-1,axis=0)).sum(axis=0)))
            entry['area_m2']=area
            if name in specs:
                _,axis,plane,want=specs[name]
                entry['plane_matches']=bool(np.isfinite(points).all() and np.allclose(points[:,axis],plane,atol=1e-8,rtol=0))
                expected_bounds=np.array([[0.,0.,0.],[.04,.01,.01]])
                expected_bounds[:,axis]=plane
                entry['bounds_match']=bool(np.allclose(entry['bounds_m'],expected_bounds,atol=1e-8,rtol=0))
                entry['area_matches']=bool(np.isclose(area,want,atol=1e-10,rtol=1e-5))
        surfaces[name]=entry
    check('boundary_planes_and_areas', len(surfaces)==6 and set(surfaces)==set(specs) and all(v.get('plane_matches',False) and v.get('bounds_match',False) and v.get('area_matches',False) for v in surfaces.values()))
    return {'scope':'Fluent 22.1 single-fluid 40x10x10 mm synthetic duct HDF5 structural and geometry inspection only',
            'source':{'path':str(path.resolve()),'bytes':path.stat().st_size,'sha256':digest.hexdigest()},
            'units':{'stored':unit,'meshing_to_solver_scale':scale,'output':'m'},
            'counts':{'stored_nodes':nnode,'used_face_nodes':len(used),'unused_stored_nodes':nnode-len(used),'faces':nface,'boundary_faces':int(boundary_mask.sum()),'interior_faces':int(interior_mask.sum()),'cells':ncell,'encoded_cell_types':{str(int(k)):int(v) for k,v in zip(*np.unique(ct,return_counts=True))}},
            'cell_type_labels':{str(k):v for k,v in CELL_TYPE_LABELS.items()},
            'used_node_bounds_m':bounds,'boundaries':surfaces,
            'adjacency':{'out_of_range_faces':int(np.count_nonzero(~((c0>=0)&(c0<=ncell)&(c1>=0)&(c1<=ncell)))),'connected_components':components,'isolated_cells':isolated},
            'checks':checks,'passed':all(checks.values()),
            'limitations':['Does not establish cell quality, Fluent solver reopen, solver convergence, or physical validity.']}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mesh',type=Path); parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    try:
        result=inspect_mesh(args.mesh)
        with args.out.open('x',encoding='utf-8') as out:
            json.dump(result,out,indent=2,allow_nan=False); out.write('\n')
    except (OSError,ValueError) as exc:
        parser.exit(2,f'inspection failed: {exc}\n')
    return 0 if result['passed'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
