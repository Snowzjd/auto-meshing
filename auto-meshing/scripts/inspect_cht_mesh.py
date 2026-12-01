#!/usr/bin/env python3
"""Inspect the observed V221 synthetic two-region CHT HDF5 mesh schema.

This evaluates topology and geometry, not mesh quality or solver validity.
"""
import argparse
from collections import Counter
import hashlib
import json
import re
from pathlib import Path

import h5py
import numpy as np

from inspect_fluent_mesh import (CELL_TYPE_LABELS, UnsupportedMesh, _coords,
                                  _scalar, _sections, _text, _zone_table)

# Accept only the explicitly observed Fluent collision variants, not arbitrary suffixes.
SPECS = {
    'inlet': (10, 'fluid', [[0, 0, 0], [0, .01, .01]], .0001),
    'outlet': (5, 'fluid', [[.04, 0, 0], [.04, .01, .01]], .0001),
    'fluid_ymax': (3, 'fluid', [[0, .01, 0], [.04, .01, .01]], .0004),
    'fluid_zmin': (3, 'fluid', [[0, 0, 0], [.04, .01, 0]], .0004),
    'fluid_zmax': (3, 'fluid', [[0, 0, .01], [.04, .01, .01]], .0004),
    'solid_xmin': (3, 'solid', [[0, -.002, 0], [0, 0, .01]], .00002),
    'solid_xmax': (3, 'solid', [[.04, -.002, 0], [.04, 0, .01]], .00002),
    'solid_ymin': (3, 'solid', [[0, -.002, 0], [.04, -.002, .01]], .0004),
    'solid_zmin': (3, 'solid', [[0, -.002, 0], [.04, 0, 0]], .00008),
    'solid_zmax': (3, 'solid', [[0, -.002, .01], [.04, 0, .01]], .00008),
    'fluid_solid_interface': (3, None, [[0, 0, 0], [.04, 0, .01]], .0004),
}
ALIASES = {'fluid_ymax:1': 'fluid_ymax', 'solid_ymin:1': 'solid_ymin'}
INTERFACE = 'fluid_solid_interface'


def _cell_types(group, count):
    """Read mixed sections and homogeneous elementType sections explicitly."""
    if _scalar(group.attrs, 'nSections') != len(group):
        raise UnsupportedMesh('incorrect cell type section count')
    items = sorted(group.values(), key=lambda item: _scalar(item.attrs, 'minId'))
    pos, arrays = 1, []
    for item in items:
        lo, hi = _scalar(item.attrs, 'minId'), _scalar(item.attrs, 'maxId')
        if lo != pos or hi < lo:
            raise UnsupportedMesh('cell type sections do not partition cells')
        element = _scalar(item.attrs, 'elementType')
        if element == 0:
            a = np.asarray(item['cell-types'][:], dtype=np.int64)
            if a.shape != (hi-lo+1,):
                raise UnsupportedMesh('invalid cell type section length')
        else:
            if 'cell-types' in item:
                raise UnsupportedMesh('ambiguous homogeneous cell types')
            a = np.full(hi-lo+1, element, dtype=np.int64)
        arrays.append(a)
        pos = hi+1
    if pos != count+1:
        raise UnsupportedMesh('cell type section count mismatch')
    return np.concatenate(arrays)


def inspect_cht_mesh(path):
    path = Path(path)
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024*1024), b''):
            digest.update(chunk)
    with h5py.File(path, 'r') as f:
        try:
            if set(f['meshes']) != {'1'} or _text(f['settings/Version']) != '22.1':
                raise UnsupportedMesh('expected one Fluent 22.1 mesh')
            m = f['meshes/1']
            if _scalar(m.attrs, 'dimension') != 3 or _scalar(m.attrs, 'version') != 2:
                raise UnsupportedMesh('expected 3-D version 2 mesh')
            if any(_scalar(m.attrs, k) != 0 for k in ('nodeOffset', 'faceOffset', 'cellOffset')):
                raise UnsupportedMesh('nonzero ID offsets unsupported')
            nnode, nface, ncell = (_scalar(m.attrs, k) for k in ('nodeCount', 'faceCount', 'cellCount'))
            if min(nnode, nface, ncell) < 1:
                raise UnsupportedMesh('empty mesh')
            unit = m.attrs['units']
            unit = unit.decode() if isinstance(unit, bytes) else str(unit)
            matches = re.findall(r'\(meshing-to-solver-scaling-factor\s+([^\s()]+)\)', _text(f['settings/Cortex Variables']))
            if len(matches) != 1:
                raise UnsupportedMesh('missing or ambiguous scaling factor')
            scale = float(matches[0])
            if not np.isfinite(scale) or scale <= 0:
                raise UnsupportedMesh('invalid scaling factor')
            cz = m['cells/zoneTopology']
            nzone = _scalar(cz.attrs, 'nZones')
            names = _text(cz['name']).split(';')
            cols = [np.asarray(cz[k][:]).reshape(-1) for k in ('id', 'minId', 'maxId', 'childZoneId')]
            if nzone != 2 or len(names) != nzone or any(len(c) != nzone for c in cols):
                raise UnsupportedMesh('expected exactly two cell zones')
            threads = re.findall(r'\(39\s+\((\d+)\s+([^\s()]+)\s+([^\s()]+)\)', _text(f['settings/Thread Variables']))
            by_id = {}
            for zid, typ, name in threads:
                zid = int(zid)
                if zid in by_id:
                    raise UnsupportedMesh('ambiguous thread ID')
                by_id[zid] = (typ, name)
            cell_zones = []
            for name, (zid, lo, hi, child) in zip(names, zip(*cols)):
                zid, lo, hi, child = map(int, (zid, lo, hi, child))
                if child or zid not in by_id or by_id[zid][1] != name:
                    raise UnsupportedMesh('cell thread metadata mismatch or child zone')
                cell_zones.append({'zone_id': zid, 'name': name, 'first': lo, 'last': hi,
                                   'type': by_id[zid][0]})
            ordered = sorted(cell_zones, key=lambda z: z['first'])
            if ordered[0]['first'] != 1 or ordered[1]['first'] != ordered[0]['last']+1 or ordered[1]['last'] != ncell or any(z['last'] < z['first'] for z in ordered):
                raise UnsupportedMesh('cell zones do not partition cells')
            ct = _cell_types(m['cells/ctype'], ncell)
            if ct.ndim != 1 or not set(map(int, np.unique(ct))) <= set(CELL_TYPE_LABELS):
                raise UnsupportedMesh('unsupported encoded 3-D cell type')
            xyz = _coords(m['nodes/coords'], nnode) * scale
            nn, ids = _sections(m['faces/nodes'], nface, 'nodes')
            c0 = _sections(m['faces/c0'], nface, 'array').astype(np.int64)
            c1 = _sections(m['faces/c1'], nface, 'array').astype(np.int64)
            if c0.ndim != 1 or c1.ndim != 1:
                raise UnsupportedMesh('invalid adjacency dimensions')
            zones = _zone_table(m['faces/zoneTopology'], nface)
        except (KeyError, TypeError, IndexError, UnicodeError, OverflowError) as exc:
            raise UnsupportedMesh(f'missing or unsupported HDF5 structure: {exc}') from exc
    checks = {}
    def check(k, v): checks[k] = bool(v)
    check('scale_and_units', unit == 'mm' and np.isclose(scale, .001, atol=1e-12, rtol=0))
    check('finite_coordinates', np.isfinite(xyz).all())
    valid_nodes = (ids >= 1) & (ids <= nnode)
    check('face_node_ids_in_range', valid_nodes.all())
    valid_adj = (c0 >= 0) & (c0 <= ncell) & (c1 >= 0) & (c1 <= ncell)
    check('adjacency_ids_in_range', valid_adj.all())
    check('cell_region_types_exact', Counter(z['type'] for z in cell_zones) == {'fluid': 1, 'solid': 1})
    region_code = np.zeros(ncell+1, dtype=np.int8)
    for z in cell_zones:
        region_code[z['first']:z['last']+1] = {'fluid': 1, 'solid': 2}.get(z['type'], 0)
    safe0, safe1 = np.clip(c0, 0, ncell), np.clip(c1, 0, ncell)
    r0, r1 = region_code[safe0], region_code[safe1]
    v0, v1 = (c0 > 0) & (c0 <= ncell), (c1 > 0) & (c1 <= ncell)
    offsets = np.concatenate(([0], np.cumsum(nn)))
    check('distinct_face_node_ids', all(len(set(ids[offsets[i]:offsets[i+1]])) == nn[i] for i in range(nface)))
    check('fixed_face_types_match_node_counts', all(z['face_type'] not in (3, 4) or np.all(nn[z['first']-1:z['last']] == z['face_type']) for z in zones))
    boundary = [z for z in zones if z['zone_type'] != 2]
    interior = [z for z in zones if z['zone_type'] == 2]
    canonical = [ALIASES.get(z['name'], z['name']) for z in boundary]
    check('surface_names_exact', len(boundary) == 11 and len(set(canonical)) == 11 and set(canonical) == set(SPECS))
    check('two_interior_zones', len(interior) == 2)
    check('surface_types_exact', all(ALIASES.get(z['name'], z['name']) in SPECS and z['zone_type'] == SPECS[ALIASES.get(z['name'], z['name'])][0] for z in boundary))
    mask_interface = np.zeros(nface, dtype=bool)
    mask_exterior = np.zeros(nface, dtype=bool)
    mask_interior = np.zeros(nface, dtype=bool)
    surfaces, exterior_region_ok = {}, True
    for z in zones:
        start, end = z['first']-1, z['last']
        name = ALIASES.get(z['name'], z['name'])
        if z['zone_type'] == 2:
            mask_interior[start:end] = True
            continue
        (mask_interface if name == INTERFACE else mask_exterior)[start:end] = True
        entry = {'name': z['name'], 'zone_id': z['zone_id'], 'zone_type': z['zone_type'],
                 'face_count': end-start, 'bounds_m': None, 'area_m2': None}
        local = ids[offsets[start]:offsets[end]]
        if len(local) and np.all((local >= 1) & (local <= nnode)):
            points = xyz[np.unique(local)-1]
            area = 0.
            for i in range(start, end):
                p = xyz[ids[offsets[i]:offsets[i+1]]-1]
                area += .5 * float(np.linalg.norm(np.cross(p, np.roll(p, -1, axis=0)).sum(axis=0)))
            entry['bounds_m'] = [points.min(axis=0).tolist(), points.max(axis=0).tolist()]
            entry['area_m2'] = area
            if name in SPECS:
                entry['geometry_matches'] = bool(np.isfinite(points).all() and np.allclose(entry['bounds_m'], SPECS[name][2], atol=1e-8, rtol=0) and np.isclose(area, SPECS[name][3], atol=1e-10, rtol=1e-5))
        if name in SPECS and name != INTERFACE:
            expected = {'fluid': 1, 'solid': 2}[SPECS[name][1]]
            exterior_region_ok &= bool(np.all(((r0[start:end] == expected) & (c1[start:end] == 0)) | ((r1[start:end] == expected) & (c0[start:end] == 0))))
        else:
            exterior_region_ok &= name == INTERFACE
        surfaces[z['name']] = entry
    two = valid_adj & v0 & v1 & (c0 != c1)
    cross_region = two & (((r0 == 1) & (r1 == 2)) | ((r0 == 2) & (r1 == 1)))
    check('surface_geometry', len(surfaces) == 11 and all(x.get('geometry_matches', False) for x in surfaces.values()))
    check('exterior_one_sided_and_correct_region', exterior_region_ok and np.all((v0 ^ v1)[mask_exterior]))
    check('interior_same_region_two_cells', np.all((two & (r0 == r1) & (r0 != 0))[mask_interior]))
    interior_regions = []
    for z in interior:
        values = set(map(int, r0[z['first']-1:z['last']]))
        interior_regions.append(next(iter(values)) if len(values) == 1 else 0)
    check('one_interior_zone_per_region', sorted(interior_regions) == [1, 2])
    check('interface_two_distinct_cross_region_cells', mask_interface.any() and np.all(cross_region[mask_interface]))
    check('no_other_cross_region_faces', np.all(~cross_region | mask_interface))
    # Infer region geometry from nodes on all incident faces, independently of labels.
    region_nodes = {}
    for typ, code in [('fluid', 1), ('solid', 2)]:
        indices = np.flatnonzero(((r0 == code) & v0) | ((r1 == code) & v1))
        arr = np.concatenate([ids[offsets[i]:offsets[i+1]] for i in indices]) if len(indices) else np.array([], dtype=int)
        region_nodes[typ] = set(map(int, arr[(arr >= 1) & (arr <= nnode)]))
        z = next((z for z in cell_zones if z['type'] == typ), None)
        if z is not None:
            p = xyz[np.array(sorted(region_nodes[typ]), dtype=int)-1] if region_nodes[typ] else np.empty((0, 3))
            z['bounds_m'] = [p.min(axis=0).tolist(), p.max(axis=0).tolist()] if len(p) else None
    expected_bounds = {'fluid': [[0, 0, 0], [.04, .01, .01]], 'solid': [[0, -.002, 0], [.04, 0, .01]]}
    check('cell_region_bounds', checkable_regions(cell_zones, expected_bounds))
    interface_ids = set()
    for i in np.flatnonzero(mask_interface):
        interface_ids.update(map(int, ids[offsets[i]:offsets[i+1]]))
    common = region_nodes['fluid'] & region_nodes['solid']
    check('interface_nodes_shared_by_both_regions', bool(interface_ids) and common == interface_ids and all(1 <= i <= nnode for i in interface_ids))
    # Compare every y=0 node used by either region, including duplicated IDs at coincident coordinates.
    plane_ids = sorted(i for i in region_nodes['fluid'] | region_nodes['solid'] if np.isfinite(xyz[i-1]).all() and abs(xyz[i-1, 1]) <= 1e-10)
    plane_xyz = xyz[np.array(plane_ids, dtype=int)-1] if plane_ids else np.empty((0,3))
    check('no_duplicate_interface_coordinates', len(plane_ids) == len(np.unique(plane_xyz, axis=0)))
    check('all_interface_plane_nodes_shared', set(plane_ids) == interface_ids)
    parent = np.arange(ncell+1)
    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]; i = int(parent[i])
        return i
    for a, b in zip(c0[two], c1[two]):
        a, b = root(int(a)), root(int(b))
        if a != b: parent[b] = a
    combined = len({root(i) for i in range(1, ncell+1)})
    # Compute regional graphs without interface edges for independent proof.
    rp = np.arange(ncell+1)
    def rroot(i):
        while rp[i] != i:
            rp[i] = rp[rp[i]]; i = int(rp[i])
        return i
    same = two & (r0 == r1) & (r0 != 0)
    for a, b in zip(c0[same], c1[same]):
        a, b = rroot(int(a)), rroot(int(b))
        if a != b: rp[b] = a
    per_region = {typ: len({rroot(int(i)) for i in np.flatnonzero(region_code == code)}) for typ, code in [('fluid', 1), ('solid', 2)]}
    check('each_region_one_component', per_region == {'fluid': 1, 'solid': 1})
    check('combined_one_component', combined == 1)
    used = np.unique(ids[valid_nodes])
    return {'scope': 'V221 synthetic CHT HDF5 structural and geometry inspection only',
            'source': {'path': str(path.resolve()), 'bytes': path.stat().st_size, 'sha256': digest.hexdigest()},
            'units': {'stored': unit, 'meshing_to_solver_scale': scale, 'output': 'm'},
            'counts': {'nodes': nnode, 'used_face_nodes': len(used), 'faces': nface, 'cells': ncell,
                       'surface_zones': len(boundary), 'interior_zones': len(interior),
                       'encoded_cell_types': {str(int(k)): int(v) for k, v in zip(*np.unique(ct, return_counts=True))}},
            'cell_type_labels': {str(k): v for k, v in CELL_TYPE_LABELS.items()}, 'cell_regions': cell_zones,
            'surfaces': surfaces, 'interfaces': {'zone': INTERFACE, 'faces': int(mask_interface.sum()),
              'cross_region_faces': int(cross_region.sum()), 'shared_node_count': len(interface_ids),
              'per_region_components': per_region, 'combined_components': combined},
            'checks': checks, 'passed': all(checks.values()),
            'limitations': ['Observed single shared face schema only; shadow pairs are unsupported.',
                            'Bounds do not establish individual cell volumes, mesh quality, solver reopen, convergence or physical validity.']}


def checkable_regions(zones, expected):
    return len(zones) == 2 and {z['type'] for z in zones} == set(expected) and all(z.get('bounds_m') is not None and np.allclose(z['bounds_m'], expected[z['type']], rtol=0, atol=1e-8) for z in zones)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mesh', type=Path)
    parser.add_argument('--out', required=True, type=Path)
    args = parser.parse_args()
    try:
        result = inspect_cht_mesh(args.mesh)
        with args.out.open('x', encoding='utf-8') as out:
            json.dump(result, out, indent=2, allow_nan=False)
            out.write('\n')
    except (OSError, ValueError) as exc:
        parser.exit(2, f'inspection failed: {exc}\n')
    return 0 if result['passed'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
