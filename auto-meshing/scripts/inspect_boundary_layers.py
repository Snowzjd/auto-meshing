#!/usr/bin/env python3
"""Inspect wall-normal prism-like topology in the V221 synthetic planar duct.

A topological stack alone is not proof of a configured inflation layer: an
ordinary structured mesh can have the same topology. No y+ inference is made.
"""
import argparse
import hashlib
import json
import re
from collections import Counter
from pathlib import Path

import h5py
import numpy as np

from inspect_fluent_mesh import (_coords, _scalar, _sections, _text, _zone_table,
                                 inspect_mesh, UnsupportedMesh)

WALLS = {'wall_ymin': (1, 1), 'wall_ymax': (1, -1),
         'wall_zmin': (2, 1), 'wall_zmax': (2, -1)}


def _normal(points):
    return np.cross(points, np.roll(points, -1, axis=0)).sum(axis=0) / 2


def _edges(nodes):
    return {frozenset((nodes[i], nodes[(i + 1) % len(nodes)])) for i in range(len(nodes))}


def _prism_step_details(base, cell_faces, faces, xyz, axis, sign):
    """Return (cap, normal height, reason, per-node mapping and heights).

    Require two disjoint polygon caps of equal degree, exactly one quad side
    for every edge of each cap, and a consistent one-to-one cross-edge map.
    This deliberately rejects collapsed or split-side corners as ambiguous.
    """
    b = faces[base]
    bs = set(b)
    if len(b) < 3 or len(bs) != len(b):
        return None, None, 'invalid_base', None
    n = _normal(xyz[b]); mag = np.linalg.norm(n)
    if mag <= 1e-20 or abs(n[axis]) / mag < 0.8:
        return None, None, 'base_not_wall_normal', None
    candidates = [fid for fid in cell_faces if fid != base and len(faces[fid]) == len(b)
                  and len(set(faces[fid])) == len(b) and bs.isdisjoint(faces[fid])]
    valid = []
    for cap in candidates:
        t = faces[cap]; ts = set(t)
        if len(cell_faces) != len(b) + 2:
            continue
        n2 = _normal(xyz[t]); mag2 = np.linalg.norm(n2)
        if mag2 <= 1e-20 or abs(n2[axis]) / mag2 < 0.8:
            continue
        sides = [fid for fid in cell_faces if fid != base and fid != cap]
        bedges, tedges, seen_b, seen_t, mapping = _edges(b), _edges(t), set(), set(), {}
        ok = True
        for sid in sides:
            s = faces[sid]
            if len(s) != 4 or len(set(s)) != 4 or len(set(s) & bs) != 2 or len(set(s) & ts) != 2:
                ok = False; break
            sedges = _edges(s); be = sedges & bedges; te = sedges & tedges
            if len(be) != 1 or len(te) != 1:
                ok = False; break
            be = next(iter(be)); te = next(iter(te))
            if be in seen_b or te in seen_t:
                ok = False; break
            seen_b.add(be); seen_t.add(te)
            cross = [e for e in sedges if len(e & bs) == 1 and len(e & ts) == 1]
            if len(cross) != 2:
                ok = False; break
            for edge in cross:
                bn = next(iter(edge & bs)); tn = next(iter(edge & ts))
                if bn in mapping and mapping[bn] != tn:
                    ok = False; break
                mapping[bn] = tn
            if not ok: break
        if not ok or seen_b != bedges or seen_t != tedges or set(mapping) != bs or set(mapping.values()) != ts:
            continue
        vectors = np.array([xyz[mapping[v]] - xyz[v] for v in b])
        heights = sign * vectors[:, axis]
        # Every extrusion edge must travel inward, with at least 0.5 cosine
        # alignment to the inward wall normal. This rejects near-tangential
        # geometry rather than treating an arbitrarily small projection as a layer.
        if np.any(heights <= 1e-12) or np.any(heights / np.linalg.norm(vectors, axis=1) < 0.5):
            continue
        valid.append((cap, float(np.mean(heights)), {v: (mapping[v], float(h)) for v, h in zip(b, heights)}))
    if len(valid) != 1:
        return None, None, 'no_unique_valid_prism_cap' if not valid else 'multiple_valid_caps', None
    return valid[0][0], valid[0][1], None, valid[0][2]


def prism_step(base, cell_faces, faces, xyz, axis, sign):
    """Return (cap, mean normal height, reason); ids are zero-based."""
    return _prism_step_details(base, cell_faces, faces, xyz, axis, sign)[:3]


def _validate_height_contract(contract, layers):
    if contract is None: return None
    keys = {'first_height_m', 'growth_rate', 'total_height_m', 'relative_tolerance'}
    if not isinstance(contract, dict) or set(contract) != keys:
        raise ValueError('height_contract requires exactly: ' + ', '.join(sorted(keys)))
    try:
        values = {k: float(v) for k, v in contract.items()}
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError('height_contract values must be finite numbers') from exc
    if not all(np.isfinite(v) for v in values.values()):
        raise ValueError('height_contract values must be finite numbers')
    if any(values[k] <= 0 for k in ('first_height_m', 'growth_rate', 'total_height_m')) or not 0 <= values['relative_tolerance'] < 1:
        raise ValueError('height_contract heights and growth must be positive; relative_tolerance must be in [0, 1)')
    try:
        expected_layers = [values['first_height_m'] * values['growth_rate'] ** i for i in range(layers)]
    except OverflowError as exc:
        raise ValueError('height_contract implied heights are not finite') from exc
    if not all(np.isfinite(h) and h > 0 for h in expected_layers):
        raise ValueError('height_contract implied heights must be finite and positive')
    expected = sum(expected_layers)
    if not np.isfinite(expected) or not np.isclose(values['total_height_m'], expected, rtol=1e-10, atol=0):
        raise ValueError('total_height_m must equal the geometric sum implied by first_height_m, growth_rate and requested_layers')
    return values


def _height_contract_result(paths, depth, requested_layers, contract):
    """Test every mapped vertex path; violations override incomplete-depth unknowns."""
    tol = contract['relative_tolerance']; failures = Counter()
    for heights in paths.values():
        for i, value in enumerate(heights):
            expected = contract['first_height_m'] * contract['growth_rate'] ** i
            if abs(value / expected - 1) > tol: failures[f'layer_{i+1}_height'] += 1
            if i and abs((value / heights[i-1]) / contract['growth_rate'] - 1) > tol:
                failures[f'layer_{i}_to_{i+1}_growth'] += 1
        if len(heights) == requested_layers and abs(sum(heights) / contract['total_height_m'] - 1) > tol:
            failures['total_height'] += 1
    status = 'violated' if failures else ('satisfied' if depth == requested_layers else 'unknown')
    return status, dict(failures)


def _stats(values):
    if not values: return None
    a = np.asarray(values, dtype=float)
    return {'min': float(a.min()), 'median': float(np.median(a)), 'max': float(a.max())}


def inspect_layers(path, requested_layers=3, height_contract=None, solver_evidence=None):
    """Inspect named duct-wall faces; counts are identifiable topology, not y+."""
    if requested_layers < 1: raise ValueError('requested_layers must be positive')
    height_contract = _validate_height_contract(height_contract, requested_layers)
    if solver_evidence is None:
        structure = inspect_mesh(path)
    else:
        from inspect_v221_solver_mesh import inspect_solver_mesh
        structure = inspect_solver_mesh(path, solver_evidence)
    if not structure['passed']:
        raise UnsupportedMesh('duct structural/geometry checks failed: ' + ', '.join(k for k,v in structure['checks'].items() if not v))
    if solver_evidence is None:
        with h5py.File(path, 'r') as f:
            m=f['meshes/1']; nnode=_scalar(m.attrs,'nodeCount'); nface=_scalar(m.attrs,'faceCount'); ncell=_scalar(m.attrs,'cellCount')
            cortex=_text(f['settings/Cortex Variables'])
            scale=float(re.findall(r'\(meshing-to-solver-scaling-factor\s+([^\s()]+)\)',cortex)[0])
            xyz=_coords(m['nodes/coords'],nnode)*scale
            nn, ids=_sections(m['faces/nodes'],nface,'nodes'); ids=ids-1
            c0=_sections(m['faces/c0'],nface,'array').astype(np.int64)-1
            c1=_sections(m['faces/c1'],nface,'array').astype(np.int64)-1
            zones=_zone_table(m['faces/zoneTopology'],nface)
    else:
        from inspect_v221_solver_mesh import read_solver_mesh
        data = read_solver_mesh(path)
        if hashlib.sha256(Path(path).read_bytes()).hexdigest() != structure['source']['sha256']:
            raise UnsupportedMesh('mesh changed after solver-SI structural inspection')
        xyz, nn, ids = data['xyz'], data['nn'], data['ids'] - 1
        c0, c1 = data['c0'].astype(np.int64) - 1, data['c1'].astype(np.int64) - 1
        zones, ncell, nface = data['zones'], data['ncell'], data['nface']
    off=np.r_[0,np.cumsum(nn)]
    faces=[ids[off[i]:off[i+1]].tolist() for i in range(nface)]
    cells=[[] for _ in range(ncell)]
    for i,(a,b) in enumerate(zip(c0,c1)):
        if a >= 0: cells[a].append(i)
        if b >= 0: cells[b].append(i)
    walls={}
    for zone in zones:
        name=zone['name']
        if name not in WALLS: continue
        axis,sign=WALLS[name]; counts=Counter(); failure=Counter(); areas=Counter(); heights=[[] for _ in range(requested_layers)]; ratios=[[] for _ in range(requested_layers-1)]; examples=[]
        contract_counts=Counter(); contract_areas=Counter(); contract_failures=Counter(); contract_examples=[]
        for fid in range(zone['first']-1,zone['last']):
            area=float(np.linalg.norm(_normal(xyz[faces[fid]])))
            cell=int(c0[fid] if c0[fid] >= 0 else c1[fid]); base=fid; hs=[]; visited=set(); termination=None
            paths={v: [] for v in faces[fid]}; current={v: v for v in faces[fid]}
            for layer in range(requested_layers):
                if cell < 0 or cell in visited:
                    termination='boundary_or_cycle_before_requested_depth'; failure[termination]+=1; break
                visited.add(cell)
                cap,height,reason,mapping=_prism_step_details(base,cells[cell],faces,xyz,axis,sign)
                if reason:
                    termination=reason; failure[termination]+=1; break
                hs.append(height)
                a,b=int(c0[cap]),int(c1[cap])
                if cell not in (a,b):
                    termination='inconsistent_cap_adjacency'; failure[termination]+=1; hs.pop(); break
                for origin, vertex in current.items():
                    next_vertex, edge_height = mapping[vertex]
                    paths[origin].append(edge_height); current[origin] = next_vertex
                cell=b if a==cell else a; base=cap
            count=len(hs); counts[count]+=1; areas[count]+=area
            if count < requested_layers and len(examples) < 20:
                examples.append({'face_id':fid+1,'centroid_m':np.mean(xyz[faces[fid]],axis=0).tolist(),
                                 'identifiable_depth':count,'termination_reason':termination})
            for i,h in enumerate(hs): heights[i].append(h)
            for i in range(len(hs)-1): ratios[i].append(hs[i+1]/hs[i])
            if height_contract:
                status, violations = _height_contract_result(paths, count, requested_layers, height_contract)
                contract_counts[status] += 1; contract_areas[status] += area; contract_failures.update(violations)
                if status != 'satisfied' and len(contract_examples) < 20:
                    contract_examples.append({'face_id': fid+1, 'status': status, 'identifiable_depth': count,
                                              'violations_by_vertex_path': violations,
                                              'normal_heights_m_by_wall_node': {str(k+1): v for k,v in paths.items()}})
        total=sum(counts.values()); area_total=sum(areas.values()); found=counts[requested_layers]; area_found=areas[requested_layers]
        walls[name]={'wall_face_count':total,'wall_area_m2':area_total,'identifiable_stack_face_count':found,
                     'identifiable_stack_face_fraction':found/total if total else None,
                     'identifiable_stack_area_fraction':area_found/area_total if area_total else None,
                     'face_count_by_identifiable_depth':{str(k):counts[k] for k in range(requested_layers+1)},
                     'area_m2_by_identifiable_depth':{str(k):areas[k] for k in range(requested_layers+1)},
                     'normal_height_m_by_layer':[_stats(v) for v in heights],
                     'successive_height_ratio_by_layer':[_stats(v) for v in ratios],
                     'unresolved_face_count':total-found,'unresolved_face_examples':examples,
                     'examples_truncated':total-found>len(examples),
                     'termination_reasons':dict(failure)}
        if height_contract:
            walls[name]['height_contract'] = {'face_count_by_status': {s:contract_counts[s] for s in ('satisfied','violated','unknown')},
                'area_m2_by_status': {s:contract_areas[s] for s in ('satisfied','violated','unknown')},
                'violation_counts_by_vertex_path':dict(contract_failures), 'non_satisfied_face_examples':contract_examples,
                'examples_truncated':contract_counts['violated']+contract_counts['unknown']>len(contract_examples),
                'all_faces_satisfied':total > 0 and contract_counts['satisfied']==total}
    return {'scope':'V221 planar 40x10x10 mm duct: conservative wall-normal prism-like topology inspection',
            'source':structure['source'],'requested_layers':requested_layers,'walls':walls,
            'height_contract':height_contract,
            'interpretation':'Identifiable stacks alone do not establish generated inflation layers; compare a no-layer control and prescribed thickness/transition evidence.',
            'limitations':['Collapsed, split-side and non-prismatic corner cells remain unclassified; zero identifiable is not proof that layers are absent.',
                           'Wall-normal heights are edge-projected means; cap-normal and edge-normal alignment thresholds are 0.8 and 0.5 respectively. They are not y+ or a quality check.',
                           'No claim of solver convergence or physical validity.']}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('mesh',type=Path)
    p.add_argument('--layers',type=int,default=3);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--height-contract',type=Path,help='JSON with first_height_m, growth_rate, total_height_m, relative_tolerance')
    p.add_argument('--solver-evidence',type=Path,
                   help='Explicit hash-bound native save/reopen manifest for normalized V221 solver-SI output')
    a=p.parse_args()
    try:
        contract=json.loads(a.height_contract.read_text(encoding='utf-8')) if a.height_contract else None
        result=inspect_layers(a.mesh,a.layers,contract,solver_evidence=a.solver_evidence)
        with a.out.open('x',encoding='utf-8') as out: json.dump(result,out,indent=2,allow_nan=False);out.write('\n')
    except (OSError,ValueError) as exc: p.exit(2,f'inspection failed: {exc}\n')
    return 0

if __name__=='__main__': raise SystemExit(main())
