#!/usr/bin/env python3
"""Trace wall-face stacks and report failing cell geometry (Fluent IDs are 1-based)."""
import argparse
import json
import re
from pathlib import Path

import h5py
import numpy as np

from inspect_fluent_mesh import _coords, _scalar, _sections, _text, _zone_table
from inspect_boundary_layers import WALLS, _edges, _normal, _prism_step_details


def merged_edge_cell(base, cell_faces, faces, xyz, axis, sign):
    """Recognize one lateral edge merging to a cap vertex, without calling it a prism."""
    bottom = faces[base]; bs = set(bottom)
    if len(bs) != len(bottom) or len(bottom) < 4: return None
    candidates=[]
    for cap in cell_faces:
        top=faces[cap]; ts=set(top)
        if cap == base or len(top) != len(bottom)-1 or len(ts)!=len(top) or bs & ts: continue
        n=_normal(xyz[top]); length=np.linalg.norm(n)
        if length <= 1e-20 or abs(n[axis])/length < .8: continue
        sides=[f for f in cell_faces if f not in (base,cap)]
        if len(sides) != len(bottom): continue
        bedges, tedges = _edges(bottom), _edges(top)
        seen_b=set(); seen_t=set(); mapping={}; triangles=[]; valid=True
        for sid in sides:
            side=faces[sid]; ss=set(side)
            if len(side) not in (3,4) or len(side)!=len(ss) or len(ss & bs)!=2 or len(ss & ts)!=len(side)-2:
                valid=False; break
            edges=_edges(side); be=edges & bedges; te=edges & tedges
            if len(be)!=1 or len(te)!=(1 if len(side)==4 else 0): valid=False; break
            be=next(iter(be))
            if be in seen_b or (te and next(iter(te)) in seen_t): valid=False; break
            seen_b.add(be); seen_t.update(te)
            if len(side)==3: triangles.append(sid)
            cross=[e for e in edges if len(e & bs)==1 and len(e & ts)==1]
            if len(cross)!=2: valid=False; break
            for e in cross:
                b=next(iter(e & bs)); t=next(iter(e & ts))
                if b in mapping and mapping[b]!=t: valid=False; break
                mapping[b]=t
            if not valid: break
        if not valid or len(triangles)!=1 or seen_b!=bedges or seen_t!=tedges or set(mapping)!=bs or set(mapping.values())!=ts: continue
        multiplicities={t:sum(v==t for v in mapping.values()) for t in ts}
        if sorted(multiplicities.values()) != [1]*(len(ts)-1)+[2]: continue
        merged=[b for b in bottom if multiplicities[mapping[b]]==2]
        if frozenset(merged) not in bedges: continue
        vectors=np.array([xyz[mapping[b]]-xyz[b] for b in bottom])
        heights=sign*vectors[:,axis]; lengths=np.linalg.norm(vectors,axis=1)
        if np.any(heights<=1e-12) or np.any(heights/lengths<.5): continue
        candidates.append({'classification':'lateral_edge_merge_topology_verified', 'cap_face_id':cap+1,
            'triangle_face_id':triangles[0]+1, 'merged_base_node_ids':[b+1 for b in merged],
            'merged_base_edge_length_m':float(np.linalg.norm(xyz[merged[0]]-xyz[merged[1]])),
            'merged_cap_node_id':mapping[merged[0]]+1,
            'normal_height_m_by_base_node':{str(b+1):float(h) for b,h in zip(bottom,heights)},
            'normal_height_range_m':[float(heights.min()),float(heights.max())],
            'minimum_edge_normal_alignment':float(np.min(heights/lengths))})
    return candidates[0] if len(candidates)==1 else None


def diagnose(path, face_ids, layers=3):
    with h5py.File(path, 'r') as f:
        m = f['meshes/1']; nnode = _scalar(m.attrs, 'nodeCount'); nface = _scalar(m.attrs, 'faceCount'); ncell = _scalar(m.attrs, 'cellCount')
        cortex = _text(f['settings/Cortex Variables'])
        scale = float(re.findall(r'\(meshing-to-solver-scaling-factor\s+([^\s()]+)\)', cortex)[0])
        xyz = _coords(m['nodes/coords'], nnode) * scale
        nn, ids = _sections(m['faces/nodes'], nface, 'nodes'); ids -= 1
        c0 = _sections(m['faces/c0'], nface, 'array').astype(np.int64) - 1
        c1 = _sections(m['faces/c1'], nface, 'array').astype(np.int64) - 1
        zones = _zone_table(m['faces/zoneTopology'], nface)
    off = np.r_[0, np.cumsum(nn)]
    faces = [ids[off[i]:off[i+1]].tolist() for i in range(nface)]
    cells = [[] for _ in range(ncell)]
    for i, (a, b) in enumerate(zip(c0, c1)):
        if a >= 0: cells[a].append(i)
        if b >= 0: cells[b].append(i)
    output = []
    for number in face_ids:
        fid = number - 1
        matches = [z for z in zones if z['first'] <= number <= z['last'] and z['name'] in WALLS]
        if len(matches) != 1: raise ValueError(f'face {number} is not a named wall face')
        zone = matches[0]['name']; axis, sign = WALLS[zone]
        base = fid; cell = int(c0[fid] if c0[fid] >= 0 else c1[fid]); trace = []; visited = set()
        for layer in range(layers):
            if cell < 0 or cell in visited:
                trace.append({'layer': layer+1, 'termination': 'boundary_or_cycle'}); break
            visited.add(cell)
            cap, height, reason, mapping = _prism_step_details(base, cells[cell], faces, xyz, axis, sign)
            entry = {'layer': layer+1, 'cell_id': cell+1, 'base_face_id': base+1,
                     'cap_face_id': cap+1 if cap is not None else None,
                     'mean_normal_height_m': height, 'termination': reason}
            if mapping:
                entry['normal_height_m_by_base_node'] = {str(v+1): h for v, (_,h) in mapping.items()}
                entry['normal_height_range_m'] = [min(h for _,h in mapping.values()), max(h for _,h in mapping.values())]
            if reason:
                entry['local_topology'] = merged_edge_cell(base, cells[cell], faces, xyz, axis, sign)
                base_nodes = set(faces[base]); wall_pos = float(np.mean(xyz[faces[fid], axis]))
                entry['cell_faces'] = []
                for face in cells[cell]:
                    nodes = faces[face]; n = _normal(xyz[nodes]); length = float(np.linalg.norm(n))
                    entry['cell_faces'].append({'face_id': face+1, 'node_ids': [v+1 for v in nodes],
                        'coordinates_m': xyz[nodes].tolist(), 'adjacent_cell_ids': [int(c0[face]+1), int(c1[face]+1)],
                        'shared_base_nodes': len(base_nodes.intersection(nodes)),
                        'normal_axis_alignment': float(abs(n[axis])/length) if length else None,
                        'normal_positions_from_wall_m': (sign*(xyz[nodes, axis]-wall_pos)).tolist()})
            trace.append(entry)
            if reason:
                # Continue only for the diagnostic-specific, uniquely verified
                # edge merge. This does not change prism or contract outcomes.
                local = entry['local_topology']
                if local is None: break
                cap = local['cap_face_id'] - 1
            a, b = int(c0[cap]), int(c1[cap]); cell = b if a == cell else a; base = cap
        output.append({'wall_face_id': number, 'wall_zone': zone, 'trace': trace})
    return output


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mesh', type=Path); p.add_argument('--faces', required=True, help='Comma-separated 1-based wall face IDs')
    p.add_argument('--layers', type=int, default=3); p.add_argument('--out', required=True, type=Path)
    a = p.parse_args()
    ids = [int(x) for x in a.faces.split(',')]
    if a.layers < 1 or any(i < 1 for i in ids): p.error('IDs and layers must be positive')
    with a.out.open('x', encoding='utf-8') as out:
        json.dump(diagnose(a.mesh, ids, a.layers), out, indent=2, allow_nan=False); out.write('\n')


if __name__ == '__main__': main()
