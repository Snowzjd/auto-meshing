#!/usr/bin/env python3
"""Public planar duct fixture, metres; four quad walls and triangular end caps.

This fixed 40x10x10 mm benchmark is not an arbitrary geometry generator.
The source surface has 0.353553--0.5 mm edges, not a final-volume edge bound.
"""
import argparse, hashlib, json, re
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np

if not __debug__:
    raise RuntimeError("Optimized Python disables required geometry checks")


def generate(directory):
    out=Path(directory)
    out.mkdir(parents=True,exist_ok=False)
    names=['inlet','outlet','wall_ymin','wall_ymax','wall_zmin','wall_zmax'];types=[10,5,3,3,3,3]; verts=[];ids={};faces={n:[] for n in names}
    def node(k):
     if k not in ids:ids[k]=len(verts)+1;verts.append(np.array(k,dtype=float)*.0005)
     return ids[k]
    def add(name,ks,axis,sign):
     p=np.array(ks)*.0005
     if np.cross(p[1]-p[0],p[2]-p[0])[axis]*sign<0:ks=[ks[0]]+list(reversed(ks[1:]))
     faces[name].append([node(k) for k in ks])
    for x,n,s in [(0,'inlet',-1),(80,'outlet',1)]:
     for y in range(20):
      for z in range(20):
       corners=[(x,y,z),(x,y+1,z),(x,y+1,z+1),(x,y,z+1)]; center=(x,y+.5,z+.5)
       for j in range(4):add(n,[corners[j],corners[(j+1)%4],center],0,s)
    for axis,n,c,s in [(1,'wall_ymin',0,-1),(1,'wall_ymax',20,1),(2,'wall_zmin',0,-1),(2,'wall_zmax',20,1)]:
     for x in range(80):
      for t in range(20):
       def v(a,b):return (a,c,b) if axis==1 else (a,b,c)
       add(n,[v(x,t),v(x+1,t),v(x+1,t+1),v(x,t+1)],axis,s)
    lines=['(0 "Public mixed-end duct surface, metres")','(2 3)',f'(10 (0 1 {len(verts):x} 0 3))',f'(10 (1 1 {len(verts):x} 1 3)('];lines += [' '.join(format(v,'.17g') for v in p) for p in verts];lines+=['))',f'(13 (0 1 {sum(map(len,faces.values())):x} 0))'];first=1
    for i,(n,t) in enumerate(zip(names,types),2):
     fs=faces[n];last=first+len(fs)-1;lines.append(f'(13 ({i:x} {first:x} {last:x} {t:x} {3 if n in ("inlet","outlet") else 4})(');lines.extend(' '.join(f'{v:x}' for v in row)+' 0 0' for row in fs);lines.append('))');first=last+1
    for i,(n,t) in enumerate(zip(names,types),2):lines.append(f'(45 ({i:x} '+{3:'wall',5:'pressure-outlet',10:'velocity-inlet'}[t]+' '+n+')())')
    p=out/'surface.msh'
    with p.open('x',encoding='ascii',newline='\r\n') as f: f.write('\n'.join(lines)+'\n')
    return p


def verify(p):
    p=Path(p)
    text=p.read_text();xyz=np.array([[float(x) for x in line.split()] for line in re.search(r'\(10 \(1 1 [0-9a-f]+ 1 3\)\(\n(.*?)\n\)\)',text,re.S)[1].splitlines()]); m=re.findall(r'\(13 \(([0-9a-f]+) ([0-9a-f]+) ([0-9a-f]+) ([0-9a-f]+) ([34])\)\(\n(.*?)\n\)\)',text,re.S)
    node_header=re.search(r'\(10 \(0 1 ([0-9a-f]+) 0 3\)\)',text)
    node_section=re.search(r'\(10 \(1 1 ([0-9a-f]+) 1 3\)\(',text)
    assert node_header is not None and node_section is not None
    assert int(node_header.group(1),16)==len(xyz)==int(node_section.group(1),16)
    names=['inlet','outlet','wall_ymin','wall_ymax','wall_zmin','wall_zmax'];spec=[(0,0,-1,20,20),(0,.04,1,20,20),(1,0,-1,80,20),(1,.01,1,80,20),(2,0,-1,80,20),(2,.01,1,80,20)];edges=Counter();lengths=[];counts={};areas={}
    assert len(m)==6 and np.allclose(xyz.min(axis=0),[0,0,0],atol=1e-14,rtol=0) and np.allclose(xyz.max(axis=0),[.04,.01,.01],atol=1e-14,rtol=0)
    declared=re.search(r'\(13 \(0 1 ([0-9a-f]+) 0\)\)',text)
    assert declared is not None
    total=int(declared.group(1),16); next_face=1; seen_zone_ids=set()
    expected_types={'inlet':(10,'velocity-inlet'),'outlet':(5,'pressure-outlet'),
                    'wall_ymin':(3,'wall'),'wall_ymax':(3,'wall'),'wall_zmin':(3,'wall'),'wall_zmax':(3,'wall')}
    for rec,name,(axis,coord,sign,na,nb) in zip(m,names,spec):
     zid=int(rec[0],16);lo=int(rec[1],16);hi=int(rec[2],16);zone_type,text_type=expected_types[name]
     assert zid not in seen_zone_ids and int(rec[3],16)==zone_type and lo==next_face and hi>=lo
     seen_zone_ids.add(zid);next_face=hi+1
     assert re.search(r'\(45 \('+format(zid,'x')+' '+text_type+' '+name+r'\)\(\)\)',text)
     n=int(rec[4]);isend=name in ('inlet','outlet');assert n==(3 if isend else 4);zid=int(rec[0],16);assert re.search(r'\(45 \('+format(zid,'x')+r' [^ ]+ '+name+r'\)\(\)\)',text);rows=np.array([[int(s,16) for s in ln.split()] for ln in rec[5].splitlines()]);assert rows.shape==(na*nb*(4 if isend else 1),n+2) and np.all(rows[:,n:]==0);assert len(rows)==hi-lo+1;counts[name]=len(rows);occ=defaultdict(list);area=0;plane=[i for i in range(3) if i!=axis]
     for row in rows:
      assert np.all(row[:n]>=1) and np.all(row[:n]<=len(xyz))
      vs=row[:n]-1;assert len(set(vs))==n;q=xyz[vs];assert np.allclose(q[:,axis],coord,rtol=0,atol=1e-14);uv=q[:,plane];ix=np.rint(uv/.00025).astype(int);assert np.allclose(ix*.00025,uv,atol=1e-14,rtol=0);cent=uv.mean(axis=0);lo=np.floor((cent+1e-14)/.0005).astype(int);assert np.all(ix>=2*lo) and np.all(ix<=2*lo+2);occ[tuple(lo)].append(frozenset(map(tuple,ix)));normal=np.cross(q[1]-q[0],q[2]-q[0]);assert normal[axis]*sign>0;area+=np.linalg.norm(normal)/(2 if isend else 1)
      for i in range(n):
       a,b=int(vs[i]),int(vs[(i+1)%n]);edges[tuple(sorted((a,b)))]+=1;lengths.append(float(np.linalg.norm(xyz[a]-xyz[b])))
     assert set(occ)=={(i,j) for i in range(na) for j in range(nb)}
     for (i,j),group in occ.items():
      corners=[(2*i,2*j),(2*i+2,2*j),(2*i+2,2*j+2),(2*i,2*j+2)];c=(2*i+1,2*j+1);expected={frozenset((corners[k],corners[(k+1)%4],c)) for k in range(4)} if isend else {frozenset(corners)};assert set(group)==expected and len(group)==len(expected)
     areas[name]=area
    assert next_face==total+1
    assert all(v==2 for v in edges.values()) and min(lengths)>=.00025-1e-14 and max(lengths)<=.0005+1e-14
    r={'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'independent_ascii_parse':True,'node_count':len(xyz),'faces_by_zone':counts,'bounds_m':[xyz.min(axis=0).tolist(),xyz.max(axis=0).tolist()],'area_m2':areas,'expected_cell_tiling_and_outward_orientation':True,'all_undirected_edges_have_two_incident_faces':True,'edge_length_min_m':min(lengths),'edge_length_max_m':max(lengths),'first_transverse_row_m':.0005};return r


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out-dir',type=Path,required=True)
    args=parser.parse_args()
    path=generate(args.out_dir)
    report=verify(path)
    with (path.parent/'independent-verification.json').open('x',encoding='utf-8') as f:
        json.dump(report,f,indent=2,allow_nan=False)
    print(json.dumps(report,indent=2))

if __name__=='__main__': main()

