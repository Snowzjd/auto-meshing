#!/usr/bin/env python3
"""Coordinate-only, evidence-bounded repair for the fixed public planar duct.

This is not a general mesh repair tool. Source metres must be established by
an independently verified, native SI synthetic fixture and bound by SHA-256.
"""
import argparse, hashlib, json, shutil, sys
from collections import Counter
from pathlib import Path
import h5py, numpy as np

if not __debug__:
    raise RuntimeError('Optimized Python disables required mesh safety checks')
from inspect_boundary_layers import WALLS, _prism_step_details
from inspect_fluent_mesh import _coords, _sections, _scalar
from inspect_cht_mesh import _cell_types


def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''): h.update(block)
    return h.hexdigest()


def preflight(mesh, out, source_sha256, surface_sha256):
    mesh=Path(mesh); out=Path(out)
    if sha(mesh)!=source_sha256: raise ValueError('source SHA-256 does not match')
    if len(surface_sha256)!=64 or any(c not in '0123456789abcdef' for c in surface_sha256):
        raise ValueError('caller-declared lowercase surface SHA-256 required')
    sha_value=source_sha256
    with h5py.File(mesh) as f:
     m=f['meshes/1'];nc=_scalar(m.attrs,'cellCount');nf=_scalar(m.attrs,'faceCount');nv=_scalar(m.attrs,'nodeCount')
     xyz=_coords(m['nodes/coords'],nv);nn,ids=_sections(m['faces/nodes'],nf,'nodes');ids=ids-1
     c0=_sections(m['faces/c0'],nf,'array').astype(np.int64)-1;c1=_sections(m['faces/c1'],nf,'array').astype(np.int64)-1
     z=m['faces/zoneTopology'];names=z['name'][0].decode().split(';')
     zones=[{'name':n,'first':int(a),'last':int(b),'type':int(t)} for n,a,b,t in zip(names,z['minId'][:],z['maxId'][:],z['zoneType'][:])]
     cz=m['cells/zoneTopology']; cn=cz['name'][0].decode().split(';')
     prism=[(int(a),int(b)) for n,a,b in zip(cn,cz['minId'][:],cz['maxId'][:]) if n.startswith('prism-cells-')]
     if len(prism)!=1: raise ValueError('expected one native prism cell zone')
     cell_types=_cell_types(m['cells/ctype'],nc)
    assert np.allclose(xyz.min(axis=0),[0,0,0],rtol=0,atol=1e-12) and np.allclose(xyz.max(axis=0),[.04,.01,.01],rtol=0,atol=1e-12)
    off=np.r_[0,np.cumsum(nn)];faces=[ids[off[i]:off[i+1]].tolist() for i in range(nf)]
    cells=[[] for _ in range(nc)]
    for i,(a,b) in enumerate(zip(c0,c1)):
     if a>=0:cells[a].append(i)
     if b>=0:cells[b].append(i)
    wall_zones={z['name']:z for z in zones if z['name'] in WALLS};assert set(wall_zones)==set(WALLS)
    base=set()
    for z in wall_zones.values():
     for i in range(z['first']-1,z['last']):base.update(faces[i])
    constraints={};lineage={}; counts=Counter();d=[.0001,.00022,.000364]; layer_cells=set()
    report={'status':'running','source_sha256':sha_value,'caller_declared_surface_sha256':surface_sha256,
            'surface_mesh_association':'not established by standalone repair; caller must establish provenance',
            'declared_coordinate_unit':'m assumed from caller-controlled SI provenance and physical bounds',
            'coordinate_comparison_tolerance_m':1e-12,'frozen_contract_tolerance':.05,'failure':None}
    def fail(kind,detail):
     report['status']='rejected';report['failure']={'kind':kind,'detail':detail};report['counts']=dict(counts)
     (out/'preflight.json').write_text(json.dumps(report,indent=2));raise RuntimeError(kind+': '+str(detail))
    for name,z in wall_zones.items():
     axis,sign=WALLS[name];wall=0. if sign==1 else .01
     for fid in range(z['first']-1,z['last']):
      if any(abs(xyz[v,axis]-wall)>1e-12 for v in faces[fid]):fail('base_not_on_wall',{'wall':name,'face':fid+1})
      cell=int(c0[fid] if c0[fid]>=0 else c1[fid]);cap=fid;seen=set();current={v:v for v in faces[fid]}
      for layer in range(3):
       if cell<0 or cell in seen:fail('cycle_or_incomplete',{'wall':name,'face':fid+1,'layer':layer+1})
       seen.add(cell);layer_cells.add(cell);top,h,why,mapping=_prism_step_details(cap,cells[cell],faces,xyz,axis,sign)
       if why:fail('ambiguous_mapping',{'wall':name,'face':fid+1,'layer':layer+1,'reason':why})
       a,b=int(c0[top]),int(c1[top])
       if cell not in (a,b):fail('bad_adjacency',{'face':fid+1,'layer':layer+1})
       for origin,vertex in current.items():
        nxt,_=mapping[vertex];key=(name,origin,layer);previous=lineage.get(key)
        if previous is not None and previous!=nxt:fail('inconsistent_shared_node_path',{'wall':name,'origin':origin+1,'layer':layer+1,'node_a':previous+1,'node_b':nxt+1})
        lineage[key]=nxt;target=wall+sign*d[layer];ck=(nxt,axis);previous=constraints.get(ck)
        if previous is not None and abs(previous-target)>1e-12:fail('conflicting_normal_constraints',{'node':nxt+1,'axis':axis,'target_a':previous,'target_b':target})
        if nxt in base and abs(xyz[nxt,axis]-target)>1e-12:fail('original_wall_node_would_move',{'node':nxt+1,'axis':axis,'target':target,'actual':float(xyz[nxt,axis])})
        constraints[ck]=target;current[origin]=nxt;counts['path_constraints']+=1
       cell=b if a==cell else a;cap=top
      counts['faces_checked']+=1
    lo,hi=prism[0]; expected=set(range(lo-1,hi))
    if counts['faces_checked']!=6400 or len(expected)!=19200 or layer_cells!=expected or np.any(cell_types[lo-1:hi]!=4):
     fail('native_prism_zone_mismatch',{'wall_faces':counts['faces_checked'],'native_cells':len(expected),'path_cells':len(layer_cells),'set_equal':layer_cells==expected})
    report['native_prism_zone']={'first_id':lo,'last_id':hi,'cell_type':4,'native_cell_count':len(expected),'path_cell_count':len(layer_cells),'path_cell_set_equals_native_zone':True}
    # Inlet and outlet split zones are constrained to their respective planes.
    boundary_planes={}
    for z in zones:
     if z['type'] not in (5,10):continue
     plane=.04 if z['type']==5 else 0.
     for fid in range(z['first']-1,z['last']):
      for v in faces[fid]:
       prev=boundary_planes.get(v)
       if prev is not None and prev!=plane:fail('boundary_plane_conflict',{'node':v+1})
       if abs(xyz[v,0]-plane)>1e-12:fail('boundary_off_plane',{'node':v+1,'x':float(xyz[v,0])})
       boundary_planes[v]=plane
       if (v,0) in constraints and abs(constraints[v,0]-plane)>1e-12:fail('boundary_plane_displacement',{'node':v+1})
    counts['unique_constraints']=len(constraints);counts['original_wall_nodes']=len(base);counts['plane_nodes']=len(boundary_planes)
    keys=np.array(list(constraints),dtype=np.int64);values=np.array([constraints[tuple(k)] for k in keys])
    np.savez_compressed(out/'constraints.npz',node=keys[:,0],axis=keys[:,1],target=values,
                        wall_base=np.array(sorted(base),dtype=np.int64),plane_nodes=np.array(sorted(boundary_planes),dtype=np.int64))
    report['status']='no_conflicts';report['counts']=dict(counts);report['unique_movable_nodes']=int(len(set(keys[:,0])))
    (out/'preflight.json').write_text(json.dumps(report,indent=2));return report


def repair(src, out):
    src=Path(src); out=Path(out)
    pre=json.loads((out/'preflight.json').read_text()); dst=out/'mesh-coordinate-repair.msh.h5'
    assert sha(src)==pre['source_sha256'] and not dst.exists()
    c=np.load(out/'constraints.npz');shutil.copyfile(src,dst)
    with h5py.File(src) as f:before=_coords(f['meshes/1/nodes/coords'],_scalar(f['meshes/1'].attrs,'nodeCount'))
    after=before.copy();after[c['node'],c['axis']]=c['target']
    assert np.isfinite(after).all() and np.array_equal(after[c['wall_base']],before[c['wall_base']])
    assert np.array_equal(after[c['plane_nodes'],0],before[c['plane_nodes'],0])
    assert np.allclose(after.min(axis=0),[0,0,0],atol=1e-12,rtol=0) and np.allclose(after.max(axis=0),[.04,.01,.01],atol=1e-12,rtol=0)
    changed=np.flatnonzero(np.any(after!=before,axis=1));dist=np.linalg.norm(after[changed]-before[changed],axis=1)
    np.savez_compressed(out/'changed-nodes.npz',node_id=changed+1,before_m=before[changed],after_m=after[changed],displacement_m=dist)
    with h5py.File(dst,'r+') as f:
     for data in f['meshes/1/nodes/coords'].values():
      a,b=_scalar(data.attrs,'minId'),_scalar(data.attrs,'maxId');data[:]=after[a-1:b]
    # Compare every HDF object, every attribute, and every non-coordinate dataset.
    noncoord=0;coords=0
    def attrs_equal(a,b):
     assert set(a.attrs.keys())==set(b.attrs.keys())
     for k in a.attrs:
      av,bv=np.asarray(a.attrs[k]),np.asarray(b.attrs[k]);assert av.dtype==bv.dtype and av.shape==bv.shape and np.array_equal(av,bv)
    with h5py.File(src) as a,h5py.File(dst) as b:
     attrs_equal(a,b);paths=[];a.visit(paths.append);paths2=[];b.visit(paths2.append);assert paths==paths2
     for name in paths:
      x,y=a[name],b[name];assert type(x)==type(y);attrs_equal(x,y)
      if isinstance(x,h5py.Dataset):
       assert x.dtype==y.dtype and x.shape==y.shape
       if name.startswith('meshes/1/nodes/coords/'):
        lo,hi=_scalar(x.attrs,'minId'),_scalar(x.attrs,'maxId');assert np.array_equal(y[:],after[lo-1:hi]);coords+=1
       else:
        assert np.array_equal(x[()],y[()]);noncoord+=1
     assert sha(src)==pre['source_sha256']
    info={'status':'coordinate_copy_written_nonacceptance','source_sha256':sha(src),'repaired_sha256':sha(dst),
          'nodes_changed':len(changed),'displacement_min_m':float(dist.min()),'displacement_max_m':float(dist.max()),
          'displacement_mean_m':float(dist.mean()),'coordinate_sections':coords,'non_coordinate_datasets_equal':noncoord,
          'all_hdf_objects_and_attributes_equal':True,'all_noncoordinate_data_equal':True,
          'original_wall_nodes_unchanged':True,'inlet_outlet_plane_coordinates_unchanged':True,
          'all_coordinates_finite':True,'bounds_m':[after.min(axis=0).tolist(),after.max(axis=0).tolist()],
          'unit_evidence':'SI origin must be established by caller; native HDF unit metadata absent'}
    (out/'repair.json').write_text(json.dumps(info,indent=2))
    return info


def run(source, out_dir, source_sha256, surface_sha256):
    source=Path(source).resolve(); out=Path(out_dir).resolve()
    if not source.is_file(): raise FileNotFoundError(source)
    if out==source.parent or out in source.parents:
        raise ValueError('output must be a fresh child directory distinct from source directory')
    out.mkdir(parents=True,exist_ok=False)
    try:
        preflight(source,out,source_sha256,surface_sha256)
        return repair(source,out)
    except Exception as e:
        with (out/'failure.json').open('x',encoding='utf-8') as f:
            json.dump({'status':'failed','error':str(e)},f,indent=2)
        raise



def read_c1(m,nf):
 g=m['faces/c1']; sections=list(g.values())
 if len(sections)!=1: return _sections(g,nf,'array').astype(np.int64)
 assert _scalar(sections[0].attrs,'minId')==1
 v=sections[0][:].astype(np.int64); hi=_scalar(sections[0].attrs,'maxId');assert len(v)==hi and hi<=nf
 if hi<nf:
  z=m['faces/zoneTopology']
  for lo,end,t in zip(z['minId'][:],z['maxId'][:],z['zoneType'][:]):
   if int(end)>hi: assert int(lo)>hi and int(t) in (3,5,10)
  v=np.r_[v,np.zeros(nf-hi,dtype=np.int64)]
 return v

def extract_layer_paths(path):
 with h5py.File(path) as f:
  m=f['meshes/1'];nv=_scalar(m.attrs,'nodeCount');nf=_scalar(m.attrs,'faceCount');nc=_scalar(m.attrs,'cellCount'); xyz=_coords(m['nodes/coords'],nv); nn,ids=_sections(m['faces/nodes'],nf,'nodes');ids-=1;c0=_sections(m['faces/c0'],nf,'array').astype(np.int64)-1;c1=read_c1(m,nf)-1;z=m['faces/zoneTopology'];zones=[(n,int(a),int(b)) for n,a,b in zip(z['name'][0].decode().split(';'),z['minId'][:],z['maxId'][:])]
 off=np.r_[0,np.cumsum(nn)];faces=[ids[off[i]:off[i+1]].tolist() for i in range(nf)];cells=[[] for _ in range(nc)]
 for i,(a,b) in enumerate(zip(c0,c1)):
  if a>=0:cells[a].append(i)
  if b>=0:cells[b].append(i)
 paths={}
 for name,lo,hi in zones:
  if name not in WALLS:continue
  axis,sign=WALLS[name]
  for fid in range(lo-1,hi):
   cap=fid;cell=int(c0[fid] if c0[fid]>=0 else c1[fid]);current={v:v for v in faces[fid]}; lineage={v:[] for v in faces[fid]};seen=set()
   for layer in range(3):
    if cell<0 or cell in seen:raise RuntimeError(('incomplete',name,fid,layer))
    seen.add(cell);top,h,why,mapping=_prism_step_details(cap,cells[cell],faces,xyz,axis,sign)
    if why:raise RuntimeError((name,fid,layer,why))
    for origin,vertex in current.items():
     v,_=mapping[vertex];lineage[origin].append(v);current[origin]=v
    a,b=int(c0[top]),int(c1[top]);cell=b if a==cell else a;cap=top
   for origin,nodes in lineage.items():
    key=(name,*np.round(xyz[origin],12));v=xyz[nodes];prior=paths.get(key)
    if prior is not None and not np.allclose(prior,v,atol=1e-12,rtol=0):raise RuntimeError(('inconsistent path',key))
    paths[key]=v
 return paths

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',required=True,type=Path);p.add_argument('--out-dir',required=True,type=Path)
    p.add_argument('--source-sha256',required=True);p.add_argument('--surface-sha256',required=True)
    a=p.parse_args();print(json.dumps(run(a.input,a.out_dir,a.source_sha256,a.surface_sha256),indent=2))

if __name__=='__main__': main()
