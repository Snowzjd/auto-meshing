#!/usr/bin/env python3
"""Inspect a native-normalized V221 synthetic duct with explicit SI provenance.

The JSON manifest must contain ``schema='v221-solver-si-evidence-v1'``, the
absolute ``mesh_path``, ``mesh_sha256_before_reopen`` and
``mesh_sha256_after_reopen``, ``coordinate_unit='m'``, ``coordinate_scale=1``,
and ``save_transcript`` and ``reopen_transcript`` objects with absolute ``path``
and ``sha256``. ``save_notices`` is the exact list of observed allowed save
notices, and may be omitted only when there are none. Both transcripts must be from the native operations on that
path, and the hashes must have been captured at those operations, not inferred
afterward. A manifest records provenance; it cannot cryptographically prove
that the recorded operations or hashes were honestly captured.

This checks structural and planar geometric evidence only. It does not certify
cell quality, volume positivity, inflation height, solver convergence, or the
absence of cell self-intersection. Those are separate gates.
"""
import argparse
from collections import Counter
import hashlib
import json
import math
import re
from pathlib import Path

import h5py
import numpy as np
from shapely.geometry import Polygon, box
from shapely.ops import unary_union

from inspect_cht_mesh import _cell_types
from inspect_fluent_mesh import (CELL_TYPE_LABELS, UnsupportedMesh, _coords,
                                 _scalar, _sections, _text, _zone_table)
from run_v221_benchmark import contains_fluent_error, parse_reopen


SPECS = {'inlet': (10, 0, 0., (0.,0.,.01,.01)),
         'outlet': (5, 0, .04, (0.,0.,.01,.01)),
         'wall_ymin': (3, 1, 0., (0.,0.,.04,.01)),
         'wall_ymax': (3, 1, .01, (0.,0.,.04,.01)),
         'wall_zmin': (3, 2, 0., (0.,0.,.04,.01)),
         'wall_zmax': (3, 2, .01, (0.,0.,.04,.01))}


def _sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1024*1024),b''):
            h.update(chunk)
    return h.hexdigest()


def _same_path(a,b):
    # Native Windows transcripts commonly use forward slashes.
    return str(Path(a).resolve()).replace('\\','/').casefold() == str(Path(b).resolve()).replace('\\','/').casefold()


def _command_section(text,command):
    pattern = r'(?m)^(?:Meshing)?>\s*'+re.escape(command)+r'\s+"([^"\r\n]+)"'
    matches = list(re.finditer(pattern,text))
    if len(matches)!=1:
        raise UnsupportedMesh('missing or ambiguous transcript command '+command)
    return matches[0].group(1)


def _evidence(mesh,manifest_path):
    try:
        manifest = json.loads(manifest_path.read_text(encoding='utf-8'))
        if manifest['schema'] != 'v221-solver-si-evidence-v1':
            raise UnsupportedMesh('unsupported SI evidence schema')
        if (manifest['coordinate_unit'] != 'm' or isinstance(manifest['coordinate_scale'],bool)
                or manifest['coordinate_scale'] != 1):
            raise UnsupportedMesh('SI evidence must declare m and scale 1')
        if not Path(manifest['mesh_path']).is_absolute() or not _same_path(manifest['mesh_path'],mesh):
            raise UnsupportedMesh('manifest mesh path mismatch')
        digest=_sha(mesh)
        if manifest['mesh_sha256_before_reopen'] != digest or manifest['mesh_sha256_after_reopen'] != digest:
            raise UnsupportedMesh('mesh hash differs from captured reopen hashes')
        logs={}
        for label in ('save_transcript','reopen_transcript'):
            record=manifest[label]; path=Path(record['path'])
            if not path.is_absolute() or _sha(path) != record['sha256']:
                raise UnsupportedMesh('missing or mismatched '+label+' hash')
            logs[label]=path.read_text(encoding='utf-8',errors='replace')
        save,reopen=logs['save_transcript'],logs['reopen_transcript']
        save_command='/file/write-mesh' if mesh.name.endswith('.msh.h5') else '/file/write-case'
        if not _same_path(_command_section(save,save_command),mesh):
            raise UnsupportedMesh('native saved-case path mismatch')
        if not _same_path(_command_section(reopen,'/file/read-case'),mesh):
            raise UnsupportedMesh('native reopened-case path mismatch')
        if not re.search(r'(?i)(?:ANSYS Fluent 2022 R1|fluent22\.1\.0|ANSYS_FLUENT 22\.1)',save):
            raise UnsupportedMesh('native save transcript does not identify V221')
        if not re.search(r'(?i)(?:ANSYS Fluent 2022 R1|fluent22\.1\.0|ANSYS_FLUENT 22\.1)',reopen):
            raise UnsupportedMesh('native reopen transcript does not identify V221')
        if contains_fluent_error(save) or contains_fluent_error(reopen):
            raise UnsupportedMesh('native transcript contains error')
        notices=[line.strip() for line in save.splitlines() if re.match(r'^\s*Warning:',line,re.I)
                 or 'loss of boundary conditions' in line.lower()]
        allowed={'Reading a case file as a mesh file results in loss of boundary conditions.',
                 'Warning: zone 31 does not exist','Warning: zone 32 does not existdone.'}
        if any(n not in allowed for n in notices) or manifest.get('save_notices',[]) != notices:
            raise UnsupportedMesh('native save notices are unrecognized or not explicitly disclosed')
        write_pos=save.index(save_command)
        saved=save[write_pos:]
        if not re.search(r'(?is)(?:Writing mesh\s*\.\.\.|writing\s+\d+\s+face zones).*?Done\.',saved):
            raise UnsupportedMesh('native case save not completed')
        metrics=parse_reopen(reopen,expected_cell_zones=1)
        zone_text=reopen[reopen.index('/define/boundary-conditions/list-zones'):reopen.index('/exit',reopen.index('/define/boundary-conditions/list-zones'))]
        native_zones=[{'zone_id':int(i),'name':name,'type':typ,'kind':kind} for i,name,typ,kind in
                      re.findall(r'(?m)^\s*(\d+)\s+(\S+)\s+(\S+)\s+.*?\b(cell|face)\s*$',zone_text)]
        if len(native_zones)<8 or len({z['zone_id'] for z in native_zones})!=len(native_zones):
            raise UnsupportedMesh('missing or duplicate native zone table')
        cells=[z for z in native_zones if z['kind']=='cell'];faces=[z for z in native_zones if z['kind']=='face']
        external_types={'inlet':'velocity-inlet','outlet':'pressure-outlet',
                        'wall_ymin':'wall','wall_ymax':'wall','wall_zmin':'wall','wall_zmax':'wall'}
        external=[z for z in faces if z['type']!='interior']
        if (len(cells)!=1 or cells[0]['type']!='fluid' or cells[0]['name']!='fluid' or
            len(external)!=6 or {z['name']:z['type'] for z in external}!=external_types):
            raise UnsupportedMesh('native zone names, types, or fluid count mismatch')
        bounds=[]
        for axis in 'xyz':
            found=re.findall(rf'{axis}-coordinate:\s*min\s*\(m\)\s*=\s*([\d.eE+\-]+),\s*max\s*\(m\)\s*=\s*([\d.eE+\-]+)',reopen,re.I)
            if len(found)!=1: raise UnsupportedMesh('missing or ambiguous native SI bounds')
            bounds.append([float(v) for v in found[0]])
        native_bounds=np.array(bounds).T
        if not np.isfinite(native_bounds).all() or not np.allclose(native_bounds,[[0,0,0],[.04,.01,.01]],rtol=0,atol=1e-8):
            raise UnsupportedMesh('native SI bounds mismatch')
        if not math.isclose(metrics['total_volume_m3'],4e-6,rel_tol=1e-6,abs_tol=0):
            raise UnsupportedMesh('native SI total volume mismatch')
        return {'mesh_sha256':digest,'manifest_sha256':_sha(manifest_path),
                'save_transcript_sha256':manifest['save_transcript']['sha256'],
                'reopen_transcript_sha256':manifest['reopen_transcript']['sha256'],
                'native_bounds_m':native_bounds.tolist(),'native_cell_count':metrics['cells'],
                'native_total_volume_m3':metrics['total_volume_m3'],
                'coordinate_unit':'m','coordinate_scale':1,'native_zones':native_zones,
                'save_notices':notices}
    except (KeyError,TypeError,ValueError,OSError,UnicodeError) as exc:
        if isinstance(exc,UnsupportedMesh): raise
        raise UnsupportedMesh('invalid SI provenance: '+str(exc)) from exc


def _c1_prefix(group,nface,interior_last):
    # The observed solver HDF stores c1 only for the contiguous leading interior
    # zones. Missing arbitrary IDs or missing boundary entries elsewhere fail.
    if _scalar(group.attrs,'nSections') != len(group):
        raise UnsupportedMesh('incorrect c1 section count')
    items=sorted(group.values(),key=lambda x:_scalar(x.attrs,'minId'))
    pos=1; arrays=[]
    for item in items:
        lo,hi=_scalar(item.attrs,'minId'),_scalar(item.attrs,'maxId')
        data=np.asarray(item[:],dtype=np.int64)
        if lo!=pos or hi<lo or data.shape!=(hi-lo+1,):
            raise UnsupportedMesh('invalid c1 prefix encoding')
        arrays.append(data);pos=hi+1
    if pos!=interior_last+1:
        raise UnsupportedMesh('c1 does not cover exactly the interior prefix')
    return np.r_[np.concatenate(arrays),np.zeros(nface-interior_last,dtype=np.int64)]


def read_solver_mesh(path):
    """Read observed normalized schema; raw coordinates are NOT unit evidence.

    Returns 1-based face-node and cell IDs (zero denotes a missing boundary c1).
    This low-level reader does not establish geometric or solver acceptance.
    """
    path=Path(path).resolve()
    try:
        with h5py.File(path,'r') as f:
            if set(f['meshes']) != {'1'} or _text(f['settings/Version'])!='22.1':
                raise UnsupportedMesh('expected one Fluent V221 mesh')
            m=f['meshes/1']
            if _scalar(m.attrs,'dimension')!=3 or _scalar(m.attrs,'version')!=2:
                raise UnsupportedMesh('unexpected mesh dimension/version')
            if 'units' in m.attrs:
                unit=m.attrs['units']
                if isinstance(unit,bytes): unit=unit.decode('utf-8')
                if unit!='m': raise UnsupportedMesh('HDF units contradict SI evidence')
            if 'Cortex Variables' in f['settings']:
                matches=re.findall(r'\(meshing-to-solver-scaling-factor\s+([^\s()]+)\)',_text(f['settings/Cortex Variables']))
                if matches and (len(matches)!=1 or float(matches[0])!=1.):
                    raise UnsupportedMesh('HDF scaling contradicts SI evidence')
            if any(_scalar(m.attrs,k)!=0 for k in ('nodeOffset','faceOffset','cellOffset')):
                raise UnsupportedMesh('nonzero ID offsets unsupported')
            nnode,nface,ncell=(_scalar(m.attrs,k) for k in ('nodeCount','faceCount','cellCount'))
            if min(nnode,nface,ncell)<1:
                raise UnsupportedMesh('empty mesh')
            origin=_text(f['settings/Solver'])
            if origin not in ('ANSYS_FLUENT','ANSYS_FLUENT_MESHING'):
                raise UnsupportedMesh('unsupported native solver/mesher schema')
            if 'tree' in m['faces']:
                raise UnsupportedMesh('parent/child face tree unsupported')
            cz=m['cells/zoneTopology']
            if (_scalar(cz.attrs,'nZones')!=1 or _text(cz['name'])!='fluid' or
                list(cz['minId'][:])!=[1] or list(cz['maxId'][:])!=[ncell] or
                list(cz['childZoneId'][:])!=[0] or
                (origin=='ANSYS_FLUENT' and list(cz['zoneType'][:])!=[1]) or
                (origin=='ANSYS_FLUENT_MESHING' and 'zoneType' in cz)):
                raise UnsupportedMesh('expected exactly one fluid cell zone')
            fluid_id=int(cz['id'][0])
            threads=re.findall(r'\(39\s+\((\d+)\s+([^\s()]+)\s+([^\s()]+)',_text(f['settings/Thread Variables']))
            if [(int(i),t,n) for i,t,n in threads if int(i)==fluid_id] != [(fluid_id,'fluid','fluid')]:
                raise UnsupportedMesh('fluid thread identity mismatch')
            ct=_cell_types(m['cells/ctype'],ncell)
            if ct.ndim!=1 or not set(map(int,np.unique(ct)))<=set(CELL_TYPE_LABELS):
                raise UnsupportedMesh('unsupported cell type')
            xyz=_coords(m['nodes/coords'],nnode)
            nn,ids=_sections(m['faces/nodes'],nface,'nodes')
            c0=_sections(m['faces/c0'],nface,'array').astype(np.int64)
            zones=_zone_table(m['faces/zoneTopology'],nface)
            interiors=[z for z in zones if z['zone_type'] in (2,15)]
            boundaries=[z for z in zones if z['zone_type'] not in (2,15)]
            if not interiors or len(boundaries)!=6 or {z['name'] for z in boundaries}!=set(SPECS):
                raise UnsupportedMesh('expected exact six boundary names and interior zones')
            if any(z['zone_type']!=SPECS[z['name']][0] for z in boundaries):
                raise UnsupportedMesh('boundary type mismatch')
            ordered=sorted(zones,key=lambda z:z['first'])
            n_interiors=len(interiors)
            if any(z['zone_type'] not in (2,15) for z in ordered[:n_interiors]) or any(z['zone_type'] in (2,15) for z in ordered[n_interiors:]):
                raise UnsupportedMesh('interior zones must be a contiguous ID prefix')
            interior_last=ordered[n_interiors-1]['last']
            if origin=='ANSYS_FLUENT':
                c1=_c1_prefix(m['faces/c1'],nface,interior_last)
            else:
                c1=_sections(m['faces/c1'],nface,'array').astype(np.int64)
            ztab=m['faces/zoneTopology']
            if origin=='ANSYS_FLUENT':
                if (len(ztab['c0'])!=len(zones) or len(ztab['c1'])!=len(zones) or
                    any(int(v)!=fluid_id for v in ztab['c0'][:])):
                    raise UnsupportedMesh('face-zone c0 fluid identity mismatch')
                if any(int(v)!=(fluid_id if z['zone_type'] in (2,15) else 0) for z,v in zip(zones,ztab['c1'][:])):
                    raise UnsupportedMesh('face-zone c1 fluid identity mismatch')
            elif 'c0' in ztab or 'c1' in ztab:
                raise UnsupportedMesh('unexpected mesher face-zone cell metadata')
    except (KeyError,TypeError,IndexError,UnicodeError,OverflowError) as exc:
        raise UnsupportedMesh('unsupported HDF5 structure: '+str(exc)) from exc

    if not np.isfinite(xyz).all() or np.any(ids<1) or np.any(ids>nnode):
        raise UnsupportedMesh('nonfinite coordinates or invalid face node IDs')
    if np.any((c0<1)|(c0>ncell)) or np.any((c1<0)|(c1>ncell)):
        raise UnsupportedMesh('invalid face-cell IDs')
    if np.any((c1[:interior_last]<1)|(c0[:interior_last]==c1[:interior_last])) or np.any(c1[interior_last:]!=0):
        raise UnsupportedMesh('invalid interior or boundary face adjacency')
    if any(z['face_type'] in (3,4) and np.any(nn[z['first']-1:z['last']]!=z['face_type']) for z in zones):
        raise UnsupportedMesh('face type/node-count mismatch')
    return {'xyz':xyz,'nn':nn,'ids':ids,'c0':c0,'c1':c1,'zones':zones,'ct':ct,
            'node_count':nnode,'face_count':nface,'cell_count':ncell,
            'nnode':nnode,'nface':nface,'ncell':ncell,
            'interior_last':interior_last,'boundaries':boundaries,'fluid_zone_id':fluid_id,
            'native_format':origin}


def inspect_solver_mesh(path,manifest_path):
    path,manifest_path=Path(path).resolve(),Path(manifest_path).resolve()
    evidence=_evidence(path,manifest_path)
    data=read_solver_mesh(path)
    xyz,nn,ids,c0,c1,zones,ct=(data[k] for k in ('xyz','nn','ids','c0','c1','zones','ct'))
    nnode,nface,ncell=(data[k] for k in ('node_count','face_count','cell_count'))
    interior_last,boundaries=data['interior_last'],data['boundaries']
    if ncell!=evidence['native_cell_count']:
        raise UnsupportedMesh('cell count mismatch with native reopen')
    native_expected={(data['fluid_zone_id'],'fluid','fluid','cell')}
    types={2:'interior',15:'interior',3:'wall',5:'pressure-outlet',10:'velocity-inlet'}
    native_expected.update((z['zone_id'],z['name'],types[z['zone_type']],'face') for z in zones)
    native_actual={(z['zone_id'],z['name'],z['type'],z['kind']) for z in evidence['native_zones']}
    if native_expected!=native_actual:
        raise UnsupportedMesh('native and HDF zone identity/type mismatch')
    used=np.unique(ids)-1;bounds=[xyz[used].min(axis=0).tolist(),xyz[used].max(axis=0).tolist()]
    if not np.allclose(bounds,[[0,0,0],[.04,.01,.01]],rtol=0,atol=1e-8):
        raise UnsupportedMesh('geometry bounds mismatch')
    parent=np.arange(ncell);degree=np.zeros(ncell,dtype=np.int64)
    def root(x):
        while parent[x]!=x:
            parent[x]=parent[parent[x]];x=int(parent[x])
        return x
    for a,b in zip(c0[:interior_last]-1,c1[:interior_last]-1):
        a,b=int(a),int(b);degree[a]+=1;degree[b]+=1;ra,rb=root(a),root(b)
        if ra!=rb: parent[rb]=ra
    components=len({root(i) for i in range(ncell)})
    if components!=1 or np.any(degree==0):
        raise UnsupportedMesh('disconnected or isolated cells')
    offsets=np.r_[0,np.cumsum(nn)];surfaces={};boundary_edges=Counter()
    for face in range(nface):
        face_nodes=ids[offsets[face]:offsets[face+1]]
        if len(set(face_nodes))!=len(face_nodes):
            raise UnsupportedMesh('face has repeated nodes')
    for zone in boundaries:
        name=zone['name'];_,axis,plane,rectangle=SPECS[name];plane_axes=[i for i in range(3) if i!=axis]
        polygons=[];face_ids=range(zone['first']-1,zone['last'])
        for face in face_ids:
            vertex_ids=ids[offsets[face]:offsets[face+1]]-1
            if len(set(vertex_ids))!=len(vertex_ids): raise UnsupportedMesh('boundary face has repeated nodes')
            points=xyz[vertex_ids]
            for i in range(len(vertex_ids)):
                boundary_edges[tuple(sorted((int(vertex_ids[i]),int(vertex_ids[(i+1)%len(vertex_ids)]))))]+=1
            if not np.allclose(points[:,axis],plane,rtol=0,atol=1e-8):
                raise UnsupportedMesh('boundary face off named plane: '+name)
            poly=Polygon(points[:,plane_axes])
            if not poly.is_valid or poly.area<=0: raise UnsupportedMesh('invalid boundary polygon: '+name)
            polygons.append(poly)
        union=unary_union(polygons);target=box(*rectangle)
        overlap=sum(p.area for p in polygons)-union.area
        missing_or_excess=target.symmetric_difference(union).area
        if overlap>1e-10 or missing_or_excess>1e-10:
            raise UnsupportedMesh('boundary coverage or overlap failed: '+name)
        surfaces[name]={'face_count':len(polygons),'union_area_m2':union.area,
                        'overlap_area_m2':overlap,'symmetric_difference_m2':missing_or_excess}
    if not boundary_edges or any(v!=2 for v in boundary_edges.values()):
        raise UnsupportedMesh('outer boundary is not edge-manifold')
    if _sha(path)!=evidence['mesh_sha256']:
        raise UnsupportedMesh('mesh changed during inspection')
    type_counts={str(int(k)):int(v) for k,v in zip(*np.unique(ct,return_counts=True))}
    return {'scope':'V221 solver-SI duct structure and planar boundary geometry only',
            'source':{'path':str(path),'bytes':path.stat().st_size,'sha256':evidence['mesh_sha256']},'unit_evidence':evidence,
            'counts':{'nodes':nnode,'faces':nface,'cells':ncell,'interior_faces':interior_last,
                      'stored_nodes':nnode,'used_face_nodes':len(used),'unused_stored_nodes':nnode-len(used),
                      'encoded_cell_types':type_counts,'cell_types':type_counts},
            'cell_type_labels':{str(k):v for k,v in CELL_TYPE_LABELS.items()},
            'cell_components':components,'boundary_edge_count':len(boundary_edges),'boundaries':surfaces,'passed':True,
            'limitations':['No cell quality, positive cell-volume, inflation-height, solver-convergence, or 3D cell self-intersection certification.',
                           'Evidence manifest records provenance and is not a cryptographic attestation of native execution.']}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('mesh',type=Path)
    p.add_argument('--unit-evidence',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    args=p.parse_args()
    try:
        result=inspect_solver_mesh(args.mesh,args.unit_evidence)
        with args.out.open('x',encoding='utf-8') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    except (OSError,ValueError) as exc:p.exit(2,'inspection failed: '+str(exc)+'\n')
    return 0


if __name__=='__main__':raise SystemExit(main())
