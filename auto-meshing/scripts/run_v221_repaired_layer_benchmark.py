#!/usr/bin/env python3
"""Reproduce one fixed public V221 duct repair; not a general CFD mesher.

The fixture surface spacing is 0.353553--0.5 mm; it is not a hard bound on
all edges in the final volume mesh. Case-to-mesh import loses boundary
condition values: this benchmark checks only boundary names and types, not a
CFD solution. All intermediate files, native logs and failures are retained.
"""
import argparse, json, re, sys
from pathlib import Path
import numpy as np
import h5py, shapely
from generate_mixed_surface_fixture import generate, verify
from repair_planar_duct_layers import run as repair, sha, extract_layer_paths
from run_v221_benchmark import run_fluent, parse_reopen, write_json
from inspect_v221_solver_mesh import inspect_solver_mesh
from inspect_boundary_layers import inspect_layers

CONTRACT={'first_height_m':.0001,'growth_rate':1.2,'total_height_m':.000364,'relative_tolerance':.05}


def quoted(path):
    path=str(Path(path).resolve()).replace('\\','/')
    if any(c in path for c in '"\n\r'): raise ValueError('unsupported character in Fluent path')
    return '"'+path+'"'


def journal(out,name,commands):
    log=out/(name+'.trn')
    text='/file/start-transcript '+quoted(log)+'\n'+commands+'\n/exit yes\n'
    (out/(name+'.jou')).write_text(text,encoding='ascii')
    return log


def stage(exe,out,name,commands,meshing,timeout):
    log=journal(out,name,commands)
    run_fluent(exe,out,name+'.jou',meshing,timeout)
    if not log.is_file(): raise RuntimeError('missing transcript '+name)
    return log.read_text(encoding='utf-8',errors='replace')


def zone_names(content):
    rows=re.findall(r'^\s*(\d+)\s+(\S+)\s+(fluid|wall|interior|velocity-inlet|pressure-outlet)\s+.*?\b(cell|face)\s*$',content,re.M)
    zones={name:(int(zid),typ,kind) for zid,name,typ,kind in rows}
    if len(zones)!=len(rows): raise RuntimeError('duplicate zone names')
    def exactly(pattern,typ,kind):
        found=[n for n,(_,t,k) in zones.items() if re.fullmatch(pattern,n) and t==typ and k==kind]
        if len(found)!=1: raise RuntimeError('unexpected input zone layout for '+pattern)
        return found[0]
    result={'core':exactly(r'fluid-\d+','fluid','cell'), 'prisms':exactly(r'prism-cells-\d+','fluid','cell'),
            'inlet':exactly(r'inlet','velocity-inlet','face'),'inlet_extra':exactly(r'inlet-quad:\d+','velocity-inlet','face'),
            'outlet':exactly(r'outlet','pressure-outlet','face'),'outlet_extra':exactly(r'outlet-quad:\d+','pressure-outlet','face')}
    for name in ('wall_ymin','wall_ymax','wall_zmin','wall_zmax'):
        exactly(name,'wall','face')
    return result


def validate_generation_log(text):
    # Require unique, ordered native parameter readbacks, layer creation and
    # completed volume generation. Echoes alone are not completion evidence.
    patterns=[r'(?m)^>\s*/mesh/prism/list-parameters\s*$',
              r'(?m)^prism/orthogonal-layers\s*=\s*(\d+)\s*$',
              r'(?m)^>\s*/mesh/prism/create\s+yes\s*$',
              r'(?m)^\s*Prism Layer 1:\s*$',
              r'(?m)^\s*Prism Layer 2:\s*$',
              r'(?m)^\s*Prism Layer 3:\s*$',
              r'(?m)^\s*19200 hexahedral cells created\b.*$',
              r'(?m)^>\s*/mesh/auto-mesh\s*$',
              r'(?m)^Merging Domains\.\.\.\s*$',
              r'(?m)^Quality Measure has been changed to Orthogonal Quality\.\s*$']
    matches=[list(re.finditer(p,text)) for p in patterns]
    if len(matches[0])!=2 or len(matches[1])!=2 or any(len(x)!=1 for x in matches[2:]):
        raise RuntimeError('native prism and volume evidence missing or repeated')
    if [m.group(1) for m in matches[1]] != ['3','3']:
        raise RuntimeError('native orthogonal readbacks must both equal 3')
    positions=[matches[0][0].start(),matches[1][0].start(),matches[2][0].start(),
               matches[3][0].start(),matches[4][0].start(),matches[5][0].start(),matches[6][0].start(),
               matches[0][1].start(),matches[1][1].start(),matches[7][0].start(),
               matches[8][0].start(),matches[9][0].start()]
    if positions!=sorted(positions) or len(set(positions))!=len(positions):
        raise RuntimeError('native prism and volume evidence out of order')


def merge(a,b): return '/mesh/modify-zones/merge-zones\n'+a+'\n'+b+'\n\n'


def require_identity(path, expected, label):
    if sha(path)!=expected: raise RuntimeError(label+' identity changed')


def compare_paths(before,after):
    a,b=extract_layer_paths(before),extract_layer_paths(after)
    if not a or set(a)!=set(b): raise RuntimeError('wall node paths differ between repaired source and final mesh')
    delta=np.array([b[k]-a[k] for k in a]); maximum=np.linalg.norm(delta,axis=2).max(axis=0)
    if np.any(maximum>1e-12): raise RuntimeError('wall layer node coordinates moved during normalization')
    return {'paths':len(a),'maximum_displacement_m_by_layer':maximum.tolist(),
            'source_sha256':sha(before),'final_sha256':sha(after)}


def execute(exe,out,timeout):
    fixture=generate(out/'fixture');surface=verify(fixture)
    write_json(out/'fixture'/'independent-verification.json',surface)
    if surface['sha256']!=sha(fixture): raise RuntimeError('fixture hash changed')
    mesh=out/'raw.msh.h5'
    generate_commands=('/file/read-mesh '+quoted(fixture)+'\n/boundary/manage/flip wall_ymin wall_ymax wall_zmin wall_zmax ()\n'
        '/mesh/prism/controls/zone-specific-growth/apply-growth\nwall_ymin wall_ymax wall_zmin wall_zmax ()\nminimum-height\ngeometric\n3\n0.0001\n1.2\nno\n'
        '/mesh/prism/controls/zone-specific-growth/list-growth\n/mesh/prism/controls/normal/orthogonal-layers 3\n'
        '/mesh/prism/list-parameters\n/mesh/prism/create yes\n/mesh/prism/list-parameters\n'
        '/mesh/hexcore/controls/octree-hexcore? no\n/mesh/hexcore/controls/maximum-cell-length 0.0005\n'
        '/mesh/auto-mesh\n\nnone\npyramids\nhexcore\nyes\nyes\n/file/write-mesh '+quoted(mesh)+'\n/mesh/check-mesh')
    text=stage(exe,out,'generate',generate_commands,True,timeout)
    require_identity(fixture,surface['sha256'],'fixture surface after generation')
    validate_generation_log(text)
    if 'Offset method: minimum-height' not in text or 'Auto mesh failed' in text:
        raise RuntimeError('native three-layer fixture generation not established')
    raw_sha=sha(mesh); rep=repair(mesh,out/'repair',raw_sha,surface['sha256']);fixed=out/'repair'/'mesh-coordinate-repair.msh.h5'
    if sha(mesh)!=raw_sha or sha(fixed)!=rep['repaired_sha256']: raise RuntimeError('repair identity mismatch')
    pre=stage(exe,out,'repair-reopen','/file/read-case '+quoted(fixed)+'\n/mesh/check\n/mesh/quality\n/define/boundary-conditions/list-zones',False,timeout)
    metrics=parse_reopen(pre,expected_cell_zones=2)
    if metrics['minimum_orthogonal_quality']<.1 or metrics['cells']>=1_000_000 or metrics['minimum_volume_m3']<=0:
        raise RuntimeError('repaired source quality/size failed')
    z=zone_names(pre);case=out/'normalized.cas.h5'
    commands=('/file/read-case '+quoted(fixed)+'\n'+merge(z['core'],z['prisms'])+
        '/mesh/modify-zones/zone-name\n'+z['core']+'\nfluid\n'+merge(z['inlet'],z['inlet_extra'])+
        merge(z['outlet'],z['outlet_extra'])+'/define/boundary-conditions/list-zones\n'
        '/mesh/polyhedra/convert-hanging-nodes\n/mesh/check\n/mesh/quality\n/define/boundary-conditions/list-zones\n'
        '/file/write-case '+quoted(case))
    normalize=stage(exe,out,'normalize',commands,False,timeout)
    if 'Converting cells with hanging nodes and edges to polyhedra' not in normalize:
        raise RuntimeError('hanging-node conversion not established')
    case_sha=sha(case);final=out/'final.msh.h5'
    save=stage(exe,out,'mesh-save','/file/read-mesh '+quoted(case)+'\n/mesh/check-mesh\n/file/write-mesh '+quoted(final),True,timeout)
    if sha(case)!=case_sha: raise RuntimeError('native mesher changed source case')
    prehash=sha(final);write_json(out/'identity-before.json',{'mesh_sha256':prehash,'case_sha256':case_sha})
    reopened=stage(exe,out,'final-reopen','/file/read-case '+quoted(final)+'\n/mesh/check\n/mesh/quality\n/define/boundary-conditions/list-zones',False,timeout)
    posthash=sha(final)
    if prehash!=posthash or sha(case)!=case_sha: raise RuntimeError('mesh identity changed during solver reopen')
    write_json(out/'identity-after.json',{'mesh_sha256':posthash,'case_sha256':sha(case)})
    notices=[line.strip() for line in save.splitlines() if re.match(r'^\s*Warning:',line,re.I) or 'loss of boundary conditions' in line.lower()]
    allowed={'Reading a case file as a mesh file results in loss of boundary conditions.',
             'Warning: zone 31 does not exist','Warning: zone 32 does not existdone.'}
    if any(n not in allowed for n in notices): raise RuntimeError('unexpected native save notice')
    manifest={'schema':'v221-solver-si-evidence-v1','mesh_path':str(final.resolve()),
              'mesh_sha256_before_reopen':prehash,'mesh_sha256_after_reopen':posthash,'coordinate_unit':'m','coordinate_scale':1,
              'save_transcript':{'path':str((out/'mesh-save-console.txt').resolve()),'sha256':sha(out/'mesh-save-console.txt')},
              'reopen_transcript':{'path':str((out/'final-reopen-console.txt').resolve()),'sha256':sha(out/'final-reopen-console.txt')},
              'save_notices':notices}
    manifest_path=out/'solver-si-evidence.json';write_json(manifest_path,manifest)
    structure=inspect_solver_mesh(final,manifest_path);write_json(out/'structure.json',structure)
    layers=inspect_layers(final,3,CONTRACT,solver_evidence=manifest_path);write_json(out/'layers.json',layers)
    if int(structure['counts']['encoded_cell_types'].get('4',0))<=0:
        raise RuntimeError('final mesh contains no hexahedral cells')
    final_metrics=parse_reopen(reopened,expected_cell_zones=1)
    if not structure['passed'] or not all(w['height_contract']['all_faces_satisfied'] for w in layers['walls'].values()):
        raise RuntimeError('final structural or wall-height check failed')
    if final_metrics['minimum_orthogonal_quality']<.1 or final_metrics['cells']>=1_000_000 or final_metrics['minimum_volume_m3']<=0:
        raise RuntimeError('final quality/size check failed')
    paths=compare_paths(fixed,final);write_json(out/'layer-path-comparison.json',paths)
    require_identity(fixture,surface['sha256'],'fixture surface after inspection')
    if sha(final)!=posthash or sha(fixed)!=rep['repaired_sha256'] or sha(mesh)!=raw_sha: raise RuntimeError('post-inspection identity mismatch')
    return {'status':'passed','family':'hexcore hybrid including polyhedral conversions','fixture_sha256':surface['sha256'],
            'raw_sha256':raw_sha,'repaired_sha256':rep['repaired_sha256'],'normalized_case_sha256':case_sha,
            'final_mesh_sha256':posthash,'metrics':final_metrics,'path_comparison':paths,'save_notices':notices,
            'scope':'public SI planar duct; boundary names and types only, no CFD solution or boundary condition values'}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--fluent',type=Path,required=True)
    p.add_argument('--run-dir',type=Path,required=True);p.add_argument('--timeout',type=int,default=900);a=p.parse_args()
    exe=a.fluent.resolve();out=a.run_dir.resolve()
    if not exe.is_file() or a.timeout<1: p.error('valid Fluent executable and positive timeout required')
    out.mkdir(parents=True,exist_ok=False)
    source_names=['generate_mixed_surface_fixture.py','repair_planar_duct_layers.py','run_v221_repaired_layer_benchmark.py',
                  'inspect_fluent_mesh.py','inspect_cht_mesh.py','inspect_boundary_layers.py','inspect_v221_solver_mesh.py','run_v221_benchmark.py']
    source_paths=[Path(__file__).resolve().parent/name for name in source_names]
    source_hashes={str(path):sha(path) for path in source_paths}
    write_json(out/'source-hashes-before.json',source_hashes)
    write_json(out/'runtime.json',{'python':sys.version,'numpy':np.__version__,
                                  'h5py':h5py.__version__,'shapely':shapely.__version__,
                                  'fluent_path':str(exe),'fluent_executable_sha256':sha(exe)})
    try:
        result=execute(exe,out,a.timeout)
        after={str(path):sha(path) for path in source_paths}
        write_json(out/'source-hashes-after.json',after)
        if after!=source_hashes: raise RuntimeError('source code changed during benchmark')
        result['source_hashes']=after;write_json(out/'result.json',result);print(json.dumps(result,indent=2))
    except Exception as exc:
        write_json(out/'failure.json',{'status':'failed','error':str(exc)});raise

if __name__=='__main__': main()
