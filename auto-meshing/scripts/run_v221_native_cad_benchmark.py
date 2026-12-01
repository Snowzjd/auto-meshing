#!/usr/bin/env python3
"""Build, reopen and mesh a public SpaceClaim solid fixture with V221.

This runner creates its own two-body fixture; it does not accept arbitrary CAD.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import time

from generate_scdoc_fixture import generate
from inspect_cht_mesh import inspect_cht_mesh, SPECS
from run_v221_benchmark import NATIVE, parse_reopen, run_fluent, write_json, write_journals, require_mesh_identity
from run_v221_cht_benchmark import acceptance_checks as surface_checks


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def validate_cad_reports(build, reopened, model):
    expected_bodies = {'fluid':([0,0,0,40,10,10],4000),
                       'solid':([0,-2,0,40,0,10],800)}
    def near_list(got, want):
        return len(got)==len(want) and all(math.isclose(float(a),b,rel_tol=0,abs_tol=.0001)
                                          for a,b in zip(got,want))
    for report, phase in [(build,'build'),(reopened,'independent_reopen')]:
        if report.get('status')!='passed' or report.get('phase')!=phase:
            raise ValueError('Native CAD stage did not pass: '+phase)
        if Path(report['model']).resolve()!=Path(model).resolve():
            raise ValueError('Native CAD report identifies a different model')
        if not math.isclose(report['force_share_tolerance_m'],1e-6,rel_tol=0,abs_tol=1e-15):
            raise ValueError('Unexpected sharing tolerance')
        snapshot=report['snapshot']
        if set(snapshot['bodies'])!=set(expected_bodies) or set(snapshot['groups'])!=set(SPECS):
            raise ValueError('Native body/group names differ from the fixture contract')
        for name,(bounds,volume) in expected_bodies.items():
            body=snapshot['bodies'][name]
            if (not near_list(body['bbox_mm'],bounds) or body['face_count']!=6 or
                not math.isclose(body['volume_mm3'],volume,rel_tol=0,abs_tol=.001)):
                raise ValueError('Native body geometry mismatch: '+name)
        for name,spec in SPECS.items():
            group=snapshot['groups'][name]
            count=2 if name=='fluid_solid_interface' else 1
            bounds=[1000*v for corner in spec[2] for v in corner]
            if (group['count']!=count or len(group['face_bbox_mm'])!=count or
                not all(near_list(b,bounds) for b in group['face_bbox_mm'])):
                raise ValueError('Native group geometry mismatch: '+name)
    return {'native_build':True,'independent_native_reopen':True,
            'two_body_geometry_contract':True,'eleven_named_selections':True}


def run_spaceclaim(executable, script, report_path, timeout):
    """Launch only a fresh task-owned headless process and require its report."""
    output=script.with_suffix('.console.txt')
    startup=None
    if os.name=='nt':
        startup=subprocess.STARTUPINFO()
        startup.dwFlags |= subprocess.STARTF_USESHOWWINDOW
        startup.wShowWindow=0
    with output.open('xb') as log:
        process=subprocess.Popen([str(executable),'/RunScript='+str(script),
            '/Headless=True','/ExitAfterScript=True'],cwd=script.parent,stdin=subprocess.DEVNULL,
            stdout=log,stderr=subprocess.STDOUT,startupinfo=startup)
        try:
            code=process.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            if os.name=='nt':
                subprocess.run(['taskkill','/PID',str(process.pid),'/T','/F'],
                    stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
            else:
                process.kill()
            process.wait(timeout=30)
            raise RuntimeError('Task-owned SpaceClaim process timed out')
    if code or not report_path.is_file():
        raise RuntimeError('SpaceClaim failed or produced no report: '+script.name)
    report=json.loads(report_path.read_text(encoding='utf-8'))
    if report.get('status')!='passed':
        raise RuntimeError('SpaceClaim script failed: '+str(report.get('error')))
    return report


def acceptance_checks(metrics,topology):
    checks=surface_checks(metrics,topology)
    # Native named selections transfer exactly; the surface fixture aliases do not apply.
    checks['output_name_contract']=set(topology['surfaces'])==set(SPECS)
    return checks


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--spaceclaim',type=Path,required=True)
    parser.add_argument('--fluent',type=Path,required=True)
    parser.add_argument('--run-dir',type=Path,required=True)
    parser.add_argument('--timeout',type=int,default=900)
    args=parser.parse_args()
    if not args.spaceclaim.is_file() or not args.fluent.is_file() or args.timeout<1:
        parser.error('Existing SpaceClaim/Fluent executables and a positive timeout are required')
    directory=args.run_dir.resolve()
    directory.mkdir(parents=True,exist_ok=False)
    paths=generate(directory/'cad')
    write_json(directory/'criteria.json',{'cell_limit_exclusive':1000000,
        'minimum_orthogonal_quality':.1,'total_volume_m3':4.8e-6,'volume_relative_tolerance':1e-6,
        'native_bodies':2,'named_selections':sorted(SPECS),'force_share_tolerance_m':1e-6,
        'exact_mesh_names':True,'shared_interface_area_m2':4e-4,'layers':0})
    start=time.monotonic()
    try:
        built=run_spaceclaim(args.spaceclaim.resolve(),paths['build_script'],paths['build_report'],args.timeout)
        before=sha(paths['model'])
        reopened=run_spaceclaim(args.spaceclaim.resolve(),paths['reopen_script'],paths['reopen_report'],args.timeout)
        cad_checks=validate_cad_reports(built,reopened,paths['model'])
        if sha(paths['model'])!=before:
            raise RuntimeError('CAD source bytes changed during independent reopen')
        config={'fixture':'cht','geometry_format':'scdoc','input':paths['model'].as_posix(),
                'input_sha256':before,'size_mm':1.0,'layers':0,'family':'poly-hexcore'}
        write_json(directory/'config.json',config)
        (directory/'workflow.py').write_text(NATIVE,encoding='ascii')
        write_journals(directory)
        generated=run_fluent(args.fluent.resolve(),directory,'generate.jou',True,args.timeout)
        if 'AUTO_MESH_GENERATED' not in generated:
            raise RuntimeError('Generation completion marker missing')
        mesh=directory/'mesh.msh.h5'
        topology=inspect_cht_mesh(mesh)
        write_json(directory/'topology.json',topology)
        require_mesh_identity(mesh,topology['source'])
        log=run_fluent(args.fluent.resolve(),directory,'reopen.jou',False,args.timeout)
        metrics=parse_reopen(log,expected_cell_zones=2)
        write_json(directory/'reopen-metrics.json',metrics)
        checks=acceptance_checks(metrics,topology)
        mesh_sha=require_mesh_identity(mesh,topology['source'])
        checks['mesh_identity']=True
        checks['source_unchanged']=sha(paths['model'])==before
        if not all(checks.values()):
            raise RuntimeError('Native CAD benchmark acceptance failed: '+str(checks))
        result={'status':'validated','scope':'public native two-body fixture; no general CAD or CFD claim',
                'cad':{'path':str(paths['model']),'bytes':paths['model'].stat().st_size,'sha256':before},
                'mesh':{'path':str(mesh),'bytes':mesh.stat().st_size,'sha256':mesh_sha},
                'cad_checks':cad_checks,'checks':checks,'metrics':metrics,
                'interfaces':topology['interfaces'],'elapsed_seconds':time.monotonic()-start}
        write_json(directory/'result.json',result)
        print(json.dumps(result,indent=2))
    except Exception as exc:
        write_json(directory/'failure.json',{'status':'failed','error':str(exc),
                                           'elapsed_seconds':time.monotonic()-start})
        raise


if __name__=='__main__':
    main()
