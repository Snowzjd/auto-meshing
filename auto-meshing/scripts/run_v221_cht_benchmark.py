#!/usr/bin/env python3
"""Generate and verify the public two-region V221 conjugate-interface fixture.

No thermal solution or boundary-layer test is performed by this benchmark.
"""
import argparse
import hashlib
import json
from pathlib import Path
import time

from generate_cht_fixture import generate
from inspect_cht_mesh import inspect_cht_mesh
from run_v221_benchmark import NATIVE, write_json, write_journals, run_fluent, parse_reopen, require_mesh_identity


OUTPUT_SURFACES = {'inlet','outlet','fluid_ymax:1','fluid_zmin','fluid_zmax',
                   'solid_xmin','solid_xmax','solid_ymin:1','solid_zmin','solid_zmax',
                   'fluid_solid_interface'}


def acceptance_checks(metrics, topology):
    return {
        'topology':topology['passed'],
        'cell_limit':0 < metrics['cells'] < 1000000,
        'cell_count_agrees':metrics['cells'] == topology['counts']['cells'],
        'two_cell_zones':metrics['cell_zones'] == 2,
        'quality':metrics['minimum_orthogonal_quality'] >= .1,
        'positive_volume':metrics['minimum_volume_m3'] > 0,
        'physical_total_volume':abs(metrics['total_volume_m3']/4.8e-6-1) <= 1e-6,
        'encoded_hexahedra_present':topology['counts']['encoded_cell_types'].get('4',0) > 0,
        'output_name_contract':set(topology['surfaces']) == OUTPUT_SURFACES,
        'region_name_type_contract':{(z['name'],z['type']) for z in topology['cell_regions']}
                                    == {('fluid','fluid'),('solid','solid')},
    }


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fluent',type=Path,required=True)
    parser.add_argument('--run-dir',type=Path,required=True)
    parser.add_argument('--size-mm',type=float,choices=[1.0,.5],default=1.0)
    parser.add_argument('--timeout',type=int,default=900)
    args=parser.parse_args()
    if not args.fluent.is_file() or args.timeout < 1:
        parser.error('An existing Fluent executable and positive timeout are required')
    directory=args.run_dir.resolve()
    directory.mkdir(parents=True,exist_ok=False)
    source,contract=generate(directory/'input')
    config={'fixture':'cht','input':source.resolve().as_posix(),'size_mm':args.size_mm,
            'layers':0,'family':'poly-hexcore','input_sha256':hashlib.sha256(source.read_bytes()).hexdigest()}
    write_json(directory/'config.json',config)
    write_json(directory/'criteria.json',{'cell_limit_exclusive':1000000,
        'minimum_orthogonal_quality':.1,'minimum_volume_positive':True,
        'total_volume_m3':4.8e-6,'volume_relative_tolerance':1e-6,
        'region_types':['fluid','solid'],'interface_plane':'y=0',
        'interface_area_m2':4e-4,'conformity':'same face nodes and two distinct region cells',
        'output_surface_names':sorted(OUTPUT_SURFACES),
        'explicit_name_mapping':{'fluid_ymax':'fluid_ymax:1','solid_ymin':'solid_ymin:1'},
        'boundary_layers':0})
    (directory/'workflow.py').write_text(NATIVE,encoding='ascii')
    write_journals(directory)
    start=time.monotonic()
    try:
        log=run_fluent(args.fluent.resolve(),directory,'generate.jou',True,args.timeout)
        if 'AUTO_MESH_GENERATED' not in log:
            raise RuntimeError('Generation completion marker missing')
        mesh=directory/'mesh.msh.h5'
        evidence=inspect_cht_mesh(mesh)
        write_json(directory/'topology.json',evidence)
        require_mesh_identity(mesh,evidence['source'])
        text=run_fluent(args.fluent.resolve(),directory,'reopen.jou',False,args.timeout)
        metrics=parse_reopen(text,expected_cell_zones=2)
        write_json(directory/'reopen-metrics.json',metrics)
        checks=acceptance_checks(metrics,evidence)
        mesh_sha=require_mesh_identity(mesh,evidence['source'])
        checks['mesh_identity']=True
        if not all(checks.values()):
            raise RuntimeError('Acceptance checks failed: '+str(checks))
        result={'status':'validated','scope':'synthetic two-region shared-interface mesh only; no CFD solution',
                'mesh_path':str(mesh),'bytes':mesh.stat().st_size,
                'sha256':mesh_sha,'metrics':metrics,
                'checks':checks,'interfaces':evidence['interfaces'],
                'elapsed_seconds':time.monotonic()-start}
        write_json(directory/'result.json',result)
        print(json.dumps(result,indent=2))
    except Exception as exc:
        write_json(directory/'failure.json',{'status':'failed','error':str(exc),
                                            'elapsed_seconds':time.monotonic()-start})
        raise


if __name__=='__main__':
    main()
