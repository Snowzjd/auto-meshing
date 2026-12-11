"""Guarded V221 Watertight airfoil generation and independent Solver reopen."""

from dataclasses import asdict
from hashlib import file_digest
import argparse
import json
import math
import os
from pathlib import Path
import re
import shutil
import sys
from time import perf_counter

from am05_process import native_slot, run_command


ROOT = Path(__file__).resolve().parents[2]
GIB = 2**30
SAMPLE_SECONDS = 5
START = {"available": 12*GIB, "commit": 32*GIB, "disk": 64*GIB}
ACTIVE = {"available": 4*GIB, "commit": 8*GIB, "disk": 12*GIB}
CELL_LIMIT = 1_000_000
NAMES = {"inlet", "outlet", "airfoil_wall", "top_bottom_wall", "side_walls"}
CELLS_PATTERN = re.compile(rb"(?im)^\s*(?:-+\s*)?(?:(?:total(?: number of)?\s+)?(?:volume\s+)?cells\s*[:=]\s*([0-9,]+)|([0-9,]+)\s+(?:volume\s+)?cells\s*(?:,|\.|were created|$))")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha256_file(path):
    with Path(path).open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def read_json(path):
    return json.loads(path.read_bytes())


def write_json(path, item):
    with path.open("x", encoding="utf8", newline="\n") as stream:
        json.dump(item, stream, ensure_ascii=False, allow_nan=False, indent=2)
        stream.write("\n")


def discover_v221():
    from am10_fluent_versions import discover_fluent_installations

    matches = [Path(row["executable"]).resolve(strict=True) for row in discover_fluent_installations()
               if row["version"] == "V221"]
    require(len(set(matches)) == 1, "Unable to prove one local Fluent V221 executable")
    return matches[0]


def _assert_no_native_overlap():
    import psutil

    running = []
    for process in psutil.process_iter(("name",)):
        name = (process.info["name"] or "").casefold()
        if name.startswith(("fluent", "cx221", "cortex", "spaceclaim")):
            running.append(name)
    require(not running, "Another Fluent/SpaceClaim process is present; no new native stage started")


def _cell_witness(path, offset, ending):
    with path.open("rb") as stream:
        stream.seek(offset)
        data = ending + stream.read()
        offset = stream.tell()
    lines = data.split(b"\n")
    tail = lines.pop()
    possible = [int(value.replace(b",", b""))
                for match in CELLS_PATTERN.finditer(b"\n".join(lines))
                for value in match.groups() if value]
    return offset, tail[-1024:], max(possible, default=0)


def native_stage(directory, executable, journal, *, mode, timeout=1200):
    """Run one owned process tree, recording resources every five seconds."""
    from am05_native import sample

    directory = Path(directory).resolve(strict=True)
    executable = Path(executable).resolve(strict=True)
    journal = Path(journal).resolve(strict=True)
    require(journal.parent == directory and mode in ("meshing", "solver", "cad"),
            "native stage requires a local journal and explicit mode")
    temp = directory / "temp"
    temp.mkdir(exist_ok=False)
    env = dict(os.environ, TEMP=str(temp), TMP=str(temp), TMPDIR=str(temp),
               ANSYSCL_BIND_TO_LOOPBACK="1", PYTHONDONTWRITEBYTECODE="1")
    if mode == "cad":
        cmd = [str(executable), "/RunScript="+str(journal), "/Headless=True", "/ExitAfterScript=True"]
    else:
        cmd = [str(executable), "3ddp"]
        if mode == "meshing":
            cmd.append("-meshing")
        cmd.extend(("-g", "-t1", "-i", journal.name))
    observed_count, offset, tail = 0, 0, b""
    samples = []
    log = directory / "native-console.log"

    def measure(elapsed):
        reading = sample(directory)
        row = {"elapsed_s": round(elapsed, 3), **reading}
        samples.append(row)
        with (directory / "resource-samples.jsonl").open("a", encoding="utf8") as stream:
            stream.write(json.dumps(row) + "\n")
        return reading

    def monitor(elapsed, members):
        nonlocal observed_count, offset, tail
        if elapsed < samples[-1]["elapsed_s"] + SAMPLE_SECONDS:
            return None
        reading = measure(elapsed)
        offset, tail, count = _cell_witness(log, offset, tail)
        observed_count = max(count, observed_count)
        if observed_count >= CELL_LIMIT:
            return "native_cell_limit"
        for key, floor in ACTIVE.items():
            if reading[key] < floor:
                return "resource_guard_" + key
        return None

    with native_slot():
        _assert_no_native_overlap()
        start = measure(0)
        require(all(start[key] >= floor for key, floor in START.items()),
                f"Native resource preflight below floors: {start}")
        write_json(directory / "invocation.json", {
            "argv": cmd, "journal_sha256": sha256_file(journal), "loopback": True,
            "worker_threads": 1, "sample_seconds": SAMPLE_SECONDS, "timeout_s": timeout})
        with log.open("xb") as stream:
            result = run_command(cmd,cwd=directory,env=env,stdout=stream,stderr=stream,
                                 timeout_s=timeout,monitor=monitor)
        end = measure(result.elapsed_s)
        census = asdict(result)
        census.update(mode=mode, sample_seconds=SAMPLE_SECONDS, sample_count=len(samples),
                      native_cell_count_witness=max(observed_count,_cell_witness(log,offset,tail)[2]),
                      minimum_resources={key:min(row[key] for row in samples) for key in START},
                      loopback=env["ANSYSCL_BIND_TO_LOOPBACK"], worker_threads=None if mode=="cad" else 1,
                      remaining_job_members=0 if result.cleanup_verified and result.root is not None else None,
                      resource_tail=end)
        write_json(directory / "job-cleanup.json", census)
        require(result.cleanup_verified, "Windows Job cleanup did not verify zero members")
        _assert_no_native_overlap()
    return census


def bind_step(input_directory, destination):
    """Copy the actual AM-11-01 STEP and rehash it before native import."""
    input_directory = Path(input_directory)
    semantics = read_json(input_directory / "boundary-semantics.json")
    cad = read_json(input_directory / "cad-diagnostics.json")
    require(semantics["schema"] == "am11-airfoil-boundary-semantics/v1"
            and semantics["step_file"] == "NACA0020-fin.step"
            and semantics["source_unit"] == "mm" and NAMES <= semantics.keys(), "invalid boundary semantics")
    step = input_directory / semantics["step_file"]
    identity = sha256_file(step)
    require(identity == semantics["step_sha256"] == cad["step_sha256"], "AM-11-01 STEP SHA-256 mismatch")
    physics = cad["phase_bl"]
    heights = physics["target_heights_m"]
    require(len(heights)==6 and heights[0]==physics["first_cell_height_m"] and physics["growth_ratio"]==1.15,
            "AM-11-01 phase layer contract mismatch")
    copied = Path(destination) / step.name
    with copied.open("xb") as output, step.open("rb") as source:
        shutil.copyfileobj(source,output)
    require(sha256_file(copied)==identity,"staged STEP byte identity failed")
    write_json(Path(destination)/"input-binding.json", {
        "step_sha256":identity,"step_file":copied.name,
        "boundary_semantics_sha256":sha256_file(input_directory/"boundary-semantics.json"),
        "phase_diagnostics_sha256":sha256_file(input_directory/"cad-diagnostics.json"),
        "target_heights_m":heights})
    return copied,identity,heights


SPACECLAIM = r"""
import json, os, traceback
from SpaceClaim.Api.V21 import *


def bbox(shape):
    box = shape.GetBoundingBox(Matrix.Identity, True)
    return [float(v)*1000 for p in (box.MinCorner,box.MaxCorner) for v in (p.X,p.Y,p.Z)]


def near(a,b):
    return abs(a-b) <= .0001


def snapshot():
    bodies = list(GetRootPart().GetAllBodies())
    if len(bodies) != 1:
        raise ValueError('Expected one fluid chamber')
    body = bodies[0]
    bb = bbox(body.Shape)
    volume = float(body.Shape.Volume)*1e9
    if not all(near(a,b) for a,b in zip(bb,[0.,0.,0.,8.,2.4,1.])) or abs(volume-17.974410) > .001:
        raise ValueError('STEP body volume or dimensions mismatch: bounds=%s volume=%s' % (bb,volume))
    buckets = dict((n,[]) for n in ('inlet','outlet','airfoil_wall','top_bottom_wall','side_walls'))
    for face in body.Faces:
        b = bbox(face.Shape)
        if near(b[0],0.) and near(b[3],0.): name='inlet'
        elif near(b[0],8.) and near(b[3],8.): name='outlet'
        elif any(near(b[2],x) and near(b[5],x) for x in (0.,1.)): name='top_bottom_wall'
        elif any(near(b[1],x) and near(b[4],x) for x in (0.,2.4)): name='side_walls'
        elif near(b[0],2.5) and near(b[3],5.5) and near(b[2],0.) and near(b[5],1.):
            name='airfoil_wall'
        else:
            raise ValueError('Cannot classify imported face: '+str(b))
        buckets[name].append(face)
    if sorted(len(v) for v in buckets.values()) != [1,1,2,2,2]:
        raise ValueError('Wrong face census')
    return body, buckets, {
      'bbox_mm':bb,'volume_mm3':volume,
      'faces':dict((n,sorted([{'bbox_mm':bbox(f.Shape),'area_mm2':float(f.Shape.Area)*1e6,
                              'geometry_type':str(f.Shape.Geometry.GetType().Name)} for f in fs],
                              key=lambda x:x['bbox_mm'])) for n,fs in buckets.items())}


def groups_match(buckets):
    actual = dict((g.Name,list(g.Members)) for g in WindowHelper.GetGroups())
    return set(actual)==set(buckets) and all(set(actual[name])==set(faces) for name,faces in buckets.items())


def subtract_exact_operands():
    from System import Array
    from SpaceClaim.Api.V21.Modeler import Body
    bodies = sorted(GetRootPart().GetAllBodies(), key=lambda b: float(b.Shape.Volume))
    if len(bodies) != 2:
        raise ValueError('Expected two hash-bound constructive operands')
    tool,target=bodies
    volumes = [float(body.Shape.Volume)*1e9 for body in bodies]
    if not all(abs(a-b)<=.001 for a,b in zip(volumes,[1.225590,19.2])):
        raise ValueError('SpaceClaim operand volumes mismatch: '+str(volumes))
    for body in bodies:
        if not all(near(a,b) for a,b in zip(bbox(body.Shape),bbox(body.Master.Shape))):
            raise ValueError('Constructive operand has an unexpected occurrence transform')
    copied=target.Master.Shape.Copy()
    copied.Subtract(Array[Body]([tool.Master.Shape.Copy()]))
    # Work on a detached copy. Imported operands are retained in their original STEP.
    if not Delete.Execute(BodySelection.Create(*bodies)).Success:
        raise RuntimeError('Could not remove the imported operands from the new document')
    DesignBody.Create(GetRootPart(),'fluid',copied)


def work():
    opened = DocumentOpen.Execute(SOURCE)
    if opened is not None and hasattr(opened,'Success') and not opened.Success:
        raise RuntimeError('DocumentOpen failed')
    if CONSTRUCT:
        subtract_exact_operands()
    body, buckets, before = snapshot()
    if not REOPEN:
        if list(WindowHelper.GetGroups()):
            raise ValueError('Unexpected imported named selections')
        if not RenameObject.Execute(BodySelection.Create(body),'fluid').Success:
            raise RuntimeError('Body rename failed')
        for name, faces in sorted(buckets.items()):
            group=NamedSelection.Create(FaceSelection.Create(*faces),Selection.Empty())
            if not group.Success or not NamedSelection.Rename(group.CreatedNamedSelection.Name,name).Success:
                raise RuntimeError('Group creation failed for '+name)
        _, after_buckets, after = snapshot()
        if before != after or not groups_match(after_buckets):
            raise RuntimeError('Naming did not preserve geometry and face identity')
        DocumentSave.Execute(MODEL)
        if not os.path.isfile(MODEL) or os.path.getsize(MODEL)==0:
            raise RuntimeError('Missing saved SCDOC')
    elif not groups_match(buckets):
        raise RuntimeError('Independent SCDOC reopen did not preserve group membership')
    return before


try:
    result={'status':'pass','geometry':work(),'reopen':REOPEN}
except Exception:
    result={'status':'fail','error':traceback.format_exc(),'reopen':REOPEN}
with open(REPORT,'w') as stream:
    json.dump(result,stream,indent=2)
if result['status']!='pass':
    raise ValueError(result['error'])
"""


def write_cad_script(directory, source, model, *, reopen=False, construct=False):
    directory = Path(directory).resolve(strict=True)
    script = directory/"name-faces.py"
    settings = {"SOURCE":str(Path(source).resolve(strict=True)), "MODEL":str(Path(model).resolve()),
                "REPORT":str(directory/"cad-report.json"), "REOPEN":reopen, "CONSTRUCT":construct}
    with script.open("x",encoding="ascii") as stream:
        stream.write("\n".join(f"{k} = {ascii(v)}" for k,v in settings.items())+"\n"+SPACECLAIM)
    return script


def discover_spaceclaim():
    location = os.environ.get("AWP_ROOT221")
    require(location is not None, "SpaceClaim V21 requires the verified V221 installation")
    return (Path(location)/"scdm"/"SpaceClaim.exe").resolve(strict=True)


def explicit_outer_bounds(step, destination):
    """Mark four-edge cap exterior loops using the STEP subtype only."""
    data = Path(step).read_bytes()
    marked = []
    for face in re.finditer(rb"ADVANCED_FACE\('top_bottom_wall',\((#[0-9]+),(#[0-9]+)\),",data):
        four = []
        for bound in face.groups():
            loop = re.search(rb"(?m)^"+bound+rb" = FACE_BOUND\('',(#[0-9]+),\.[TF]\.\);",data)
            require(loop is not None,"Unexpected STEP cap bound record")
            edge_loop = re.search(rb"(?m)^"+loop[1]+rb" = EDGE_LOOP\('',\(([^)]+)\)\);",data)
            require(edge_loop is not None,"Unexpected STEP cap loop")
            if len(edge_loop[1].split(b","))==4:
                four.append(bound)
        require(len(four)==1,"Could not uniquely determine outer cap loop")
        marked.extend(four)
    require(len(set(marked))==2,"Expected two planar cap outer loops")
    result=data
    for bound in marked:
        result=result.replace(bound+b" = FACE_BOUND(",bound+b" = FACE_OUTER_BOUND(",1)
    restored=result
    for bound in marked:
        restored=restored.replace(bound+b" = FACE_OUTER_BOUND(",bound+b" = FACE_BOUND(",1)
    require(restored==data,"STEP recoding changed non-subtype bytes")
    with Path(destination).open("xb") as stream:
        stream.write(result)
    return {"original_step_sha256":sha256_file(step),"recoded_step_sha256":sha256_file(destination),
            "changed_entity_ids":[int(v[1:]) for v in marked],"scope":"cap outer bound subtype only"}


def prepare_exact_operands(step, destination, *, expected_sha256):
    """Extract the original B-spline section for a native topology repair.

    The imported STEP is read without modification. Its two bottom profile
    edges are copied as native curves, not fitted or sampled to new splines.
    The overlapping exported operands are inputs to CAD subtraction only.
    """
    import gmsh

    step, destination = Path(step), Path(destination)
    require(gmsh.__version__=="4.15.2" and not gmsh.isInitialized(),"fresh Gmsh 4.15.2 required")
    require(not destination.exists() and sha256_file(step)==expected_sha256,"operand source identity failed")
    gmsh.initialize([],readConfigFiles=False)
    try:
        gmsh.option.setString("Geometry.OCCTargetUnit","MM")
        gmsh.model.add("airfoil-topology-operands")
        occ=gmsh.model.occ
        bodies=occ.importShapes(str(step),highestDimOnly=True,format="step")
        occ.synchronize()
        require(len(bodies)==1 and bodies[0][0]==3,"need one original STEP volume")
        volume=occ.getMass(3,bodies[0][1])
        require(math.isclose(volume,17.974410,abs_tol=1e-6,rel_tol=0),"original STEP volume drift")
        vertices=[gmsh.model.getValue(dim,tag,[]) for dim,tag in gmsh.model.getEntities(0)]
        low,high=([fn(float(v[i]) for v in vertices) for i in range(3)] for fn in (min,max))
        height=high[2]-low[2]
        bottom=set()
        for dim,face in gmsh.model.getBoundary(bodies,oriented=False):
            if gmsh.model.getType(dim,face)=="Plane":
                continue
            for edim,edge in gmsh.model.getBoundary([(dim,face)],oriented=False):
                bounds=occ.getBoundingBox(edim,edge)
                if max(abs(bounds[k]-low[2]) for k in (2,5))<1e-5:
                    bottom.add((edim,edge))
        require(len(bottom)==2 and all("Spline" in gmsh.model.getType(*edge) for edge in bottom),
                "expected two native B-spline edges on the original bottom")
        curves=occ.copy(sorted(bottom))
        section=occ.addPlaneSurface([occ.addWire([tag for _,tag in curves],checkClosed=True)])
        tools=[(dim,tag) for dim,tag in occ.extrude([(2,section)],0,0,height) if dim==3]
        require(len(tools)==1,"expected one positive foil operand")
        box=occ.addBox(*low,*(b-a for a,b in zip(low,high)))
        foil_volume=occ.getMass(*tools[0])
        box_volume=occ.getMass(3,box)
        require(math.isclose(box_volume-foil_volume,volume,rel_tol=0,abs_tol=1e-7),
                "constructive operand volumes do not reproduce the original STEP")
        occ.remove(bodies,recursive=True)
        occ.synchronize()
        require(set(gmsh.model.getEntities(3))=={(3,box),tools[0]},"operand export census mismatch")
        gmsh.write(str(destination))
    finally:
        gmsh.finalize()
    require(sha256_file(step)==expected_sha256,"original STEP changed during extraction")
    return {"source_step_sha256":expected_sha256,"operands_step_sha256":sha256_file(destination),
            "method":"exact imported B-spline section swept through measured STEP height",
            "foil_tool_volume_mm3":foil_volume,"box_volume_mm3":box_volume}


def prepare_named_cad(run_root, input_directory, name, *, timeout=420):
    """Bind the original STEP, create the named SCDOC and verify a fresh reopen."""
    require(re.fullmatch(r"[A-Za-z0-9_-]+", name), "Invalid native CAD preparation name")
    directory = Path(run_root).resolve(strict=True) / name
    directory.mkdir(exist_ok=False)
    step, identity, _ = bind_step(input_directory, directory)
    operands = directory / "operands.step"
    operand_receipt = prepare_exact_operands(step, operands, expected_sha256=identity)
    executable = discover_spaceclaim()
    model = directory / "airfoil-named.scdoc"
    script = write_cad_script(directory, operands, model, construct=True)
    native = native_stage(directory, executable, script, mode="cad", timeout=timeout)
    require(native["status"] == "completed", "SpaceClaim naming did not complete")
    geometry = read_json(directory / "cad-report.json")
    require(geometry["status"] == "pass", "SpaceClaim naming checks failed")
    model_identity = sha256_file(model)
    reopen = directory / "reopen"
    reopen.mkdir()
    script = write_cad_script(reopen, model, model, reopen=True)
    native = native_stage(reopen, executable, script, mode="cad", timeout=timeout)
    observed = read_json(reopen / "cad-report.json")
    require(native["status"] == "completed" and observed["status"] == "pass"
            and observed["geometry"] == geometry["geometry"]
            and sha256_file(model) == model_identity and sha256_file(step) == identity
            and sha256_file(operands) == operand_receipt["operands_step_sha256"],
            "Independent SCDOC reopen or CAD identity check failed")
    write_json(directory / "cad-lineage.json", {
        "status": "pass", "step_sha256": identity, "scdoc_sha256": model_identity,
        "named_geometry": geometry["geometry"], "reopen_geometry_equal": True,
        "exact_operands": operand_receipt,
    })
    return directory


def measure_saved_skewness(directory, executable, mesh, identity, cells, *, timeout=420):
    from am11_fluent_gates import parse_meshing_skewness
    from am11_fluent_journal import write_skewness_journal

    require(sha256_file(mesh) == identity, "Saved mesh identity changed before skewness check")
    directory.mkdir(exist_ok=False)
    journal = write_skewness_journal(directory, mesh)
    stage = native_stage(directory, executable, journal, mode="meshing", timeout=timeout)
    require(stage["status"] == "completed" and stage["remaining_job_members"] == 0,
            "Saved mesh skewness check did not close successfully")
    require(sha256_file(mesh) == identity, "Saved mesh identity changed after skewness check")
    transcript = (directory / "skew.trn").read_text(encoding="utf8", errors="replace")
    return parse_meshing_skewness(transcript, mesh, cells), stage


def run_attempt(run_root, named_cad, attempt, *, timeout=1200, **mesh_options):
    """Resume from proven CAD lineage into a new, exclusive native attempt."""
    from am11_fluent_gates import evaluate_gates, parse_solver_transcript
    from am11_fluent_hdf import inspect_mesh
    from am11_fluent_journal import write_meshing_journal,write_solver_journal

    run_root = Path(run_root).resolve(strict=True)
    named_cad = Path(named_cad).resolve(strict=True)
    require(named_cad.is_relative_to(run_root), "Named CAD must be in the approved native run")
    require(re.fullmatch(r"[A-Za-z0-9_-]+",attempt),"Invalid native attempt name")
    source = read_json(named_cad/"input-binding.json")
    lineage = read_json(named_cad/"cad-lineage.json")
    scdoc = named_cad/"airfoil-named.scdoc"
    require(lineage["status"]=="pass" and lineage["reopen_geometry_equal"]
            and lineage["step_sha256"]==source["step_sha256"]==sha256_file(named_cad/source["step_file"])
            and lineage["scdoc_sha256"]==sha256_file(scdoc),"Named CAD input chain failed")
    started = perf_counter()
    folder = run_root / attempt
    folder.mkdir(exist_ok=False)
    mesh_dir = folder/"meshing"
    mesh_dir.mkdir()
    executable = discover_v221()
    result={"schema":"am11-02-fluent-airfoil-run/v1","status":"rejected",
            "step_sha256":source["step_sha256"],"scdoc_sha256":lineage["scdoc_sha256"],
            "requested_heights_m":source["target_heights_m"],"attempt":attempt}
    try:
        journal = write_meshing_journal(mesh_dir,scdoc,
                        first_height_mm=source["target_heights_m"][0]*1000,**mesh_options)
        meshing = native_stage(mesh_dir,executable,journal,mode="meshing",timeout=timeout)
        result["meshing"] = meshing
        state = read_json(mesh_dir/"workflow-state.json")
        result["last_meshing_task"] = state.get("current_task")
        require(meshing["status"]=="completed" and state.get("complete") is True,
                "Watertight generation did not complete")
        mesh = mesh_dir/"mesh.msh.h5"
        require(mesh.is_file() and mesh.stat().st_size>0,"Fluent did not save the mesh")
        identity = sha256_file(mesh)
        require(sha256_file(scdoc)==lineage["scdoc_sha256"],"SCDOC changed during mesh generation")
        result["mesh_sha256"]=identity
        structural=inspect_mesh(mesh,source["target_heights_m"])
        write_json(folder/"hdf-inspection.json",structural)
        result["hdf"] = structural
        require(type(structural.get("cell_count")) is int and 0<structural["cell_count"]<CELL_LIMIT,
                "Saved HDF mesh exceeds cell limit or has no confirmed census")
        solver_dir=folder/"solver"
        solver_dir.mkdir()
        solver_journal=write_solver_journal(solver_dir,mesh)
        solver=native_stage(solver_dir,executable,solver_journal,mode="solver",timeout=min(timeout,420))
        result["solver"]=solver
        require(solver["status"]=="completed","Solver did not close successfully")
        native=parse_solver_transcript((solver_dir/"reopen.trn").read_text(encoding="utf8",errors="replace"),expected_mesh=mesh)
        if native["maximum_skewness"] is None:
            try:
                maximum, stage = measure_saved_skewness(folder / "meshing-skew", executable, mesh,
                                                        identity, native["cells"], timeout=min(timeout, 420))
            except (OSError, ValueError, RuntimeError) as exc:
                result["skewness_issue"] = str(exc)
                skew_receipt = folder / "meshing-skew/job-cleanup.json"
                if skew_receipt.exists():
                    require(read_json(skew_receipt)["remaining_job_members"] == 0,
                            "Skewness Windows Job cleanup did not verify zero members")
            else:
                native["maximum_skewness"] = maximum
                native["maximum_skewness_source"] = "fluent_v221_meshing_saved_mesh_volume_skewness"
                result["skewness_stage"] = stage
        same_mesh=sha256_file(mesh)==identity==structural["mesh_sha256"]
        pids=[{identity["pid"] for identity in p["observed"]} | {p["root"]["pid"]} for p in (meshing,solver)]
        checks={"independent_reopen":not (pids[0]&pids[1]) and native["cortex_pid"] in pids[1],
                "meshing_cleanup_verified":meshing["cleanup_verified"],
                "solver_cleanup_verified":solver["cleanup_verified"],"mesh_identity_verified":same_mesh,
                "resource_guard_verified":all(p["sample_seconds"]==5 and p["sample_count"]>=2
                                                and p["loopback"]=="1" for p in (meshing,solver))}
        result["native"],result["safety"] = native,checks
        verdict=evaluate_gates(native,structural,mesh_sha256=identity,safety=checks)
        result["gates"]=verdict
        result["status"]=verdict["status"]
    except (OSError,ValueError,KeyError,RuntimeError,TypeError) as exc:
        result["issue"]=str(exc)
    result["elapsed_s"]=perf_counter()-started
    write_json(folder/"run-report.json",result)
    return result


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-root",type=Path,required=True)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--named-cad", type=Path, help="Reuse an independently verified SCDOC")
    source.add_argument("--input-directory", type=Path, help="Bind AM-11-01 STEP and prepare named CAD")
    parser.add_argument("--attempt",required=True)
    parser.add_argument("--timeout",type=float,default=1200)
    parser.add_argument("--airfoil-min-mm",type=float)
    parser.add_argument("--airfoil-max-mm",type=float)
    args=parser.parse_args(argv)
    try:
        options={k:getattr(args,k) for k in ("airfoil_min_mm","airfoil_max_mm") if getattr(args,k) is not None}
        named_cad = args.named_cad
        if args.input_directory is not None:
            named_cad = prepare_named_cad(args.out_root, args.input_directory, args.attempt + "-cad",
                                          timeout=min(args.timeout, 420))
        result=run_attempt(args.out_root,named_cad,args.attempt,timeout=args.timeout,**options)
    except (OSError,ValueError,RuntimeError,KeyError) as exc:
        parser.exit(2,str(exc)+"\n")
    print(json.dumps({k:result[k] for k in ("status","issue","elapsed_s") if k in result},ensure_ascii=False))
    return 1 if result["status"]=="rejected" else 0


if __name__=="__main__":
    raise SystemExit(main())
