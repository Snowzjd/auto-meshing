import sys
sys.dont_write_bytecode = True

import argparse
import hashlib
import json
import math
import os
import re
import signal
import subprocess
import traceback
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent
HEIGHT = dict(first_height_m=.0001, growth_rate=1.2, total_height_m=.000364, relative_tolerance=.05)
GATES = set("structure walls hexahedra cell_count total_volume raw_orthogonal_quality final_orthogonal_quality exact_shell_paths".split())
FROZEN_INSPECTORS = {
    'inspect_boundary_layers.py':'0abe07cce0c5773e519ea9d6e497869a427198a0dbe161369666499dd9ff0354',
    'inspect_v221_solver_mesh.py':'1fcf81a45b59a75b29a0ee79ef0e5e1124b6581d37e46c2c047189c9f267991d',
    'inspect_fluent_mesh.py':'883aa541493bcab724c32cfb67def165bf0424ba2e33cfd4070ae3be0f3a1c23',
}


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def save(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def snapshot(cad, exe):
    paths = {cad, exe, Path(sys.executable).resolve(), *(p for p in SCRIPTS.glob("*.py") if p.is_file())}
    result = {}
    for path in sorted(paths):
        digest = hashlib.sha256()
        with path.open("rb") as stream:
            for chunk in iter(lambda: stream.read(1 << 20), b""):
                digest.update(chunk)
        result[path.as_posix()] = digest.hexdigest()
    return result


def scaffold_override(cfg):
    pending, matches = [cfg], []
    while pending:
        item = pending.pop()
        if isinstance(item, dict):
            if "HexMaxCellLength" in item:
                matches.append(item)
            pending.extend(item.values())
        elif isinstance(item, (list, tuple)):
            pending.extend(item)
    require([d["HexMaxCellLength"] for d in matches] == [.5], "unexpected baseline hex maximum")
    matches[0]["HexMaxCellLength"] = .4


def fill_core(root, shell, exe, timeout):
    cmd = [sys.executable, str(SCRIPTS / "run_native_affine_hexcore.py"), "--shell", str(shell),
           "--fluent", str(exe), "--run-dir", str(root / "mesh"), "--max-cell-length", ".0005",
           "--timeout", str(timeout)]
    with (root / "hexcore.log").open("wb") as log:
        proc = subprocess.Popen(cmd, cwd=root, stdout=log, stderr=subprocess.STDOUT,
                                start_new_session=os.name != "nt")
        try:
            rc = proc.wait(timeout=8 * timeout + 600)
        except BaseException:
            if os.name == "nt":
                subprocess.run(["taskkill", "/PID", str(proc.pid), "/T", "/F"], stdout=log,
                               stderr=subprocess.STDOUT, timeout=30, check=True)
            else:
                os.killpg(proc.pid, signal.SIGKILL)
            proc.wait(timeout=30)
            raise
    require(rc == 0, f"native hexcore runner exited {rc}")


def wall_status(walls):
    require(set(walls)=={'wall_ymin','wall_ymax','wall_zmin','wall_zmax'},'Unexpected wall names')
    statuses = {}
    for name, wall in walls.items():
        count = wall["source_faces"]
        height = wall["height_contract"]
        expected = dict(satisfied=count, violated=0, unknown=0)
        require(type(count) is int and count > 0 and wall["final_faces"] == count
                and wall["passed"] is True and height["all_faces_satisfied"] is True
                and height["face_count_by_status"] == expected, f"wall contract failed: {name}")
        statuses[name] = expected
    require(len(statuses) == 4 and sum(v["satisfied"] for v in statuses.values()) == 15140, "wall census")
    return statuses


def pipeline(root, cad, sha, exe, timeout):
    import run_v221_native_layer_benchmark as n
    from construct_native_affine_shell import run as construct
    from run_v221_benchmark import run_fluent
    from inspect_boundary_layers import inspect_layers
    from inspect_v221_solver_mesh import inspect_solver_mesh
    from verify_native_affine_lineage import verify

    record = n.source(cad)
    require(record["sha256"] == sha and n.unchanged(record) is not False, "CAD identity")
    scaffold, construction, mesh = (root / name for name in ("scaffold", "construction", "mesh"))
    scaffold.mkdir()
    cfg = n.recipe(record)
    scaffold_override(cfg)
    cfg.update(host_python=Path(sys.executable).as_posix(), host_checker=Path(n.__file__).as_posix(),
               host_pythonpath=os.environ.get("PYTHONPATH", ""), host_timeout=300)
    n.write_recipe(scaffold, cfg, 3)
    text = run_fluent(exe, scaffold, "generate.jou", True, timeout)
    surface, source_mesh, inspection = (scaffold / name for name in (n.SURFACE, n.MESH, n.INSPECTION))
    sr, mr, ir = map(n.source, (surface, source_mesh, inspection))
    require(n.validate_generation_evidence(text,scaffold,record,3)==[], 'Native import or prism/core execution evidence incomplete')
    for check in (n.validate_tasks(n.read_json(scaffold / "tasks.json"), cfg),
                  n.validate_surface_tasks(n.read_json(scaffold / "surface-tasks.json"), cfg),
                  n.validate_native_inputs(n.read_json(scaffold / "native-inputs.json"), record, sr, ir)):
        require(check is not False, "native scaffold validation failed")
    seal = n.read_json(scaffold / "native-seal.json")
    for key, actual in (("cad", record), ("surface", sr), ("mesh", mr)):
        require(n.same_source(seal[key], actual), f"native seal mismatch: {key}")
    require(n.preflight_final(source_mesh) is not False, "scaffold preflight failed")
    a, b = n.inspect_shell(surface, True), n.inspect_shell(source_mesh, False)
    require(n.wall_coverage(a["wall_nodes_id_xyz_mm"], b["wall_nodes_id_xyz_mm"])["passed"] is True,
            "scaffold CAD wall coverage failed")
    require(n.unchanged(record) is not False, "CAD changed during scaffold generation")

    construct(source_mesh, surface, mr["sha256"], sr["sha256"], construction)
    shell = construction / "shell.msh"
    shell_record, lineage = map(n.source, (shell, construction / "lineage.npz"))
    proof_path = construction / "construction.json"
    proof_record, proof = n.source(proof_path), n.read_json(proof_path)
    expected = dict(status="unqualified_candidate", candidate_sha256=shell_record["sha256"],
                    prism_cells=45420, retained_core_cells=0, source_sha256=mr["sha256"], surface_sha256=sr["sha256"])
    require(all(proof[k] == v for k, v in expected.items()), "affine construction evidence mismatch")

    fill_core(root, shell, exe, timeout)
    child_path = mesh / "result.json"
    child = n.read_json(child_path)
    gates, metrics = child["gates"], child["metrics"]
    require(child["status"] == "numerical_gates_pass_pending_CAD_provenance"
            and GATES <= gates.keys() and all(x is True for x in gates.values()), "native gates failed")

    def artifact(name):
        hits = [p for p in mesh.rglob(name) if p.is_file() and mesh in p.resolve().parents]
        require(len(hits) == 1, f"expected one native artifact: {name}")
        return hits[0]

    final, evidence = artifact("final.msh.h5"), artifact("solver-si-evidence.json")
    final_record, evidence_record = n.source(final), n.source(evidence)
    manifest = n.read_json(evidence)
    structure = inspect_solver_mesh(final, evidence)
    layers = inspect_layers(final, 3, n.HEIGHT, solver_evidence=evidence)
    structure_path, layers_path = root / "independent-structure.json", root / "independent-layers.json"
    save(structure_path, structure)
    save(layers_path, layers)
    require(n.read_json(artifact("structure.json"))["passed"] is True and structure["passed"] is True
            and int(structure["counts"]["encoded_cell_types"]["4"]) > 0, "final structure failed")
    statuses = wall_status(child["walls"])
    for report in (n.read_json(artifact("layers.json")), layers):
        require(report["requested_layers"] == 3 and report["height_contract"] == n.HEIGHT == HEIGHT
                and set(report['walls'])==set(statuses),
                "final three-layer height contract failed")
        for name, wall in report['walls'].items():
            count=statuses[name]['satisfied']; hc=wall['height_contract']
            require(wall['wall_face_count']==wall['identifiable_stack_face_count']==count
                    and wall['unresolved_face_count']==0 and hc['all_faces_satisfied'] is True
                    and hc['face_count_by_status']==statuses[name], 'Incomplete final wall acceptance: '+name)
    require(0 < metrics["cells"] < 1e6 and metrics["cell_zones"] == 1
            and 0 < metrics["minimum_volume_m3"] < math.inf and .1 <= metrics["minimum_orthogonal_quality"] < 1e6
            and abs(metrics["total_volume_m3"]/4e-6-1)<=1e-6
            and structure['counts']['cells']==metrics['cells'], "final native metrics failed")
    incidence=verify(source_mesh, construction, final, evidence)
    require(incidence['status']=='passed', 'Final source-to-mesh layer incidence failed')
    save(root/'independent-lineage.json',incidence)
    for item in (record, sr, mr, ir, shell_record, proof_record, lineage, final_record, evidence_record):
        require(n.unchanged(item) is not False and n.same_source(item, n.source(Path(item["path"]))),
                f"artifact changed: {item['path']}")
    return dict(status="passed", AM03="completed", final=final_record, cad=record, surface=sr,
                scaffold_mesh=mr, shell=shell_record, lineage=lineage, metrics=metrics, gates=gates,
                strict_wall_statuses=statuses, independent_passed=True,
                cap_linkage=incidence,
                native_evidence=child["native_evidence"],
                stagepaths={p.stem: p.as_posix() for p in (scaffold, construction, mesh, child_path,
                                                           evidence, structure_path, layers_path)},
                scaffold_note="0.4 mm reproduces the native topology trial only; its core is discarded. Final core maximum: 0.5 mm.",
                limitation="Fixed planar 40 x 10 x 10 mm public CAD with end-mesh rediscretization; hexcore hybrid mesh qualification only, no CFD physics claims.")


def main():
    parser = argparse.ArgumentParser()
    for flag in ("cad", "fluent", "run-dir"):
        parser.add_argument("--" + flag, type=Path, required=True)
    parser.add_argument("--cad-sha256", required=True)
    parser.add_argument("--timeout", type=int, default=900)
    args = parser.parse_args()
    cad, exe, root = (p.resolve() for p in (args.cad, args.fluent, args.run_dir))
    for source in (cad, args.cad.absolute()):
        require(root != source and root not in source.parents and source.parent not in root.parents,
                "run-dir must be outside the CAD directory")
    args.run_dir.mkdir()
    os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
    try:
        before = snapshot(cad, exe)
        save(root/'source-hashes-before.json', before)
        require(all(before[(SCRIPTS/name).as_posix()]==digest for name,digest in FROZEN_INSPECTORS.items()),
                'Frozen acceptance inspectors changed')
        try:
            require(args.timeout > 0 and re.fullmatch(r"[0-9a-f]{64}", args.cad_sha256), "invalid timeout or SHA-256")
            require(before[cad.as_posix()] == args.cad_sha256, "input CAD SHA-256 mismatch")
            result = pipeline(root, cad, args.cad_sha256, exe, args.timeout)
        finally:
            after = snapshot(cad, exe)
            save(root/'source-hashes-after.json', after)
            require(before == after, "CAD, executable, or Python source changed")
        save(root / "result.json", dict(result, input_and_execution_sha256=before))
    except BaseException:
        save(root / "failure.json", dict(status="failed", AM03="not_completed", error=traceback.format_exc()))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
