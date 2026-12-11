"""Import hash-pinned orthogonal STEP assemblies and mesh them in Gmsh 4.15.2.

generate-step creates the public reference CAD and portable job. mesh-step
accepts compatible orthogonal partitioned STEP solids and an am08-cad-job/v1
with explicit am08-step-semantics/v1 selectors encoded as JSON in description.
Curved, unclassified, intersecting or unsupported imports fail closed.
run-suite isolates export, each STEP import/mesh, and each saved MSH reopen in
separate processes. The verification GCI uses expressly synthetic metrics.
"""

import argparse
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import re
import sys
from time import perf_counter

from am08_benchmark_producer import GMSH_VERSION, _write_mesh, file_sha256
from am08_cad_contract import plan_cad_job
from am08_runner import _bind_worker, _child, _complete_metrics, _write_json
from am09_gci_binding import bind_gci_request
from am09_gci_math import calculate_gci, render_csv, render_latex, render_markdown
from am09_gci_triad import _measure_layers, triad_checks


CASES = ("PCHE-2F1S", "FIN-CHT-3D")
LEVELS = ("coarse", "medium", "fine")
PITCH = {"coarse": 9.5, "medium": 6.5, "fine": 4.4}
FIN_PITCH = 8.5
SCRIPT = Path(__file__).resolve()
SOURCE_FILES = (
    "am08_step_workflow.py", "am08_step_grid.py", "am08_step_occ.py",
    "am08_benchmark_producer.py", "am08_benchmark_inspector.py",
    "am08_nlayer_inspector.py", "am08_multidomain_inspector.py",
    "am08_bl_physics.py", "am08_cad_contract.py",
    "am08_benchmark_geometry.py", "am06_gmsh_inspector.py", "am08_runner.py",
    "am09_gci_triad.py", "am09_gci_binding.py", "am09_gci_math.py",
)
MESH_SCHEMA = "am08-step-mesh/v1"
READ_SCHEMA = "am08-step-inspection/v1"


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _sha(value):
    return isinstance(value, str) and re.fullmatch("[0-9a-fA-F]{64}", value) is not None


def _unique_keys(items):
    values = {}
    for key, value in items:
        _require(key not in values, f"duplicate JSON key: {key}")
        values[key] = value
    return values


def _invalid_constant(value):
    raise ValueError(f"invalid JSON number: {value}")


def _decode(data):
    return json.loads(data.decode("utf-8-sig"), object_pairs_hook=_unique_keys,
                      parse_constant=_invalid_constant)


def _read(path):
    return _decode(path.read_bytes())


def _inside(directory, relative):
    directory = directory.resolve(strict=True)
    path = (directory / relative).resolve(strict=True)
    _require(path.is_file() and path.is_relative_to(directory), "artifact escapes job directory")
    return path


def verified_step(job_path):
    """Validate job and source hash before starting any native session."""
    job_path = Path(job_path)
    raw = job_path.read_bytes()
    job = _decode(raw)
    plan = plan_cad_job(job)
    _require(plan["status"] == "planned", "CAD or physics precheck rejected the request")
    geometry = plan["geometry"]
    _require(geometry["format"] == "step" and _sha(geometry.get("sha256")),
             "STEP geometry with an explicit SHA-256 is required")
    path = _inside(job_path.parent, geometry["path"])
    _require(file_sha256(path) == geometry["sha256"], "STEP SHA-256 mismatch")
    _require(plan["mesh_family"] == "all_hex", "orthogonal STEP profile requires all_hex")
    quality = plan["quality_gates"]
    _require(quality["backend"] == "gmsh" and set(quality["thresholds"]) == {"minSJ", "minSICN"}
             and min(quality["thresholds"].values()) >= 0.20, "require native minSJ and minSICN >= 0.20")
    layer_groups = list(plan["boundary_layers"].values())
    fluid = {d["name"] for d in plan["domains"] if d["kind"] == "fluid"}
    _require(len(layer_groups) == len(fluid) and {g["domain"] for g in layer_groups} == fluid,
             "every fluid needs one boundary layer group")
    result = layer_groups[0].get("physics_result")
    _require(isinstance(result, dict) and result["status"] == "pass"
             and result["layer_count"] == 6 and result["target_y_plus"] <= 1
             and all(g.get("physics_result") == result and g["relative_tolerance"] <= 0.05 for g in layer_groups),
             "require a common passing physics stack of six layers with y+ <= 1 and tolerance <= 5%")
    return path, raw, job, plan, result


def _physics(case):
    diameter, gap, velocity = ((.0015, .0012, .045) if case == CASES[0] else (.001, .0006, .12))
    return {
        "schema": "am08-bl-request/v1", "target_y_plus": 1, "layer_count": 6,
        "growth_ratio": 1.05, "velocity_m_s": velocity, "hydraulic_diameter_m": diameter,
        "min_gap_m": gap, "correlation": "petukhov",
        "states": [
            {"label": "rounded_liquid_like_nitrogen", "density_kg_m3": 690, "dynamic_viscosity_pa_s": 8.8e-5},
            {"label": "rounded_gas_like_nitrogen", "density_kg_m3": 160, "dynamic_viscosity_pa_s": 1.4e-5},
        ],
    }


def _job(case, step_name, digest, semantics):
    if case == CASES[0]:
        fluids, solid = ("cold_fluid", "hot_fluid"), "solid_plate"
        periodic = {"cold_span": {"domain": "cold_fluid", "source_boundary": "cold_span_minus",
            "target_boundary": "cold_span_plus", "transform": {"kind": "translation", "vector_m": [0, .002, 0]},
            "tolerance_m": 1e-10}}
    else:
        fluids, solid = ("fluid",), "solid_fin"
        periodic = {}
    return {
        "schema": "am08-cad-job/v1", "description": json.dumps(semantics, sort_keys=True, separators=(",", ":")),
        "geometry": {"path": step_name, "format": "step", "source_unit": "mm", "sha256": digest},
        "mesh_family": "all_hex",
        "domains": [{"name": name, "kind": "fluid"} for name in fluids] + [{"name": solid, "kind": "solid"}],
        "ports": {f"{d}_{role}": {"domain": d, "role": role} for d in fluids for role in ("inlet", "outlet")},
        "interfaces": {f"{d}_interface": {"left_domain": d, "right_domain": solid, "conformal": True} for d in fluids},
        "periodic_pairs": periodic,
        "boundary_layers": {f"walls_{d}": {"domain": d, "mode": "physics", "bl_request": _physics(case)} for d in fluids},
        "quality_gates": {"backend": "gmsh", "thresholds": {"minSJ": .20, "minSICN": .20}},
    }


def _sources():
    return {name: file_sha256(SCRIPT.with_name(name)) for name in SOURCE_FILES}


def generate_step(case, out_dir):
    from am08_step_occ import export_step

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=False)
    step = out_dir / f"{case}.step"
    semantics = export_step(case, step)
    saved = file_sha256(step)
    _write_json(out_dir / "job.json", _job(case, step.name, saved, semantics))
    receipt = {"schema": "am08-step-export/v1", "case": case, "status": "pass",
               "step_file": step.name, "step_sha256": saved, "job_sha256": file_sha256(out_dir / "job.json"),
               "exporter_pid": os.getpid(), "exporter_parent_pid": os.getppid()}
    _write_json(out_dir / "export.json", receipt)
    return receipt


def mesh_step(job_path, out_dir, level="medium", pitch_factor=None):
    source, raw, job, plan, physics = verified_step(job_path)
    from am08_step_occ import import_step
    from am08_step_grid import build_grid
    import gmsh

    _require(gmsh.__version__ == GMSH_VERSION and not gmsh.isInitialized(), "fresh Gmsh 4.15.2 required")
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=False)
    begin = perf_counter()
    step_hash = plan["geometry"]["sha256"]
    assembly = import_step(source, job, plan, step_hash)
    _require(file_sha256(source) == step_hash, "STEP SHA-256 changed during import")
    pitch = pitch_factor if pitch_factor is not None else PITCH[level]
    _require(math.isfinite(pitch) and pitch > 0, "pitch must be finite and positive")
    grid = build_grid(assembly, plan, pitch_factor=pitch)
    mesh = out_dir / "mesh.msh"
    native_period = _write_mesh(gmsh, source.stem, grid, plan, mesh)
    # Preserve a local, independently hash-checkable copy of the exact inputs.
    bound = out_dir / plan["geometry"]["path"]
    bound.parent.mkdir(parents=True, exist_ok=True)
    with bound.open("xb") as stream:
        stream.write(source.read_bytes())
    _require(file_sha256(bound) == step_hash, "copied STEP SHA-256 mismatch")
    (out_dir / "job.json").write_bytes(raw)
    receipt = {
        "schema": MESH_SCHEMA, "status": "pass", "case": source.stem, "level": level,
        "gmsh_version": GMSH_VERSION, "producer_pid": os.getpid(), "producer_parent_pid": os.getppid(),
        "mesh_file": mesh.name, "job_file": "job.json", "step_file": plan["geometry"]["path"],
        "step_sha256": step_hash, "job_sha256": sha256(raw).hexdigest(), "saved_sha256": file_sha256(mesh),
        "pitch_factor": pitch, "contract_sha256": plan["contract_sha256"], "cad_plan": plan, "bl_result": physics,
        "sources_sha256": _sources(),
        "import_evidence": assembly["evidence"], "native_periodic_node_counts": native_period,
        "elapsed_s": perf_counter() - begin,
    }
    _write_json(out_dir / "step-mesh.json", receipt)
    return receipt


def _check_geometry(nodes, cells, boundaries, evidence):
    """Compare full reopened mesh domain measures and named areas with CAD."""
    from collections import defaultdict
    from am06_gmsh_inspector import HEX8_FACES, _cross, _norm, _poly_signed_volume, _sub

    volumes, ranges = defaultdict(list), {}
    for cell in cells:
        domain, ids = cell["domain"], cell["node_ids"]
        origin = nodes[ids[0]]
        local = tuple(_sub(nodes[node], origin) for node in ids)
        volumes[domain].append(_poly_signed_volume(local, range(8), HEX8_FACES))
        if domain not in ranges:
            ranges[domain] = [[math.inf] * 3, [-math.inf] * 3]
        low, high = ranges[domain]
        for node in ids:
            for axis, x in enumerate(nodes[node]):
                low[axis] = min(low[axis], x)
                high[axis] = max(high[axis], x)
    _require(set(volumes) == set(evidence["domains"]), "mesh and STEP body census differ")
    results = {"domains": {}, "named_face_area_m2": {}}
    for domain, cad in evidence["domains"].items():
        volume = math.fsum(volumes[domain])
        _require(math.isclose(volume, cad["volume_m3"], rel_tol=1e-8, abs_tol=0.0),
                 f"mesh and STEP volumes differ for {domain}")
        _require(all(abs(a-b) <= 1e-10 for mesh, cad_coords in zip(ranges[domain], cad["bbox_m"])
                     for a, b in zip(mesh, cad_coords)), f"mesh and STEP bounding boxes differ for {domain}")
        results["domains"][domain] = {"volume_m3": volume, "bbox_m": ranges[domain]}
    for name, area in evidence["named_face_area_m2"].items():
        quad_areas = []
        for cycle in boundaries[name].values():
            a, b, c, d = (nodes[node] for node in cycle)
            diagonal = _sub(c, a)
            quad_areas.append(0.5 * (_norm(_cross(_sub(b, a), diagonal)) + _norm(_cross(diagonal, _sub(d, a)))))
        observed = math.fsum(quad_areas)
        _require(math.isclose(observed, area, rel_tol=1e-8, abs_tol=0.0), f"mesh and STEP areas differ for {name}")
        results["named_face_area_m2"][name] = observed
    return results


def inspect_mesh(manifest_path):
    import am08_benchmark_inspector as reader
    from am08_step_occ import import_step

    directory = manifest_path.parent
    result = {"schema": READ_SCHEMA, "status": "fail", "issues": [], "summary": {},
              "reader_pid": os.getpid(), "reader_parent_pid": os.getppid()}
    begin = perf_counter()
    try:
        manifest = _read(manifest_path)
        _require(manifest["schema"] == MESH_SCHEMA and manifest["status"] == "pass"
                 and manifest["sources_sha256"] == _sources(), "invalid or changed mesh producer source receipt")
        _require(manifest["producer_pid"] != os.getpid(), "reader must be a new process")
        _require(manifest["job_file"] == "job.json" and manifest["mesh_file"] == "mesh.msh",
                 "invalid artifact names")
        step, raw, job, plan, physics = verified_step(directory / "job.json")
        _require(plan == manifest["cad_plan"] and physics == manifest["bl_result"]
                 and manifest["step_sha256"] == file_sha256(step)
                 and manifest["job_sha256"] == sha256(raw).hexdigest(), "STEP or CAD job binding mismatch")
        mesh = _inside(directory, "mesh.msh")
        identity = file_sha256(mesh)
        _require(identity == manifest["saved_sha256"], "saved mesh SHA-256 mismatch")
        with mesh.open("rb") as stream:
            _require(stream.readline(32).strip() == b"$MeshFormat"
                     and stream.readline(32).strip().split() in ([b"4.1", b"1", b"8"], [b"4.1", b"0", b"8"]),
                     "saved mesh must use MSH 4.1")
        result.update(case=manifest["case"], level=manifest["level"], read_sha256=identity,
                      step_sha256=manifest["step_sha256"], contract_sha256=plan["contract_sha256"])
        evidence = import_step(step, job, plan, result["step_sha256"])["evidence"]
        _require(evidence == manifest["import_evidence"], "independent STEP import does not match producer geometry")
        nodes, cells, boundaries, keys = reader._reopen(mesh, plan, result)
        _require(file_sha256(mesh) == identity, "mesh changed during native reopen")
        result["mesh_geometry"] = _check_geometry(nodes, cells, boundaries, evidence)

        original, samples = reader.inspect_layers, []

        def observe(*args):
            report = original(*args)
            samples.append(_measure_layers(report))
            return report

        reader.inspect_layers = observe
        try:
            reader._fill_evidence(nodes, cells, boundaries, keys, plan, result)
        finally:
            reader.inspect_layers = original
        # One combined report per tolerance cohort. All walls use one tolerance in the suite.
        _require(samples and all(len(rows) == 6 for rows in samples), "missing measured wall heights")
        result["measured_layers"] = []
        for layer in zip(*samples):
            faces = sum(row["faces"] for row in layer)
            result["measured_layers"].append({
                "min_m": min(row["min_m"] for row in layer), "max_m": max(row["max_m"] for row in layer),
                "mean_m": math.fsum(row["mean_m"] * row["faces"] for row in layer) / faces, "faces": faces,
            })
        _require(_complete_metrics(result["summary"]), "wall or native metrics failed")
        if not result["issues"]:
            result["status"] = "pass"
    except Exception as exc:
        result["issues"].append({"code": getattr(exc, "code", "step_inspection_rejected"), "detail": str(exc)})
    result["elapsed_s"] = perf_counter() - begin
    return result


def _paths(base, subcommand, options, python, timeout, role, receipt, log):
    command = [str(python), "-B", "-X", "utf8", str(SCRIPT), subcommand, *map(str, options)]
    process = _child(command, base, log, timeout)
    product = _read(receipt) if receipt.is_file() else {}
    if (process["status"] != "pass" or not process["cleanup_verified"]
            or product.get("status") != "pass" or not _bind_worker(product, process, role)):
        reason = product.get("issues") or f"see {log}"
        raise ValueError(f"{subcommand} failed: {reason}")
    return product, process


def _synthetic_gci(directory, triad):
    folder = directory / "gci"
    folder.mkdir()
    fine = triad["grids"]["fine"]["cell_count"]
    obs = {"schema": "am09-gci-observations/v1", "metric_origin": "synthetic_verification_only",
           "grids": {}}
    for level, row in triad["grids"].items():
        h_ratio = (fine / row["cell_count"]) ** (1 / 3)
        obs["grids"][level] = {"mesh_sha256": row["mesh_sha256"], "metrics": {
            "synthetic_nusselt_number": 6.8 + .06 * h_ratio**2,
            "synthetic_pressure_drop_pa": 1500 + 12 * h_ratio**1.75,
        }}
    _write_json(folder / "observations.json", obs)
    request = bind_gci_request(directory / "triad-manifest.json", folder / "observations.json")
    report = calculate_gci(request)
    _require(report["status"] == "pass", "synthetic GCI calculation was inconclusive")
    _write_json(folder / "request.json", request)
    _write_json(folder / "report.json", report)
    for name, render in (("table.md", render_markdown), ("table.csv", render_csv), ("table.tex", render_latex)):
        with (folder / name).open("x", encoding="utf-8", newline="\n") as stream:
            stream.write(render(report))
    return {"status": report["status"], "metric_origin": report["metric_origin"], "report": "gci/report.json"}


def _run_case(case, directory, executable, timeout, result):
    directory.mkdir()
    cad = directory / "cad"
    export, export_process = _paths(directory, "generate-step", [
        "--case", case, "--out-dir", cad], executable, timeout, "exporter", cad / "export.json", "export.log")
    _require(export["schema"] == "am08-step-export/v1" and export["case"] == case, "invalid STEP receipt")
    result.update(step_sha256=export["step_sha256"], job_sha256=export["job_sha256"],
                  export_process=export_process, step_file=f"cad/{case}.step")
    grids = result["grids"]

    for level in LEVELS if case == CASES[0] else ("medium",):
        grid_dir = directory / level
        mesh_receipt, producer = _paths(directory, "mesh-step", [
            "--job", cad / "job.json", "--out-dir", grid_dir, "--level", level,
            "--pitch-factor", PITCH[level] if case == CASES[0] else FIN_PITCH,
        ], executable, timeout, "producer", grid_dir / "step-mesh.json", f"{level}-producer.log")
        report, reader = _paths(directory, "inspect-mesh", [
            "--manifest", grid_dir / "step-mesh.json", "--out", grid_dir / "inspection.json",
        ], executable, timeout, "reader", grid_dir / "inspection.json", f"{level}-reader.log")
        workers = {export_process["worker_pid"], producer["worker_pid"], reader["worker_pid"]}
        _require(len(workers) == 3 and mesh_receipt["case"] == report["case"] == case
                 and mesh_receipt["level"] == report["level"] == level
                 and mesh_receipt["step_sha256"] == report["step_sha256"] == result["step_sha256"]
                 and mesh_receipt["job_sha256"] == result["job_sha256"]
                 and mesh_receipt["saved_sha256"] == report["read_sha256"] == file_sha256(grid_dir / "mesh.msh"),
                 "independent process or artifact identity check failed")
        physics = mesh_receipt["bl_result"]
        grids[level] = {
            **report["summary"], "label": level, "status": "pass", "dimension": 3, "step_sha256": result["step_sha256"],
            "mesh_sha256": report["read_sha256"], "contract_sha256": report["contract_sha256"],
            "first_cell_height_m": physics["first_cell_height_m"], "target_heights_m": physics["target_heights_m"],
            "measured_layers": report["measured_layers"], "mesh_file": f"{level}/mesh.msh",
            "producer_manifest": f"{level}/step-mesh.json", "inspection": f"{level}/inspection.json",
            "producer_process": producer, "reader_process": reader,
            "elapsed_s": producer["elapsed_s"] + reader["elapsed_s"],
        }
    if case == CASES[0]:
        locked = grids["coarse"]["target_heights_m"]
        triad = {"schema": "am09-triad-manifest/v1", "case": case, "dimension": 3,
                 "step_sha256": result["step_sha256"], "grids": grids, "target_heights_m": locked,
                 "first_cell_height_m": locked[0], **triad_checks(grids, locked)}
        _write_json(directory / "triad-manifest.json", triad)
        result["triad"] = {field: triad.get(field) for field in
                           ("status", "r21", "r32", "first_height_cross_grid_drift", "issues")}
        _require(triad["status"] == "pass", f"fixed-height triad failed: {triad['issues']}")
        result["gci"] = _synthetic_gci(directory, triad)
    result["status"] = "pass"


def run_suite(out_root, python=sys.executable, timeout=300.0):
    out_root = Path(out_root)
    executable = Path(python).resolve(strict=True)
    _require(math.isfinite(timeout) and timeout > 0, "timeout must be finite and positive")
    out_root.mkdir(parents=True, exist_ok=False)
    start = perf_counter()
    result = {"schema": "am08-04-step-acceptance/v1", "status": "fail", "gmsh_version": GMSH_VERSION,
              "cases": {}}
    for case in CASES:
        begin = perf_counter()
        row = result["cases"][case] = {"status": "fail", "grids": {}}
        try:
            _run_case(case, out_root / case, executable, timeout, row)
        except Exception as exc:
            row["issue"] = str(exc)
        row["elapsed_s"] = perf_counter() - begin
    if all(case["status"] == "pass" for case in result["cases"].values()):
        result["status"] = "pass"
    result["elapsed_s"] = perf_counter() - start
    _write_json(out_root / "AM08-04-step-acceptance.json", result)
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)
    export = commands.add_parser("generate-step")
    export.add_argument("--case", required=True, choices=CASES)
    export.add_argument("--out-dir", required=True, type=Path)
    mesh = commands.add_parser("mesh-step")
    mesh.add_argument("--job", required=True, type=Path)
    mesh.add_argument("--out-dir", required=True, type=Path)
    mesh.add_argument("--level", default="medium", choices=LEVELS)
    mesh.add_argument("--pitch-factor", type=float)
    reopen = commands.add_parser("inspect-mesh")
    reopen.add_argument("--manifest", required=True, type=Path)
    reopen.add_argument("--out", required=True, type=Path)
    suite = commands.add_parser("run-suite")
    suite.add_argument("--out-root", required=True, type=Path)
    suite.add_argument("--python", default=sys.executable)
    suite.add_argument("--timeout", default=300.0, type=float)
    args = parser.parse_args(argv)
    try:
        if args.command == "generate-step":
            result = generate_step(args.case, args.out_dir)
        elif args.command == "mesh-step":
            result = mesh_step(args.job, args.out_dir, args.level, args.pitch_factor)
        elif args.command == "inspect-mesh":
            result = inspect_mesh(args.manifest)
            _write_json(args.out, result)
        else:
            result = run_suite(args.out_root, args.python, args.timeout)
    except Exception as exc:
        parser.exit(2, f"am08_step_workflow: {exc}\n")
    print(json.dumps({"command": args.command, "status": result["status"]}, ensure_ascii=False))
    return 0 if result["status"] == "pass" else 1


if __name__ == "__main__":
    raise SystemExit(main())
