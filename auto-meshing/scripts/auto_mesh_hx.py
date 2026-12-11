"""Plan, mesh and package public heat-exchanger benchmarks."""

import argparse
import json
from pathlib import Path
from shutil import which
import sys

import am08_runner
import am09_gci_math
import am12_hx_benchmarks
from am06_runner import run_gmsh_case
from am08_cad_contract import _reject_json_constant, _unique_json_keys, plan_cad_job
from am12_step_triage import diagnose_step
from am13_solver_handoff import build_handoff
from plan_job import plan

SCRIPTS = Path(__file__).resolve().parent
AM06 = {
    "BASE": "Straight rectangular duct", "C00": "Straight O-grid duct",
    "C01": "Curved duct", "CHT": "Conformal two-domain duct",
    "F03": "Parallel-channel manifold", "F02": "Internal obstacle passage",
}
AM08 = {
    "MC-CHT": "Two-fluid microchannel CHT with spanwise periodicity",
    "FIN-CHT": "Stepped fin CHT", "TPMS-CELL": "Synthetic periodic variable-section cell",
    "CPLX-FLOW": "Synthetic complex flow passage",
}
AM12 = {
    "ZIGZAG-PCHE": "Mitered zigzag microchannel CHT",
    "DOUBLE-PIPE-CHT": "Concentric inner flow, tube wall and annular flow",
    "CHEVRON-PLATE": "Synthetic span-periodic corrugated plate channel",
}
PRESETS = {**AM06, **AM08, **AM12}


def catalog():
    return {
        "schema": "auto-mesh-hx-catalog/v1",
        "presets": [
            {"name": name, "geometry": description, "backend": "gmsh", "version": "4.15.2",
             "cell_family": "hex8", "layers": 3 if name in AM06 else 6,
             "verification": "independent_native_reopen", "fluent_export": "ascii_conservation"}
            for name, description in PRESETS.items()
        ],
        "additional_evidence": [
            {"backend": "gmsh", "version": "4.15.2", "geometry": "F01 symmetric bifurcation",
             "cell_family": "hybrid_hex8_prism6", "verification": "AM-10 fitted route"},
            {"backend": "fluent", "version": "V221", "geometry": "AM-05 public matrix (16 cases)",
             "cell_family": "hexcore", "verification": "native public cases"},
            {"backend": "fluent", "version": "V221", "geometry": "NACA 0020 airfoil bridge",
             "cell_family": "hex8 + prism6", "verification": "AM-11-03 Solver reopen"},
            {"backend": "fluent", "version": "V221", "geometry": "MC-CHT bridge",
             "cell_family": "hex8", "verification": "AM-12-01 Solver reopen"},
        ],
        "limits": [
            "Preset generation covers the named public geometries. External STEP diagnosis is advisory.",
            "Fluent export runs an offline ASCII conservation audit. Fluent execution is outside this CLI.",
            "Fluent V222 and later and PyFluent gRPC are unverified_adapter_candidate.",
            "OpenFOAM case export and inspection are available. Native validation requires a host with OpenFOAM.",
            "GCI accuracy depends on mesh identity and the declared origin of the supplied metric data.",
        ],
    }


def _json(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"),
                      parse_constant=_reject_json_constant, object_pairs_hook=_unique_json_keys)


def _emit(result, out=None):
    payload = json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    if out is None:
        print(payload, end="")
    else:
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(payload, encoding="utf-8", newline="\n")


def _legacy_bridge_plan(preset):
    # AM-06 writes SI coordinates even though its geometry inputs are in mm.
    domains = [{"name": "fluid", "kind": "fluid"}]
    interfaces = {}
    if preset == "CHT":
        domains.append({"name": "solid", "kind": "solid"})
        interfaces["interface_fluid_solid"] = {
            "left_domain": "fluid", "right_domain": "solid", "conformal": True,
        }
    return {
        "geometry": {"source_unit": "m"}, "domains": domains, "interfaces": interfaces,
        "ports": {"inlet": {"role": "inlet", "domain": "fluid"},
                  "outlet": {"role": "pressure_outlet", "domain": "fluid"}},
    }


def _hx_unbridged(preset, root, python):
    """Use the same two isolated AM-12 workers when export is not requested."""
    stages = {}
    workers = set()
    for role, action, artifact in (("producer", "produce", am12_hx_benchmarks.MANIFEST),
                                   ("reader", "inspect", am12_hx_benchmarks.INSPECTION)):
        command = [python, "-B", "-X", "utf8", str(SCRIPTS / "am12_hx_benchmarks.py"),
                   "--case", preset, "--worker", action, "--out-root", str(root / preset)]
        step = am08_runner._child(command, root, f"{preset}-{role}.log", 420)
        receipt = am08_runner._read_receipt(root / preset / artifact)
        if (step["status"] != "pass" or not step["cleanup_verified"] or receipt is None
                or receipt.get("status") != "pass" or not am08_runner._bind_worker(receipt, step, role)):
            raise ValueError(f"{preset} {role} failed. See {step['log']}.")
        identities = {step["pid"], step["worker_pid"]}
        if identities & workers:
            raise ValueError("Producer and inspection process identities overlap")
        workers.update(identities)
        stages[role] = step
    return {"status": "pass", "summary": receipt["summary"], "stages": stages}


def run_preset(preset, out_root, *, bridge_fluent=False, python=sys.executable):
    if preset not in PRESETS:
        raise ValueError(f"Unknown preset {preset}")
    root = Path(out_root).resolve()
    python = str(Path(which(str(python)) or python).resolve(strict=True))
    case_dir = root / preset
    result = {"schema": "auto-mesh-hx-result/v1", "preset": preset, "backend": "gmsh"}
    if preset in AM12 and bridge_fluent:
        report = am12_hx_benchmarks.run_matrix(root, python, cases=(preset,))["cases"][0]
        if report["status"] != "pass":
            raise ValueError(report.get("issue", "AM-12 preset failed"))
    else:
        root.mkdir(parents=True, exist_ok=False)
        if preset in AM06:
            report = run_gmsh_case(preset, case_dir, python)
            if not report.get("live_accepted"):
                raise ValueError(f"{preset} failed independent AM-06 acceptance")
        elif preset in AM08:
            report = am08_runner._run_case(preset, root, python, 300)
            if report["status"] != "pass":
                raise ValueError(f"{preset} failed independent AM-08 acceptance ({report['stage']})")
        else:
            report = _hx_unbridged(preset, root, python)
    producer = _json(case_dir / "producer-manifest.json")
    mesh = case_dir / producer["mesh_file"]
    inspection = case_dir / ("inspection-result.json" if preset in AM06 else "inspection.json")
    checked = _json(inspection)
    if checked["read_sha256"] != producer["saved_sha256"]:
        raise ValueError("Producer and independent inspection hashes differ")
    if preset in AM06:
        summary = {
            "cell_count": report["total_cells"], "mesh_family": "all_hex",
            "n_layers": 3, "target_wall_faces": report["wall_faces"],
            "verified_faces": report["verified_three_layer_faces"],
            "violated_faces": report["violated_faces"],
            "unknown_faces": report["wall_faces"] - report["verified_three_layer_faces"] - report["violated_faces"],
            "max_layer_relative_error": max(max(values) for values in report["max_layer_relative_errors"].values()),
            "minSJ": report["minSJ"], "minSICN": report["minSICN"],
        }
    else:
        summary = checked["summary"]
    layers = ("n_layers", "target_wall_faces", "verified_faces", "violated_faces",
              "unknown_faces", "max_layer_relative_error")
    result["evidence"] = {
        "source_sha256": checked["read_sha256"], "summary": summary,
        "native_quality": {key: summary[key] for key in ("minSJ", "minSICN")},
        "boundary_layers": {key: summary[key] for key in layers},
    }
    result.update(mesh=mesh.relative_to(root).as_posix(), inspection=inspection.relative_to(root).as_posix(),
                  mesh_sha256=producer["saved_sha256"],
                  acceptance={key: value for key, value in report.items() if key != "bridge"})
    if bridge_fluent:
        output, receipt = case_dir / "fluent-bridge.msh", case_dir / "bridge-manifest.json"
        if preset not in AM12:
            plan_path = case_dir / "bridge-plan.json"
            bridge_plan = _legacy_bridge_plan(preset) if preset in AM06 else producer["cad_plan"]
            _emit(bridge_plan, plan_path)
            worker = "am13_bilinear_bridge.py" if preset == "TPMS-CELL" else "am12_cht_bridge.py"
            command = [python, "-B", "-X", "utf8", str(SCRIPTS / worker), str(mesh), str(output),
                       "--plan", str(plan_path), "--expected-sha256", producer["saved_sha256"],
                       "--manifest", str(receipt)]
            if preset != "TPMS-CELL":
                command.append("--native-periodic")
            step = am08_runner._child(command, root, f"{preset}-bridge.log", 420)
            if step["status"] != "pass" or not step["cleanup_verified"]:
                raise ValueError(f"{preset} Fluent export failed. See {step['log']}.")
        audit = _json(receipt)
        if audit["status"] != "pass" or audit["source_sha256"] != result["mesh_sha256"]:
            raise ValueError("Bridge audit did not accept the generated mesh")
        result["bridge"] = {"status": "pass", "mesh": output.relative_to(root).as_posix(),
                            "inspection": receipt.relative_to(root).as_posix(), "sha256": audit["fluent_sha256"],
                            "verification": "offline_ascii_conservation", "audit": audit}
    result["status"] = "pass"
    _emit(result, root / "mesh-result.json")
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    listing = commands.add_parser("catalog", help="List verified geometries and capability limits")
    listing.add_argument("--format", choices=("json", "text"), default="json")

    diagnose = commands.add_parser("diagnose", help="Inspect a STEP file and recommend a mesh route")
    diagnose.add_argument("--step", required=True, type=Path)
    diagnose.add_argument("--bl-request", type=Path)
    diagnose.add_argument("--out", type=Path)

    planning = commands.add_parser("plan", help="Validate a CAD job or meshing job")
    planning.add_argument("job", type=Path)
    planning.add_argument("--out", type=Path)

    mesh = commands.add_parser("mesh", help="Generate and independently reopen a public preset")
    mesh.add_argument("--preset", required=True, choices=PRESETS)
    mesh.add_argument("--out-root", required=True, type=Path)
    mesh.add_argument("--bridge-fluent", action="store_true")
    mesh.add_argument("--python", default=sys.executable)

    gci = commands.add_parser("gci", help="Compute GCI and export publication tables")
    gci.add_argument("request", type=Path)
    for option in ("out", "md", "csv", "tex"):
        gci.add_argument(f"--{option}", type=Path)

    package = commands.add_parser("package-handoff", help="Package an accepted Fluent mesh")
    package.add_argument("--mesh", required=True, type=Path)
    package.add_argument("--out-dir", required=True, type=Path)
    package.add_argument("--inspection", type=Path)
    package.add_argument("--case-name")

    foam = commands.add_parser("export-openfoam", help="Export a portable snappyHexMesh case")
    geometry = foam.add_mutually_exclusive_group()
    geometry.add_argument("--preset", choices=("BASE",))
    geometry.add_argument("--step", type=Path)
    geometry.add_argument("--stl", type=Path)
    foam.add_argument("--out-dir", required=True, type=Path)
    foam.add_argument("--layers", type=int, default=3)
    foam.add_argument("--first-layer-m", type=float, default=1e-4)
    foam.add_argument("--execute", action="store_true")

    fluent = commands.add_parser("fluent-adapter", help="Generate a version-specific Fluent driver")
    fluent.add_argument("--version", required=True)
    fluent.add_argument("--interface", choices=("tui_journal", "watertight_workflow", "pyfluent_grpc"),
                        default="tui_journal")
    fluent.add_argument("--mesh-family", choices=("hexcore", "poly_hexcore", "polyhedral", "tetrahedral", "tet"),
                        default="hexcore")
    fluent.add_argument("--input-mesh")
    fluent.add_argument("--case-name", default="hx_case")
    fluent.add_argument("--out-dir", required=True, type=Path)

    compare = commands.add_parser("compare", help="Compare native quality from public evidence JSON")
    compare.add_argument("--evidence", required=True, nargs="+", type=Path)
    compare.add_argument("--out-dir", type=Path)
    args = parser.parse_args(argv)
    exit_code = 0
    try:
        out = getattr(args, "out", None)
        inputs = (getattr(args, name, None) for name in ("step", "bl_request", "job"))
        if out is not None and any(path is not None and path.resolve() == out.resolve() for path in inputs):
            raise ValueError("Input and output must be distinct files")
        if args.command == "catalog":
            result = catalog()
            if args.format == "text":
                print(f"{'Preset':<18} {'Backend':<15} {'Cells':<7} {'Layers':<7} Geometry")
                for row in result["presets"]:
                    backend = f"{row['backend']} {row['version']}"
                    print(f"{row['name']:<18} {backend:<15} {row['cell_family']:<7} {row['layers']:<7} {row['geometry']}")
                print("\nAdditional verified cases")
                for row in result["additional_evidence"]:
                    print(f"- {row['backend']} {row['version']} | {row['geometry']} | "
                          f"{row['cell_family']} | {row['verification']}")
                print("\nCapability limits")
                for limit in result["limits"]:
                    print(f"- {limit}")
                return 0
        elif args.command == "diagnose":
            result = diagnose_step(args.step, phase_request=_json(args.bl_request) if args.bl_request else None)
        elif args.command == "plan":
            job = _json(args.job)
            if not isinstance(job, dict):
                raise ValueError("Expected a JSON job object")
            result = plan_cad_job(job) if job.get("schema") == "am08-cad-job/v1" else plan(job)
        elif args.command == "mesh":
            result = run_preset(args.preset, args.out_root, bridge_fluent=args.bridge_fluent, python=args.python)
        elif args.command == "gci":
            command = [str(args.request)]
            for option in ("out", "md", "csv", "tex"):
                path = getattr(args, option)
                if path is not None:
                    command.extend((f"--{option}", str(path)))
            return am09_gci_math.main(command)
        elif args.command == "package-handoff":
            result = build_handoff(args.mesh, args.out_dir, inspection=args.inspection, case_name=args.case_name)
        elif args.command == "export-openfoam":
            from am14_openfoam_backend import build_openfoam_case, run_openfoam_case

            result = build_openfoam_case(args.out_dir, preset=args.preset or "BASE",
                                         step_path=args.step, stl_path=args.stl,
                                         n_layers=args.layers, first_layer_m=args.first_layer_m)
            if args.execute:
                result = run_openfoam_case(args.out_dir)
                exit_code = int(result["status"] != "accepted")
        elif args.command == "fluent-adapter":
            from am14_fluent_adapters import render_fluent_adapter

            geometry = {"input_mesh": args.input_mesh} if args.input_mesh is not None else {}
            result = render_fluent_adapter(args.version, interface=args.interface, mesh_family=args.mesh_family,
                                           case_name=args.case_name, **geometry)
            args.out_dir.mkdir(parents=True, exist_ok=False)
            (args.out_dir / result["artifact_name"]).write_text(result["artifact_content"],
                                                                encoding="utf-8", newline="\n")
            _emit(result, args.out_dir / "adapter.json")
        elif args.command == "compare":
            from am14_backend_benchmark import build_comparison

            result = build_comparison(args.evidence, out_dir=args.out_dir)
        _emit(result, getattr(args, "out", None))
    except (ImportError, OSError, ValueError, RuntimeError, KeyError, TypeError, ArithmeticError) as exc:
        parser.exit(2, f"auto_mesh_hx: {exc}\n")
    return 1 if args.command == "plan" and result.get("status") == "rejected" else exit_code


if __name__ == "__main__":
    raise SystemExit(main())


