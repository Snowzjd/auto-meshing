"""Generate, cold-reopen and bridge three public heat exchanger benchmarks."""

import argparse
from collections import defaultdict
import importlib
from math import fsum, isclose, isfinite
import os
from pathlib import Path
import sys
from time import perf_counter

from am08_benchmark_inspector import (
    _fill_evidence, _native_periodic, _quality, _read_nodes, _read_surfaces, _read_volumes,
)
from am08_benchmark_producer import _write_mesh, file_sha256
from am08_bl_physics import calculate_boundary_layer
from am08_cad_contract import plan_cad_job
from am08_runner import _bind_worker, _child, _complete_metrics, _read_receipt, _write_json
from am12_cht_bridge import convert
from am12_hx_geometry import SPAN


CASES = ("ZIGZAG-PCHE", "DOUBLE-PIPE-CHT", "CHEVRON-PLATE")
GMSH_VERSION = "4.15.2"
CELL_LIMIT = 100_000
MANIFEST = "producer-manifest.json"
INSPECTION = "inspection.json"
BRIDGE = "bridge-manifest.json"
MESH = "mesh.msh"
FLUENT = "fluent-bridge.msh"
SCHEMA = "am12-hx-benchmark/v1"

_CASE_DATA = {
    "ZIGZAG-PCHE": {
        "fluids": ("fluid",), "solids": ("solid_plate",),
        "interfaces": {"fluid_plate_interface": ("fluid", "solid_plate")},
        "dh": .0012, "gap": .001, "velocity": .85,
        "generator": ("am12_hx_zigzag", "zigzag_grid"),
    },
    "DOUBLE-PIPE-CHT": {
        "fluids": ("inner_fluid", "annulus_fluid"), "solids": ("tube_wall",),
        "interfaces": {"inner_tube_interface": ("inner_fluid", "tube_wall"),
                       "outer_tube_interface": ("annulus_fluid", "tube_wall")},
        "dh": .006, "gap": .003, "velocity": .36,
        "generator": ("am12_hx_pipe", "pipe_grid"),
    },
    "CHEVRON-PLATE": {
        "fluids": ("fluid",), "solids": (),
        "interfaces": {}, "dh": .00144, "gap": .0011, "velocity": .90,
        "generator": ("am12_hx_geometry", "chevron_grid"),
    },
}


def _require(condition, detail):
    if not condition:
        raise ValueError(detail)


def case_contract(case):
    """Build the public SI job for a procedurally generated geometry."""
    if case not in _CASE_DATA:
        raise ValueError(f"Unknown heat exchanger benchmark: {case}")
    data = _CASE_DATA[case]
    fluids, solids = data["fluids"], data["solids"]
    physics = {
        "schema": "am08-bl-request/v1",
        "states": [{"label": "reference_water", "density_kg_m3": 998.,
                    "dynamic_viscosity_pa_s": .001, "velocity_m_s": data["velocity"]}],
        "hydraulic_diameter_m": data["dh"], "min_gap_m": data["gap"],
        "target_y_plus": 1., "layer_count": 6, "growth_ratio": 1.08,
    }
    periodic = {}
    if case == "CHEVRON-PLATE":
        periodic["transverse_span"] = {
            "domain": "fluid", "source_boundary": "span_minus", "target_boundary": "span_plus",
            "transform": {"kind": "translation", "vector_m": [0., SPAN, 0.]}, "tolerance_m": 1e-11,
        }
    return {
        "schema": "am08-cad-job/v1",
        "geometry": {"path": case.lower() + ".step", "format": "step", "source_unit": "m"},
        "mesh_family": "all_hex",
        "domains": [{"name": name, "kind": kind} for kind, names in (("fluid", fluids), ("solid", solids))
                    for name in names],
        "ports": {f"{name}_{suffix}": {"domain": name, "role": role} for name in fluids
                  for suffix, role in (("inlet", "inlet"), ("outlet", "pressure_outlet"))},
        "interfaces": {name: {"left_domain": left, "right_domain": right, "conformal": True}
                       for name, (left, right) in data["interfaces"].items()},
        "periodic_pairs": periodic,
        "boundary_layers": {f"walls_{name}": {"domain": name, "mode": "physics", "bl_request": physics}
                            for name in fluids},
        "quality_gates": {"backend": "gmsh", "thresholds": {"minSJ": .20, "minSICN": .20}},
    }


def benchmark_plan(case):
    """Cross-check the resolved CAD layer stack against a direct physics call."""
    job = case_contract(case)
    plan = plan_cad_job(job)
    physics = calculate_boundary_layer(next(iter(job["boundary_layers"].values()))["bl_request"])
    _require(plan["status"] == "planned" and physics["status"] == "pass", "Benchmark physics or CAD job rejected")
    _require(len(physics["target_heights_m"]) == 6 and all(
        config["target_heights_m"] == physics["target_heights_m"] for config in plan["boundary_layers"].values()),
        "CAD contract and direct physics must define the same six heights")
    return job, plan, physics


def _gmsh():
    import gmsh

    _require(gmsh.__version__ == GMSH_VERSION and not gmsh.isInitialized(),
             f"Expected a fresh Gmsh {GMSH_VERSION} session")
    return gmsh


def _identity(case):
    return {"worker_code_sha256": file_sha256(Path(__file__)),
            "geometry_code_sha256": file_sha256(Path(__file__).with_name(_CASE_DATA[case]["generator"][0] + ".py"))}


def produce(case, directory):
    job, plan, physics = benchmark_plan(case)
    module, builder = _CASE_DATA[case]["generator"]
    gmsh = _gmsh()
    directory.mkdir(exist_ok=False)
    job_path = directory / "job.json"
    _write_json(job_path, job)
    geometry = getattr(importlib.import_module(module), builder)(physics["target_heights_m"])
    _require(0 < len(geometry["cells"]) < CELL_LIMIT, "Generated block census outside cell budget")
    native_periodic = _write_mesh(gmsh, case, geometry, plan, directory / MESH)
    receipt = {
        "schema": SCHEMA, "status": "pass", "case": case, "mesh_format": "MSH 4.1", "mesh_file": MESH,
        "gmsh_version": gmsh.__version__, "job_file": job_path.name, "job_sha256": file_sha256(job_path),
        "saved_sha256": file_sha256(directory / MESH),
        "geometry": geometry.get("geometry", {}), "generation": "Procedural SI geometry and Gmsh GEO transfinite blocks",
        "geometry_contract_path_is_nominal": True,
        "cad_plan": plan, "bl_result": physics, "native_periodic_node_counts": native_periodic,
        "producer_pid": os.getpid(), "producer_parent_pid": os.getppid(), **_identity(case),
    }
    _write_json(directory / MANIFEST, receipt)
    return receipt


def _manifest(path):
    meta = _read_receipt(path)
    _require(meta is not None and meta.get("schema") == SCHEMA and meta.get("status") == "pass"
             and meta.get("mesh_file") == MESH and meta.get("job_file") == "job.json",
             "Invalid heat exchanger producer manifest")
    mesh = path.parent / MESH
    _require(file_sha256(mesh) == meta.get("saved_sha256"), "Native MSH SHA-256 mismatch")
    job = path.parent / "job.json"
    _require(file_sha256(job) == meta.get("job_sha256"), "Job SHA-256 mismatch")
    case = meta["case"]
    expected_job, plan, physics = benchmark_plan(case)
    _require(_read_receipt(job) == expected_job and meta["cad_plan"] == plan and meta["bl_result"] == physics,
             "Producer manifest differs from the frozen analytic benchmark contract")
    _require(all(meta.get(k) == v for k, v in _identity(case).items()), "Changed benchmark producer identity")
    with mesh.open("rb") as stream:
        _require(stream.readline().strip() == b"$MeshFormat" and stream.readline().split() == [b"4.1", b"1", b"8"],
                 "Expected a native binary MSH 4.1 mesh")
    return meta, mesh


def _positive_geometry(gmsh, cells):
    min_volume, min_det = float("inf"), float("inf")
    volumes = defaultdict(list)
    for offset in range(0, len(cells), 4096):
        batch = cells[offset:offset + 4096]
        tags = [cell["id"] for cell in batch]
        measure = {key: gmsh.model.mesh.getElementQualities(tags, key) for key in ("volume", "minDetJac")}
        for key, values in measure.items():
            _require(len(values) == len(tags) and all(isfinite(x) and x > 0 for x in values),
                     f"Nonpositive or incomplete native {key} census")
        min_volume = min(min_volume, float(min(measure["volume"])))
        min_det = min(min_det, float(min(measure["minDetJac"])))
        for cell, value in zip(batch, measure["volume"]):
            volumes[cell["domain"]].append(float(value))
    return {"min_cell_volume_m3": min_volume, "min_det_jacobian_m3": min_det,
            "volumes_by_domain_m3": {key: fsum(values) for key, values in volumes.items()},
            "positive_volume_and_jacobian_cells": len(cells)}


def inspect(manifest_path):
    """Independently check a freshly opened native file by full cell census."""
    meta, mesh = _manifest(Path(manifest_path))
    plan = meta["cad_plan"]
    gmsh = _gmsh()
    report = {"schema": "am12-hx-inspection/v1", "case": meta["case"], "issues": [],
              "saved_sha256": meta["saved_sha256"], "gmsh_version": gmsh.__version__,
              "reader_pid": os.getpid(), "reader_parent_pid": os.getppid()}
    gmsh.initialize(readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("General.NumThreads", 1)
        gmsh.open(str(mesh))
        nodes = _read_nodes(gmsh)
        cells = _read_volumes(gmsh, nodes, plan)
        _require(0 < len(cells) < CELL_LIMIT, "Native cell census outside cell budget")
        groups, boundaries, surface_keys = _read_surfaces(gmsh, nodes)
        report["native_quality"] = _quality(gmsh, cells, plan["quality_gates"]["thresholds"])
        report["native_periodic"] = _native_periodic(gmsh, nodes, groups, boundaries, plan)
        positive = _positive_geometry(gmsh, cells)
    finally:
        gmsh.finalize()
    _fill_evidence(nodes, cells, boundaries, surface_keys, plan, report)
    report["summary"].update(positive)
    report["read_sha256"] = file_sha256(mesh)
    _require(report["read_sha256"] == report["saved_sha256"], "MSH changed during independent inspection")
    report["status"] = "pass" if not report["issues"] and _complete_metrics(report["summary"]) else "fail"
    return report


def bridge(manifest_path):
    meta, mesh = _manifest(Path(manifest_path))
    root = mesh.parent
    checked = _read_receipt(root / INSPECTION)
    _require(checked is not None and checked.get("status") == "pass"
             and checked.get("read_sha256") == meta["saved_sha256"], "Bridge requires a passing independent MSH inspection")
    result = convert(mesh, root / FLUENT, meta["cad_plan"], expected_sha256=meta["saved_sha256"],
                     native_periodic=True)
    totals = checked["summary"]
    _require(result["topology_audit"]["status"] == "pass" and result["source_sha256"] == checked["read_sha256"]
             and result["cell_count"] == totals["cell_count"] and result["node_count"] == totals["node_count"],
             "Fluent round-trip census differs from independent Gmsh inspection")
    volumes = totals["volumes_by_domain_m3"]
    _require(volumes.keys() == result["source_gmsh_volumes_m3"].keys() and all(
        isclose(v, result["source_gmsh_volumes_m3"][name], rel_tol=1e-12)
        for name, v in volumes.items()
    ), "Fluent bridge domain volumes differ from independent Gmsh integration")
    result.update(bridge_pid=os.getpid(), bridge_parent_pid=os.getppid())
    _write_json(root / BRIDGE, result)
    return result


def _run_case(case, root, python, timeout):
    started = perf_counter()
    directory = root / case
    result = {"case": case, "status": "fail", "stages": {}}
    identities = set()
    try:
        for role, action, name in (("producer", "produce", MANIFEST), ("reader", "inspect", INSPECTION),
                                   ("bridge", "bridge", BRIDGE)):
            command = [str(python), "-B", "-X", "utf8", str(Path(__file__).resolve()), "--case", case,
                       "--worker", action, "--out-root", str(directory)]
            step = _child(command, root, f"{case}-{role}.log", timeout)
            result["stages"][role] = step
            receipt = _read_receipt(directory / name)
            _require(step["status"] == "pass" and step["cleanup_verified"] and receipt is not None
                     and receipt["status"] == "pass" and _bind_worker(receipt, step, role),
                     f"{case} {role} failed; see {step['log']}")
            participants = {step["pid"], step["worker_pid"]}
            _require(not (identities & participants), f"{case} native worker identities overlap")
            identities.update(participants)
            result[f"{role}_pid"] = step["worker_pid"]
            if role == "reader":
                result["summary"] = receipt["summary"]
            elif role == "bridge":
                result["bridge"] = receipt
        result["status"] = "pass"
    except (OSError, ValueError, KeyError) as exc:
        result["issue"] = str(exc)
    result["elapsed_s"] = perf_counter() - started
    return result


def run_matrix(out_root, python=sys.executable, cases=CASES, *, timeout=420):
    out_root = Path(out_root).resolve()
    python = Path(python).resolve(strict=True)
    cases = tuple(cases)
    _require(bool(cases) and all(case in CASES for case in cases) and len(set(cases)) == len(cases),
             "Expected distinct known benchmark cases")
    out_root.mkdir(parents=True, exist_ok=False)
    started = perf_counter()
    rows = [_run_case(case, out_root, python, timeout) for case in cases]
    result = {"schema": "am12-hx-matrix/v1", "status": "pass" if all(row["status"] == "pass" for row in rows) else "fail",
              "cases": rows, "elapsed_s": perf_counter() - started}
    _write_json(out_root / "acceptance.json", result)
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", nargs="?", choices=("run-all",))
    parser.add_argument("--case", choices=CASES)
    parser.add_argument("--out-root", required=True, type=Path)
    parser.add_argument("--python", default=sys.executable)
    parser.add_argument("--worker", choices=("produce", "inspect", "bridge"), help=argparse.SUPPRESS)
    args = parser.parse_args(argv)
    if args.worker and not args.case:
        parser.error("worker requires --case")
    if args.command and (args.case or args.worker):
        parser.error("run-all cannot be combined with --case or --worker")
    try:
        if args.worker == "produce":
            return 0 if produce(args.case, args.out_root)["status"] == "pass" else 1
        if args.worker == "inspect":
            result = inspect(args.out_root / MANIFEST)
            _write_json(args.out_root / INSPECTION, result)
            return 0 if result["status"] == "pass" else 1
        if args.worker == "bridge":
            return 0 if bridge(args.out_root / MANIFEST)["status"] == "pass" else 1
        result = run_matrix(args.out_root, args.python, (args.case,) if args.case else CASES)
    except (OSError, ValueError, KeyError, ImportError, RuntimeError) as exc:
        parser.exit(2, str(exc) + "\n")
    for row in result["cases"]:
        print(row["case"], row["status"], row.get("issue", ""))
    return int(result["status"] != "pass")


if __name__ == "__main__":
    raise SystemExit(main())
