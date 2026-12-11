"""Generate, diagnose, mesh and independently reopen the public NACA 0020 STEP."""

import argparse
from hashlib import file_digest
import json
import math
import os
from pathlib import Path
import sys
from time import perf_counter

from am08_runner import _bind_worker, _child, _write_json


SCRIPT = Path(__file__).resolve()
STEP_NAME = "NACA0020-fin.step"
MESH_NAME = "airfoil.msh"
ACCEPTANCE_NAME = "AM11-01-airfoil-acceptance.json"
STAGES = ("export", "diagnose", "producer", "reader")
STAGE_FILES = {
    "export": "export.json",
    "diagnose": "cad-diagnostics.json",
    "producer": "mesh-producer.json",
    "reader": "inspection.json",
}
QUALITY_GATES = {"minSJ": .20, "minSICN": .20}
SOURCE_MODULES = (
    "am11_airfoil_fin.py", "am11_airfoil_geometry.py", "am11_airfoil_inspector.py",
    "am11_cad_diagnostics.py", "am11_phase_bl.py", "am08_bl_physics.py",
    "am08_nlayer_inspector.py", "am08_multidomain_inspector.py", "am08_runner.py", "am05_process.py",
    "am06_gmsh_producer.py",
)


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _read(path):
    return json.loads(path.read_bytes())


def file_sha256(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def _sources():
    return {name: file_sha256(SCRIPT.with_name(name)) for name in SOURCE_MODULES}


def phase_request():
    """Portable rounded states for a fixed mass flux sensitivity study."""
    return {
        "schema": "am11-phase-bl-request/v1", "physics_regime": "phase_change_vof_or_boiling",
        "mass_flux_kg_m2_s": 250.0, "hydraulic_diameter_m": 2*.0024*.001/(.0024+.001),
        "min_gap_m": .0008999, "min_curvature_radius_m": 1.1019 * .2**2 * .003,
        "min_edge_angle_deg": math.degrees(2 * math.atan(.24225)),
        "target_y_plus": 1.0, "layer_count": 6, "growth_ratio": 1.15, "correlation": "petukhov",
        "states": [
            {"label": "subcooled_liquid", "density_kg_m3": 720., "dynamic_viscosity_pa_s": .0001},
            {"label": "pseudocritical_or_two_phase", "density_kg_m3": 120., "dynamic_viscosity_pa_s": .000024},
            {"label": "superheated_vapor", "density_kg_m3": 18., "dynamic_viscosity_pa_s": .0000125},
        ],
    }


def boundary_semantics(step_sha256):
    """Portable selectors for recreating boundary zones if labels are stripped."""
    return {
        "schema": "am11-airfoil-boundary-semantics/v1", "step_file": STEP_NAME,
        "step_sha256": step_sha256, "source_unit": "mm",
        "inlet": {"planar": True, "axis": "x", "coordinate_mm": 0.0},
        "outlet": {"planar": True, "axis": "x", "coordinate_mm": 8.0},
        "top_bottom_wall": {"planar": True, "axis": "z", "coordinates_mm": [0.0, 1.0]},
        "side_walls": {"planar": True, "axis": "y", "coordinates_mm": [0.0, 2.4]},
        "airfoil_wall": {"nonplanar": True, "axis_extent_mm": {"x": [2.5, 5.5], "z": [0.0, 1.0]}},
        "leading_edge_mm": [2.5, 1.2], "trailing_edge_mm": [5.5, 1.2],
        "scope": "Declare the inlet and outlet and retain wall boundaries. Recheck zone census after any new CAD import.",
    }


def _identity(root):
    export = _read(root / STAGE_FILES["export"])
    step = root / STEP_NAME
    _require(step.is_file() and not step.is_symlink() and file_sha256(step) == export["step_sha256"],
             "external STEP SHA-256 mismatch")
    _require(export["sources_sha256"] == _sources(), "airfoil workflow source identity changed")
    return step, export["step_sha256"]


def _diagnosis(root, step_sha256):
    cad = _read(root / STAGE_FILES["diagnose"])
    _require(cad["schema"] == "am11-cad-diagnostics/v1" and cad["step_sha256"] == step_sha256,
             "diagnostic STEP binding mismatch")
    physics = cad["phase_bl"]
    heights = physics["target_heights_m"]
    _require(len(heights) == 6 and all(math.isfinite(x) and x > 0 for x in heights)
             and physics["first_cell_height_m"] == heights[0], "invalid physics sizing stack")
    return cad, physics, heights


def _worker(role, root):
    start = perf_counter()
    if role == "export":
        from am11_airfoil_geometry import export_step

        step = root / STEP_NAME
        export_native = export_step(step)
        digest = file_sha256(step)
        result = {"schema": "am11-airfoil-step-export/v1", "step_file": STEP_NAME,
                  "step_sha256": digest, "sources_sha256": _sources(), "cad_export": export_native}
        selectors = boundary_semantics(digest)
        selectors["step_face_entity_ids"] = export_native["step_face_entity_ids"]
        _write_json(root / "boundary-semantics.json", selectors)
        _write_json(root / "phase-request.json", phase_request())
    elif role == "diagnose":
        from am11_cad_diagnostics import diagnose_step

        step, digest = _identity(root)
        result = diagnose_step(step, expected_sha256=digest, phase_request=_read(root / "phase-request.json"))
        _require(file_sha256(step) == digest, "STEP bytes changed during CAD diagnostics")
        # Adapter aliases only the verified input identity, never a measurement.
        observed = result.get("step_sha256", result.get("sha256"))
        _require(observed == digest, "CAD diagnostics missed the expected STEP identity")
        result["step_sha256"] = observed
    elif role == "producer":
        from am11_airfoil_geometry import mesh_step

        step, digest = _identity(root)
        _, _, heights = _diagnosis(root, digest)
        mesh = root / MESH_NAME
        _require(not mesh.exists(), "mesh output already exists")
        result = mesh_step(step, mesh, expected_sha256=digest, target_heights_m=heights)
        saved = file_sha256(mesh)
        _require(result["step_sha256"] == digest == file_sha256(step)
                 and result["mesh_sha256"] == saved, "native producer did not preserve input or saved mesh identity")
        result.update(schema="am11-airfoil-mesh-producer/v1", mesh_file=MESH_NAME,
                      saved_sha256=saved, target_heights_m=heights)
    else:
        from am11_airfoil_inspector import inspect_native

        step, digest = _identity(root)
        cad, _, heights = _diagnosis(root, digest)
        saved = _read(root / STAGE_FILES["producer"])
        mesh = root / MESH_NAME
        read_hash = file_sha256(mesh)
        _require(saved["producer_pid"] != os.getpid() and saved["target_heights_m"] == heights
                 and saved["step_sha256"] == digest and saved["saved_sha256"] == read_hash,
                 "reader process, CAD or mesh identity mismatch")
        with mesh.open("rb") as stream:
            _require(stream.readline(64).strip() == b"$MeshFormat" and
                     stream.readline(64).strip().split() in ([b"4.1", b"1", b"8"], [b"4.1", b"0", b"8"]),
                     "expected MSH 4.1")
        result = inspect_native(mesh, step, targets=heights, cad_volume_m3=cad["total_volume_m3"])
        _require(file_sha256(mesh) == read_hash and file_sha256(step) == digest,
                 "STEP or MSH bytes changed during independent reopen")
        result.update(schema="am11-airfoil-mesh-inspection/v1", read_sha256=read_hash,
                      step_sha256=digest, producer_pid=saved["producer_pid"])
    result[f"{role}_pid"] = os.getpid()
    result[f"{role}_parent_pid"] = os.getppid()
    result["elapsed_s"] = perf_counter() - start
    _write_json(root / STAGE_FILES[role], result)


def run_airfoil(out_root, python=sys.executable, timeout=300.0):
    """Run the four isolated workers and preserve a limited or failed outcome."""
    out_root, executable = Path(out_root), Path(python).resolve(strict=True)
    _require(math.isfinite(timeout) and timeout > 0, "timeout must be finite and positive")
    out_root.mkdir(parents=True, exist_ok=False)
    start = perf_counter()
    results = {"schema": "am11-01-airfoil-acceptance/v1", "status": "rejected", "stages": {},
               "step_file": STEP_NAME, "mesh_file": MESH_NAME, "gmsh_version": "4.15.2"}
    pids = set()
    try:
        for role in STAGES:
            command = [str(executable), "-B", "-X", "utf8", str(SCRIPT), "--out-root", str(out_root),
                       "--worker", role]
            process = _child(command, out_root, role + ".log", timeout)
            results["stages"][role] = process
            _require(process["status"] == "pass" and process["cleanup_verified"], f"{role} failed; see {role}.log")
            result = _read(out_root / STAGE_FILES[role])
            _require(_bind_worker(result, process, role) and process["worker_pid"] not in pids,
                     f"unbound or reused {role} worker")
            pids.add(process["worker_pid"])
        step, step_hash = _identity(out_root)
        cad, physics, _ = _diagnosis(out_root, step_hash)
        inspected = _read(out_root / STAGE_FILES["reader"])
        _require(inspected["read_sha256"] == file_sha256(out_root / MESH_NAME)
                 and inspected["step_sha256"] == file_sha256(step)
                 and inspected["producer_pid"] == results["stages"]["producer"]["worker_pid"]
                 and inspected["status"] in ("accepted", "limited"), "final independent receipt identity mismatch")
        results.update(status=inspected["status"], step_sha256=step_hash, mesh_sha256=inspected["read_sha256"],
                       minimum_curvature_radius_m=cad["minimum_curvature_radius_m"],
                       minimum_edge_angle_deg=cad["minimum_edge_angle_deg"],
                       first_cell_height_m=physics["first_cell_height_m"],
                       cell_families=inspected["cell_families"], native_quality=inspected["native_quality"],
                       failed_gates=inspected["failed_gates"], geometry_fidelity=inspected["geometry_fidelity"])
    except (ValueError, OSError, KeyError, TypeError) as exc:
        results["issue"] = str(exc)
    results["elapsed_s"] = perf_counter() - start
    _write_json(out_root / ACCEPTANCE_NAME, results)
    return results


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-root", required=True, type=Path)
    parser.add_argument("--python", default=sys.executable)
    parser.add_argument("--timeout", default=300.0, type=float)
    parser.add_argument("--worker", choices=STAGES, help=argparse.SUPPRESS)
    args = parser.parse_args(argv)
    try:
        if args.worker:
            _worker(args.worker, args.out_root)
            return 0
        result = run_airfoil(args.out_root, args.python, args.timeout)
    except Exception as exc:
        parser.exit(2, f"am11_airfoil_fin: {exc}\n")
    print(json.dumps({k: result[k] for k in ("status", "elapsed_s", "failed_gates", "issue")
                      if k in result}, ensure_ascii=False))
    return 1 if result["status"] == "rejected" else 0


if __name__ == "__main__":
    raise SystemExit(main())
