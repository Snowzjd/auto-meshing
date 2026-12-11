"""Generate a hash-bound coarse, medium and fine Gmsh triad using AM-08.

Only block pitch changes. Each build uses the same AM-08 physics result and
geometry definition, and each mesh is reopened in a new reader process.
The first-cell height in the manifest is the common design setpoint. Reopened
measurements are reported separately, with a cross-grid drift gate on their
minimum, mean and maximum. Fixed wall-normal spacing means the refinement is
not isotropic; the ratios use the actual accepted volume-cell census.
"""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import sys
import time
from types import FunctionType, SimpleNamespace

import am08_benchmark_geometry as geometry
import am08_benchmark_producer as producer
import am08_runner as am08_run


CASES = ("MC-CHT", "TPMS-CELL")
LEVELS = ("coarse", "medium", "fine")
PITCH_IN_FIRST_HEIGHTS = {"coarse": 8.0, "medium": 5.0, "fine": 3.4}
BASE_PITCH_FACTOR = 5.0
MIN_RATIO = 1.3
MAX_FIRST_HEIGHT_DRIFT = 0.01
LAYER_COUNT = 6
DIMENSION = 3
MANIFEST = "triad-manifest.json"
PRODUCTION_RECEIPT = "triad-producer.json"
SCHEMA = "am09-triad-manifest/v1"
ADAPTER_SCHEMA = "am09-triad-production/v1"

# The pitch injection is tied to the reviewed AM-08 geometry adapter, with
# universal-newline text hashing for portable CRLF and LF checkouts.
GEOMETRY_TEXT_SHA256 = "64ad973ae87c1d6dc64c2a6d0bb439981e02cb45f1f74d82474e775f68f66673"
SCRIPT = Path(__file__).resolve()
INSPECTOR = SCRIPT.with_name("am08_benchmark_inspector.py")
GEOMETRY_SOURCE = SCRIPT.with_name("am08_benchmark_geometry.py")
PRODUCER_SOURCE = SCRIPT.with_name("am08_benchmark_producer.py")


def _hash(value):
    return isinstance(value, str) and re.fullmatch(r"[0-9a-f]{64}", value) is not None


def _positive(value):
    if type(value) not in (int, float):
        return False
    try:
        return math.isfinite(value) and value > 0
    except OverflowError:
        return False


def _source_identity():
    text = GEOMETRY_SOURCE.read_text(encoding="utf-8")
    observed = hashlib.sha256(text.encode("utf-8")).hexdigest()
    if observed != GEOMETRY_TEXT_SHA256:
        raise ValueError("Frozen AM-08 geometry changed; revalidate the pitch adapter before use")
    return observed


def _physics(case):
    if case not in CASES:
        raise ValueError(f"unsupported GCI benchmark: {case}")
    _, _, result = producer.benchmark_plan(case)
    heights = result["target_heights_m"]
    if (len(heights) != LAYER_COUNT or not all(_positive(h) for h in heights)
            or result["first_cell_height_m"] != heights[0] or result["target_y_plus"] > 1.0):
        raise ValueError("baseline does not define a valid six-layer SST near-wall contract")
    return heights


def _geometry_at_pitch(case, heights, level):
    """Call the frozen builder with the sole pitch function replaced locally."""
    expected = list(heights)
    calls = []
    original = geometry._coordinates

    def pitched(breaks, base_spacing):
        if base_spacing != BASE_PITCH_FACTOR * expected[0]:
            raise ValueError("AM-08 block pitch no longer comes from the locked first-cell height")
        calls.append(base_spacing)
        return original(breaks, PITCH_IN_FIRST_HEIGHTS[level] * expected[0])

    build = geometry.build_geometry
    # Clone the function's globals for this call. No frozen source or geometry
    # module global is edited, and the layer-height array is passed unchanged.
    adapted = FunctionType(build.__code__, {**build.__globals__, "_coordinates": pitched})
    grid = adapted(case, expected)
    if len(calls) != DIMENSION:
        raise ValueError("expected three Cartesian pitch calculations")
    return grid


def _produce_worker(case, level, directory):
    geometry_text_sha = _source_identity()
    expected = _physics(case)
    original = producer.geometry

    def build(benchmark, heights):
        if benchmark != case or list(heights) != expected:
            raise ValueError("producer changed the benchmark or locked layer contract")
        return _geometry_at_pitch(case, heights, level)

    # This substitution exists only in the fresh AM-09 producer worker. The
    # frozen producer still writes the native mesh and its original receipt.
    producer.geometry = SimpleNamespace(benchmark_spec=original.benchmark_spec,
                                        build_geometry=build, __file__=original.__file__)
    try:
        receipt = producer.produce(case, directory)
    finally:
        producer.geometry = original
    evidence = {
        "schema": ADAPTER_SCHEMA,
        "case": case,
        "label": level,
        "pitch_in_first_heights": PITCH_IN_FIRST_HEIGHTS[level],
        "target_heights_m": expected,
        "mesh_sha256": receipt["saved_sha256"],
        "producer_pid": os.getpid(),
        "producer_parent_pid": os.getppid(),
        "adapter_code_sha256": producer.file_sha256(SCRIPT),
        "geometry_text_sha256": geometry_text_sha,
    }
    am08_run._write_json(directory / PRODUCTION_RECEIPT, evidence)


def _measure_layers(result):
    faces = result["face_results"]
    if not faces or result["status"] != "pass" or any(
            len(face["layers"]) != LAYER_COUNT for face in faces):
        return []
    stats = []
    for k in range(LAYER_COUNT):
        values = [face["layers"][k]["height_m"] for face in faces]
        if not all(_positive(v) for v in values):
            return []
        stats.append({"min_m": min(values), "mean_m": math.fsum(values) / len(values),
                      "max_m": max(values), "faces": len(values)})
    return stats


def _inspect_worker(case, level, directory):
    import am08_benchmark_inspector as reader
    locked = _physics(case)
    captured = []
    original = reader.inspect_layers

    def observe(nodes, cells, walls, contract):
        outcome = original(nodes, cells, walls, contract)
        if list(contract["target_heights_m"]) == locked:
            captured.append(_measure_layers(outcome))
        return outcome

    # Observe measurements in the independent frozen reader. The observer does
    # not change the cells, wall groups, tolerances or inspector outcome.
    reader.inspect_layers = observe
    try:
        inspection = reader.inspect(directory / am08_run.MANIFEST_FILE)
    finally:
        reader.inspect_layers = original
    measured = captured[0] if len(captured) == 1 else []
    inspection.update(am09_label=level, am09_measured_layers=measured,
                      am09_adapter_code_sha256=producer.file_sha256(SCRIPT))
    am08_run._write_json(directory / am08_run.INSPECTION_FILE, inspection)
    return 0 if inspection["status"] == "pass" and len(measured) == LAYER_COUNT else 1


def _worker(argv):
    parser = argparse.ArgumentParser(description="Internal isolated AM-09 mesh worker")
    parser.add_argument("kind", choices=("produce", "inspect"))
    parser.add_argument("case", choices=CASES)
    parser.add_argument("level", choices=LEVELS)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args(argv)
    if args.kind == "produce":
        _produce_worker(args.case, args.level, args.directory)
        return 0
    return _inspect_worker(args.case, args.level, args.directory)


def _level(case, label, directory, executable, timeout, locked, code_sha, geometry_text_sha):
    folder = directory / label
    run = [str(executable), "-B", "-X", "utf8", str(SCRIPT), "_worker"]
    row = {"label": label, "status": "fail", "dimension": DIMENSION,
           "pitch_in_first_heights": PITCH_IN_FIRST_HEIGHTS[label]}
    for role, action in (("producer", "produce"), ("reader", "inspect")):
        log = f"{label}-{role}.log"
        process = am08_run._child([*run, action, case, label, str(folder)], directory, log, timeout)
        row[f"{role}_process"] = process
        if process["status"] != "pass" or not process.get("cleanup_verified"):
            return {**row, "reason": f"{role}_process_failed"}
        if role == "producer":
            saved = am08_run._read_receipt(folder / am08_run.MANIFEST_FILE)
            adapter = am08_run._read_receipt(folder / PRODUCTION_RECEIPT)
            physics = saved.get("bl_result") if saved else None
            plan = saved.get("cad_plan") if saved else None
            if not (saved and adapter and saved.get("schema") == producer.MANIFEST_SCHEMA
                    and saved.get("case") == case and adapter.get("schema") == ADAPTER_SCHEMA
                    and am08_run._bind_worker(saved, process, role)
                    and adapter.get("producer_pid") == saved.get("producer_pid")
                    and adapter.get("producer_parent_pid") == saved.get("producer_parent_pid")
                    and adapter.get("case") == case and adapter.get("label") == label
                    and adapter.get("pitch_in_first_heights") == row["pitch_in_first_heights"]
                    and adapter.get("geometry_text_sha256") == geometry_text_sha
                    and adapter.get("adapter_code_sha256") == code_sha
                    and adapter.get("mesh_sha256") == saved.get("saved_sha256")
                    and _hash(saved.get("saved_sha256"))
                    and adapter.get("target_heights_m") == locked
                    and isinstance(physics, dict) and isinstance(plan, dict)
                    and _hash(plan.get("contract_sha256"))
                    and physics.get("target_heights_m") == locked
                    and physics.get("first_cell_height_m") == locked[0]):
                return {**row, "reason": "invalid_producer_receipt"}
        else:
            inspected = am08_run._read_receipt(folder / am08_run.INSPECTION_FILE)
            if not (inspected and inspected.get("schema") == am08_run._READER_SCHEMA
                    and inspected.get("status") == "pass" and inspected.get("case") == case
                    and inspected.get("gmsh_version") == producer.GMSH_VERSION
                    and inspected.get("am09_label") == label
                    and inspected.get("am09_adapter_code_sha256") == code_sha
                    and am08_run._bind_worker(inspected, process, role)):
                return {**row, "reason": "invalid_reader_receipt"}

    source_process, read_process = row["producer_process"], row["reader_process"]
    if {source_process["pid"], source_process["worker_pid"]} & {
            read_process["pid"], read_process["worker_pid"]}:
        return {**row, "reason": "reopen_process_is_not_independent"}
    mesh_file = folder / "mesh.msh"
    if not (mesh_file.is_file() and not mesh_file.is_symlink()
            and saved["saved_sha256"] == inspected.get("saved_sha256") == inspected.get("read_sha256")
            == producer.file_sha256(mesh_file)
            and inspected.get("producer_pid") == saved.get("producer_pid")
            and inspected.get("producer_code_sha256") == saved.get("producer_code_sha256")
            == producer.file_sha256(PRODUCER_SOURCE)
            and inspected.get("reader_code_sha256") == producer.file_sha256(INSPECTOR)
            and inspected.get("reader_code_sha256") != inspected.get("producer_code_sha256")
            and inspected.get("geometry_code_sha256") == saved.get("geometry_code_sha256")
            == producer.file_sha256(GEOMETRY_SOURCE)):
        return {**row, "reason": "reopen_identity_failed"}
    if inspected.get("contract_sha256") != plan["contract_sha256"]:
        return {**row, "reason": "reopened_contract_mismatch"}

    summary = inspected.get("summary", {})
    measured = inspected.get("am09_measured_layers", [])
    wall_groups = inspected.get("wall_layers", {})
    if not (isinstance(summary, dict) and am08_run._complete_metrics(summary)
            and summary["n_layers"] == LAYER_COUNT and isinstance(wall_groups, dict) and wall_groups
            and all(isinstance(group, dict) and group.get("target_heights_m") == locked
                    and isinstance(group.get("max_layer_relative_errors"), list)
                    and len(group["max_layer_relative_errors"]) == LAYER_COUNT
                    and type(group["max_layer_relative_errors"][0]) in (int, float)
                    and 0 <= group["max_layer_relative_errors"][0] <= 0.05
                    for group in wall_groups.values())
            and inspected.get("multidomain_status") == "pass"
            and isinstance(measured, list) and len(measured) == LAYER_COUNT
            and all(isinstance(m, dict) and m.get("faces") == summary["verified_faces"]
                    and all(_positive(m.get(k)) for k in ("min_m", "mean_m", "max_m"))
                    and m["min_m"] <= m["mean_m"] <= m["max_m"] for m in measured)):
        return {**row, "reason": "incomplete_or_failed_inspection_metrics"}

    return {
        **row, **summary, "status": "pass", "mesh_sha256": saved["saved_sha256"],
        "contract_sha256": plan["contract_sha256"],
        "first_cell_height_m": locked[0], "target_heights_m": list(locked),
        "measured_layers": measured,
        "measured_first_height_max_relative_error": max(
            g["max_layer_relative_errors"][0] for g in wall_groups.values()),
        "mesh_file": f"{label}/mesh.msh",
        "producer_manifest": f"{label}/{am08_run.MANIFEST_FILE}",
        "adapter_receipt": f"{label}/{PRODUCTION_RECEIPT}",
        "inspection": f"{label}/{am08_run.INSPECTION_FILE}",
    }


def triad_checks(grids, locked):
    """Check identities, fixed layer targets, measured drift and refinement."""
    reasons = []
    if set(grids) != set(LEVELS) or any(grids[k].get("status") != "pass" for k in LEVELS):
        return {"status": "fail", "issues": ["incomplete_triad"], "r21": None, "r32": None}
    coarse, medium, fine = (grids[k] for k in LEVELS)
    ordered = (fine, medium, coarse)
    hashes = [g.get("mesh_sha256") for g in ordered]
    if not all(map(_hash, hashes)) or len(set(hashes)) != len(LEVELS):
        reasons.append("nonunique_mesh_identity")
    contract = [g.get("contract_sha256") for g in ordered]
    if not all(map(_hash, contract)) or len(set(contract)) != 1:
        reasons.append("changed_domain_contract")
    if len(locked) != LAYER_COUNT or not all(map(_positive, locked)) or any(
            g.get("target_heights_m") != locked or g.get("first_cell_height_m") != locked[0]
            for g in ordered):
        reasons.append("changed_layer_contract")

    drift = {}
    layers = [g.get("measured_layers") for g in ordered]
    attrs = ("min_m", "mean_m", "max_m")
    if all(isinstance(rows, list) and len(rows) == LAYER_COUNT and isinstance(rows[0], dict)
           and all(_positive(rows[0].get(k)) for k in attrs) for rows in layers):
        for attr in attrs:
            values = [rows[0][attr] for rows in layers]
            drift[attr] = (max(values) - min(values)) / min(values)
        if max(drift.values()) > MAX_FIRST_HEIGHT_DRIFT:
            reasons.append("measured_y1_drift_exceeds_limit")
    else:
        reasons.append("invalid_measured_first_height")

    counts = [g.get("cell_count") for g in ordered]
    r21 = r32 = None
    if all(type(n) is int for n in counts) and counts[0] > counts[1] > counts[2] > 0:
        r21 = (counts[0] / counts[1]) ** (1.0 / DIMENSION)
        r32 = (counts[1] / counts[2]) ** (1.0 / DIMENSION)
        if min(r21, r32) < MIN_RATIO:
            reasons.append("insufficient_refinement_ratio")
    else:
        reasons.append("nonincreasing_cell_count")
    return {"status": "fail" if reasons else "pass", "issues": reasons,
            "r21": r21, "r32": r32, "first_height_cross_grid_drift": drift}


def run_triad(case, out_root, python_exe=sys.executable, *, timeout=300.0):
    """Generate and independently verify all three levels in a new directory."""
    locked = _physics(case)
    code_sha = producer.file_sha256(SCRIPT)
    geometry_text_sha = _source_identity()
    if not _positive(timeout):
        raise ValueError("timeout must be finite and positive")
    executable = shutil.which(os.fspath(python_exe))
    if executable is None:
        raise ValueError("Python executable was not found")
    executable = Path(executable).absolute()
    directory = Path(out_root).absolute()
    directory.mkdir(parents=True, exist_ok=False)
    started = time.monotonic()
    grids = {}
    blocked = False
    for label in LEVELS:
        if blocked:
            grids[label] = {"label": label, "status": "fail", "reason": "previous_level_failed"}
            continue
        grids[label] = _level(case, label, directory, executable, timeout,
                              locked, code_sha, geometry_text_sha)
        blocked = grids[label]["status"] != "pass"
    triad = {
        "schema": SCHEMA, "case": case, "dimension": DIMENSION,
        "gmsh_version": producer.GMSH_VERSION, "mesh_format": "gmsh-msh-4.1",
        "target_heights_m": locked, "first_cell_height_m": locked[0],
        "minimum_refinement_ratio": MIN_RATIO, "maximum_first_height_drift": MAX_FIRST_HEIGHT_DRIFT,
        "refinement_basis": "equal-domain total cell count, N^(-1/3), with fixed wall-normal targets",
        "first_height_definition": "design setpoint; measured normal thickness statistics retained separately",
        "first_height_drift_definition": "cross-grid spread of corresponding measured extrema and means",
        "adapter_code_sha256": code_sha, "geometry_text_sha256": geometry_text_sha,
        "grids": grids, "elapsed_s": time.monotonic() - started,
        **triad_checks(grids, locked),
    }
    am08_run._write_json(directory / MANIFEST, triad)
    return triad


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv and argv[0] == "_worker":
        return _worker(argv[1:])
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--case", choices=CASES, required=True)
    parser.add_argument("--out-root", type=Path, required=True)
    parser.add_argument("--python", default=sys.executable)
    parser.add_argument("--timeout-seconds", type=float, default=300.0)
    args = parser.parse_args(argv)
    try:
        triad = run_triad(args.case, args.out_root, args.python, timeout=args.timeout_seconds)
    except (OSError, ValueError) as exc:
        parser.exit(2, f"am09_gci_triad: {exc}\n")
    print(json.dumps({key: triad[key] for key in ("case", "status", "r21", "r32", "issues")}))
    return 0 if triad["status"] == "pass" else 1


if __name__ == "__main__":
    raise SystemExit(main())
