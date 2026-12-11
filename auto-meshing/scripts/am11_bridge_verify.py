"""Run the hash-bound AM-11-01 mesh through independent V221 native sessions."""

from dataclasses import asdict
import argparse
import json
import math
import os
from pathlib import Path
import re
import sys
from time import perf_counter

from am05_native import sample
from am05_process import native_slot, run_command
from am11_fluent_airfoil import (
    GIB, _assert_no_native_overlap, discover_v221, read_json, require, sha256_file, write_json,
)
from am11_fluent_gates import _NATIVE_ERROR, _native_zones, parse_meshing_skewness, parse_solver_transcript
from am11_fluent_journal import write_skewness_journal, write_solver_journal


BACKEND = "Ansys Fluent 2022 R1 (V221)"
SOURCE_SHA256 = "760c43bd0e13ea0a7ee67f6a4a17aa4eb495a0f0e0ed729430648319547e189e"
FIRST_HEIGHT_M = 1.8260832231987184e-6
WALLS = ("airfoil_wall", "top_bottom_wall", "side_walls")
BOUNDARY_TYPES = dict.fromkeys(WALLS, "wall") | {"inlet": "velocity-inlet", "outlet": "pressure-outlet"}
BOUNDARY_COUNTS = dict(zip(BOUNDARY_TYPES, (5900, 4338, 2500, 1000, 1000)))
FAMILIES = {"hex": 53150, "prism": 55300}
CELLS = sum(FAMILIES.values())
MIN_OQ = 0.15
HARD_OQ = 0.10
MAX_SKEWNESS = 0.85
GROWTH_RATIO = 1.15
HEIGHTS = tuple(FIRST_HEIGHT_M * GROWTH_RATIO**i for i in range(6))
RELATIVE_TOLERANCE = .05
SAMPLE_SECONDS = 5
START = {"available": 8*GIB, "commit": 16*GIB, "disk": 64*GIB}
ACTIVE = {"available": 4*GIB, "commit": 8*GIB, "disk": 12*GIB}
SAFETY_KEYS = ("independent_reopen", "conversion_sha256_verified", "mesh_identity_verified",
               "resource_guard_verified", "all_jobs_clean")


def _finite(value, lower, upper=None):
    return (type(value) in (int, float) and math.isfinite(value) and value >= lower
            and (upper is None or value <= upper))


def evaluate_bridge_gates(native, hdf, *, mesh_sha256, safety):
    """Apply V221 identity/topology gates and retain limited native outcomes."""
    zones = native.get("face_zones") or {}
    oq, skew = native.get("minimum_orthogonal_quality"), native.get("maximum_skewness")
    minimum, total = native.get("minimum_volume_m3"), native.get("total_volume_m3")
    topology = hdf.get("topology_identity") or {}
    source_volume = topology.get("source_native_volume_m3")
    groups = (hdf.get("wall_sequence_check") or {}).get("groups", {})
    hard = {
        "identity": isinstance(mesh_sha256, str) and bool(re.fullmatch("[a-f0-9]{64}", mesh_sha256))
        and hdf.get("mesh_sha256") == mesh_sha256 and topology.get("status") == "pass",
        "native_clean_reopen": native.get("version") == "2022 R1"
        and native.get("mesh_path_verified") is True and native.get("mesh_check_completed") is True,
        "runtime_safety": all(safety.get(key) is True for key in SAFETY_KEYS),
        "census": native.get("cells") == hdf.get("cell_count") == CELLS
        and hdf.get("cell_families") == FAMILIES,
        "connected_fluid": native.get("cell_zones") == hdf.get("fluid_components") == 1,
        "boundaries": hdf.get("boundary_faces") == BOUNDARY_COUNTS and all(
            zones.get(name, {}).get("type") == kind for name, kind in BOUNDARY_TYPES.items()),
        "native_positive_volume": _finite(minimum, 0) and minimum > 0 and _finite(total, minimum),
        # V221 prints total volume with only seven significant digits in the transcript.
        "native_volume_matches_source": _finite(source_volume, 0) and source_volume > 0
        and _finite(total, 0) and math.isclose(total, source_volume, rel_tol=1e-6),
        "native_aspect_ratio": _finite(native.get("maximum_aspect_ratio"), 1),
        "hard_orthogonal_quality": _finite(oq, HARD_OQ, 1),
    }
    enhanced = {
        "phase_orthogonal_quality": _finite(oq, MIN_OQ, 1),
        "phase_max_skewness": _finite(skew, 0, MAX_SKEWNESS),
        "strict_six_layer_coverage": hdf.get("status") == "pass" and all(
            groups.get(wall, {}).get("faces") == groups.get(wall, {}).get("verified_full_stack_faces")
            == BOUNDARY_COUNTS[wall] and groups[wall].get("unknown_faces") == 0
            and groups[wall].get("violated_faces") == 0 for wall in WALLS),
    }
    failures = [key for key, value in hard.items() if not value]
    limitations = [key for key, value in enhanced.items() if not value]
    return {"status": "rejected" if failures else "limited" if limitations else "accepted",
            "hard_gates": hard, "enhanced_gates": enhanced, "hard_failures": failures,
            "phase_limitations": limitations,
            "thresholds": {"hard_oq": HARD_OQ, "minimum_oq": MIN_OQ, "maximum_skewness": MAX_SKEWNESS,
                           "relative_layer_tolerance": RELATIVE_TOLERANCE}}


def _quoted(path):
    value = Path(path).resolve().as_posix()
    require(all(char not in value for char in ('"', "\n", "\r")), "Invalid journal filename")
    return f'"{value}"'


def write_import_journal(directory, ascii_mesh, native_mesh):
    """Import the ASCII mesh into Solver and persist native mesh bytes."""
    destination = directory / "import.jou"
    text = (
        f"/file/start-transcript {_quoted(directory / 'import.trn')}\n"
        f"/file/read-case {_quoted(ascii_mesh)}\n"
        "/mesh/check\n/mesh/check-verbosity 2\n/mesh/quality\n"
        "/define/boundary-conditions/list-zones\n"
        f"/file/write-case {_quoted(native_mesh)}\n/exit yes\n"
    )
    with destination.open("x", encoding="utf8", newline="\n") as stream:
        stream.write(text)
    return destination


def inspect_import(text, ascii_mesh, native_case):
    """Verify V221 Solver's separate ASCII read and native case write results."""
    blocks = re.split(r"(?m)^> /", text)
    expected = ("file/read-case", "mesh/check", "mesh/check-verbosity", "mesh/quality",
                "define/boundary-conditions/list-zones", "file/write-case", "exit")
    require(tuple(block.split()[0] for block in blocks[1:]) == expected, "Unexpected import command sequence")
    require(re.search(r"(?im)^Executable Path:.*[\\/]v221[\\/].*[\\/]fluent\.exe\b", blocks[0])
            and not _NATIVE_ERROR.search(text) and "Transcript Stop Time:" in blocks[-1],
            "Incomplete or erroneous native Solver import")
    read, check, _, quality, zones, save, _ = blocks[1:]
    received = re.findall(r'(?im)^Reading "([^"]+)"', read)
    written = re.findall(r'(?im)^Writing to [^"\n]*"([^"]+)"', save)
    counts = re.findall(r"(?m)^\s*(\d+)\s+cells,\s+1 zone\s+\.\.\.", save)
    require(len(received) == len(written) == 1 and Path(received[0]).resolve() == ascii_mesh.resolve()
            and Path(written[0]).resolve() == native_case.resolve() and counts == [str(CELLS)],
            "Solver import or save path/census does not match the bridge")
    require(re.search(r"Checking mesh\.*\s*Done\.", check) and re.search(
        r"Minimum Orthogonal Quality\s*=\s*[0-9.]+[eE][+-]?\d+", quality),
        "Missing completed import mesh check or orthogonal quality")
    types = _native_zones(zones)
    require(all(types.get(name, {}).get("type") == kind for name, kind in BOUNDARY_TYPES.items()),
            "Solver import boundary types changed")
    return {"mesh_check_completed": True, "cells": CELLS, "face_zones": types,
            "native_case_sha256": sha256_file(native_case)}


def write_mesh_export_journal(directory, native_case, mesh):
    """Write a mesh-only file from the Solver case in V221 Meshing mode."""
    destination = directory / "export.jou"
    text = (f"/file/start-transcript {_quoted(directory / 'export.trn')}\n"
            f"/file/read-mesh {_quoted(native_case)}\n"
            f"/file/write-mesh {_quoted(mesh)}\n/exit yes\n")
    with destination.open("x", encoding="utf8", newline="\n") as stream:
        stream.write(text)
    return destination


def inspect_mesh_export(text, native_case, mesh):
    """Bind the mesh-only write to the native Solver case and its full census."""
    require(re.search(r"(?im)^Executable Path:.*[\\/]v221[\\/].*[\\/]fluent\.exe\b", text)
            and not _NATIVE_ERROR.search(text), "Unexpected V221 native mesh export diagnostic")
    chunks = re.split(r"(?m)^> /", text)
    require(len(chunks) == 4 and chunks[-1].startswith("exit yes\n")
            and "Transcript Stop Time:" in chunks[-1], "Incomplete V221 mesh export transcript")
    read, write = chunks[1:3]
    paths = (re.findall(r'(?m)^file/read-mesh "([^"]+)"[^\n]*\n', read),
             re.findall(r'(?m)^Reading "([^"]+)"', read),
             re.findall(r'(?m)^file/write-mesh "([^"]+)"\s*Writing "([^"]+)"', write))
    require(all(len(items) == 1 for items in paths) and all(
        Path(value).resolve() == wanted.resolve() for value, wanted in zip(
            (paths[0][0], paths[1][0], *paths[2][0]), (native_case, native_case, mesh, mesh))),
        "Native Meshing export did not read/write the expected files")
    for name, count in (("nodes", 87720), ("faces", 305069), ("cells", CELLS)):
        require(re.findall(rf"(?m)^{name}:\s*(\d+)\s*$", read) == [str(count)],
                f"Native Meshing export changed the {name} census")
    require(re.search(r"(?m)^writing 6 face zones\s*$", write)
            and re.search(r"(?m)^writing 1 cell zones\s*$", write)
            and write.strip().endswith("done."), "Native Meshing export did not complete")
    return {"writer": "Fluent V221 Meshing", "mesh_sha256": sha256_file(mesh),
            "source_case_sha256": sha256_file(native_case),
            "mesh_only_export": True, "case_solution_settings_carried_over": False}


def _resource_snapshot(directory, samples, elapsed):
    reading = sample(directory)
    row = {"elapsed_s": round(elapsed, 3), **reading}
    samples.append(row)
    with (directory / "resource-samples.jsonl").open("a", encoding="utf8") as stream:
        stream.write(json.dumps(row) + "\n")
    return reading


def run_native(executable, directory, journal, *, meshing=False, timeout=240):
    """Serial one-worker Fluent stage with the frozen Windows Job manager."""
    directory = directory.resolve(strict=True)
    require(journal.resolve(strict=True).parent == directory, "Expected a stage-local journal")
    temporary = directory / "temp"
    temporary.mkdir()
    env = dict(os.environ, ANSYSCL_BIND_TO_LOOPBACK="1", TEMP=str(temporary), TMP=str(temporary),
               TMPDIR=str(temporary), PYTHONDONTWRITEBYTECODE="1")
    command = [str(executable), "3ddp", *(["-meshing"] if meshing else []), "-g", "-t1", "-i", journal.name]
    samples = []

    def monitor(elapsed, _members):
        if elapsed < samples[-1]["elapsed_s"] + SAMPLE_SECONDS:
            return None
        reading = _resource_snapshot(directory, samples, elapsed)
        return next((f"resource_guard_{key}" for key, floor in ACTIVE.items() if reading[key] < floor), None)

    with native_slot():
        _assert_no_native_overlap()
        preflight = _resource_snapshot(directory, samples, 0)
        require(all(preflight[key] >= floor for key, floor in START.items()), f"Native preflight below floors: {preflight}")
        write_json(directory / "invocation.json", {"argv": command, "journal_sha256": sha256_file(journal),
                                                   "loopback": "1", "worker_threads": 1, "timeout_s": timeout})
        with (directory / "native-console.log").open("xb") as stream:
            job = run_command(command, cwd=directory, env=env, stdout=stream, stderr=stream,
                              timeout_s=timeout, monitor=monitor)
        _resource_snapshot(directory, samples, job.elapsed_s)
        receipt = asdict(job) | {"loopback": "1", "sample_seconds": SAMPLE_SECONDS, "sample_count": len(samples),
                                "minimum_resources": {key:min(row[key] for row in samples) for key in START},
                                "worker_threads": 1,
                                "remaining_job_members": 0 if job.cleanup_verified and job.root else None}
        write_json(directory / "job-cleanup.json", receipt)
        require(receipt["remaining_job_members"] == 0, "Windows Job member census did not reach zero")
        _assert_no_native_overlap()
    require(job.status == "completed" and job.returncode == 0, f"Fluent stage failed: {job.status}/{job.reason}")
    return receipt


def transcript(directory, name):
    return (directory / name).read_text(encoding="utf8", errors="replace")


def _independent(solver, job):
    pids = [{row["pid"] for row in receipt["observed"]} | {receipt["root"]["pid"]} for receipt in job]
    return (solver["cortex_pid"] in pids[2] and all(
        not left & right for index, left in enumerate(pids) for right in pids[index+1:]))


def _public_job(receipt):
    keys = ("status", "elapsed_s", "loopback", "worker_threads", "sample_seconds", "sample_count",
            "minimum_resources", "cleanup_verified", "remaining_job_members")
    return {key: receipt[key] for key in keys}


def inspect_saved_bridge(source, out_root, *, expected_mesh_sha256):
    """Recheck completed native artifacts without launching a licensed process."""
    from am11_bridge_hdf import inspect_bridge_hdf

    ascii_mesh, final_mesh = (out_root / name for name in ("bridge-ascii.msh", "bridge-final.msh.h5"))
    native_case = out_root / "bridge-intermediate.cas.h5"
    importing, exporting, reopening, skewing = [out_root / name for name in (
        "solver-import", "meshing-export", "solver-reopen", "meshing-skewness")]
    conversion = read_json(out_root / "conversion.json")
    require(conversion["status"] == "pass" and conversion["topology_audit"]["status"] == "pass"
            and conversion["source_sha256"] == SOURCE_SHA256 and conversion["cell_count"] == CELLS
            and conversion["fluent_sha256"] == conversion["topology_audit"]["mesh_sha256"],
            "Saved conversion receipt does not match the approved source")
    imported = inspect_import(transcript(importing, "import.trn"), ascii_mesh, native_case)
    exported = inspect_mesh_export(transcript(exporting, "export.trn"), native_case, final_mesh)
    require(exported["mesh_sha256"] == expected_mesh_sha256, "Native mesh identity drift")
    native = parse_solver_transcript(transcript(reopening, "reopen.trn"), final_mesh)
    native["maximum_skewness"] = parse_meshing_skewness(transcript(skewing, "skew.trn"), final_mesh, CELLS)
    native["maximum_skewness_source"] = "V221 Meshing native fluid volume skewness on saved HDF5"
    jobs = tuple(read_json(folder / "job-cleanup.json") for folder in (importing, exporting, reopening, skewing))
    require(all(row["status"] == "completed" and row["returncode"] == 0 for row in jobs),
            "Missing successful native stage")
    safety = {
        "independent_reopen": _independent(native, jobs),
        "conversion_sha256_verified": sha256_file(ascii_mesh) == conversion["fluent_sha256"]
        and sha256_file(source) == SOURCE_SHA256,
        "mesh_identity_verified": sha256_file(final_mesh) == expected_mesh_sha256,
        "resource_guard_verified": all(row["sample_count"] >= 2 and row["sample_seconds"] == SAMPLE_SECONDS
                                       and row["loopback"] == "1" for row in jobs),
        "all_jobs_clean": all(row["remaining_job_members"] == 0 and row["cleanup_verified"] for row in jobs),
    }
    native.pop("cortex_pid")
    hdf = inspect_bridge_hdf(final_mesh, source, HEIGHTS, expected_source_sha256=SOURCE_SHA256,
                             expected_hdf_sha256=expected_mesh_sha256)
    verdict = evaluate_bridge_gates(native, hdf, mesh_sha256=expected_mesh_sha256, safety=safety)
    job_names = ("solver_import", "meshing_mesh_only_export", "solver_reopen", "meshing_skewness")
    return {
        "schema": "am11-03-gmsh-to-fluent-airfoil/v1", "backend": BACKEND, "status": verdict["status"],
        "source_mesh_sha256": SOURCE_SHA256, "conversion": conversion, "solver_import": imported,
        "meshing_mesh_only_export": exported, "solver_reopen": native, "final_hdf5_sha256": expected_mesh_sha256,
        "hdf_inspection": hdf, "gates": verdict, "safety": safety,
        "native_jobs": dict(zip(job_names, map(_public_job, jobs))),
        "requested_layers": {"number_of_layers": 6, "growth_ratio": GROWTH_RATIO,
                             "first_height_m": FIRST_HEIGHT_M, "target_heights_m": HEIGHTS,
                             "relative_tolerance": RELATIVE_TOLERANCE},
        "native_elapsed_s": sum(row["elapsed_s"] for row in jobs),
    }


def run_bridge(source, out_root, summary_root):
    """Convert the frozen NACA source, save natively, reopen and independently audit."""
    from am11_gmsh_to_fluent import convert

    started = perf_counter()
    source = source.resolve(strict=True)
    out_root = out_root.resolve()
    summary_root.mkdir(parents=True, exist_ok=True)
    out_root.mkdir(parents=True, exist_ok=False)
    ascii_mesh = out_root / "bridge-ascii.msh"
    final_mesh = out_root / "bridge-final.msh.h5"
    native_case = out_root / "bridge-intermediate.cas.h5"
    result = {"schema": "am11-03-gmsh-to-fluent-airfoil/v1", "status": "rejected",
              "backend": BACKEND, "source_mesh_sha256": SOURCE_SHA256}
    try:
        conversion = convert(source, ascii_mesh, expected_sha256=SOURCE_SHA256,
                             manifest_path=out_root / "conversion.json")
        result["conversion"] = conversion
        require(conversion["cell_count"] == CELLS, "Unexpected AM-11-01 source cell count")
        require(sha256_file(ascii_mesh) == conversion["fluent_sha256"], "ASCII conversion identity mismatch")
        executable = discover_v221()
        locations = [out_root / name for name in ("solver-import", "meshing-export", "solver-reopen",
                                                  "meshing-skewness")]
        importing, exporting, reopening, skewing = locations
        importing.mkdir()
        import_job = run_native(executable, importing, write_import_journal(importing, ascii_mesh, native_case))
        result["native_jobs"] = {"solver_import": _public_job(import_job)}
        result["solver_import"] = inspect_import(transcript(importing, "import.trn"), ascii_mesh, native_case)
        require(sha256_file(ascii_mesh) == conversion["fluent_sha256"], "ASCII bytes changed during import")
        exporting.mkdir()
        export_job = run_native(executable, exporting, write_mesh_export_journal(exporting, native_case, final_mesh),
                                meshing=True)
        result["native_jobs"]["meshing_mesh_only_export"] = _public_job(export_job)
        require(final_mesh.is_file() and sha256_file(native_case) == result["solver_import"]["native_case_sha256"],
                "Meshing did not produce the native file or changed the intermediate case")
        result["meshing_mesh_only_export"] = inspect_mesh_export(
            transcript(exporting, "export.trn"), native_case, final_mesh)
        identity = result["meshing_mesh_only_export"]["mesh_sha256"]
        result["final_hdf5_sha256"] = identity
        reopening.mkdir()
        reopen_job = run_native(executable, reopening, write_solver_journal(reopening, final_mesh))
        result["native_jobs"]["solver_reopen"] = _public_job(reopen_job)
        parse_solver_transcript(transcript(reopening, "reopen.trn"), final_mesh)
        skewing.mkdir()
        skew_job = run_native(executable, skewing, write_skewness_journal(skewing, final_mesh), meshing=True)
        result["native_jobs"]["meshing_skewness"] = _public_job(skew_job)
        result.update(inspect_saved_bridge(source, out_root, expected_mesh_sha256=identity))
    except (ValueError, OSError, RuntimeError, KeyError, ImportError) as exc:
        result["issue"] = str(exc)
    result["elapsed_s"] = perf_counter() - started
    write_json(summary_root / (out_root.name + "-bridge-result.json"), result)
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--out-root", type=Path, required=True)
    parser.add_argument("--summary-root", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        result = run_bridge(args.source, args.out_root, args.summary_root)
    except (OSError, ValueError, RuntimeError) as exc:
        parser.exit(2, f"{exc}\n")
    print(result["status"], result.get("issue", ""))
    return int(result["status"] == "rejected")


if __name__ == "__main__":
    sys.exit(main())
