"""Generate and independently reopen the public MC-CHT bridge in Fluent V221."""

import argparse
from pathlib import Path
import math
import re
import subprocess
import sys
from time import perf_counter

import am11_bridge_verify as runtime
from am11_fluent_airfoil import discover_v221, read_json, require, sha256_file, write_json
from am11_fluent_gates import _NATIVE_ERROR


SCHEMA = "am12-cht-bridge-acceptance/v1"
NUM = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"
OQ_FLOOR = 0.15
OQ_TARGET = 0.20
SKEW_LIMIT = 0.85


def _one(pattern, text, label):
    found = re.findall(pattern, text, re.MULTILINE | re.IGNORECASE)
    require(len(found) == 1, f"Missing or ambiguous native {label}")
    return found[0]


def _text(path):
    return path.read_text(encoding="utf-8", errors="replace")


def _transcript(text):
    exe = _one(r"^Executable Path: (.+)$", text, "installation")
    require(re.search(r"[\\/]v221[\\/].*[\\/]fluent\.exe\s*$", exe, re.I), "Expected Fluent V221")
    require(not _NATIVE_ERROR.search(text) and "Transcript Stop Time:" in text, "Native command or mesh check failed")
    return int(_one(r"^Cortex Process ID:\s*(\d+)\s*$", text, "session ID"))


def _quoted(path):
    return runtime._quoted(path)


def _journal(directory, commands):
    path = directory / "instructions.jou"
    lines = [f"/file/start-transcript {_quoted(directory / 'native.trn')}", *commands, "/exit yes", ""]
    with path.open("x", encoding="ascii", newline="\n") as handle:
        handle.write("\n".join(lines))
    return path


def run_stage(root, name, executable, commands, *, meshing=False):
    directory = root / name
    directory.mkdir()
    journal = _journal(directory, commands)
    # A 7 GiB launch floor for this small fixture retains the existing active
    # floors, serial slot, owned Job, 5-second guard and loopback settings.
    previous = runtime.START["available"]
    runtime.START["available"] = 7 * runtime.GIB
    try:
        receipt = runtime.run_native(executable, directory, journal, meshing=meshing)
    finally:
        runtime.START["available"] = previous
    text = _text(directory / "native.trn")
    pids = {item["pid"] for item in receipt["observed"]} | {receipt["root"]["pid"]}
    require(_transcript(text) in pids, "Native transcript is outside the owned Job")
    return text, runtime._public_job(receipt), pids


def _paths(text, mesh, *, meshing=False):
    command = "read-mesh" if meshing else "read-case"
    wanted = mesh.resolve()
    echo = _one(rf'^> /file/{command} "([^"]+)"', text, "requested input")
    actual = _one(r'\bReading(?: from [^"\n]*)?\s*"([^"]+)"', text, "actual input")
    require(Path(echo).resolve() == Path(actual).resolve() == wanted, "Native input identity path differs")


def _written(text, output):
    actual = _one(r'\bWriting(?: to [^"\n]*)?\s*"([^"]+)"', text, "saved artifact")
    require(Path(actual).resolve() == output.resolve() and output.is_file(), "Native save not witnessed")


def _metric(label, text):
    value = float(_one(rf"^\s*{label}\s*[:=]\s*({NUM})\b", text, label))
    require(math.isfinite(value), f"Nonfinite native {label}")
    return value


def _zones(text):
    data = re.findall(r"^\s*(\d+)\s+(\S+)\s+(\S+)\s+(?:[^\n]*?\s+)?(cell|face)\s*$",
                      text, re.MULTILINE)
    rows = {name: {"native_id": int(tag), "type": role, "entity": entity}
            for tag, name, role, entity in data}
    require(data and len(rows) == len(data), "Invalid native zone listing")
    return rows


def _translation_rows(text):
    pattern = (rf"Periodic zone\s+(\d+):\s+x-translation:\s*min \(m\) = ({NUM}), max \(m\) = ({NUM})"
               rf"\s+y-translation:\s*min \(m\) = ({NUM}), max \(m\) = ({NUM})"
               rf"\s+z-translation:\s*min \(m\) = ({NUM}), max \(m\) = ({NUM})")
    return {int(tag): [[float(lo), float(hi)] for lo, hi in zip(vals[::2], vals[1::2])]
            for tag, *vals in re.findall(pattern, text)}


def inspect_solver(text, source, plan):
    _transcript(text)
    _paths(text, source)
    check = _one(r"^> /mesh/check\s*\n([\s\S]*?)(?=^> /mesh/quality)", text, "mesh/check transcript")
    require("Checking face handedness." in check and "Checking periodic boundaries." in check
            and re.search(r"(?m)^Done\.\s*$", check),
            "No completed mesh/check")
    zones = _zones(text)
    cell_roles = {name: zone["type"] for name, zone in zones.items() if zone["entity"] == "cell"}
    require(cell_roles == {d["name"]: d["kind"] for d in plan["domains"]}, "Wrong native domain names or roles")
    walls = {}
    for name, conf in plan["interfaces"].items():
        if not conf["conformal"]:
            continue
        names = (name, name + "-shadow")
        require(all(zones.get(n, {}).get("type") == "wall" for n in names), f"Missing native wall pair: {name}")
        walls[name] = {"wall": names[0], "wall_shadow": names[1]}
    translations = _translation_rows(text)
    periodic = {}
    for name, pair in plan["periodic_pairs"].items():
        zone = zones[pair["source_boundary"]]
        require(zone["type"] == "periodic" and zone["native_id"] in translations, "Native periodic translation missing")
        observed = translations[zone["native_id"]]
        vector = pair["transform"]["vector_m"]
        require(all(math.isclose(value, expected, rel_tol=5e-7, abs_tol=1e-12)
                    for bounds, expected in zip(observed, vector) for value in bounds),
                "Native periodic translation changed")
        periodic[name] = {"primary_zone": pair["source_boundary"], "translation_bounds_m": observed}
    require(set(translations) == {zones[pair["source_boundary"]]["native_id"] for pair in plan["periodic_pairs"].values()},
            "Unexpected native periodic zones")
    return {
        "version": "2022 R1", "mesh_check_completed": True, "domain_types": cell_roles,
        "wall_pairs": walls, "periodic": periodic,
        "minimum_orthogonal_quality": _metric("Minimum Orthogonal Quality", text),
        "maximum_aspect_ratio": _metric("Maximum Aspect Ratio", text),
        "minimum_volume_m3": _metric(r"minimum volume \(m3\)", text),
        "total_volume_m3": _metric(r"total volume \(m3\)", text),
    }


def inspect_meshing(text, source, output, names):
    _transcript(text)
    _paths(text, source, meshing=True)
    _written(text, output)
    require("/report/quality-method orthogonal-quality" in text and "/report/quality-method skewness volume" in text,
            "Missing native volume quality method")
    oq = {}
    def statistics(scope):
        vals = _one(r"^> /report/cell-quality-limits " + re.escape(scope) +
                    rf" \(\)\s*quality limits \(min max ave\) = \(({NUM}) ({NUM}) ({NUM})\)",
                    text, "cell-quality limits")
        lo, hi, mean = map(float, vals)
        require(0 <= lo <= mean <= hi <= 1, "Native quality limits invalid")
        return lo, hi
    for name in names:
        oq[name], _ = statistics(name)
    _, skew = statistics(" ".join(names))
    return {"maximum_volume_skewness": skew, "minimum_orthogonal_quality_by_domain": oq,
            "basis": "Independent V221 Meshing read of the Solver-saved case before mesh-only serialization."}


def solver_commands(mesh, output=None, *, pairs=(), enable_energy=False):
    commands = [f"/file/read-case {_quoted(mesh)}"]
    for pair in pairs:
        source, target = pair["source_boundary"], pair["target_boundary"]
        require(all(re.fullmatch(r"[A-Za-z0-9_.-]+", name) for name in (source, target)), "Unsafe periodic zone name")
        commands.append(f"/mesh/modify-zones/make-periodic {source} {target} no yes yes")
    if enable_energy:
        commands.append("/define/models/energy? yes no no no yes")
    commands.extend(("/mesh/check-verbosity 2", "/mesh/check", "/mesh/quality",
                     "/define/boundary-conditions/list-zones"))
    if output is not None:
        commands.append(f"/file/write-case {_quoted(output)}")
    return commands


def run(out_root, summary_root, gmsh_python, *, source=None):
    from am12_cht_bridge import convert

    started = perf_counter()
    out_root = out_root.resolve()
    out_root.mkdir(parents=True, exist_ok=False)
    summary_root.mkdir(parents=True, exist_ok=True)
    if source is None:
        source = out_root / "source"
        producer = Path(__file__).with_name("am08_benchmark_producer.py")
        with (summary_root / (out_root.name + "-producer.log")).open("xb") as log:
            subprocess.run([str(gmsh_python), "-B", "-X", "utf8", str(producer), "MC-CHT",
                            "--out-dir", str(source)], stdout=log, stderr=subprocess.STDOUT, timeout=180, check=True)
    manifest_path = source / "producer-manifest.json"
    producer_meta = read_json(manifest_path)
    require(producer_meta["case"] == "MC-CHT", "Expected the public MC-CHT producer manifest")
    source_mesh = source / producer_meta["mesh_file"]
    ascii_mesh = out_root / "cht-bridge.msh"
    case_file, mesh_file = (out_root / name for name in ("cht-bridge.cas.h5", "cht-bridge.msh.h5"))
    plan = producer_meta["cad_plan"]
    jobs = {}
    pids = []
    report = {"schema": SCHEMA, "benchmark": "MC-CHT", "status": "rejected", "native_jobs": jobs}
    conversion = convert(source_mesh, ascii_mesh, plan, expected_sha256=producer_meta["saved_sha256"],
                         manifest_path=out_root / "conversion.json", native_periodic=False)
    report["conversion"] = conversion

    def stage(name, commands, *, meshing=False):
        text, receipt, ids = run_stage(out_root, name, executable, commands, meshing=meshing)
        require(not any(ids & prior for prior in pids), "Native stage process identities overlap")
        pids.append(ids)
        jobs[name] = receipt
        return text

    try:
        executable = discover_v221()
        require(sha256_file(ascii_mesh) == conversion["fluent_sha256"], "Changed ASCII bridge before native import")
        before = stage("solver-import", solver_commands(ascii_mesh, case_file,
                       pairs=plan["periodic_pairs"].values(), enable_energy=True))
        report["solver_import"] = inspect_solver(before, ascii_mesh, plan)
        _written(before, case_file)
        names = [d["name"] for d in plan["domains"]]
        case_digest = sha256_file(case_file)
        commands = [f"/file/read-mesh {_quoted(case_file)}", "/report/quality-method orthogonal-quality",
                    *(f"/report/cell-quality-limits {name} ()" for name in names),
                    "/report/quality-method skewness volume", f"/report/cell-quality-limits {' '.join(names)} ()",
                    f"/file/write-mesh {_quoted(mesh_file)}"]
        report["meshing_quality"] = inspect_meshing(stage("meshing-export", commands, meshing=True),
                                                   case_file, mesh_file, names)
        mesh_digest = sha256_file(mesh_file)
        report["case_sha256"], report["mesh_sha256"] = case_digest, mesh_digest
        report["solver_case_reopen"] = inspect_solver(stage("solver-case-reopen", solver_commands(case_file)),
                                                     case_file, plan)
        report["solver_mesh_reopen"] = inspect_solver(stage("solver-mesh-reopen", solver_commands(mesh_file, enable_energy=True)),
                                                     mesh_file, plan)
        from am12_cht_hdf import inspect_hdf

        report["case_hdf"] = inspect_hdf(case_file, manifest_path, expected_hdf_sha256=case_digest)
        report["mesh_hdf"] = inspect_hdf(mesh_file, manifest_path, expected_hdf_sha256=mesh_digest)
        require(sha256_file(source_mesh) == producer_meta["saved_sha256"]
                and sha256_file(ascii_mesh) == conversion["fluent_sha256"]
                and sha256_file(case_file) == case_digest and sha256_file(mesh_file) == mesh_digest,
                "Changed artifact after native audit")
        values = [report[name] for name in ("solver_import", "solver_case_reopen", "solver_mesh_reopen")]
        quality = report["meshing_quality"]
        report["gates"] = {
            "independent_native_sessions": len(pids) == 4 and all(
                row["remaining_job_members"] == 0 and row["loopback"] == "1" and row["sample_seconds"] == 5
                for row in jobs.values()),
            "solver_positive_volume_and_quality": all(
                row["minimum_volume_m3"] > 0 and row["minimum_orthogonal_quality"] >= OQ_FLOOR for row in values),
            "native_domain_oq": min(quality["minimum_orthogonal_quality_by_domain"].values()) >= OQ_FLOOR,
            "native_volume_skewness": quality["maximum_volume_skewness"] <= SKEW_LIMIT,
            "solver_case_energy_enabled": report["case_hdf"]["case_energy_equation_enabled"] is True,
            "native_volume_matches_hdf": all(math.isclose(
                row["total_volume_m3"], report["case_hdf"]["global_volume_m3"], rel_tol=1e-6)
                for row in values),
            "independent_case_topology_and_layers": report["case_hdf"]["status"] == "pass",
            "independent_mesh_topology_and_layers": report["mesh_hdf"]["status"] == "pass",
        }
        report["preferred_minimum_oq_met"] = min(row["minimum_orthogonal_quality"] for row in values) >= OQ_TARGET
        report["status"] = "accepted" if all(report["gates"].values()) else "limited"
    except (ValueError, OSError, KeyError, RuntimeError, ImportError) as exc:
        report["issue"] = str(exc)
    report["elapsed_s"] = perf_counter() - started
    write_json(summary_root / (out_root.name + "-acceptance.json"), report)
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-root", type=Path, required=True)
    parser.add_argument("--summary-root", type=Path, required=True)
    parser.add_argument("--python", type=Path, default=Path(sys.executable))
    parser.add_argument("--source", type=Path, help="Reuse a separately generated public MC-CHT producer run")
    args = parser.parse_args(argv)
    result = run(args.out_root, args.summary_root, args.python.resolve(strict=True), source=args.source)
    print(result["status"], result.get("issue", ""))
    return 0 if result["status"] == "accepted" else 1


if __name__ == "__main__":
    sys.exit(main())
