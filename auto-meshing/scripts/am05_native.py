"""V221 execution and independent-evidence adapters for the AM-05 coordinator."""

import ctypes
import json
from dataclasses import asdict
import os
from pathlib import Path
import shutil
import sys
import time

import psutil

from am05_engine import publish, read_json
from am05_process import run_command
from am05_runtime import GateError, identity, require, verify


GIB = 2**30
RUN_TIMEOUT_S = 1800
PRE_DISK = 12 * GIB
ACTIVE_DISK = 4 * GIB
PINNED_AM0404 = "c804baacd459db510f2939a78c7bbe851ef8c96fd80894568b4c78375e1cc8be"
WALLS = {"wall_ymin", "wall_ymax", "wall_zmin", "wall_zmax"}
RECT_GATES = {
    "AM03": {"structure", "walls", "hexahedra", "cell_count", "total_volume",
             "raw_orthogonal_quality", "final_orthogonal_quality", "exact_shell_paths"},
    "B2": {"raw_cell_count", "raw_volume", "raw_quality", "final_cell_count", "final_volume",
           "final_quality", "full_native_checks", "native_zones", "cap_linkage",
           "clean_save_and_reopen"},
}


class PerformanceInformation(ctypes.Structure):
    _fields_ = [("cb", ctypes.c_ulong)] + [
        (field, ctypes.c_size_t) for field in (
            "commit_total", "commit_limit", "commit_peak", "physical_total",
            "physical_available", "system_cache", "kernel_total", "kernel_paged",
            "kernel_nonpaged", "page_size",
        )
    ] + [(field, ctypes.c_ulong) for field in ("handles", "processes", "threads")]


def sample(root):
    counters = PerformanceInformation()
    counters.cb = ctypes.sizeof(counters)
    read = ctypes.WinDLL("psapi", use_last_error=True).GetPerformanceInfo
    read.argtypes = [ctypes.POINTER(PerformanceInformation), ctypes.c_ulong]
    read.restype = ctypes.c_int
    if not read(ctypes.byref(counters), counters.cb):
        raise ctypes.WinError(ctypes.get_last_error())
    require(counters.page_size > 0 and counters.commit_limit >= counters.commit_total,
            "resources", "Invalid Windows commit counters")
    return {
        "available": psutil.virtual_memory().available,
        "commit": (counters.commit_limit - counters.commit_total) * counters.page_size,
        "disk": shutil.disk_usage(root).free,
    }


def sufficient(reading):
    return reading["available"] >= 6 * GIB and reading["commit"] >= 6 * GIB \
        and reading["disk"] >= PRE_DISK


def protected(repo):
    actual = identity(repo / "runs/am04-complex-20261130/AM04-04-acceptance.json")
    require(actual["sha256"] == PINNED_AM0404, "baseline", "Historical acceptance changed")
    return actual


def local_paths(repo):
    """Discover the validated local installation and SSD from pinned runtime evidence."""
    accepted = read_json(verify(protected(repo)))
    frozen = next(row for row in accepted["individual_cases"] if row["case"] == "F03")
    report = read_json(verify(frozen["receipt"]))
    programs = {}
    for ref in report["stage_evidence"]:
        path = Path(ref["path"])
        if path.name != "invocation.json":
            continue
        argv = read_json(verify(ref))["argv"]
        for flag in ("--fluent", "--spaceclaim"):
            if flag in argv:
                name = flag.removeprefix("--")
                executable = Path(argv[argv.index(flag) + 1])
                if name in programs:
                    require(programs[name] == executable, "runtime", "Multiple validated installations")
                programs[name] = executable
    require(set(programs) == {"fluent", "spaceclaim"}
            and all(path.is_absolute() for path in programs.values()),
            "runtime", "Unable to resolve pinned native executables")
    return {**programs, "ssd_home": Path(frozen["mesh"]["path"]).parents[2]}


def configuration(repo):
    locations = local_paths(repo)
    source = repo / "auto-meshing/scripts"
    code = sorted(source.glob("am05_*.py"))
    return {
        "backend": "Fluent V221 / SpaceClaim V21",
        "protection": protected(repo),
        "engine": [identity(p) for p in code],
        "python": identity(sys.executable),
        "fluent": identity(locations["fluent"]),
        "spaceclaim": identity(locations["spaceclaim"]),
        "resources": {"start_ram_bytes": 6 * GIB, "start_commit_bytes": 6 * GIB,
                      "start_disk_bytes": PRE_DISK, "run_disk_floor_bytes": ACTIVE_DISK,
                      "sample_seconds": 5, "stage_timeout_seconds": RUN_TIMEOUT_S},
    }


class NativeRunner:
    """One attempt's owned native commands, each with an exclusive receipt."""

    def __init__(self, repo, attempt, *, deadline=None, abort_label=None):
        self.repo = repo
        self.attempt = attempt
        self.deadline = deadline
        self.abort_label = abort_label
        locations = local_paths(repo)
        self.native_images = {locations["fluent"], locations["spaceclaim"]}
        self.logs = attempt.path / "commands"
        self.logs.mkdir(exist_ok=False)
        self.index = 0

    def __call__(self, label, argv, expected_exit=0, ssd_override=None):
        require(self.deadline is None or time.monotonic() < self.deadline, "budget_exhausted",
                "Batch budget reached before starting another stage")
        actual = list(map(str, argv))
        require(len(actual) >= 2 and Path(actual[0]).resolve() == Path(sys.executable).resolve(),
                "runtime", "Stage interpreter differs from pinned Python")
        script_index = next((i for i, arg in enumerate(actual[1:], 1)
                             if Path(arg).suffix.lower() == ".py"), None)
        require(script_index is not None, "runtime", "Stage does not name an explicit script")
        script = Path(actual[script_index]).resolve(strict=True)
        require(script.is_relative_to(self.repo), "runtime", "Stage outside verified repository")
        code = identity(script)
        launcher = self.repo / "auto-meshing/scripts/am05_legacy_entry.py"
        command = [*actual[:script_index], str(launcher), *actual[script_index:]]
        folder = self.logs / f"{self.index:03d}-{label}"
        folder.mkdir(exist_ok=False)
        self.index += 1
        temp = folder / "temp"
        temp.mkdir()
        env = dict(os.environ, TEMP=str(temp), TMP=str(temp), TMPDIR=str(temp),
                   PYTHONPATH=str(self.repo / "runs/deps"), PYTHONDONTWRITEBYTECODE="1")
        env.pop("AM05_STAGE_SSD", None)
        if ssd_override is not None:
            owner = Path(ssd_override).resolve(strict=True)
            require(owner == self.attempt.path, "runtime", "Unexpected private SSD override")
            env["AM05_STAGE_SSD"] = str(owner)

        readings = []
        low = dict(available=0, commit=0)
        abort_witness = None
        samples = folder / "resource-samples.jsonl"

        def record(elapsed_s):
            reading = sample(self.attempt.path)
            entry = {"elapsed_s": round(elapsed_s, 3), **reading}
            readings.append(entry)
            with samples.open("a", encoding="utf-8") as stream:
                stream.write(json.dumps(entry, sort_keys=True) + "\n")
                stream.flush()
            return reading

        reading = record(0)
        if not sufficient(reading):
            raise GateError("resource_wait", f"Native preflight below threshold: {reading}")

        def monitor(elapsed_s, members):
            nonlocal abort_witness
            if label == self.abort_label:
                for member in members:
                    try:
                        process = psutil.Process(member.pid)
                        image = Path(process.exe())
                        clock_100ns = round(process.create_time() * 10_000_000) + 116444736000000000
                    except (psutil.NoSuchProcess, psutil.AccessDenied):
                        continue
                    if image in self.native_images and abs(
                            clock_100ns - member.creation_time_100ns) < 10_000:
                        abort_witness = {**asdict(member), "image": str(image), "elapsed_s": elapsed_s}
                        return "controlled_test_abort"
            if elapsed_s < readings[-1]["elapsed_s"] + 5:
                return None
            reading = record(elapsed_s)
            if reading["disk"] < ACTIVE_DISK:
                return "low_disk"
            for field in low:
                low[field] = low[field] + 1 if reading[field] < 2.5 * GIB else 0
                if reading[field] < GIB or low[field] >= 2:
                    return f"low_{field}"
            return None

        deadline_timeout = RUN_TIMEOUT_S if self.deadline is None else self.deadline - time.monotonic()
        require(deadline_timeout > 0, "budget_exhausted", "Budget elapsed during stage preflight")
        log = folder / "native.log"
        invocation = folder / "invocation.json"
        publish(invocation, {
            "schema": "am05-native-invocation/v1", "stage": label, "attempt": self.attempt.id,
            "binding_sha256": self.attempt.binding, "argv": command, "source": code,
            "temp": str(temp), "timeout_s": min(RUN_TIMEOUT_S, deadline_timeout),
        })
        with log.open("xb") as stream:
            result = run_command(
                command, cwd=self.repo, env=env, stdout=stream, stderr=stream,
                timeout_s=min(RUN_TIMEOUT_S, deadline_timeout), monitor=monitor,
            )
        captured = identity(log) if log.stat().st_size else None
        receipt = folder / "receipt.json"
        publish(receipt, {
            "schema": "am05-native-command/v1", "stage": label, "attempt": self.attempt.id,
            "binding_sha256": self.attempt.binding, "argv": command, "requested_argv": actual,
            "invocation": identity(invocation), "stdout": captured, "stderr": captured,
            "resources": readings, "resource_log": identity(samples),
            "controlled_abort_witness": abort_witness,
            "source_unchanged": identity(script) == code, **asdict(result),
        })
        require(result.cleanup_verified, "unsafe_cleanup", f"Job cleanup not verified: {receipt}")
        require(identity(script) == code, "evidence", f"Stage source changed: {script}")
        if result.status == "timed_out" and deadline_timeout <= RUN_TIMEOUT_S:
            raise GateError("budget_exhausted", f"Batch budget reached in stage {label}: {receipt}")
        require(result.status == ("completed" if expected_exit == 0 else "process_failed")
                and result.returncode == expected_exit,
                result.status, f"{label}: {result.status} ({result.reason}); evidence {receipt}")
        return identity(receipt)


def rect_baseline(repo):
    authority = read_json(verify(protected(repo)))
    audit = read_json(verify(authority["prior_baseline_identity"]))
    inventory, _, lock = audit["rectangular"]["inventories"]
    manifest = {Path(ref["path"]): ref for ref in read_json(verify(inventory))["files"]}
    verify(lock)
    return authority, manifest, lock


def rect_archives(repo, case):
    base = repo / "runs/am04-size-variation-20261126"
    authority, manifest, lock = rect_baseline(repo)
    if case == "AM03":
        receipt = next(x["receipt"] for x in authority["native_regressions"] if x["case"] == case)
        recent = read_json(verify(receipt))
        run_ref = next(ref for ref in recent["evidence"] if Path(ref["path"]).name == "result.json")
        run = read_json(verify(run_ref))
        cad = identity(verify({**run["cad"], "path": str(Path(run["cad"]["path"]))}))
        return {"source": [cad], "contract": [lock]}
    catalog = repo / "docs/evidence/rectangular-size-adaptation-2026-11-29.json"
    entry = next(x for x in read_json(verify(manifest[catalog]))["cases"] if x["case"] == case)
    report_suffix = ("cases", case, entry["run"], "result.json")
    reports = [ref for path, ref in manifest.items() if path.parts[-4:] == report_suffix]
    require(len(reports) == 1, "baseline", f"Expected one frozen B2 result for {case}")
    old = read_json(verify(reports[0]))
    parameter = old["parameter_contract"]
    require(manifest[Path(parameter["path"])] == parameter, "baseline", "B2 parameter identity mismatch")
    verify(parameter)
    cad_dir = base / "cases" / case / "cad"
    cads = sorted(cad_dir.glob("*.scdoc"))
    require(len(cads) == 1, "input_contract", f"Expected one fixed CAD for {case}")
    verify(manifest[cads[0]])
    return {"source": [manifest[cads[0]]], "contract": [lock, parameter]}


def rectangular(repo, attempt, runner):
    """Run the original qualified rectangular workflow in an isolated attempt."""
    case = attempt.task["case"]
    options = rect_archives(repo, case)
    code = repo / "auto-meshing/scripts"
    root = attempt.path / "rect"
    fluent = local_paths(repo)["fluent"]
    python = [sys.executable, "-B", "-u", "-X", "utf8"]
    if case == "AM03":
        cad = options["source"][0]
        args = [code / "run_v221_native_affine_benchmark.py", "--cad", cad["path"],
                "--cad-sha256", cad["sha256"]]
    else:
        lock, parameter = options["contract"]
        args = [code / "am04_run.py", "mesh", "--cad-dir", Path(options["source"][0]["path"]).parent,
                "--baseline-lock", lock["path"], "--strategy", "B2",
                "--parameter-contract", parameter["path"]]
    native = runner("generate-rect", [*python, *args, "--fluent", fluent, "--run-dir", root])
    result_ref = identity(root / "result.json", inside=attempt.path)
    report = read_json(verify(result_ref, inside=attempt.path))
    require(report["status"] == "passed", "engineering", "Frozen rectangular verdict failed")
    gates = report["gates" if case == "AM03" else "native_gates"]
    require(set(gates) == RECT_GATES["AM03" if case == "AM03" else "B2"]
            and all(value is True for value in gates.values()),
            "engineering", "A required rectangular gate failed")
    walls = report["strict_wall_statuses"]
    require(set(walls) == WALLS and all(
        r["satisfied"] > 0 and r["violated"] == r["unknown"] == 0 for r in walls.values()
    ), "layers", "Rectangular strict wall census failed")
    mesh = identity(root / "mesh/final.msh.h5", inside=attempt.path)
    require(mesh["sha256"] == report["final"]["sha256"]
            and Path(report["final"]["path"]).resolve() == Path(mesh["path"]),
            "evidence", "Frozen report does not bind the current mesh")
    solver = identity(root / "mesh/solver-si-evidence.json", inside=attempt.path)
    observation = read_json(verify(solver, inside=attempt.path))
    require(Path(observation["mesh_path"]).resolve() == Path(mesh["path"])
            and observation["mesh_sha256_before_reopen"] == mesh["sha256"]
            == observation["mesh_sha256_after_reopen"],
            "reopen", "New Solver record does not bind the saved mesh")
    require(observation["coordinate_unit"] == "m" and observation["coordinate_scale"] == 1,
            "reopen", "Independent Solver coordinate unit changed")
    transcript_refs = []
    for key in ("save_transcript", "reopen_transcript"):
        declared = observation[key]
        actual = identity(declared["path"], inside=attempt.path)
        require(declared["sha256"] == actual["sha256"], "reopen", "Solver transcript hash mismatch")
        transcript_refs.append(actual)
    require(transcript_refs[0] != transcript_refs[1], "reopen", "Save and reopen transcripts alias")
    checks = [result_ref, native, *transcript_refs]
    if case == "AM03":
        require(report["independent_passed"] is True, "engineering", "AM-03 independent check failed")
        checks.extend(identity(root / f"independent-{name}.json", inside=attempt.path)
                      for name in ("structure", "layers", "lineage"))
    else:
        require(not report["independent_errors"] and
                set(report["independent_evidence"]) == {"structure", "layers", "lineage"},
                "engineering", "B2 independent evidence missing or failed")
        checks.extend(identity(verify(ref, inside=attempt.path), inside=attempt.path)
                      for ref in report["independent_evidence"].values())
    verified_checks = {
        name: read_json(root / f"independent-{name}.json")
        for name in ("structure", "layers", "lineage")
    }
    structure, layers, lineage = (verified_checks[key] for key in ("structure", "layers", "lineage"))
    require(structure["passed"] is True and structure["source"] == mesh
            and layers["source"] == mesh and layers["requested_layers"] == 3
            and set(layers["walls"]) == WALLS and (case == "AM03" or layers["passed"] is True)
            and lineage["status"] == "passed" and lineage["final_mesh_sha256"] == mesh["sha256"]
            and lineage["all_caps_have_regenerated_core_neighbor"] is True
            and lineage["shared_third_caps"] == sum(row["satisfied"] for row in walls.values())
            and lineage["maximum_node_displacement_m"] == 0.0,
            "engineering", "Frozen rectangular checks are missing or do not bind the current mesh")
    metrics = report["metrics"]
    require(type(metrics["cells"]) is int and 0 < metrics["cells"] < 1_000_000
            and metrics["minimum_orthogonal_quality"] >= 0.1 and metrics["minimum_volume_m3"] > 0
            and metrics["mesh_check_completed"] is True,
            "quality", "Rectangular quality, volume or cell-count gate failed")
    return {"mesh": mesh, "solver": solver, "checks": checks,
            "metrics": {**metrics, "wall_faces": sum(row["satisfied"] for row in walls.values())}}
