"""Unified meshing CLI with independently reopened native Gmsh checkpoints.

Gmsh job: {schema:"am10-job/v1", backend:"gmsh", workflow:"am06"|"am08",
case:"BASE"|"MC-CHT"|...}. For workflow "am08_step", use step_job (relative
path to an am08-cad-job/v1) and optional level or pitch_factor. A saved job
can be resumed with "resume <run>/checkpoint.json". Stage records are
append-only with ordinary SHA-256 integrity seals, not digital signatures;
keep the run directory and original inputs under trusted ownership.
Frozen producers write during generate; save then commits the on-disk
mesh identity before any independent reader is launched.
Incomplete native operations are not replayed over existing files.

Fluent jobs provide version and optional interface, mesh_family, journal,
processors, and meshing. Fluent planning is offline and OpenFOAM execution
is deferred. Probe never starts Fluent, Gmsh, or a WSL distribution.
"""

import argparse
from contextlib import contextmanager
from datetime import datetime, timezone
from hashlib import file_digest, sha256
from importlib import metadata
import json
import math
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import subprocess
import sys

from am06_gmsh_producer import SUPPORTED_CASES as AM06_CASES
from am08_benchmark_producer import CASES as AM08_CASES
from am08_runner import _bind_worker, _child, _complete_metrics, _write_json


SCRIPT = Path(__file__).resolve()
RESULT_SCHEMA = "am10-run-result/v1"
CHECKPOINT_SCHEMA = "am10-checkpoint/v1"
STAGES = ("prepare", "generate", "save", "reopen_inspect", "accepted")
GMSH_VERSION = "4.15.2"
COMMON_SOURCES = ("am10_cli.py", "am08_runner.py", "am05_process.py",
                  "am06_gmsh_producer.py", "am08_benchmark_producer.py",
                  "am08_benchmark_geometry.py", "am08_cad_contract.py", "am08_bl_physics.py",
                  "am06_backends.py", "am05_engine.py", "am05_native.py", "am05_runtime.py")
READ_SOURCES = ("am06_gmsh_inspector.py", "am08_benchmark_inspector.py",
                "am08_nlayer_inspector.py", "am08_multidomain_inspector.py")
STEP_SOURCES = ("am08_step_workflow.py", "am08_step_occ.py", "am08_step_grid.py",
                "am09_gci_binding.py", "am09_gci_math.py", "am09_gci_triad.py")


class Rejected(ValueError):
    """A malformed input, unsupported route, or failed engineering gate."""


def _require(condition, error):
    if not condition:
        raise Rejected(error)


def _unique(items):
    obj = {}
    for key, value in items:
        _require(key not in obj, f"duplicate JSON key: {key}")
        obj[key] = value
    return obj


def _bad(value):
    raise Rejected(f"invalid JSON constant: {value}")


def _json(data):
    obj = json.loads(data.decode("utf-8-sig"), object_pairs_hook=_unique, parse_constant=_bad)
    _require(isinstance(obj, dict), "expected a JSON object")
    return obj


def _read(path):
    return _json(path.read_bytes())


def _digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def _sha(value):
    return isinstance(value, str) and re.fullmatch("[0-9a-f]{64}", value) is not None


def _relative(root, name):
    _require(isinstance(name, str) and name and not any(c in name for c in ("\\", ":", "\0"))
             and all(p not in ("", ".", "..") for p in name.split("/")), "invalid relative artifact path")
    root = root.resolve(strict=True)
    candidate = root / PurePosixPath(name)
    resolved = candidate.resolve(strict=True)
    _require(resolved.is_relative_to(root) and resolved.is_file() and not candidate.is_symlink(),
             "artifact is absent, redirected, or outside the run root")
    return resolved


def _fields(obj, required, optional=()):
    _require(set(required) <= set(obj) <= set(required) | set(optional),
             "missing required fields or unexpected job fields")


def _gmsh_version():
    try:
        return metadata.version("gmsh")
    except metadata.PackageNotFoundError:
        return None


def _openfoam_probe():
    native = shutil.which("snappyHexMesh") is not None
    launcher = shutil.which("wsl.exe") if os.name == "nt" else None
    state, count = "launcher_unavailable", None
    if launcher:
        try:
            # Listing registered distributions does not start a guest.
            listed = subprocess.run([launcher, "--list", "--quiet"], capture_output=True, check=False,
                                    timeout=3, creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
            if listed.returncode == 0:
                raw = listed.stdout
                output = raw.decode("utf-16-le" if b"\x00" in raw or raw.startswith(b"\xff\xfe") else "utf-8-sig",
                                    errors="replace").lstrip("\ufeff")
                count = sum(bool(line.strip()) for line in output.splitlines())
                state = "registered" if count else "no_distributions"
            else:
                state = "no_distributions_or_unavailable"
        except (OSError, subprocess.TimeoutExpired):
            state = "inventory_unavailable"
    wsl_mesh = "unknown" if state in ("registered", "inventory_unavailable") else "unavailable"
    return {"capability_status": "candidate_deferred", "native_snappy_hex_mesh": native,
            "wsl_launcher": bool(launcher), "wsl_inventory_status": state, "wsl_distro_count": count,
            "wsl_snappy_hex_mesh": wsl_mesh,
            "available": native, "reason": "execution_deferred" if native else "snappyHexMesh_not_on_host_path"}


def probe():
    from am10_fluent_versions import discover_fluent_installations, fluent_version_matrix

    version = _gmsh_version()
    installs = discover_fluent_installations()
    return {"schema": "am10-backend-probe/v1", "status": "pass", "read_only": True,
            "backends": {"gmsh": {"installed_version": version, "required_version": GMSH_VERSION,
                                 "ready": version == GMSH_VERSION,
                                 "workflows": {"am06": list(AM06_CASES), "am08": list(AM08_CASES),
                                               "am08_step": "orthogonal STEP"}},
                         "fluent": {"installations": [{k: v for k, v in row.items()
                                                       if k in ("version", "capability_status")}
                                                      for row in installs],
                                    "matrix": fluent_version_matrix(), "execution": "offline_only"},
                         "openfoam": _openfoam_probe()}}


def _gmsh_route(job, path):
    base = ("schema", "backend", "workflow")
    workflow = job.get("workflow")
    _require(workflow in ("am06", "am08", "am08_step"), "unknown Gmsh workflow")
    if workflow != "am08_step":
        _fields(job, (*base, "case"))
        _require(job["case"] in (AM06_CASES if workflow == "am06" else AM08_CASES), "unsupported Gmsh case")
        return {"workflow": workflow, "case": job["case"]}, {}
    _fields(job, (*base, "step_job"), ("level", "pitch_factor"))
    from am08_step_workflow import LEVELS, verified_step

    cad_job = _relative(path.parent, job["step_job"])
    step_path, raw, _, plan, _ = verified_step(cad_job)
    # A snapshot keeps the nested CAD job and exactly the STEP location it
    # declares. Ensure the declared file really is adjacent to that job.
    step_name = (PurePosixPath(job["step_job"]).parent / plan["geometry"]["path"]).as_posix()
    _require(_relative(path.parent, step_name) == step_path, "STEP input location does not match CAD declaration")
    level = job.get("level", "medium")
    pitch = job.get("pitch_factor")
    _require(level in LEVELS, "invalid STEP mesh level")
    _require(pitch is None or type(pitch) in (int, float) and math.isfinite(pitch) and pitch > 0,
             "invalid STEP pitch factor")
    route = {"workflow": workflow, "case": step_path.stem, "step_job": job["step_job"], "level": level,
             "pitch_factor": pitch, "step_name": step_name, "bound_step_sha256": plan["geometry"]["sha256"],
             "cad_job_sha256": sha256(raw).hexdigest(), "cad_contract_sha256": plan["contract_sha256"]}
    return route, {job["step_job"]: cad_job, step_name: step_path}


def _job(job_path):
    path = Path(job_path).resolve(strict=True)
    raw = path.read_bytes()
    job = _json(raw)
    _require(job.get("schema") == "am10-job/v1", "expected am10-job/v1")
    _require(job.get("backend") in ("fluent", "gmsh", "openfoam"), "unknown backend")
    return path, raw, job


def plan_job(job_path, allow_unverified_version=False):
    path, _, job = _job(job_path)
    backend = job["backend"]
    result = {"schema": RESULT_SCHEMA, "backend": backend, "stage": "prepare", "status": "planned"}
    if backend == "gmsh":
        route, _ = _gmsh_route(job, path)
        return {**result, "route": route, "native_backend_version": GMSH_VERSION}
    if backend == "openfoam":
        _fields(job, ("schema", "backend"))
        return {**result, "status": "rejected", **_openfoam_probe()}
    from am10_fluent_versions import FluentVersionAdapter, discover_fluent_installations

    _fields(job, ("schema", "backend", "version"), ("interface", "mesh_family", "journal", "processors", "meshing"))
    version = job["version"]
    _require(isinstance(version, str), "Fluent version must be a string")
    installs = discover_fluent_installations()
    adapter = FluentVersionAdapter(version)
    selected = next((row["executable"] for row in installs
                     if row["version"] == adapter.version), None)
    adapter = FluentVersionAdapter(version, executable=selected)
    adapter_plan = adapter.plan(journal=job.get("journal"), mode=job.get("interface", "tui_journal"),
                                mesh_family=job.get("mesh_family", "poly_hexcore"),
                                processors=job.get("processors", 2), meshing=job.get("meshing", True),
                                allow_unverified_version=allow_unverified_version)
    return {**result, **adapter_plan, "schema": RESULT_SCHEMA, "backend": backend, "execution": "offline_only"}


def _sources(route):
    names = COMMON_SOURCES + READ_SOURCES
    if route["workflow"] == "am08_step":
        names += STEP_SOURCES
    return {name: _digest(SCRIPT.with_name(name)) for name in names}


def _state(root, stage):
    return root / "checkpoints" / (stage + ".json")


def _seal(path, record):
    _write_json(path, record)
    with path.with_suffix(".sha256").open("x", encoding="ascii", newline="\n") as stream:
        stream.write(_digest(path) + "\n")


def _read_seal(path):
    sidecar = path.with_suffix(".sha256")
    _require(not path.is_symlink() and not sidecar.is_symlink(), "redirected checkpoint")
    data = path.read_bytes()
    digest = sha256(data).hexdigest()
    _require(sidecar.read_bytes() == (digest + "\n").encode("ascii"), "checkpoint integrity seal mismatch")
    return _json(data), digest


def _identity(path):
    return {"bytes": path.stat().st_size, "sha256": _digest(path)}


def _snapshot(root, source_path, raw, inputs):
    (root / "inputs").mkdir()
    for name, path in inputs.items():
        destination = root / "inputs" / PurePosixPath(name)
        _require(not destination.exists() and destination.name != "am10-job.json", "snapshot input collision")
        destination.parent.mkdir(parents=True, exist_ok=True)
        with destination.open("xb") as stream:
            with path.open("rb") as source:
                shutil.copyfileobj(source, stream)
    with (root / "inputs" / "am10-job.json").open("xb") as stream:
        stream.write(raw)
    return {"original_job": str(source_path), "job_sha256": sha256(raw).hexdigest(),
            "snapshot_inputs": {name: _identity(path) for name, path in sorted(inputs.items())}}


def _verify_preparation(root, preparation):
    _fields(preparation, ("original_job", "job_sha256", "snapshot_inputs"))
    original = Path(preparation["original_job"])
    _require(original.is_absolute() and _sha(preparation["job_sha256"]), "invalid preparation identity")
    path, raw, job = _job(original)
    _require(job["backend"] == "gmsh" and sha256(raw).hexdigest() == preparation["job_sha256"],
             "original task SHA-256 drift")
    route, inputs = _gmsh_route(job, path)
    _require(preparation["snapshot_inputs"] == {name: _identity(p) for name, p in sorted(inputs.items())},
             "original STEP or CAD task SHA-256 drift")
    snap, snap_raw, snap_job = _job(_relative(root, "inputs/am10-job.json"))
    _require(snap_raw == raw, "snapshot task SHA-256 drift")
    snap_route, snap_files = _gmsh_route(snap_job, snap)
    _require(snap_route == route and preparation["snapshot_inputs"]
             == {name: _identity(p) for name, p in sorted(snap_files.items())}, "snapshot inputs changed")
    return route


def _mesh_files(route):
    if route["workflow"] == "am06":
        return [route["case"] + ".msh", "producer-manifest.json"]
    if route["workflow"] == "am08":
        return ["mesh.msh", "producer-manifest.json", "job.json"]
    from posixpath import relpath

    relative_step = relpath(route["step_name"], start=PurePosixPath(route["step_job"]).parent.as_posix())
    return ["mesh.msh", "step-mesh.json", "job.json", relative_step]


def _stage_artifacts(root, route, stage):
    index = STAGES.index(stage)
    names = []
    if index >= STAGES.index("generate"):
        names += ["mesh/" + name for name in _mesh_files(route)]
        names += ["producer-worker.json", "producer-process.json"]
    if index >= STAGES.index("reopen_inspect"):
        names += ["inspection.json", "reader-worker.json", "reader-process.json"]
    return {name: _identity(_relative(root, name)) for name in names}


def _manifest_name(route):
    return "step-mesh.json" if route["workflow"] == "am08_step" else "producer-manifest.json"


def _producer_result(root, route):
    receipts = _verify_worker(root, "producer")
    manifest_path = _relative(root, "mesh/" + _manifest_name(route))
    manifest = _read(manifest_path)
    mesh = _relative(root, "mesh/" + _mesh_files(route)[0])
    expected_version = manifest.get("gmsh_version", manifest.get("backend", {}).get("version"))
    _require(expected_version == GMSH_VERSION and _sha(manifest.get("saved_sha256"))
             and manifest.get("mesh_file") == mesh.name, "producer did not attest the expected native mesh/version")
    _require(receipts[0]["product_sha256"] == _digest(manifest_path)
             and manifest["saved_sha256"] == _digest(mesh), "producer manifest or saved mesh SHA-256 mismatch")
    expected_schema = {"am06": "am06-gmsh-producer/v1", "am08": "am08-benchmark-producer/v1",
                       "am08_step": "am08-step-mesh/v1"}[route["workflow"]]
    _require(manifest.get("schema") == expected_schema
             and manifest.get("case_name", manifest.get("case")) == route["case"], "producer case identity mismatch")
    if route["workflow"] != "am08_step":
        producer_source = ("am06_gmsh_producer.py" if route["workflow"] == "am06"
                           else "am08_benchmark_producer.py")
        _require(manifest.get("producer_code_sha256") == _digest(SCRIPT.with_name(producer_source)),
                 "native producer code SHA-256 mismatch")
    if route["workflow"] == "am08_step":
        _require(manifest.get("status") == "pass" and manifest.get("step_sha256") == route["bound_step_sha256"]
                 and manifest.get("job_sha256") == route["cad_job_sha256"]
                 and manifest.get("contract_sha256") == route["cad_contract_sha256"]
                 and manifest.get("level") == route["level"], "producer STEP job identity mismatch")
    if route["workflow"] != "am06":
        _require(manifest.get("producer_pid") == receipts[0]["producer_pid"], "producer process identity mismatch")
    return manifest, receipts[1]


def _verify_worker(root, role):
    worker = _read(_relative(root, f"{role}-worker.json"))
    process = _read(_relative(root, f"{role}-process.json"))
    pid = worker.get(f"{role}_pid")
    valid = (worker.get("schema") == "am10-worker/v1" and worker.get("role") == role
             and worker.get("status") == "pass" and worker.get("gmsh_version") == GMSH_VERSION
             and process.get("status") == "pass" and process.get("cleanup_verified") is True
             and type(pid) is int and pid > 0 and type(process.get("pid")) is int and process["pid"] > 0
             and process.get("worker_pid") == pid
             and (pid == process["pid"] or worker.get(f"{role}_parent_pid") == process["pid"]))
    _require(valid, f"invalid {role} process receipt")
    return worker, process


def _inspection_result(root, route):
    manifest, producer = _producer_result(root, route)
    worker, reader = _verify_worker(root, "reader")
    inspection = _relative(root, "inspection.json")
    report = _read(inspection)
    _require(not {producer["pid"], producer["worker_pid"]} & {reader["pid"], reader["worker_pid"]},
             "producer and reader jobs were not independent")
    _require(worker["product_sha256"] == _digest(inspection)
             and report.get("read_sha256") == manifest["saved_sha256"], "saved/reopened SHA-256 mismatch")
    workflow = route["workflow"]
    if workflow != "am08_step":
        reader_source = ("am06_gmsh_inspector.py" if workflow == "am06" else "am08_benchmark_inspector.py")
        _require(report.get("reader_code_sha256") == _digest(SCRIPT.with_name(reader_source)),
                 "native reader code SHA-256 mismatch")
    if workflow == "am06":
        _require(report.get("schema") == "am06-gmsh-inspection/v1" and report.get("case_name") == route["case"]
                 and report.get("phase") == "accepted" and report.get("live_accepted") is True,
                 "AM-06 independent acceptance failed")
        return {"mesh_sha256": report["read_sha256"], "cell_count": report["total_cells"],
                "minSJ": report["minSJ"], "minSICN": report["minSICN"]}
    expected_schema = ("am08-benchmark-inspection/v1" if workflow == "am08" else "am08-step-inspection/v1")
    _require(report.get("schema") == expected_schema and report.get("status") == "pass"
             and report.get("case") == route["case"] and report.get("reader_pid") == reader["worker_pid"]
             and _complete_metrics(report.get("summary", {})), "AM-08 independent acceptance failed")
    if workflow == "am08_step":
        _require(report.get("step_sha256") == route["bound_step_sha256"] and report.get("level") == route["level"],
                 "reader STEP identity mismatch")
    return {"mesh_sha256": report["read_sha256"], **report["summary"]}


def _checkpoint(root, stage, prep, route, previous):
    when = datetime.now(timezone.utc)
    if previous is not None:
        last = datetime.fromisoformat(previous["record"]["stage_utc"])
        if when < last:
            raise Rejected("system UTC clock moved backward")
    record = {"schema": CHECKPOINT_SCHEMA, "stage": stage, "stage_utc": when.isoformat(),
              "preparation": prep, "route": route, "sources_sha256": _sources(route),
              "previous_checkpoint_sha256": previous["digest"] if previous else None,
              "artifacts": _stage_artifacts(root, route, stage)}
    path = _state(root, stage)
    _seal(path, record)
    return {"record": record, "digest": _digest(path)}


def _history(root, anchor):
    directory = root / "checkpoints"
    _require(directory.is_dir() and not directory.is_symlink(), "missing or redirected checkpoint ledger")
    canonical = root / "checkpoint.json"
    if canonical.exists():
        pinned, digest = _read_seal(canonical)
        _require(pinned.get("stage") in STAGES and digest == _digest(_state(root, pinned["stage"])),
                 "canonical checkpoint differs from its committed stage")
    entries = {path.name for path in directory.iterdir()}
    _require(entries <= {stage + suffix for stage in STAGES for suffix in (".json", ".sha256")},
             "unexpected checkpoint ledger entry")
    previous = None
    anchored = False
    prep = route = sources = None
    for stage in STAGES:
        path = _state(root, stage)
        if path.name not in entries:
            _require(not entries, "checkpoint stage is missing or incomplete")
            break
        entries.difference_update({path.name, stage + ".sha256"})
        record, digest = _read_seal(path)
        _fields(record, ("schema", "stage", "stage_utc", "preparation", "route", "sources_sha256",
                         "previous_checkpoint_sha256", "artifacts"))
        _require(record["schema"] == CHECKPOINT_SCHEMA and record["stage"] == stage,
                 "checkpoint stage or schema mismatch")
        when = datetime.fromisoformat(record["stage_utc"])
        _require(when.tzinfo == timezone.utc and record["stage_utc"] == when.isoformat(),
                 "checkpoint UTC timestamp is malformed")
        if previous is None:
            prep = record["preparation"]
            route = _verify_preparation(root, prep)
            sources = _sources(route)
        else:
            _require(when >= previous["when"], "checkpoint timestamps are out of sequence")
        _require(record["preparation"] == prep and record["route"] == route
                 and record["sources_sha256"] == sources, "task, route, or code hash changed")
        _require(record["previous_checkpoint_sha256"] == (previous["digest"] if previous else None),
                 "checkpoint stage chain changed")
        _require(record["artifacts"] == _stage_artifacts(root, route, stage),
                 "checkpoint artifact SHA-256 mismatch")
        previous = {"digest": digest, "record": record, "when": when}
        if anchor["stage"] == stage:
            _require(anchor == record, "resume checkpoint does not match its committed stage record")
            anchored = True
    _require(anchored and previous is not None, "resume checkpoint has no committed stage record")
    last_stage = previous["record"]["stage"]
    if STAGES.index(last_stage) >= STAGES.index("reopen_inspect"):
        _inspection_result(root, route)
    elif STAGES.index(last_stage) >= STAGES.index("generate"):
        _producer_result(root, route)
    return previous


@contextmanager
def _exclusive(root):
    lock = root / ".stage-lock"
    with lock.open("x", encoding="ascii", newline="\n") as stream:
        stream.write(f"{os.getpid()}\n")
    try:
        yield
    finally:
        lock.unlink()


def _native_worker(role, root):
    import gmsh

    _require(gmsh.__version__ == GMSH_VERSION and not gmsh.isInitialized(), "fresh Gmsh 4.15.2 is required")
    path, _, job = _job(root / "inputs" / "am10-job.json")
    route, _ = _gmsh_route(job, path)
    workflow = route["workflow"]
    mesh_dir = root / "mesh"
    manifest = mesh_dir / _manifest_name(route)
    if role == "producer":
        if workflow == "am06":
            from am06_gmsh_producer import produce
        elif workflow == "am08":
            from am08_benchmark_producer import produce
        else:
            from am08_step_workflow import mesh_step

        if workflow == "am08_step":
            mesh_step(_relative(path.parent, route["step_job"]), mesh_dir, route["level"], route["pitch_factor"])
        else:
            produce(route["case"], mesh_dir)
        product = manifest
    else:
        if workflow == "am06":
            from am06_gmsh_inspector import inspect_mesh
        elif workflow == "am08":
            from am08_benchmark_inspector import inspect as inspect_mesh
        else:
            from am08_step_workflow import inspect_mesh

        result = inspect_mesh(manifest)
        product = root / "inspection.json"
        _write_json(product, result)
        _require(result.get("status") == "pass" or result.get("live_accepted") is True,
                 "native independent reader rejected the saved mesh")
    _write_json(root / f"{role}-worker.json", {
        "schema": "am10-worker/v1", "role": role, "status": "pass",
        f"{role}_pid": os.getpid(), f"{role}_parent_pid": os.getppid(),
        "gmsh_version": GMSH_VERSION, "product_sha256": _digest(product),
    })


def _execute(root, executable, timeout, role):
    command = [str(executable), "-B", "-X", "utf8", str(SCRIPT), "_worker", role, str(root)]
    process = _child(command, root, role + ".log", timeout)
    worker_path = root / f"{role}-worker.json"
    _require(process["status"] == "pass" and process["cleanup_verified"] and worker_path.is_file()
             and _bind_worker(_read(worker_path), process, role), f"{role} failed; see {role}.log")
    _write_json(root / f"{role}-process.json", process)


def _advance(root, previous, stop_after, executable, timeout):
    record = previous["record"]
    prep, route = record["preparation"], record["route"]
    start, stop = STAGES.index(record["stage"]), STAGES.index(stop_after)
    _require(start <= stop, "a run cannot go backward to an earlier stage")
    for stage in STAGES[start+1:stop+1]:
        if stage == "generate":
            _execute(root, executable, timeout, "producer")
            _producer_result(root, route)
        elif stage == "save":
            _producer_result(root, route)
        elif stage == "reopen_inspect":
            _execute(root, executable, timeout, "reader")
            _inspection_result(root, route)
        elif stage == "accepted":
            _inspection_result(root, route)
        previous = _checkpoint(root, stage, prep, route, previous)
    result = {"schema": RESULT_SCHEMA, "backend": "gmsh", "stage": stop_after, "route": route,
              "job_sha256": prep["job_sha256"], "status": "checkpointed"}
    current = root / "checkpoint.json"
    if not current.exists():
        _seal(current, previous["record"])
        result["checkpoint"] = "checkpoint.json"
    else:
        anchor, digest = _read_seal(current)
        _require(anchor.get("stage") in STAGES and digest == _digest(_state(root, anchor["stage"])),
                 "canonical checkpoint differs from its committed stage")
        result["checkpoint"] = "checkpoint.json" if anchor["stage"] == stop_after else f"checkpoints/{stop_after}.json"
    if stop >= STAGES.index("save"):
        manifest, producer = _producer_result(root, route)
        result.update(mesh_sha256=manifest["saved_sha256"], producer_process=producer)
    if stop_after == "accepted":
        result["status"] = "accepted"
        result["inspection"] = "inspection.json"
        result["metrics"] = _inspection_result(root, route)
        result["reader_process"] = _verify_worker(root, "reader")[1]
        result_path = root / "run-result.json"
        if not result_path.exists():
            _write_json(result_path, result)
        else:
            accepted = _read(result_path)
            _require(accepted == result, "accepted result identity mismatch")
            result = accepted
    return result


def _runtime(python, timeout):
    executable = Path(python).resolve(strict=True)
    _require(executable.is_file() and math.isfinite(timeout) and timeout > 0,
             "Python or process timeout is invalid")
    return executable


def run_job(job_path, out_root, *, stop_after="accepted", python=sys.executable, timeout=300.0,
            allow_unverified_version=False):
    path, raw, job = _job(job_path)
    if job["backend"] != "gmsh":
        plan = plan_job(path, allow_unverified_version)
        if plan["status"] != "planned":
            return plan
        return {**plan, "status": "rejected", "reason": "Fluent execution is offline_only"}
    route, inputs = _gmsh_route(job, path)
    executable = _runtime(python, timeout)
    root = Path(out_root).resolve()
    root.mkdir(parents=True, exist_ok=False)
    with _exclusive(root):
        (root / "checkpoints").mkdir()
        prep = _snapshot(root, path, raw, inputs)
        _require(_verify_preparation(root, prep) == route, "source changed while snapshotting")
        previous = _checkpoint(root, "prepare", prep, route, None)
        return _advance(root, previous, stop_after, executable, timeout)


def resume_job(checkpoint, *, stop_after="accepted", python=sys.executable, timeout=300.0):
    checkpoint = Path(checkpoint).absolute()
    _require(not checkpoint.is_symlink(), "redirected checkpoint")
    if checkpoint.parent.name == "checkpoints":
        _require(checkpoint.name in {stage + ".json" for stage in STAGES}, "unknown ledger checkpoint name")
        root = checkpoint.parent.parent.resolve(strict=True)
    else:
        _require(checkpoint.name == "checkpoint.json", "expected checkpoint.json or a stage ledger checkpoint")
        root = checkpoint.parent.resolve(strict=True)
    executable = _runtime(python, timeout)
    with _exclusive(root):
        anchor, digest = _read_seal(checkpoint)
        stage = anchor.get("stage")
        _require(stage in STAGES, "unknown checkpoint stage")
        _require(digest == _digest(_state(root, stage)), "checkpoint bytes differ from the committed stage")
        previous = _history(root, anchor)
        return _advance(root, previous, stop_after, executable, timeout)


def main(argv=None):
    args_list = list(sys.argv[1:] if argv is None else argv)
    if args_list and args_list[0] == "--resume":
        args_list[0] = "resume"
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("probe")
    for command in ("plan", "run"):
        entry = commands.add_parser(command)
        entry.add_argument("job_path", nargs="?", type=Path)
        entry.add_argument("--job", type=Path)
        entry.add_argument("--allow-unverified-version", action="store_true")
        if command == "run":
            entry.add_argument("--out-root", "--out-dir", type=Path, required=True)
    resume = commands.add_parser("resume")
    resume.add_argument("checkpoint", type=Path)
    for action in (commands.choices["run"], resume):
        action.add_argument("--stop-after", choices=STAGES, default="accepted")
        action.add_argument("--python", default=sys.executable)
        action.add_argument("--timeout", type=float, default=300.0)
    worker = commands.add_parser("_worker", help=argparse.SUPPRESS)
    worker.add_argument("role", choices=("producer", "reader"))
    worker.add_argument("root", type=Path)
    args = parser.parse_args(args_list)
    try:
        if args.command == "_worker":
            _native_worker(args.role, args.root)
            return 0
        if args.command == "probe":
            result = probe()
        elif args.command == "resume":
            result = resume_job(args.checkpoint, stop_after=args.stop_after, python=args.python, timeout=args.timeout)
        else:
            _require((args.job is None) != (args.job_path is None), "supply exactly one job file path")
            job_path = args.job_path or args.job
            if args.command == "plan":
                result = plan_job(job_path, args.allow_unverified_version)
            else:
                result = run_job(job_path, args.out_root, stop_after=args.stop_after, python=args.python,
                                 timeout=args.timeout, allow_unverified_version=args.allow_unverified_version)
    except (OSError, ValueError, TypeError, KeyError, OverflowError, RuntimeError) as exc:
        result = {"schema": RESULT_SCHEMA, "status": "rejected", "reason": str(exc)}
    print(json.dumps(result, ensure_ascii=False, allow_nan=False, indent=2))
    return 1 if result["status"] == "rejected" else 0


if __name__ == "__main__":
    raise SystemExit(main())
