"""Run the four AM-08 Gmsh benchmarks in serial, with a fresh reader process each time."""

import argparse
import json
import math
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import time

from am08_benchmark_producer import CASES


SCRIPTS = Path(__file__).resolve().parent
ACCEPTANCE_FILE = "AM08-03-acceptance.json"
INSPECTION_FILE = "inspection.json"
MANIFEST_FILE = "producer-manifest.json"
_READER_SCHEMA = "am08-benchmark-inspection/v1"
_PRODUCER_SCHEMA = "am08-benchmark-producer/v1"
_SUMMARY_KEYS = (
    "node_count", "cell_count", "mesh_family", "n_layers", "target_wall_faces",
    "verified_faces", "violated_faces", "unknown_faces", "max_layer_relative_error",
    "max_total_height_relative_error", "paired_interface_faces", "matched_periodic_faces",
    "max_periodic_vertex_error_m", "max_periodic_area_relative_error", "minSJ", "minSICN",
    "port_count",
)


def _write_json(path, value):
    with path.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(value, stream, indent=2, ensure_ascii=False, allow_nan=False)
        stream.write("\n")


def _read_receipt(path):
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    return value if isinstance(value, dict) else None


def _complete_metrics(row):
    if not all(key in row for key in _SUMMARY_KEYS):
        return False
    counts = ("node_count", "cell_count", "n_layers", "target_wall_faces", "verified_faces",
              "violated_faces", "unknown_faces", "paired_interface_faces", "matched_periodic_faces",
              "port_count")
    if any(type(row[key]) is not int or row[key] < 0 for key in counts):
        return False
    metrics = {"minSJ": (0.20, 1.0), "minSICN": (0.20, 1.0),
               "max_layer_relative_error": (0.0, 0.05),
               "max_total_height_relative_error": (0.0, 0.05)}
    if any(type(row[key]) not in (int, float) or not lo <= row[key] <= hi
           for key, (lo, hi) in metrics.items()):
        return False
    return (row["mesh_family"] == "all_hex" and row["node_count"] > 0 and row["cell_count"] > 0
            and 6 <= row["n_layers"] <= 25 and row["target_wall_faces"] > 0
            and row["verified_faces"] == row["target_wall_faces"]
            and row["violated_faces"] == row["unknown_faces"] == 0)


def _child(command, out_root, log_file, timeout):
    """Wait for one direct OS child, with diagnostics streamed to disk."""
    started = time.monotonic()
    result = {"pid": None, "returncode": None, "status": "spawn_error", "log": log_file,
              "cleanup_verified": True}
    with (out_root / log_file).open("xb") as log:
        if os.name == "nt":
            from am05_process import run_command

            # Windows venv python.exe may create a real interpreter child.
            # Attach the launcher to a private Job before its first instruction.
            child = run_command(command, cwd=Path.cwd(), env=None, stdout=log, stderr=log,
                                timeout_s=timeout)
            status = {"completed": "pass", "timed_out": "timeout",
                      "process_failed": "nonzero_exit"}.get(child.status, child.status)
            result.update(pid=child.root.pid if child.root else None, status=status,
                          returncode=child.returncode, cleanup_verified=child.cleanup_verified)
            for note in (child.reason, child.cleanup_error):
                if note:
                    log.write(f"{note}\n".encode("utf-8", errors="replace"))
        else:
            try:
                process = subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT,
                                           start_new_session=True)
            except OSError as exc:
                log.write(f"{exc}\n".encode("utf-8", errors="replace"))
            else:
                result["pid"] = process.pid
                try:
                    result["returncode"] = process.wait(timeout=timeout)
                except BaseException as exc:
                    try:
                        os.killpg(process.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    result["returncode"] = process.wait()
                    if not isinstance(exc, subprocess.TimeoutExpired):
                        raise
                    result["status"] = "timeout"
                else:
                    result["status"] = "pass" if process.returncode == 0 else "nonzero_exit"
    result["elapsed_s"] = round(time.monotonic() - started, 6)
    return result


def _bind_worker(receipt, process, role):
    pid = receipt.get(f"{role}_pid")
    root_pid = process["pid"]
    if type(root_pid) is not int or root_pid <= 0 or type(pid) is not int or pid <= 0 or pid == os.getpid():
        return False
    if pid != root_pid and receipt.get(f"{role}_parent_pid") != root_pid:
        return False
    process["worker_pid"] = pid
    return True


def _run_case(case, out_root, python_exe, timeout):
    case_dir = out_root / case
    manifest_path = case_dir / MANIFEST_FILE
    inspection_path = case_dir / INSPECTION_FILE
    command = [str(python_exe), "-B", "-X", "utf8"]
    row = {"case": case, "status": "fail", "stage": "produce"}

    producer = _child(
        [*command, str(SCRIPTS / "am08_benchmark_producer.py"), case, "--out-dir", str(case_dir)],
        out_root, f"{case}-producer.log", timeout,
    )
    row["producer_process"] = producer
    if producer["status"] != "pass":
        return {**row, "reason": "producer_process_failed"}
    manifest = _read_receipt(manifest_path)
    if (manifest is None or manifest.get("schema") != _PRODUCER_SCHEMA
            or manifest.get("case") != case or not _bind_worker(manifest, producer, "producer")):
        return {**row, "reason": "invalid_producer_receipt"}

    row.update(stage="inspect", manifest=f"{case}/{MANIFEST_FILE}")
    reader = _child(
        [*command, str(SCRIPTS / "am08_benchmark_inspector.py"), str(manifest_path),
         "--out", str(inspection_path)],
        out_root, f"{case}-inspector.log", timeout,
    )
    row["reader_process"] = reader
    inspection = _read_receipt(inspection_path)
    if (inspection is None or inspection.get("schema") != _READER_SCHEMA
            or inspection.get("case") != case or not _bind_worker(inspection, reader, "reader")):
        return {**row, "reason": "missing_or_invalid_inspection_receipt"}
    row["inspection"] = f"{case}/{INSPECTION_FILE}"
    summary = inspection.get("summary")
    if isinstance(summary, dict):
        row.update({key: summary[key] for key in _SUMMARY_KEYS if key in summary})
    for key in ("saved_sha256", "read_sha256", "producer_code_sha256", "reader_code_sha256"):
        row[key] = inspection.get(key)

    if reader["status"] != "pass" or inspection.get("status") != "pass":
        return {**row, "reason": "independent_inspection_failed"}
    if ({reader["pid"], reader["worker_pid"]} & {producer["pid"], producer["worker_pid"]}
            or not row["read_sha256"] or row["read_sha256"] != row["saved_sha256"]
            or row["read_sha256"] != manifest.get("saved_sha256")
            or not row["reader_code_sha256"] or not row["producer_code_sha256"]
            or row["producer_code_sha256"] != manifest.get("producer_code_sha256")
            or row["reader_code_sha256"] == row["producer_code_sha256"]):
        return {**row, "reason": "reopen_identity_failed"}
    if inspection.get("gmsh_version") != "4.15.2" or not _complete_metrics(row):
        return {**row, "reason": "incomplete_or_failed_inspection_metrics"}
    return {**row, "status": "pass", "stage": "completed"}


def run_matrix(out_root, python_exe=sys.executable, *, timeout=300.0):
    """Generate, reopen and inspect each benchmark in order in an exclusive directory."""
    if not math.isfinite(timeout) or timeout <= 0:
        raise ValueError("timeout must be finite and positive")
    executable = shutil.which(os.fspath(python_exe))
    if executable is None:
        raise ValueError("Python executable was not found")
    python_exe = Path(executable).absolute()
    out_root = Path(out_root)
    out_root.mkdir(parents=True, exist_ok=False)
    started = time.monotonic()
    rows = []
    for index, case in enumerate(CASES):
        case_start = time.monotonic()
        row = _run_case(case, out_root, python_exe, timeout)
        row["elapsed_s"] = round(time.monotonic() - case_start, 6)
        rows.append(row)
        if any(not row.get(f"{role}_process", {}).get("cleanup_verified", True)
               for role in ("producer", "reader")):
            rows.extend({"case": pending, "status": "fail", "stage": "blocked",
                         "reason": "previous_process_cleanup_unverified"}
                        for pending in CASES[index+1:])
            break
    case_acceptance = sum(row["status"] == "pass" for row in rows)
    passed = case_acceptance == len(CASES)
    summary = {
        "schema": "am08-03-acceptance/v1",
        "backend": {"name": "gmsh", "version": "4.15.2", "format": "msh-4.1"},
        "status": "pass" if passed else "fail",
        "engineering_acceptance": passed,
        "cases_accepted": case_acceptance,
        "cases_total": len(CASES),
        "elapsed_s": round(time.monotonic() - started, 6),
        "cases": rows,
    }
    _write_json(out_root / ACCEPTANCE_FILE, summary)
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-root", type=Path, required=True)
    parser.add_argument("--python", default=sys.executable)
    parser.add_argument("--timeout-seconds", type=float, default=300.0,
                        help="maximum wall time per child process (default: 300)")
    args = parser.parse_args(argv)
    try:
        summary = run_matrix(args.out_root, args.python, timeout=args.timeout_seconds)
    except (OSError, ValueError) as exc:
        parser.exit(2, f"am08_runner: {exc}\n")
    print(json.dumps({key: summary[key] for key in ("status", "cases_accepted", "cases_total", "elapsed_s")},
                     indent=2))
    return 0 if summary["engineering_acceptance"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
