"""AM-06 independent backend runner and BackendAdapter orchestrator.

Executes producer and independent inspector in separate OS subprocesses so
every mesh is genuinely saved to disk and reopened in a fresh backend session.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import time
from pathlib import Path

from am06_gmsh_producer import SUPPORTED_CASES, UNSUPPORTED_CASES

SCRIPTS_DIR = Path(__file__).resolve().parent


def run_gmsh_case(case_name: str, case_dir: Path, python_exe: str = sys.executable) -> dict:
    """Run producer and fresh-session inspector in separate subprocesses."""
    if case_name in UNSUPPORTED_CASES:
        return {
            "case_name": case_name,
            "phase": "unsupported",
            "reason": UNSUPPORTED_CASES[case_name],
        }
    t0 = time.monotonic()
    prod_cmd = [
        python_exe, "-B", "-X", "utf8",
        str(SCRIPTS_DIR / "am06_gmsh_producer.py"),
        "--case", case_name,
        "--out-dir", str(case_dir),
    ]
    prod = subprocess.run(prod_cmd, capture_output=True, text=True, check=False)
    if prod.returncode != 0:
        return {
            "case_name": case_name,
            "phase": "failed",
            "stage": "produce",
            "returncode": prod.returncode,
            "stderr": prod.stderr.strip(),
        }

    manifest_path = case_dir / "producer-manifest.json"
    inspection_path = case_dir / "inspection-result.json"
    insp_cmd = [
        python_exe, "-B", "-X", "utf8",
        str(SCRIPTS_DIR / "am06_gmsh_inspector.py"),
        "--manifest", str(manifest_path),
        "--out", str(inspection_path),
    ]
    insp = subprocess.run(insp_cmd, capture_output=True, text=True, check=False)
    elapsed = round(time.monotonic() - t0, 3)

    if not inspection_path.is_file():
        return {
            "case_name": case_name,
            "phase": "failed",
            "stage": "inspect",
            "returncode": insp.returncode,
            "stderr": insp.stderr.strip(),
            "elapsed_seconds": elapsed,
        }

    result = json.loads(inspection_path.read_text(encoding="utf-8"))
    wall_faces = sum(v["faces"] for v in result["layers"].values())
    verified_faces = sum(v["verified_three_layer_faces"] for v in result["layers"].values())
    violated_faces = sum(v["violated_faces"] for v in result["layers"].values())
    return {
        "case_name": case_name,
        "phase": result["phase"],
        "live_accepted": result["live_accepted"],
        "elapsed_seconds": elapsed,
        "mesh_file": str((case_dir / result["mesh_file"]).name),
        "mesh_bytes": result["mesh_bytes"],
        "mesh_sha256": result["read_sha256"],
        "total_cells": result["total_cells"],
        "cell_family_summary": result["cell_family_summary"],
        "min_signed_volume_m3": result["min_signed_volume_m3"],
        "minSJ": result["minSJ"],
        "minSICN": result["minSICN"],
        "wall_faces": wall_faces,
        "verified_three_layer_faces": verified_faces,
        "violated_faces": violated_faces,
        "max_layer_relative_errors": {
            k: v["max_relative_errors"] for k, v in result["layers"].items()
        },
        "interfaces": result["interfaces"],
        "gate_counts": result["contract_evaluation"]["gate_counts"],
    }


def run_matrix(out_root: Path, cases: list[str], python_exe: str = sys.executable) -> dict:
    """Execute the full AM-06 Gmsh ladder matrix into an exclusive directory."""
    if out_root.exists():
        raise FileExistsError(f"Matrix output directory already exists: {out_root}")
    out_root.mkdir(parents=True, exist_ok=False)

    t0 = time.monotonic()
    rows = []
    for case_name in cases:
        rows.append(run_gmsh_case(case_name, out_root / case_name, python_exe=python_exe))

    supported_rows = [r for r in rows if r["phase"] != "unsupported"]
    accepted_rows = [r for r in supported_rows if r.get("live_accepted")]
    unsupported_rows = [r for r in rows if r["phase"] == "unsupported"]

    summary = {
        "schema": "am06-phase-acceptance/v1",
        "backend": {"name": "gmsh", "version": "4.15.2", "format": "gmsh-msh-4.1"},
        "openfoam_status": "not_installed_on_host_windows_candidate_deferred",
        "elapsed_seconds": round(time.monotonic() - t0, 3),
        "supported_total": len(supported_rows),
        "supported_accepted": len(accepted_rows),
        "unsupported_documented": len(unsupported_rows),
        "total_strict_wall_faces": sum(r.get("wall_faces", 0) for r in accepted_rows),
        "total_violated_faces": sum(r.get("violated_faces", 0) for r in accepted_rows),
        "min_minSJ": min((r["minSJ"] for r in accepted_rows), default=None),
        "min_minSICN": min((r["minSICN"] for r in accepted_rows), default=None),
        "engineering_acceptance": len(supported_rows) > 0 and len(accepted_rows) == len(supported_rows),
        "cases": rows,
    }
    (out_root / "AM06-acceptance.json").write_text(
        json.dumps(summary, allow_nan=False, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    return summary


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-root", type=Path, required=True)
    parser.add_argument(
        "--cases",
        nargs="+",
        default=list(SUPPORTED_CASES) + list(UNSUPPORTED_CASES),
    )
    parser.add_argument("--python", default=sys.executable)
    args = parser.parse_args(argv)
    summary = run_matrix(args.out_root, args.cases, python_exe=args.python)
    print(json.dumps({
        "engineering_acceptance": summary["engineering_acceptance"],
        "supported_accepted": f"{summary['supported_accepted']}/{summary['supported_total']}",
        "unsupported_documented": summary["unsupported_documented"],
        "total_strict_wall_faces": summary["total_strict_wall_faces"],
        "total_violated_faces": summary["total_violated_faces"],
        "min_minSJ": summary["min_minSJ"],
        "min_minSICN": summary["min_minSICN"],
        "elapsed_seconds": summary["elapsed_seconds"],
    }, indent=2, ensure_ascii=False))
    return 0 if summary["engineering_acceptance"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
