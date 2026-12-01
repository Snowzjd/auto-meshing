"""Offline contract validation and planning only; never launches a mesher."""
import argparse
import json
import re
from pathlib import Path

FIELDS = {"schema_version", "job_id", "geometry", "backend", "product_version",
          "workflow", "mesh_family", "constraints", "acceptance"}
CHECKS = {"reopen", "names", "cell_types", "quality", "connectivity", "periodicity", "boundary_layers"}

def plan(job):
    if not isinstance(job, dict) or set(job) != FIELDS:
        raise ValueError("Required top-level fields must match contract v1 exactly")
    if type(job["schema_version"]) is not int or job["schema_version"] != 1:
        raise ValueError("Unsupported schema_version")
    if not isinstance(job["job_id"], str) or not re.fullmatch(r"[A-Za-z0-9_-]+", job["job_id"]):
        raise ValueError("Invalid job_id")
    geometry = job["geometry"]
    if not isinstance(geometry, dict) or set(geometry) != {"path", "units"}:
        raise ValueError("geometry requires path and units")
    if not isinstance(geometry["path"], str) or not geometry["path"].strip():
        raise ValueError("geometry.path is required")
    if geometry["units"] not in ("m", "mm", "cm", "um"):
        raise ValueError("Explicit supported geometry units are required")
    if job["backend"] != "fluent_workflow" or job["workflow"] != "watertight":
        raise ValueError("Backend/workflow has no planning adapter yet")
    if job["mesh_family"] not in ("hexcore", "poly_hexcore", "polyhedral", "tetrahedral"):
        raise ValueError("Mesh family unsupported; all_hex must not fall back to hybrid")
    if not isinstance(job["product_version"], str) or not job["product_version"].strip():
        raise ValueError("A target product_version is required")
    if not isinstance(job["constraints"], dict) or not isinstance(job["acceptance"], dict):
        raise ValueError("constraints and acceptance must be objects")
    checks = job["acceptance"].get("checks")
    if not isinstance(checks, list) or any(not isinstance(c, str) or c not in CHECKS for c in checks):
        raise ValueError("acceptance.checks must be an explicit list of supported checks")
    if len(checks) != len(set(checks)):
        raise ValueError("Duplicate acceptance checks")
    stages = ["verify_input_identity", "resolve_constraints_and_criteria", "verify_runtime_compatibility",
              "load_workflow", "import_geometry", "local_sizing", "surface_mesh",
              "periodicity_if_required", "describe_geometry_and_boundaries", "create_update_regions",
              "update_existing_boundary_layers", "generate_requested_volume_family", "save"]
    return {"state": "planned", "runtime_verified": False, "job": job,
            "stages": stages, "requested_checks": checks,
            "execution_blockers": ["Live adapter is not implemented or verified in this package"],
            "validation": {c: "not_run" for c in sorted(CHECKS)}}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    try:
        result = plan(json.loads(args.job.read_text(encoding="utf-8")))
        text = json.dumps(result, ensure_ascii=False, indent=2) + "\n"
        if args.out:
            args.out.parent.mkdir(parents=True, exist_ok=True)
            with args.out.open("x", encoding="utf-8") as stream:
                stream.write(text)
        else:
            print(text, end="")
    except (OSError, ValueError, TypeError) as error:
        parser.exit(2, f"Planning failed: {error}\n")

if __name__ == "__main__":
    main()
