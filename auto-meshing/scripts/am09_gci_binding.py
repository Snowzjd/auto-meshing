"""Bind accepted native grid files to independently supplied metric observations.

The observations schema is am09-gci-observations/v1. Provide metric_origin
and a grids object keyed by fine, medium, and coarse. For synthetic inputs,
each row contains mesh_sha256 and metrics. For solver_verified inputs, each
row contains mesh_sha256 and a solver_receipt object with a relative path and
SHA-256. That receipt is an am09-solver-metrics/v1 JSON export with status
"pass", the mesh_sha256 and its metrics. The solver supplies the convergence
attestation; this tool verifies identities and reads the supplied metrics.

The resulting am09-gci-request/v1 has no local file paths. It records the
manifest, observation, and (where provided) solver receipt digests.
"""

import argparse
from hashlib import file_digest, sha256
import json
import math
from pathlib import Path, PurePosixPath
import re


LEVELS = ("fine", "medium", "coarse")
ORIGINS = ("solver_verified", "synthetic_verification_only")


def _object(value, label):
    if not isinstance(value, dict):
        raise ValueError(f"{label} must be a JSON object")
    return value


def _unique_keys(items):
    result = {}
    for key, value in items:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def _bad_constant(value):
    raise ValueError(f"invalid JSON number: {value}")


def _read(path):
    data = path.read_bytes()
    value = json.loads(data.decode("utf-8-sig"), object_pairs_hook=_unique_keys,
                       parse_constant=_bad_constant)
    return _object(value, path.name), sha256(data).hexdigest()


def _digest(value, label):
    if not isinstance(value, str) or re.fullmatch("[0-9a-fA-F]{64}", value) is None:
        raise ValueError(f"{label} must be a 64-character SHA-256")
    return value.lower()


def _artifact(root, relative, label):
    if (not isinstance(relative, str) or not relative or relative != relative.strip()
            or any(not part or part in (".", "..") for part in relative.split("/"))
            or any(char in relative for char in ("\\", ":", "\0"))):
        raise ValueError(f"{label} must be a relative path inside its receipt directory")
    path = (root / PurePosixPath(relative)).resolve(strict=True)
    if not path.is_file() or not path.is_relative_to(root):
        raise ValueError(f"{label} is outside its receipt directory or is not a file")
    return path


def _metrics(value, label):
    values = _object(value, label)
    if not values or any(not name.strip() for name in values):
        raise ValueError(f"{label} must contain named metrics")
    for name, number in values.items():
        try:
            valid = type(number) in (int, float) and math.isfinite(number)
        except OverflowError:
            valid = False
        if not valid:
            raise ValueError(f"{label}.{name} must be a finite number")
    return values


def _levels(value, label):
    levels = _object(value, label)
    if set(levels) != set(LEVELS):
        raise ValueError(f"{label} must have exactly fine, medium, and coarse grids")
    return levels


def _solver_metrics(observation, root, mesh, label):
    if set(observation) != {"mesh_sha256", "solver_receipt"}:
        raise ValueError(f"{label} must use a solver receipt for its metrics")
    reference = _object(observation["solver_receipt"], f"{label}.solver_receipt")
    if set(reference) != {"path", "sha256"}:
        raise ValueError(f"{label}.solver_receipt must contain path and sha256")
    expected = _digest(reference["sha256"], f"{label}.solver_receipt.sha256")
    receipt, actual = _read(_artifact(root, reference["path"], f"{label}.solver_receipt.path"))
    if actual != expected:
        raise ValueError(f"{label} solver receipt SHA-256 mismatch")
    if receipt.get("schema") != "am09-solver-metrics/v1" or receipt.get("status") != "pass":
        raise ValueError(f"{label} solver receipt must use am09-solver-metrics/v1 with status pass")
    if _digest(receipt.get("mesh_sha256"), f"{label} solver mesh_sha256") != mesh:
        raise ValueError(f"{label} solver receipt refers to another mesh")
    return _metrics(receipt.get("metrics"), f"{label} solver metrics"), actual


def bind_gci_request(triad_manifest, observations_file):
    """Verify raw mesh and observation identities and return the GCI request."""
    triad_path = Path(triad_manifest).resolve(strict=True)
    obs_path = Path(observations_file).resolve(strict=True)
    triad, triad_sha = _read(triad_path)
    obs, obs_sha = _read(obs_path)
    if triad.get("schema") != "am09-triad-manifest/v1" or triad.get("status") != "pass":
        raise ValueError("an accepted am09-triad-manifest/v1 is required")
    if obs.get("schema") != "am09-gci-observations/v1":
        raise ValueError("observations schema must be am09-gci-observations/v1")
    origin = obs.get("metric_origin")
    if origin not in ORIGINS:
        raise ValueError(f"metric_origin must be one of {', '.join(ORIGINS)}")
    grids = _levels(triad.get("grids"), "triad.grids")
    observed = _levels(obs.get("grids"), "observations.grids")
    result, source_digests = {}, {}
    request = {
        "schema": "am09-gci-request/v1",
        "metric_origin": origin,
        "grids": result,
        "binding": {"triad_manifest_sha256": triad_sha, "observations_sha256": obs_sha,
                    "mesh_files_verified": True},
    }
    if origin == "solver_verified":
        request["binding"]["solver_receipt_sha256_by_grid"] = source_digests
    if "safety_factor" in obs:
        request["safety_factor"] = obs["safety_factor"]

    seen_meshes = set()
    for level in LEVELS:
        row = _object(grids[level], f"triad.grids.{level}")
        observation = _object(observed[level], f"observations.grids.{level}")
        label = f"observations.grids.{level}"
        mesh = _digest(row.get("mesh_sha256"), f"triad.grids.{level}.mesh_sha256")
        if mesh in seen_meshes:
            raise ValueError("triad mesh identities must be distinct")
        seen_meshes.add(mesh)
        if _digest(observation.get("mesh_sha256"), f"{label}.mesh_sha256") != mesh:
            raise ValueError(f"{label} refers to another mesh")
        path = _artifact(triad_path.parent, row.get("mesh_file"), f"triad.grids.{level}.mesh_file")
        with path.open("rb") as source:
            if file_digest(source, "sha256").hexdigest() != mesh:
                raise ValueError(f"triad {level} saved mesh SHA-256 mismatch")
        if origin == "solver_verified":
            values, source_digests[level] = _solver_metrics(observation, obs_path.parent, mesh, label)
        else:
            if set(observation) != {"mesh_sha256", "metrics"}:
                raise ValueError(f"{label} synthetic observation must contain mesh_sha256 and metrics")
            values = _metrics(observation["metrics"], f"{label}.metrics")
        result[level] = {key: row[key] for key in ("label", "cell_count", "first_cell_height_m",
                                                  "domain_volume_m3", "dimension") if key in row}
        result[level]["dimension"] = row.get("dimension", triad.get("dimension", 3))
        result[level].update(mesh_sha256=mesh, metrics=values)

    return request


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("triad_manifest", type=Path)
    parser.add_argument("observations", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args(argv)
    try:
        request = bind_gci_request(args.triad_manifest, args.observations)
        output = json.dumps(request, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
        if args.out is None:
            print(output, end="")
        else:
            args.out.parent.mkdir(parents=True, exist_ok=True)
            with args.out.open("x", encoding="utf-8", newline="\n") as stream:
                stream.write(output)
    except (ValueError, OSError) as exc:
        parser.exit(2, f"am09_gci_binding: {exc}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
