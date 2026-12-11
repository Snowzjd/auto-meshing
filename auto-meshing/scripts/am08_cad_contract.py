"""Plan an external STEP/SCDOC job from declarations, without opening CAD.

Pass a job dictionary to plan_cad_job, or use the JSON CLI. Geometry paths are
relative to the job file directory. The optional SHA-256 is a declared identity
for a later importer to verify. A planned result describes the requested mesh,
named topology and quality gates; it does not certify backend capability.

contract_sha256 hashes normalized_job as UTF-8 JSON with sorted keys,
ensure_ascii=False, and compact separators. Domain and map insertion order does
not affect it. A physics group carries its computed result in physics_result;
collision rejection is retained in the plan and causes CLI exit 1. Invalid
input exits 2.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path
import re

from am06_backends import BACKENDS, UNIT_TO_M
from am08_bl_physics import calculate_boundary_layer


JOB_SCHEMA = "am08-cad-job/v1"
PLAN_SCHEMA = "am08-cad-plan/v1"

_MESH_FAMILIES = {
    "poly_hexcore": "Mixed mesh with a hexahedral core and polyhedral transition cells; near-wall treatment is specified separately.",
    "hexcore": "Hexahedral core with other cell types permitted at transitions and walls.",
    "polyhedral": "Polyhedral volume meshing without a required hexahedral core.",
    "all_hex": "Every volume cell must be hexahedral; mixed volume-cell meshes are excluded.",
}
_FORMAT_SUFFIXES = {"step": (".step", ".stp"), "scdoc": (".scdoc",)}
_PORT_ROLES = ("inlet", "outlet", "pressure_outlet", "symmetry")
_RESERVED_PATH_COMPONENTS = {
    "CON", "PRN", "AUX", "NUL", "CONIN$", "CONOUT$",
    *(f"{prefix}{digit}" for prefix in ("COM", "LPT") for digit in "123456789¹²³"),
}


def _object(value, label):
    if not isinstance(value, dict):
        raise ValueError(f"{label} must be an object")
    if any(not isinstance(key, str) for key in value):
        raise ValueError(f"{label} must have string keys")
    return value


def _fields(value, label, required, optional=()):
    result = _object(value, label)
    missing = set(required) - result.keys()
    extra = result.keys() - set(required) - set(optional)
    if missing:
        raise ValueError(f"{label} missing fields: {', '.join(sorted(missing))}")
    if extra:
        raise ValueError(f"{label} has unexpected fields: {', '.join(sorted(extra))}")
    return result


def _choice(value, label, allowed):
    if not isinstance(value, str) or value not in allowed:
        raise ValueError(f"{label} must be one of: {', '.join(allowed)}")
    return value


def _name(value, label):
    if (not isinstance(value, str) or not value or value != value.strip()
            or any(ord(char) < 32 or ord(char) == 127 for char in value)):
        raise ValueError(f"{label} must be a nonempty name without padding or control characters")
    return value


def _number(value, label):
    if type(value) not in (int, float):
        raise ValueError(f"{label} must be a finite number")
    try:
        value = float(value)
    except OverflowError as exc:
        raise ValueError(f"{label} must be a finite number") from exc
    if not math.isfinite(value):
        raise ValueError(f"{label} must be a finite number")
    return 0.0 if value == 0.0 else value


def _positive(value, label):
    value = _number(value, label)
    if value <= 0.0:
        raise ValueError(f"{label} must be positive")
    return value


def _vector(value, label):
    if not isinstance(value, (list, tuple)) or len(value) != 3:
        raise ValueError(f"{label} must contain exactly three coordinates")
    return [_number(item, f"{label}[{index}]") for index, item in enumerate(value)]


def _path(value):
    path = _name(value, "geometry.path").replace("\\", "/")
    parts = path.split("/")
    if any(
        part in ("", "..") or part.endswith((".", " "))
        or any(char in '<>:"|?*' for char in part)
        or part.split(".", 1)[0].rstrip().upper() in _RESERVED_PATH_COMPONENTS
        for part in parts if part != "."
    ) or not any(part != "." for part in parts):
        raise ValueError("geometry.path must be a portable relative path without traversal")
    return "/".join(part for part in parts if part != ".")


def _geometry(record):
    record = _fields(record, "geometry", ("path", "source_unit", "format"), ("sha256",))
    path = _path(record["path"])
    unit = _choice(record["source_unit"], "geometry.source_unit", UNIT_TO_M)
    fmt = _choice(record["format"], "geometry.format", _FORMAT_SUFFIXES)
    if not path.lower().endswith(_FORMAT_SUFFIXES[fmt]):
        raise ValueError(f"geometry.path extension must match geometry.format '{fmt}'")
    result = {"path": path, "source_unit": unit, "format": fmt}
    if "sha256" in record:
        digest = record["sha256"]
        if not isinstance(digest, str) or re.fullmatch(r"[0-9a-fA-F]{64}", digest) is None:
            raise ValueError("geometry.sha256 must contain 64 hexadecimal characters")
        result["sha256"] = digest.lower()
    return result


def normalize_domains(value):
    """Return a sorted domain inventory and matching name-to-kind map."""
    if not isinstance(value, list) or not value:
        raise ValueError("domains must be a nonempty list")
    kinds = {}
    for index, row in enumerate(value):
        label = f"domains[{index}]"
        row = _fields(row, label, ("name", "kind"))
        name = _name(row["name"], f"{label}.name")
        if name in kinds:
            raise ValueError(f"duplicate domain name: {name}")
        kinds[name] = _choice(row["kind"], f"{label}.kind", ("fluid", "solid"))
    if "fluid" not in kinds.values():
        raise ValueError("domains must declare at least one fluid domain")
    return [{"name": name, "kind": kinds[name]} for name in sorted(kinds)], kinds


def _domain(value, label, kinds, fluid_only=False):
    name = _name(value, label)
    if name not in kinds:
        raise ValueError(f"{label} must name a declared domain")
    if fluid_only and kinds[name] != "fluid":
        raise ValueError(f"{label} must name a declared fluid domain")
    return name


def _ports(value, kinds):
    result = {}
    for key, row in _object(value, "ports").items():
        label = f"ports.{_name(key, 'port name')}"
        row = _fields(row, label, ("domain", "role"))
        result[key] = {
            "domain": _domain(row["domain"], f"{label}.domain", kinds, fluid_only=True),
            "role": _choice(row["role"], f"{label}.role", _PORT_ROLES),
        }
    return result


def normalize_interfaces(value, domain_kinds):
    """Validate named interface declarations for the planner and inspector."""
    result = {}
    for key, row in _object(value, "interfaces").items():
        label = f"interfaces.{_name(key, 'interface name')}"
        row = _fields(row, label, ("left_domain", "right_domain", "conformal"))
        left = _domain(row["left_domain"], f"{label}.left_domain", domain_kinds)
        right = _domain(row["right_domain"], f"{label}.right_domain", domain_kinds)
        if left == right:
            raise ValueError(f"{label} must connect different domains")
        if type(row["conformal"]) is not bool:
            raise ValueError(f"{label}.conformal must be a boolean")
        result[key] = {"left_domain": left, "right_domain": right, "conformal": row["conformal"]}
    return result


def normalize_periodic_transform(value, label="transform"):
    """Validate a rigid transform and express its rotation axis as a unit vector."""
    value = _object(value, label)
    kind = _choice(value.get("kind"), f"{label}.kind", ("translation", "rotation"))
    if kind == "translation":
        _fields(value, label, ("kind", "vector_m"))
        vector = _vector(value["vector_m"], f"{label}.vector_m")
        if not any(vector):
            raise ValueError(f"{label}.vector_m must be nonzero")
        return {"kind": kind, "vector_m": vector}

    _fields(value, label, ("kind", "axis_point_m", "axis_dir", "angle_deg"))
    point = _vector(value["axis_point_m"], f"{label}.axis_point_m")
    axis = _vector(value["axis_dir"], f"{label}.axis_dir")
    scale = max(map(abs, axis))
    if scale == 0.0:
        raise ValueError(f"{label}.axis_dir must be nonzero")
    # Preserve serialized unit axes across a re-plan; repeated division can
    # otherwise change the last floating-point bit and the contract hash.
    if abs(math.hypot(*axis) - 1.0) <= 4 * math.ulp(1.0):
        unit_axis = axis
    else:
        scaled = [component / scale for component in axis]
        norm = math.hypot(*scaled)
        unit_axis = [0.0 if component == 0.0 else component / norm for component in scaled]
    angle = math.remainder(_number(value["angle_deg"], f"{label}.angle_deg"), 360.0)
    if angle == 0.0:
        raise ValueError(f"{label}.angle_deg must not be a multiple of 360 degrees")
    return {"kind": kind, "axis_point_m": point, "axis_dir": unit_axis,
            "angle_deg": 180.0 if angle == -180.0 else angle}


def normalize_periodic_pair(value, label, domain_kinds):
    """Validate one named pair against the declared domains."""
    value = _fields(value, label, ("domain", "source_boundary", "target_boundary",
                                   "transform", "tolerance_m"))
    domain = _domain(value["domain"], f"{label}.domain", domain_kinds)
    source = _name(value["source_boundary"], f"{label}.source_boundary")
    target = _name(value["target_boundary"], f"{label}.target_boundary")
    if source == target:
        raise ValueError(f"{label} source and target boundaries must differ")
    return {
        "domain": domain, "source_boundary": source, "target_boundary": target,
        "transform": normalize_periodic_transform(value["transform"], f"{label}.transform"),
        "tolerance_m": _positive(value["tolerance_m"], f"{label}.tolerance_m"),
    }


def _periodic_pairs(value, kinds):
    return {
        key: normalize_periodic_pair(row, f"periodic_pairs.{_name(key, 'periodic pair name')}", kinds)
        for key, row in _object(value, "periodic_pairs").items()
    }


def _explicit_heights(value, label):
    if not isinstance(value, list) or not 3 <= len(value) <= 25:
        raise ValueError(f"{label} must contain 3 to 25 positive layer heights")
    result = [_positive(height, f"{label}[{i}]") for i, height in enumerate(value)]
    try:
        math.fsum(result)
    except OverflowError as exc:
        raise ValueError(f"{label} total height must be finite") from exc
    return result


def _normalized_bl_request(result):
    """Store effective sizing inputs with defaults and state velocities resolved."""
    fields = ("target_y_plus", "layer_count", "growth_ratio", "correlation",
              "hydraulic_diameter_m", "min_gap_m")
    state_fields = ("label", "density_kg_m3", "dynamic_viscosity_pa_s", "velocity_m_s")
    normalized = {
        "schema": "am08-bl-request/v1",
        "states": [{key: row[key] for key in state_fields} for row in result["states"]],
        **{key: result[key] for key in fields},
    }
    if result["core_cell_size_m"] is not None:
        normalized["core_cell_size_m"] = result["core_cell_size_m"]
    return normalized


def _boundary_layers(value, kinds):
    normalized, compiled, rejected = {}, {}, []
    for key, row in sorted(_object(value, "boundary_layers").items()):
        label = f"boundary_layers.{_name(key, 'boundary layer group name')}"
        row = _object(row, label)
        mode = _choice(row.get("mode"), f"{label}.mode", ("explicit", "physics"))
        payload = "target_heights_m" if mode == "explicit" else "bl_request"
        _fields(row, label, ("domain", "mode", payload), ("relative_tolerance",))
        domain = _domain(row["domain"], f"{label}.domain", kinds, fluid_only=True)
        tolerance = _number(row.get("relative_tolerance", 0.05), f"{label}.relative_tolerance")
        if tolerance < 0.0:
            raise ValueError(f"{label}.relative_tolerance must be nonnegative")
        base = {"domain": domain, "mode": mode, "relative_tolerance": tolerance}
        if mode == "explicit":
            heights = _explicit_heights(row[payload], f"{label}.{payload}")
            normalized[key] = {**base, "target_heights_m": heights}
            compiled[key] = normalized[key].copy()
            continue
        try:
            physics = calculate_boundary_layer(row[payload])
        except (ValueError, ArithmeticError) as exc:
            raise ValueError(f"{label}.bl_request: {exc}") from exc
        normalized[key] = {**base, "bl_request": _normalized_bl_request(physics)}
        compiled[key] = {**base, "target_heights_m": physics["target_heights_m"],
                         "physics_result": physics}
        if physics["status"] == "collision_rejected":
            rejected.append({"group": key, "reason": "collision_rejected"})
    return normalized, compiled, rejected


def _quality_gates(value):
    record = _fields(value, "quality_gates", ("backend", "thresholds"))
    backend = _choice(record["backend"], "quality_gates.backend", ("fluent", "gmsh"))
    allowed = BACKENDS[backend]["metrics"]
    thresholds = _object(record["thresholds"], "quality_gates.thresholds")
    if not thresholds:
        raise ValueError("quality_gates.thresholds must declare at least one native metric")
    normalized, rules = {}, {}
    for name, threshold in thresholds.items():
        if name not in allowed:
            raise ValueError(
                f"quality_gates.thresholds.{name} is not a supported native {backend} metric"
            )
        label = f"quality_gates.thresholds.{name}"
        threshold = _number(threshold, label)
        low, high = allowed[name]["physical_bounds"]
        if not low <= threshold <= high:
            raise ValueError(f"{label} must be within the native range [{low}, {high}]")
        normalized[name] = threshold
        rules[name] = {"direction": allowed[name]["direction"], "units": allowed[name]["units"]}
    return {"backend": backend, "thresholds": normalized}, rules


def plan_cad_job(job):
    """Return an am08-cad-plan/v1 dict for a valid or collision-rejected job."""
    job = _fields(job, "job", ("schema", "geometry", "mesh_family", "domains", "quality_gates"),
                  ("ports", "interfaces", "periodic_pairs", "boundary_layers", "description"))
    _choice(job["schema"], "schema", (JOB_SCHEMA,))
    if "description" in job and not isinstance(job["description"], str):
        raise ValueError("description must be a string")
    geometry = _geometry(job["geometry"])
    family = _choice(job["mesh_family"], "mesh_family", _MESH_FAMILIES)
    domains, kinds = normalize_domains(job["domains"])
    quality_gates, metric_rules = _quality_gates(job["quality_gates"])
    declared_layers, resolved_layers, rejections = _boundary_layers(job.get("boundary_layers", {}), kinds)

    normalized_job = {
        "schema": JOB_SCHEMA,
        "geometry": geometry,
        "mesh_family": family,
        "domains": domains,
        "ports": _ports(job.get("ports", {}), kinds),
        "interfaces": normalize_interfaces(job.get("interfaces", {}), kinds),
        "periodic_pairs": _periodic_pairs(job.get("periodic_pairs", {}), kinds),
        "boundary_layers": declared_layers,
        "quality_gates": quality_gates,
    }
    encoded = json.dumps(normalized_job, sort_keys=True, ensure_ascii=False,
                         allow_nan=False, separators=(",", ":")).encode("utf-8")
    return {
        **normalized_job,
        "schema": PLAN_SCHEMA,
        "normalized_job": normalized_job,
        "contract_sha256": hashlib.sha256(encoded).hexdigest(),
        "status": "rejected" if rejections else "planned",
        "rejections": rejections,
        "geometry": {**geometry, "meters_per_source_unit": UNIT_TO_M[geometry["source_unit"]]},
        "mesh_family_semantics": _MESH_FAMILIES[family],
        "boundary_layers": resolved_layers,
        "quality_gates": {**quality_gates, "metric_rules": metric_rules},
    }


def _reject_json_constant(literal):
    raise ValueError(f"{literal} is not a valid JSON number")


def _unique_json_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("job", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args(argv)
    try:
        job = json.loads(args.job.read_text(encoding="utf-8-sig"),
                         parse_constant=_reject_json_constant, object_pairs_hook=_unique_json_keys)
        result = plan_cad_job(job)
        output = json.dumps(result, ensure_ascii=False, allow_nan=False, indent=2) + "\n"
        if args.out is None:
            print(output, end="")
        else:
            args.out.parent.mkdir(parents=True, exist_ok=True)
            args.out.write_text(output, encoding="utf-8")
    except (OSError, ValueError, ArithmeticError) as exc:
        parser.exit(2, f"am08_cad_contract: {exc}\n")
    return 1 if result["status"] == "rejected" else 0


if __name__ == "__main__":
    raise SystemExit(main())
