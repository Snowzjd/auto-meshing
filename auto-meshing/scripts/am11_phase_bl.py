"""Screen a fixed-mass-flux property envelope before meshing.

Each state is a local smooth-wall surrogate used to size a candidate near-wall
stack. The calculation does not model phase slip, heat or mass transfer,
nucleation, or flow separation. Fluent quality thresholds are planning gates.
"""

import argparse
import json
import math
from pathlib import Path

from am08_bl_physics import REQUEST_SCHEMA as AM08_REQUEST_SCHEMA
from am08_bl_physics import calculate_boundary_layer


REQUEST_SCHEMA = "am11-phase-bl-request/v1"
RESULT_SCHEMA = "am11-phase-bl-result/v1"
PHYSICS_REGIMES = (
    "single_phase", "supercritical_variable_property", "phase_change_vof_or_boiling",
)
CURVATURE_WARNING_LIMIT = 0.25
CURVATURE_RISK_LIMIT = 0.50
SHARP_EDGE_LIMIT_DEG = 45.0
REQUIRED = {
    "schema", "physics_regime", "states", "hydraulic_diameter_m", "min_gap_m",
    "min_curvature_radius_m", "min_edge_angle_deg",
}
AM08_OPTIONS = {"target_y_plus", "layer_count", "growth_ratio", "correlation", "core_cell_size_m"}
STATE_REQUIRED = {"label", "density_kg_m3", "dynamic_viscosity_pa_s"}


def _positive(value, field):
    if type(value) not in (int, float):
        raise ValueError(f"{field} must be a finite positive number")
    try:
        value = float(value)
    except OverflowError as exc:
        raise ValueError(f"{field} exceeds the supported numeric range") from exc
    if not math.isfinite(value) or value <= 0.0:
        raise ValueError(f"{field} must be a finite positive number")
    return value


def _fields(value, required, optional, field):
    if not isinstance(value, dict) or any(not isinstance(key, str) for key in value):
        raise ValueError(f"{field} must be a JSON object")
    missing = required - value.keys()
    extra = value.keys() - required - optional
    if missing:
        raise ValueError(f"{field} missing fields: {', '.join(sorted(missing))}")
    if extra:
        raise ValueError(f"{field} contains unexpected fields: {', '.join(sorted(extra))}")


def _resolve_states(rows, mass_flux):
    if not isinstance(rows, list) or not rows:
        raise ValueError("states must be a nonempty list")
    states, provenance, labels = [], [], set()
    for index, row in enumerate(rows):
        prefix = f"states[{index}]"
        _fields(row, STATE_REQUIRED, {"velocity_m_s"}, prefix)
        label = row["label"]
        if not isinstance(label, str) or not label.strip() or label in labels:
            raise ValueError(f"{prefix}.label must be a unique nonempty string")
        labels.add(label)
        density = _positive(row["density_kg_m3"], f"{prefix}.density_kg_m3")
        if "velocity_m_s" in row:
            velocity = _positive(row["velocity_m_s"], f"{prefix}.velocity_m_s")
            actual_flux = _positive(density * velocity, f"{prefix} resolved mass flux")
            source = "explicit_override"
        else:
            if mass_flux is None:
                raise ValueError(f"{prefix} needs velocity_m_s or the request mass_flux_kg_m2_s")
            velocity = _positive(mass_flux / density, f"{prefix} mass-flux-derived velocity_m_s")
            actual_flux = mass_flux
            source = "mass_flux"
        states.append({**row, "density_kg_m3": density, "velocity_m_s": velocity})
        provenance.append({"velocity_source": source, "resolved_mass_flux_kg_m2_s": actual_flux})
    return states, provenance


def _curvature_check(stack, radius):
    ratio = _positive(stack / radius, "curvature thickness-to-radius ratio")
    if ratio >= CURVATURE_RISK_LIMIT:
        status = "curvature_collision_risk"
    elif ratio > CURVATURE_WARNING_LIMIT:
        status = "curvature_tight_warning"
    else:
        status = "pass"
    return {
        "status": status,
        "min_curvature_radius_m": radius,
        "thickness_to_radius": ratio,
        "thresholds": {
            "pass_at_or_below": CURVATURE_WARNING_LIMIT,
            "risk_at_or_above": CURVATURE_RISK_LIMIT,
            "ideal_concave_offset_focal_limit": 1.0,
        },
        "fluent_curvature_normal_angle_deg_range": [8.0, 12.0],
        "recommended_min_surface_size_m": _positive(radius / 4, "leading-edge surface size"),
        "interpretation": "Conservative size-only rule for a radius without curvature orientation. "
                          "Concave normal offsets may collapse; on a convex wall a small radius calls "
                          "for extra geometric resolution. Full offset validity also depends on topology.",
    }


def _fluent_gates(regime, baseline):
    demanding = regime != "single_phase"
    minimum = 0.15 if demanding else 0.10
    maximum_ratio = 2.5 if demanding else 3.0
    growth_bounds = [1.08, 1.20] if demanding else [1.05, 1.35]
    growth = baseline["growth_ratio"]
    core_ratio = baseline["core_to_top_ratio"]
    return {
        "status": "requires_native_validation",
        "backend": "fluent",
        "min_orthogonal_quality": minimum,
        "hard_min_orthogonal_quality": 0.10,
        "max_skewness": 0.85 if demanding else None,
        "max_core_to_top_ratio": maximum_ratio,
        "growth_ratio_range": growth_bounds,
        "observed_input_settings": {
            "growth_ratio": growth,
            "growth_ratio_status": "within_range" if growth_bounds[0] <= growth <= growth_bounds[1] else "outside_range",
            "core_to_top_ratio": core_ratio,
            "core_to_top_status": (
                "not_supplied" if core_ratio is None else
                "within_limit" if core_ratio <= maximum_ratio else "above_limit"
            ),
        },
        "scope": "Targets for native Fluent metrics. Gmsh Jacobian metrics are distinct; "
                 "flow stability and measured wall y+ require solver-side verification.",
    }


def calculate_phase_boundary_layer(request):
    """Resolve phase velocities, call the frozen AM08 calculator, and report prechecks."""
    _fields(request, REQUIRED, AM08_OPTIONS | {"mass_flux_kg_m2_s"}, "request")
    if request["schema"] != REQUEST_SCHEMA:
        raise ValueError(f"request schema must be {REQUEST_SCHEMA}")
    regime = request["physics_regime"]
    if regime not in PHYSICS_REGIMES:
        raise ValueError(f"physics_regime must be one of: {', '.join(PHYSICS_REGIMES)}")
    mass_flux = (_positive(request["mass_flux_kg_m2_s"], "mass_flux_kg_m2_s")
                 if "mass_flux_kg_m2_s" in request else None)
    radius = _positive(request["min_curvature_radius_m"], "min_curvature_radius_m")
    angle = _positive(request["min_edge_angle_deg"], "min_edge_angle_deg")
    if angle > 180.0:
        raise ValueError("min_edge_angle_deg must be at most 180 degrees")
    target = _positive(request.get("target_y_plus", 1.0), "target_y_plus")
    if target > 1.0:
        raise ValueError("target_y_plus must be at most 1 for the wall-resolved envelope")

    states, provenance = _resolve_states(request["states"], mass_flux)
    am08_request = {key: request[key] for key in sorted(AM08_OPTIONS) if key in request}
    am08_request.update(schema=AM08_REQUEST_SCHEMA, states=states,
                        hydraulic_diameter_m=request["hydraulic_diameter_m"], min_gap_m=request["min_gap_m"])
    baseline = calculate_boundary_layer(am08_request)
    curvature = _curvature_check(baseline["total_bl_thickness_m"], radius)
    sharp = angle < SHARP_EDGE_LIMIT_DEG
    sharp_check = {
        "status": "sharp_edge_stair_step_risk" if sharp else "pass",
        "min_edge_angle_deg": angle,
        "risk_below_deg": SHARP_EDGE_LIMIT_DEG,
        "recommended_min_proximity_cells_per_gap": 4,
        "recommended_local_monitoring": ["orthogonal_quality", "skewness", "layer_coverage"] if sharp else [],
    }
    gates = _fluent_gates(regime, baseline)
    settings = gates["observed_input_settings"]
    issues = []
    if baseline["status"] != "pass":
        issues.append("gap_collision_rejected" if baseline["status"] == "collision_rejected" else "gap_occupancy_warning")
    if curvature["status"] != "pass":
        issues.append(curvature["status"])
    if sharp:
        issues.append(sharp_check["status"])
    if settings["growth_ratio_status"] == "outside_range":
        issues.append("growth_ratio_outside_recommended_range")
    if settings["core_to_top_status"] == "above_limit":
        issues.append("core_to_top_ratio_above_recommended_limit")
    if baseline["status"] == "collision_rejected":
        status = "collision_rejected"
    elif curvature["status"] != "pass":
        status = curvature["status"]
    else:
        status = "warning" if issues else "pass"

    assumptions = [
        *baseline["assumptions"],
        "For states without an explicit velocity, U = G / rho at fixed assumed mass flux and local area.",
        "At fixed G and viscosity the smooth-wall model's first height is independent of density. "
        "Viscosity and Reynolds-dependent friction distinguish the state estimates.",
        "Phase states are planning surrogates. Slip and phase-change transport are outside this model.",
    ]
    if mass_flux is not None and any(item["velocity_source"] == "explicit_override" for item in provenance):
        assumptions.append("Explicit velocity overrides can have a different resolved mass flux from the request default.")
    return {
        **baseline,
        "schema": RESULT_SCHEMA,
        "status": status,
        "physics_regime": regime,
        "mass_flux_kg_m2_s": mass_flux,
        "states": [{**state, **source} for state, source in zip(baseline["states"], provenance)],
        "am08_boundary_layer": baseline,
        "curvature_check": curvature,
        "sharp_edge_check": sharp_check,
        "fluent_quality_gates": gates,
        "issues": issues,
        "assumptions": assumptions,
    }


def _unique_items(items):
    result = {}
    for key, value in items:
        if key in result:
            raise ValueError(f"duplicate key: {key}")
        result[key] = value
    return result


def _reject_constant(value):
    raise ValueError(f"invalid JSON number: {value}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("request", type=Path)
    parser.add_argument("--out", type=Path, help="Write JSON output to this path")
    args = parser.parse_args(argv)
    try:
        inputs = json.loads(args.request.read_text(encoding="utf-8-sig"), object_pairs_hook=_unique_items,
                            parse_constant=_reject_constant)
        report = json.dumps(calculate_phase_boundary_layer(inputs), ensure_ascii=False,
                            allow_nan=False, indent=2) + "\n"
        if args.out is None:
            print(report, end="")
        else:
            args.out.parent.mkdir(parents=True, exist_ok=True)
            args.out.write_text(report, encoding="utf-8")
    except (OSError, ValueError, ArithmeticError) as exc:
        parser.exit(2, f"am11_phase_bl: {exc}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
