"""Estimate SST k-omega first-cell heights and screen for two-sided gap crowding.

Each state supplies consistent SI inputs. Smooth-wall correlations estimate local
wall shear from constant-property flows; the state envelope is a sizing estimate
and does not resolve real-fluid property gradients or certify the resulting y+.
"""

import argparse
import json
import math
from pathlib import Path


REQUEST_SCHEMA = "am08-bl-request/v1"
RESULT_SCHEMA = "am08-bl-result/v1"
MIN_LAYERS = 3
MAX_LAYERS = 25
MIN_GROWTH = 1.05
MAX_GROWTH = 1.35
PASS_OCCUPANCY = 0.45
REJECT_OCCUPANCY = 0.70
CORE_RATIO_LIMIT = 3.0

CORRELATIONS = {
    "petukhov": "f_D = (0.790 ln(Re) - 1.64)^-2; smooth internal flow",
    "blasius": "f_D = 0.3164 Re^-0.25; smooth internal flow",
    "gnielinski_smooth": "f_D = (1.8 log10(Re) - 1.5)^-2; smooth internal flow",
    "flat_plate_schlichting": (
        "C_f = (2 log10(Re) - 0.65)^-2.3; smooth flat plate, mean skin-friction form; "
        "uses hydraulic diameter as a proxy for the plate length"
    ),
}
CORRELATION_RANGES = {
    "petukhov": (10_000, 5_000_000),
    "blasius": (4_000, 100_000),
    "gnielinski_smooth": (3_000, 5_000_000),
    "flat_plate_schlichting": (500_000, 1_000_000_000),
}


def _positive(value, name):
    if type(value) not in (int, float):
        raise ValueError(f"{name} must be a finite positive number")
    try:
        value = float(value)
    except OverflowError as exc:
        raise ValueError(f"{name} exceeds the supported numeric range") from exc
    if not math.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be a finite positive number")
    return value


def _state_inputs(raw, index, default_velocity):
    name = f"states[{index}]"
    if not isinstance(raw, dict):
        raise ValueError(f"{name} must be an object")
    label = raw.get("label")
    if not isinstance(label, str) or not label.strip():
        raise ValueError(f"{name}.label must be a nonempty string")
    return {
        "label": label,
        "density_kg_m3": _positive(raw.get("density_kg_m3"), f"{name}.density_kg_m3"),
        "dynamic_viscosity_pa_s": _positive(
            raw.get("dynamic_viscosity_pa_s"), f"{name}.dynamic_viscosity_pa_s"
        ),
        "velocity_m_s": _positive(
            raw.get("velocity_m_s", default_velocity), f"{name}.velocity_m_s"
        ),
    }


def _friction_factors(reynolds, correlation):
    """Return Darcy factor, Fanning coefficient and the model used."""
    if reynolds < 2300:
        return 64 / reynolds, 16 / reynolds, "laminar_16_over_re"
    if correlation == "flat_plate_schlichting":
        fanning = (2 * math.log10(reynolds) - 0.65) ** -2.3
        return 4 * fanning, fanning, correlation
    if correlation == "petukhov":
        darcy = (0.790 * math.log(reynolds) - 1.64) ** -2
    elif correlation == "blasius":
        darcy = 0.3164 * reynolds ** -0.25
    else:  # gnielinski_smooth
        darcy = (1.8 * math.log10(reynolds) - 1.5) ** -2
    return darcy, darcy / 4, correlation


def _evaluate_state(state, diameter, target, correlation, warnings):
    label = state["label"]
    density = state["density_kg_m3"]
    viscosity = state["dynamic_viscosity_pa_s"]
    velocity = state["velocity_m_s"]
    reynolds = _positive(density * velocity * diameter / viscosity, f"{label}: Reynolds number")
    darcy, fanning, model = _friction_factors(reynolds, correlation)
    _positive(darcy, f"{label}: Darcy friction factor")
    _positive(fanning, f"{label}: Fanning skin-friction coefficient")
    if model != "laminar_16_over_re":
        low, high = CORRELATION_RANGES[model]
        if not low <= reynolds <= high:
            warnings.append(
                f"{label}: Re is outside the nominal {model} range "
                f"[{low}, {high}]; the estimate is extrapolated."
            )
    shear = _positive(
        0.5 * fanning * density * velocity * velocity, f"{label}: wall shear stress"
    )
    friction_velocity = _positive(math.sqrt(shear / density), f"{label}: friction velocity")
    centroid = _positive(
        target * (viscosity / density) / friction_velocity, f"{label}: first cell centroid"
    )
    height = _positive(2 * centroid, f"{label}: first cell height")
    return {
        **state,
        "reynolds_number": reynolds,
        "friction_model": model,
        "darcy_friction_factor": darcy,
        "fanning_skin_friction_cf": fanning,
        "wall_shear_stress_pa": shear,
        "friction_velocity_m_s": friction_velocity,
        "first_cell_centroid_m": centroid,
        "first_cell_height_m": height,
    }


def _stack(height, count, growth, gap):
    heights = [height * growth ** i for i in range(count)]
    total = _positive(math.fsum(heights), "boundary layer total height")
    occupied = _positive(2 * (total / gap), "gap occupancy ratio")
    remaining = (gap - total) - total
    if not math.isfinite(remaining):
        raise ValueError("remaining core gap exceeds the supported numeric range")
    return {
        "layer_count": count,
        "growth_ratio": growth,
        "target_heights_m": heights,
        "top_layer_height_m": heights[-1],
        "total_bl_thickness_m": total,
        "gap_occupancy_ratio": occupied,
        "remaining_core_gap_m": remaining,
    }


def _gap_status(occupied, core_gap):
    if occupied > REJECT_OCCUPANCY or core_gap <= 0:
        return "collision_rejected"
    if occupied > PASS_OCCUPANCY:
        return "warning"
    return "pass"


def _recommend(height, count, growth, gap):
    """Keep first height fixed, trying fewer layers before reducing growth."""
    for candidate_count in range(count - 1, MIN_LAYERS - 1, -1):
        candidate = _stack(height, candidate_count, growth, gap)
        if candidate["gap_occupancy_ratio"] <= PASS_OCCUPANCY:
            return {"status": "available", "first_cell_height_m": height, **candidate}

    for candidate_count in range(count, MIN_LAYERS - 1, -1):
        candidate = _stack(height, candidate_count, MIN_GROWTH, gap)
        if candidate["gap_occupancy_ratio"] > PASS_OCCUPANCY:
            continue
        low, high = MIN_GROWTH, growth
        for _ in range(48):
            middle = (low + high) / 2
            trial = _stack(height, candidate_count, middle, gap)
            if trial["gap_occupancy_ratio"] <= PASS_OCCUPANCY:
                low, candidate = middle, trial
            else:
                high = middle
        return {"status": "available", "first_cell_height_m": height, **candidate}

    minimum = _stack(height, MIN_LAYERS, MIN_GROWTH, gap)
    return {
        "status": "infeasible",
        "first_cell_height_m": height,
        "layer_count": MIN_LAYERS,
        "growth_ratio": MIN_GROWTH,
        "minimum_gap_occupancy_ratio": minimum["gap_occupancy_ratio"],
        "message": "No permitted layer count and growth ratio meet the 0.45 occupancy limit.",
    }


def calculate_boundary_layer(request):
    """Validate an am08-bl-request/v1 mapping and return an am08-bl-result/v1 dict."""
    if not isinstance(request, dict) or request.get("schema") != REQUEST_SCHEMA:
        raise ValueError(f"request schema must be {REQUEST_SCHEMA}")
    states = request.get("states")
    if not isinstance(states, list) or not states:
        raise ValueError("states must be a nonempty list")
    default_velocity = (
        _positive(request["velocity_m_s"], "velocity_m_s")
        if "velocity_m_s" in request else None
    )
    diameter = _positive(request.get("hydraulic_diameter_m"), "hydraulic_diameter_m")
    gap = _positive(request.get("min_gap_m"), "min_gap_m")
    target = _positive(request.get("target_y_plus", 1.0), "target_y_plus")
    if target > 5:
        raise ValueError("target_y_plus must be in (0, 5]")
    count = request.get("layer_count", 12)
    if type(count) is not int or not MIN_LAYERS <= count <= MAX_LAYERS:
        raise ValueError(f"layer_count must be an integer in [{MIN_LAYERS}, {MAX_LAYERS}]")
    growth = _positive(request.get("growth_ratio", 1.15), "growth_ratio")
    if not MIN_GROWTH <= growth <= MAX_GROWTH:
        raise ValueError(f"growth_ratio must be in [{MIN_GROWTH}, {MAX_GROWTH}]")
    correlation = request.get("correlation", "petukhov")
    if not isinstance(correlation, str) or correlation not in CORRELATIONS:
        raise ValueError(f"correlation must be one of: {', '.join(CORRELATIONS)}")
    core_size = (
        _positive(request["core_cell_size_m"], "core_cell_size_m")
        if "core_cell_size_m" in request else None
    )

    warnings = []
    if target > 1:
        warnings.append("The requested target_y_plus exceeds the SST wall-resolved design target of 1.")
    results = [
        _evaluate_state(_state_inputs(raw, i, default_velocity), diameter, target, correlation, warnings)
        for i, raw in enumerate(states)
    ]
    controlling_index = min(range(len(results)), key=lambda i: results[i]["first_cell_height_m"])
    controlling = results[controlling_index]
    height = controlling["first_cell_height_m"]
    try:
        stack = _stack(height, count, growth, gap)
    except OverflowError as exc:
        raise ValueError("boundary layer total height exceeds the supported numeric range") from exc
    status = _gap_status(stack["gap_occupancy_ratio"], stack["remaining_core_gap_m"])
    core_ratio = None
    if core_size is not None:
        core_ratio = _positive(core_size / stack["top_layer_height_m"], "core_to_top_ratio")
        if core_ratio > CORE_RATIO_LIMIT:
            warnings.append("core_to_top_ratio exceeds 3.0; review the transition into the core mesh.")
    assumptions = [
        "Steady smooth-wall sizing from constant-property states; the limiting height is the "
        "smallest across the supplied states.",
        "The first-cell centroid is assumed to be halfway through the cell height.",
        "Laminar states use f_D = 64/Re and C_f = 16/Re as the smooth circular pipe approximation.",
        "The wall shear stress uses tau_w = C_f*rho*U^2/2 with the Fanning coefficient C_f = f_D/4.",
        "The gap screen assumes equal layer stacks advancing from two facing walls.",
    ]
    if correlation == "flat_plate_schlichting":
        assumptions.append(
            "Schlichting uses mean flat-plate skin friction with hydraulic diameter as a proxy "
            "for streamwise plate length; use it only as a screening estimate."
        )
    return {
        "schema": RESULT_SCHEMA,
        "status": status,
        "correlation": correlation,
        "correlation_formula": CORRELATIONS[correlation],
        "target_y_plus": target,
        "hydraulic_diameter_m": diameter,
        "min_gap_m": gap,
        "states": results,
        "governing_state_index": controlling_index,
        "governing_state_label": controlling["label"],
        "reynolds_number": controlling["reynolds_number"],
        "darcy_friction_factor": controlling["darcy_friction_factor"],
        "fanning_skin_friction_cf": controlling["fanning_skin_friction_cf"],
        "first_cell_centroid_m": controlling["first_cell_centroid_m"],
        "first_cell_height_m": height,
        **stack,
        "core_cell_size_m": core_size,
        "core_to_top_ratio": core_ratio,
        "warnings": warnings,
        "assumptions": assumptions,
        "recommendation": None if status == "pass" else _recommend(height, count, growth, gap),
    }


def _reject_json_constant(literal):
    raise ValueError(f"{literal} is not a valid JSON number")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("request", type=Path, help="am08-bl-request/v1 JSON file")
    parser.add_argument("--out", type=Path, help="result JSON file (default: stdout)")
    args = parser.parse_args(argv)
    try:
        request = json.loads(
            args.request.read_text(encoding="utf-8-sig"),
            parse_constant=_reject_json_constant,
        )
        result = calculate_boundary_layer(request)
        report = json.dumps(result, ensure_ascii=False, allow_nan=False, indent=2) + "\n"
        if args.out is None:
            print(report, end="")
        else:
            args.out.parent.mkdir(parents=True, exist_ok=True)
            args.out.write_text(report, encoding="utf-8")
    except (OSError, ValueError, ArithmeticError) as exc:
        parser.exit(2, f"am08_bl_physics: {exc}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
