"""AM-04-03 offline checks for supplied synthetic point columns in round ducts.

Coordinates and distances are in mm. Arc coordinates are in a local xy plane
with the centre of curvature at the origin, starting on +x towards +y.
Columns are supplied in base-to-cap order. The module does not infer mesh
adjacency or provide whole-surface or global intersection evidence.
"""

import argparse
from dataclasses import dataclass
import json
import math
from pathlib import Path
import sys

INPUT_SCHEMA = "am0403.curved-input.v1"
OUTPUT_SCHEMA = "am0403.curved-report.v1"
LAYER_HEIGHTS_MM = (0.100, 0.120, 0.144)
TOTAL_MM = math.fsum(LAYER_HEIGHTS_MM)
HEIGHT_REL_TOL = 0.05
RIGID_TOL = 1e-10
DISTANCE_EPS_MM = 1e-10
ANGLE_EPS_RAD = 1e-12


def number(value, name):
    if type(value) not in (int, float) or abs(value) > 1e100 or not math.isfinite(value):
        raise ValueError(f"{name} must be a finite number in the supported range")
    return float(value)


def vector(value, name):
    if not isinstance(value, (list, tuple)) or len(value) != 3:
        raise ValueError(f"{name} must contain three coordinates")
    return tuple(number(item, name) for item in value)


def dot(a, b):
    return math.fsum(x * y for x, y in zip(a, b))


def subtract(a, b):
    return tuple(x - y for x, y in zip(a, b))


def cross(a, b):
    ax, ay, az = a
    bx, by, bz = b
    return (ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx)


@dataclass(frozen=True)
class Frame:
    origin: tuple
    axes: tuple

    @classmethod
    def parse(cls, value):
        if not isinstance(value, dict):
            raise ValueError("frame must be an object")
        origin = vector(value["origin_mm"], "origin_mm")
        axes = tuple(vector(axis, "axis") for axis in value["axes"])
        if (
            len(axes) != 3
            or any(abs(dot(a, b) - (i == j)) > RIGID_TOL
                   for i, a in enumerate(axes) for j, b in enumerate(axes))
            or abs(dot(cross(*axes[:2]), axes[2]) - 1) > RIGID_TOL
        ):
            raise ValueError("axes must be a right-handed orthonormal basis")
        return cls(origin, axes)

    def to_local(self, world):
        relative = subtract(world, self.origin)
        return tuple(dot(relative, axis) for axis in self.axes)


IDENTITY = Frame((0.0, 0.0, 0.0), ((1, 0, 0), (0, 1, 0), (0, 0, 1)))


class ProjectionError(ValueError):
    def __init__(self, code, outcome):
        super().__init__(code)
        self.code = code
        self.outcome = outcome


@dataclass(frozen=True)
class Projection:
    distance_mm: float
    root_mm: tuple
    inward_normal: tuple


@dataclass(frozen=True)
class RoundDuct:
    kind: str
    radius_mm: float
    length_mm: float | None
    bend_radius_mm: float | None
    sweep_rad: float | None
    frame: Frame

    @classmethod
    def parse(cls, value):
        if not isinstance(value, dict):
            raise ValueError("duct must be an object")
        radius = number(value["radius_mm"], "radius_mm")
        if radius <= 0:
            raise ValueError("radius_mm must be positive")
        frame = Frame.parse(value["frame"]) if "frame" in value else IDENTITY
        kind = value["kind"]
        if kind == "straight":
            length = number(value["length_mm"], "length_mm")
            if length <= 0:
                raise ValueError("length_mm must be positive")
            return cls(kind, radius, length, None, None, frame)
        if kind == "circular_bend":
            bend_radius = number(value["bend_radius_mm"], "bend_radius_mm")
            sweep = number(value["sweep_rad"], "sweep_rad")
            if bend_radius <= radius or not 0 < sweep < math.pi:
                raise ValueError("circular_bend requires R > a and a sweep in (0, pi)")
            return cls(kind, radius, None, bend_radius, sweep, frame)
        raise ValueError("only straight and circular_bend ducts are supported")

    def project_local(self, point):
        x, y, z = point
        if self.kind == "straight":
            if not DISTANCE_EPS_MM < z < self.length_mm - DISTANCE_EPS_MM:
                raise ProjectionError("end_or_outside_station_domain", "unknown")
            center = (0.0, 0.0, z)
        else:
            axis_radius = math.hypot(x, y)
            if axis_radius <= DISTANCE_EPS_MM:
                raise ProjectionError("nonunique_bend_station", "unknown")
            angle = math.atan2(y, x)
            if not ANGLE_EPS_RAD < angle < self.sweep_rad - ANGLE_EPS_RAD:
                raise ProjectionError("end_or_outside_station_domain", "unknown")
            center = (self.bend_radius_mm * x / axis_radius,
                      self.bend_radius_mm * y / axis_radius, 0.0)
        radial = subtract(point, center)
        radius = math.hypot(*radial)
        if radius <= DISTANCE_EPS_MM:
            raise ProjectionError("centerline_or_nonunique_wall_root", "fail")
        outward = tuple(component / radius for component in radial)
        root = tuple(c + self.radius_mm * direction for c, direction in zip(center, outward))
        return Projection(self.radius_mm - radius, root, tuple(-v for v in outward))

    def project(self, world):
        """Return a signed wall distance and the analytic root and normal in local axes."""
        return self.project_local(self.frame.to_local(vector(world, "point")))

    def offset_minima(self):
        """Smallest local factors over all wall angles and t in [0, TOTAL_MM]."""
        first = (self.radius_mm - TOTAL_MM) / self.radius_mm
        if self.bend_radius_mm is None:
            second = 1.0
        else:
            outer_radius = self.bend_radius_mm + self.radius_mm
            second = (outer_radius - TOTAL_MM) / outer_radius
        return first, second


def check_column(duct, points, root_tol, tangential_tol):
    violations = []
    unknowns = []
    layers = []
    if not isinstance(points, list) or len(points) != len(LAYER_HEIGHTS_MM) + 1:
        return {"violations": [{"code": "requires_base_and_three_caps"}],
                "unknowns": [], "layers": []}

    local = [duct.frame.to_local(vector(point, "column point")) for point in points]
    projections = []
    for index, point in enumerate(local):
        try:
            projection = duct.project_local(point)
        except ProjectionError as exc:
            issues = unknowns if exc.outcome == "unknown" else violations
            issues.append({"point": index, "code": exc.code})
            projections.append(None)
            continue
        projections.append(projection)
        if projection.distance_mm < -DISTANCE_EPS_MM:
            violations.append({"point": index, "code": "outside_fluid_side"})
        if index == 0 and abs(projection.distance_mm) > root_tol:
            violations.append({"point": index, "code": "base_off_target_wall"})

    base = projections[0]
    for index, target in enumerate(LAYER_HEIGHTS_MM, start=1):
        previous, current = projections[index - 1:index + 1]
        if previous is None or current is None or base is None:
            unknowns.append({"layer": index, "code": "layer_projection_unavailable"})
            continue
        height = current.distance_mm - previous.distance_mm
        step = subtract(local[index], local[index - 1])
        normal_step = dot(step, base.inward_normal)
        tangential_step = math.hypot(*(
            component - normal_step * normal
            for component, normal in zip(step, base.inward_normal)
        ))
        root_drift = math.dist(current.root_mm, base.root_mm)
        layers.append({
            "layer": index,
            "target_mm": target,
            "height_mm": height,
            "inward_normal_step_mm": normal_step,
            "tangential_step_mm": tangential_step,
            "wall_root_drift_mm": root_drift,
        })
        tolerance = target * HEIGHT_REL_TOL + DISTANCE_EPS_MM
        if abs(height - target) > tolerance:
            violations.append({"layer": index, "code": "layer_height_outside_tolerance"})
        if abs(normal_step - target) > tolerance:
            violations.append({"layer": index, "code": "wrong_normal_step"})
        if tangential_step > tangential_tol + DISTANCE_EPS_MM:
            violations.append({"layer": index, "code": "tangential_step_outside_tolerance"})
        if root_drift > root_tol + DISTANCE_EPS_MM:
            violations.append({"layer": index, "code": "wall_root_drift_outside_tolerance"})
    return {"violations": violations, "unknowns": unknowns, "layers": layers}


def check_gap(gap):
    """Check one supplied pairwise clearance bound, including contact."""
    clearance = number(gap["clearance_mm"], "clearance_mm")
    left = number(gap["left_offset_mm"], "left_offset_mm")
    right = number(gap["right_offset_mm"], "right_offset_mm")
    margin = number(gap["margin_mm"], "margin_mm")
    if min(clearance, margin) < 0 or min(left, right) < TOTAL_MM - DISTANCE_EPS_MM:
        raise ValueError("clearance and margin must be nonnegative and each wall must retain three layers")
    residual = clearance - math.fsum((left, right, margin))
    return {"clearance_mm": clearance, "residual_mm": residual,
            "outcome": "pass" if residual > DISTANCE_EPS_MM else "fail"}


def validate(document):
    """Check synthetic analytic evidence and report failures and unknowns separately."""
    if (document["schema"] != INPUT_SCHEMA or document["origin"] != "synthetic"
            or document["units"] != "mm"):
        raise ValueError("expected v1 synthetic coordinates in mm")
    duct = RoundDuct.parse(document["duct"])
    criteria = document["criteria"]
    root_tol = number(criteria["root_tolerance_mm"], "root_tolerance_mm")
    tangential_tol = number(criteria["tangential_tolerance_mm"], "tangential_tolerance_mm")
    factor_epsilon = number(criteria["factor_epsilon"], "factor_epsilon")
    if min(root_tol, tangential_tol) <= 0 or not 0 < factor_epsilon < 1:
        raise ValueError("distance tolerances must be positive and factor_epsilon in (0, 1)")
    if not isinstance(document["columns"], dict) or not document["columns"]:
        raise ValueError("columns must be a nonempty map of labelled point lists")
    columns = {label: check_column(duct, points, root_tol, tangential_tol)
               for label, points in document["columns"].items()}
    factors = duct.offset_minima()
    offset_ok = TOTAL_MM < duct.radius_mm and all(value > factor_epsilon for value in factors)
    supplied_gaps = document.get("gaps", {})
    if not isinstance(supplied_gaps, dict):
        raise ValueError("gaps must be a map of labelled clearance bounds")
    gaps = {label: check_gap(gap) for label, gap in supplied_gaps.items()}
    failed = (not offset_ok or any(c["violations"] for c in columns.values())
              or any(g["outcome"] == "fail" for g in gaps.values()))
    unknown = not gaps or any(c["unknowns"] for c in columns.values())
    return {
        "schema": OUTPUT_SCHEMA,
        "stage": "offline_preparation",
        "origin": "synthetic",
        "scope": "analytic_round_duct_and_supplied_vertex_columns",
        "outcome": "fail" if failed else "unknown" if unknown else "pass",
        "columns": columns,
        "offset": {"total_mm": TOTAL_MM, "minimum_tangential_factors": factors,
                   "factor_epsilon": factor_epsilon, "outcome": "pass" if offset_ok else "fail"},
        "gap_checks": {"outcome": ("unknown" if not gaps else
                                   "fail" if any(g["outcome"] == "fail" for g in gaps.values())
                                   else "pass"),
                       "supplied_pairs": gaps},
        "global_self_intersection": "unknown",
        "native_verification": "missing",
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="synthetic input JSON")
    args = parser.parse_args(argv)
    try:
        report = validate(json.loads(args.input.read_text(encoding="utf-8")))
        print(json.dumps(report, indent=2, allow_nan=False))
    except (OSError, ValueError, KeyError, TypeError) as exc:
        print(f"Invalid synthetic input: {exc}", file=sys.stderr)
        return 2
    return {"pass": 0, "fail": 1, "unknown": 3}[report["outcome"]]


if __name__ == "__main__":
    raise SystemExit(main())
