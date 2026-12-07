"""Evaluate independent strict layer and geometry-aware Fluent CFD mesh gates.

Callers provide the clean native Solver reopen and native Meshing skewness
measurements, a complete HDF boundary census, and one row for every wall face.
The six-layer verdict in each row must come from a separate topology/height
inspector using ±5% and the same target heights. First heights are bounds
across the face. Distances come from a CAD-based definition fixed before any
layer results are inspected. The two SHA-256 values bind that external
evidence; the caller is responsible for verifying the files they identify.
"""

from collections import Counter
from collections.abc import Mapping
import math
import re
import sys
from statistics import median


SCHEMA = "am11-fluent-cfd-gate/v1"
CELL_LIMIT = 1_000_000
MINIMUM_OQ = 0.15
PREFERRED_OQ = 0.20
MAXIMUM_SKEWNESS = 0.85
MINIMUM_MEASURABLE = 0.995
BULK_STRICT_MINIMUM = 0.90
BULK_FIRST_HEIGHT_MINIMUM = 0.99
SINGULAR_FIRST_HEIGHT_MINIMUM = 0.98
FIRST_HEIGHT_UPPER_RATIO = 1.05
SINGULAR_MEDIAN_FLOOR_RATIO = 0.50
SHARP_ANGLE_LIMIT_DEG = 45.0
STRICT_RELATIVE_TOLERANCE = 0.05
_SHA256 = re.compile(r"[0-9a-fA-F]{64}")
_LAYER_STATUSES = frozenset({"verified", "violated", "unknown"})


def _finite(value, lower=0, upper=math.inf):
    return type(value) in (int, float) and lower <= value <= min(upper, sys.float_info.max)


def _positive(value):
    return _finite(value) and value > 0


def _integer(value, expected):
    return type(value) is int and value == expected


def _names(value):
    if not isinstance(value, (tuple, list, set, frozenset, Mapping)):
        return frozenset()
    if any(not isinstance(name, str) or not name or name.strip() != name for name in value):
        return frozenset()
    names = frozenset(value)
    return names if len(names) == len(value) else frozenset()


def _boundary_census(topology, wall_counts):
    expected = _names(topology.get("expected_boundaries"))
    walls = (_names(topology.get("expected_wall_zones")) if "expected_wall_zones" in topology
             else expected - {"inlet", "outlet"})
    census = topology.get("boundary_face_census")
    names_ok = (
        bool(expected) and isinstance(census, Mapping) and set(census) == expected
        and all(type(count) is int and count > 0 for count in census.values())
    )
    walls_ok = (
        names_ok and bool(walls) and walls <= expected and set(wall_counts) == walls
        and all(wall_counts[name] == census[name] for name in walls)
    )
    return names_ok, walls_ok


def _feature_basis(geometry):
    if not isinstance(geometry, Mapping):
        return {}, {}, False
    features = geometry.get("features")
    thickness = geometry.get("boundary_layer_thickness_m")
    valid = (
        geometry.get("basis_predeclared") is True and _positive(thickness)
        and all(isinstance(geometry.get(key), str) and _SHA256.fullmatch(geometry[key])
                for key in ("cad_sha256", "definition_sha256"))
        and isinstance(features, (tuple, list)) and bool(features)
    )
    if not valid:
        return {}, {}, False
    declared = {}
    qualifying = {}
    for feature in features:
        if not isinstance(feature, Mapping):
            return {}, {}, False
        identifier = feature.get("id")
        neighborhood = feature.get("neighborhood_m")
        if (not isinstance(identifier, str) or not identifier or identifier.strip() != identifier
                or identifier in declared or not _positive(neighborhood)):
            return {}, {}, False
        kind = feature.get("kind")
        if kind == "sharp_edge":
            measurement = feature.get("measured_angle_deg")
            if not _finite(measurement, 0, 180):
                return {}, {}, False
            qualified = measurement < SHARP_ANGLE_LIMIT_DEG
        elif kind == "curvature":
            measurement = feature.get("measured_radius_m")
            if not _positive(measurement):
                return {}, {}, False
            qualified = measurement < thickness
        else:
            return {}, {}, False
        declared[identifier] = neighborhood
        if qualified:
            qualifying[identifier] = neighborhood
    return declared, qualifying, bool(qualifying)


def _wall_rows(faces, strict_minimum, strict_maximum):
    for face in faces:
        if not isinstance(face, Mapping):
            raise ValueError("Each wall face must be an object")
        name, area, status = (face.get(key) for key in ("zone", "area_m2", "strict_status"))
        if not isinstance(name, str) or not name or name.strip() != name or not _positive(area):
            raise ValueError("Each wall face must have a zone and a positive finite area_m2")
        if not isinstance(status, str) or status not in _LAYER_STATUSES:
            raise ValueError("Each strict_status must be verified, violated, or unknown")
        if "first_height_min_m" not in face or "first_height_max_m" not in face:
            raise ValueError("Each wall face needs both first-height fields")
        lower, upper = face["first_height_min_m"], face["first_height_max_m"]
        if lower is not None or upper is not None:
            if not (_positive(lower) and _positive(upper) and lower <= upper):
                raise ValueError("First-height bounds must be ordered positive lengths, or both null")
        if status == "verified":
            if lower is None:
                raise ValueError("A verified wall face requires first-height evidence")
            if lower < strict_minimum or upper > strict_maximum:
                raise ValueError("Verified strict status conflicts with measured first-height bounds")
        yield face


def _partition(rows, declared, qualifying):
    bulk, singular, unclassified = [], [], []
    for row in rows:
        distances = row.get("feature_distances_m")
        if (not qualifying or not isinstance(distances, Mapping) or set(distances) != set(declared)
                or any(not _finite(value) for value in distances.values())):
            unclassified.append(row)
        elif any(distances[key] <= radius for key, radius in qualifying.items()):
            singular.append(row)
        else:
            bulk.append(row)
    return bulk, singular, unclassified


def _fraction(count, total):
    return count / total if total else None


def _region(rows, upper_height, total_faces, total_area, *, measurable_only=False):
    counts = Counter(row["strict_status"] for row in rows)
    area = math.fsum(row["area_m2"] for row in rows)
    measured = [row for row in rows if row["first_height_min_m"] is not None]
    upper_pass = sum(row["first_height_max_m"] <= upper_height for row in measured)
    eligible = len(measured) if measurable_only else len(rows)
    unknown = sum(row["strict_status"] == "unknown" or row["first_height_min_m"] is None for row in rows)
    return {
        "faces": len(rows),
        "area_m2": area,
        "wall_face_fraction": _fraction(len(rows), total_faces),
        "wall_area_fraction": _fraction(area, total_area),
        "verified_faces": counts["verified"],
        "violated_faces": counts["violated"],
        "unknown_faces": counts["unknown"],
        "unmeasurable_faces": unknown,
        "measurable_first_height_faces": len(measured),
        "strict_verified_fraction": _fraction(counts["verified"], len(rows)),
        "first_height_under_upper_bound_faces": upper_pass,
        "first_height_upper_bound_denominator": eligible,
        "first_height_under_upper_bound_fraction": _fraction(upper_pass, eligible),
        "median_first_height_min_m": median(row["first_height_min_m"] for row in measured) if measured else None,
    }


def _passed_fraction(value, minimum):
    return value is not None and value >= minimum


def _native_wall_census(native, expected_boundaries, observed_walls):
    if "face_zones" not in native:
        return True
    zones = native["face_zones"]
    if not isinstance(zones, Mapping) or any(not isinstance(row, Mapping) for row in zones.values()):
        return False
    types = {name: row.get("type") for name, row in zones.items()}
    return (all(isinstance(types.get(name), str) and types[name] != "interior" for name in expected_boundaries)
            and {name for name, kind in types.items() if kind == "wall"} == set(observed_walls))


def _native_gates(native, topology, boundary_names_ok, wall_census_ok):
    cells = native.get("cells")
    oq = native.get("minimum_orthogonal_quality")
    skewness = native.get("maximum_skewness")
    return {
        "solver_mesh_check": (
            native.get("mesh_check_completed") is True and native.get("independent_reopen") is True
            and _positive(native.get("minimum_volume_m3"))
            and _integer(native.get("negative_cell_count", 0), 0)
            and _integer(native.get("mesh_check_error_count", 0), 0)
        ),
        "exclusive_cell_limit": type(cells) is int and 0 < cells < CELL_LIMIT,
        "single_connected_fluid": _integer(topology.get("components"), 1),
        "closed_manifold_boundary": (
            _integer(topology.get("free_edges"), 0) and _integer(topology.get("nonmanifold_edges"), 0)
        ),
        "complete_named_boundaries": boundary_names_ok,
        "complete_wall_census": wall_census_ok,
        "minimum_orthogonal_quality": _finite(oq, MINIMUM_OQ, 1),
        "maximum_skewness": _finite(skewness, 0, MAXIMUM_SKEWNESS),
    }


def evaluate_gate(native, topology, geometry, faces, *, target_first_height_m):
    """Report the strict legacy layer verdict and the physical mesh verdict.

    Topology must enumerate all expected external boundary names, and its
    census must be the HDF count of each name. By default every boundary
    other than inlet and outlet is a wall. Use expected_wall_zones when a
    model has other non-wall boundary roles.

    The 5% first-height ceiling is a mesh screening proxy at the assumed
    design conditions. Realized wall-unit distance requires a flow solution.
    """
    if not isinstance(native, Mapping) or not isinstance(topology, Mapping):
        raise ValueError("Native and topology evidence must be objects")
    if not _positive(target_first_height_m):
        raise ValueError("target_first_height_m must be a positive finite length")
    upper_height = FIRST_HEIGHT_UPPER_RATIO * target_first_height_m
    if not math.isfinite(upper_height):
        raise ValueError("First-height upper bound overflowed")
    strict_minimum = (1 - STRICT_RELATIVE_TOLERANCE) * target_first_height_m
    strict_maximum = (1 + STRICT_RELATIVE_TOLERANCE) * target_first_height_m
    rows = list(_wall_rows(faces, strict_minimum, strict_maximum))
    wall_counts = Counter(row["zone"] for row in rows)
    names_ok, walls_ok = _boundary_census(topology, wall_counts)
    total_area = math.fsum(row["area_m2"] for row in rows)
    overall = _region(rows, upper_height, len(rows), total_area)

    declared, qualifying, geometry_ok = _feature_basis(geometry)
    bulk_rows, singular_rows, unclassified = _partition(rows, declared, qualifying)
    bulk = _region(bulk_rows, upper_height, len(rows), total_area)
    singular = _region(singular_rows, upper_height, len(rows), total_area, measurable_only=True)
    measurable_fraction = _fraction(len(rows) - overall["unmeasurable_faces"], len(rows))
    median_floor = SINGULAR_MEDIAN_FLOOR_RATIO * target_first_height_m
    geometry_eligible = geometry_ok and bool(bulk_rows) and bool(singular_rows) and not bool(unclassified)

    gates = _native_gates(native, topology, names_ok, walls_ok)
    gates.update({
        "native_named_wall_census": _native_wall_census(native, _names(topology.get("expected_boundaries")), wall_counts),
        "wall_measurability": _passed_fraction(measurable_fraction, MINIMUM_MEASURABLE),
        "geometry_eligibility": geometry_eligible,
        "bulk_strict_six_layer_coverage": _passed_fraction(bulk["strict_verified_fraction"], BULK_STRICT_MINIMUM),
        "bulk_first_height_upper_bound": _passed_fraction(
            bulk["first_height_under_upper_bound_fraction"], BULK_FIRST_HEIGHT_MINIMUM
        ),
        "singularity_first_height_upper_bound": _passed_fraction(
            singular["first_height_under_upper_bound_fraction"], SINGULAR_FIRST_HEIGHT_MINIMUM
        ),
        "singularity_first_height_median_floor": (
            singular["median_first_height_min_m"] is not None and singular["median_first_height_min_m"] >= median_floor
        ),
    })
    failed = [key for key, passed in gates.items() if not passed]
    strict_pass = walls_ok and bool(rows) and overall["verified_faces"] == len(rows)
    oq = native.get("minimum_orthogonal_quality")
    oq_grade = "preferred" if _finite(oq, PREFERRED_OQ, 1) else (
        "meets_minimum" if gates["minimum_orthogonal_quality"] else "below_minimum_or_unknown"
    )

    return {
        "schema": SCHEMA,
        "target_first_height_m": target_first_height_m,
        "first_height_upper_bound_m": upper_height,
        "strict_uniform_5pct": {
            "status": "pass" if strict_pass else "fail",
            "complete_wall_census": walls_ok,
            "layer_count": 6,
            "relative_tolerance": STRICT_RELATIVE_TOLERANCE,
            **overall,
        },
        "fluent_cfd_singularity_aware": {
            "status": "fail" if failed else "pass",
            "gates": gates,
            "failed_gates": failed,
            "orthogonal_quality_grade": oq_grade,
            "wall_measurable_fraction": measurable_fraction,
            "wall_unmeasurable_faces": overall["unmeasurable_faces"],
            "qualifying_features": sorted(qualifying),
            "geometry_evidence": {
                key: geometry.get(key)
                for key in ("cad_sha256", "definition_sha256", "boundary_layer_thickness_m")
            } if geometry_ok else {},
            "unclassified_faces": len(unclassified),
            "bulk_smooth_walls": bulk,
            "singularity_zone": singular,
            "thresholds": {
                "cell_limit_exclusive": CELL_LIMIT,
                "minimum_orthogonal_quality": MINIMUM_OQ,
                "preferred_orthogonal_quality": PREFERRED_OQ,
                "maximum_skewness": MAXIMUM_SKEWNESS,
                "minimum_wall_measurable_fraction": MINIMUM_MEASURABLE,
                "bulk_minimum_strict_fraction": BULK_STRICT_MINIMUM,
                "bulk_minimum_first_height_upper_fraction": BULK_FIRST_HEIGHT_MINIMUM,
                "singularity_minimum_first_height_upper_fraction": SINGULAR_FIRST_HEIGHT_MINIMUM,
                "singularity_first_height_median_floor_m": median_floor,
            },
            "first_height_basis": "The ceiling uses each face maximum; the collapse median uses each measured face minimum.",
            "evidence_scope": "Mesh screening at the assumed design conditions. Realized y+ requires flow-solution evidence.",
        },
    }
