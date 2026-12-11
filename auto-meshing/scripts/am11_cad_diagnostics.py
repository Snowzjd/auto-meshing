"""Sample imported STEP B-rep curvature and shared-edge openings using Gmsh OCC.

The reported minimum radius is the smallest resolved value at the sampled
locations. It is not a certified extremum over a trimmed surface. Edge angles
are the smaller opening between the two adjacent face-interior tangent rays:
a flat junction is 180 degrees, a square edge is 90 degrees, and the opening
of an airfoil trailing edge is small even when viewed from the fluid recess.
"""

import argparse
from collections import defaultdict
from copy import deepcopy
from hashlib import file_digest
from itertools import combinations, product
import json
from math import atan2, cos, degrees, fsum, isfinite, pi, sqrt
from pathlib import Path
import re


SCHEMA = "am11-cad-diagnostics/v1"
PHASE_SCHEMA = "am11-phase-bl-request/v1"
MM_TO_M = 1e-3


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _number(value):
    return type(value) in (int, float) and isfinite(value)


def _dot(a, b):
    return fsum(x * y for x, y in zip(a, b))


def _difference(a, b):
    return tuple(x - y for x, y in zip(a, b))


def _scaled(a, scale):
    return tuple(x * scale for x in a)


def _cross(a, b):
    x, y, z = a
    u, v, w = b
    return y * w - z * v, z * u - x * w, x * v - y * u


def _length(vector):
    return sqrt(_dot(vector, vector))


def _unit(vector):
    length = _length(vector)
    if not isfinite(length) or length <= 0.0:
        raise ValueError("degenerate geometric tangent")
    return _scaled(vector, 1.0 / length)


def _bounds(model, dimension, tag):
    low, high = (tuple(map(float, row)) for row in model.getParametrizationBounds(dimension, tag))
    _require(len(low) == len(high) == dimension and all(
        isfinite(a) and isfinite(b) and b > a for a, b in zip(low, high)
    ), "unusable parametric bounds")
    return low, high


def _samples(low, high, count):
    # Cosine spacing adds resolution near patch boundaries and spline endpoints.
    return [low + (high - low) * (1.0 - cos(pi * i / (count - 1))) * 0.5 for i in range(count)]


def _point_parameters(model, face, point):
    """Evaluate the face coordinates of a point already on its B-rep edge."""
    uv = tuple(map(float, model.getParametrization(2, face, point)))
    _require(len(uv) == 2 and all(map(isfinite, uv)), "missing edge-to-face parametrization")
    return uv


def _edge_geometry(model, tag, edge_samples):
    low, high = _bounds(model, 1, tag)
    # Offset half a sample interval from singular vertices for angle/tangent QA.
    interior = [low[0] + (high[0] - low[0]) * (i + 0.5) / edge_samples for i in range(edge_samples)]
    boundary = _samples(low[0], high[0], edge_samples)
    entries = []
    problems = 0
    for u in interior:
        try:
            xyz = tuple(map(float, model.getValue(1, tag, [u])))
            tangent = _unit(tuple(map(float, model.getDerivative(1, tag, [u]))))
            _require(len(xyz) == len(tangent) == 3 and all(map(isfinite, xyz)), "invalid edge sample")
            entries.append((xyz, tangent))
        except (ValueError, RuntimeError, ArithmeticError):
            problems += 1
        except Exception:
            # Gmsh uses plain Exception for some OCC evaluation errors.
            problems += 1
    spatial = []
    boundary_failures = 0
    for u in boundary:
        try:
            xyz = tuple(map(float, model.getValue(1, tag, [u])))
            _require(len(xyz) == 3 and all(map(isfinite, xyz)), "invalid boundary sample")
            spatial.append(xyz)
        except Exception:
            boundary_failures += 1
    return entries, spatial, problems, boundary_failures


def _principal_curvatures(model, tag, uv):
    """Split a rejected native evaluation batch so useful samples survive."""
    if not uv:
        return [], 0
    try:
        kmax, kmin, _, _ = model.getPrincipalCurvatures(tag, [value for point in uv for value in point])
        _require(len(kmax) == len(kmin) == len(uv), "curvature evaluation count mismatch")
    except Exception:
        if len(uv) == 1:
            return [], 1
        middle = len(uv) // 2
        left, bad_left = _principal_curvatures(model, tag, uv[:middle])
        right, bad_right = _principal_curvatures(model, tag, uv[middle:])
        return left + right, bad_left + bad_right
    result = []
    for point, a, b in zip(uv, kmax, kmin):
        if isfinite(a) and isfinite(b):
            result.append((point, float(a), float(b)))
    return result, len(uv) - len(result)


def _face_curvature(model, tag, boundaries, edge_cache, grid):
    kind = model.getType(2, tag)
    row = {
        "tag": tag,
        "surface_type": kind,
        "boundary_edge_tags": boundaries,
        "status": "planar" if kind.casefold() == "plane" else "not_resolved",
        "minimum_curvature_radius_m": None,
        "at_point_m": None,
        "principal_curvatures_per_m": None,
        "inspected_samples": 0,
        "outside_trim_samples": 0,
        "failed_samples": 0,
    }
    if row["status"] == "planar":
        return row

    seen = set()
    best = None

    def measure(candidates):
        nonlocal best
        inside = []
        for point in candidates:
            if point in seen:
                continue
            seen.add(point)
            try:
                usable = model.isInside(2, tag, point, parametric=True) == 1
            except Exception:
                row["failed_samples"] += 1
                continue
            if usable:
                inside.append(point)
            else:
                row["outside_trim_samples"] += 1
        resolved, bad = _principal_curvatures(model, tag, inside)
        row["failed_samples"] += bad
        row["inspected_samples"] += len(resolved)
        for point, kmax, kmin in resolved:
            magnitude = max(abs(kmax), abs(kmin))
            if best is None or magnitude > best[0]:
                best = (magnitude, point, kmax, kmin)

    try:
        low, high = _bounds(model, 2, tag)
    except Exception:
        row["failed_samples"] += 1
        row["reason"] = "unusable_face_parameter_domain"
        return row

    measure(product(*(_samples(a, b, grid) for a, b in zip(low, high))))
    for edge in boundaries:
        if edge not in edge_cache:
            continue
        points = []
        row["failed_samples"] += edge_cache[edge][3]
        for xyz in edge_cache[edge][1]:
            try:
                uv = _point_parameters(model, tag, xyz)
                points.append(uv)
            except Exception:
                row["failed_samples"] += 1
        measure(points)

    # Resolve peaks near a grid sample; this does not certify a global extremum.
    for level in range(3):
        if best is None:
            break
        center = best[1]
        half_widths = [(b - a) / ((grid - 1) * 4 ** level) for a, b in zip(low, high)]
        measure(product(*(tuple(max(lo, min(hi, c + half * shift / 3.0))
                                for shift in range(-3, 4))
                          for lo, hi, c, half in zip(low, high, center, half_widths))))
    if best is not None and best[0] > 0:
        radius = MM_TO_M / best[0]
        k_si = [best[2] / MM_TO_M, best[3] / MM_TO_M]
        try:
            loc = list(_scaled(model.getValue(2, tag, best[1]), MM_TO_M))
            _require(isfinite(radius) and radius > 0 and all(map(isfinite, (*loc, *k_si))),
                     "nonfinite curvature value or location")
        except Exception:
            row["failed_samples"] += 1
        else:
            row.update({
                "status": "sampled",
                "minimum_curvature_radius_m": radius,
                "at_point_m": loc,
                "parametric_coordinates": best[1],
                "principal_curvatures_per_m": k_si,
            })
    return row


def _interior_ray(model, face, point, edge_tangent, scale_mm):
    uv = _point_parameters(model, face, point)
    d = tuple(map(float, model.getDerivative(2, face, uv)))
    _require(len(d) == 6 and all(map(isfinite, d)), "undefined face derivatives")
    du, dv = d[:3], d[3:]
    plane = _cross(du, dv)
    normal = _unit(plane)
    tangent_candidate = _unit(_cross(normal, edge_tangent))
    # Map a physical in-plane displacement to the two parametric directions.
    # Products with the unit face normal avoid squaring a near-singular scale.
    jacobian = _length(plane)
    coefficients = (_dot(_cross(tangent_candidate, dv), normal) / jacobian,
                    _dot(_cross(du, tangent_candidate), normal) / jacobian)
    for ratio in (1e-5, 1e-4, 1e-6, 1e-3):
        h = max(scale_mm * ratio, 2e-7)
        inside = []
        for sign in (1, -1):
            offset = [x + sign * h * c for x, c in zip(uv, coefficients)]
            inside.append(model.isInside(2, face, offset, parametric=True) == 1)
        if inside[0] != inside[1]:
            return tangent_candidate if inside[0] else _scaled(tangent_candidate, -1.0)
    raise ValueError("face trim did not resolve its interior side")


def _edge_angles(model, tag, faces, samples, face_scales):
    entry, _, bad_tangents, _ = samples
    row = {
        "tag": tag,
        "adjacent_face_tags": faces,
        "minimum_edge_angle_deg": None,
        "status": "open_or_seam" if len(faces) == 1 else "no_incident_face" if not faces else "not_resolved",
        "sampled_pairs": 0,
        "failed_samples": 0,
        "face_pair_angles": [],
    }
    if len(faces) < 2:
        return row
    best = None
    paired = {pair: {"angle": None, "maximum": None, "xyz": None, "sampled": 0,
                    "failed": bad_tangents} for pair in combinations(faces, 2)}
    for point, tangent in entry:
        rays = {}
        for face in faces:
            try:
                rays[face] = _interior_ray(model, face, point, tangent, face_scales[face])
            except Exception:
                pass
        for pair, result in paired.items():
            first, second = pair
            if first not in rays or second not in rays:
                result["failed"] += 1
                continue
            a, b = rays[first], rays[second]
            angle = degrees(atan2(_length(_cross(a, b)), _dot(a, b)))
            result["sampled"] += 1
            if result["angle"] is None or angle < result["angle"]:
                result["angle"], result["xyz"] = angle, point
            if result["maximum"] is None or result["maximum"] < angle:
                result["maximum"] = angle
            if best is None or angle < best[0]:
                best = angle, point, pair
    for pair, result in paired.items():
        row["sampled_pairs"] += result["sampled"]
        row["failed_samples"] += result["failed"]
        row["face_pair_angles"].append({
            "face_tags": pair,
            "min_deg": result["angle"],
            "max_deg": result["maximum"],
            "sample_count": result["sampled"],
            "failed_samples": result["failed"],
            "at_point_m": _scaled(result["xyz"], MM_TO_M) if result["xyz"] is not None else None,
        })
    if best is not None:
        row.update(status="sampled", minimum_edge_angle_deg=best[0], at_point_m=_scaled(best[1], MM_TO_M),
                   face_tags_at_minimum=best[2], sharp_edge=best[0] < 45.0)
    return row


def _face_edges(model, tag):
    return sorted({abs(edge) for dim, edge in model.getBoundary([(2, tag)], combined=False) if dim == 1})


def _sampling_count(value, label, low, high):
    _require(type(value) is int and low <= value <= high, f"{label} must be an integer from {low} to {high}")
    return value


def inspect_model(gmsh, *, sample_grid=21, edge_samples=13):
    """Inspect the current OCC model in native millimetres, returning SI quantities."""
    sample_grid = _sampling_count(sample_grid, "sample_grid", 5, 101)
    edge_samples = _sampling_count(edge_samples, "edge_samples", 3, 101)
    model = gmsh.model
    dim_tags = [sorted(model.getEntities(dim)) for dim in range(4)]
    _require(any(dim_tags[1:]), "STEP has no imported edges, faces or volumes")
    bounds_mm = [float(value) for value in model.getBoundingBox(-1, -1)]
    _require(len(bounds_mm) == 6 and all(map(isfinite, bounds_mm))
             and all(a <= b for a, b in zip(bounds_mm[:3], bounds_mm[3:])), "invalid imported geometry bounding box")
    volumes = []
    for _, tag in dim_tags[3]:
        mass = float(model.occ.getMass(3, tag)) * MM_TO_M ** 3
        _require(isfinite(mass) and mass >= 0.0, "invalid imported body volume")
        volumes.append({"tag": tag, "volume_m3": mass})

    edge_cache = {}
    for _, tag in dim_tags[1]:
        try:
            edge_cache[tag] = _edge_geometry(model, tag, edge_samples)
        except Exception:
            edge_cache[tag] = [], [], edge_samples, edge_samples
    adjacency = defaultdict(list)
    face_scales, face_rows = {}, []
    for _, tag in dim_tags[2]:
        edges = _face_edges(model, tag)
        for edge in edges:
            adjacency[edge].append(tag)
        a, b, c, d, e, f = model.getBoundingBox(2, tag)
        face_scales[tag] = max(d - a, e - b, f - c)
        face_rows.append(_face_curvature(model, tag, edges, edge_cache, sample_grid))
    edge_rows = [_edge_angles(model, tag, adjacency[tag], edge_cache[tag], face_scales)
                 for _, tag in dim_tags[1]]
    curved = [row for row in face_rows if row["status"] != "planar"]
    shared = [row for row in edge_rows if len(row["adjacent_face_tags"]) >= 2]
    good_curvature = [row for row in curved if row["minimum_curvature_radius_m"] is not None]
    good_edges = [row for row in shared if row["minimum_edge_angle_deg"] is not None]
    radius_face = min(good_curvature, key=lambda row: row["minimum_curvature_radius_m"], default=None)
    sharp_edge = min(good_edges, key=lambda row: row["minimum_edge_angle_deg"], default=None)
    all_sampled = (len(curved) == len(good_curvature) and len(shared) == len(good_edges)
                   and not any(row["failed_samples"] for row in curved + shared))
    return {
        "schema": SCHEMA,
        "gmsh_version": gmsh.__version__,
        "bbox_m": _scaled(bounds_mm, MM_TO_M),
        "total_volume_m3": fsum(row["volume_m3"] for row in volumes),
        "entity_counts": dict(zip(("vertices", "edges", "faces", "volumes"), map(len, dim_tags))),
        "volumes": volumes,
        "minimum_curvature_radius_m": radius_face["minimum_curvature_radius_m"] if radius_face else None,
        "minimum_curvature_face_tag": radius_face["tag"] if radius_face else None,
        "minimum_edge_angle_deg": sharp_edge["minimum_edge_angle_deg"] if sharp_edge else None,
        "minimum_angle_edge_tag": sharp_edge["tag"] if sharp_edge else None,
        "faces": face_rows,
        "edges": edge_rows,
        "coverage": {
            "status": "sampled" if all_sampled else "partial",
            "nonplanar_faces_sampled": len(good_curvature),
            "nonplanar_faces_total": len(curved),
            "shared_edges_sampled": len(good_edges),
            "shared_edges_total": len(shared),
            "failed_curvature_samples": sum(row["failed_samples"] for row in curved),
            "failed_edge_face_pair_samples": sum(row["failed_samples"] for row in shared),
            "excluded_unshared_or_seam_edges": len(edge_rows) - len(shared),
            "face_grid_points_per_parameter": sample_grid,
            "edge_points_per_curve": edge_samples,
        },
        "assumptions": [
            "Coordinates are converted from OpenCASCADE target millimetres to SI.",
            "Total volume sums the reported native body volumes; no union of overlapping bodies is assumed.",
            "The radius is sampled using valid trimmed parameter-domain locations, projected edge samples and local refinement.",
            "The edge angle is the smaller opening of the two interior face tangents, including the minor opening of a concave fluid edge.",
            "Only shared topological edges are paired. A coincident geometric edge does not certify topological sharing.",
        ],
    }


def _sha256(path):
    with Path(path).open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def _phase_diagnosis(report, request):
    _require(isinstance(request, dict) and request.get("schema") == PHASE_SCHEMA,
             f"phase request must use {PHASE_SCHEMA}")
    coupled = deepcopy(request)
    used = {}
    missing = []
    for field, report_field in (("min_curvature_radius_m", "minimum_curvature_radius_m"),
                                ("min_edge_angle_deg", "minimum_edge_angle_deg")):
        measured = report[report_field]
        supplied = request.get(field)
        if field in request:
            _require(_number(supplied) and supplied > 0 and (field != "min_edge_angle_deg" or supplied <= 180),
                     f"invalid declared {field}")
        if measured is not None and measured <= 0:
            # A zero opening is a geometric degeneracy. The positive-angle
            # engineering calculator cannot assign it a valid sizing value.
            missing.append(field)
            continue
        if supplied is None and measured is None:
            missing.append(field)
            continue
        value = min(x for x in (measured, supplied) if x is not None)
        coupled[field] = value
        used[field] = {"declared": supplied, "step_sampled": measured, "used": value}
    report["phase_coupling"] = {"status": "unavailable" if missing else "evaluated", "geometry_inputs": used,
                                "unavailable_geometry_inputs": missing}
    report["phase_bl"] = None
    if not missing:
        from am11_phase_bl import calculate_phase_boundary_layer

        report["phase_bl"] = calculate_phase_boundary_layer(coupled)


def diagnose_step(path, *, expected_sha256=None, phase_request=None, sample_grid=21, edge_samples=13):
    """Read the disk STEP in a fresh Gmsh session, whose target unit is MM."""
    path = Path(path)
    _require(path.is_file() and path.suffix.casefold() in (".step", ".stp"), "input must be a disk STEP file")
    digest = _sha256(path)
    if expected_sha256 is not None:
        _require(isinstance(expected_sha256, str) and re.fullmatch("[0-9A-Fa-f]{64}", expected_sha256)
                 and digest == expected_sha256.lower(), "STEP SHA-256 mismatch")
    with path.open("rb") as stream:
        _require(stream.read(1024).lstrip(b"\xef\xbb\xbf \t\r\n").startswith(b"ISO-10303-21;"),
                 "file is not an ISO 10303 Part 21 STEP")
    import gmsh

    _require(gmsh.__version__ == "4.15.2", "Gmsh 4.15.2 is required")
    _require(not gmsh.isInitialized(), "the disk STEP diagnosis requires a fresh Gmsh session")
    gmsh.initialize([], readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setString("Geometry.OCCTargetUnit", "MM")
        gmsh.model.add("am11_step_diagnosis")
        imported = gmsh.model.occ.importShapes(str(path), highestDimOnly=False, format="step")
        _require(bool(imported), "OpenCASCADE returned no STEP geometry")
        gmsh.model.occ.synchronize()
        report = inspect_model(gmsh, sample_grid=sample_grid, edge_samples=edge_samples)
    finally:
        gmsh.finalize()
    _require(_sha256(path) == digest, "STEP changed during native diagnosis")
    report.update(step_sha256=digest, coordinate_unit="m", import_target_unit="mm")
    if phase_request is not None:
        _phase_diagnosis(report, phase_request)
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("step", type=Path)
    parser.add_argument("--expected-sha256")
    parser.add_argument("--phase-request", type=Path)
    parser.add_argument("--sample-grid", type=int, default=21)
    parser.add_argument("--edge-samples", type=int, default=13)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args(argv)
    try:
        phase = json.loads(args.phase_request.read_text(encoding="utf-8-sig")) if args.phase_request else None
        report = diagnose_step(args.step, expected_sha256=args.expected_sha256, phase_request=phase,
                               sample_grid=args.sample_grid, edge_samples=args.edge_samples)
        text = json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
        if args.out is None:
            print(text, end="")
        else:
            with args.out.open("x", encoding="utf8", newline="\n") as stream:
                stream.write(text)
    except Exception as exc:
        parser.exit(2, f"am11_cad_diagnostics: {exc}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
