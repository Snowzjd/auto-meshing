"""Recommend a meshing route from a disk STEP, sampled geometry and optional BL physics."""

import argparse
from collections import Counter
from itertools import combinations, product
import json
from math import isfinite
from pathlib import Path
import re
from sys import float_info

import am11_cad_diagnostics as cad


SCHEMA = "am12-step-triage/v1"
STRUCTURED = "gmsh_structured_all_hex_to_fluent_bridge"
HYBRID = "gmsh_extruded_hybrid_to_fluent_bridge"
WATERTIGHT = "fluent_watertight_poly_hexcore_singularity_aware"
REVIEW = "needs_geometry_review"
SHARP_LIMIT_DEG = 45.0
DIRECTION_TOLERANCE = 1e-6
GMSH_GATES = ["independent_native_reopen", "positive_cell_volume_and_jacobian",
              "strict_boundary_layer_topology_and_heights", "declared_interface_and_periodic_bijections",
              "fluent_bridge_conservation"]
GATES = {
    STRUCTURED: [*GMSH_GATES, "all_hex8", "native_minSJ_and_minSICN_at_least_0.20"],
    HYBRID: [*GMSH_GATES, "native_quality_thresholds_for_declared_cell_families",
             "fluent_solver_reopen_and_native_quality"],
    WATERTIGHT: ["orthogonal_layer_control", "fluent_solver_reopen_mesh_check",
                 "fluent_native_orthogonal_quality_at_least_0.15", "fluent_native_volume_skewness_at_most_0.85",
                 "am11_fluent_cfd_gate_strict_and_singularity_aware_tracks"],
    REVIEW: ["resolve_geometry_or_layer_stack_before_meshing"],
}


def _positive(value):
    return type(value) in (int, float) and isfinite(value) and value > 0


def decide_triage(diagnostics, bl_result=None):
    """Return a deterministic recommendation. Use imported topology evidence when available."""
    if not isinstance(diagnostics, dict) or (bl_result is not None and not isinstance(bl_result, dict)):
        raise ValueError("diagnostics and boundary layer result must be JSON objects")

    counts = diagnostics.get("entity_counts", {})
    topology = diagnostics.get("geometry_features", {})
    if not isinstance(counts, dict) or not isinstance(topology, dict):
        raise ValueError("entity counts and geometry features must be JSON objects")
    face_count = counts.get("faces")
    curvature = diagnostics.get("minimum_curvature_radius_m")
    angle = diagnostics.get("minimum_edge_angle_deg")
    curved_count = topology.get("curved_face_count")
    planar = curved_count == 0
    orthogonal = topology.get("orthogonal") is True
    extruded = topology.get("extruded_2p5d") is True
    thickness = None if bl_result is None else bl_result.get("total_bl_thickness_m")
    reasons = []

    if (type(counts.get("volumes")) is not int or counts["volumes"] <= 0
            or type(face_count) is not int or face_count <= 0
            or not _positive(diagnostics.get("total_volume_m3"))):
        reasons.append("no_positive_volume_solid")
    if topology.get("closed_solid_shells") is not True:
        reasons.append("closed_solid_shells_not_established")
    if (type(curved_count) is not int or type(face_count) is not int
            or not 0 <= curved_count <= face_count
            or (orthogonal and not planar) or (planar and curvature is not None)
            or (curvature is not None and not _positive(curvature))):
        reasons.append("inconsistent_curvature_or_shape_evidence")
    if angle is not None and (not _positive(angle) or angle > 180):
        reasons.append("invalid_or_zero_edge_opening")
    if bl_result is not None and bl_result.get("status") == "collision_rejected":
        reasons.append("boundary_layer_gap_collision")
    elif bl_result is not None and not _positive(thickness):
        reasons.append("invalid_layer_stack_thickness")

    resolved_angle = _positive(angle) and angle <= 180
    sharp = resolved_angle and angle < SHARP_LIMIT_DEG
    resolved_curvature = _positive(curvature)
    # A conservative declared radius may be smaller than the sampled CAD one.
    effective_radius = curvature if resolved_curvature else None
    if resolved_curvature and bl_result is not None:
        coupled = bl_result.get("curvature_check", {}).get("min_curvature_radius_m")
        if _positive(coupled):
            effective_radius = min(curvature, coupled)
    if planar:
        radius_status = "not_applicable_planar"
    elif effective_radius is None:
        radius_status = "curvature_unresolved"
    elif not _positive(thickness):
        radius_status = "layer_stack_not_evaluated"
    else:
        radius_status = "radius_below_layer_stack" if effective_radius < thickness else "radius_at_least_layer_stack"

    if reasons:
        route = REVIEW
    elif extruded and (sharp or radius_status == "radius_below_layer_stack"):
        route = HYBRID
        reasons.extend(code for condition, code in ((sharp, "sharp_edge_below_45_deg"),
                       (radius_status == "radius_below_layer_stack", radius_status)) if condition)
    elif orthogonal or extruded:
        if resolved_angle and not sharp and radius_status in (
                "not_applicable_planar", "radius_at_least_layer_stack", "layer_stack_not_evaluated"):
            route = STRUCTURED
            reasons.append("orthogonal_faces" if orthogonal else "sampled_parallel_extrusion")
        else:
            route = REVIEW
            reasons.append("insufficient_evidence_for_swept_mesh")
    else:
        route = WATERTIGHT
        reasons.append("parallel_extrusion_or_orthogonal_geometry_not_established")

    coverage = diagnostics.get("coverage", {})
    return {
        "route": route,
        "reason_codes": reasons,
        "decision_status": (
            "review_required" if route == REVIEW else
            "provisional" if (bl_result is None or radius_status == "curvature_unresolved"
                              or coverage.get("status") == "partial") else "recommendation"
        ),
        "minimum_curvature_radius_m": curvature,
        "effective_curvature_radius_m": effective_radius,
        "minimum_edge_angle_deg": angle,
        "sharp_edge_limit_deg": SHARP_LIMIT_DEG,
        "sharp_edge": sharp if resolved_angle else None,
        "total_bl_thickness_m": thickness,
        "curvature_to_layer_stack_status": radius_status,
        "recommended_gates": list(GATES[route]),
    }


def _boundary_tags(model, dim, tag):
    return [abs(child) for _, child in model.getBoundary([(dim, tag)], combined=False)]


def _surface_normals(model, face):
    low, high = cad._bounds(model, 2, face)
    points = [tuple(a + (b - a) * fraction for fraction in (0.15, 0.35, 0.5, 0.65, 0.85))
              for a, b in zip(low, high)]
    result = []
    for uv in product(*points):
        if model.isInside(2, face, uv, parametric=True):
            result.append(cad._unit(model.getNormal(face, uv)))
    return result


def _orthogonal(normals):
    axes = []
    for normal in normals:
        dots = [abs(cad._dot(normal, direction)) for direction in axes]
        if any(d >= 1 - DIRECTION_TOLERANCE for d in dots):
            continue
        if any(d > DIRECTION_TOLERANCE for d in dots):
            return False
        axes.append(normal)
    return len(axes) == 3


def _cap_edges_match(model, source, target, offset, tolerance):
    """Compare both trimmed cap outlines under the candidate translation."""
    for origin, destination, displacement in (
            (source, target, offset), (target, source, cad._scaled(offset, -1))):
        origin_edges = _boundary_tags(model, 2, origin)
        destination_edges = _boundary_tags(model, 2, destination)
        if not origin_edges or not destination_edges:
            return False
        for edge in origin_edges:
            low, high = cad._bounds(model, 1, edge)
            for u in cad._samples(low[0], high[0], 11):
                point = tuple(float(x) + d for x, d in zip(model.getValue(1, edge, [u]), displacement))
                for match in destination_edges:
                    xyz, _ = model.getClosestPoint(1, match, point)
                    # OCC projection can use the underlying untrimmed curve.
                    if cad._length(cad._difference(xyz, point)) <= tolerance and model.isInside(1, match, point):
                        break
                else:
                    return False
    return True


def _extrusion(model, faces, planes, normals, scale):
    """Sample a constant translation sweep using congruent caps and tangential sides."""
    tolerance = max(2e-6, scale * 1e-7)  # OCC working coordinates are mm.
    for first, second in combinations(sorted(planes), 2):
        normal = normals[first][0]
        if abs(cad._dot(normal, normals[second][0])) < 1 - DIRECTION_TOLERANCE:
            continue
        offset = cad._difference(model.occ.getCenterOfMass(2, second), model.occ.getCenterOfMass(2, first))
        separation = abs(cad._dot(normal, offset))
        if separation <= tolerance:
            continue
        direction = cad._unit(offset)
        sides = set(faces) - {first, second}
        if not sides or any(
                not normals[face] or any(abs(cad._dot(direction, n)) > DIRECTION_TOLERANCE for n in normals[face])
                for face in sides):
            continue
        # A connected cavity or another detached shell can have tangential walls
        # without extending through both caps. Require both cap adjacencies.
        first_edges = set(_boundary_tags(model, 2, first))
        second_edges = set(_boundary_tags(model, 2, second))
        if any(not (set(_boundary_tags(model, 2, face)) & first_edges
                    and set(_boundary_tags(model, 2, face)) & second_edges) for face in sides):
            continue
        if _cap_edges_match(model, first, second, offset, tolerance):
            return {"cap_face_tags": [first, second], "translation_m": cad._scaled(offset, cad.MM_TO_M)}
    return None


def _geometry_features(model, report):
    faces = {row["tag"]: row["surface_type"].casefold() for row in report["faces"]}
    scale = max(b - a for a, b in zip(report["bbox_m"][:3], report["bbox_m"][3:])) / cad.MM_TO_M
    planes = {face for face, kind in faces.items() if kind == "plane"}
    normals = {}
    for face in faces:
        try:
            normals[face] = _surface_normals(model, face)
        except Exception:
            normals[face] = []
    areas = {face: float(model.occ.getMass(2, face)) for face in faces}
    total_area = sum(areas.values())
    owned = set()
    bodies = []
    for volume in report["volumes"]:
        tag = volume["tag"]
        boundary = _boundary_tags(model, 3, tag)
        owned.update(boundary)
        counts = Counter(edge for face in boundary for edge in _boundary_tags(model, 2, face))
        # Periodic seams have two occurrences on one face. Exclude OCC
        # zero-length pole edges, which do not open a spherical shell.
        open_edges = [edge for edge, count in counts.items()
                      if count != 2 and abs(model.occ.getMass(1, edge)) > max(1e-12, scale * 1e-12)]
        closed = bool(boundary) and not open_edges and volume["volume_m3"] > 0
        body_planes = set(boundary) & planes
        orthogonal = (closed and set(boundary) == body_planes and all(normals[face] for face in boundary)
                      and _orthogonal([normals[face][0] for face in boundary]))
        extrusion = None
        if closed and all(normals[face] for face in boundary):
            try:
                extrusion = _extrusion(model, boundary, body_planes, normals, scale)
            except Exception:
                # Unresolved OCC projections cannot establish a sweep.
                pass
        bodies.append({"volume_tag": tag, "closed_shell_topology": closed, "non_two_sided_edge_tags": open_edges,
                       "orthogonal": orthogonal, "sampled_extrusion": extrusion})
    orphan_faces = sorted(set(faces) - owned)
    return {
        "closed_solid_shells": bool(bodies) and not orphan_faces and all(row["closed_shell_topology"] for row in bodies),
        "orthogonal": bool(bodies) and all(row["orthogonal"] for row in bodies),
        "extruded_2p5d": bool(bodies) and all(row["sampled_extrusion"] is not None for row in bodies),
        "planar_face_count": len(planes),
        "curved_face_count": len(faces) - len(planes),
        "planar_face_fraction": len(planes) / len(faces) if faces else None,
        "curved_face_fraction": (len(faces) - len(planes)) / len(faces) if faces else None,
        "planar_area_fraction": sum(areas[face] for face in sorted(planes)) / total_area if total_area else None,
        "orphan_face_tags": orphan_faces,
        "bodies": bodies,
        "method": "OCC shell-edge incidence, sampled plane-normal axes, translated cap outlines and lateral tangency",
    }


def _couple_phase_request(report, phase_request):
    if not isinstance(phase_request, dict):
        raise ValueError("phase request must be a JSON object")
    request = dict(phase_request)
    # AM-11 requires a finite positive radius. A planar model has zero
    # curvature, so use the finite numerical limit only inside the calculator.
    planar = report["geometry_features"]["curved_face_count"] == 0
    synthetic_radius = planar and "min_curvature_radius_m" not in request
    smooth_shell = (report["geometry_features"]["closed_solid_shells"]
                    and report["coverage"]["shared_edges_total"] == 0)
    synthetic_angle = smooth_shell and "min_edge_angle_deg" not in request
    if synthetic_radius:
        request["min_curvature_radius_m"] = float_info.max
    if synthetic_angle:
        request["min_edge_angle_deg"] = 180.0
    cad._phase_diagnosis(report, request)
    if synthetic_angle:
        report["phase_coupling"]["geometry_inputs"]["min_edge_angle_deg"] = {"status": "not_applicable_no_shared_edge"}
        if report["phase_bl"] is not None:
            report["phase_bl"]["sharp_edge_check"] = {"status": "not_applicable_no_shared_edge"}
    if synthetic_radius:
        report["phase_coupling"]["geometry_inputs"]["min_curvature_radius_m"] = {"status": "not_applicable_planar"}
        if report["phase_bl"] is not None:
            report["phase_bl"]["curvature_check"] = {"status": "not_applicable_planar"}


def diagnose_step(path, *, phase_request=None, expected_sha256=None):
    """Import an external STEP using one fresh OCC session and bind the result to its bytes."""
    path = Path(path)
    cad._require(path.is_file() and path.suffix.casefold() in (".step", ".stp"), "input must be a disk STEP file")
    digest = cad._sha256(path)
    if expected_sha256 is not None:
        cad._require(isinstance(expected_sha256, str) and re.fullmatch("[0-9A-Fa-f]{64}", expected_sha256)
                     and expected_sha256.lower() == digest, "STEP SHA-256 mismatch")
    with path.open("rb") as stream:
        cad._require(stream.read(1024).lstrip(b"\xef\xbb\xbf \t\r\n").startswith(b"ISO-10303-21;"),
                     "file is not an ISO 10303 Part 21 STEP")

    import gmsh

    cad._require(gmsh.__version__ == "4.15.2", "Gmsh 4.15.2 is required")
    cad._require(not gmsh.isInitialized(), "the disk STEP triage requires a fresh Gmsh session")
    gmsh.initialize([], readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setString("Geometry.OCCTargetUnit", "MM")
        gmsh.model.add("am12_step_triage")
        imported = gmsh.model.occ.importShapes(str(path), highestDimOnly=False, format="step")
        cad._require(bool(imported), "OpenCASCADE returned no STEP geometry")
        gmsh.model.occ.synchronize()
        report = cad.inspect_model(gmsh)
        report["geometry_features"] = _geometry_features(gmsh.model, report)
    finally:
        gmsh.finalize()
    cad._require(cad._sha256(path) == digest, "STEP changed during native diagnosis")
    report.update(step_sha256=digest, coordinate_unit="m", import_target_unit="mm")
    if phase_request is not None:
        _couple_phase_request(report, phase_request)
    decision = decide_triage(report, report.get("phase_bl"))
    return {"schema": SCHEMA, "step_sha256": digest, **decision, "diagnostics": report}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("input_step", nargs="?", type=Path)
    source.add_argument("--step", type=Path)
    parser.add_argument("--bl-request", type=Path)
    parser.add_argument("--expected-sha256")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args(argv)
    try:
        phase_request = None if args.bl_request is None else json.loads(args.bl_request.read_text(encoding="utf-8-sig"))
        report = diagnose_step(args.step or args.input_step, phase_request=phase_request,
                               expected_sha256=args.expected_sha256)
        result = json.dumps(report, indent=2, allow_nan=False) + "\n"
        if args.out is None:
            print(result, end="")
        else:
            with args.out.open("x", encoding="utf-8", newline="\n") as stream:
                stream.write(result)
    except Exception as exc:
        parser.exit(2, f"am12_step_triage: {exc}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
