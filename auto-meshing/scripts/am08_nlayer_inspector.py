"""Inspect conforming hex8/prism6 boundary-layer columns in SI units.

Python: inspect_layers(nodes, cells, wall_faces, layer_contract).
JSON: {schema: "am08-nlayer-request/v1", nodes, cells, wall_faces,
       layer_contract}. Nodes map IDs to [x, y, z] in meters. Cell records
contain id, type, node_ids, region ("fluid" or "solid"), and, for fluid,
role ("layer" or "core"). Wall records contain id and node_ids. Integer
IDs and their JSON string forms identify the same entity.

Provide canonical positive-volume connectivity. For hex8, nodes 0..3
form the bottom ring, counterclockwise when viewed from the top, with
matching top nodes 4..7. For prism6, bottom triangle 0..2 similarly
corresponds to top triangle 3..5. A hex layer may enter any face.
A prism layer can only enter a triangular cap (its unique opposite face).
A wall may adjoin one fluid cell or one fluid and one solid cell.

The layer contract supplies target_heights_m (3..25 positive values) and
optional relative_tolerance (0.05, applied per layer and to total thickness).
Height is the inward projection of the vector between area-weighted face
centroids onto the entry-face normal. Nonplanar quads use a triangular fan
about the vertex mean with an area-vector normal. Adapters must supply a
complete conforming face census for inspected columns and distinguish core
from layer cells. Geometry checks include outward face clearance and
positive corner Jacobians on each visited cell. Missing evidence yields
an unknown face. Definitive topology or height failures yield a violated face.
"""

import argparse
from collections import defaultdict
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
import json
from math import fsum, hypot, isclose, isfinite
from pathlib import Path
import sys


REQUEST_SCHEMA = "am08-nlayer-request/v1"
RESULT_SCHEMA = "am08-nlayer-inspection/v1"

# Outward cyclic faces in standard hex8 / prism6 vertex order.
_FACES = {
    "hex8": ((0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4),
             (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)),
    "prism6": ((0, 2, 1), (3, 4, 5), (0, 1, 4, 3),
               (1, 2, 5, 4), (2, 0, 3, 5)),
}
_OPPOSITE = {"hex8": (1, 0, 4, 5, 2, 3), "prism6": (1, 0, None, None, None)}
_NODE_COUNT = {"hex8": 8, "prism6": 6}
# Three positively oriented edge derivatives at each canonical corner.
_CORNER_EDGES = {
    "hex8": ((1, 3, 4), (2, 0, 5), (3, 1, 6), (0, 2, 7),
             (7, 5, 0), (4, 6, 1), (5, 7, 2), (6, 4, 3)),
    "prism6": ((1, 2, 3), (2, 0, 4), (0, 1, 5),
               (5, 4, 0), (3, 5, 1), (4, 3, 2)),
}


@dataclass(frozen=True)
class _Cell:
    id: str
    kind: str
    nodes: tuple
    region: object
    role: object


class _FaceIssue(Exception):
    def __init__(self, status, reason, detail):
        super().__init__(detail)
        self.status = status
        self.reason = reason


def _object(value, name):
    if not isinstance(value, Mapping):
        raise ValueError(f"{name} must be an object")
    return value


def _sequence(value, name):
    if not isinstance(value, Sequence) or isinstance(value, (str, bytes, bytearray)):
        raise ValueError(f"{name} must be an array")
    return value


def _number(value, name):
    if type(value) not in (float, int):
        raise ValueError(f"{name} must be a finite number")
    try:
        value = float(value)
    except OverflowError as exc:
        raise ValueError(f"{name} must be a finite number") from exc
    if not isfinite(value):
        raise ValueError(f"{name} must be a finite number")
    return value


def _id(value, name):
    if type(value) is int or isinstance(value, str) and value.strip():
        return str(value)
    raise ValueError(f"{name} must be an integer or a nonempty string ID")


def _node_ids(value, name, counts):
    values = _sequence(value, name)
    if len(values) not in counts:
        raise ValueError(f"{name} must have {', '.join(map(str, counts))} IDs")
    ids = tuple(_id(item, name) for item in values)
    if len(set(ids)) != len(ids):
        raise ValueError(f"{name} must contain distinct node IDs")
    return ids


def _targets(layer_contract):
    contract = _object(layer_contract, "layer_contract")
    heights = _sequence(contract.get("target_heights_m"), "target_heights_m")
    if not 3 <= len(heights) <= 25:
        raise ValueError("target_heights_m must contain 3 to 25 heights")
    targets = [_number(height, f"target_heights_m[{i}]") for i, height in enumerate(heights)]
    if any(height <= 0.0 for height in targets):
        raise ValueError("target_heights_m entries must be positive")
    try:
        total = fsum(targets)
    except OverflowError as exc:
        raise ValueError("sum of target_heights_m must be finite") from exc
    tolerance = _number(contract.get("relative_tolerance", 0.05), "relative_tolerance")
    if tolerance < 0.0:
        raise ValueError("relative_tolerance must be nonnegative")
    return targets, total, tolerance


def _mesh(nodes, cells):
    coords = {}
    for raw_id, location in _object(nodes, "nodes").items():
        node_id = _id(raw_id, "node")
        point = _sequence(location, f"node {node_id}")
        if node_id in coords or len(point) != 3:
            raise ValueError(f"node {node_id} must be unique with three coordinates")
        coords[node_id] = tuple(_number(x, f"node {node_id} coordinate") for x in point)
    owners = defaultdict(list)
    seen_cells = set()
    for index, record in enumerate(_sequence(cells, "cells")):
        cell = _object(record, f"cells[{index}]")
        cell_id = _id(cell.get("id"), f"cells[{index}].id")
        kind = cell.get("type")
        if not isinstance(kind, str) or kind not in _FACES:
            raise ValueError(f"cell {cell_id} type must be hex8 or prism6")
        if cell_id in seen_cells:
            raise ValueError(f"duplicate cell ID {cell_id}")
        seen_cells.add(cell_id)
        vertices = _node_ids(cell.get("node_ids"), f"cell {cell_id} node_ids", (_NODE_COUNT[kind],))
        item = _Cell(cell_id, kind, vertices, cell.get("region"), cell.get("role"))
        for i, face in enumerate(_FACES[kind]):
            owners[_face_key(_face_nodes(item, i))].append((item, i))
    return coords, owners


def _face_nodes(cell, face):
    return tuple(cell.nodes[i] for i in _FACES[cell.kind][face])


def _face_key(ids):
    return tuple(sorted(ids))


def _same_cycle(left, right):
    if not left or len(left) != len(right):
        return False
    double = right + right
    return any(left == double[i:i + len(left)] for i in range(len(right)))


def _sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def _dot(a, b):
    return fsum(x * y for x, y in zip(a, b))


def _cross(a, b):
    u, v, w = a
    x, y, z = b
    return (v * z - w * y, w * x - u * z, u * y - v * x)


def _mean(points):
    return tuple(fsum(x / len(points) for x in axis) for axis in zip(*points))


def _face_geometry(points):
    # Translate and scale before cross products to limit loss of significance.
    origin = points[0]
    relative = [_sub(point, origin) for point in points]
    scale = max(abs(x) for point in relative for x in point)
    if not isfinite(scale) or scale <= 0.0:
        raise _FaceIssue("violated", "degenerate_geometry", "Face has zero or nonfinite extent")
    relative = [tuple(x / scale for x in point) for point in relative]
    center = _mean(relative)
    rings = [_sub(point, center) for point in relative]
    triangles = list(zip(rings, rings[1:] + rings[:1]))
    vectors = [_cross(a, b) for a, b in triangles]
    area_vector = tuple(fsum(axis) for axis in zip(*vectors))
    norm = hypot(*area_vector)
    if norm <= 0.0:
        raise _FaceIssue("violated", "degenerate_geometry", "Face has zero area")
    normal = tuple(x / norm for x in area_vector)
    if any(_dot(vector, normal) <= 0.0 for vector in vectors):
        raise _FaceIssue("violated", "degenerate_geometry", "Face fan is folded or degenerate")
    areas = [hypot(*vector) for vector in vectors]
    weight = fsum(areas)
    centroid = tuple(o + scale * (c + fsum(
        area / weight * (a[i] + b[i]) / 3.0 for area, (a, b) in zip(areas, triangles)
    )) for i, (o, c) in enumerate(zip(origin, center)))
    if not all(isfinite(x) for x in centroid):
        raise _FaceIssue("violated", "degenerate_geometry", "Face centroid is nonfinite")
    return centroid, normal


def _points(coords, ids):
    try:
        return [coords[i] for i in ids]
    except KeyError as exc:
        raise _FaceIssue("unknown", "missing_node_coordinates",
                         f"Coordinates unavailable for node {exc.args[0]}") from exc


def _scaled_edge(start, end):
    edge = _sub(end, start)
    scale = max(map(abs, edge))
    if not isfinite(scale) or scale == 0.0:
        return (0.0, 0.0, 0.0)
    return tuple(x / scale for x in edge)


def _check_cell_geometry(coords, cell):
    points = _points(coords, cell.nodes)
    for corner, neighbors in enumerate(_CORNER_EDGES[cell.kind]):
        a, b, c = (_scaled_edge(points[corner], points[i]) for i in neighbors)
        if _dot(a, _cross(b, c)) <= 0.0:
            raise _FaceIssue("violated", "degenerate_geometry",
                             f"Cell {cell.id} has a nonpositive corner Jacobian at node {cell.nodes[corner]}")
    faces = [_face_geometry([points[i] for i in face]) for face in _FACES[cell.kind]]
    center = _mean(points)
    for centroid, normal in faces:
        side = _dot(_sub(center, centroid), normal)
        if not isfinite(side) or side >= 0.0:
            raise _FaceIssue("violated", "degenerate_geometry",
                             f"Cell {cell.id} has nonpositive internal face clearance")
    return faces, center


def _wall_owner(owners, wall_ids):
    touching = owners.get(_face_key(wall_ids), ())
    if not touching:
        raise _FaceIssue("unknown", "missing_wall_face", "Wall does not match any known cell face")
    if len(touching) > 2:
        raise _FaceIssue("violated", "nonmanifold_face", "Wall has more than two cell owners")
    if any(cell.region not in ("fluid", "solid") for cell, _ in touching):
        raise _FaceIssue("unknown", "unknown_region", "Wall owner region is not classified")
    fluid = [(cell, i) for cell, i in touching if cell.region == "fluid"]
    if len(fluid) != 1:
        raise _FaceIssue("violated", "invalid_wall_owners", "Wall must have exactly one fluid owner")
    owner, face = fluid[0]
    cycle = _face_nodes(owner, face)
    if not (_same_cycle(wall_ids, cycle) or _same_cycle(wall_ids, cycle[::-1])):
        raise _FaceIssue("violated", "invalid_wall_order", "Wall vertices have an invalid cyclic order")
    if len(touching) == 2:
        solid, solid_face = next((cell, i) for cell, i in touching if cell.region == "solid")
        if not _same_cycle(cycle, _face_nodes(solid, solid_face)[::-1]):
            raise _FaceIssue("violated", "nonconforming_face", "Wall owner face orientations disagree")
    return owner, face


def _next_owner(owners, cell, face, complete):
    ids = _face_nodes(cell, face)
    touching = owners[_face_key(ids)]
    if len(touching) > 2:
        raise _FaceIssue("violated", "nonmanifold_face", "Layer exit has more than two cell owners")
    if len(touching) == 1:
        reason = "dangling_core_face" if complete else "layer_disconnected"
        raise _FaceIssue("violated", reason, f"Cell {cell.id} exit face has no neighboring owner")
    neighbor, entry = next((other, i) for other, i in touching if other.id != cell.id)
    if not _same_cycle(ids, _face_nodes(neighbor, entry)[::-1]):
        raise _FaceIssue("violated", "nonconforming_face", "Shared face orientations disagree")
    return neighbor, entry


def _check_fluid(cell, needed):
    if cell.region == "solid":
        raise _FaceIssue("violated", "solid_crossing", f"Cell {cell.id} is in the solid region")
    if cell.region != "fluid":
        raise _FaceIssue("unknown", "unknown_region", f"Cell {cell.id} region is not classified")
    if cell.role not in ("layer", "core"):
        raise _FaceIssue("unknown", "unknown_fluid_role", f"Fluid cell {cell.id} role is not classified")
    if cell.role != needed:
        reason = "missing_core_cell" if needed == "core" else "core_reached_early"
        raise _FaceIssue("violated", reason, f"Fluid cell {cell.id} is marked {cell.role}; expected {needed}")


def _exceeds(error, tolerance):
    return error > tolerance and not isclose(error, tolerance, rel_tol=1e-12)


def _trace(coords, owners, wall_id, wall_nodes, targets, target_total, tolerance):
    detail = {
        "wall_face_id": wall_id, "wall_node_ids": list(wall_nodes), "layers": [],
        "total_height_m": None, "total_height_relative_error": None, "core_cell_id": None,
        "top_face_node_ids": None, "issues": [],
    }
    issues = detail["issues"]
    visited = set()
    uncertain = False
    try:
        cell, entry = _wall_owner(owners, wall_nodes)
        for layer, target in enumerate(targets, 1):
            _check_fluid(cell, "layer")
            if cell.id in visited:
                raise _FaceIssue("violated", "layer_cycle", f"Column revisits cell {cell.id}")
            visited.add(cell.id)
            exit_face = _OPPOSITE[cell.kind][entry]
            if exit_face is None:
                raise _FaceIssue("unknown", "no_opposite_face", "Prism layer entered a quadrilateral side")
            faces, _ = _check_cell_geometry(coords, cell)
            lower, normal = faces[entry]
            upper, exit_normal = faces[exit_face]
            step = _sub(upper, lower)
            height = -_dot(step, normal)
            if not isfinite(height) or height <= 0.0 or _dot(step, exit_normal) <= 0.0:
                raise _FaceIssue("violated", "degenerate_geometry", "Layer does not extend inward")
            error = abs(height - target) / target
            if not isfinite(error):
                raise _FaceIssue("violated", "nonfinite_measurement", "Layer relative error exceeds numeric range")
            detail["layers"].append({
                "layer": layer, "cell_id": cell.id, "target_height_m": target,
                "height_m": height, "relative_error": error,
            })
            if _exceeds(error, tolerance):
                issues.append({"code": "layer_height_out_of_tolerance", "layer": layer})
            complete = layer == len(targets)
            if complete:
                total = fsum(row["height_m"] for row in detail["layers"])
                error = abs(total - target_total) / target_total
                if not isfinite(error):
                    raise _FaceIssue("violated", "nonfinite_measurement", "Total relative error exceeds numeric range")
                detail["total_height_m"] = total
                detail["total_height_relative_error"] = error
                detail["top_face_node_ids"] = list(_face_nodes(cell, exit_face))
                if _exceeds(error, tolerance):
                    issues.append({"code": "total_height_out_of_tolerance"})
            cell, entry = _next_owner(owners, cell, exit_face, complete)
        _check_fluid(cell, "core")
        core_faces, core_center = _check_cell_geometry(coords, cell)
        core_entry, _ = core_faces[entry]
        if _dot(_sub(core_center, core_entry), exit_normal) <= 0.0:
            raise _FaceIssue("violated", "invalid_core_side", "Core does not extend beyond the layer top")
        detail["core_cell_id"] = cell.id
    except _FaceIssue as exc:
        uncertain = exc.status == "unknown" and not issues
        issues.append({"code": exc.reason, "detail": str(exc)})
    except (OverflowError, ValueError):
        issues.append({"code": "nonfinite_measurement", "detail": "Mesh measurement exceeds numeric range"})
    detail["status"] = ("unknown" if uncertain else "violated") if issues else "verified"
    return detail


def inspect_layers(nodes, cells, wall_faces, layer_contract):
    """Return independent per-wall results and the fail-closed aggregate."""
    targets, target_total, tolerance = _targets(layer_contract)
    coords, owners = _mesh(nodes, cells)
    details = []
    seen_ids, seen_faces = set(), set()
    max_errors = [None] * len(targets)
    max_total_error = None
    verified, violated, unknown = 0, 0, 0
    for index, record in enumerate(_sequence(wall_faces, "wall_faces")):
        wall = _object(record, f"wall_faces[{index}]")
        wall_id = _id(wall.get("id"), f"wall_faces[{index}].id")
        wall_ids = _node_ids(wall.get("node_ids"), f"wall {wall_id} node_ids", (3, 4))
        key = _face_key(wall_ids)
        if wall_id in seen_ids or key in seen_faces:
            raise ValueError(f"duplicate target wall {wall_id}")
        seen_ids.add(wall_id)
        seen_faces.add(key)
        detail = _trace(coords, owners, wall_id, wall_ids, targets, target_total, tolerance)
        details.append(detail)
        if detail["status"] == "verified":
            verified += 1
        elif detail["status"] == "violated":
            violated += 1
        else:
            unknown += 1
        for i, row in enumerate(detail["layers"]):
            error = row["relative_error"]
            max_errors[i] = error if max_errors[i] is None else max(max_errors[i], error)
        error = detail["total_height_relative_error"]
        if error is not None:
            max_total_error = error if max_total_error is None else max(max_total_error, error)
    count = len(details)
    return {
        "schema": RESULT_SCHEMA, "faces": count, "verified_n_layer_faces": verified,
        "violated_faces": violated, "unknown_faces": unknown,
        "max_layer_relative_errors": max_errors, "max_total_height_relative_error": max_total_error,
        "status": "pass" if count > 0 and verified == count and violated == unknown == 0 else "fail",
        "target_heights_m": targets, "relative_tolerance": tolerance, "face_results": details,
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("request", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args(argv)
    try:
        request = _object(json.loads(args.request.read_text(encoding="utf-8")), "request")
        if request.get("schema") != REQUEST_SCHEMA:
            raise ValueError(f"schema must be {REQUEST_SCHEMA}")
        result = inspect_layers(request.get("nodes"), request.get("cells"),
                                request.get("wall_faces"), request.get("layer_contract"))
        output = json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
        if args.out is not None:
            args.out.write_text(output, encoding="utf-8")
        else:
            sys.stdout.write(output)
    except (OSError, ValueError) as exc:
        print(f"am08_nlayer_inspector: {exc}", file=sys.stderr)
        return 2
    return 0 if result["status"] == "pass" else 1


if __name__ == "__main__":
    raise SystemExit(main())
