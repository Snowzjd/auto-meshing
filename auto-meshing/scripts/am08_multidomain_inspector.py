"""Independently inspect conformal interfaces and rigid periodic boundary pairs.

Call inspect_multidomain(nodes, cells, domains, boundaries, interfaces,
periodic_pairs), or provide the same fields with schema
am08-multidomain-request/v1 to the CLI. Nodes map integer/string IDs to SI
coordinates. Cells have id, type, domain, and canonical node_ids. For
hex8/prism6 the bottom ring is counterclockwise from above and the matching
top ring follows. For tet4/pyramid5 the counterclockwise triangular/quad
base is followed by its apex. These orders define outward face cycles.

Domains, interfaces and periodic_pairs use the CAD plan declarations.
Boundaries map each interface/boundary name to a list of face node lists.
List order and face winding in this census are immaterial. Integer IDs and
their exact string equivalents are normalized to strings. Adapters must
supply the complete connected cell census and complete named face groups.
Conformal groups for one domain pair must partition its shared faces.
Missing named groups and nonconformal declarations are unknown; aggregate
acceptance requires at least one check and every declared check to pass.
Periodic error maxima include the reported face matches only (null if none).
The area-relative error uses the target face as reference. Corner Jacobian
and outward face tests screen inspected owners for local invalid geometry.

CLI exit codes: 0 all checks pass, 1 inspection fails with a JSON report,
2 invalid request or I/O error.
"""

import argparse
from collections import defaultdict, deque
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from itertools import product
import json
from math import frexp, fsum, hypot, inf, isfinite, ldexp, nextafter, radians, sin
from pathlib import Path

from am08_cad_contract import normalize_periodic_pair


REQUEST_SCHEMA = "am08-multidomain-request/v1"
RESULT_SCHEMA = "am08-multidomain-inspection/v1"

_FACES = {
    "hex8": (8, ((0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4),
                 (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7))),
    "prism6": (6, ((0, 2, 1), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5))),
    "tet4": (4, ((0, 2, 1), (0, 1, 3), (1, 2, 3), (2, 0, 3))),
    "pyramid5": (5, ((0, 3, 2, 1), (0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4))),
}


# Each triple points along three positively oriented incident edges. Tets
# have an affine Jacobian; the pyramid apex is a parametric singularity,
# so pyramid sign checks use the four base corners.
_CORNER_EDGES = {
    8: ((1, 3, 4), (2, 0, 5), (3, 1, 6), (0, 2, 7),
        (7, 5, 0), (4, 6, 1), (5, 7, 2), (6, 4, 3)),
    6: ((1, 2, 3), (2, 0, 4), (0, 1, 5), (5, 4, 0), (3, 5, 1), (4, 3, 2)),
    4: ((1, 2, 3),),
    5: ((1, 3, 4), (2, 0, 4), (3, 1, 4), (0, 2, 4)),
}


@dataclass(frozen=True, slots=True)
class _Owner:
    cell_id: str
    domain: str
    nodes: tuple
    cycle: tuple


class _FaceError(ValueError):
    """Insufficient or invalid geometry on an inspected face."""


def _object(value, label):
    if not isinstance(value, Mapping):
        raise ValueError(f"{label} must be an object")
    return value


def _array(value, label):
    if not isinstance(value, Sequence) or isinstance(value, (str, bytes, bytearray)):
        raise ValueError(f"{label} must be an array")
    return value


def _name(value, label):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{label} must be a nonempty string")
    return value


def _id(value, label):
    return str(value) if type(value) is int else _name(value, label)


def _finite(value, label):
    if type(value) not in (float, int):
        raise ValueError(f"{label} must be a finite number")
    try:
        result = float(value)
    except OverflowError as exc:
        raise ValueError(f"{label} must be a finite number") from exc
    if not isfinite(result):
        raise ValueError(f"{label} must be a finite number")
    return result


def _ids(value, sizes, label):
    rows = _array(value, label)
    result = tuple(_id(item, label) for item in rows)
    if len(result) not in sizes or len(set(result)) != len(result):
        raise ValueError(f"{label} must contain {sizes} distinct node IDs")
    return result


def _domain_kinds(domains):
    result = {}
    for entry in _array(domains, "domains"):
        row = _object(entry, "domain")
        name = _name(row.get("name"), "domain name")
        kind = row.get("kind")
        if name in result or kind not in ("fluid", "solid"):
            raise ValueError(f"domain {name!r} is duplicate or has an invalid kind")
        result[name] = kind
    if "fluid" not in result.values():
        raise ValueError("domains must include at least one fluid")
    return result


def _mesh(nodes, cells, domains):
    points = {}
    for key, xyz in _object(nodes, "nodes").items():
        node_id = _id(key, "node ID")
        xyz = _array(xyz, f"node {node_id}")
        if node_id in points or len(xyz) != 3:
            raise ValueError(f"node {node_id} must be unique with three coordinates")
        points[node_id] = tuple(_finite(x, f"node {node_id} coordinate") for x in xyz)
    owners = defaultdict(list)
    seen = set()
    for raw in _array(cells, "cells"):
        cell = _object(raw, "cell")
        cell_id = _id(cell.get("id"), "cell ID")
        kind = _name(cell.get("type"), f"cell {cell_id} type")
        domain = _name(cell.get("domain"), f"cell {cell_id} domain")
        if cell_id in seen or kind not in _FACES or domain not in domains:
            raise ValueError(f"cell {cell_id} is duplicate or has an undeclared domain or unsupported type")
        seen.add(cell_id)
        size, faces = _FACES[kind]
        ids = _ids(cell.get("node_ids"), (size,), f"cell {cell_id} node_ids")
        if missing := set(ids).difference(points):
            raise ValueError(f"cell {cell_id} has missing node coordinates: {sorted(missing)}")
        for face in faces:
            cycle = tuple(ids[i] for i in face)
            owners[tuple(sorted(cycle))].append(_Owner(cell_id, domain, ids, cycle))
    return points, owners


def _named_groups(boundaries):
    result = {}
    for raw_name, raw_faces in _object(boundaries, "boundaries").items():
        name = _name(raw_name, "boundary name")
        keys = [tuple(sorted(_ids(face, (3, 4), f"boundary {name} face")))
                for face in _array(raw_faces, f"boundary {name}")]
        if len(set(keys)) != len(keys):
            raise ValueError(f"boundary {name!r} contains duplicate faces")
        result[name] = set(keys)
    return result


def _interface_definitions(interfaces, domains):
    result = {}
    for raw_name, raw in _object(interfaces, "interfaces").items():
        name = _name(raw_name, "interface name")
        row = _object(raw, f"interface {name}")
        left = _name(row.get("left_domain"), f"interface {name} left_domain")
        right = _name(row.get("right_domain"), f"interface {name} right_domain")
        conformal = row.get("conformal")
        if left == right or left not in domains or right not in domains:
            raise ValueError(f"interface {name!r} must connect two distinct declared domains")
        if type(conformal) is not bool:
            raise ValueError(f"interface {name!r} conformal must be boolean")
        result[name] = (left, right, conformal)
    return result


def _cross(a, b):
    x, y, z = a
    u, v, w = b
    return y * w - z * v, z * u - x * w, x * v - y * u


def _dot(a, b):
    return fsum(x * y for x, y in zip(a, b))


def _subtract(a, b):
    return tuple(x - y for x, y in zip(a, b))


def _mean(points):
    return tuple(fsum(x / len(points) for x in column) for column in zip(*points))


def _check_cell_corners(points, owner, cache):
    if owner.cell_id not in cache:
        cache[owner.cell_id] = None
        for corner, triple in enumerate(_CORNER_EDGES[len(owner.nodes)]):
            origin = points[owner.nodes[corner]]
            edges = [_subtract(points[owner.nodes[i]], origin) for i in triple]
            scales = [max(map(abs, edge)) for edge in edges]
            if all(isfinite(scale) and scale > 0 for scale in scales):
                a, b, c = (tuple(x / scale for x in edge) for edge, scale in zip(edges, scales))
                if _dot(a, _cross(b, c)) > 0:
                    continue
            cache[owner.cell_id] = f"cell {owner.cell_id} has a nonpositive corner Jacobian"
            break
    if error := cache[owner.cell_id]:
        raise _FaceError(error)


def _face_geometry(points, owner, cell_geometry):
    """Return the outward normal and area in scaled mantissa/exponent form."""
    _check_cell_corners(points, owner, cell_geometry)
    origin = points[owner.cycle[0]]
    offsets = [_subtract(points[node], origin) for node in owner.cycle]
    scale = max(abs(x) for point in offsets for x in point)
    if scale == 0 or not isfinite(scale):
        raise _FaceError("face extent is zero or outside the numeric range")
    vertices = [tuple(x / scale for x in point) for point in offsets]
    center = _mean(vertices)
    radial = [_subtract(vertex, center) for vertex in vertices]
    vectors = [_cross(a, b) for a, b in zip(radial, radial[1:] + radial[:1])]
    area_vector = tuple(fsum(axis) for axis in zip(*vectors))
    length = hypot(*area_vector)
    if length == 0:
        raise _FaceError("face area is zero")
    normal = tuple(x / length for x in area_vector)
    if any(_dot(v, normal) <= 0 for v in vectors):
        raise _FaceError("face fan is folded or degenerate")
    interior = _mean([tuple(x / scale for x in _subtract(points[node], origin))
                      for node in owner.nodes])
    if not all(isfinite(component) for component in interior):
        raise _FaceError("cell extent is outside the numeric range")
    if _dot(_subtract(interior, center), normal) >= 0:
        raise _FaceError("cell interior is on the exterior side of the face cycle")
    scale_mantissa, scale_exponent = frexp(scale)
    area = 0.5 * fsum(hypot(*v) for v in vectors)
    area_mantissa, area_exponent = frexp(area * scale_mantissa**2)
    if area_mantissa == 0:
        raise _FaceError("face area is outside the numeric range")
    return normal, (area_mantissa, 2 * scale_exponent + area_exponent)


def _opposite_cycles(a, b):
    reverse = b[::-1]
    return any(a == reverse[i:] + reverse[:i] for i in range(len(a)))


def _issue(code, face=None, detail=None):
    return {**{"code": code}, **({"node_ids": list(face)} if face is not None else {}),
            **({"detail": detail} if detail is not None else {})}


def _inspect_interfaces(points, owners, groups, declarations, cell_geometry):
    by_pair = defaultdict(list)
    for name, (left, right, conformal) in declarations.items():
        if conformal:
            by_pair[frozenset((left, right))].append(name)
    expected = defaultdict(set)
    for key, touching in owners.items():
        domains = {owner.domain for owner in touching}
        if len(domains) >= 2:
            if len(domains) == 2 and (pair := frozenset(domains)) in by_pair:
                expected[pair].add(key)
            elif len(domains) > 2:
                for pair in by_pair:
                    if pair <= domains:
                        expected[pair].add(key)

    group_memberships = defaultdict(list)
    for name, (_, _, conformal) in declarations.items():
        if conformal:
            for key in groups.get(name, ()):
                group_memberships[key].append(name)
    omitted = {}
    for pair, names in by_pair.items():
        covered = set().union(*(groups.get(name, set()) for name in names))
        if missing := expected[pair] - covered:
            # An omitted face cannot be attributed to a particular named group.
            # Attach it once to the first sorted group for a deterministic failure.
            omitted[min(names)] = missing

    results = {}
    for name, (left_domain, right_domain, conformal) in sorted(declarations.items()):
        counts = {"left_face_count": 0, "right_face_count": 0, "paired_face_count": 0,
                  "unpaired_faces": 0, "orientation_mismatches": 0}
        issues = []
        faces = groups.get(name)
        if not conformal:
            results[name] = {**counts, "status": "unknown",
                             "issues": [_issue("nonconformal_not_checked")]}
            continue
        for key in sorted(omitted.get(name, ())):
            touching = owners[key]
            counts["left_face_count"] += any(x.domain == left_domain for x in touching)
            counts["right_face_count"] += any(x.domain == right_domain for x in touching)
            counts["unpaired_faces"] += 1
            issues.append(_issue("interface_face_not_listed", key))
        if not faces:
            status = "fail" if issues else "unknown"
            results[name] = {**counts, "status": status,
                             "issues": issues + [_issue("missing_or_empty_interface_group")]}
            continue
        for key in sorted(faces):
            touching = owners.get(key, ())
            left = [x for x in touching if x.domain == left_domain]
            right = [x for x in touching if x.domain == right_domain]
            counts["left_face_count"] += bool(left)
            counts["right_face_count"] += bool(right)
            if len(group_memberships[key]) > 1:
                counts["unpaired_faces"] += 1
                issues.append(_issue("interface_face_listed_more_than_once", key))
            elif len(touching) != 2 or len(left) != 1 or len(right) != 1:
                counts["unpaired_faces"] += 1
                code = "nonmanifold_interface_face" if len(touching) > 2 else "invalid_interface_owners"
                issues.append(_issue(code, key))
            elif not _opposite_cycles(left[0].cycle, right[0].cycle):
                counts["orientation_mismatches"] += 1
                issues.append(_issue("interface_orientation_mismatch", key))
            else:
                try:
                    _face_geometry(points, left[0], cell_geometry)
                    _face_geometry(points, right[0], cell_geometry)
                except _FaceError as exc:
                    counts["unpaired_faces"] += 1
                    issues.append(_issue("invalid_interface_geometry", key, str(exc)))
                else:
                    counts["paired_face_count"] += 1
        results[name] = {**counts, "status": "fail" if issues else "pass", "issues": issues}
    return results


class _Transform:
    def __init__(self, request):
        self.vector = request.get("vector_m")
        self.origin = request.get("axis_point_m")
        self.matrix = None
        if self.origin is None:
            return
        axis = request["axis_dir"]
        angle = request["angle_deg"]
        theta = radians(angle)
        cos_minus_one = -2 * sin(theta / 2)**2
        sine = sin(theta)
        cardinal = {90: (-1, 1), -90: (-1, -1), 180: (-2, 0), -180: (-2, 0)}
        cos_minus_one, sine = cardinal.get(angle, (cos_minus_one, sine))
        columns = []
        for j in range(3):
            basis = tuple(float(i == j) for i in range(3))
            perpendicular = tuple(b - axis[j]*a for a, b in zip(axis, basis))
            columns.append(tuple(fsum((b, cos_minus_one*n, sine*c)) for b, n, c in
                                 zip(basis, perpendicular, _cross(axis, basis))))
        self.matrix = tuple(zip(*columns))

    def point_terms(self, point):
        # Keep each contribution separate until subtraction of a target
        # vertex. At large offsets, adding a complete displacement to the
        # source could erase components important to the matching tolerance.
        if self.vector is not None:
            return tuple((p, v) for p, v in zip(point, self.vector))
        differences = _subtract(point, self.origin)
        remainder = tuple(fsum((p, -o, -d))
                          for p, o, d in zip(point, self.origin, differences))
        return tuple(
            (o, *(a*h for a, h in zip(row, differences)), *(a*l for a, l in zip(row, remainder)))
            for o, row in zip(self.origin, self.matrix)
        )

    def normal(self, normal):
        if self.matrix is None:
            return normal
        transformed = tuple(_dot(row, normal) for row in self.matrix)
        length = hypot(*transformed)
        return tuple(x / length for x in transformed)


def _area_ratio(source, target):
    a, ae = source
    b, be = target
    try:
        return ldexp(a / b, ae - be)
    except OverflowError:
        return inf


class _FaceBuckets:
    """Index all target vertices; every admissible face includes a matching vertex."""

    def __init__(self, points, faces, tolerance):
        self.tolerance = tolerance
        self.numerator, self.denominator = tolerance.as_integer_ratio()
        self.lookup = defaultdict(set)
        self.faces = faces
        for key, owner in faces.items():
            for node in owner.cycle:
                self.lookup[tuple(self._index(x) for x in points[node])].add(key)

    def _index(self, number):
        n, d = number.as_integer_ratio()
        return n * self.denominator // (d * self.numerator)

    def query(self, point):
        windows = []
        for x in point:
            lo = nextafter(x - self.tolerance, -inf)
            hi = nextafter(x + self.tolerance, inf)
            # At huge offsets a single floating-point ulp can cover many
            # buckets. Fall back to exact candidate checks without expanding them.
            if not isfinite(lo) or not isfinite(hi):
                return self.faces
            start, end = self._index(lo), self._index(hi)
            if end - start > 6:
                return self.faces
            windows.append(range(start, end + 1))
        result = set()
        for bucket in product(*windows):
            result.update(self.lookup.get(bucket, ()))
        return result


def _vertex_error(source_terms, target, tol):
    if len(source_terms) != len(target):
        return None
    best = None
    count = len(source_terms)
    for direction in (-1, 1):
        for start in range(count):
            errors = []
            for i, vertex_terms in enumerate(source_terms):
                other = target[(start + direction * i) % count]
                distance = hypot(*(fsum((*terms, -y)) for terms, y in zip(vertex_terms, other)))
                if not isfinite(distance) or distance > tol:
                    break
                errors.append(distance)
            if len(errors) == count:
                candidate = max(errors)
                best = candidate if best is None else min(candidate, best)
    return best


def _valid_boundary(keys, points, owners, domain, issues, side, cell_geometry):
    valid = {}
    geometry = {}
    for key in sorted(keys):
        touching = owners.get(key, ())
        if len(touching) != 1 or touching[0].domain != domain:
            issues.append(_issue(f"invalid_{side}_boundary_owner", key))
            continue
        owner = touching[0]
        try:
            geometry[key] = _face_geometry(points, owner, cell_geometry)
        except _FaceError as exc:
            issues.append(_issue(f"invalid_{side}_boundary_geometry", key, str(exc)))
            continue
        valid[key] = owner
    return valid, geometry


def _periodic_candidates(points, source, source_geom, target, target_geom, transform, tolerance, issues):
    buckets = _FaceBuckets(points, target, tolerance)
    neighbors = {}
    for key, owner in source.items():
        neighbors[key] = {}
        seen_close = set()
        xyz = [points[node] for node in owner.cycle]
        try:
            source_terms = [transform.point_terms(point) for point in xyz]
            anchor = tuple(fsum(terms) for terms in source_terms[0])
            transformed_normal = transform.normal(source_geom[key][0])
            if not all(isfinite(x) for x in anchor):
                raise ArithmeticError("transformed vertex outside the numeric range")
        except (ArithmeticError, ValueError):
            issues.append(_issue("nonfinite_periodic_transform", key))
            continue
        for other in sorted(buckets.query(anchor)):
            if len(key) != len(other):
                continue
            target_points = [points[node] for node in target[other].cycle]
            try:
                error = _vertex_error(source_terms, target_points, tolerance)
            except (ArithmeticError, ValueError):
                continue
            if error is None:
                continue
            area_ratio = _area_ratio(source_geom[key][1], target_geom[other][1])
            area_ok = 0.99 <= area_ratio <= 1.01
            normal_dot = _dot(transformed_normal, target_geom[other][0])
            if not area_ok:
                seen_close.add("periodic_area_mismatch")
            if normal_dot > -0.999:
                seen_close.add("periodic_orientation_mismatch")
            if area_ok and normal_dot <= -0.999:
                neighbors[key][other] = (error, abs(area_ratio - 1))
        if not neighbors[key]:
            issues.extend(_issue(code, key) for code in sorted(seen_close))
    return neighbors


def _maximum_matching(neighbors):
    """Use augmenting paths (including reassignment) without recursive DFS."""
    source_to_target, target_to_source = {}, {}
    for start in neighbors:
        queue = deque([start])
        parent = {start: None}
        endpoint = None
        while queue and endpoint is None:
            source = queue.popleft()
            for target in neighbors[source]:
                previous = target_to_source.get(target)
                if previous is None:
                    endpoint = (source, target)
                    break
                if previous not in parent:
                    parent[previous] = source
                    queue.append(previous)
        if endpoint is None:
            continue
        source, target = endpoint
        while source is not None:
            old_target = source_to_target.get(source)
            source_to_target[source] = target
            target_to_source[target] = source
            source, target = parent[source], old_target
    return source_to_target, target_to_source


def _unique_matching(neighbors, source_to_target, target_to_source):
    # A second perfect matching exists iff alternating edges form a cycle.
    incoming = dict.fromkeys(source_to_target, 0)
    edges = {}
    for source, matched in source_to_target.items():
        edges[source] = [target_to_source[t] for t in neighbors[source] if t != matched]
        for other in edges[source]:
            incoming[other] += 1
    queue = deque(source for source, count in incoming.items() if count == 0)
    visited = 0
    while queue:
        source = queue.popleft()
        visited += 1
        for other in edges[source]:
            incoming[other] -= 1
            if incoming[other] == 0:
                queue.append(other)
    return visited == len(incoming)


def _inspect_periodic(points, owners, groups, pair, cell_geometry):
    source_faces = groups.get(pair["source_boundary"], set())
    target_faces = groups.get(pair["target_boundary"], set())
    issues = []
    matches, reverse = {}, {}
    vertex_max, area_max = None, None
    if not source_faces or not target_faces:
        status = "unknown"
        issues.append(_issue("missing_or_empty_periodic_group"))
    else:
        status = "fail"
        overlap = source_faces & target_faces
        for key in sorted(overlap):
            issues.append(_issue("periodic_boundary_face_reused_on_both_sides", key))
        source, source_geom = _valid_boundary(source_faces - overlap, points, owners, pair["domain"], issues, "source", cell_geometry)
        target, target_geom = _valid_boundary(target_faces - overlap, points, owners, pair["domain"], issues, "target", cell_geometry)
        neighbors = _periodic_candidates(points, source, source_geom, target, target_geom,
                                         _Transform(pair["transform"]), pair["tolerance_m"], issues)
        matches, reverse = _maximum_matching(neighbors)
        if matches:
            measurements = [neighbors[key][other] for key, other in matches.items()]
            vertex_max = max(vertex for vertex, _ in measurements)
            area_max = max(area for _, area in measurements)
        if len(matches) == len(source_faces) == len(target_faces) and not issues:
            if _unique_matching(neighbors, matches, reverse):
                status = "pass"
            else:
                issues.append(_issue("ambiguous_periodic_bijection"))
        if len(matches) != len(source_faces) or len(matches) != len(target_faces):
            issues.append(_issue("incomplete_periodic_bijection"))
    return {
        "source_face_count": len(source_faces), "target_face_count": len(target_faces),
        "matched_face_count": len(matches),
        "unmatched_source_faces": len(source_faces) - len(matches),
        "unmatched_target_faces": len(target_faces) - len(matches),
        "unmatched_source_node_ids": [list(face) for face in sorted(source_faces - matches.keys())],
        "unmatched_target_node_ids": [list(face) for face in sorted(target_faces - reverse.keys())],
        "max_vertex_error_m": vertex_max, "max_area_relative_error": area_max,
        "status": status, "issues": issues,
    }


def inspect_multidomain(nodes, cells, domains, boundaries, interfaces, periodic_pairs):
    """Return independent per-interface and per-periodic-pair checks."""
    kinds = _domain_kinds(domains)
    interfaces = _interface_definitions(interfaces, kinds)
    pairs = {}
    for raw_name, pair in _object(periodic_pairs, "periodic_pairs").items():
        name = _name(raw_name, "periodic pair name")
        pairs[name] = normalize_periodic_pair(pair, f"periodic pair {name}", kinds)
    points, owners = _mesh(nodes, cells, kinds)
    groups = _named_groups(boundaries)
    cell_geometry = {}
    interface_results = _inspect_interfaces(points, owners, groups, interfaces, cell_geometry)
    periodic_results = {name: _inspect_periodic(points, owners, groups, pair, cell_geometry)
                        for name, pair in sorted(pairs.items())}
    checks = [*interface_results.values(), *periodic_results.values()]
    return {
        "schema": RESULT_SCHEMA, "interfaces": interface_results, "periodic_pairs": periodic_results,
        "check_count": len(checks),
        "status": "pass" if checks and all(x["status"] == "pass" for x in checks) else "fail",
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("request", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args(argv)
    try:
        request = _object(json.loads(args.request.read_text(encoding="utf-8-sig")), "request")
        if request.get("schema") != REQUEST_SCHEMA:
            raise ValueError(f"schema must be {REQUEST_SCHEMA}")
        fields = ("nodes", "cells", "domains", "boundaries", "interfaces", "periodic_pairs")
        result = inspect_multidomain(*(request.get(key) for key in fields))
        output = json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
        if args.out is None:
            print(output, end="")
        else:
            args.out.parent.mkdir(parents=True, exist_ok=True)
            args.out.write_text(output, encoding="utf-8")
    except (OSError, ValueError) as exc:
        parser.exit(2, f"am08_multidomain_inspector: {exc}\n")
    return 0 if result["status"] == "pass" else 1


if __name__ == "__main__":
    raise SystemExit(main())
