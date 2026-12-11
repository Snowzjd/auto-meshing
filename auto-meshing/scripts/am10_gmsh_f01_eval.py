"""Compare two native hybrid Gmsh meshes on the public F01 square bifurcation.

The planar domain is the union outline of three constant-width rectangular
legs. Both a Gmsh BoundaryLayer field and mitered wall strips join wall
quads to an unstructured triangular interior. Extrusion adds
three prescribed layers at both horizontal walls. All mesh coordinates are SI.
"""

import argparse
from collections import Counter, defaultdict
import json
import math
import os
from pathlib import Path
import sys

from am06_gmsh_inspector import HEX8_FACES, PRISM6_FACES
from am06_gmsh_producer import LAYER_TOLERANCE, TARGET_HEIGHTS_M, sha256_file
from am08_nlayer_inspector import inspect_layers
from am08_runner import _bind_worker, _child, _write_json


VERSION = "4.15.2"
HEIGHT = 0.010
BULK_SIZE = 0.0007
QUALITY_FLOOR = 0.20
MESH = "F01.msh"
WIDTHS = {2: ("tri3", 3), 3: ("quad4", 4), 5: ("hex8", 8), 6: ("prism6", 6)}
EDGE_NAMES = (
    "trunk_lower", "outer_lower", "outlet_lower", "inner_lower", "inner_upper",
    "outlet_upper", "outer_upper", "trunk_upper", "inlet",
)
PORTS = {"inlet", "outlet_lower", "outlet_upper"}


def footprint():
    """Return the CCW union perimeter of the trunk and two angled legs."""
    length = 0.020
    half = HEIGHT / 2
    c = math.sqrt(0.5)
    bx, by = length + length * c, length * c
    offset = c * half
    shoulder = length + half - half / c
    return [(0., -half), (shoulder, -half), (bx-offset, -by-offset),
            (bx+offset, -by+offset), (length+half/c, 0.),
            (bx+offset, by-offset), (bx-offset, by+offset), (shoulder, half),
            (0., half)]


def _native():
    import gmsh
    if gmsh.__version__ != VERSION or gmsh.isInitialized():
        raise ValueError("F01 evaluation requires a fresh Gmsh 4.15.2 session")
    gmsh.initialize([], readConfigFiles=False)
    gmsh.option.setNumber("General.NumThreads", 1)
    return gmsh


def _field_surface(gmsh):
    geo = gmsh.model.geo
    coords = footprint()
    pts = [geo.addPoint(x, y, 0., BULK_SIZE) for x, y in coords]
    edges = []
    names = []
    port_intervals = []
    for i, name in enumerate(EDGE_NAMES):
        j = (i + 1) % len(pts)
        chain = [pts[i]]
        if name in PORTS:
            # Terminate lateral layer rows on correspondingly spaced port
            # edges. Uniform port spacing distorts the closing element.
            cumulative_m = [math.fsum(TARGET_HEIGHTS_M[:k]) for k in range(1, 4)]
            cuts = [*cumulative_m, *(HEIGHT-h for h in reversed(cumulative_m))]
            ax, ay = coords[i]
            bx, by = coords[j]
            for cut in cuts:
                f = cut/HEIGHT
                chain.append(geo.addPoint(ax+f*(bx-ax), ay+f*(by-ay), 0., BULK_SIZE))
        chain.append(pts[j])
        for k, (a, b) in enumerate(zip(chain, chain[1:])):
            edge = geo.addLine(a, b)
            edges.append(edge)
            names.append(name)
            if name in PORTS and k != 3:
                port_intervals.append(edge)
    bottom = geo.addPlaneSurface([geo.addCurveLoop(edges)])
    for edge in port_intervals:
        geo.mesh.setTransfiniteCurve(edge, 2)
    field = gmsh.model.mesh.field
    bl = field.add("BoundaryLayer")
    field.setNumbers(bl, "CurvesList", [e for e, name in zip(edges, names) if name not in PORTS])
    ends = {j for i, name in enumerate(EDGE_NAMES) if name in PORTS for j in (i, (i+1) % len(pts))}
    field.setNumbers(bl, "PointsList", [pts[i] for i in sorted(ends)])
    field.setNumber(bl, "Size", TARGET_HEIGHTS_M[0])
    field.setNumber(bl, "Ratio", TARGET_HEIGHTS_M[1] / TARGET_HEIGHTS_M[0])
    # Gmsh treats Thickness as a growth cutoff. Place it strictly between
    # the third and fourth cumulative offsets to avoid roundoff at layer 3.
    field.setNumber(bl, "Thickness", sum(TARGET_HEIGHTS_M) + TARGET_HEIGHTS_M[-1] / 2)
    field.setNumber(bl, "Quads", 1)
    field.setAsBoundaryLayer(bl)
    return [(bottom, names)]


def _fitted_surfaces(gmsh):
    """Offset the wall planes, leaving ports fixed, and join adjacent offsets.

    The miter line bisects each corner. Both neighboring strips therefore
    have the prescribed normal separation at their shared corner. Only the
    wall strips use transfinite quadrangles; the core is unstructured.
    """
    geo = gmsh.model.geo
    xy = footprint()
    rings = list(zip(xy, xy[1:] + xy[:1]))
    normals = []
    for (ax, ay), (bx, by) in rings:
        length = math.hypot(bx-ax, by-ay)
        normals.append(((ay-by)/length, (bx-ax)/length))
    offsets = [0. if name in PORTS else sum(TARGET_HEIGHTS_M) for name in EDGE_NAMES]
    outside = [geo.addPoint(x, y, 0., BULK_SIZE) for x, y in xy]
    inside = []
    radial = []
    for i, (x, y) in enumerate(xy):
        # Solve two intersecting offset lines in local coordinates.
        (a, b), (c, d) = normals[i-1], normals[i]
        f, g = offsets[i-1], offsets[i]
        det = a*d-b*c
        inside.append(geo.addPoint(x+(f*d-b*g)/det, y+(a*g-f*c)/det, 0., BULK_SIZE))
        radial.append(geo.addLine(outside[i], inside[i]))
        geo.mesh.setTransfiniteCurve(radial[-1], 4, "Progression", TARGET_HEIGHTS_M[1]/TARGET_HEIGHTS_M[0])
    surfaces = []
    core_edges = []
    core_labels = []
    for i, name in enumerate(EDGE_NAMES):
        j = (i+1) % len(outside)
        inner = geo.addLine(inside[i], inside[j])
        core_edges.append(inner)
        core_labels.append(name if name in PORTS else None)
        if name in PORTS:
            continue
        outer = geo.addLine(outside[i], outside[j])
        n_points = math.ceil(math.dist(*rings[i])/BULK_SIZE) + 1
        for curve in (inner, outer):
            geo.mesh.setTransfiniteCurve(curve, n_points)
        surface = geo.addPlaneSurface([geo.addCurveLoop([outer, radial[j], -inner, -radial[i]])])
        geo.mesh.setTransfiniteSurface(surface)
        geo.mesh.setRecombine(2, surface)
        next_name = EDGE_NAMES[j]
        prev_name = EDGE_NAMES[i-1]
        labels = [name, next_name if next_name in PORTS else None,
                  None, prev_name if prev_name in PORTS else None]
        surfaces.append((surface, labels))
    core = geo.addPlaneSurface([geo.addCurveLoop(core_edges)])
    return [*surfaces, (core, core_labels)]


def produce(root, route):
    gmsh = _native()
    try:
        gmsh.model.add("F01")
        geo = gmsh.model.geo
        planar = _field_surface(gmsh) if route == "field" else _fitted_surfaces(gmsh)
        cumulative = [sum(TARGET_HEIGHTS_M[:i]) / HEIGHT for i in range(1, 4)]
        levels = [*cumulative, *(1-x for x in reversed(cumulative)), 1.0]
        core_intervals = math.ceil((HEIGHT - 2 * sum(TARGET_HEIGHTS_M)) / BULK_SIZE)
        side_groups = defaultdict(list)
        volumes = []
        for bottom, names in planar:
            top, volume, *sides = geo.extrude([(2, bottom)], 0, 0, HEIGHT,
                                               [1, 1, 1, core_intervals, 1, 1, 1], levels, True)
            if len(sides) != len(names):
                raise ValueError("Unexpected number of extruded boundary entities")
            volumes.append(volume[1])
            side_groups["floor"].append(bottom)
            side_groups["ceiling"].append(top[1])
            for label, tag in zip(names, sides):
                if label is not None:
                    side_groups[label].append(tag[1])
        geo.synchronize()
        for label, tags in side_groups.items():
            gmsh.model.addPhysicalGroup(2, tags, name=label)
        gmsh.model.addPhysicalGroup(3, volumes, name="fluid")
        gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
        gmsh.option.setNumber("Mesh.ElementOrder", 1)
        gmsh.model.mesh.generate(3)
        gmsh.write(str(root / MESH))
    finally:
        gmsh.finalize()
    _write_json(root / "producer.json", {"producer_pid": os.getpid(), "producer_parent_pid": os.getppid(),
                                        "saved_sha256": sha256_file(root / MESH)})


def elements(gmsh, dim, entity=-1):
    types, tag_blocks, node_blocks = gmsh.model.mesh.getElements(dim, entity)
    for code, tags, ids in zip(types, tag_blocks, node_blocks):
        kind, width = WIDTHS[int(code)]
        if len(ids) != len(tags) * width:
            raise ValueError("Unexpected element connectivity length")
        for i, tag in enumerate(tags):
            yield {"id": int(tag), "type": kind,
                   "node_ids": [int(n) for n in ids[i*width:(i+1)*width]]}


def read_surfaces(gmsh, nodes):
    """Check every exported surface label against its geometric plane and segment."""
    pts = footprint()
    sections = dict(zip(EDGE_NAMES, zip(pts, pts[1:] + pts[:1])))
    groups = {}
    covered = set()
    for _, group in gmsh.model.getPhysicalGroups(2):
        name = gmsh.model.getPhysicalName(2, group)
        faces = []
        for entity in gmsh.model.getEntitiesForPhysicalGroup(2, group):
            if entity in covered:
                raise ValueError("Overlapping physical surfaces")
            covered.add(entity)
            faces.extend(elements(gmsh, 2, int(entity)))
        for node in {n for face in faces for n in face["node_ids"]}:
            x, y, z = nodes[node]
            if name in sections:
                (ax, ay), (bx, by) = sections[name]
                length = math.hypot(bx-ax, by-ay)
                distance = abs((x-ax)*(by-ay) - (y-ay)*(bx-ax)) / length
                along = ((x-ax)*(bx-ax) + (y-ay)*(by-ay)) / length
                error = max(distance, -along, along-length, -z, z-HEIGHT)
            else:
                error = abs(z - {"floor": 0., "ceiling": HEIGHT}[name])
            if error > 1e-10:
                raise ValueError(f"Reopened surface geometry disagrees with label {name}")
        if not faces or name in groups:
            raise ValueError("Empty or duplicated physical group")
        groups[name] = faces
    if set(groups) != {*EDGE_NAMES, "floor", "ceiling"} or covered != {
            e for _, e in gmsh.model.getEntities(2) if len(gmsh.model.getAdjacencies(2, e)[0]) == 1}:
        raise ValueError("Reopened surface census is incomplete")
    return groups


def topology(cells, groups):
    """Match all one-owner volume faces to named boundaries and count components."""
    parent = list(range(len(cells)))

    def component(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    owners = {}
    for i, cell in enumerate(cells):
        vertices = cell["node_ids"]
        pattern = HEX8_FACES if cell["type"] == "hex8" else PRISM6_FACES
        for local in pattern:
            key = tuple(sorted(vertices[k] for k in local))
            if key not in owners:
                owners[key] = i
                continue
            previous = owners[key]
            if previous == -1:
                raise ValueError("Nonmanifold bulk face")
            parent[component(previous)] = component(i)
            owners[key] = -1
    exterior = {key for key, i in owners.items() if i != -1}
    face_count = sum(len(faces) for faces in groups.values())
    named = {tuple(sorted(f["node_ids"])) for faces in groups.values() for f in faces}
    components = len({component(i) for i in range(len(cells))})
    if named != exterior or face_count != len(named) or components != 1:
        raise ValueError("Exterior face census or inlet/outlet fluid connectivity failed")
    return {"fluid_components": components, "exterior_faces": len(exterior),
            "interior_paired_faces": len(owners)-len(exterior), "named_boundary_faces": face_count}


def quality(gmsh, cells, nodes):
    results = {}
    tags = [cell["id"] for cell in cells]
    for metric in ("minSJ", "minSICN"):
        values = gmsh.model.mesh.getElementQualities(tags, metric)
        if len(values) != len(cells) or not all(math.isfinite(v) for v in values):
            raise ValueError("Incomplete native quality census")
        i = min(range(len(values)), key=values.__getitem__)
        worst = cells[i]
        center = [sum(c)/len(c) for c in zip(*(nodes[n] for n in worst["node_ids"]))]
        results[metric] = {"minimum": float(values[i]), "below_threshold_cells": sum(1 for v in values if v < QUALITY_FLOOR),
                           "worst_cell": worst["id"], "worst_family": worst["type"], "centroid_m": center}
    return results


def layers(nodes, cells, groups):
    contract = {"target_heights_m": list(TARGET_HEIGHTS_M), "relative_tolerance": LAYER_TOLERANCE}
    by_wall = defaultdict(Counter)
    errors = Counter()
    maxima = [0.] * 3
    max_total = 0.
    measured = Counter()
    for horizontal in (False, True):
        wall_faces = []
        names = {}
        for name, faces in groups.items():
            if name in PORTS or (name in {"floor", "ceiling"}) != horizontal:
                continue
            wall_faces.extend(faces)
            names.update((str(f["id"]), name) for f in faces)
        # Cells in an edge-touching corner column can be part of both wall
        # layers. Classify independently along the direction under inspection.
        # Both planar routes use wall quads and an all-triangular core. The horizontal core is the middle extrusion slab.
        for cell in cells:
            if horizontal:
                z = sum(nodes[n][2] for n in cell["node_ids"]) / len(cell["node_ids"])
                in_layer = min(z, HEIGHT-z) < sum(TARGET_HEIGHTS_M)
            else:
                in_layer = cell["type"] == "hex8"
            cell.update(role="layer" if in_layer else "core", region="fluid")
        report = inspect_layers(nodes, cells, wall_faces, contract)
        for row in report["face_results"]:
            name = names[row["wall_face_id"]]
            by_wall[name][row["status"]] += 1
            measured[len(row["layers"])] += 1
            errors.update(issue["code"] for issue in row["issues"])
        for i, err in enumerate(report["max_layer_relative_errors"]):
            if err is not None:
                maxima[i] = max(maxima[i], err)
        max_total = max(max_total, report["max_total_height_relative_error"] or 0.)
    totals = sum(by_wall.values(), Counter())
    count = sum(totals.values())
    return {**contract, "target_faces": count, "verified": totals["verified"], "violated": totals["violated"],
            "unknown": totals["unknown"], "coverage_fraction": totals["verified"]/count,
            "max_layer_relative_errors": [v if any(k > i for k in measured) else None for i, v in enumerate(maxima)],
            "max_total_height_relative_error": max_total if measured[3] else None,
            "measured_layers_per_face_histogram": dict(sorted(measured.items())),
            "issue_occurrences": dict(errors), "by_wall": dict(by_wall)}


def inspect(root, route):
    digest = sha256_file(root / MESH)
    manifest = json.loads((root / "producer.json").read_text(encoding="utf-8"))
    if manifest["saved_sha256"] != digest:
        raise ValueError("Changed MSH bytes before native reopen")
    with (root / MESH).open("rb") as stream:
        if stream.readline().strip() != b"$MeshFormat" or stream.readline().split()[0] != b"4.1":
            raise ValueError("Expected MSH 4.1 on disk")
    gmsh = _native()
    try:
        gmsh.open(str(root / MESH))
        ids, xyz, _ = gmsh.model.mesh.getNodes()
        nodes = {int(n): tuple(float(v) for v in xyz[i*3:i*3+3]) for i, n in enumerate(ids)}
        cells = list(elements(gmsh, 3))
        surfaces = read_surfaces(gmsh, nodes)
        native_quality = quality(gmsh, cells, nodes)
        volumes = gmsh.model.mesh.getElementQualities([c["id"] for c in cells], "volume")
        if len(volumes) != len(cells) or not all(math.isfinite(v) and v > 0 for v in volumes):
            raise ValueError("Incomplete or nonpositive native volume census")
        volume = math.fsum(volumes)
    finally:
        gmsh.finalize()
    pts = footprint()
    expected = HEIGHT/2 * math.fsum(ax*by-ay*bx for (ax, ay), (bx, by) in zip(pts, pts[1:]+pts[:1]))
    if not math.isclose(volume, expected, rel_tol=1e-8):
        raise ValueError("Reopened mesh volume disagrees with union outline")
    families = Counter(c["type"] for c in cells)
    if set(families) != {"hex8", "prism6"}:
        raise ValueError("Expected both hex8 and prism6 in reopened hybrid mesh")
    connectivity = topology(cells, surfaces)
    wall_report = layers(nodes, cells, surfaces)
    reasons = [k for k, row in native_quality.items() if row["minimum"] < QUALITY_FLOOR]
    if wall_report["verified"] != wall_report["target_faces"]:
        reasons.append("incomplete_strict_wall_coverage")
    report = {"schema": "am10-gmsh-f01-evaluation/v1", "case": "F01",
              "geometry": {"section_mm": [10, 10], "trunk_length_mm": 20, "branch_length_mm": 20,
                           "branch_angles_deg": [-45, 45], "integrated_mesh_volume_m3": volume,
                           "analytic_union_volume_m3": expected},
              "route": route, "mesh_family": "hybrid_hex8_prism6",
              "core_characteristic_size_m": BULK_SIZE, "gmsh_version": VERSION, "msh_version": "4.1",
              "producer_pid": manifest["producer_pid"], "reader_pid": os.getpid(),
              "reader_parent_pid": os.getppid(), "saved_sha256": manifest["saved_sha256"], "read_sha256": digest,
              "node_count": len(nodes), "cell_count": len(cells), "cell_families": families,
              "topology": connectivity,
              "port_face_counts": {key: len(surfaces[key]) for key in sorted(PORTS)},
              "quality_floor": QUALITY_FLOOR, "native_quality": native_quality, "wall_layers": wall_report,
              "status": "limited" if reasons else "accepted", "failed_gates": reasons}
    _write_json(root / "reader.json", report)


def _attempt(root, python, route):
    root.mkdir(parents=True, exist_ok=False)
    workers = {}
    for role, action, filename in (("producer", "generate", "producer.json"), ("reader", "inspect", "reader.json")):
        command = [str(Path(python).resolve(strict=True)), "-B", "-X", "utf8", str(Path(__file__).resolve()), "--worker", action, "--route", route,
                   "--out-root", str(root)]
        process = _child(command, root, f"{role}.log", 600)
        if process["status"] != "pass" or not process["cleanup_verified"]:
            log = root / f"{role}.log"
            if log.is_file():
                with log.open("rb") as stream:
                    stream.seek(max(0, log.stat().st_size - 16384))
                    lines = stream.read().decode("utf-8", errors="replace").splitlines()
                print(f"--- {route}/{role}.log (last 30 lines) ---", file=sys.stderr)
                print("\n".join(lines[-30:]), file=sys.stderr)
            raise ValueError(f"{route}/{role} failed: {process['status']}; see {role}.log")
        receipt = json.loads((root / filename).read_text(encoding="utf-8"))
        if not _bind_worker(receipt, process, role):
            raise ValueError(f"Unbound {role} receipt")
        workers[role] = {process["pid"], process["worker_pid"]}
    if workers["producer"] & workers["reader"]:
        raise ValueError("Producer/reader process identities overlap")
    public = {k: v for k, v in receipt.items() if not k.endswith("_pid")}
    public["independent_process_reopen_verified"] = True
    public["evaluation_code_sha256"] = sha256_file(Path(__file__))
    _write_json(root / "evaluation.json", public)
    return public


def evaluate(root, python):
    root.mkdir(parents=True, exist_ok=False)
    field = _attempt(root / "field", python, "field")
    fitted = _attempt(root / "fitted", python, "fitted")
    report = {"schema": "am10-gmsh-f01-comparison/v1", "case": "F01",
              "status": "accepted" if any(r["status"] == "accepted" for r in (field, fitted)) else "limited",
              "field_method": "Gmsh BoundaryLayer field, three target increments, unstructured triangular core",
              "fitted_method": "Mitered three-layer quadrilateral wall strips, unstructured triangular core",
              "attempts": [field, fitted]}
    _write_json(root / "evaluation.json", report)
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out-root", type=Path, required=True)
    parser.add_argument("--python", default=sys.executable)
    parser.add_argument("--worker", choices=("generate", "inspect"), help=argparse.SUPPRESS)
    parser.add_argument("--route", choices=("field", "fitted"), help=argparse.SUPPRESS)
    args = parser.parse_args(argv)
    if args.worker and not args.route:
        parser.error("worker requires a route")
    if args.worker == "generate":
        produce(args.out_root, args.route)
    elif args.worker == "inspect":
        inspect(args.out_root, args.route)
    else:
        result = evaluate(args.out_root, args.python)
        print(json.dumps({"status": result["status"], "routes": [r["status"] for r in result["attempts"]],
                          "report": "evaluation.json"}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
