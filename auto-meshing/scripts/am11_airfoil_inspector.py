"""Independently reopen a native airfoil MSH and measure geometry and layers."""

from collections import Counter, defaultdict, deque
from math import dist, fsum, isfinite, sqrt

from am08_multidomain_inspector import _FACES as _FACE_LAYOUTS
from am08_nlayer_inspector import _FaceIssue, _face_geometry


GMSH_VERSION = "4.15.2"
QUALITY_FLOOR = 0.20
FACE_NAMES = ("inlet", "outlet", "airfoil_wall", "top_bottom_wall", "side_walls")
KINDS = {4: ("tet4", 4), 5: ("hex8", 8), 6: ("prism6", 6), 7: ("pyramid5", 5)}
SURFACE_KINDS = {2: 3, 3: 4}
OPPOSITE = {"hex8": (1, 0, 4, 5, 2, 3), "prism6": (1, 0, None, None, None)}
_FACES = {kind: faces for kind, (_, faces) in _FACE_LAYOUTS.items()}
PLANE_TOLERANCE_M = 2e-9
LE_X, TE_X = .0025, .0055
FEATURE_EXTENT_M = .00015


def require(condition, message):
    if not condition:
        raise ValueError(message)


def _read_elements(gmsh, dimension, entity, widths):
    types, all_tags, all_nodes = gmsh.model.mesh.getElements(dimension, entity)
    for typ, tags, flat in zip(types, all_tags, all_nodes):
        typ = int(typ)
        require(typ in widths, f"unexpected native element type {typ} in dimension {dimension}")
        width = widths[typ]
        require(len(flat) == len(tags) * width, "invalid native connectivity length")
        values = iter(map(int, flat))
        for tag, cycle in zip(map(int, tags), zip(*([values] * width))):
            yield typ, tag, cycle


def _native_census(gmsh):
    tags, xyz, _ = gmsh.model.mesh.getNodes()
    coords = iter(map(float, xyz))
    nodes = dict(zip(map(int, tags), zip(coords, coords, coords)))
    require(len(nodes) == len(tags) and all(all(map(isfinite, p)) for p in nodes.values()), "invalid mesh nodes")
    groups = defaultdict(list)
    for dimension, group in gmsh.model.getPhysicalGroups(2):
        name = gmsh.model.getPhysicalName(dimension, group)
        require(name in FACE_NAMES and name not in groups, f"unexpected or duplicate surface group {name!r}")
        groups[name].extend(map(int, gmsh.model.getEntitiesForPhysicalGroup(dimension, group)))
    require(set(groups) == set(FACE_NAMES) and all(groups.values()), "physical boundary groups incomplete")
    volumes = [(dim, gmsh.model.getPhysicalName(dim, tag), list(gmsh.model.getEntitiesForPhysicalGroup(dim, tag)))
               for dim, tag in gmsh.model.getPhysicalGroups(3)]
    fluid = [entity for _, name, tags in volumes if name == "fluid" for entity in tags]
    require(set(fluid) == {tag for _, tag in gmsh.model.getEntities(3)}, "fluid group misses volume entities")
    surfaces, seen_surfaces = {}, set()
    for name, entities in groups.items():
        faces = []
        for ent in entities:
            for _, tag, cycle in _read_elements(gmsh, 2, ent, SURFACE_KINDS):
                key = tuple(sorted(cycle))
                require(key not in seen_surfaces and len(set(cycle)) == len(cycle), "duplicate or degenerate boundary face")
                seen_surfaces.add(key)
                faces.append((key, cycle))
        require(faces, f"empty physical boundary group {name}")
        surfaces[name] = faces
    cells, native_tags = [], set()
    for typ, tag, ids in _read_elements(gmsh, 3, -1, {typ: size for typ, (_, size) in KINDS.items()}):
        require(tag not in native_tags and len(ids) == len(set(ids)) and all(node in nodes for node in ids),
                "invalid native volume element identity")
        native_tags.add(tag)
        cells.append((tag, KINDS[typ][0], ids))
    require(nodes and cells, "empty native mesh")
    return nodes, cells, surfaces


def _cycle(cell, face):
    _, shape, ids = cell
    return tuple(ids[j] for j in _FACES[shape][face])


def _topology(cells, surfaces):
    owners = {}
    for index, cell in enumerate(cells):
        for face in range(len(_FACES[cell[1]])):
            key = tuple(sorted(_cycle(cell, face)))
            owner = owners.setdefault(key, [])
            require(len(owner) < 2, "nonmanifold volume face")
            owner.append((index, face))
    exterior = {key for key, owner in owners.items() if len(owner) == 1}
    require(exterior == {key for faces in surfaces.values() for key, _ in faces}, "named surface census differs from the fluid exterior")
    # Check flow connectivity with a bounded queue and the same full face map.
    visited = {0}
    queue = deque([0])
    while queue:
        idx = queue.popleft()
        for face in range(len(_FACES[cells[idx][1]])):
            key = tuple(sorted(_cycle(cells[idx], face)))
            for other, _ in owners[key]:
                if other not in visited:
                    visited.add(other)
                    queue.append(other)
    require(len(visited) == len(cells), "fluid contains disconnected volume cells")
    return owners


def _native_quality(gmsh, cells):
    native = [tag for tag, _, _ in cells]
    values = {}
    for name in ("minSJ", "minSICN", "volume"):
        measured = [float(value) for value in gmsh.model.mesh.getElementQualities(native, name)]
        require(len(measured) == len(cells) and all(map(isfinite, measured)), f"incomplete native {name}")
        values[name] = measured
    quality = {}
    for name, floor in (("minSJ", QUALITY_FLOOR), ("minSICN", QUALITY_FLOOR), ("volume", 0.0)):
        data = values[name]
        below = sum(x <= 0 for x in data) if name == "volume" else sum(x < floor for x in data)
        quality[name] = {"minimum": min(data), "below_gate_cells": below,
                         "evaluated_cells": len(cells), "threshold": floor}
    quality["volume"]["total"] = fsum(values["volume"])
    return quality, values


def _plane_groups(nodes, surfaces, bounds):
    lo, hi = bounds
    planes = {"inlet": (0, (lo[0],)), "outlet": (0, (hi[0],)),
              "top_bottom_wall": (2, (lo[2], hi[2])), "side_walls": (1, (lo[1], hi[1]))}
    for name, (axis, choices) in planes.items():
        for _, cycle in surfaces[name]:
            require(any(all(abs(nodes[n][axis] - plane) <= PLANE_TOLERANCE_M for n in cycle)
                        for plane in choices), f"boundary group {name} has a face off its STEP plane")


def _trace(nodes, cells, owners, start, targets, tolerance):
    visited, errors, prefix = set(), [], 0
    index, entry = start
    for target in targets:
        if index in visited:
            return prefix, errors, "layer_cycle"
        visited.add(index)
        shape = cells[index][1]
        opposite = OPPOSITE.get(shape)
        if opposite is None or opposite[entry] is None:
            return prefix, errors, f"no_opposite_face_{shape}"
        exit_face = opposite[entry]
        inside = _cycle(cells[index], entry)
        outside = _cycle(cells[index], exit_face)
        try:
            a, normal = _face_geometry([nodes[tag] for tag in inside])
            b, _ = _face_geometry([nodes[tag] for tag in outside])
        except (_FaceIssue, ValueError, ArithmeticError):
            return prefix, errors, "degenerate_layer_face"
        height = -fsum((v-u)*n for u, v, n in zip(a,b,normal))
        if not isfinite(height) or height <= 0:
            return prefix, errors, "nonpositive_normal_layer_height"
        error = abs(height / target - 1.0)
        if not isfinite(error):
            return prefix, errors, "nonfinite_layer_error"
        if error <= tolerance and prefix == len(errors):
            prefix += 1
        errors.append(error)
        candidates = owners[tuple(sorted(outside))]
        if len(candidates) != 2:
            return prefix, errors, "stack_ends_at_exterior"
        index, entry = next(owner for owner in candidates if owner[0] != index)
    return prefix, errors, "verified" if prefix == len(targets) and index not in visited else "layer_height_out_of_tolerance"


def _feature(cycle, nodes):
    x = fsum(nodes[n][0] for n in cycle) / len(cycle)
    if x <= LE_X + FEATURE_EXTENT_M:
        return "leading_edge"
    if x >= TE_X - FEATURE_EXTENT_M:
        return "trailing_edge"
    return "mid_chord"


def _wall_reports(nodes, cells, owners, surfaces, targets, native):
    names = ("airfoil_wall", "top_bottom_wall", "side_walls", "leading_edge", "trailing_edge", "mid_chord")
    counters = {name: {"faces": 0, "verified_full_stack_faces": 0, "reasons": Counter(),
                      "matching_prefix_histogram": Counter(), "maximum_measured_relative_errors": [None]*len(targets),
                      "owner_minSJ": None, "owner_minSICN": None} for name in names}
    for name in names[:3]:
        for key, cycle in surfaces[name]:
            owner = owners[key][0]
            prefix, errors, reason = _trace(nodes, cells, owners, owner, targets, .05)
            groups = (name, _feature(cycle, nodes)) if name == "airfoil_wall" else (name,)
            for group in groups:
                report = counters[group]
                report["faces"] += 1
                report["verified_full_stack_faces"] += reason == "verified"
                report["reasons"][reason] += 1
                report["matching_prefix_histogram"][str(prefix)] += 1
                for i, value in enumerate(errors):
                    previous = report["maximum_measured_relative_errors"][i]
                    report["maximum_measured_relative_errors"][i] = value if previous is None else max(value, previous)
                for metric in ("minSJ", "minSICN"):
                    field = "owner_" + metric
                    previous = report[field]
                    value = native[metric][owner[0]]
                    report[field] = value if previous is None else min(value, previous)
    for report in counters.values():
        report["coverage"] = report["verified_full_stack_faces"] / report["faces"] if report["faces"] else None
    return counters


def _nearest_airfoil(gmsh, step_path, samples):
    gmsh.initialize([], readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setString("Geometry.OCCTargetUnit", "MM")
        gmsh.model.occ.importShapes(str(step_path), highestDimOnly=True, format="step")
        gmsh.model.occ.synchronize()
        faces = [tag for _, tag in gmsh.model.getEntities(2) if gmsh.model.getType(2, tag) != "Plane"]
        require(faces, "STEP has no analytic or spline airfoil wall faces")
        distances = [float("inf")] * len(samples)
        for tag in faces:
            # OCC sometimes reports nonfinite closest-point results at singularities.
            # An unavailable result does not count as a zero distance.
            values, _ = gmsh.model.getClosestPoint(2, tag, [c * 1000 for p in samples for c in p])
            require(len(values) == 3 * len(samples), "invalid closest-point census")
            it = iter(map(float, values))
            for i, target in enumerate(zip(it,it,it)):
                if all(map(isfinite, target)):
                    distances[i] = min(distances[i],dist(samples[i], tuple(v/1000 for v in target)))
        require(all(map(isfinite, distances)), "airfoil STEP projection failed")
        return distances
    finally:
        gmsh.finalize()


def inspect_native(mesh, step, *, targets, cad_volume_m3):
    """Open both source and mesh in fresh native sessions and check each named face."""
    import gmsh

    require(gmsh.__version__ == GMSH_VERSION and not gmsh.isInitialized(), "fresh Gmsh 4.15.2 required")
    gmsh.initialize([], readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("General.NumThreads", 1)
        gmsh.open(str(mesh))
        nodes, cells, surfaces = _native_census(gmsh)
        quality, native = _native_quality(gmsh, cells)
    finally:
        gmsh.finalize()
    owners = _topology(cells,surfaces)
    bounds = [[aggregate(p[axis] for p in nodes.values()) for axis in range(3)] for aggregate in (min,max)]
    nominal = [[0.,0.,0.],[.008,.0024,.001]]
    require(all(abs(a-b) <= PLANE_TOLERANCE_M for row, want in zip(bounds, nominal) for a,b in zip(row,want)),
            "reopened mesh does not match benchmark bounds in SI")
    _plane_groups(nodes,surfaces,bounds)
    walls = _wall_reports(nodes,cells,owners,surfaces,targets,native)
    ids = sorted({n for _, cycle in surfaces["airfoil_wall"] for n in cycle})
    points = [nodes[n] for n in ids]
    centers = [tuple(fsum(nodes[n][axis] for n in cycle)/len(cycle) for axis in range(3))
               for _,cycle in surfaces["airfoil_wall"]]
    distances = _nearest_airfoil(gmsh,step,points+centers)
    point_error = max(distances[:len(points)])
    center_distance = distances[len(points):]
    local = {}
    for name in ("leading_edge","trailing_edge","mid_chord"):
        estimates = [v for (_,cycle),v in zip(surfaces["airfoil_wall"],center_distance) if _feature(cycle,nodes)==name]
        require(estimates, f"mesh omitted {name} wall faces")
        wanted_x = {"leading_edge":LE_X,"trailing_edge":TE_X}.get(name)
        local[name] = {"face_centers":len(estimates), "max_center_to_step_m":max(estimates)}
        if wanted_x is not None:
            local[name]["nearest_feature_vertex_distance_m"] = min(
                sqrt((p[0]-wanted_x)**2+(p[1]-.0012)**2) for p in points)
    volume_error = abs(quality["volume"]["total"]/cad_volume_m3-1)
    geometry_ok = (point_error <= 2e-7 and max(center_distance) <= 5e-6 and volume_error <= .002
                   and all(local[key]["nearest_feature_vertex_distance_m"] <= 2e-7
                           for key in ("leading_edge","trailing_edge")))
    quality_ok = all(row["below_gate_cells"]==0 for row in quality.values())
    layer_ok = all(walls[name]["coverage"]==1 for name in ("airfoil_wall","top_bottom_wall","side_walls"))
    failures = [name for name, passed in (("geometry_fidelity",geometry_ok),("native_quality",quality_ok),
                ("wall_layer_coverage",layer_ok)) if not passed]
    return {"status":"accepted" if not failures else "limited", "failed_gates":failures,
            "node_count":len(nodes),"cell_count":len(cells),"cell_families":dict(Counter(c[1] for c in cells)),
            "native_quality":quality,"mesh_bbox_m":bounds,"fluid_components":1,
            "boundary_faces":{k:len(v) for k,v in surfaces.items()},
            "wall_sequence_check":{"targets_m":targets,"relative_tolerance":.05,
                "scope":"Opposite-face normal-distance sequences with a next connected cell. No Fluent boundary layer evidence.",
                "groups":walls},
            "geometry_fidelity":{"max_node_to_step_m":point_error,"max_facet_center_to_step_m":max(center_distance),
               "mesh_to_cad_volume_relative_error":volume_error,"local":local,"status":"pass" if geometry_ok else "fail"}}
