"""Exact closed NACA 0020 STEP construction and curvature-adaptive native meshing.

The analytic profile is a polynomial in sqrt(x/chord). Expressing it in a
Bernstein basis gives a single clamped B-spline on each side with exact end
tangents, including the leading-edge radius and closed trailing-edge wedge.
"""
import math
import re
from pathlib import Path

from am06_gmsh_producer import sha256_file


VERSION = "4.15.2"
BOUNDARIES = ("inlet", "outlet", "airfoil_wall", "top_bottom_wall", "side_walls")
LENGTH, WIDTH, HEIGHT = 8.0, 2.4, 1.0  # CAD design dimensions in mm
CHORD, THICKNESS_RATIO = 3.0, 0.20
LE_X, MID_Y = (LENGTH - CHORD) / 2, WIDTH / 2
COEFFS = (0.2969, -0.1260, -0.3516, 0.2843, -0.1036)


def airfoil_spec():
    """Return the portable nominal design, independent of the native API."""
    slope = 5 * THICKNESS_RATIO * sum(
        a * p for a, p in zip(COEFFS, (0.5, 1, 2, 3, 4)))
    return {"profile": "NACA 0020 closed trailing edge", "step_unit": "mm",
            "mesh_unit": "m", "chord_mm": CHORD, "thickness_ratio": THICKNESS_RATIO,
            "channel_dimensions_mm": [LENGTH, WIDTH, HEIGHT],
            "leading_edge_xy_mm": [LE_X, MID_Y],
            "trailing_edge_xy_mm": [LE_X + CHORD, MID_Y],
            "leading_edge_radius_mm": CHORD * (5 * THICKNESS_RATIO * COEFFS[0]) ** 2 / 2,
            "trailing_edge_wedge_deg": math.degrees(2 * math.atan(abs(slope))),
            "boundary_names": list(BOUNDARIES)}


def _native():
    import gmsh
    if gmsh.__version__ != VERSION or gmsh.isInitialized():
        raise ValueError("A fresh Gmsh 4.15.2 session is required")
    gmsh.initialize([], readConfigFiles=False)
    gmsh.option.setNumber("General.NumThreads", 1)
    gmsh.option.setNumber("General.Terminal", 0)
    return gmsh


def _profile(occ):
    le = occ.addPoint(LE_X, MID_Y, 0.)
    te = occ.addPoint(LE_X + CHORD, MID_Y, 0.)
    n = 8
    # Control coordinates B_i of a power polynomial sum a_k u^k:
    # B_i = sum_{k <= i} a_k binom(i,k)/binom(n,k).
    curves = []
    for side in (1, -1):
        points = [le]
        for i in range(1, n):
            x = LE_X + CHORD * math.comb(i, 2) / math.comb(n, 2)
            y = MID_Y + side * CHORD * 5 * THICKNESS_RATIO * sum(
                a * math.comb(i, k) / math.comb(n, k)
                for k, a in zip((1, 2, 4, 6, 8), COEFFS) if k <= i)
            points.append(occ.addPoint(x, y, 0.))
        curves.append(occ.addBSpline([*points, te], degree=n, knots=[0., 1.],
                                    multiplicities=[n + 1, n + 1]))
    return occ.addWire([curves[0], -curves[1]], checkClosed=True)


def _label_exported_faces(path):
    """Name the eight ADVANCED_FACEs in our OCC AP214 export without changing shape.

    OCC's basic writer leaves the representation_item names empty. Identify each
    face by the referenced supporting surface, independent of Part 21 entity order.
    This routine is restricted to this generator's plane/extrusion STEP layout.
    """
    content = path.read_text(encoding="ascii")
    definitions = dict(re.findall(r"#(\d+)\s*=\s*([^;]+);", content))
    groups = {name: [] for name in BOUNDARIES}

    def numbers(entity):
        body = definitions[entity]
        match = re.fullmatch(r"(?:CARTESIAN_POINT|DIRECTION)\('',\(([^)]+)\)\)", body)
        if match is None:
            raise ValueError("Unexpected STEP plane placement coordinates")
        return tuple(float(v) for v in match[1].split(","))

    def replace_face(match):
        face, bounds, surf, sense = match.groups()
        support = definitions[surf]
        if support.startswith("SURFACE_OF_LINEAR_EXTRUSION("):
            name = "airfoil_wall"
        elif support.startswith("PLANE("):
            placement, = re.findall(r"#(\d+)", support)
            origin, normal, _ = re.findall(r"#(\d+)", definitions[placement])
            direction = numbers(normal)
            axis = max(range(3), key=lambda k: abs(direction[k]))
            if abs(abs(direction[axis]) - 1) > 1e-10:
                raise ValueError("Unexpected oblique NACA benchmark plane")
            if axis == 0:
                x = numbers(origin)[0]
                if min(abs(x), abs(x - LENGTH)) > 1e-8:
                    raise ValueError("Unexpected STEP port plane")
                name = "inlet" if abs(x) < 1e-8 else "outlet"
            else:
                name = "side_walls" if axis == 1 else "top_bottom_wall"
        else:
            raise ValueError("Unexpected STEP support surface")
        groups[name].append(int(face))
        return f"#{face} = ADVANCED_FACE('{name}',{bounds},#{surf},{sense});"

    pattern = r"#(\d+)\s*=\s*ADVANCED_FACE\('',(\([^)]*\)),#(\d+),(\.[TF]\.)\);"
    labeled = re.sub(pattern, replace_face, content)
    if [len(groups[k]) for k in BOUNDARIES] != [1, 1, 2, 2, 2]:
        raise ValueError("STEP face names did not cover the complete exterior")
    path.write_text(labeled, encoding="ascii")
    return groups


def export_step(path):
    """Write one connected fluid body in millimetres and return its identity."""
    path = Path(path)
    if path.exists():
        raise FileExistsError(path.name)
    gmsh = _native()
    try:
        gmsh.model.add("NACA0020")
        gmsh.option.setString("Geometry.OCCTargetUnit", "MM")
        occ = gmsh.model.occ
        corners = [occ.addPoint(x, y, 0.) for x, y in
                   ((0, 0), (LENGTH, 0), (LENGTH, WIDTH), (0, WIDTH))]
        lines = [occ.addLine(p, corners[(i + 1) % 4]) for i, p in enumerate(corners)]
        base = occ.addPlaneSurface([occ.addWire(lines, checkClosed=True), _profile(occ)])
        occ.extrude([(2, base)], 0., 0., HEIGHT)
        # Discard orphan control points before exporting the one fluid solid.
        occ.synchronize()
        keep = set(gmsh.model.getBoundary(gmsh.model.getEntities(3), recursive=True))
        occ.remove([p for p in gmsh.model.getEntities(0) if p not in keep])
        occ.synchronize()
        gmsh.write(str(path))
    finally:
        gmsh.finalize()
    face_ids = _label_exported_faces(path)
    return {"step_face_entity_ids": face_ids, "step_sha256": sha256_file(path), "nominal": airfoil_spec(),
            "boundary_names": list(BOUNDARIES)}


def _boundary_names(gmsh, volume):
    occ = gmsh.model.occ
    groups = {name: [] for name in BOUNDARIES}
    for _, tag in gmsh.model.getBoundary([(3, volume)]):
        x, y, z = occ.getCenterOfMass(2, tag)
        if gmsh.model.getType(2, tag) != "Plane":
            name = "airfoil_wall"
        elif abs(z) < 1e-9 or abs(z - HEIGHT * 1e-3) < 1e-9:
            name = "top_bottom_wall"
        elif abs(x) < 1e-9:
            name = "inlet"
        elif abs(x - LENGTH * 1e-3) < 1e-9:
            name = "outlet"
        elif abs(y) < 1e-9 or abs(y - WIDTH * 1e-3) < 1e-9:
            name = "side_walls"
        else:
            raise ValueError("Imported planar face does not match a channel boundary")
        groups[name].append(tag)
    if [len(groups[k]) for k in BOUNDARIES] != [1, 1, 2, 2, 2]:
        raise ValueError("Expected the eight exterior faces of one through-fin fluid channel")
    return groups


def _threshold(field, selector, entities, small, big, near, far):
    distance = field.add("Distance")
    field.setNumbers(distance, selector, entities)
    if selector == "CurvesList":
        field.setNumber(distance, "Sampling", 200)
    threshold = field.add("Threshold")
    field.setNumber(threshold, "InField", distance)
    for key, value in (("SizeMin", small), ("SizeMax", big),
                       ("DistMin", near), ("DistMax", far)):
        field.setNumber(threshold, key, value)
    return threshold


def _mesh_import(gmsh, step_path, mesh_path, heights):
    gmsh.model.add("Imported_NACA0020")
    gmsh.option.setString("Geometry.OCCTargetUnit", "M")
    occ = gmsh.model.occ
    volumes = occ.importShapes(str(step_path))
    occ.synchronize()
    if len(volumes) != 1 or volumes[0][0] != 3:
        raise ValueError("Expected one imported fluid volume")
    volume = volumes[0][1]
    groups = _boundary_names(gmsh, volume)
    imported_volume = occ.getMass(3, volume)
    bottom, top = sorted(groups["top_bottom_wall"], key=lambda t: occ.getCenterOfMass(2, t)[2])
    thickness = occ.getCenterOfMass(2, top)[2] - occ.getCenterOfMass(2, bottom)[2]
    if sum(heights) * 2 >= thickness:
        raise ValueError("Prescribed upper and lower layer stacks intersect")
    # Gmsh's structured extrusion constraints attach at extrusion creation.
    # Retain the STEP cap (including its trim wires), replace only its prism sweep,
    # then check the reconstructed volume against the independent STEP volume.
    cap = occ.copy([(2, bottom)])
    occ.remove(volumes, recursive=True)
    occ.synchronize()
    foil_edges = [e for e in gmsh.model.getBoundary(cap) if gmsh.model.getType(*e) == "BSpline"]
    if len(foil_edges) != 2:
        raise ValueError("Imported NACA trim wires were lost")
    foil_points = sorted(set(p for edge in foil_edges for p in gmsh.model.getBoundary([edge])))
    shell = sum(heights)
    # Grade the remaining wall-normal core continuously away from each stack.
    core_half = thickness / 2 - shell
    core_ratio = 1.20
    rows = math.ceil(math.log1p(core_half * (core_ratio - 1) / heights[-1])
                     / math.log(core_ratio))
    weights = [core_ratio ** i for i in range(1, rows + 1)]
    scale = core_half / math.fsum(weights)
    core_side = [w * scale for w in weights]
    lower = [*heights, *core_side]
    dz = [*lower, *reversed(lower)]
    levels = [math.fsum(dz[:i + 1]) / thickness for i in range(len(dz))]
    levels[-1] = 1.0
    made = occ.extrude(cap, 0., 0., thickness, [1] * len(dz), levels, recombine=True)
    occ.synchronize()
    volume = next(t for d, t in made if d == 3)
    if not math.isclose(occ.getMass(3, volume), imported_volume, rel_tol=1e-9):
        raise ValueError("Imported fluid volume changed during swept meshing")
    groups = _boundary_names(gmsh, volume)
    for name, entities in groups.items():
        gmsh.model.addPhysicalGroup(2, entities, name=name)
    gmsh.model.addPhysicalGroup(3, [volume], name="fluid")
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 40)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeMin", 1e-5)
    bulk, near_foil, tip_size = 3.2e-4, 6e-5, 1.6e-5
    gmsh.option.setNumber("Mesh.MeshSizeMax", bulk)
    field = gmsh.model.mesh.field
    face_size = _threshold(field, "CurvesList", [t for _, t in foil_edges], near_foil,
                           bulk, 5e-5, 5e-4)
    tip = _threshold(field, "PointsList", [t for _, t in foil_points], tip_size,
                     bulk, 2.0e-5, 4.0e-4)
    background = field.add("Min")
    field.setNumbers(background, "FieldsList", [face_size, tip])
    field.setAsBackgroundMesh(background)
    bl = field.add("BoundaryLayer")
    side_edges = [edge for edge in gmsh.model.getBoundary(cap)
                  if min(abs(occ.getCenterOfMass(*edge)[1]),
                         abs(occ.getCenterOfMass(*edge)[1] - WIDTH * 1e-3)) < 1e-9]
    if len(side_edges) != 2 or len(foil_points) != 2:
        raise ValueError("Imported fin section and channel side edge counts disagree")
    field.setNumbers(bl, "CurvesList", [t for _, t in foil_edges + side_edges])
    field.setNumbers(bl, "PointsList", [p for edge in side_edges
                                        for _, p in gmsh.model.getBoundary([edge])])
    field.setNumber(bl, "Size", heights[0])
    field.setNumber(bl, "Ratio", heights[1] / heights[0])
    field.setNumber(bl, "Thickness", shell + heights[-1] / 2)
    field.setNumber(bl, "Quads", 1)
    # At the outward fan of the sharp trailing edge, avoid a single
    # highly skewed cell spanning both face normals.
    te = max(foil_points, key=lambda p: gmsh.model.getValue(*p, [])[0])[1]
    field.setNumbers(bl, "FanPointsList", [te])
    field.setNumbers(bl, "FanPointsSizesList", [12])
    field.setAsBoundaryLayer(bl)
    gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
    gmsh.option.setNumber("Mesh.Binary", 1)
    gmsh.model.mesh.generate(3)
    gmsh.write(str(mesh_path))
    return {"method": "OCC imported trimmed cap swept through measured STEP height",
            "step_volume_m3": imported_volume, "step_height_m": thickness,
            "curvature_elements_per_circle": 40, "bulk_size_m": bulk,
            "airfoil_wall_size_m": near_foil, "leading_trailing_edge_size_m": tip_size,
            "spanwise_cell_heights_m": dz, "airfoil_boundary_layer": "Gmsh BoundaryLayer quads",
            "trailing_edge_fan_elements": 12, "side_wall_boundary_layer": "Gmsh BoundaryLayer quads"}


def mesh_step(step_path, mesh_path, *, expected_sha256, target_heights_m):
    """Mesh a hash-bound NACA benchmark STEP in SI and publish native identities."""
    step_path, mesh_path = Path(step_path), Path(mesh_path)
    if mesh_path.exists():
        raise FileExistsError(mesh_path.name)
    digest = sha256_file(step_path)
    if digest != expected_sha256:
        raise ValueError("STEP SHA-256 mismatch")
    heights = list(target_heights_m)
    if len(heights) != 6 or not all(type(v) in (int, float) and math.isfinite(v) and v > 0
                                    for v in heights):
        raise ValueError("Expected six finite positive boundary-layer heights")
    if not all(math.isclose(b / a, heights[1] / heights[0], rel_tol=1e-10)
               for a, b in zip(heights, heights[1:])):
        raise ValueError("Gmsh BoundaryLayer requires geometric growth")
    gmsh = _native()
    try:
        generation = _mesh_import(gmsh, step_path, mesh_path, heights)
    finally:
        gmsh.finalize()
    return {"step_sha256": digest, "mesh_sha256": sha256_file(mesh_path),
            "generation": generation, "nominal": airfoil_spec(),
            "boundary_names": list(BOUNDARIES), "target_heights_m": heights}
