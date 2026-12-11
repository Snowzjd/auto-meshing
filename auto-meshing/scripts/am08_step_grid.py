"""Build conforming hex blocks from a certified orthogonal STEP cell complex.

The OCC reader supplies SI coordinate planes, material-domain occupancy, and
named exterior cuts. Each open cut stays in its imported plane. All no-slip
faces get independent physics-sized mitered stacks, including fluid sides of
solid interfaces. No meshing coordinates or domain positions are benchmark
constants in this adapter.
"""

from collections import defaultdict
from itertools import pairwise, product
from math import ceil, fsum, isfinite

from am08_benchmark_geometry import _CORNERS, _SIDES, _directions


def _subdivide(planes, spacing, limit):
    axes, parents, anchors = [], [], []
    for axis in planes:
        values, indices, edges = [], [], [0]
        for i, (lo, hi) in enumerate(pairwise(axis)):
            width = hi - lo
            ratio = width / spacing
            if not isfinite(ratio) or ratio > limit:
                raise ValueError("STEP pitch would create too many logical blocks on one axis")
            count = max(1, ceil(ratio))
            if len(indices) + count > limit:
                raise ValueError("STEP pitch exceeds the per-axis block limit")
            values.extend(lo + width * j / count for j in range(count))
            indices.extend([i] * count)
            edges.append(len(indices))
        values.append(axis[-1])
        axes.append(values)
        parents.append(indices)
        anchors.append(edges)
    return axes, parents, anchors


def _step(ijk, axis, side):
    point = list(ijk)
    point[axis] += side
    return tuple(point)


def _corners(ijk):
    return [tuple(i + k for i, k in zip(ijk, offsets)) for offsets in _CORNERS]


def _tile(ijk, face):
    corners = _corners(ijk)
    return tuple(corners[i] for i in face)


def _key(row):
    return tuple(sorted(row))


def _edges(cycle):
    return zip(cycle, cycle[1:] + cycle[:1])


def _face_groups(plan):
    kinds = {row["name"]: row["kind"] for row in plan["domains"]}
    fluids = {name for name, kind in kinds.items() if kind == "fluid"}
    walls = {}
    locked = None
    for name, row in plan["boundary_layers"].items():
        domain = row["domain"]
        heights = row["target_heights_m"]
        result = row.get("physics_result", {})
        if (domain not in fluids or domain in walls or row["mode"] != "physics"
                or len(heights) != 6 or any(not isfinite(h) or h <= 0 for h in heights)
                or result.get("status") != "pass" or result.get("target_y_plus", 2) > 1
                or row["relative_tolerance"] > .05):
            raise ValueError("STEP grid requires one passing six-layer physics group per fluid domain")
        if locked is not None and heights != locked:
            raise ValueError("all STEP fluid domains require one common six-layer array")
        walls[domain] = name
        locked = heights
    if set(walls) != fluids or not locked:
        raise ValueError("every fluid domain must have one passing six-layer physics group")
    interfaces = {}
    for name, row in plan["interfaces"].items():
        pair = frozenset((row["left_domain"], row["right_domain"]))
        if pair in interfaces or not row["conformal"]:
            raise ValueError("STEP grid requires one exact conformal group per declared interface")
        if pair <= fluids:
            raise ValueError("STEP wall stacks support fluid-solid and solid-solid interfaces")
        interfaces[pair] = name
    cuts = {name: row["domain"] for name, row in plan["ports"].items()}
    for row in plan["periodic_pairs"].values():
        for side in ("source_boundary", "target_boundary"):
            name = row[side]
            if name in cuts:
                raise ValueError("a named STEP cut can only have one port or periodic role")
            cuts[name] = row["domain"]
    names = [*walls.values(), *interfaces.values(), *cuts,
             *(f"exterior:{name}" for name in kinds if name not in fluids)]
    if len(set(names)) != len(names):
        raise ValueError("STEP physical surface names are not unique")
    return kinds, fluids, walls, interfaces, cuts, locked


def _fixed_plane(fixed, index, displacement):
    if fixed.setdefault(index, displacement) != displacement:
        raise ValueError("STEP shell cannot mix opposing wall normals or open cuts on one domain plane")


def build_grid(assembly, plan, *, pitch_factor=5.0, max_blocks=150000):
    """Return the AM-08 Gmsh block-writer shape from imported CAD evidence.

    assembly.axes_m contains three ordered coordinate lists. assembly.regions
    maps coarse interval-index triples to domains, with no key for voids.
    assembly.boundaries maps (coarse_interval, axis, outward_sign) to the
    imported physical name of each port or periodic cut face.
    """
    if plan.get("status") != "planned" or plan.get("mesh_family") != "all_hex":
        raise ValueError("an accepted all_hex STEP plan is required")
    if type(pitch_factor) not in (int, float) or not isfinite(pitch_factor) or pitch_factor <= 0:
        raise ValueError("STEP pitch factor must be finite and positive")
    if type(max_blocks) is not int or max_blocks < 1:
        raise ValueError("STEP block limit must be a positive integer")

    kinds, fluids, wall_names, interface_names, cut_names, heights = _face_groups(plan)
    planes, material, boundary_cuts = (
        assembly["axes_m"], assembly["regions"], assembly["boundaries"]
    )
    if (len(planes) != 3 or any(len(axis) < 2 or not all(isfinite(x) for x in axis)
                               or any(hi <= lo for lo, hi in pairwise(axis)) for axis in planes)):
        raise ValueError("the STEP coordinate census must have three strictly increasing axes")
    dimensions = tuple(len(axis) - 1 for axis in planes)
    if (set(material.values()) != set(kinds) or any(len(index) != 3
            or any(type(i) is not int or not 0 <= i < n for i, n in zip(index, dimensions))
            for index in material)):
        raise ValueError("the STEP region census and declared domains do not agree")

    for (parent, axis, side), name in boundary_cuts.items():
        if (type(axis) is not int or not 0 <= axis < 3 or side not in (-1, 1)
                or name not in cut_names or material.get(parent) != cut_names[name]
                or _step(parent, axis, side) in material):
            raise ValueError(f"invalid imported open cut: {name}")
    if set(boundary_cuts.values()) != set(cut_names):
        raise ValueError("the imported STEP cut census does not match the CAD plan")

    spacing = pitch_factor * heights[0]
    if not isfinite(spacing) or spacing <= 0:
        raise ValueError("STEP pitch exceeds the coordinate precision")
    axes, parents, anchors = _subdivide(planes, spacing, max_blocks)
    sizes = tuple(len(axis) - 1 for axis in axes)
    if sizes[0] * sizes[1] * sizes[2] > max_blocks:
        raise ValueError("STEP logical volume exceeds the block limit")

    refined = {}
    for index in product(*(range(n) for n in sizes)):
        parent = tuple(axis[i] for axis, i in zip(parents, index))
        if parent in material:
            refined[index] = parent, material[parent]

    fixed = {d: [dict(), dict(), dict()] for d in fluids}
    members = defaultdict(list)
    wall_tiles = []
    interface_tiles = []
    cut_tiles = []
    cut_edges = defaultdict(set)
    for index, (parent, domain) in refined.items():
        for axis, side, face in _SIDES:
            adjacent = refined.get(_step(index, axis, side))
            neighbor = adjacent[1] if adjacent else None
            if neighbor == domain:
                continue
            tile = _tile(index, face)
            plane = index[axis] + (side > 0)
            anchor = anchors[axis][parent[axis] + (side > 0)]
            if plane != anchor:
                raise ValueError("a refined STEP face left its imported coordinate plane")
            if neighbor is not None:
                name = interface_names.get(frozenset((domain, neighbor)))
                if not name:
                    raise ValueError("undeclared material contact in STEP")
                if domain < neighbor:
                    interface_tiles.append((tile, name))
            if domain not in fluids:
                continue
            name = boundary_cuts.get((parent, axis, side))
            if name:
                _fixed_plane(fixed[domain][axis], plane, 0)
                cut_tiles.append((domain, tile, name))
                for edge in _edges(tile):
                    cut_edges[domain, _key(edge)].add(name)
            else:
                _fixed_plane(fixed[domain][axis], plane, -side)
                wall_tiles.append((domain, tile))

    if len(refined) + len(heights)*len(wall_tiles) > max_blocks:
        raise ValueError("STEP volume and six-layer shell exceed the block limit")
    shifts = {d: [_directions(a, p) for a, p in zip(axes, region)]
              for d, region in fixed.items()}
    distances = [0.0, *(fsum(heights[:i]) for i in range(1, len(heights)+1))]
    total = distances[-1]
    nodes, by_coords, cells = {}, {}, []

    def point(ijk, domain, distance):
        xyz = tuple(a[i] + (shifts[domain][j][i]*distance if distance else 0.0)
                    for j, (i, a) in enumerate(zip(ijk, axes)))
        if xyz not in by_coords:
            tag = len(nodes) + 1
            by_coords[xyz] = tag
            nodes[tag] = xyz
        return by_coords[xyz]

    for idx, (_, domain) in refined.items():
        role = "core" if domain in fluids else "solid"
        distance = total if role == "core" else 0.0
        if distance and any(
            axis[i+1] + shifts[domain][j][i+1]*distance <= axis[i] + shifts[domain][j][i]*distance
            for j,(axis,i) in enumerate(zip(axes,idx))
        ):
            raise ValueError("STEP near-wall shell crosses or collapses an imported core interval")
        row = tuple(point(i, domain, distance) for i in _corners(idx))
        cells.append((domain, role, row))

    wall_faces = {}
    cut_faces = {}
    expected_interfaces = {}
    for domain, tile, name in cut_tiles:
        quad = tuple(point(i, domain, total) for i in tile)
        cut_faces[_key(quad)] = name
    for tile, name in interface_tiles:
        quad = tuple(point(i, None, 0.0) for i in tile)
        expected_interfaces[_key(quad)] = name

    for domain, tile in wall_tiles:
        rings = [tuple(point(i, domain, distance) for i in tile) for distance in distances]
        wall_faces[_key(rings[0])] = wall_names[domain]
        for outer, inner in pairwise(rings):
            cells.append((domain, "layer", inner + outer))
            for i, edge in enumerate(_edges(tile)):
                names = cut_edges.get((domain, _key(edge)), ())
                if len(names) > 1:
                    raise ValueError("a STEP shell edge touches multiple distinct open-cut names")
                if names:
                    j = (i + 1) % 4
                    quad = inner[i], inner[j], outer[j], outer[i]
                    cut_faces[_key(quad)] = next(iter(names))

    uncovered, paired = {}, set()
    seen_interfaces = set()
    for domain, _, row in cells:
        for _, _, indices in _SIDES:
            quad = tuple(row[i] for i in indices)
            key = _key(quad)
            if key in paired:
                raise ValueError("STEP shell contains a nonmanifold refined face")
            previous = uncovered.pop(key, None)
            if previous is None:
                uncovered[key] = domain, quad
                continue
            paired.add(key)
            other_domain, _ = previous
            if other_domain != domain:
                name = expected_interfaces.get(key)
                if name is None:
                    raise ValueError("refined STEP material interface does not lie on its imported face")
                members[name].append(quad)
                seen_interfaces.add(key)
                if key in wall_faces:
                    members[wall_faces[key]].append(quad)
    if seen_interfaces != set(expected_interfaces):
        raise ValueError("a CAD-declared STEP interface is missing from the refined mesh")

    used_cuts = set()
    for key, (domain, quad) in uncovered.items():
        if key in cut_faces:
            members[cut_faces[key]].append(quad)
            used_cuts.add(key)
        elif key in wall_faces:
            members[wall_faces[key]].append(quad)
        elif domain not in fluids:
            members[f"exterior:{domain}"].append(quad)
        else:
            raise ValueError(f"unnamed or disconnected external STEP face in {domain}")
    if used_cuts != set(cut_faces):
        raise ValueError("a named STEP open cut became an internal face")
    if not set(wall_faces) <= uncovered.keys() | seen_interfaces:
        raise ValueError("a target STEP wall became an internal face")
    for name in [*wall_names.values(), *interface_names.values(), *cut_names]:
        if not members[name]:
            raise ValueError(f"empty imported physical group: {name}")
    return {"nodes": nodes, "cells": cells, "surfaces": dict(members)}
