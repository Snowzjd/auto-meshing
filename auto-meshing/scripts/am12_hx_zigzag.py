"""Public three-leg zigzag PCHE channel with a flush conformal solid plate."""

from collections import defaultdict
from itertools import product
from math import ceil, cos, fsum, isfinite, radians, sin

from am08_benchmark_geometry import _CORNERS, _SIDES


SEGMENT_LENGTH_M = 0.004
SEGMENT_HEADINGS_DEG = (-7.5, 7.5, -7.5)
CHANNEL_WIDTH_M = 0.0015
CHANNEL_HEIGHT_M = 0.001
PLATE_THICKNESS_M = 0.00035
METADATA = {
    "method": "Piecewise-linear centerline and analytic mitered normal offsets",
    "segment_lengths_m": [SEGMENT_LENGTH_M] * len(SEGMENT_HEADINGS_DEG),
    "segment_headings_deg": list(SEGMENT_HEADINGS_DEG),
    "turn_angles_deg": [b - a for a, b in zip(SEGMENT_HEADINGS_DEG, SEGMENT_HEADINGS_DEG[1:])],
    "channel_width_m": CHANNEL_WIDTH_M,
    "channel_height_m": CHANNEL_HEIGHT_M,
    "plate_thickness_m": PLATE_THICKNESS_M,
    "solid_location": "below entire fluid floor",
}


def _stations(count):
    """Return centers and their unit-offset vector on each cross-section plane."""
    headings = tuple(map(radians, SEGMENT_HEADINGS_DEG))
    directions = [(cos(angle), sin(angle)) for angle in headings]
    normals = [(-y, x) for x, y in directions]
    sections = [normals[0]]
    for left, right in zip(normals, normals[1:]):
        denominator = 1 + fsum(a * b for a, b in zip(left, right))
        sections.append(tuple((a + b) / denominator for a, b in zip(left, right)))
    sections.append(normals[-1])

    center = (0.0, 0.0)
    stations = [(center, sections[0])]
    for i, direction in enumerate(directions):
        end = tuple(a + b * SEGMENT_LENGTH_M for a, b in zip(center, direction))
        for step in range(1, count + 1):
            if step == count:
                stations.append((end, sections[i + 1]))
            else:
                fraction = step / count
                location = tuple(a + (b - a) * fraction for a, b in zip(center, end))
                # Both bounding section vectors have unit projection onto
                # the leg normal. Interpolating spreads the miter skew across
                # the full leg while preserving exact normal offsets.
                cross = tuple(a + (b - a) * fraction for a, b in zip(sections[i], sections[i + 1]))
                stations.append((location, cross))
        center = end
    return stations


def zigzag_grid(heights):
    """Construct shared SI hexahedral block corners and exact boundary groups."""
    heights = tuple(heights)
    if len(heights) != 6 or not all(isfinite(h) and h > 0.0 for h in heights):
        raise ValueError("Zigzag PCHE requires six positive finite layer heights")
    thickness = fsum(heights)
    if 2 * thickness >= min(CHANNEL_WIDTH_M, CHANNEL_HEIGHT_M):
        raise ValueError("Zigzag PCHE offset shells would overlap")
    offsets = (0.0,) + tuple(fsum(heights[:i]) for i in range(1, len(heights) + 1))
    pitch = 9.0 * heights[0]
    per_leg = ceil(SEGMENT_LENGTH_M / pitch)
    longitudinal = len(SEGMENT_HEADINGS_DEG) * per_leg
    across = ceil(CHANNEL_WIDTH_M / pitch)
    vertical = ceil(CHANNEL_HEIGHT_M / pitch)
    plate_vertical = ceil(PLATE_THICKNESS_M / pitch)
    total = longitudinal * (across * (vertical + plate_vertical) + 2 * (across + vertical) * len(heights))
    if total >= 100_000:
        raise ValueError(f"Zigzag PCHE cell budget exceeded: {total}")

    stations = _stations(per_leg)
    node_ids, nodes, node_stations, cells = {}, {}, {}, []
    surfaces = defaultdict(list)

    def coords(ijk, offset, solid):
        i, j, k = ijk
        center, cross = stations[i]
        # Distances in the transverse and vertical directions are independent.
        # At a wall-plane intersection both incident offsets must be respected.
        t = (j / across - 0.5) * (CHANNEL_WIDTH_M - 2 * offset)
        z = (-PLATE_THICKNESS_M * (plate_vertical - k) / plate_vertical if solid else
             offset + k / vertical * (CHANNEL_HEIGHT_M - 2 * offset))
        return center[0] + cross[0] * t, center[1] + cross[1] * t, z

    def node(ijk, offset=0.0, *, solid=False):
        xyz = coords(ijk, offset, solid)
        index = node_ids.get(xyz)
        if index is None:
            index = len(nodes) + 1
            node_ids[xyz] = index
            nodes[index] = xyz
            node_stations[index] = ijk[0]
        return index

    def corners(origin):
        return [tuple(a + b for a, b in zip(origin, step)) for step in _CORNERS]

    for origin in product(range(longitudinal), range(across), range(vertical)):
        tile = corners(origin)
        cells.append(("fluid", "core", tuple(node(p, thickness) for p in tile)))
        for axis, sign, side in _SIDES:
            if axis == 0:
                continue
            limit = across if axis == 1 else vertical
            boundary = 0 if sign < 0 else limit - 1
            if origin[axis] != boundary:
                continue
            wall = [tile[j] for j in side]
            rings = [tuple(node(p, distance) for p in wall) for distance in offsets]
            surfaces["walls_fluid"].append(rings[0])
            for outer_ring, inner_ring in zip(rings, rings[1:]):
                cells.append(("fluid", "layer", inner_ring + outer_ring))

    for origin in product(range(longitudinal), range(across), range(plate_vertical)):
        cells.append(("solid_plate", "solid", tuple(node(p, solid=True) for p in corners(origin))))
    if len(cells) != total:
        raise ValueError("Zigzag PCHE block census disagrees with its cell budget")

    # Recover caps, interfaces, and solid exteriors from the actual block
    # incidence. Cross-domain faces also remain in their wall layer group.
    pending, paired = {}, set()
    for domain, _, ring in cells:
        for _, _, face in _SIDES:
            quad = tuple(ring[i] for i in face)
            key = tuple(sorted(quad))
            if key in paired:
                raise ValueError("Zigzag PCHE face has more than two owners")
            other = pending.pop(key, None)
            if other is None:
                pending[key] = (domain, quad)
            else:
                paired.add(key)
                if other[0] != domain:
                    surfaces["fluid_plate_interface"].append(quad if domain == "fluid" else other[1])

    walls = {tuple(sorted(face)) for face in surfaces["walls_fluid"]}
    for key, (domain, face) in pending.items():
        if domain == "solid_plate":
            surfaces["exterior:solid_plate"].append(face)
        elif key not in walls:
            location = {node_stations[item] for item in face}
            if location == {0}:
                surfaces["fluid_inlet"].append(face)
            elif location == {longitudinal}:
                surfaces["fluid_outlet"].append(face)
            else:
                raise ValueError("Unclassified exterior Zigzag PCHE fluid face")
    return {"nodes": nodes, "cells": cells, "surfaces": dict(surfaces)}
