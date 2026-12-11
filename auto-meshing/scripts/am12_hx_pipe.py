"""Concentric, first-order all-hex O-grid for the public double-pipe CHT case."""

from collections import defaultdict
from math import atan2, cos, fsum, isfinite, pi, sin, tan


INNER_RADIUS_M = 0.004
TUBE_RADIUS_M = 0.005
ANNULUS_RADIUS_M = 0.008
LENGTH_M = 0.020
SIDE_DIVISIONS = 16
AXIAL_DIVISIONS = 20
CORE_HALF_SIDE_M = 0.0014
METADATA = {
    "method": "Square-core O-grid and shared concentric polygonal rings",
    "inner_radius_m": INNER_RADIUS_M,
    "tube_outer_radius_m": TUBE_RADIUS_M,
    "annulus_outer_radius_m": ANNULUS_RADIUS_M,
    "length_m": LENGTH_M,
    "azimuthal_sectors": 4 * SIDE_DIVISIONS,
    "axial_divisions": AXIAL_DIVISIONS,
    "scope": "The first-order hex facets are straight chords between points on the concentric circles.",
}


def _cross_section(heights):
    """Return the common cross-section vertices and positively wound quads."""
    if len(heights) != 6 or any(not isfinite(h) or h <= 0 for h in heights):
        raise ValueError("Double-pipe O-grid requires six positive finite layer heights")
    cumulative = tuple(fsum(heights[:i]) for i in range(1, len(heights) + 1))
    thickness = cumulative[-1]
    inner_core_radius = INNER_RADIUS_M - thickness
    annulus_start = TUBE_RADIUS_M + thickness
    annulus_end = ANNULUS_RADIUS_M - thickness
    if inner_core_radius <= 2**0.5 * CORE_HALF_SIDE_M or annulus_start >= annulus_end:
        raise ValueError("The boundary-layer thickness leaves no valid double-pipe core")

    n = SIDE_DIVISIONS
    # Equal ray angles produce uniform sectors at all concentric circles. Use
    # exact square endpoints so adjacent sides share the same corner vertices.
    axis = [-CORE_HALF_SIDE_M]
    axis.extend(CORE_HALF_SIDE_M * tan(-pi / 4 + i * pi / (2 * n)) for i in range(1, n))
    axis.append(CORE_HALF_SIDE_M)
    points = [(x, y) for y in axis for x in axis]
    quads = []

    def square(i, j):
        return j * (n + 1) + i

    for j in range(n):
        for i in range(n):
            quad = (square(i, j), square(i+1, j), square(i+1, j+1), square(i, j+1))
            quads.append(("inner_fluid", "core", quad, ()))
    ring = tuple(
        [square(i, 0) for i in range(n)]
        + [square(n, i) for i in range(n)]
        + [square(n-i, n) for i in range(n)]
        + [square(0, n-i) for i in range(n)]
    )
    square_rim = [points[i] for i in ring]
    theta = [atan2(y, x) for x, y in square_rim]
    rays = [(cos(a), sin(a)) for a in theta]

    def add_ring(points_on_ring, domain, role, wall_sides=()):
        nonlocal ring
        new = tuple(range(len(points), len(points) + len(ring)))
        points.extend(points_on_ring)
        for i in range(len(ring)):
            j = (i + 1) % len(ring)
            quads.append((domain, role, (ring[i], new[i], new[j], ring[j]), wall_sides))
        ring = new

    def add_circle(radius, domain, role, wall_sides=()):
        add_ring(((radius*x, radius*y) for x, y in rays), domain, role, wall_sides)

    inner_join = [(inner_core_radius*x, inner_core_radius*y) for x, y in rays]
    for band in range(1, 7):
        weight = band / 6
        add_ring(((x + weight*(a-x), y + weight*(b-y))
                  for (x, y), (a, b) in zip(square_rim, inner_join)), "inner_fluid", "core")
    for radius in (INNER_RADIUS_M-d for d in reversed(cumulative[:-1])):
        add_circle(radius, "inner_fluid", "layer")
    add_circle(INNER_RADIUS_M, "inner_fluid", "layer",
               ((True, ("walls_inner_fluid", "inner_tube_interface")),))

    for band in range(1, 4):
        radius = INNER_RADIUS_M + (TUBE_RADIUS_M - INNER_RADIUS_M) * band / 3
        add_circle(radius, "tube_wall", "solid")

    for i, distance in enumerate(cumulative):
        wall = ((False, ("walls_annulus_fluid", "outer_tube_interface")),) if i == 0 else ()
        add_circle(TUBE_RADIUS_M+distance, "annulus_fluid", "layer", wall)
    for band in range(1, 7):
        radius = annulus_start + (annulus_end-annulus_start) * band / 6
        add_circle(radius, "annulus_fluid", "core")
    for radius in (ANNULUS_RADIUS_M-d for d in reversed(cumulative[:-1])):
        add_circle(radius, "annulus_fluid", "layer")
    add_circle(ANNULUS_RADIUS_M, "annulus_fluid", "layer", ((True, ("walls_annulus_fluid",)),))
    return points, quads


def pipe_grid(heights):
    """Extrude the three conforming cross-section regions in the axial direction."""
    cross_section, quads = _cross_section(tuple(heights))
    stride = len(cross_section)
    nodes = {}
    for k in range(AXIAL_DIVISIONS + 1):
        z = LENGTH_M * k / AXIAL_DIVISIONS
        for i, (x, y) in enumerate(cross_section, 1):
            nodes[k*stride+i] = (x, y, z)
    cells, surfaces = [], defaultdict(list)
    for k in range(AXIAL_DIVISIONS):
        for domain, role, quad, radial_walls in quads:
            bottom = tuple(k*stride+i+1 for i in quad)
            cell = bottom + tuple(i+stride for i in bottom)
            cells.append((domain, role, cell))
            for outside, groups in radial_walls:
                indices = (1, 2, 6, 5) if outside else (3, 0, 4, 7)
                face = tuple(cell[i] for i in indices)
                for group in groups:
                    surfaces[group].append(face)
            if k == 0:
                name = "exterior:tube_wall" if role == "solid" else f"{domain}_inlet"
                surfaces[name].append(tuple(cell[i] for i in (0, 3, 2, 1)))
            if k == AXIAL_DIVISIONS - 1:
                name = "exterior:tube_wall" if role == "solid" else f"{domain}_outlet"
                surfaces[name].append(cell[4:])
    return {"nodes": nodes, "cells": cells, "surfaces": dict(surfaces), "geometry": dict(METADATA)}
