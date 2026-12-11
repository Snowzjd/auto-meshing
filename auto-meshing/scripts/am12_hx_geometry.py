"""Analytic first-order block geometry for the periodic chevron plate channel."""

from itertools import product
from math import ceil, cos, fsum, hypot, pi, sin

from am08_benchmark_geometry import _CORNERS, _SIDES


LENGTH = .003
SPAN = .0018
GAP = .0012
AMPLITUDE = .000032
WAVELENGTH = .0012
ROUNDING = .13
PHASE_SPAN = 1.6
TOP_PHASE = .65

CHEVRON_METADATA = {
    "channel_length_m": LENGTH, "span_period_m": SPAN, "nominal_gap_m": GAP,
    "corrugation_amplitude_m": AMPLITUDE, "axial_wavelength_m": WAVELENGTH,
    "wall_mapping": "End-tapered sinusoid with a rounded periodic V-shaped phase",
    "layer_mapping": "Analytic unit wall normals with core interpolation",
}


def _wall(x, y, d, upper):
    """Return a point on the inward normal at distance d from either plate."""
    phase_y = pi * (y / SPAN - .5)
    wave_y = sin(phase_y)
    rounded = hypot(ROUNDING, wave_y)
    theta = 2 * pi * x / WAVELENGTH + PHASE_SPAN * rounded + (TOP_PHASE if upper else 0.)
    taper = sin(pi * x / LENGTH)**2 if 0 < x < LENGTH else 0.
    taper_x = (pi / LENGTH) * sin(2 * pi * x / LENGTH) if 0 < x < LENGTH else 0.
    ax = AMPLITUDE * (taper_x * sin(theta) + taper * cos(theta) * (2 * pi / WAVELENGTH))
    phase_derivative = 0. if y in (0., SPAN) else (
        PHASE_SPAN * wave_y * cos(phase_y) * pi / (SPAN * rounded)
    )
    ay = AMPLITUDE * taper * cos(theta) * phase_derivative
    z = (GAP if upper else 0.) + AMPLITUDE * taper * sin(theta)
    offset = (-d if upper else d) / hypot(ax, ay, 1.)
    return x - ax * offset, y - ay * offset, z + offset


def chevron_grid(heights):
    """Create conforming block rings for the two normal layers and tapered core."""
    distances = [0., *(fsum(heights[:i]) for i in range(1, len(heights) + 1))]
    shell = distances[-1]
    if GAP - 2 * AMPLITUDE - 2 * shell <= 0:
        raise ValueError("Chevron normal layer stacks close the channel")
    nx = ceil(LENGTH / min(WAVELENGTH / 10, 4.5 * heights[0]))
    ny = ceil(SPAN / (4.5 * heights[0]))
    middle = ceil((GAP - 2 * shell) / (5.5 * heights[0]))
    sections = len(heights)
    nz = 2 * sections + middle
    nodes, ids, cells = {}, {}, []
    surfaces = {name: [] for name in (
        "walls_fluid", "fluid_inlet", "fluid_outlet", "span_minus", "span_plus",
    )}

    for i, j in product(range(nx + 1), range(ny + 1)):
        x, y = LENGTH * i / nx, SPAN * j / ny
        lower = [_wall(x, y, d, False) for d in distances]
        upper = [_wall(x, y, d, True) for d in reversed(distances)]
        interior = [tuple((1 - k / middle) * a + (k / middle) * b for a, b in zip(lower[-1], upper[0]))
                    for k in range(1, middle)]
        for k, xyz in enumerate(lower + interior + upper):
            tag = len(nodes) + 1
            nodes[tag] = xyz
            ids[i, j, k] = tag

    limits = (nx, ny, nz)
    labels = (("fluid_inlet", "fluid_outlet"), ("span_minus", "span_plus"), ("walls_fluid", "walls_fluid"))
    for i, j, k in product(range(nx), range(ny), range(nz)):
        index = (i, j, k)
        row = tuple(ids[i + a, j + b, k + c] for a, b, c in _CORNERS)
        role = "layer" if k < sections or k >= nz - sections else "core"
        cells.append(("fluid", role, row))
        for axis, side, corners in _SIDES:
            at_boundary = index[axis] == (0 if side < 0 else limits[axis] - 1)
            if at_boundary:
                label = labels[axis][side > 0]
                surfaces[label].append(tuple(row[v] for v in corners))
    return {"nodes": nodes, "cells": cells, "surfaces": surfaces, "geometry": CHEVRON_METADATA}
