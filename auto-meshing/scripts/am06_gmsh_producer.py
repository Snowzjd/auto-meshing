"""Independent AM-06 Gmsh 4.15.2 native mesh producer for public benchmark cases.

Generates first-order all-hex (hex8) meshes in SI metres (scaled from mm by 0.001)
using Gmsh's built-in CAD/transfinite kernel with exact three-layer boundary-layer
spacing [0.100, 0.120, 0.144] mm (total 0.364 mm, growth ratio 1.2, 5% tolerance).
Saves native MSH 4.1 files and writes a producer manifest for fresh-session
independent inspection by am06_gmsh_inspector.py.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

from am05_engine import fingerprint
from am06_backends import CASE_CONTRACT

MM = 0.001
TARGET_HEIGHTS_MM = (0.100, 0.120, 0.144)
TARGET_HEIGHTS_M = [0.0001, 0.00012, 0.000144]
LAYER_TOLERANCE = 0.05
LAYER_OFFSETS_MM = (0.0, 0.100, 0.220, 0.364)

SUPPORTED_CASES = ("BASE", "C00", "C01", "CHT", "F03", "F02")
UNSUPPORTED_CASES = {
    "F01": (
        "Symmetric +-45 deg bifurcation junction is outside the pure structured-hex "
        "transfinite Gmsh workflow; requires unstructured boundary-layer extrusion "
        "and separate junction quality qualification."
    ),
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def case_contract(case_name: str) -> dict:
    """Return the versioned am06-candidate/v1 case contract."""
    wall_spec = {
        "target_heights_m": list(TARGET_HEIGHTS_M),
        "relative_tolerance": LAYER_TOLERANCE,
    }
    if case_name == "CHT":
        return {
            "id": "am06-gmsh-CHT",
            "version": CASE_CONTRACT,
            "source_unit": "mm",
            "regions": ["fluid", "solid"],
            "ports": {"inlet": "fluid", "outlet": "fluid"},
            "interfaces": {"interface_fluid_solid": ["fluid", "solid"]},
            "layer_walls": {
                "fluid_outer_wall": wall_spec,
                "interface_fluid_solid": wall_spec,
            },
        }
    if case_name in ("BASE", "C00", "C01", "F03", "F02"):
        return {
            "id": f"am06-gmsh-{case_name}",
            "version": CASE_CONTRACT,
            "source_unit": "mm",
            "regions": ["fluid"],
            "ports": {"inlet": "fluid", "outlet": "fluid"},
            "interfaces": {},
            "layer_walls": {"duct_wall": wall_spec},
        }
    raise ValueError(f"Unsupported AM-06 Gmsh case: {case_name}")


def _interval_nodes_mm(span_mm: float, core_divs: int = 16) -> tuple[list[float], list[int]]:
    """Return 7-interval boundary-layer grid coordinates (mm) and cell counts."""
    h1, h2, h3 = TARGET_HEIGHTS_MM
    t1, t2, t3 = h1, h1 + h2, h1 + h2 + h3
    coords = [0.0, t1, t2, t3, span_mm - t3, span_mm - t2, span_mm - t1, span_mm]
    divs = [1, 1, 1, core_divs, 1, 1, 1]
    return coords, divs


def _build_grid_section_surfaces(
    geo,
    x_mm: float,
    y_coords_mm: list[float],
    y_divs: list[int],
    z_coords_mm: list[float],
    z_divs: list[int],
) -> tuple[list[list[int]], list[list[int]], list[list[int]]]:
    """Create a structured 2D quad grid in the Y-Z plane at x=x_mm (converted to m)."""
    ny = len(y_coords_mm)
    nz = len(z_coords_mm)
    pts = [
        [geo.addPoint(x_mm * MM, y * MM, z * MM) for z in z_coords_mm]
        for y in y_coords_mm
    ]
    # Horizontal lines along Z (constant Y)
    z_lines = [
        [geo.addLine(pts[iy][iz], pts[iy][iz + 1]) for iz in range(nz - 1)]
        for iy in range(ny)
    ]
    # Vertical lines along Y (constant Z)
    y_lines = [
        [geo.addLine(pts[iy][iz], pts[iy + 1][iz]) for iz in range(nz)]
        for iy in range(ny - 1)
    ]
    surfs = []
    for iy in range(ny - 1):
        row = []
        for iz in range(nz - 1):
            loop = geo.addCurveLoop([
                z_lines[iy][iz],
                y_lines[iy][iz + 1],
                -z_lines[iy + 1][iz],
                -y_lines[iy][iz],
            ])
            s = geo.addPlaneSurface([loop])
            row.append(s)
        surfs.append(row)

    for iy in range(ny):
        for iz, n in enumerate(z_divs):
            geo.mesh.setTransfiniteCurve(z_lines[iy][iz], n + 1)
    for iy, n in enumerate(y_divs):
        for iz in range(nz):
            geo.mesh.setTransfiniteCurve(y_lines[iy][iz], n + 1)
    for iy in range(ny - 1):
        for iz in range(nz - 1):
            geo.mesh.setTransfiniteSurface(surfs[iy][iz])
            geo.mesh.setRecombine(2, surfs[iy][iz])
    return surfs, y_lines, z_lines


def _build_base(gmsh) -> None:
    """L1 BASE: 40x10x10 mm rectangular fluid duct with exact 3-layer hex8."""
    geo = gmsh.model.geo
    y_coords, y_divs = _interval_nodes_mm(10.0, core_divs=16)
    z_coords, z_divs = _interval_nodes_mm(10.0, core_divs=16)
    surfs, _, _ = _build_grid_section_surfaces(geo, 0.0, y_coords, y_divs, z_coords, z_divs)

    inlet_surfs = [s for row in surfs for s in row]
    out = geo.extrude([(2, s) for s in inlet_surfs], 40.0 * MM, 0.0, 0.0, numElements=[40], recombine=True)
    geo.synchronize()

    vols = [tag for dim, tag in out if dim == 3]
    outlet_surfs = []
    wall_surfs = []
    eps = 1e-6
    for dim, tag in gmsh.model.getEntities(2):
        if tag in inlet_surfs:
            continue
        xmin, ymin, zmin, xmax, ymax, zmax = gmsh.model.getBoundingBox(2, tag)
        if abs(xmin - 40.0 * MM) < eps and abs(xmax - 40.0 * MM) < eps:
            outlet_surfs.append(tag)
        elif (
            (abs(ymin) < eps and abs(ymax) < eps)
            or (abs(ymin - 10.0 * MM) < eps and abs(ymax - 10.0 * MM) < eps)
            or (abs(zmin) < eps and abs(zmax) < eps)
            or (abs(zmin - 10.0 * MM) < eps and abs(zmax - 10.0 * MM) < eps)
        ):
            wall_surfs.append(tag)

    gmsh.model.addPhysicalGroup(3, vols, name="fluid")
    gmsh.model.addPhysicalGroup(2, inlet_surfs, name="inlet")
    gmsh.model.addPhysicalGroup(2, outlet_surfs, name="outlet")
    gmsh.model.addPhysicalGroup(2, wall_surfs, name="duct_wall")


def _build_cht(gmsh) -> None:
    """L3 CHT: 40x10x10 mm fluid + 40x2x10 mm solid conformal assembly."""
    geo = gmsh.model.geo
    y_fluid, y_fdivs = _interval_nodes_mm(10.0, core_divs=16)
    y_coords = y_fluid + [12.0]
    y_divs = y_fdivs + [4]
    z_coords, z_divs = _interval_nodes_mm(10.0, core_divs=16)
    surfs, _, _ = _build_grid_section_surfaces(geo, 0.0, y_coords, y_divs, z_coords, z_divs)

    fluid_inlet = [s for row in surfs[:7] for s in row]
    solid_x0 = list(surfs[7])
    all_x0 = fluid_inlet + solid_x0
    out = geo.extrude([(2, s) for s in all_x0], 40.0 * MM, 0.0, 0.0, numElements=[40], recombine=True)
    geo.synchronize()

    fluid_vols, solid_vols = [], []
    eps = 1e-6
    for dim, tag in out:
        if dim != 3:
            continue
        _, ymin, _, _, ymax, _ = gmsh.model.getBoundingBox(3, tag)
        if ymax <= 10.0 * MM + eps:
            fluid_vols.append(tag)
        else:
            solid_vols.append(tag)

    outlet_surfs = []
    fluid_outer_wall = []
    interface_surfs = []
    solid_outer_wall = []
    for _, tag in gmsh.model.getEntities(2):
        if tag in fluid_inlet:
            continue
        xmin, ymin, zmin, xmax, ymax, zmax = gmsh.model.getBoundingBox(2, tag)
        if tag in solid_x0:
            solid_outer_wall.append(tag)
            continue
        if abs(xmin - 40.0 * MM) < eps and abs(xmax - 40.0 * MM) < eps:
            if ymax <= 10.0 * MM + eps:
                outlet_surfs.append(tag)
            else:
                solid_outer_wall.append(tag)
        elif abs(ymin - 10.0 * MM) < eps and abs(ymax - 10.0 * MM) < eps:
            interface_surfs.append(tag)
        elif abs(ymin) < eps and abs(ymax) < eps:
            fluid_outer_wall.append(tag)
        elif abs(ymin - 12.0 * MM) < eps and abs(ymax - 12.0 * MM) < eps:
            solid_outer_wall.append(tag)
        elif (abs(zmin) < eps and abs(zmax) < eps) or (
            abs(zmin - 10.0 * MM) < eps and abs(zmax - 10.0 * MM) < eps
        ):
            if ymax <= 10.0 * MM + eps:
                fluid_outer_wall.append(tag)
            else:
                solid_outer_wall.append(tag)

    gmsh.model.addPhysicalGroup(3, fluid_vols, name="fluid")
    gmsh.model.addPhysicalGroup(3, solid_vols, name="solid")
    gmsh.model.addPhysicalGroup(2, fluid_inlet, name="inlet")
    gmsh.model.addPhysicalGroup(2, outlet_surfs, name="outlet")
    gmsh.model.addPhysicalGroup(2, fluid_outer_wall, name="fluid_outer_wall")
    gmsh.model.addPhysicalGroup(2, interface_surfs, name="interface_fluid_solid")
    gmsh.model.addPhysicalGroup(2, solid_outer_wall, name="solid_outer_wall")


def _build_ogrid_section(geo, n_theta: int = 10, n_rad_core: int = 4) -> list[int]:
    """Create circular O-grid + 3 concentric boundary-layer rings in X-Y (z=0)."""
    a = 2.2 * MM
    radii = [4.636 * MM, 4.780 * MM, 4.900 * MM, 5.000 * MM]
    angles = [math.radians(deg) for deg in (-135.0, -45.0, 45.0, 135.0)]

    center = geo.addPoint(0.0, 0.0, 0.0)
    sq_pts = [
        geo.addPoint(-a, -a, 0.0),
        geo.addPoint(a, -a, 0.0),
        geo.addPoint(a, a, 0.0),
        geo.addPoint(-a, a, 0.0),
    ]
    ring_pts = [
        [geo.addPoint(r * math.cos(th), r * math.sin(th), 0.0) for th in angles]
        for r in radii
    ]

    # Inner square lines
    sq_lines = [geo.addLine(sq_pts[i], sq_pts[(i + 1) % 4]) for i in range(4)]
    for ln in sq_lines:
        geo.mesh.setTransfiniteCurve(ln, n_theta + 1)
    sq_surf = geo.addPlaneSurface([geo.addCurveLoop(sq_lines)])
    geo.mesh.setTransfiniteSurface(sq_surf)
    geo.mesh.setRecombine(2, sq_surf)

    # Concentric arcs for each ring
    ring_arcs = []
    for ir in range(len(radii)):
        arcs = [
            geo.addCircleArc(ring_pts[ir][i], center, ring_pts[ir][(i + 1) % 4])
            for i in range(4)
        ]
        for arc in arcs:
            geo.mesh.setTransfiniteCurve(arc, n_theta + 1)
        ring_arcs.append(arcs)

    # Radial spokes from square to ring 0, then ring ir -> ir+1
    surfs = [sq_surf]
    spokes_0 = [geo.addLine(sq_pts[i], ring_pts[0][i]) for i in range(4)]
    for ln in spokes_0:
        geo.mesh.setTransfiniteCurve(ln, n_rad_core + 1)
    for i in range(4):
        j = (i + 1) % 4
        loop = geo.addCurveLoop([sq_lines[i], spokes_0[j], -ring_arcs[0][i], -spokes_0[i]])
        s = geo.addPlaneSurface([loop])
        geo.mesh.setTransfiniteSurface(s)
        geo.mesh.setRecombine(2, s)
        surfs.append(s)

    for ir in range(len(radii) - 1):
        spokes = [geo.addLine(ring_pts[ir][i], ring_pts[ir + 1][i]) for i in range(4)]
        for ln in spokes:
            geo.mesh.setTransfiniteCurve(ln, 2)  # 1 cell per boundary layer
        for i in range(4):
            j = (i + 1) % 4
            loop = geo.addCurveLoop([ring_arcs[ir][i], spokes[j], -ring_arcs[ir + 1][i], -spokes[i]])
            s = geo.addPlaneSurface([loop])
            geo.mesh.setTransfiniteSurface(s)
            geo.mesh.setRecombine(2, s)
            surfs.append(s)
    return surfs


def _build_c00(gmsh) -> None:
    """L2 C00: Straight circular pipe (L=40 mm, R=5 mm) with 3 concentric hex8 layers."""
    geo = gmsh.model.geo
    inlet_surfs = _build_ogrid_section(geo, n_theta=10, n_rad_core=4)
    out = geo.extrude([(2, s) for s in inlet_surfs], 0.0, 0.0, 40.0 * MM, numElements=[40], recombine=True)
    geo.synchronize()

    vols = [tag for dim, tag in out if dim == 3]
    outlet_surfs = []
    wall_surfs = []
    eps = 1e-6
    r_outer = 5.0 * MM
    for _, tag in gmsh.model.getEntities(2):
        if tag in inlet_surfs:
            continue
        xmin, ymin, zmin, xmax, ymax, zmax = gmsh.model.getBoundingBox(2, tag)
        if abs(zmin - 40.0 * MM) < eps and abs(zmax - 40.0 * MM) < eps:
            outlet_surfs.append(tag)
        elif (
            abs(xmax - r_outer) < 5e-5
            or abs(xmin + r_outer) < 5e-5
            or abs(ymax - r_outer) < 5e-5
            or abs(ymin + r_outer) < 5e-5
        ):
            # Verify outer cylindrical patch (not internal radial spoke)
            rad_max = max(abs(xmin), abs(xmax), abs(ymin), abs(ymax))
            if abs(rad_max - r_outer) < 5e-5:
                # Check midpoint radius on the surface
                bb_r = math.hypot(0.5 * (xmin + xmax), 0.5 * (ymin + ymax))
                if bb_r > 3.0 * MM and (abs(xmax - xmin) > 1.0 * MM and abs(ymax - ymin) > 1.0 * MM):
                    wall_surfs.append(tag)

    gmsh.model.addPhysicalGroup(3, vols, name="fluid")
    gmsh.model.addPhysicalGroup(2, inlet_surfs, name="inlet")
    gmsh.model.addPhysicalGroup(2, outlet_surfs, name="outlet")
    gmsh.model.addPhysicalGroup(2, wall_surfs, name="duct_wall")


def _build_c01(gmsh) -> None:
    """L2 C01: 90-degree circular bend (Rc=20 mm, R=5 mm) with 3 concentric hex8 layers."""
    geo = gmsh.model.geo
    inlet_surfs = _build_ogrid_section(geo, n_theta=10, n_rad_core=4)
    # Revolve around axis passing through (x=20 mm, 0, 0) in direction (0, 1, 0) by -pi/2
    # so the pipe sweeps into z > 0 with bend center at (20 mm, 0, 0).
    out = geo.revolve(
        [(2, s) for s in inlet_surfs],
        20.0 * MM, 0.0, 0.0,
        0.0, 1.0, 0.0,
        -0.5 * math.pi,
        numElements=[32],
        recombine=True,
    )
    geo.synchronize()

    vols = [tag for dim, tag in out if dim == 3]
    # Identify outlet surfaces (at x = 20 mm) and outer toroidal wall surfaces.
    # For each extruded volume, Gmsh returns [top_surf, vol, lateral_surfs...] in `out`.
    # The last 4 surfaces of inlet_surfs (indices -4:) are the outermost BL ring!
    outlet_surfs = []
    wall_surfs = []
    eps = 1e-5
    # Parse `out` blocks: each input surface produces top_surf (2), vol (3), and 4 lateral surfs (2).
    # Instead of relying on tuple indexing, use geometry of surface center-of-mass!
    for _, tag in gmsh.model.getEntities(2):
        if tag in inlet_surfs:
            continue
        if len(gmsh.model.getAdjacencies(2, tag)[0]) != 1:
            continue
        xmin, ymin, zmin, xmax, ymax, zmax = gmsh.model.getBoundingBox(2, tag)
        if abs(xmin - 20.0 * MM) < eps and abs(xmax - 20.0 * MM) < eps:
            outlet_surfs.append(tag)
        else:
            wall_surfs.append(tag)

    gmsh.model.addPhysicalGroup(3, vols, name="fluid")
    gmsh.model.addPhysicalGroup(2, inlet_surfs, name="inlet")
    gmsh.model.addPhysicalGroup(2, outlet_surfs, name="outlet")
    gmsh.model.addPhysicalGroup(2, wall_surfs, name="duct_wall")


def _build_f03(gmsh) -> None:
    """L4 F03: Local contraction-expansion duct (10x10 -> 5x10 -> 10x10, 10/5/10/5/10 mm).

    Uses analytical miter-angle normal offsets at the ramp kink stations so both
    straight and sloped walls achieve exact normal 3-layer thickness [0.100, 0.120, 0.144] mm.
    """
    geo = gmsh.model.geo
    # Bottom wall y_bot(x) stations: (0,0) -> (10,0) -> (15,2.5) -> (25,2.5) -> (30,0) -> (40,0)
    # Ramp slope m = 2.5 / 5.0 = 0.5, alpha = atan(0.5), tan(alpha/2) = sqrt(5) - 2
    tan_half = math.sqrt(5.0) - 2.0
    # 6 axial stations: ix = 0..5, with axial divisions [10, 8, 10, 8, 10]
    x_base = [0.0, 10.0, 15.0, 25.0, 30.0, 40.0]
    y_bot_base = [0.0, 0.0, 2.5, 2.5, 0.0, 0.0]
    # Sign of miter x-shift for bottom wall offset inward (+y):
    # At x=10 (concave upward turn): x_shift = -d * tan(alpha/2)
    # At x=15 (convex flattening):   x_shift = -d * tan(alpha/2)
    # At x=25 (convex downward):     x_shift = +d * tan(alpha/2)
    # At x=30 (concave flattening):  x_shift = +d * tan(alpha/2)
    miter_sign = [0.0, -1.0, -1.0, +1.0, +1.0, 0.0]
    x_divs = [10, 8, 10, 8, 10]
    y_divs = [1, 1, 1, 10, 1, 1, 1]
    z_coords, z_divs = _interval_nodes_mm(10.0, core_divs=16)

    # Create 2D structured X-Y grid at z=0, then extrude along Z!
    # Wait: along Z we also have 7 intervals! So we create the 2D X-Y grid at z=0
    # and extrude it through the 7 Z layers with exact heights!
    nx = len(x_base)
    ny = 8  # 0, d1, d2, d3 from bottom; 10-d3, 10-d2, 10-d1, 10 from top
    pts = []
    for ix in range(nx):
        col = []
        xb = x_base[ix]
        yb = y_bot_base[ix]
        yt = 10.0 - yb
        ms = miter_sign[ix]
        # Bottom 4 nodes: d = 0, 0.100, 0.220, 0.364
        for d in LAYER_OFFSETS_MM:
            col.append(geo.addPoint((xb + ms * d * tan_half) * MM, (yb + d) * MM, 0.0))
        # Top 4 nodes (symmetric about y=5): d = 0.364, 0.220, 0.100, 0
        for d in reversed(LAYER_OFFSETS_MM):
            col.append(geo.addPoint((xb + ms * d * tan_half) * MM, (yt - d) * MM, 0.0))
        pts.append(col)

    x_lines = [
        [geo.addLine(pts[ix][iy], pts[ix + 1][iy]) for iy in range(ny)]
        for ix in range(nx - 1)
    ]
    y_lines = [
        [geo.addLine(pts[ix][iy], pts[ix][iy + 1]) for iy in range(ny - 1)]
        for ix in range(nx)
    ]
    xy_surfs = []
    for ix in range(nx - 1):
        for iy in range(ny - 1):
            loop = geo.addCurveLoop([
                x_lines[ix][iy],
                y_lines[ix + 1][iy],
                -x_lines[ix][iy + 1],
                -y_lines[ix][iy],
            ])
            s = geo.addPlaneSurface([loop])
            geo.mesh.setTransfiniteSurface(s)
            geo.mesh.setRecombine(2, s)
            xy_surfs.append(s)

    for ix, n in enumerate(x_divs):
        for iy in range(ny):
            geo.mesh.setTransfiniteCurve(x_lines[ix][iy], n + 1)
    for ix in range(nx):
        for iy, n in enumerate(y_divs):
            geo.mesh.setTransfiniteCurve(y_lines[ix][iy], n + 1)

    # Multi-layer Z extrusion with exact cumulative heights (m)
    heights_z = [z / 10.0 for z in z_coords[1:]]
    out = geo.extrude(
        [(2, s) for s in xy_surfs],
        0.0, 0.0, 10.0 * MM,
        numElements=z_divs,
        heights=heights_z,
        recombine=True,
    )
    geo.synchronize()

    vols = [tag for dim, tag in out if dim == 3]
    inlet_surfs, outlet_surfs, wall_surfs = [], [], []
    eps = 1e-6
    for _, tag in gmsh.model.getEntities(2):
        xmin, ymin, zmin, xmax, ymax, zmax = gmsh.model.getBoundingBox(2, tag)
        if abs(xmin) < eps and abs(xmax) < eps:
            inlet_surfs.append(tag)
        elif abs(xmin - 40.0 * MM) < eps and abs(xmax - 40.0 * MM) < eps:
            outlet_surfs.append(tag)
        elif (abs(zmin) < eps and abs(zmax) < eps) or (
            abs(zmin - 10.0 * MM) < eps and abs(zmax - 10.0 * MM) < eps
        ):
            wall_surfs.append(tag)
        else:
            # Check if this lateral surface lies on the outer bottom or top wall envelope
            adj_vols = gmsh.model.getAdjacencies(2, tag)[0]
            if len(adj_vols) == 1:
                wall_surfs.append(tag)

    gmsh.model.addPhysicalGroup(3, vols, name="fluid")
    gmsh.model.addPhysicalGroup(2, inlet_surfs, name="inlet")
    gmsh.model.addPhysicalGroup(2, outlet_surfs, name="outlet")
    gmsh.model.addPhysicalGroup(2, wall_surfs, name="duct_wall")


def _build_f02(gmsh) -> None:
    """L4 F02: 90-degree sharp corner bend (10x10 section, two 20 mm legs)."""
    geo = gmsh.model.geo
    # L-shaped X-Y footprint:
    # Leg 1: x in [0, 10], y in [0, 10]
    # Corner: x in [10, 20], y in [0, 10]
    # Leg 2: x in [10, 20], y in [10, 20]  (total leg lengths 20 mm each along outer walls)
    y_10, y_divs_10 = _interval_nodes_mm(10.0, core_divs=12)
    # X grid: [0, 10] (10 divs) + [10..20] (7 BL intervals)
    x_coords = [0.0] + [10.0 + v for v in y_10]
    x_divs = [10] + list(y_divs_10)
    # Y grid: [0..10] (7 BL intervals) + [20] (10 divs)
    y_coords = list(y_10) + [20.0]
    y_divs = list(y_divs_10) + [10]
    z_coords, z_divs = _interval_nodes_mm(10.0, core_divs=12)

    nx = len(x_coords)
    ny = len(y_coords)

    # Which (ix, iy) cells exist? Exclude the cut-out region ix == 0 and iy == 7 (x<10, y>10).
    def cell_exists(ix: int, iy: int) -> bool:
        return not (ix == 0 and iy == 7)

    pts: dict[tuple[int, int], int] = {}
    for ix in range(nx):
        for iy in range(ny):
            if any(
                cell_exists(cx, cy)
                for cx in (ix - 1, ix)
                for cy in (iy - 1, iy)
                if 0 <= cx < nx - 1 and 0 <= cy < ny - 1
            ):
                pts[(ix, iy)] = geo.addPoint(x_coords[ix] * MM, y_coords[iy] * MM, 0.0)

    x_lines: dict[tuple[int, int], int] = {}
    y_lines: dict[tuple[int, int], int] = {}
    for ix in range(nx - 1):
        for iy in range(ny):
            if (ix, iy) in pts and (ix + 1, iy) in pts:
                if (iy < ny - 1 and cell_exists(ix, iy)) or (iy > 0 and cell_exists(ix, iy - 1)):
                    ln = geo.addLine(pts[(ix, iy)], pts[(ix + 1, iy)])
                    geo.mesh.setTransfiniteCurve(ln, x_divs[ix] + 1)
                    x_lines[(ix, iy)] = ln
    for ix in range(nx):
        for iy in range(ny - 1):
            if (ix, iy) in pts and (ix, iy + 1) in pts:
                if (ix < nx - 1 and cell_exists(ix, iy)) or (ix > 0 and cell_exists(ix - 1, iy)):
                    ln = geo.addLine(pts[(ix, iy)], pts[(ix, iy + 1)])
                    geo.mesh.setTransfiniteCurve(ln, y_divs[iy] + 1)
                    y_lines[(ix, iy)] = ln

    xy_surfs = []
    for ix in range(nx - 1):
        for iy in range(ny - 1):
            if not cell_exists(ix, iy):
                continue
            loop = geo.addCurveLoop([
                x_lines[(ix, iy)],
                y_lines[(ix + 1, iy)],
                -x_lines[(ix, iy + 1)],
                -y_lines[(ix, iy)],
            ])
            s = geo.addPlaneSurface([loop])
            geo.mesh.setTransfiniteSurface(s)
            geo.mesh.setRecombine(2, s)
            xy_surfs.append(s)

    heights_z = [z / 10.0 for z in z_coords[1:]]
    out = geo.extrude(
        [(2, s) for s in xy_surfs],
        0.0, 0.0, 10.0 * MM,
        numElements=z_divs,
        heights=heights_z,
        recombine=True,
    )
    geo.synchronize()

    vols = [tag for dim, tag in out if dim == 3]
    inlet_surfs, outlet_surfs, wall_surfs = [], [], []
    eps = 1e-6
    for _, tag in gmsh.model.getEntities(2):
        xmin, ymin, zmin, xmax, ymax, zmax = gmsh.model.getBoundingBox(2, tag)
        if abs(xmin) < eps and abs(xmax) < eps:
            inlet_surfs.append(tag)
        elif abs(ymin - 20.0 * MM) < eps and abs(ymax - 20.0 * MM) < eps:
            outlet_surfs.append(tag)
        else:
            adj_vols = gmsh.model.getAdjacencies(2, tag)[0]
            if len(adj_vols) == 1:
                wall_surfs.append(tag)

    gmsh.model.addPhysicalGroup(3, vols, name="fluid")
    gmsh.model.addPhysicalGroup(2, inlet_surfs, name="inlet")
    gmsh.model.addPhysicalGroup(2, outlet_surfs, name="outlet")
    gmsh.model.addPhysicalGroup(2, wall_surfs, name="duct_wall")


BUILDERS = {
    "BASE": _build_base,
    "C00": _build_c00,
    "C01": _build_c01,
    "CHT": _build_cht,
    "F03": _build_f03,
    "F02": _build_f02,
}


def produce(case_name: str, out_dir: Path) -> dict:
    """Generate native MSH 4.1 mesh for case_name into exclusive out_dir."""
    if case_name in UNSUPPORTED_CASES:
        raise ValueError(f"{case_name} is outside supported Gmsh scope: {UNSUPPORTED_CASES[case_name]}")
    if case_name not in BUILDERS:
        raise ValueError(f"Unknown case: {case_name}")
    if out_dir.exists():
        raise FileExistsError(f"Output directory already exists: {out_dir}")
    out_dir.mkdir(parents=True, exist_ok=False)

    import gmsh  # imported lazily so offline contract tools need no gmsh binary

    mesh_path = out_dir / f"{case_name}.msh"
    manifest_path = out_dir / "producer-manifest.json"
    contract = case_contract(case_name)

    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
        gmsh.option.setNumber("Mesh.Binary", 1)
        gmsh.option.setNumber("Mesh.ElementOrder", 1)
        gmsh.model.add(f"am06_{case_name}")
        BUILDERS[case_name](gmsh)
        gmsh.model.mesh.generate(3)
        gmsh.model.mesh.removeDuplicateNodes()
        gmsh.write(str(mesh_path))
        api_version = getattr(gmsh, "GMSH_API_VERSION", "unknown")
    finally:
        gmsh.finalize()

    manifest = {
        "schema": "am06-gmsh-producer/v1",
        "case_name": case_name,
        "case": contract,
        "case_sha256": fingerprint(contract),
        "backend": {"name": "gmsh", "version": api_version},
        "format": "gmsh-msh-4.1",
        "mesh_file": mesh_path.name,
        "mesh_bytes": mesh_path.stat().st_size,
        "saved_sha256": sha256_file(mesh_path),
        "producer_code_sha256": sha256_file(Path(__file__).resolve()),
    }
    manifest_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return manifest


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", required=True, choices=list(SUPPORTED_CASES))
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args(argv)
    manifest = produce(args.case, args.out_dir)
    print(json.dumps(manifest, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
