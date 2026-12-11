"""SI structured block specifications for the four public AM-08-03 benchmarks.

A Cartesian block complex tiles the core. Each no-slip face receives a separate
column of six quadrilateral-to-hexahedral offsets. At a corner the displaced
vertex satisfies the offsets of all incident wall planes. Axial inlet/outlet or
periodic cuts remain fixed. The wavy cell applies a smooth doubly periodic map
after extrusion; it is a variable-gap channel, not an exact minimal surface.

The returned hexahedra are block corners for Gmsh transfinite mesh generation.
"""
from collections import defaultdict
from itertools import product
from math import ceil, cos, fsum, pi, sin


CASES = ("MC-CHT", "FIN-CHT", "TPMS-CELL", "CPLX-FLOW")
_MM = 1.e-3
# Positive reference cell. Outward ring order matches Gmsh's first-order hex.
_CORNERS = ((0,0,0), (1,0,0), (1,1,0), (0,1,0),
            (0,0,1), (1,0,1), (1,1,1), (0,1,1))
_SIDES = ((0,-1,(0,4,7,3)), (0,1,(1,2,6,5)),
          (1,-1,(0,1,5,4)), (1,1,(3,7,6,2)),
          (2,-1,(0,3,2,1)), (2,1,(4,5,6,7)))

# Breaks in mm are converted immediately to SI. Intermediate Cartesian divisions
# set tangential/core resolution only; all six normal spacings come from physics.
_BREAKS = {
    "MC-CHT": ((0,.24), (0,1.2), (0,1.2,1.38,2.58)),
    "FIN-CHT": ((0,.24), (0,.48,.80,1.28), (-.16,0,.32,.96)),
    "TPMS-CELL": ((0,.96), (0,.96), (0,1.2)),
    "CPLX-FLOW": ((0,.32,.64,1.12), (-.72,-.64,-.12,.12,.64,.72), (0,.64)),
}
# Nominal inlet/core hydraulic scale, minimum opposing-wall clearance, U.
_FLOW = {
    "MC-CHT": (.0012, .0012, .18),
    "FIN-CHT": (.00064, .00048, .13),
    "TPMS-CELL": (.0024, .00117, .14),
    "CPLX-FLOW": (2*.00052*.00064/(.00052+.00064), .00052, .13),
}


def _pair(domain, axis, length, prefix):
    vec = [0.0]*3
    vec[axis] = length
    return {"domain": domain, "source_boundary": prefix + "_minus",
            "target_boundary": prefix + "_plus",
            "transform": {"kind": "translation", "vector_m": vec}, "tolerance_m": 1.e-11}


def benchmark_spec(case):
    """The public planning contract; geometry.path identifies the synthetic CAD representation."""
    if case not in CASES:
        raise ValueError(f"unsupported case: {case}")
    fluids = ("cold_fluid", "hot_fluid") if case == "MC-CHT" else ("fluid",)
    solids = {"MC-CHT": ("solid_wall",), "FIN-CHT": ("solid_fin",)}.get(case, ())
    domains = [{"name": name, "kind": kind}
               for kind,names in (("fluid", fluids), ("solid", solids)) for name in names]
    interfaces = {
        name + "_interface": {"left_domain": name, "right_domain": solids[0], "conformal": True}
        for name in fluids if solids
    }
    pairs = {}
    if case == "MC-CHT":
        pairs["cold_span"] = _pair("cold_fluid", 1, .0012, "cold_span")
    if case == "TPMS-CELL":
        pairs = {p: _pair("fluid", a, .00096, p) for a,p in enumerate(("cell_x", "cell_y"))}
    ports = {}
    if case != "TPMS-CELL":
        for name in fluids:
            ports[name + "_inlet"] = {"domain": name, "role": "inlet"}
            ends = ("_outlet_lower","_outlet_upper") if case == "CPLX-FLOW" else ("_outlet",)
            for suffix in ends:
                ports[name + suffix] = {"domain": name, "role": "pressure_outlet"}
    diameter, gap, speed = _FLOW[case]
    request = {"schema": "am08-bl-request/v1", "states": [
        {"label": "liquid_like_reference", "density_kg_m3": 690., "dynamic_viscosity_pa_s": .000088},
        {"label": "gas_like_reference", "density_kg_m3": 160., "dynamic_viscosity_pa_s": .000014}],
        "target_y_plus": 1., "velocity_m_s": speed, "layer_count": 6, "growth_ratio": 1.08,
        "hydraulic_diameter_m": diameter, "min_gap_m": gap, "correlation": "petukhov"}
    return {"schema": "am08-cad-job/v1", "geometry": {"path": case.lower()+".step",
            "format":"step", "source_unit":"m"}, "mesh_family":"all_hex", "domains": domains,
            "ports": ports, "interfaces": interfaces, "periodic_pairs": pairs,
            "boundary_layers": {"walls_"+d: {"domain":d, "mode":"physics", "bl_request":request.copy()}
                                for d in fluids},
            "quality_gates":{"backend":"gmsh","thresholds":{"minSJ":.2,"minSICN":.2}}}


def _region(case, center):
    x,y,z = (v/_MM for v in center)
    if case == "MC-CHT":
        return "cold_fluid" if z < 1.2 else "solid_wall" if z < 1.38 else "hot_fluid"
    if case == "FIN-CHT":
        return "solid_fin" if z < 0 or (.48 < y < .80 and z < .32) else "fluid"
    if case == "CPLX-FLOW" and ((x > .32 and abs(y) > .64) or (x > .64 and abs(y) < .12)):
        return None
    return "fluid"


def _cut(case, domain, axis, side, on_box, y):
    """An exterior fluid face is a no-slip wall unless named as an open cut."""
    if not on_box:
        return None
    if case == "TPMS-CELL" and axis in (0,1):
        return ("cell_x", "cell_y")[axis] + ("_minus" if side < 0 else "_plus")
    if axis == 0 and case != "TPMS-CELL":
        if side < 0:
            return domain + "_inlet"
        if case == "CPLX-FLOW":
            return domain + ("_outlet_upper" if y > 0 else "_outlet_lower")
        return domain + "_outlet"
    if case == "MC-CHT" and domain == "cold_fluid" and axis == 1:
        return "cold_span_" + ("minus" if side < 0 else "plus")
    return None


def _coordinates(breaks, spacing):
    result = []
    for left, right in zip(breaks, breaks[1:]):
        lo,hi = left*_MM, right*_MM
        n = max(1, ceil((hi-lo)/spacing))
        result.extend(lo+(hi-lo)*i/n for i in range(n))
    result.append(breaks[-1]*_MM)
    return result


def _directions(grid, fixed):
    """Interpolate inward displacements between planes of the rectilinear blocks."""
    if not fixed:
        return [0.0] * len(grid)
    fixed.setdefault(0, 0)
    fixed.setdefault(len(grid)-1, 0)
    result = [0.0] * len(grid)
    anchors = sorted(fixed)
    for a,b in zip(anchors, anchors[1:]):
        for i in range(a,b+1):
            t = (grid[i]-grid[a])/(grid[b]-grid[a])
            result[i] = (1-t)*fixed[a]+t*fixed[b]
    return result


def _wavy(x,y,z, shell):
    # Slopes below 0.2 limit the vertical-to-normal distinction. Blend only in
    # the core so every near-wall stack follows the same corrugation profile.
    u, v = 2*pi*x/.00096, 2*pi*y/.00096
    base = .000014*sin(u)*cos(v)
    top_delta = .000018*cos(u)*sin(v)
    eta = max(0., min(1., (z-shell)/(.0012-2*shell)))
    blend = eta*eta*(3-2*eta)
    return x,y,z+base+blend*top_delta


def build_geometry(case, heights):
    """Return shared SI vertices, (domain,role,hex8) blocks and named surface quads."""
    if case not in CASES:
        raise ValueError(f"unsupported case: {case}")
    heights = list(heights)
    total = fsum(heights)
    # Tangential resolution proportional to the physics result bounds anisotropy.
    axes = [_coordinates(breaks, 5.0*heights[0]) for breaks in _BREAKS[case]]
    dim = [len(a)-1 for a in axes]
    regions = {}
    for ijk in product(*(range(n) for n in dim)):
        midpoint = [(a[i]+a[i+1])/2 for a,i in zip(axes, ijk)]
        if domain := _region(case, midpoint):
            regions[ijk] = domain
    wall_tiles = defaultdict(list)
    fixed = defaultdict(lambda: [dict() for _ in range(3)])
    for ijk, domain in regions.items():
        if domain.startswith("solid"):
            continue
        for axis, side, face in _SIDES:
            adjacent = list(ijk)
            adjacent[axis] += side
            if regions.get(tuple(adjacent)) == domain:
                continue
            i = ijk[axis] + (side > 0)
            on_box = i in (0, dim[axis])
            cut = _cut(case, domain, axis, side, on_box, axes[1][ijk[1]] + 1.e-15)
            if cut:
                continue
            planes = fixed[domain][axis]
            if i in planes and planes[i] != -side:
                raise ValueError("conflicting offsets on a wall plane")
            planes[i] = -side
            wall_tiles[domain].append(tuple(tuple(k+s for k,s in zip(ijk, _CORNERS[j])) for j in face))
    shifts = {d:[_directions(a,p) for a,p in zip(axes, planes)] for d,planes in fixed.items()}
    node_ids, nodes, cells = {}, {}, []
    surfaces = defaultdict(list)

    def point(ijk, domain, distance):
        xyz = tuple(a[i] + (shifts[domain][j][i] * distance if distance else 0.)
                    for j,(i,a) in enumerate(zip(ijk,axes)))
        if case == "TPMS-CELL":
            xyz = _wavy(*xyz, total)
        index = node_ids.get(xyz)
        if index is None:
            index = len(nodes)+1
            nodes[index] = xyz
            node_ids[xyz] = index
        return index

    for ijk, domain in regions.items():
        solid = domain.startswith("solid")
        corners = [tuple(k+s for k,s in zip(ijk, step)) for step in _CORNERS]
        cells.append((domain, "solid" if solid else "core",
                      tuple(point(v, domain, 0. if solid else total) for v in corners)))
    distances = [0.] + [fsum(heights[:i]) for i in range(1,len(heights)+1)]
    for domain, tiles in wall_tiles.items():
        for tile in tiles:
            rings = [tuple(point(v,domain,d) for v in tile) for d in distances]
            surfaces["walls_"+domain].append(rings[0])
            for outer, inner in zip(rings,rings[1:]):
                cells.append((domain,"layer",inner+outer))

    # Derive caps and interface names from actual cell adjacency. An unnamed
    # opening in the shell fails production before Gmsh is asked to mesh.
    unpaired = {}
    solid_names = {d for d in regions.values() if d.startswith("solid")}
    for domain, _, hex8 in cells:
        for _, _, inds in _SIDES:
            quad = tuple(hex8[i] for i in inds)
            key = tuple(sorted(quad))
            if key not in unpaired:
                unpaired[key] = domain, quad
                continue
            other, _ = unpaired.pop(key)
            if domain != other:
                fluid = other if domain in solid_names else domain
                surfaces[fluid+"_interface"].append(quad)
    walls = {tuple(sorted(q)) for values in surfaces.values() for q in values}
    for key,(domain, quad) in unpaired.items():
        if key in walls:
            continue
        if domain in solid_names:
            surfaces["exterior:"+domain].append(quad)
            continue
        pts = [nodes[v] for v in quad]
        for axis in range(3):
            name = None
            for side,plane in ((-1, axes[axis][0]), (1, axes[axis][-1])):
                if all(abs(p[axis]-plane)<1.e-13 for p in pts):
                    name = _cut(case,domain,axis,side,True,fsum(p[1] for p in pts)/4.)
                    if name:
                        break
            if name:
                surfaces[name].append(quad)
                break
        else:
            raise ValueError(f"unclassified exterior face in {domain}")
    return {"nodes":nodes, "cells":cells, "surfaces":dict(surfaces)}
