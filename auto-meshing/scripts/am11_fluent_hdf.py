"""Independently inspect the Fluent V221 airfoil HDF5 face and cell census.

Native type codes and explicit face ownership come from the HDF5 file. The
wall check traces only provably extruded rings in these arrays. The report
does not infer Fluent orthogonal quality, solver stability, or wall y+.
"""

from collections import Counter
from hashlib import file_digest
from math import isfinite
from pathlib import Path
import re

import h5py
import numpy as np

from am08_nlayer_inspector import _FaceIssue, _face_geometry
from inspect_cht_mesh import _cell_types
from inspect_fluent_mesh import _coords, _scalar, _sections, _text, _zone_table


SCHEMA = "am11-fluent-hdf-inspection/v1"
CELL_FAMILIES = {2: "tet", 4: "hex", 5: "pyramid", 6: "prism", 7: "poly"}
INTERIOR_TYPES = (2, 15)
BOUNDARIES = {"inlet": (4, 10, 20), "outlet": (5,), "airfoil_wall": (3,),
              "top_bottom_wall": (3,), "side_walls": (3,)}
WALLS = ("airfoil_wall", "top_bottom_wall", "side_walls")
BOUNDS = np.asarray(((0., 0., 0.), (.008, .0024, .001)))
PLANE_TOL_M = 5e-7
LE_X, TE_X = .0025, .0055
FEATURE_SPAN_M = .00015
PROFILE_TOL_M = 3e-5


def _require(ok, message):
    if not ok:
        raise ValueError(message)


def _sha(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def _audit_storage(handle):
    _require(hasattr(handle, "visititems_links"), "HDF5 link checks require h5py 3.11 or newer")

    def nonlocal_link(_, link):
        return True if not isinstance(link, h5py.HardLink) else None

    def nonlocal_data(_, obj):
        return True if isinstance(obj, h5py.Dataset) and (obj.is_virtual or obj.external) else None

    _require(not handle.visititems_links(nonlocal_link) and not handle.visititems(nonlocal_data),
             "external or indirect HDF5 data is unsupported")


def _coordinate_scale(handle, mesh, origin):
    value = np.asarray(mesh.attrs.get("units", "m" if origin == "ANSYS_FLUENT" else "")).reshape(-1)
    _require(value.size == 1, "ambiguous mesh units")
    unit = value[0].decode("utf8") if isinstance(value[0], bytes) else str(value[0])
    scale = {"m": 1., "mm": .001}.get(unit)
    _require(scale is not None, "expected documented metre or millimetre coordinates")
    if "Cortex Variables" in handle["settings"]:
        factors = re.findall(r"\(meshing-to-solver-scaling-factor\s+([^\s()]+)\)",
                             _text(handle["settings/Cortex Variables"]))
        _require(not factors or len(factors) == 1 and float(factors[0]) == scale,
                 "Fluent scaling contradicts the HDF coordinate units")
    return unit, scale


def _fluid_zone(handle, mesh, count):
    zone = mesh["cells/zoneTopology"]
    _require(_scalar(zone.attrs, "nZones") == 1 and list(zone["minId"][:]) == [1]
             and list(zone["maxId"][:]) == [count] and list(zone["childZoneId"][:]) == [0]
             and zone["id"].shape == (1,), "expected one fluid cell zone covering all cells")
    zone_id, name = int(zone["id"][0]), _text(zone["name"])
    entries = re.findall(r"\(39\s+\((\d+)\s+([^\s()]+)\s+([^\s()]+)",
                         _text(handle["settings/Thread Variables"]))
    _require(zone_id > 0 and [(typ, key.strip('"')) for zid, typ, key in entries if int(zid) == zone_id]
             == [("fluid", name)], "cell-zone thread is not one bound fluid")
    if "zoneType" in zone:
        _require(list(zone["zoneType"][:]) == [1], "unsupported cell-zone type")
    return {"id": zone_id, "name": name}


def _int_datasets(mesh, nf, nc):
    """Reject dangerous shapes before frozen section helpers allocate arrays."""
    limits = {"faces/c0": nf, "faces/c1": nf, "faces/nodes": nf, "cells/ctype": nc}
    for key, limit in limits.items():
        vertices = 0
        for item in mesh[key].values():
            lo, hi = _scalar(item.attrs, "minId"), _scalar(item.attrs, "maxId")
            _require(1 <= lo <= hi <= limit, "HDF connectivity section range exceeds census")
            for obj in ((item,) if isinstance(item, h5py.Dataset) else item.values()):
                _require(isinstance(obj, h5py.Dataset) and obj.dtype.kind in "iu" and obj.ndim == 1,
                         "non-integer or non-flat HDF connectivity")
                if key == "faces/nodes" and obj.name.rsplit("/", 1)[-1] == "nodes":
                    vertices += obj.size
                    _require(vertices <= nf * 24, "HDF face vertices exceed read limit")
                else:
                    _require(obj.size == hi-lo+1, "HDF connectivity section has the wrong length")


def _second_owners(group, count, interior):
    """Support explicit full Meshing c1 or sparse Solver c1 section ranges."""
    owners = np.zeros(count, dtype=np.int64)
    _require(_scalar(group.attrs, "nSections") == len(group), "incorrect c1 section count")
    sections = sorted(group.values(), key=lambda v: _scalar(v.attrs, "minId"))
    last = 0
    for section in sections:
        lo, hi = _scalar(section.attrs, "minId"), _scalar(section.attrs, "maxId")
        _require(last < lo <= hi <= count and section.shape == (hi-lo+1,), "invalid c1 section range")
        owners[lo-1:hi] = section[:]
        last = hi
    _require(np.all(owners[interior] > 0) and np.all(owners[~interior] == 0),
             "c1 owners do not match interior/boundary zones")
    return owners


def _load(path):
    with h5py.File(path, "r") as handle:
        _audit_storage(handle)
        _require(set(handle["meshes"]) == {"1"} and _text(handle["settings/Version"]) == "22.1",
                 "expected one Fluent V221 mesh")
        mesh = handle["meshes/1"]
        _require(_scalar(mesh.attrs, "dimension") == 3 and _scalar(mesh.attrs, "version") == 2
                 and all(_scalar(mesh.attrs, name) == 0 for name in ("nodeOffset", "faceOffset", "cellOffset"))
                 and "tree" not in mesh["faces"], "unsupported dimension, encoding, or mesh adaptation tree")
        nnode, nf, nc = (_scalar(mesh.attrs, name) for name in ("nodeCount", "faceCount", "cellCount"))
        _require(0 < nc < 1_000_000, "cell count outside the authorized limit")
        _require(0 < nnode <= 8_000_000 and 0 < nf <= 8_000_000, "empty or oversized HDF census")
        origin = _text(handle["settings/Solver"])
        _require(origin in ("ANSYS_FLUENT", "ANSYS_FLUENT_MESHING"), "unsupported native Fluent origin")
        unit, scale = _coordinate_scale(handle, mesh, origin)
        fluid = _fluid_zone(handle, mesh, nc)
        _int_datasets(mesh, nf, nc)
        for section in mesh["nodes/coords"].values():
            lo, hi = _scalar(section.attrs, "minId"), _scalar(section.attrs, "maxId")
            _require(1 <= lo <= hi <= nnode and section.shape == (hi-lo+1, 3)
                     and section.dtype.kind == "f", "invalid coordinate dataset")
        xyz = _coords(mesh["nodes/coords"], nnode) * scale
        zones = _zone_table(mesh["faces/zoneTopology"], nf)
        interior = np.zeros(nf, dtype=bool)
        for zone in zones:
            if zone["zone_type"] in INTERIOR_TYPES:
                interior[zone["first"]-1:zone["last"]] = True
        _require(interior.any() and (~interior).any(), "empty interior or boundary face census")
        c0 = _sections(mesh["faces/c0"], nf, "array").astype(np.int64)
        c1 = _second_owners(mesh["faces/c1"], nf, interior)
        counts, vertices = _sections(mesh["faces/nodes"], nf, "nodes")
        kinds = _cell_types(mesh["cells/ctype"], nc)
        _require(all(int(v) in CELL_FAMILIES for v in np.unique(kinds)), "unknown Fluent cell type")
        _require(c0.shape == (nf,) and np.all((c0 >= 1) & (c0 <= nc))
                 and np.all(c1 <= nc) and not np.any(c0 == c1), "invalid face-to-cell IDs")
        _require(np.isfinite(xyz).all() and np.all((vertices >= 1) & (vertices <= nnode)),
                 "nonfinite coordinates or out-of-range vertex IDs")
        for zone in zones:
            if zone["face_type"] in (3, 4):
                span = counts[zone["first"]-1:zone["last"]]
                _require(np.all(span == zone["face_type"]), "face arity conflicts with its zone")
        table = mesh["faces/zoneTopology"]
        if "c0" in table or "c1" in table:
            _require(list(table["c0"][:]) == [fluid["id"]] * len(zones) and
                     list(table["c1"][:]) == [fluid["id"] if z["zone_type"] in INTERIOR_TYPES else 0
                                             for z in zones], "face-zone cell ownership mismatch")
    return xyz, c0, c1, counts, vertices, kinds, zones, fluid, origin, unit


def _components(c0, c1, nc):
    parent = list(range(nc+1))
    weight = [1] * (nc+1)
    count = nc

    def root(value):
        while parent[value] != value:
            parent[value] = parent[parent[value]]
            value = parent[value]
        return value

    inner = c1 > 0
    for a, b in zip(c0[inner].tolist(), c1[inner].tolist()):
        i, j = root(a), root(b)
        if i != j:
            if weight[i] < weight[j]:
                i, j = j, i
            parent[j] = i
            weight[i] += weight[j]
            count -= 1
    return count


class _Topology:
    def __init__(self, xyz, c0, c1, counts, vertices, kinds):
        self.xyz, self.c0, self.c1 = xyz, c0, c1
        self.kinds, self.vertices, self.counts = kinds, vertices, counts
        self.offsets = np.r_[0, np.cumsum(counts)]
        inner = np.flatnonzero(c1)
        owners = np.r_[c0, c1[inner]]
        self.face_ids = np.r_[np.arange(len(c0)), inner][np.argsort(owners, kind="stable")]
        self.cell_offsets = np.r_[0, np.cumsum(np.bincount(owners, minlength=len(kinds)+1))]

    def ring(self, face):
        return self.vertices[self.offsets[face]:self.offsets[face+1]]-1

    def shell(self, cell):
        return self.face_ids[self.cell_offsets[cell]:self.cell_offsets[cell+1]]

    def next_cell(self, face, owner):
        return int(self.c1[face] if self.c0[face] == owner else self.c0[face])

    def paired_cap(self, entry, cell):
        family = int(self.kinds[cell-1])
        shell = self.shell(cell)
        if family not in (4, 6, 7):
            return None, "unsupported_layer_cell_" + CELL_FAMILIES[family]
        ring = list(map(int, self.ring(entry)))
        n = len(ring)
        if family == 6 and n != 3:
            return None, "prism_side_is_not_an_inflation_cap"
        if len(shell) != n+2 or n > 24 or family == 4 and n != 4:
            return None, "unresolved_nonextruded_or_split_shell"
        base = set(ring)
        if len(base) != n:
            return None, "repeated_base_nodes"
        candidates = []
        sides = []
        for face in shell:
            face = int(face)
            if face == entry:
                continue
            ids = set(map(int, self.ring(face)))
            if not base & ids:
                if len(ids) != n:
                    return None, "opposite_cap_arity_mismatch"
                candidates.append((face, ids))
            elif len(ids) == 4 and len(base & ids) == 2:
                sides.append(ids)
            else:
                return None, "unresolved_side_faces"
        if len(candidates) != 1 or len(sides) != n:
            return None, "no_unique_extrusion_cap"
        opposite, cap = candidates[0]
        side_match = {frozenset(base & side): side-base for side in sides if side-base <= cap}
        segments = [frozenset((ring[i], ring[(i+1)%n])) for i in range(n)]
        if len(side_match) != n or any(segment not in side_match for segment in segments):
            return None, "side_ring_does_not_pair_caps"
        vertices = []
        for i in range(n):
            adjacent = side_match[segments[i-1]] & side_match[segments[i]]
            if len(adjacent) != 1:
                return None, "side_rings_do_not_define_vertex_columns"
            vertices.append(next(iter(adjacent)))
        if len(set(vertices)) != n:
            return None, "vertex_columns_are_not_bijective"
        return (opposite, ring, vertices), None


def _point_profile_error(points):
    x = np.clip((points[:,0]-LE_X)/(TE_X-LE_X), 0., 1.)
    thick = (TE_X-LE_X)*(.2969*np.sqrt(x)-.1260*x-.3516*x**2+.2843*x**3-.1036*x**4)
    return float(np.max(np.abs(np.abs(points[:,1]-.0012)-thick)))


def _boundary_geometry(topology, zones):
    names, geometry, edges, failed = {}, {}, Counter(), set()
    planes = {"inlet": (0, (0.,)), "outlet": (0, (.008,)),
              "top_bottom_wall": (2, (0., .001)), "side_walls": (1, (0., .0024))}
    for zone in zones:
        if zone["zone_type"] in INTERIOR_TYPES:
            continue
        name = zone["name"]
        lo, hi = zone["first"]-1, zone["last"]
        _require(name and name not in names, "missing or duplicate boundary zone name")
        names[name] = {"face_count": hi-lo, "zone_type": zone["zone_type"], "zone_id": zone["zone_id"]}
        extent_min, extent_max = np.full(3, np.inf), np.full(3, -np.inf)
        far, planes_seen = 0., set()
        if name in BOUNDARIES and zone["zone_type"] not in BOUNDARIES[name]:
            failed.add("boundary_type_mismatch")
        for face in range(lo, hi):
            ring = topology.ring(face)
            ids = list(map(int, ring))
            _require(len(set(ids)) == len(ids), "repeated vertex in exterior face")
            edges.update(tuple(sorted((u, v))) for u,v in zip(ids, ids[1:]+ids[:1]))
            xyz = topology.xyz[ring]
            extent_min = np.minimum(extent_min, xyz.min(axis=0))
            extent_max = np.maximum(extent_max, xyz.max(axis=0))
            if name in planes:
                axis, values = planes[name]
                delta, plane = min((float(np.max(np.abs(xyz[:,axis]-value))), j)
                                   for j,value in enumerate(values))
                far = max(far, delta)
                if delta <= PLANE_TOL_M:
                    planes_seen.add(plane)
            elif name == "airfoil_wall":
                far = max(far, _point_profile_error(xyz))
        geometry[name] = {"bounds_m": [extent_min.tolist(), extent_max.tolist()]}
        if name in planes:
            geometry[name]["maximum_plane_distance_m"] = far
            if far > PLANE_TOL_M or len(planes_seen) != len(planes[name][1]):
                failed.add("boundary_geometry_mismatch")
        elif name == "airfoil_wall":
            geometry[name]["maximum_analytic_profile_y_residual_m"] = far
            if far > PROFILE_TOL_M or max(abs(extent_min[0]-LE_X), abs(extent_max[0]-TE_X)) > PROFILE_TOL_M:
                failed.add("airfoil_vertex_profile_mismatch")
    if set(names) != set(BOUNDARIES):
        failed.add("boundary_name_mismatch")
    if not edges or any(n != 2 for n in edges.values()):
        failed.add("nonmanifold_boundary_edge")
    return names, geometry, sorted(failed)


def _trace(topology, start, targets, tolerance):
    errors, measured, seen = [], [], set()
    cell, face = int(topology.c0[start]), start
    for target in targets:
        if cell in seen:
            return "violated", "layer_cycle", errors, measured
        seen.add(cell)
        pair, reason = topology.paired_cap(face, cell)
        if pair is None:
            if any(error > tolerance for error in errors):
                return "violated", "layer_height_out_of_tolerance_before_" + reason, errors, measured
            return "unknown", reason, errors, measured
        opposite, base, cap = pair
        try:
            _, normal = _face_geometry(topology.xyz[base].tolist())
        except _FaceIssue:
            return "unknown", "invalid_base_normal", errors, measured
        # Native nodes are oriented inward for c0 and outward for c1.
        sign = 1 if topology.c0[face] == cell else -1
        projected = sign * (topology.xyz[cap] - topology.xyz[base]) @ np.asarray(normal)
        if np.any(projected <= 0) or not np.isfinite(projected).all():
            return "violated", "nonpositive_normal_layer_height", errors, measured
        measured.append([float(projected.min()), float(projected.max())])
        errors.append(float(np.max(np.abs(projected / target - 1))))
        cell = topology.next_cell(opposite, cell)
        if not cell:
            return "violated", "stack_ends_at_exterior", errors, measured
        face = opposite
    if any(error > tolerance for error in errors):
        return "violated", "layer_height_out_of_tolerance", errors, measured
    return "verified", "verified", errors, measured


def _wall_report(topology, zones, targets, tolerance):
    names = (*WALLS, "leading_edge", "trailing_edge")
    rows = {name: {"faces": 0, "verified_full_stack_faces": 0, "unknown_faces": 0,
                   "violated_faces": 0, "reasons": Counter(), "first_layer_min_m": None,
                   "first_layer_max_m": None, "max_relative_errors": [None]*len(targets),
                   "wall_adjacent_cell_families": Counter(), "measured_layer_histogram": Counter()}
            for name in names}
    statuses = {"verified": "verified_full_stack_faces", "unknown": "unknown_faces",
                "violated": "violated_faces"}
    for zone in zones:
        name = zone["name"]
        if name not in WALLS or zone["zone_type"] != 3:
            continue
        for face in range(zone["first"]-1, zone["last"]):
            labels = [name]
            if name == "airfoil_wall":
                x = float(topology.xyz[topology.ring(face),0].mean())
                if x <= LE_X + FEATURE_SPAN_M:
                    labels.append("leading_edge")
                if x >= TE_X - FEATURE_SPAN_M:
                    labels.append("trailing_edge")
            verdict, reason, errors, measured = _trace(topology, face, targets, tolerance)
            for label in labels:
                row = rows[label]
                row["faces"] += 1
                row[statuses[verdict]] += 1
                row["reasons"][reason] += 1
                row["wall_adjacent_cell_families"][CELL_FAMILIES[int(topology.kinds[topology.c0[face]-1])]] += 1
                row["measured_layer_histogram"][str(len(measured))] += 1
                if measured:
                    lower, upper = measured[0]
                    row["first_layer_min_m"] = lower if row["first_layer_min_m"] is None else min(row["first_layer_min_m"], lower)
                    row["first_layer_max_m"] = upper if row["first_layer_max_m"] is None else max(row["first_layer_max_m"], upper)
                for i, error in enumerate(errors):
                    old = row["max_relative_errors"][i]
                    row["max_relative_errors"][i] = error if old is None else max(old, error)
    for row in rows.values():
        row["coverage"] = row["verified_full_stack_faces"] / row["faces"] if row["faces"] else None
    return {"targets_m": targets, "relative_tolerance": tolerance,
            "scope": "Wall-normal vertex-to-vertex projection along unique extruded HDF face rings. "
                     "Poly cells with unresolved cap topology remain unknown; native layer roles and "
                     "core transition size are not inferred.",
            "edge_window_m": FEATURE_SPAN_M, "groups": rows}


def inspect_mesh(path, target_heights_m, *, relative_tolerance=0.05):
    """Report mesh structure and measured layer coverage, with no native launches."""
    path = Path(path)
    targets = [float(v) for v in target_heights_m]
    _require(len(targets) == 6 and all(isfinite(v) and v > 0. for v in targets),
             "expected six positive AM-11 target layer heights")
    _require(isfinite(relative_tolerance) and 0. <= relative_tolerance <= .05,
             "relative layer tolerance must lie between zero and 0.05")
    digest = _sha(path)
    data = _load(path)
    xyz, c0, c1, counts, vertices, kinds, zones, fluid, origin, unit = data
    components = _components(c0, c1, len(kinds))
    used = xyz[np.unique(vertices)-1]
    bounds = np.stack((used.min(axis=0), used.max(axis=0)))
    topology = _Topology(xyz,c0,c1,counts,vertices,kinds)
    boundaries, surfaces, failed = _boundary_geometry(topology, zones)
    exterior_edges = Counter()
    for face in np.flatnonzero(c1 == 0):
        ring = topology.ring(face).tolist()
        exterior_edges.update(tuple(sorted((a,b))) for a,b in zip(ring,ring[1:]+ring[:1]))
    edge_census = {"edges":len(exterior_edges),"free_edges":sum(n==1 for n in exterior_edges.values()),
                   "nonmanifold_edges":sum(n>2 for n in exterior_edges.values())}
    if edge_census["free_edges"] or edge_census["nonmanifold_edges"]:
        failed.append("invalid_exterior_edge_incidence")
    if components != 1:
        failed.append("nonconnected_fluid")
    if not np.allclose(bounds, BOUNDS, atol=PLANE_TOL_M, rtol=0):
        failed.append("mesh_bounds_mismatch")
    wall_report = _wall_report(topology,zones,targets,relative_tolerance)
    _require(digest == _sha(path), "mesh bytes changed during HDF inspection")
    return {"schema": SCHEMA, "status": "fail" if failed else "pass", "failed_gates": failed,
            "mesh_sha256": digest, "native_format": origin, "native_coordinate_unit": unit,
            "mesh_bbox_m": bounds.tolist(), "node_count": len(xyz), "face_count": len(c0),
            "cell_count": len(kinds),
            "cell_families": dict(sorted(Counter(CELL_FAMILIES[int(v)] for v in kinds).items())),
            "fluid_zone": fluid, "fluid_components": components,
            "boundary_faces": {name: row["face_count"] for name, row in boundaries.items()},
            "boundary_zones": boundaries, "boundary_geometry": surfaces,
            "boundary_edge_census": edge_census,
            "wall_sequence_check": wall_report,
            "step_geometry_scope": "Axis-plane and analytic NACA 0020 vertex checks in SI, "
                                   "separate from STEP SHA-256 binding and native Fluent checks."}
