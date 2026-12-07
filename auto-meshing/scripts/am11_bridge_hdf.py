"""Verify the AM-11 bridge on the native mesh HDF5 and original Gmsh MSH.

The comparison permits arbitrary node, face and cell renumbering. Every
coordinate and cell-side face cycle must still agree exactly in SI.
"""

from collections import Counter
from math import fsum, isclose, isfinite
from pathlib import Path
import re

import h5py
import numpy as np

from am11_airfoil_inspector import GMSH_VERSION, _FACES, _native_census
from am11_fluent_hdf import (
    BOUNDS, INTERIOR_TYPES, WALLS, _Topology, _audit_storage, _boundary_geometry,
    _components, _coordinate_scale, _fluid_zone, _int_datasets, _require, _second_owners, _sha,
    _wall_report,
)
from inspect_cht_mesh import _cell_types
from inspect_fluent_mesh import _coords, _scalar, _sections, _text, _zone_table


_SOURCE_TO_NATIVE = {"tet4": 2, "hex8": 4, "pyramid5": 5, "prism6": 6}


def _source(path):
    import gmsh

    _require(gmsh.__version__ == GMSH_VERSION and not gmsh.isInitialized(),
             "a fresh Gmsh 4.15.2 reader is required")
    gmsh.initialize([], readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("General.NumThreads", 1)
        gmsh.open(str(path))
        nodes, cells, boundaries = _native_census(gmsh)
        volumes = gmsh.model.mesh.getElementQualities([tag for tag, _, _ in cells], "volume")
        _require(len(volumes) == len(cells) and all(isfinite(v) and v > 0 for v in volumes),
                 "nonpositive or missing source cell volume")
        return nodes, cells, boundaries, fsum(volumes)
    finally:
        gmsh.finalize()


def _ring_key(nodes):
    """Normalize the starting vertex while retaining the direction of travel."""
    start = nodes.index(min(nodes))
    return nodes[start:] + nodes[:start]


def _match_cells(topology, rings, cells):
    source_by_vertices = {tuple(sorted(nodes)): (kind, nodes) for _, kind, nodes in cells}
    _require(len(source_by_vertices) == len(cells) == len(topology.kinds),
             "cell census mismatch or coincident source cells")
    incidences = 0
    for cell, native_kind in enumerate(topology.kinds, 1):
        # Fluent stores each face cycle pointing into c0; Gmsh layouts here
        # define outward cell-side faces. Preserve that distinction explicitly.
        outward = [rings[f][::-1] if int(topology.c0[f]) == cell else rings[f]
                   for f in topology.shell(cell)]
        vertices = tuple(sorted({node for face in outward for node in face}))
        source = source_by_vertices.pop(vertices, None)
        _require(source is not None, "missing, repeated, or changed native volume cell")
        kind, nodes = source
        _require(native_kind == _SOURCE_TO_NATIVE[kind], "native cell family differs from source")
        expected = [_ring_key(tuple(nodes[i] for i in face)) for face in _FACES[kind]]
        _require(sorted(map(_ring_key, outward)) == sorted(expected),
                 "native oriented cell-side face cycles differ from source")
        incidences += len(outward)
    _require(not source_by_vertices, "source cells were lost during native save")
    return incidences


def _boundary_volume(topology):
    """Integrate the closed outward boundary using translated SI coordinates."""
    exterior = np.flatnonzero(topology.c1 == 0)
    origin = topology.xyz.mean(axis=0)
    terms = []
    for size in np.unique(topology.counts[exterior]):
        faces = exterior[topology.counts[exterior] == size]
        offsets = topology.offsets[faces, None] + np.arange(size)
        # Native c0 faces wind inward. Reverse before forming tetrahedra.
        ids = topology.vertices[offsets][:, ::-1] - 1
        points = topology.xyz[ids] - origin
        centers = points.mean(axis=1)
        cross = np.cross(points, np.roll(points, -1, axis=1))
        terms.extend(np.einsum("fi,fji->fj", centers, cross).ravel())
    return fsum(terms) / 6


def _native_data(hdf):
    """Read native sections. Unitless Meshing exports require an exact SI witness."""
    with h5py.File(hdf, "r") as handle:
        _audit_storage(handle)
        _require(set(handle["meshes"]) == {"1"} and _text(handle["settings/Version"]) == "22.1",
                 "expected one V221 mesh")
        mesh = handle["meshes/1"]
        _require(_scalar(mesh.attrs, "dimension") == 3 and _scalar(mesh.attrs, "version") == 2
                 and all(_scalar(mesh.attrs, tag) == 0 for tag in ("nodeOffset", "faceOffset", "cellOffset"))
                 and "tree" not in mesh["faces"], "unsupported native mesh dimension or encoding")
        origin = _text(handle["settings/Solver"])
        _require(origin in ("ANSYS_FLUENT", "ANSYS_FLUENT_MESHING"), "unexpected native mesh writer")
        if origin == "ANSYS_FLUENT_MESHING" and "units" not in mesh.attrs:
            # V221 Meshing can re-export a native Solver case without a unit
            # tag. The caller must prove every raw double against the SI source.
            cortex = handle["settings"].get("Cortex Variables")
            factors = [] if cortex is None else re.findall(
                r"\(meshing-to-solver-scaling-factor\s+([^\s()]+)\)", _text(cortex))
            _require(not factors or (len(factors) == 1 and float(factors[0]) == 1.0),
                     "untagged Meshing coordinates conflict with native scaling factor")
            unit, scale, unit_source = "m", 1.0, "untagged_raw_coordinates_exactly_matched_to_SI_source"
        else:
            unit, scale = _coordinate_scale(handle, mesh, origin)
            unit_source = "native_attribute" if "units" in mesh.attrs else "native_solver_SI_default"
        nn, nf, nc = (_scalar(mesh.attrs, k) for k in ("nodeCount", "faceCount", "cellCount"))
        _require(0 < nc < 1_000_000 and 0 < nn <= 8_000_000 and 0 < nf <= 8_000_000,
                 "empty or oversized native mesh")
        for section in mesh["nodes/coords"].values():
            lo, hi = _scalar(section.attrs, "minId"), _scalar(section.attrs, "maxId")
            _require(1 <= lo <= hi <= nn and section.shape == (hi-lo+1, 3)
                     and section.dtype.kind == "f" and section.dtype.itemsize == 8,
                     "invalid native double coordinate section")
        _int_datasets(mesh, nf, nc)
        xyz = _coords(mesh["nodes/coords"], nn) * scale
        fluid = _fluid_zone(handle, mesh, nc)
        _require(fluid["name"] == "fluid", "native fluid region name differs from the source")
        zones = _zone_table(mesh["faces/zoneTopology"], nf)
        interior = np.zeros(nf, dtype=bool)
        for zone in zones:
            if zone["zone_type"] in INTERIOR_TYPES:
                interior[zone["first"]-1:zone["last"]] = True
        c0 = _sections(mesh["faces/c0"], nf, "array").astype(np.int64)
        c1 = _second_owners(mesh["faces/c1"], nf, interior)
        counts, vertices = _sections(mesh["faces/nodes"], nf, "nodes")
        kinds = _cell_types(mesh["cells/ctype"], nc)
        _require(interior.any() and (~interior).any() and np.all((c0 >= 1) & (c0 <= nc))
                 and np.all(c1 <= nc) and not np.any(c0 == c1), "invalid native face owners")
        _require(np.all((vertices >= 1) & (vertices <= nn)) and np.all(np.isin(counts, (3, 4)))
                 and np.isfinite(xyz).all(), "invalid native linear face or coordinates")
        table = mesh["faces/zoneTopology"]
        for name, expected in (("c0", [fluid["id"]] * len(zones)), ("c1", [
            fluid["id"] if z["zone_type"] in INTERIOR_TYPES else 0 for z in zones])):
            if name in table:
                _require(list(table[name][:]) == expected, "face zone incident region mismatch")
        for zone in zones:
            arity = zone["face_type"]
            _require(arity == 0 or np.all(counts[zone["first"]-1:zone["last"]] == arity),
                     "face arity conflicts with native zone")
    return _Topology(xyz, c0, c1, counts, vertices, kinds), zones, fluid, origin, unit, unit_source


def _compare_identity(topology, zones, origin, unit, unit_source, source_msh):
    xyz, c1, kinds = topology.xyz, topology.c1, topology.kinds
    nodes, cells, boundaries, gmsh_volume = _source(source_msh)
    source_by_xyz = {point: tag for tag, point in nodes.items()}
    _require(len(source_by_xyz) == len(nodes) == len(xyz),
             "coordinate census mismatch or coincident source nodes")
    # Popping establishes a bijection, even if Fluent permutes every node.
    node_map = []
    for point in xyz.tolist():
        tag = source_by_xyz.pop(tuple(point), None)
        _require(tag is not None, "native coordinate differs from the source in SI")
        node_map.append(tag)
    _require(not source_by_xyz, "some source coordinates are absent in native mesh")
    mapped = np.asarray(node_map, dtype=np.int64)[topology.vertices - 1].tolist()
    rings = [tuple(mapped[lo:hi]) for lo, hi in zip(topology.offsets, topology.offsets[1:])]
    _require(len({tuple(sorted(r)) for r in rings}) == len(rings), "duplicate native face")
    incidences = _match_cells(topology, rings, cells)
    _require(incidences == len(rings) + np.count_nonzero(c1), "native face incidence mismatch")
    seen = set()
    for zone in zones:
        if zone["zone_type"] in (2, 15):
            continue
        name = zone["name"]
        _require(name not in seen and name in boundaries, "unexpected named native boundary")
        seen.add(name)
        actual = {tuple(sorted(r)) for r in rings[zone["first"]-1:zone["last"]]}
        _require(actual == {key for key, _ in boundaries[name]}, "changed native boundary membership")
    _require(seen == set(boundaries), "missing native boundary")
    hdf_volume = _boundary_volume(topology)
    relative_error = abs(hdf_volume / gmsh_volume - 1)
    _require(isclose(hdf_volume, gmsh_volume, rel_tol=1e-12, abs_tol=0),
             "HDF exterior signed volume and Gmsh total volume disagree")
    return {
        "status": "pass", "node_count": len(xyz), "cell_count": len(cells),
        "face_count": len(rings), "interior_face_count": int(np.count_nonzero(c1)),
        "boundary_faces": {name: len(faces) for name, faces in boundaries.items()},
        "cell_families": {kind: int(np.count_nonzero(kinds == value))
                          for kind, value in (("hex", 4), ("prism", 6), ("tet", 2), ("pyramid", 5))
                          if np.any(kinds == value)},
        "verified_face_owner_incidence_count": incidences, "maximum_coordinate_delta_m": 0.0,
        "native_writer": origin, "native_coordinate_unit": unit, "unit_evidence": unit_source,
        "source_native_volume_m3": gmsh_volume,
        "hdf_closed_boundary_volume_m3": hdf_volume, "volume_relative_error": relative_error,
        "volume_relative_tolerance": 1e-12,
        "method": "Exact SI coordinate bijection, oriented cell-side cycles, distinct shared faces "
                  "and exact named exterior face sets; independent closed-boundary volume integral.",
    }


def inspect_bridge_hdf(hdf_path, source_msh, target_heights_m, *,
                       expected_source_sha256, expected_hdf_sha256):
    """Compare both mesh files and independently trace all six HDF layers."""
    hdf, source = Path(hdf_path), Path(source_msh)
    _require(_sha(source) == expected_source_sha256 and _sha(hdf) == expected_hdf_sha256,
             "input mesh SHA-256 mismatch before bridge verification")
    topology, zones, fluid, origin, unit, unit_source = _native_data(hdf)
    identity = _compare_identity(topology, zones, origin, unit, unit_source, source)
    targets = list(map(float, target_heights_m))
    _require(len(targets) == 6 and all(isfinite(h) and h > 0 for h in targets),
             "expected six positive target heights")
    boundaries, geometry, failed = _boundary_geometry(topology, zones)
    components = _components(topology.c0, topology.c1, len(topology.kinds))
    if components != 1:
        failed.append("fluid_disconnected")
    bounds = np.stack((topology.xyz.min(axis=0), topology.xyz.max(axis=0)))
    if not np.allclose(bounds, BOUNDS, atol=2e-9, rtol=0):
        failed.append("airfoil_bounds_mismatch")
    edges = Counter()
    for face in np.flatnonzero(topology.c1 == 0):
        nodes = topology.ring(face).tolist()
        edges.update(tuple(sorted(pair)) for pair in zip(nodes, nodes[1:]+nodes[:1]))
    layers = _wall_report(topology, zones, targets, .05)
    groups = layers["groups"]
    for wall in WALLS:
        group = groups[wall]
        if (group["faces"] != identity["boundary_faces"][wall] or group["faces"] == 0
                or group["verified_full_stack_faces"] != group["faces"]
                or group["violated_faces"] or group["unknown_faces"]):
            failed.append("six_layer_coverage_" + wall)
    _require(_sha(source) == expected_source_sha256 and _sha(hdf) == expected_hdf_sha256,
             "input mesh changed during bridge verification")
    return {
        "schema": "am11-bridge-hdf-inspection/v1", "status": "fail" if failed else "pass",
        "failed_gates": failed, "mesh_sha256": expected_hdf_sha256, "source_mesh_sha256": expected_source_sha256,
        "topology_identity": identity, "native_format": origin, "native_coordinate_unit": unit,
        "mesh_bbox_m": bounds.tolist(), "node_count": identity["node_count"],
        "cell_count": identity["cell_count"], "face_count": identity["face_count"],
        "cell_families": identity["cell_families"], "fluid_zone": fluid, "fluid_components": components,
        "boundary_faces": {name: row["face_count"] for name, row in boundaries.items()},
        "boundary_zones": boundaries, "boundary_geometry": geometry, "wall_sequence_check": layers,
        "boundary_edge_census": {"edges": len(edges), "free_edges": sum(n == 1 for n in edges.values()),
                                 "nonmanifold_edges": sum(n > 2 for n in edges.values())},
    }
