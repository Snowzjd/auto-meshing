"""Independently audit V221 CHT HDF5 against an AM08 structured-hex benchmark.

Use the producer receipt to re-read the SI source and recompute its contract.
Match native cells by their oriented shells regardless of Fluent renumbering.
Face shadow tables provide explicit pairs. Coordinates alone cannot establish
a Fluent periodic or coupled boundary condition.
"""

import argparse
from collections import defaultdict
from hashlib import file_digest
import json
from math import dist, fsum, isclose
from pathlib import Path
import re

import h5py
import numpy as np

import am08_benchmark_inspector as benchmark
from am08_nlayer_inspector import _FACES
from am11_fluent_hdf import _Topology, _audit_storage, _coordinate_scale, _require
from inspect_cht_mesh import _cell_types
from inspect_fluent_mesh import _coords, _scalar, _sections, _text


def _sha(path):
    with Path(path).open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def _zones(table, count, fields):
    keys = ("id", "minId", "maxId", "childZoneId", *fields)
    names = _text(table["name"]).split(";")
    n = _scalar(table.attrs, "nZones")
    _require(len(names) == len(set(names)) == n and all(table[k].shape == (n,) for k in keys),
             "invalid native zone columns")
    zones = [{k: int(table[k][i]) for k in keys} | {"name": name} for i, name in enumerate(names)]
    end = 0
    for z in sorted(zones, key=lambda z: z["minId"]):
        _require(z["id"] > 0 and not z["childZoneId"] and z["minId"] == end + 1
                 and z["minId"] <= z["maxId"] <= count, "non-partitioning native zones")
        end = z["maxId"]
    _require(end == count and len({z["id"] for z in zones}) == n, "incomplete native zone census")
    return {z["name"]: z for z in zones}


def _ids(zone):
    return range(zone["minId"] - 1, zone["maxId"])


def _sparse(mesh, key, size):
    """Read sparse 1-based section ranges into a 0-based array of 1-based IDs."""
    values = np.zeros(size, dtype=np.int64)
    if key not in mesh:
        return values
    g = mesh[key]
    _require(_scalar(g.attrs, "nSections") == len(g), "incorrect sparse section count")
    end = 0
    for section in sorted(g.values(), key=lambda s: _scalar(s.attrs, "minId")):
        lo, hi = (_scalar(section.attrs, field) for field in ("minId", "maxId"))
        _require(end < lo <= hi <= size and section.shape == (hi-lo+1,) and section.dtype.kind in "iu",
                 "invalid sparse native adjacency")
        values[lo-1:hi] = section[:]
        end = hi
    return values


def _read(path):
    with h5py.File(path, "r") as f:
        _audit_storage(f)
        _require(set(f["meshes"]) == {"1"} and _text(f["settings/Version"]) == "22.1", "expected single V221 mesh")
        m = f["meshes/1"]
        _require(_scalar(m.attrs, "dimension") == 3 and _scalar(m.attrs, "version") == 2
                 and all(_scalar(m.attrs, k+"Offset") == 0 for k in ("node", "face", "cell"))
                 and "tree" not in m["faces"], "unsupported HDF5 mesh encoding")
        nn, nf, nc = (_scalar(m.attrs, k+"Count") for k in ("node", "face", "cell"))
        _require(0 < nc < 1_000_000 and 0 < nn <= 8*nc and 0 < nf <= 6*nc, "unreasonable native census")
        origin = _text(f["settings/Solver"])
        _require(origin in ("ANSYS_FLUENT", "ANSYS_FLUENT_MESHING"), "unexpected native writer")
        if origin == "ANSYS_FLUENT_MESHING" and "units" not in m.attrs:
            factors = re.findall(r"\(meshing-to-solver-scaling-factor\s+([^\s()]+)\)",
                                 _text(f["settings/Cortex Variables"]) if "Cortex Variables" in f["settings"] else "")
            _require(not factors or len(factors) == 1 and float(factors[0]) == 1., "unexpected coordinate scaling")
            scale = 1.
        else:
            _, scale = _coordinate_scale(f, m, origin)
        for s in m["nodes/coords"].values():
            lo, hi = (_scalar(s.attrs, k) for k in ("minId", "maxId"))
            _require(1 <= lo <= hi <= nn and s.shape == (hi-lo+1, 3) and s.dtype.kind == "f"
                     and s.dtype.itemsize == 8, "expected double precision native coordinates")
        xyz = _coords(m["nodes/coords"], nn) * scale
        counts, vertices = _sections(m["faces/nodes"], nf, "nodes")
        c0 = _sections(m["faces/c0"], nf, "array").astype(np.int64)
        c1 = _sparse(m, "faces/c1", nf)
        shadows = _sparse(m, "faces/shadow", nf)
        kinds = _cell_types(m["cells/ctype"], nc)
        _require(np.all(kinds == 4) and np.all(counts == 4) and len(vertices) == 4*nf
                 and np.all((vertices > 0) & (vertices <= nn)) and np.isfinite(xyz).all(),
                 "benchmark native file must contain only linear hexahedra and quadrangles")
        _require(np.all((c0 > 0) & (c0 <= nc)) and np.all((c1 >= 0) & (c1 <= nc))
                 and np.all(c0 != c1) and np.all((shadows >= 0) & (shadows <= nf)),
                 "invalid native face ownership or shadow IDs")
        cells = _zones(m["cells/zoneTopology"], nc, ())
        faces = _zones(m["faces/zoneTopology"], nf, ("zoneType", "shadowZoneId"))
        threads = {}
        for block in re.split(r"(?=\(39\s+\()", _text(f["settings/Thread Variables"])):
            match = re.match(r'\(39\s+\((\d+)\s+([^\s()]+)\s+"?([^\s()"]+)"?', block)
            if match:
                zid = int(match[1])
                _require(zid not in threads, "ambiguous native thread")
                threads[zid] = (match[2], match[3], block)
        energy = None
        if origin == "ANSYS_FLUENT":
            config = [line for line in _text(f["settings/Rampant Variables"]).splitlines()
                      if line.startswith("(case-config ")]
            _require(len(config) == 1 and config[0].endswith("))"), "incomplete saved case configuration")
            setting = re.findall(r"\(rf-energy\?\s+\.\s+(#[tf])\)", config[0])
            _require(len(setting) == 1, "ambiguous or missing case-config energy equation setting")
            energy = setting == ["#t"]
    return _Topology(xyz, c0, c1, counts, vertices, kinds), cells, faces, shadows, threads, origin, energy


def _source(manifest):
    import gmsh
    meta = {"reader_code_sha256": _sha(__file__)}
    path, plan = benchmark._verify_provenance(manifest, meta)
    _require(gmsh.__version__ == benchmark.GMSH_VERSION and not gmsh.isInitialized(), "expected fresh Gmsh 4.15.2")
    gmsh.initialize([], readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("General.NumThreads", 1)
        gmsh.open(str(path))
        nodes = benchmark._read_nodes(gmsh)
        cells = benchmark._read_volumes(gmsh, nodes, plan)
        groups, boundaries, surface_keys = benchmark._read_surfaces(gmsh, nodes)
        benchmark._native_periodic(gmsh, nodes, groups, boundaries, plan)
        benchmark._check_topology(cells, boundaries, surface_keys, plan)
        volumes = gmsh.model.mesh.getElementQualities([c["id"] for c in cells], "volume")
        _require(len(volumes) == len(cells) and all(np.isfinite(v) and v > 0 for v in volumes),
                 "missing or nonpositive Gmsh cell volumes")
        domain_volumes = defaultdict(list)
        for c, v in zip(cells, volumes):
            domain_volumes[c["domain"]].append(float(v))
    finally:
        gmsh.finalize()
    return path, meta, plan, nodes, cells, boundaries, {k: fsum(v) for k, v in domain_volumes.items()}


def _cycle(ring):
    start = ring.index(min(ring))
    return ring[start:] + ring[:start]


def _binding(t, cz, fz, threads, plan, orig_nodes, orig_cells, volumes):
    src = {point: tag for tag, point in orig_nodes.items()}
    _require(len(src) == len(orig_nodes), "coincident source node coordinates")
    node_ids = [src.get(tuple(p)) for p in t.xyz.tolist()]
    _require(None not in node_ids and set(node_ids) == set(orig_nodes), "node coordinates differ from SI source")
    # Solver can split a CHT interface into two sets of coincident shadow
    # nodes. Every duplicate must lie on one explicitly paired wall, have
    # exactly one owner region per native copy, and have the two distinct
    # region labels required by that interface. Reject other duplicates.
    groups = defaultdict(list)
    for i, n in enumerate(node_ids):
        groups[n].append(i)
    duplicates = {k:v for k,v in groups.items() if len(v)>1}
    if duplicates:
        region_ids = {i+1:k for k,z in cz.items() for i in _ids(z)}
        vertex_domains = defaultdict(set)
        duplicated = {i for copies in duplicates.values() for i in copies}
        for i in range(len(t.c0)):
            touched = duplicated.intersection(t.ring(i))
            if touched:
                regions = {region_ids[int(t.c0[i])]}
                if t.c1[i]:
                    regions.add(region_ids[int(t.c1[i])])
                for j in touched:
                    vertex_domains[j].update(regions)
        local = defaultdict(set)
        by_id = {z["id"]:z for z in fz.values()}
        for name,spec in plan["interfaces"].items():
            wall = fz[name]
            if not wall["shadowZoneId"]:
                continue
            for z in (wall, by_id[wall["shadowZoneId"]]):
                for face in _ids(z):
                    for j in duplicated.intersection(t.ring(face)):
                        local[j].add(name)
        for copies in duplicates.values():
            zones = set.intersection(*(local[i] for i in copies))
            _require(len(copies) == 2 and len(zones) == 1 and all(len(vertex_domains[i]) == 1 for i in copies),
                     "unexpected duplicate native node not confined to both sides of a CHT wall")
            iface = plan["interfaces"][zones.pop()]
            _require(set.union(*(vertex_domains[i] for i in copies)) == {iface["left_domain"],iface["right_domain"]},
                     "duplicate interface node copies lack distinct fluid and solid owners")
    # Use native coordinates and oriented face rings for all observations below.
    nodes = dict(zip(node_ids, map(tuple, t.xyz.tolist())))
    rings = [tuple(node_ids[int(i)] for i in t.ring(f)) for f in range(len(t.c0))]
    src_cells = {tuple(sorted(c["node_ids"])): c for c in orig_cells}
    _require(len(src_cells) == len(orig_cells) == len(t.kinds), "cell census differs")
    kinds = {d["name"]: d["kind"] for d in plan["domains"]}
    _require(set(cz) == set(kinds), "native cell zone names differ")
    cells, domains = [], {}
    for domain, z in cz.items():
        _require(threads[z["id"]][:2] == (kinds[domain], domain), "native cell thread kind/name differs")
        calculated = []
        for i in _ids(z):
            cell = i+1
            shell = t.shell(cell)
            outward = [rings[f][::-1] if t.c0[f] == cell else rings[f] for f in shell]
            vertices = tuple(sorted({n for ring in outward for n in ring}))
            item = src_cells.pop(vertices, None)
            _require(item is not None and item["domain"] == domain, "native cell geometry/domain mismatch")
            # Recover canonical hexahedron order from two native opposite caps
            # and their side edges, independently of the source orientation.
            base = outward[0][::-1]
            top = next((r for r in outward if set(r).isdisjoint(base)), ())
            edges = {frozenset((a,b)) for ring in outward for a,b in zip(ring,ring[1:]+ring[:1])}
            column = [[n for n in top if frozenset((b,n)) in edges] for b in base]
            _require(len(outward) == 6 and len(vertices) == 8 and all(len(s) == 1 for s in column),
                     "invalid native hexahedron shell")
            ordered = base + tuple(s[0] for s in column)
            expected = sorted(_cycle(tuple(item["node_ids"][j] for j in face)) for face in _FACES["hex8"])
            native_cycles = sorted(map(_cycle, outward))
            _require(native_cycles == expected == sorted(_cycle(tuple(ordered[j] for j in face))
                     for face in _FACES["hex8"]), "native cell face orientation changed")
            cells.append({"id": cell, "type": "hex8", "domain": domain, "region": kinds[domain],
                          "role": item["role"], "node_ids": ordered})
            # Signed surface integral, translated to the cell's vertex mean.
            corner = np.asarray([nodes[n] for n in vertices]).mean(axis=0)
            pts = np.asarray([[nodes[n] for n in ring] for ring in outward]) - corner
            areas = np.cross(pts, np.roll(pts, -1, axis=1)).sum(axis=1)
            v = float(np.sum(pts.mean(axis=1)*areas)/6)
            _require(v > 0., "nonpositive native signed volume")
            calculated.append(v)
        total = fsum(calculated)
        _require(isclose(total, volumes[domain], rel_tol=1e-12, abs_tol=0.), "native domain volume changed")
        domains[domain] = {"kind": kinds[domain], "zone_id": z["id"], "cell_count": len(calculated),
                           "source_volume_m3": volumes[domain], "native_volume_m3": total,
                           "volume_relative_error": abs(total/volumes[domain]-1), "min_cell_volume_m3": min(calculated)}
    _require(not src_cells, "some source cells are absent")
    return nodes, cells, rings, domains


def _check_surfaces(t, faces, shadow, threads, origin, nodes, cells, rings, domains, boundaries, plan):
    domain_by_cell = {c["id"]: c["domain"] for c in cells}
    by_id = {z["id"]: z for z in faces.values()}
    consumed, assigned, interfaces, periodic = set(), {}, {}, {}
    native_groups = defaultdict(dict)

    def claim(z, name, domain, types, wanted, *, paired=False):
        _require(z["id"] not in consumed and z["zoneType"] in types
                 and bool(z["shadowZoneId"]) == paired, "unexpected native face zone type or reuse")
        consumed.add(z["id"])
        ids = list(_ids(z))
        actual = {tuple(sorted(rings[i])): rings[i] for i in ids}
        _require(len(actual) == len(ids) and actual.keys() == wanted and all(
            t.c1[i] == 0 and domain_by_cell[int(t.c0[i])] == domain and bool(shadow[i]) == paired for i in ids),
            "native zone membership, owner domain, or shadow census differs: " + name)
        assigned[z["name"]] = {"source_group": name, "owner_domain": domain, "faces": len(ids), "type": z["zoneType"]}
        return actual

    def get_pair(z):
        mate = by_id.get(z["shadowZoneId"])
        _require(mate is not None and mate != z and mate["shadowZoneId"] == z["id"],
                 "missing reciprocal zone shadow")
        left, right = set(_ids(z)), set(_ids(mate))
        _require({int(shadow[i])-1 for i in left} == right and all(
            int(shadow[int(shadow[i])-1]) == i+1 for i in left), "native face shadows do not form a bijection")
        return mate

    for name, interface in plan["interfaces"].items():
        wall = faces[name]
        pair = {interface["left_domain"], interface["right_domain"]}
        fluid = next(d for d in pair if domains[d]["kind"] == "fluid")
        solid = next(d for d in pair if domains[d]["kind"] == "solid")
        if origin == "ANSYS_FLUENT_MESHING" and not wall["shadowZoneId"]:
            # Meshing sews the two case walls into a single two-owner wall
            # before writing a mesh-only file. Both incidences must survive.
            ids = list(_ids(wall))
            actual = {tuple(sorted(rings[i])): rings[i] for i in ids}
            _require(wall["zoneType"] == 3 and len(actual) == len(ids)
                     and actual.keys() == boundaries[name].keys()
                     and all(t.c1[i] and not shadow[i] and
                             {domain_by_cell[int(t.c0[i])], domain_by_cell[int(t.c1[i])]} == pair for i in ids),
                     "sewn interface does not conserve the two incident regions")
            native_groups[name] = actual
            consumed.add(wall["id"])
            assigned[name] = {"source_group": name, "owner_domains": sorted(pair), "faces": len(ids), "type": 3}
            interfaces[name] = {"wall": name, "shadow": None, "paired_faces": len(ids),
                                "fluid_domain": fluid, "solid_domain": solid, "encoding": "two_owner_wall",
                                "thermal_condition": "mesh_topology_only"}
            continue
        mate = get_pair(wall)
        first = domain_by_cell[int(t.c0[wall["minId"]-1])]
        _require(first in pair, "interface incident domain mismatch")
        other = next(d for d in pair if d != first)
        for z, domain in ((wall, first), (mate, other)):
            actual = claim(z, name, domain, {3}, boundaries[name].keys(), paired=True)
            if domain == fluid:
                native_groups[name] = actual
            if origin == "ANSYS_FLUENT":
                kind, label, block = threads[z["id"]]
                _require((kind, label) == ("wall", z["name"]) and
                         re.findall(r"\(thermal-bc\s+\.\s+(\d+)\)", block) == ["3"],
                         "native case does not establish coupled thermal wall")
        _require(all(_cycle(rings[i]) == _cycle(rings[int(shadow[i])-1][::-1]) for i in _ids(wall)),
                 "coupled face pair differs in vertices or orientation")
        interfaces[name] = {"wall": wall["name"], "shadow": mate["name"], "paired_faces": len(_ids(wall)),
                            "fluid_domain": fluid, "solid_domain": solid, "reciprocal_face_ids_verified": True,
                            "thermal_condition": "coupled" if origin == "ANSYS_FLUENT" else "mesh_topology_only"}
    for name, p in plan["periodic_pairs"].items():
        src, tgt, domain = p["source_boundary"], p["target_boundary"], p["domain"]
        z = faces.get(src)
        _require(z is not None, "missing named periodic source")
        one_way = origin == "ANSYS_FLUENT_MESHING" and z["shadowZoneId"] and not by_id[z["shadowZoneId"]]["shadowZoneId"]
        if one_way:
            mate = by_id[z["shadowZoneId"]]
            left, right = set(_ids(z)), set(_ids(mate))
            _require(z["zoneType"] == 12 and mate["zoneType"] == 8
                     and {int(shadow[i])-1 for i in left} == right and len(left) == len(right)
                     and not any(shadow[i] for i in right), "invalid one-way native periodic bijection")
        else:
            mate = get_pair(z)
        _require({z["zoneType"], mate["zoneType"]} == {8,12}, "expected periodic and periodic-shadow face types")
        native_groups[src] = claim(z, src, domain, {8,12}, boundaries[src].keys(), paired=True)
        native_groups[tgt] = claim(mate, tgt, domain, {8,12}, boundaries[tgt].keys(), paired=not one_way)
        tr = p["transform"]
        _require(tr["kind"] == "translation", "expected a translational pair")
        if origin == "ANSYS_FLUENT":
            primary = z if z["zoneType"] == 12 else mate
            kind, label, block = threads[primary["id"]]
            _require((kind,label) == ("periodic", primary["name"]) and re.findall(
                r"\(angular\?\s+\.\s+(#[tf])\)", block) == ["#f"], "native periodicity is not translational")
        delta = tr["vector_m"]
        errors = []
        for i in _ids(z):
            a = [tuple(x+d for x,d in zip(nodes[n],delta)) for n in rings[i]]
            b = [nodes[n] for n in rings[int(shadow[i])-1][::-1]]
            # In V221 the paired rings are indexed, including their
            # starting vertices. A cyclic search would accept the wrong
            # correspondence even when native mesh/check fails.
            errors.append(max(dist(u,v) for u,v in zip(a,b)))
        _require(max(errors) <= p["tolerance_m"], "periodic shadow face fails translation/orientation")
        periodic[name] = {"native_source": z["name"], "native_target": mate["name"],
                          "contract_source": src, "contract_target": tgt, "domain": domain,
                          "vector_m": delta, "paired_faces": len(errors), "max_vertex_error_m": max(errors),
                          "indexed_reversed_cycles_verified": True, "reciprocal_face_ids_verified": not one_way,
                          "pair_table": "one_way_bijection" if one_way else "reciprocal_bijection"}
    for name,p in plan["ports"].items():
        native_groups[name] = claim(faces[name], name, p["domain"], {
            "inlet": {10}, "pressure_outlet": {5}, "outlet": {5}, "symmetry": {7}
        }[p["role"]], boundaries[name].keys())
    interface_keys = set().union(*(boundaries[n] for n in plan["interfaces"]))
    for name, group in plan["boundary_layers"].items():
        expected = boundaries[name].keys()
        remaining = expected - interface_keys
        if remaining:
            native_groups[name].update(claim(faces[name], name, group["domain"], {3}, remaining))
        for n,r in interfaces.items():
            if r["fluid_domain"] == group["domain"]:
                native_groups[name].update({k: v for k,v in native_groups[n].items() if k in expected})
        _require(native_groups[name].keys() == expected, "incomplete native target-wall census")
    for name, group in boundaries.items():
        if name.startswith("exterior:"):
            domain = name.split(":",1)[1]
            candidates = [z for z in faces.values() if z["zoneType"] == 3 and z["id"] not in consumed
                          and {tuple(sorted(rings[i])) for i in _ids(z)} == group.keys()]
            _require(len(candidates) == 1, "unknown solid exterior native zone")
            claim(candidates[0], name, domain, {3}, group.keys())
    for z in faces.values():
        if z["id"] not in consumed:
            _require(z["zoneType"] == 2 and not z["shadowZoneId"] and
                     all(t.c1[i] and not shadow[i] and domain_by_cell[int(t.c0[i])] ==
                         domain_by_cell[int(t.c1[i])] for i in _ids(z)), "unexplained or cross-domain native zone")
            owners = {domain_by_cell[int(t.c0[i])] for i in _ids(z)}
            _require(len(owners) == 1 and z["name"] == "interior-"+next(iter(owners)),
                     "interior zone name disagrees with its unique domain")
    return interfaces, periodic, assigned, native_groups


def inspect_hdf(hdf_path, producer_manifest_path, *, expected_hdf_sha256):
    path, manifest = Path(hdf_path), Path(producer_manifest_path)
    _require(_sha(path) == expected_hdf_sha256, "native HDF5 hash mismatch")
    src, meta, plan, orig_nodes, orig_cells, boundaries, volumes = _source(manifest)
    t, cz, fz, shadow, threads, origin, energy = _read(path)
    if origin == "ANSYS_FLUENT" and plan["interfaces"]:
        _require(energy is True, "energy equation is disabled in the CHT case")
    nodes, cells, rings, domains = _binding(t, cz, fz, threads, plan, orig_nodes, orig_cells, volumes)
    pairs, periodic, assigned, groups = _check_surfaces(t, fz, shadow, threads, origin, nodes, cells,
                                                        rings, domains, boundaries, plan)
    wall_layers = benchmark._wall_groups(nodes, cells, groups, plan)
    # Report the fluid-side wall stacks on each CHT interface explicitly,
    # even though they have already contributed to their fluid's wall census.
    interface_groups, interface_contracts = {}, {}
    for name, pair in pairs.items():
        for group, spec in plan["boundary_layers"].items():
            if spec["domain"] == pair["fluid_domain"]:
                subset = {k:v for k,v in groups[name].items() if k in groups[group]}
                if subset:
                    key = name + "/" + group
                    interface_groups[key], interface_contracts[key] = subset, spec
        _require(sum(len(v) for k,v in interface_groups.items() if k.startswith(name+"/"))
                 == pair["paired_faces"], "interface fluid-side layer coverage incomplete")
    interface_layers = benchmark._wall_groups(nodes, cells, interface_groups, {"boundary_layers": interface_contracts})
    _require(_sha(path) == expected_hdf_sha256 and _sha(src) == meta["saved_sha256"],
             "input changed during native audit")
    return {"schema": "am12-cht-hdf-inspection/v1",
            "status": "pass" if all(x["status"] == "pass" for x in [*wall_layers.values(), *interface_layers.values()]) else "fail",
            "source_sha256": meta["saved_sha256"], "hdf_sha256": expected_hdf_sha256,
            "native_writer": origin, "case_energy_equation_enabled": energy, "node_count": len(t.xyz), "source_node_count": len(orig_nodes), "distinct_SI_coordinates": len(nodes),
            "coincident_CHT_shadow_copies": len(t.xyz)-len(nodes), "maximum_coordinate_delta_m": 0.,
            "cell_count": len(cells), "domains": domains, "native_face_count": len(rings),
            "global_volume_m3": fsum(d["native_volume_m3"] for d in domains.values()),
            "source_global_volume_m3": fsum(volumes.values()), "volume_relative_tolerance": 1e-12,
            "interfaces": pairs, "periodic_pairs": periodic, "boundary_zones": assigned,
            "wall_layers": wall_layers, "interface_fluid_side_layers": interface_layers}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("hdf", type=Path)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--expected-sha256", required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    result = inspect_hdf(args.hdf, args.manifest, expected_hdf_sha256=args.expected_sha256)
    with args.out.open("x", encoding="utf8") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
    return int(result["status"] != "pass")


if __name__ == "__main__":
    raise SystemExit(main())
