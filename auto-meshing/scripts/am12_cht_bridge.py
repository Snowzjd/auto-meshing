"""Bridge hash-bound SI Gmsh MSH 4.1 to Fluent ASCII conjugate heat transfer.

The neutral face cycles point from c0 to c1 (outward on external faces).
Fluent's legacy ASCII reader uses the opposite node winding. Cell zone
sections group the source elements by domain without moving any coordinates.
"""

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
import json
from math import fsum, isclose, isfinite
from pathlib import Path
import re

from am08_benchmark_inspector import _node_bijection
from am08_cad_contract import normalize_periodic_pair, plan_cad_job
from am08_multidomain_inspector import inspect_multidomain
from am11_gmsh_to_fluent import (
    CELL_FORMAT, CELL_LIMIT, Cell, Face, _FACES, _SHA256, _blocks, _center,
    _close_section, _cycle, _face_volume, _hex_line, _numbering, _positive_id,
    _require, _section, _sha256,
)


_NAME = re.compile(r"[A-Za-z_][A-Za-z0-9_.:-]*")
_BOUNDARY_TYPES = {
    "inlet": (10, "velocity-inlet"),
    "outlet": (5, "pressure-outlet"),
    "pressure_outlet": (5, "pressure-outlet"),
    "symmetry": (7, "symmetry"),
}
_WALL = (3, "wall")
_PERIODIC = (12, "periodic")
_SHADOW = (8, "periodic-shadow")


@dataclass(frozen=True, slots=True)
class BridgeMesh:
    nodes: dict
    cells: dict
    domains: dict
    cell_domains: dict
    cell_roles: dict
    faces: dict
    face_types: dict
    interfaces: dict
    periodic: dict
    volumes_m3: dict
    gmsh_volumes_m3: dict | None = None


def _name(value):
    _require(isinstance(value, str) and _NAME.fullmatch(value), f"Invalid Fluent zone name {value!r}")
    return value


def _domain_kinds(declarations):
    rows = {}
    for entry in declarations:
        name = _name(entry["name"])
        kind = entry["kind"]
        _require(kind in ("fluid", "solid") and name not in rows, "Invalid or duplicate domain")
        rows[name] = kind
    _require("fluid" in rows.values(), "At least one fluid domain is required")
    return rows


def _declared_interfaces(declarations, domains):
    rows = {}
    for name, row in declarations.items():
        left, right = row["left_domain"], row["right_domain"]
        _name(name)
        _require(left in domains and right in domains and left != right,
                 "An interface needs two distinct declared domains")
        _require({domains[left], domains[right]} == {"fluid", "solid"}
                 and row.get("conformal") is True, "Only conformal fluid-solid interfaces are supported")
        fluid, solid = (left, right) if domains[left] == "fluid" else (right, left)
        rows[name] = {"fluid_domain": fluid, "solid_domain": solid}
    return rows


def _source_topology(nodes, rows, domains):
    _require(nodes and 0 < len(rows) < CELL_LIMIT, "Empty mesh or exclusive cell limit reached")
    xyz = {}
    for tag, point in nodes.items():
        _require(_positive_id(tag) and len(point) == 3, "Invalid node ID or dimension")
        p = tuple(map(float, point))
        _require(all(isfinite(value) for value in p), "Nonfinite SI coordinate")
        xyz[tag] = p
    cells, cell_domains, cell_roles, incidents, volumes = {}, {}, {}, {}, defaultdict(list)
    used = set()
    for row in rows:
        tag, family, domain = (row[name] for name in ("id", "type", "domain"))
        _require(_positive_id(tag) and tag not in cells and family in CELL_FORMAT and domain in domains,
                 f"Invalid/duplicate cell or undeclared domain: {tag!r}")
        vertices = tuple(row["node_ids"])
        _require(len(vertices) == len(set(vertices)) == CELL_FORMAT[family][0]
                 and all(_positive_id(v) and v in xyz for v in vertices), f"Invalid node incidence for cell {tag}")
        used.update(vertices)
        cells[tag] = Cell(family, vertices)
        cell_domains[tag] = domain
        role = row.get("role", "solid" if domains[domain] == "solid" else "core")
        _require(role in (("solid",) if domains[domain] == "solid" else ("layer", "core")), "Invalid domain role")
        cell_roles[tag] = role
        center = _center([xyz[v] for v in vertices])
        contributions = []
        for pattern in _FACES[family]:
            ring = _cycle(tuple(vertices[i] for i in pattern))
            try:
                contributions.append(_face_volume(ring, xyz, center))
            except ValueError as exc:
                raise ValueError(f"Cell {tag}: {exc}") from exc
            key = tuple(sorted(ring))
            prior = incidents.get(key)
            if prior is None:
                incidents[key] = Face(ring, tag, 0)
                continue
            _require(not prior.c1, "Nonmanifold face")
            _require(prior.nodes == _cycle(ring[::-1]), "Opposite owner winding is required")
            incidents[key] = Face(prior.nodes, prior.c0, tag)
        volumes[domain].append(fsum(contributions))
    _require(used == set(xyz), "Unreferenced source nodes")
    _require(set(volumes) == set(domains), "A declared domain has no cells")
    return xyz, cells, cell_domains, cell_roles, incidents, {name: fsum(terms) for name, terms in volumes.items()}


def _group_topology(boundary_faces, incident, cell_domains, domains, interfaces, ports, pairs,
                    wall_domains, normalize_winding):
    groups = defaultdict(list)
    memberships = defaultdict(list)
    listed = {}
    for name, raw in boundary_faces.items():
        _name(name)
        listed[name] = []
        for ring in (raw.values() if isinstance(raw, dict) else raw):
            ring = tuple(ring)
            key = tuple(sorted(ring))
            actual = incident.get(key)
            _require(actual is not None, f"{name} contains a face outside the volume mesh")
            cycle = _cycle(ring)
            _require(cycle in (actual.nodes, _cycle(actual.nodes[::-1])),
                     f"{name} contains an invalid face winding")
            _require(name not in memberships[key], f"{name} contains a duplicate face")
            memberships[key].append(name)
            listed[name].append(cycle)
        _require(bool(listed[name]), f"Empty boundary group {name}")

    declared = set(interfaces) | set(ports)
    for row in pairs.values():
        for side in ("source_boundary", "target_boundary"):
            name = _name(row[side])
            _require(name not in declared, f"Duplicate named boundary role {name}")
            declared.add(name)
    _require(declared <= set(listed), "Missing named interface, port or periodic boundary")
    _require(not declared.intersection(wall_domains), "A layer wall name has multiple assigned roles")
    lookup = {name: {tuple(sorted(cycle)): cycle for cycle in rings} for name, rings in listed.items()}
    for key, face in incident.items():
        names = memberships.get(key, [])
        c0, c1 = face.c0, face.c1
        d0, d1 = cell_domains[c0], cell_domains.get(c1)
        if c1 and d0 == d1:
            _require(not names, "A named face cannot be internal to the same domain")
            groups["interior-" + d0].append(face)
            continue
        if c1:
            active = [name for name in names if name in interfaces]
            _require(len(active) == 1, "An inter-domain face needs exactly one declared interface")
            name = active[0]
            declaration = interfaces[name]
            fluid, solid = declaration["fluid_domain"], declaration["solid_domain"]
            _require({d0, d1} == {fluid, solid}, f"Invalid interface owners for {name}")
            _require(all(alias == name or wall_domains.get(alias) == fluid for alias in names),
                     "Invalid extra physical label on a coupled interface")
            if d0 != fluid:
                face = Face(_cycle(face.nodes[::-1]), c1, c0)
            _require(normalize_winding or lookup[name][key] == face.nodes,
                     f"Reversed surface winding on interface {name}")
            groups[name].append(face)
            continue
        _require(len(names) == 1, "An exterior face needs exactly one boundary label")
        name = names[0]
        _require(name not in interfaces, "A declared interface is missing its second owner")
        _require(name not in wall_domains or wall_domains[name] == d0, f"Layer wall {name} belongs to another domain")
        if name in ports:
            _require(ports[name]["domain"] == d0 and domains[d0] == "fluid",
                     f"Port {name} belongs to the wrong domain")
        groups[name].append(face)
    _require(not set(listed).difference(groups).difference(wall_domains),
             "Unassigned physical boundary")
    for name, group in groups.items():
        _require(len({cell_domains[face.c0] for face in group}) == 1,
                 f"Fluent face zone {name} spans more than one primary cell domain")
    return {name: tuple(faces) for name, faces in sorted(groups.items())}, listed


def _pair_faces(nodes, groups, pairs):
    matches = {}
    for name, pair in pairs.items():
        source, target = pair["source_boundary"], pair["target_boundary"]
        source_faces, target_faces = groups[source], groups[target]
        target_by_nodes = {tuple(sorted(face.nodes)): face for face in target_faces}
        mapping, err = _node_bijection(
            nodes, {v for face in source_faces for v in face.nodes}, {v for face in target_faces for v in face.nodes},
            pair["transform"], pair["tolerance_m"],
        )
        face_keys = []
        for face in source_faces:
            mapped = tuple(mapping[tag] for tag in face.nodes)
            target_key = tuple(sorted(mapped))
            mate = target_by_nodes.pop(target_key, None)
            _require(mate is not None and mate.nodes == _cycle(mapped[::-1]),
                     f"Periodic faces lack an opposite-winding bijection in {name}")
            face_keys.append((tuple(sorted(face.nodes)), target_key))
        _require(not target_by_nodes, f"Unmatched periodic shadow faces in {name}")
        matches[name] = {**pair, "face_keys": tuple(face_keys), "point_map": mapping, "max_node_error_m": err}
    return matches


def build_mesh(nodes, cells, boundary_faces, *, domains, interfaces=None, periodic_pairs=None,
               ports=None, wall_domains=None, native_periodic=True, normalize_surface_winding=False):
    """Derive every owner pair from first-order cell shells, and check all labels."""
    kinds = _domain_kinds(domains)
    interfaces = interfaces or {}
    ports = ports or {}
    declarations = _declared_interfaces(interfaces, kinds)
    walls = {"walls_" + name: name for name, kind in kinds.items() if kind == "fluid"}
    for name, domain in (wall_domains or {}).items():
        _name(name)
        _require(kinds.get(domain) == "fluid", f"Layer wall {name} needs a declared fluid domain")
        walls[name] = domain
    pairs = {}
    for name, raw in (periodic_pairs or {}).items():
        _name(name)
        pair = normalize_periodic_pair(raw, name, kinds)
        _require(pair["transform"]["kind"] == "translation", "Only translational periodicity is supported")
        pairs[name] = pair
    _require(not set(interfaces).intersection(ports), "Overlapping interface and port names")
    for name, port in ports.items():
        _require(port["role"] in _BOUNDARY_TYPES, f"Unsupported boundary port type in {name}")
    xyz, parsed, owners, roles, incidents, volumes = _source_topology(nodes, cells, kinds)
    faces, listed = _group_topology(boundary_faces, incidents, owners, kinds, declarations, ports, pairs, walls,
                                    normalize_surface_winding)
    if declarations or pairs:
        evidence = inspect_multidomain(xyz, cells, domains, listed, interfaces, pairs)
        failures = [(name, result["issues"][:2]) for group in ("interfaces", "periodic_pairs")
                    for name, result in evidence[group].items() if result["status"] != "pass"]
        _require(evidence["status"] == "pass", f"Independent multidomain topology failed: {failures}")
    periodic = _pair_faces(xyz, faces, pairs)
    internal = {"interior-" + name for name in kinds}
    _require(not internal.intersection(listed), "Physical labels collide with reserved interior names")
    _require(not set(kinds).intersection(faces), "Cell and face zone names must be distinct")
    native_names = set(kinds) | set(faces)
    _require(len({name.casefold() for name in native_names}) == len(native_names),
             "Fluent zone names must also be distinct ignoring case")
    auto_shadow = [name + "-shadow" for name in declarations]
    if native_periodic:
        for pair in periodic.values():
            name = pair["source_boundary"] + "-shadow"
            if name != pair["target_boundary"]:
                auto_shadow.append(name)
    checked_shadows = {name.casefold() for name in auto_shadow}
    _require(len(checked_shadows) == len(auto_shadow)
             and not checked_shadows.intersection(name.casefold() for name in native_names),
             "A named zone collides with an automatically generated Fluent shadow")
    types = {name: ((2, "interior") if name in internal else _WALL) for name in faces}
    for name, port in ports.items():
        types[name] = _BOUNDARY_TYPES[port["role"]]
    if native_periodic:
        for pair in periodic.values():
            types[pair["source_boundary"]], types[pair["target_boundary"]] = _PERIODIC, _SHADOW
    return BridgeMesh(xyz, parsed, kinds, owners, roles, faces, types, declarations, periodic, volumes)


def read_gmsh(path, plan, *, expected_sha256, native_periodic=True):
    """Read SI MSH 4.1 without welding nodes or changing source cells."""
    path = Path(path)
    _require(isinstance(expected_sha256, str) and _SHA256.fullmatch(expected_sha256), "Expected a source SHA-256")
    digest = _sha256(path)
    _require(digest == expected_sha256.lower(), "Gmsh source SHA-256 mismatch")
    with path.open("rb") as stream:
        _require(stream.readline(40).strip() == b"$MeshFormat"
                 and stream.readline(40).split() in ([b"4.1", b"0", b"8"], [b"4.1", b"1", b"8"]),
                 "Expected double-precision Gmsh MSH 4.1")
    _require(plan.get("status", "planned") == "planned", "The CAD plan was not accepted")
    _require(plan.get("geometry", {}).get("source_unit", "m") == "m", "Fluent bridge requires SI coordinates")
    import gmsh

    _require(not gmsh.isInitialized(), "A new Gmsh session is required")
    gmsh.initialize([], readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("General.NumThreads", 1)
        try:
            gmsh.open(str(path.resolve()))
        except Exception as exc:  # Gmsh's generated API raises plain Exception.
            raise ValueError(f"Gmsh could not open the source mesh: {exc}") from exc
        kinds = _domain_kinds(plan["domains"])
        entities, boundaries, seen_names = {}, {}, set()
        for dim, tag in gmsh.model.getPhysicalGroups():
            name = gmsh.model.getPhysicalName(dim, tag)
            _require((dim, name) not in seen_names, "Duplicate physical group")
            seen_names.add((dim, name))
            tags = tuple(map(int, gmsh.model.getEntitiesForPhysicalGroup(dim, tag)))
            if dim == 3:
                parts = name.split(":")
                if len(parts) == 3 and parts[0] == "volume":
                    _, domain, role = parts
                else:
                    domain = name
                    role = "solid" if kinds.get(domain) == "solid" else "core"
                _require(domain in kinds, f"Undeclared volume group {name}")
                for entity in tags:
                    _require(entity not in entities, "Volume entity belongs to multiple domain groups")
                    entities[entity] = (domain, role)
            elif dim == 2:
                boundaries[name] = [ring for entity in tags for _, _, ring in _blocks(gmsh, 2, entity)]
        _require(set(entities) == {int(tag) for _, tag in gmsh.model.getEntities(3)}, "Unassigned volume entity")
        tags, values, _ = gmsh.model.mesh.getNodes()
        _require(len(values) == len(tags) * 3, "Invalid Gmsh node coordinates")
        nodes = {int(n): tuple(map(float, values[i*3:i*3+3])) for i, n in enumerate(tags)}
        _require(len(nodes) == len(tags), "Duplicate Gmsh node ID")
        cells = [{"id": n, "type": kind, "node_ids": ring, "domain": domain, "role": role}
                 for entity, (domain, role) in entities.items() for n, kind, ring in _blocks(gmsh, 3, entity)]
        # A physical surface's discrete orientation is independent of the two
        # volume-owner cycles. Validate its cyclic order and normalize the sign.
        mesh = build_mesh(nodes, cells, boundaries, domains=plan["domains"], interfaces=plan.get("interfaces"),
                          periodic_pairs=plan.get("periodic_pairs"), ports=plan.get("ports"),
                          wall_domains={name: group["domain"] for name, group in plan.get("boundary_layers", {}).items()},
                          native_periodic=native_periodic, normalize_surface_winding=True)
        integrated = defaultdict(list)
        measured = gmsh.model.mesh.getElementQualities([row["id"] for row in cells], "volume")
        _require(len(measured) == len(cells), "Incomplete native Gmsh volume census")
        for row, volume in zip(cells, measured):
            _require(isfinite(volume) and volume > 0, "Invalid native Gmsh volume")
            integrated[row["domain"]].append(volume)
        integrated = {name: fsum(values) for name, values in integrated.items()}
        _require(all(isclose(volume, integrated[name], rel_tol=1e-10)
                     for name, volume in mesh.volumes_m3.items()), "Gmsh and shell domain volumes disagree")
    finally:
        gmsh.finalize()
    _require(_sha256(path) == digest, "Source changed during Gmsh read")
    return BridgeMesh(mesh.nodes, mesh.cells, mesh.domains, mesh.cell_domains, mesh.cell_roles, mesh.faces,
                      mesh.face_types, mesh.interfaces, mesh.periodic, mesh.volumes_m3, integrated)


def _layout(mesh):
    cell_ids = {}
    zone_cells = {}
    domain_zones = {}
    by_domain = defaultdict(list)
    for tag, owner in mesh.cell_domains.items():
        by_domain[owner].append(tag)
    for zone_id, (name, kind) in enumerate(mesh.domains.items(), 2):
        tags = sorted(by_domain[name])
        first = len(cell_ids) + 1
        cell_ids.update((tag, i) for i, tag in enumerate(tags, first))
        domain_zones[name] = {"zone_id": zone_id, "kind": kind, "cell_count": len(tags),
                              "first_cell": first, "last_cell": len(cell_ids)}
        zone_cells[name] = tags
    first = 1
    face_zones, face_ids = {}, {}
    for zone_id, (name, faces) in enumerate(mesh.faces.items(), 2 + len(mesh.domains)):
        last = first + len(faces) - 1
        face_zones[name] = {"zone_id": zone_id, "type": mesh.face_types[name][1], "face_count": len(faces),
                            "first_face": first, "last_face": last}
        face_ids.update((tuple(sorted(face.nodes)), i) for i, face in enumerate(faces, first))
        first = last + 1
    return cell_ids, zone_cells, domain_zones, face_zones, face_ids


def _periodic_layout(mesh, face_zones, face_ids):
    entries = {}
    first = 1
    for label, pair in mesh.periodic.items():
        source, target = pair["source_boundary"], pair["target_boundary"]
        native = mesh.face_types[source] == _PERIODIC
        matches = [(face_ids[a], face_ids[b]) for a, b in pair["face_keys"]]
        count = len(matches)
        headers = (first, first + count - 1, face_zones[source]["zone_id"], face_zones[target]["zone_id"])
        entries[label] = (native, headers, matches)
        if native:
            first += count
    return entries


def _native_shadow_rings(mesh):
    """Anchor shadow face cycles to Fluent's reversed source vertex order."""
    anchored = {}
    for pair in mesh.periodic.values():
        source = pair["source_boundary"]
        if mesh.face_types[source] != _PERIODIC:
            continue
        source_cycles = {tuple(sorted(face.nodes)): face.nodes for face in mesh.faces[source]}
        for source_key, target_key in pair["face_keys"]:
            mapped = tuple(pair["point_map"][tag] for tag in source_cycles[source_key])
            # The source is written winding inward. Mapping its on-disk
            # order, then reversing, gives the shadow's on-disk order.
            anchored[target_key] = mapped[::-1]
    return anchored


def write_fluent_ascii(path, mesh):
    """Persist the native two-owner walls and optional periodic shadow sections."""
    node_ids = _numbering(mesh.nodes)
    cell_ids, zone_cells, domains, zones, face_ids = _layout(mesh)
    anchored = _native_shadow_rings(mesh)
    n, c, f = len(node_ids), len(cell_ids), len(face_ids)
    with Path(path).open("x", encoding="ascii", newline="\n") as stream:
        stream.write('(0 "Gmsh MSH 4.1 CHT bridge, SI coordinates")\n(2 3)\n')
        stream.write(f"(10 (0 1 {n:x} 0 3))\n(10 (1 1 {n:x} 1 3)(\n")
        for tag in node_ids:
            stream.write(" ".join(format(value, ".17g") for value in mesh.nodes[tag]) + "\n")
        stream.write(f"))\n(12 (0 1 {c:x} 0))\n")
        for name, zone in domains.items():
            arguments = (zone["zone_id"], zone["first_cell"], zone["last_cell"], 1, 0)
            stream.write(f"(12 ({_hex_line(arguments)})(\n")
            for tag in zone_cells[name]:
                stream.write(f"{CELL_FORMAT[mesh.cells[tag].family][1]:x}\n")
            stream.write("))\n")
        stream.write(f"(13 (0 1 {f:x} 0))\n")
        for name, zone in zones.items():
            arguments = (zone["zone_id"], zone["first_face"], zone["last_face"], mesh.face_types[name][0], 0)
            stream.write(f"(13 ({_hex_line(arguments)})(\n")
            for face in mesh.faces[name]:
                canonical = anchored.get(tuple(sorted(face.nodes)), face.nodes)
                ring = tuple(node_ids[tag] for tag in canonical[::-1])
                stream.write(_hex_line((len(ring), *ring, cell_ids[face.c0], cell_ids.get(face.c1, 0))) + "\n")
            stream.write("))\n")
        for native, header, pairs in _periodic_layout(mesh, zones, face_ids).values():
            if native:
                stream.write(f"(18 ({_hex_line(header)})(\n")
                for match in pairs:
                    stream.write(_hex_line(match) + "\n")
                stream.write("))\n")
        for name, zone in domains.items():
            stream.write(f"(45 ({zone['zone_id']} {zone['kind']} {name})())\n")
        for name, zone in zones.items():
            stream.write(f"(45 ({zone['zone_id']} {zone['type']} {name})())\n")


def _check_names(stream, domains, zones):
    for name, zone in [*domains.items(), *zones.items()]:
        native_kind = zone["kind"] if name in domains else zone["type"]
        _require(stream.readline().strip() == f"(45 ({zone['zone_id']} {native_kind} {name})())",
                 f"Changed Fluent name or zone type for {name}")
    _require(not stream.read().strip(), "Unexpected trailing Fluent data")


def audit_fluent_ascii(path, mesh):
    """Read back independently, including exact rings, incidence and integrated volumes."""
    node_order = sorted(mesh.nodes)
    cell_ids, zone_cells, domains, zones, face_ids = _layout(mesh)
    anchored = _native_shadow_rings(mesh)
    centers = {i: _center([mesh.nodes[n] for n in mesh.cells[tag].nodes]) for tag, i in cell_ids.items()}
    target_volume = defaultdict(list)
    points = {}
    path = Path(path)
    digest = _sha256(path)
    with path.open(encoding="ascii") as stream:
        _require(stream.readline().startswith('(0 "') and stream.readline().strip() == "(2 3)",
                 "Invalid Fluent header")
        _section(stream, 10, (0, 1, len(node_order), 0, 3))
        _section(stream, 10, (1, 1, len(node_order), 1, 3), data=True)
        for index, tag in enumerate(node_order, 1):
            point = tuple(map(float, stream.readline().split()))
            _require(point == mesh.nodes[tag], "Fluent coordinate changed")
            points[index] = point
        _close_section(stream)
        _section(stream, 12, (0, 1, len(cell_ids), 0))
        for name, zone in domains.items():
            _section(stream, 12, (zone["zone_id"], zone["first_cell"], zone["last_cell"], 1, 0), data=True)
            for tag in zone_cells[name]:
                _require(int(stream.readline(), 16) == CELL_FORMAT[mesh.cells[tag].family][1], "Fluent cell type changed")
            _close_section(stream)
        _section(stream, 13, (0, 1, len(face_ids), 0))
        domain_by_index = {i: mesh.cell_domains[tag] for tag, i in cell_ids.items()}
        for name, zone in zones.items():
            header = (zone["zone_id"], zone["first_face"], zone["last_face"], mesh.face_types[name][0], 0)
            _section(stream, 13, header, data=True)
            for face in mesh.faces[name]:
                values = tuple(int(v, 16) for v in stream.readline().split())
                _require(len(values) in (6, 7) and values[0] == len(values) - 3, f"Invalid Fluent face row in {name}")
                ring, c0, c1 = values[1:-2][::-1], values[-2], values[-1]
                _require(all(v in points for v in ring) and c0 == cell_ids[face.c0] and c1 == cell_ids.get(face.c1, 0),
                         f"Fluent face winding or owner changed in {name}")
                observed = tuple(node_order[v - 1] for v in ring)
                expected = anchored.get(tuple(sorted(face.nodes)), face.nodes)
                if mesh.face_types[name] in (_PERIODIC, _SHADOW):
                    _require(observed == expected, f"Fluent periodic vertex anchor changed in {name}")
                else:
                    _require(_cycle(observed) == expected, f"Fluent face winding changed in {name}")
                target_volume[domain_by_index[c0]].append(_face_volume(ring, points, centers[c0]))
                if c1:
                    target_volume[domain_by_index[c1]].append(_face_volume(ring[::-1], points, centers[c1]))
            _close_section(stream)
        periodic = {}
        for name, (native, header, pairs) in _periodic_layout(mesh, zones, face_ids).items():
            if native:
                _section(stream, 18, header, data=True)
                for match in pairs:
                    row = tuple(int(v, 16) for v in stream.readline().split())
                    _require(row == match, f"Periodic face association changed in {name}")
                _close_section(stream)
            definition = mesh.periodic[name]
            periodic[name] = {
                "domain": definition["domain"], "source_boundary": definition["source_boundary"],
                "target_boundary": definition["target_boundary"], "translation_m": definition["transform"]["vector_m"],
                "face_count": len(pairs), "max_node_error_m": definition["max_node_error_m"],
                "export_mode": "native_section_18" if native else "walls_for_solver_pairing",
                "source_zone_id": header[2], "target_zone_id": header[3],
            }
        _check_names(stream, domains, zones)
    for name, zone in domains.items():
        value = fsum(target_volume[name])
        _require(isclose(value, mesh.volumes_m3[name], rel_tol=1e-12), f"Volume changed in {name}")
        zone.update(source_volume_m3=mesh.volumes_m3[name], target_volume_m3=value)
        zone["cell_families"] = dict(Counter(mesh.cells[tag].family for tag in zone_cells[name]))
    interfaces = {name: {**row, "face_count": zones[name]["face_count"], "zone_id": zones[name]["zone_id"],
                         "encoding": "two_owner_wall"} for name, row in mesh.interfaces.items()}
    source_total = fsum(mesh.volumes_m3.values())
    output_total = fsum(row["target_volume_m3"] for row in domains.values())
    _require(isclose(source_total, output_total, rel_tol=1e-12), "Fluent global volume changed")
    _require(_sha256(path) == digest, "Fluent ASCII changed during audit")
    return {"status": "pass", "mesh_sha256": digest, "node_count": len(node_order), "cell_count": len(cell_ids),
            "face_count": len(face_ids), "domain_zones": domains, "face_zones": zones, "interfaces": interfaces,
            "periodic_pairs": periodic, "source_volume_m3": source_total, "target_volume_m3": output_total}


def convert(source_path, output_path, plan, *, expected_sha256, manifest_path=None, native_periodic=False):
    """Convert and audit MSH 4.1, defaulting to Solver-side periodic pairing."""
    source_path, output_path = Path(source_path), Path(output_path)
    _require(manifest_path is None or output_path.resolve() != Path(manifest_path).resolve(),
             "The Fluent mesh and manifest require distinct output paths")
    _require(not output_path.exists() and (manifest_path is None or not Path(manifest_path).exists()),
             "Refusing to overwrite a conversion artifact")
    mesh = read_gmsh(source_path, plan, expected_sha256=expected_sha256, native_periodic=native_periodic)
    write_fluent_ascii(output_path, mesh)
    audit = audit_fluent_ascii(output_path, mesh)
    _require(_sha256(source_path) == expected_sha256.lower(), "Source changed during conversion")
    receipt = {**audit, "schema": "am12-cht-bridge-conversion/v1", "source_file": source_path.name,
               "fluent_file": output_path.name, "source_sha256": expected_sha256.lower(),
               "fluent_sha256": audit["mesh_sha256"], "coordinate_unit": "m",
               "source_gmsh_volumes_m3": mesh.gmsh_volumes_m3, "topology_audit": audit}
    if manifest_path is not None:
        with Path(manifest_path).open("x", encoding="utf-8", newline="\n") as stream:
            json.dump(receipt, stream, indent=2, allow_nan=False)
            stream.write("\n")
    return receipt


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--plan", type=Path, required=True)
    parser.add_argument("--expected-sha256", required=True)
    parser.add_argument("--manifest", type=Path)
    parser.add_argument("--native-periodic", action="store_true", help="Write anchored native periodic section 18")
    args = parser.parse_args(argv)
    try:
        plan = json.loads(args.plan.read_bytes())
        if plan.get("schema") == "am08-cad-job/v1":
            plan = plan_cad_job(plan)
        report = convert(args.source, args.output, plan, expected_sha256=args.expected_sha256,
                         manifest_path=args.manifest, native_periodic=args.native_periodic)
    except (ImportError, OSError, RuntimeError, ValueError, KeyError) as exc:
        parser.exit(2, f"{exc}\n")
    print(json.dumps(report, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
