"""Reopen an AM-08-03 native MSH 4.1 file in an independent Gmsh process.

Volume physical names are volume:<domain>:<layer|core|solid>. A surface
entity can belong to more than one named physical group (e.g. wall and
conformal interface). The reader derives the complete boundary census and
domain connectivity from the volume elements, then checks the named roles.
JSON is emitted on rejection as well as on success. CLI returns 0 or 1.
"""

import argparse
from collections import Counter, defaultdict
import hashlib
import json
from itertools import product
from math import cos, floor, fsum, hypot, isfinite, radians, sin
import os
from pathlib import Path
import re
from time import perf_counter

from am08_cad_contract import plan_cad_job
from am08_multidomain_inspector import inspect_multidomain
from am08_nlayer_inspector import inspect_layers


MANIFEST_SCHEMA = "am08-benchmark-producer/v1"
RESULT_SCHEMA = "am08-benchmark-inspection/v1"
GMSH_VERSION = "4.15.2"
HEX8 = 5
QUAD4 = 3
MIN_QUALITY = 0.20
CASES = {"MC-CHT", "FIN-CHT", "TPMS-CELL", "CPLX-FLOW"}
HEX_FACES = ((0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4),
             (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7))


class Rejected(ValueError):
    def __init__(self, code, detail):
        super().__init__(detail)
        self.code = code


def _require(condition, code, detail):
    if not condition:
        raise Rejected(code, detail)


def _unique_keys(items):
    result = {}
    for key, value in items:
        _require(key not in result, "duplicate_json_key", f"Duplicate JSON key {key!r}")
        result[key] = value
    return result


def _bad_constant(value):
    raise Rejected("invalid_json_number", f"Invalid JSON number {value}")


def _read_json(path):
    value = json.loads(path.read_text(encoding="utf-8-sig"), object_pairs_hook=_unique_keys,
                       parse_constant=_bad_constant)
    _require(isinstance(value, dict), "invalid_json_object", "JSON root must be an object")
    return value


def _sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _verify_provenance(manifest_path, report):
    manifest = _read_json(manifest_path)
    _require(manifest.get("schema") == MANIFEST_SCHEMA, "invalid_manifest_schema", "Wrong producer manifest schema")
    case = manifest.get("case")
    _require(isinstance(case, str) and case in CASES, "unknown_case", "Unsupported benchmark name")
    report["case"] = case
    saved = manifest.get("saved_sha256")
    _require(isinstance(saved, str) and re.fullmatch(r"[a-f0-9]{64}", saved),
             "missing_saved_hash", "Saved mesh SHA-256 is required")
    report["saved_sha256"] = saved
    for field, filename in (("mesh_file", "mesh.msh"), ("job_file", "job.json")):
        path = manifest_path.parent / filename
        _require(manifest.get(field) == filename and not path.is_symlink() and path.is_file(),
                 "invalid_artifact_reference", f"{field} must name the local {filename} file")
    mesh_path = manifest_path.parent / "mesh.msh"
    report["read_sha256"] = _sha256(mesh_path)
    _require(report["read_sha256"] == saved, "mesh_hash_mismatch", "Mesh SHA-256 differs from the save receipt")
    job_path = manifest_path.parent / "job.json"
    report["job_sha256"] = _sha256(job_path)
    _require(report["job_sha256"] == manifest.get("job_sha256"), "job_hash_mismatch",
             "Job SHA-256 differs from the producer receipt")
    producer_source = Path(__file__).with_name("am08_benchmark_producer.py")
    report["producer_code_sha256"] = _sha256(producer_source)
    _require(report["producer_code_sha256"] == manifest.get("producer_code_sha256")
             and report["producer_code_sha256"] != report["reader_code_sha256"],
             "producer_source_mismatch", "Producer source SHA-256 must match and differ from reader SHA-256")
    if "geometry_code_sha256" in manifest:
        report["geometry_code_sha256"] = _sha256(Path(__file__).with_name("am08_benchmark_geometry.py"))
        _require(report["geometry_code_sha256"] == manifest["geometry_code_sha256"],
                 "geometry_source_mismatch", "Geometry source SHA-256 differs from the producer receipt")
    pid = manifest.get("producer_pid")
    _require(type(pid) is int and pid > 0 and pid != os.getpid(), "process_not_independent",
             "Producer and reader must have different OS process IDs")
    report["producer_pid"] = pid

    plan = plan_cad_job(_read_json(job_path))
    _require(plan["status"] == "planned" and plan == manifest.get("cad_plan"),
             "cad_plan_mismatch", "Independently recomputed CAD plan must match and be planned")
    _require(plan["mesh_family"] == "all_hex" and plan["geometry"]["source_unit"] == "m",
             "wrong_mesh_contract", "Benchmarks require SI coordinates and all_hex")
    gates = plan["quality_gates"]
    _require(gates["backend"] == "gmsh" and set(gates["thresholds"]) == {"minSJ", "minSICN"}
             and all(value >= MIN_QUALITY for value in gates["thresholds"].values()),
             "wrong_native_quality_contract", "Require Gmsh minSJ and minSICN thresholds of at least 0.20")
    _verify_case_contract(case, plan, manifest.get("bl_result"))
    with mesh_path.open("rb") as stream:
        header = stream.readline(64).strip()
        version = stream.readline(64).strip().split()
    _require(header == b"$MeshFormat" and version in ([b"4.1", b"0", b"8"], [b"4.1", b"1", b"8"]),
             "not_msh_4_1", "Native mesh must declare MSH 4.1 with 8-byte data")
    report["contract_sha256"] = plan["contract_sha256"]
    return mesh_path, plan


def _verify_case_contract(case, plan, physics):
    domains = {row["name"]: row["kind"] for row in plan["domains"]}
    fluid = {name for name, kind in domains.items() if kind == "fluid"}
    layers = plan["boundary_layers"]
    _require(isinstance(physics, dict) and layers and {group["domain"] for group in layers.values()} == fluid,
             "missing_layer_contract", "Require physics layers in every fluid domain")
    for group in layers.values():
        _require(group["mode"] == "physics" and group.get("physics_result") == physics
                 and len(group["target_heights_m"]) >= 6 and group["relative_tolerance"] <= 0.05
                 and physics["target_y_plus"] <= 1 and physics["status"] == "pass",
                 "physics_layer_contract_mismatch", "Require the same passing y+ ≤ 1 stack with N ≥ 6 and tolerance ≤ 5%")
    interfaces = plan["interfaces"]
    pairs = plan["periodic_pairs"]
    solid = set(domains) - fluid
    declared = {frozenset((row["left_domain"], row["right_domain"]))
                for row in interfaces.values() if row["conformal"]}
    _require(len(declared) == len(interfaces), "unverified_interface_contract",
             "Benchmarks require one conformal interface name per connected domain pair")
    if case == "MC-CHT":
        required = {frozenset((name, "solid_wall")) for name in ("cold_fluid", "hot_fluid")}
        _require(fluid == {"cold_fluid", "hot_fluid"} and solid == {"solid_wall"}
                 and declared == required and len(pairs) >= 1,
                 "wrong_mc_cht_topology", "MC-CHT requires both fluid/solid interfaces and periodicity")
    elif case == "FIN-CHT":
        _require(fluid == {"fluid"} and solid == {"solid_fin"}
                 and declared == {frozenset(("fluid", "solid_fin"))},
                 "wrong_fin_cht_topology", "FIN-CHT requires fluid and solid_fin joined conformally")
    elif case == "TPMS-CELL":
        _require(any(row["transform"]["kind"] == "translation" for row in pairs.values()),
                 "wrong_periodic_cell_topology", "TPMS-CELL requires a translational period")
    else:
        roles = Counter(port["role"] for port in plan["ports"].values())
        _require(len(fluid) == 1 and roles["inlet"] == 1 and roles["outlet"] + roles["pressure_outlet"] in (1, 2),
                 "wrong_complex_flow_topology", "CPLX-FLOW requires one inlet and one or two outlets")


def _physical_entities(gmsh, dimension):
    groups = {}
    for dim, tag in gmsh.model.getPhysicalGroups(dimension):
        name = gmsh.model.getPhysicalName(dim, tag)
        entities = tuple(map(int, gmsh.model.getEntitiesForPhysicalGroup(dim, tag)))
        _require(bool(name) and name not in groups and bool(entities), "invalid_physical_group",
                 f"Invalid physical group in dimension {dimension}")
        groups[name] = entities
    return groups


def _entity_elements(gmsh, dimension, entity, kind, width):
    types, batches, connectivity = gmsh.model.mesh.getElements(dimension, entity)
    _require(len(types) == len(batches) == len(connectivity) == 1 and int(types[0]) == kind,
             "unexpected_element_family", f"Wrong or empty element family in dimension {dimension}, entity {entity}")
    tags, node_tags = batches[0], connectivity[0]
    _require(len(node_tags) == width * len(tags) and len(tags) > 0, "bad_native_element_census",
             "Native element and connectivity arrays disagree")
    node_iter = iter(map(int, node_tags))
    for tag, nodes in zip(map(int, tags), zip(*([node_iter] * width))):
        _require(tag > 0 and len(set(nodes)) == width, "invalid_cell_nodes", "Invalid element tag or repeated vertex")
        yield tag, nodes


def _read_nodes(gmsh):
    tags, coords, _ = gmsh.model.mesh.getNodes()
    nodes = dict(zip(map(int, tags), zip(*([iter(map(float, coords))] * 3))))
    _require(bool(nodes) and len(nodes) == len(tags) and len(coords) == 3 * len(tags)
             and all(tag > 0 and all(isfinite(value) for value in point) for tag, point in nodes.items()),
             "invalid_nodes", "Node tags and finite SI coordinates must form a complete unique census")
    return nodes


def _read_volumes(gmsh, nodes, plan):
    kinds = {row["name"]: row["kind"] for row in plan["domains"]}
    assigned = {}
    groups = _physical_entities(gmsh, 3)
    for name, entities in groups.items():
        bits = name.split(":")
        _require(len(bits) == 3 and bits[0] == "volume" and bits[1] in kinds, "bad_volume_group",
                 f"Unrecognized volume physical group {name!r}")
        _, domain, role = bits
        region = kinds[domain]
        _require(role in (("layer", "core") if region == "fluid" else ("solid",)), "bad_volume_role",
                 f"Unexpected region/role in {name!r}")
        for entity in entities:
            _require(entity not in assigned, "overlapping_volume_groups", "Volume belongs to multiple domain/role groups")
            assigned[entity] = (domain, region, role)
    _require(set(assigned) == {tag for _, tag in gmsh.model.getEntities(3)}, "incomplete_volume_census",
             "Every native volume entity must have exactly one recognized domain/role")

    cells, seen = [], set()
    for entity, (domain, region, role) in assigned.items():
        for tag, cnodes in _entity_elements(gmsh, 3, entity, HEX8, 8):
            _require(tag not in seen and all(node in nodes for node in cnodes), "invalid_volume_element",
                     "Duplicate volume tag or missing node")
            seen.add(tag)
            cells.append({"id": tag, "type": "hex8", "node_ids": cnodes, "domain": domain,
                          "region": region, "role": role})
    observed = {(cell["domain"], cell["role"]) for cell in cells}
    expected = {(domain, role) for domain, region in kinds.items()
                for role in (("layer", "core") if region == "fluid" else ("solid",))}
    _require(bool(cells) and observed == expected, "empty_volume_role", "Every expected volume role must have elements")

    # Compare to the native whole-model dimension query, independently of physical tags.
    types, tags, _ = gmsh.model.mesh.getElements(3)
    _require(tuple(map(int, types)) == (HEX8,) and len(tags[0]) == len(seen) and set(map(int, tags[0])) == seen,
             "incomplete_native_hex8_census", "Native elements include an unclassified or non-hex8 volume")
    return cells


def _key(cycle):
    return tuple(sorted(cycle))


def _read_surfaces(gmsh, nodes):
    groups = _physical_entities(gmsh, 2)
    memberships = defaultdict(list)
    for name, entities in groups.items():
        for entity in entities:
            memberships[entity].append(name)
    _require(set(memberships) == {tag for _, tag in gmsh.model.getEntities(2)}, "incomplete_surface_census",
             "Every native surface entity must have a physical role")
    boundaries = {name: {} for name in groups}
    seen_tags, seen_faces = set(), set()
    for entity, names in memberships.items():
        for tag, cycle in _entity_elements(gmsh, 2, entity, QUAD4, 4):
            face = _key(cycle)
            _require(tag not in seen_tags and face not in seen_faces and all(node in nodes for node in cycle),
                     "invalid_native_surface_element", "Duplicate surface element or unknown node")
            seen_tags.add(tag)
            seen_faces.add(face)
            for name in names:
                boundaries[name][face] = cycle
    return groups, boundaries, seen_faces


def _quality(gmsh, cells, gates):
    min_values = {metric: 1.0 for metric in gates}
    for i in range(0, len(cells), 4096):
        tags = [cell["id"] for cell in cells[i:i + 4096]]
        for metric in min_values:
            values = gmsh.model.mesh.getElementQualities(tags, metric)
            _require(len(values) == len(tags) and all(isfinite(value) and -1.000001 <= value <= 1.000001 for value in values),
                     "incomplete_native_quality", f"Invalid full-census Gmsh {metric}")
            min_values[metric] = min(min_values[metric], float(min(values)))
    return {name: {"min": value, "threshold": gates[name], "evaluated_cells": len(cells),
                   "status": "pass" if value >= gates[name] else "fail"}
            for name, value in min_values.items()}


def _transformed_terms(source, transform):
    if transform["kind"] == "translation":
        return tuple((a, b) for a, b in zip(source, transform["vector_m"]))
    origin, axis = transform["axis_point_m"], transform["axis_dir"]
    v = tuple(p - q for p, q in zip(source, origin))
    theta = radians(transform["angle_deg"])
    dot = sum(a * b for a, b in zip(axis, v))
    ax, ay, az = axis
    x, y, z = v
    cross = (ay*z-az*y, az*x-ax*z, ax*y-ay*x)
    return tuple((o, p*cos(theta), q*sin(theta), r*dot*(1-cos(theta)))
                 for o, p, q, r in zip(origin, v, cross, axis))


def _node_bijection(nodes, source, target, transform, tolerance):
    """Use all saved face nodes, including junctions omitted from native maps."""
    _require(source and len(source) == len(target), "periodic_node_count_mismatch",
             "Periodic face inventories must have matching nonempty node sets")

    def bucket(point):
        return tuple(floor(value / tolerance) for value in point)

    target_buckets = defaultdict(list)
    for node in target:
        target_buckets[bucket(nodes[node])].append(node)
    mapping, matched = {}, set()
    max_error = 0.0
    for node in source:
        terms = _transformed_terms(nodes[node], transform)
        center = bucket(tuple(fsum(terms_i) for terms_i in terms))
        windows = [range(i - 2, i + 3) for i in center]
        options = []
        for key in product(*windows):
            for other in target_buckets.get(key, ()):
                err = hypot(*(fsum((*terms_i, -p)) for terms_i, p in zip(terms, nodes[other])))
                if err <= tolerance:
                    options.append((err, other))
        _require(len(options) == 1 and options[0][1] not in matched,
                 "periodic_node_bijection_failed", "Full periodic face node census is unmatched or ambiguous")
        error, other = options[0]
        max_error = max(error, max_error)
        mapping[node] = other
        matched.add(other)
    return mapping, max_error


def _native_periodic(gmsh, nodes, groups, boundaries, plan):
    result = {}
    for name, pair in plan["periodic_pairs"].items():
        source, target = pair["source_boundary"], pair["target_boundary"]
        source_entities, target_entities = groups.get(source, ()), groups.get(target, ())
        _require(len(source_entities) == len(target_entities) == 1, "periodic_entity_contract",
                 f"{name} must preserve one native surface entity on each side")
        leader, target_nodes, source_nodes, affine = gmsh.model.mesh.getPeriodicNodes(2, target_entities[0])
        target_nodes, source_nodes = tuple(map(int, target_nodes)), tuple(map(int, source_nodes))
        expected_source = {node for face in boundaries[source] for node in face}
        expected_target = {node for face in boundaries[target] for node in face}
        _require(int(leader) == source_entities[0] and len(affine) == 16 and all(isfinite(v) for v in affine)
                 and 0 < len(source_nodes) == len(target_nodes) == len(set(source_nodes)) == len(set(target_nodes))
                 and set(source_nodes) <= expected_source and set(target_nodes) <= expected_target,
                 "native_periodic_map_invalid", f"{name} has an empty or invalid saved native node association")
        mapping, max_error = _node_bijection(nodes, expected_source, expected_target,
                                             pair["transform"], pair["tolerance_m"])
        _require(all(mapping[a] == b for a, b in zip(source_nodes, target_nodes)), "native_periodic_map_mismatch",
                 f"{name} native pairs disagree with the full independent node bijection")
        result[name] = {"native_matched_nodes": len(source_nodes), "matched_nodes": len(mapping),
                        "native_coverage": "complete" if len(source_nodes) == len(mapping) else "partial",
                        "max_vertex_error_m": max_error}
    return result


def _reopen(path, plan, report):
    import gmsh

    report["gmsh_version"] = gmsh.__version__
    _require(gmsh.__version__ == GMSH_VERSION, "wrong_gmsh_version", f"Require Gmsh {GMSH_VERSION}")
    _require(not gmsh.isInitialized(), "native_session_already_active", "Reader must start a fresh Gmsh session")
    gmsh.initialize(readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("General.NumThreads", 1)
        gmsh.open(str(path))
        nodes = _read_nodes(gmsh)
        cells = _read_volumes(gmsh, nodes, plan)
        groups, boundaries, seen_faces = _read_surfaces(gmsh, nodes)
        report["native_quality"] = _quality(gmsh, cells, plan["quality_gates"]["thresholds"])
        report["native_periodic"] = _native_periodic(gmsh, nodes, groups, boundaries, plan)
    finally:
        gmsh.finalize()
    return nodes, cells, boundaries, seen_faces


def _reverse_cycle(a, b):
    b = b[::-1]
    return any(a == b[i:] + b[:i] for i in range(len(b)))


def _volume_face(cell, index):
    return tuple(cell["node_ids"][i] for i in HEX_FACES[index])


def _check_topology(cells, boundaries, surface_keys, plan):
    owners = defaultdict(list)
    for i, cell in enumerate(cells):
        for side in range(6):
            owners[_key(_volume_face(cell, side))].append((i, side))
    parent = list(range(len(cells)))
    size = [1] * len(cells)

    def root(i):
        while i != parent[i]:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def union(a, b):
        a, b = root(a), root(b)
        if a != b:
            if size[a] < size[b]:
                a, b = b, a
            parent[b] = a
            size[a] += size[b]

    exterior, fluid_walls, expected_surfaces, cross_domain = defaultdict(set), defaultdict(set), set(), set()
    for key, sides in owners.items():
        _require(len(sides) <= 2, "nonmanifold_volume_face", f"Volume face {key} has more than two owners")
        i, face = sides[0]
        left = cells[i]
        if len(sides) == 1:
            exterior[left["domain"]].add(key)
            expected_surfaces.add(key)
            if left["region"] == "fluid":
                fluid_walls[left["domain"]].add(key)
            continue
        j, neighbor_face = sides[1]
        right = cells[j]
        _require(_reverse_cycle(_volume_face(left, face), _volume_face(right, neighbor_face)),
                 "bad_internal_face_orientation", f"Volume face {key} is not oppositely oriented")
        if left["domain"] == right["domain"]:
            union(i, j)
        else:
            expected_surfaces.add(key)
            cross_domain.add(key)
            if left["region"] != right["region"]:
                fluid = left if left["region"] == "fluid" else right
                fluid_walls[fluid["domain"]].add(key)
    _require(surface_keys == expected_surfaces, "surface_census_mismatch",
             f"Native 2D elements differ from volume exterior and interface census (missing {len(expected_surfaces-surface_keys)}, extra {len(surface_keys-expected_surfaces)})")
    for faces in boundaries.values():
        for key, cycle in faces.items():
            i, side = owners[key][0]
            native = _volume_face(cells[i], side)
            _require(_reverse_cycle(native, cycle) or _reverse_cycle(native, cycle[::-1]),
                     "invalid_surface_cycle", f"Surface facet {key} is not a volume face cycle")

    required_names = set(plan["ports"]) | set(plan["interfaces"]) | set(plan["boundary_layers"])
    removed = defaultdict(set)
    observed_ports = {}

    def claim_face_group(name, domain):
        faces = set(boundaries.get(name, {}))
        _require(faces and faces <= exterior[domain] and not removed[domain] & faces, "invalid_exterior_face_role",
                 f"{name} must own disjoint, nonempty exterior faces of {domain}")
        removed[domain].update(faces)
        return faces

    for name, port in plan["ports"].items():
        faces = claim_face_group(name, port["domain"])
        observed_ports[name] = {**port, "faces": len(faces)}
    for pair in plan["periodic_pairs"].values():
        for side in ("source_boundary", "target_boundary"):
            required_names.add(pair[side])
            claim_face_group(pair[side], pair["domain"])

    interfaces = set().union(*(set(boundaries.get(name, {})) for name in plan["interfaces"]))
    _require(interfaces == cross_domain, "interface_census_mismatch", "Declared interfaces must cover all inter-domain faces")

    observed_walls = defaultdict(set)
    for name, group in plan["boundary_layers"].items():
        domain = group["domain"]
        faces = set(boundaries.get(name, {}))
        _require(faces and faces <= fluid_walls[domain] and not observed_walls[domain] & faces,
                 "invalid_wall_group", f"{name} must be a disjoint nonempty part of its fluid-wall census")
        observed_walls[domain].update(faces)

    for row in plan["domains"]:
        domain = row["name"]
        if row["kind"] == "fluid":
            _require(observed_walls[domain] == fluid_walls[domain] - removed[domain], "wall_census_mismatch",
                     f"Wall groups do not cover the complete {domain} exterior/interface wall census")
        elif exterior[domain]:
            group = f"exterior:{domain}"
            required_names.add(group)
            _require(set(boundaries.get(group, {})) == exterior[domain], "solid_exterior_census_mismatch",
                     f"{group} must cover all solid exterior facets")
    _require(set(boundaries) == required_names, "wrong_surface_names", "Physical groups disagree with plan and exterior census")

    components = defaultdict(set)
    counts = Counter()
    for i, cell in enumerate(cells):
        components[cell["domain"]].add(root(i))
        counts[cell["domain"]] += 1
    connected = {}
    for row in plan["domains"]:
        domain = row["name"]
        count = len(components[domain])
        _require(count == 1, "disconnected_domain", f"{domain} has {count} face-connected components")
        if row["kind"] == "fluid":
            roles = {row["role"] for row in observed_ports.values() if row["domain"] == domain}
            if roles - {"symmetry"}:
                _require("inlet" in roles and bool({"outlet", "pressure_outlet"} & roles), "missing_throughflow_ports",
                         f"{domain} needs both inlet and outlet")
                mode = "inlet_to_outlet"
            else:
                _require(any(pair["domain"] == domain for pair in plan["periodic_pairs"].values()),
                         "missing_flow_boundary", f"{domain} needs flow ports or a periodic connection")
                mode = "periodic"
        else:
            mode = "solid"
        connected[domain] = {"components": count, "connected_cells": counts[domain], "mode": mode}
    return {"status": "pass", "domains": connected, "ports": observed_ports,
            "surface_faces": len(surface_keys), "cross_domain_faces": len(cross_domain)}


def _wall_groups(nodes, cells, boundaries, plan):
    # The cases use one physics envelope. Group for reuse if explicit
    # tolerances differ, so the frozen reader does not reindex unnecessarily.
    by_contract = defaultdict(list)
    for name, job in plan["boundary_layers"].items():
        by_contract[tuple(job["target_heights_m"]), job["relative_tolerance"]].append(name)
    results = {}
    for (heights, tolerance), names in by_contract.items():
        walls, lookup = [], {}
        for name in names:
            for cycle in boundaries[name].values():
                face_id = str(len(walls))
                walls.append({"id": face_id, "node_ids": cycle})
                lookup[face_id] = name
        audited = inspect_layers(nodes, cells, walls, {"target_heights_m": heights, "relative_tolerance": tolerance})
        groups = defaultdict(list)
        for row in audited["face_results"]:
            groups[lookup[row["wall_face_id"]]].append(row)
        for name in names:
            rows = groups[name]
            counts = Counter(row["status"] for row in rows)
            max_layers = [None] * len(heights)
            for row in rows:
                for i, step in enumerate(row["layers"]):
                    value = step["relative_error"]
                    max_layers[i] = value if max_layers[i] is None else max(max_layers[i], value)
            total_error = max((row["total_height_relative_error"] for row in rows
                               if row["total_height_relative_error"] is not None), default=None)
            results[name] = {"status": "pass" if rows and counts["verified"] == len(rows) else "fail",
                             "faces": len(rows), "verified_n_layer_faces": counts["verified"],
                             "violated_faces": counts["violated"], "unknown_faces": counts["unknown"],
                             "max_layer_relative_errors": max_layers, "max_total_height_relative_error": total_error,
                             "target_heights_m": list(heights), "relative_tolerance": tolerance,
                             "failed_face_examples": [row for row in rows if row["status"] != "verified"][:5]}
    return results


def _maximum(values):
    return max((value for value in values if value is not None), default=None)


def _fill_evidence(nodes, cells, boundaries, surface_keys, plan, report):
    report["connectivity"] = _check_topology(cells, boundaries, surface_keys, plan)
    walls = report["wall_layers"] = _wall_groups(nodes, cells, boundaries, plan)
    if plan["interfaces"] or plan["periodic_pairs"]:
        topology = inspect_multidomain(nodes, cells, plan["domains"],
                                       {name: list(faces.values()) for name, faces in boundaries.items()},
                                       plan["interfaces"], plan["periodic_pairs"])
    else:
        topology = {"status": "not_applicable", "interfaces": {}, "periodic_pairs": {},
                    "reason": "Single-domain case with no declared periodic pair; full surface census passed"}
    interfaces = report["interfaces"] = topology["interfaces"]
    periodic = report["periodic_pairs"] = topology["periodic_pairs"]
    report["multidomain_status"] = topology["status"]
    quality = report["native_quality"]
    report["summary"] = {
        "node_count": len(nodes), "cell_count": len(cells), "mesh_family": "all_hex",
        "cells_by_domain": dict(Counter(cell["domain"] for cell in cells)),
        "n_layers": len(next(iter(walls.values()))["target_heights_m"]),
        "target_wall_faces": sum(row["faces"] for row in walls.values()),
        "verified_faces": sum(row["verified_n_layer_faces"] for row in walls.values()),
        "violated_faces": sum(row["violated_faces"] for row in walls.values()),
        "unknown_faces": sum(row["unknown_faces"] for row in walls.values()),
        "max_layer_relative_error": _maximum(value for row in walls.values() for value in row["max_layer_relative_errors"]),
        "max_total_height_relative_error": _maximum(row["max_total_height_relative_error"] for row in walls.values()),
        "paired_interface_faces": sum(row["paired_face_count"] for row in interfaces.values()),
        "matched_periodic_faces": sum(row["matched_face_count"] for row in periodic.values()),
        "max_periodic_vertex_error_m": _maximum(row["max_vertex_error_m"] for row in periodic.values()),
        "max_periodic_area_relative_error": _maximum(row["max_area_relative_error"] for row in periodic.values()),
        "minSJ": quality["minSJ"]["min"], "minSICN": quality["minSICN"]["min"],
        "port_count": len(report["connectivity"]["ports"]),
    }
    for condition, code, detail in (
        (all(row["status"] == "pass" for row in quality.values()), "native_quality_below_threshold", "Native minimum failed"),
        (all(row["status"] == "pass" for row in walls.values()), "layer_inspection_failed", "Frozen N-layer inspection failed"),
        (topology["status"] in ("pass", "not_applicable"), "multidomain_inspection_failed", "Frozen multidomain inspection failed"),
    ):
        if not condition:
            report["issues"].append({"code": code, "detail": detail})


def inspect(manifest_path):
    """Read the manifest and return the independent receipt, including failures."""
    start = perf_counter()
    report = {"schema": RESULT_SCHEMA, "status": "fail", "reader_pid": os.getpid(), "reader_parent_pid": os.getppid(),
              "reader_code_sha256": _sha256(Path(__file__)), "issues": [], "summary": {}}
    try:
        mesh, plan = _verify_provenance(Path(manifest_path), report)
        nodes, cells, boundaries, surface_keys = _reopen(mesh, plan, report)
        _require(_sha256(mesh) == report["read_sha256"], "mesh_changed_during_reopen", "Mesh changed during the native read")
        _fill_evidence(nodes, cells, boundaries, surface_keys, plan, report)
        if not report["issues"]:
            report["status"] = "pass"
    except Rejected as exc:
        report["issues"].append({"code": exc.code, "detail": str(exc)})
    except Exception as exc:  # Native Gmsh API raises plain Exception on parse/open errors.
        report["issues"].append({"code": "inspection_error", "detail": f"{type(exc).__name__}: {exc}"})
    report["summary"]["elapsed_s"] = perf_counter() - start
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args(argv)
    report = inspect(args.manifest)
    serialized = json.dumps(report, ensure_ascii=False, allow_nan=False, indent=2) + "\n"
    if args.out is None:
        print(serialized, end="")
    else:
        try:
            with args.out.open("x", encoding="utf-8", newline="\n") as output:
                output.write(serialized)
        except OSError as exc:
            parser.exit(2, f"am08_benchmark_inspector: {exc}\n")
    return 0 if report["status"] == "pass" else 1


if __name__ == "__main__":
    raise SystemExit(main())
