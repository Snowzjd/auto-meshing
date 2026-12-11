"""Generate a public mapped-block hex mesh in Gmsh 4.15.2 and save MSH 4.1.

The analytic builders specify block corners at the physics-driven spacing.
Gmsh meshes the shared blocks with its transfinite volume mesher. The
generated nodes and hexes are regrouped into named discrete mesh entities
for native periodic maps and MSH 4.1 export.
"""

import argparse
from collections import defaultdict
from hashlib import sha256
import json
import os
from pathlib import Path
import sys

import am08_benchmark_geometry as geometry
from am08_cad_contract import plan_cad_job
from am08_bl_physics import calculate_boundary_layer


CASES = ("MC-CHT", "FIN-CHT", "TPMS-CELL", "CPLX-FLOW")
GMSH_VERSION = "4.15.2"
MANIFEST_SCHEMA = "am08-benchmark-producer/v1"
HEX_FACES = ((0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4),
             (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7))


def file_sha256(path):
    with path.open("rb") as source:
        digest = sha256()
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _write_json(path, payload):
    with path.open("x", encoding="utf8", newline="\n") as stream:
        json.dump(payload, stream, ensure_ascii=False, allow_nan=False, indent=2)
        stream.write("\n")


def case_contract(case):
    """Return the public CAD job used to plan an analytic benchmark."""
    if case not in CASES:
        raise ValueError(f"unknown benchmark {case!r}")
    return geometry.benchmark_spec(case)


def benchmark_plan(case):
    """Resolve and cross-check the CAD and direct boundary-layer contracts."""
    job = case_contract(case)
    plan = plan_cad_job(job)
    if plan["status"] != "planned":
        raise ValueError(f"{case} CAD contract rejected: {plan['rejections']}")
    groups = job["boundary_layers"]
    requests = [group["bl_request"] for group in groups.values()]
    if not requests or any(request != requests[0] for request in requests):
        raise ValueError("benchmarks require one shared physics request across fluid wall groups")
    result = calculate_boundary_layer(requests[0])
    if result["status"] != "pass" or result["target_y_plus"] > 1 or result["layer_count"] < 6:
        raise ValueError(f"{case} requires a passing SST gap screen and at least six layers")
    if any(group["target_heights_m"] != result["target_heights_m"]
           for group in plan["boundary_layers"].values()):
        raise ValueError("CAD plan stack differs from direct physics result")
    return job, plan, result


def _add_physical(gmsh, dim, entities, name):
    group = gmsh.model.addPhysicalGroup(dim, entities)
    gmsh.model.setPhysicalName(dim, group, name)


def _add_elements(gmsh, entity, element_type, rows, start):
    block_size = 8192
    for offset in range(0, len(rows), block_size):
        block = rows[offset:offset+block_size]
        first = start + offset
        gmsh.model.mesh.addElementsByType(
            entity, element_type, list(range(first, first+len(block))),
            [node for nodes in block for node in nodes])
    return start + len(rows)


def _add_surface_entities(gmsh, groups):
    memberships = {}
    for group, faces in groups.items():
        if not faces:
            raise ValueError(f"empty physical surface group {group}")
        seen = set()
        for face in faces:
            face = tuple(face)
            key = tuple(sorted(face))
            if len(face) != 4 or len(set(face)) != 4 or key in seen:
                raise ValueError(f"invalid or duplicate quad in {group}")
            seen.add(key)
            if key not in memberships:
                memberships[key] = (face, [])
            memberships[key][1].append(group)
    entity_rows = defaultdict(list)
    for face, names in memberships.values():
        entity_rows[tuple(sorted(names))].append(face)
    by_name, entities = defaultdict(list), []
    for names, rows in sorted(entity_rows.items()):
        entity = gmsh.model.addDiscreteEntity(2)
        entities.append((entity, rows))
        for name in names:
            by_name[name].append(entity)
    for name, tags in sorted(by_name.items()):
        _add_physical(gmsh, 2, tags, name)
    return entities, by_name


def _periodic_nodes(gmsh, pairs, surfaces):
    native = {}
    for name, pair in sorted(pairs.items()):
        transform = pair["transform"]
        if transform["kind"] != "translation":
            raise ValueError("these benchmark producers use translational periodicity")
        source, = surfaces[pair["source_boundary"]]
        target, = surfaces[pair["target_boundary"]]
        dx, dy, dz = transform["vector_m"]
        affine = [1, 0, 0, dx, 0, 1, 0, dy, 0, 0, 1, dz, 0, 0, 0, 1]
        gmsh.model.mesh.setPeriodic(2, [target], [source], affine)
        master, slave_nodes, master_nodes, _ = gmsh.model.mesh.getPeriodicNodes(2, target)
        if master != source or not len(slave_nodes) or len(slave_nodes) != len(master_nodes):
            raise ValueError(f"Gmsh failed to assemble the native periodic map for {name}")
        native[name] = int(len(slave_nodes))
    return native


def _same_cycle(a, b):
    return any(a == b[i:] + b[:i] for i in range(len(b)))


def _mesh_blocks(gmsh, case, grid):
    """Mesh shared GEO blocks and recover connectivity from native elements."""
    gmsh.model.add(f"{case}-transfinite-blocks")
    geo = gmsh.model.geo
    for node, xyz in grid["nodes"].items():
        geo.addPoint(*xyz, tag=node)
    edges, faces, volumes = {}, {}, []
    shared = set()

    def surface(cycle):
        key = tuple(sorted(cycle))
        if key in faces:
            previous, face = faces[key]
            if key not in shared and _same_cycle(cycle, previous[::-1]):
                shared.add(key)
                return -face
            raise ValueError("block face ownership is nonmanifold or misoriented")
        curves = []
        for a, b in zip(cycle, cycle[1:] + cycle[:1]):
            lo, hi = sorted((a, b))
            if (lo, hi) not in edges:
                curve = geo.addLine(lo, hi)
                geo.mesh.setTransfiniteCurve(curve, 2)
                edges[(lo, hi)] = curve
            curves.append(edges[(lo, hi)] if a == lo else -edges[(lo, hi)])
        loop = geo.addCurveLoop(curves)
        face = geo.addSurfaceFilling([loop])
        geo.mesh.setTransfiniteSurface(face, cornerTags=list(cycle))
        geo.mesh.setRecombine(2, face)
        faces[key] = (cycle, face)
        return face

    for domain, role, row in grid["cells"]:
        shells = [surface(tuple(row[i] for i in face)) for face in HEX_FACES]
        volume = geo.addVolume([geo.addSurfaceLoop(shells)])
        geo.mesh.setTransfiniteVolume(volume, cornerTags=list(row))
        volumes.append((volume, domain, role, row))
    geo.synchronize()
    gmsh.model.mesh.generate(3)

    mapping, nodes = {}, {}
    for point in grid["nodes"]:
        tags, coords, _ = gmsh.model.mesh.getNodes(0, point)
        if len(tags) != 1:
            raise ValueError("Gmsh block point must have exactly one saved mesh node")
        tag = int(tags[0])
        mapping[point] = tag
        nodes[tag] = tuple(map(float, coords))
    all_tags, _, _ = gmsh.model.mesh.getNodes()
    if len(all_tags) != len(nodes) or len(nodes) != len(grid["nodes"]):
        raise ValueError("unexpected Gmsh node creation or point merging in a block")
    cells = []
    for volume, domain, role, wanted in volumes:
        kinds, tags, rows = gmsh.model.mesh.getElements(3, volume)
        if list(kinds) != [5] or len(tags[0]) != 1 or len(rows[0]) != 8:
            raise ValueError("each transfinite block must generate one first-order Gmsh hex")
        row = tuple(map(int, rows[0]))
        if set(row) != {mapping[node] for node in wanted}:
            raise ValueError("Gmsh mesh hex does not match its eight analytic block corners")
        cells.append((domain, role, row))
    native_quads = {}
    for quad in {tuple(sorted(face)) for rows in grid["surfaces"].values() for face in rows}:
        _, entity = faces[quad]
        kinds, tags, rows = gmsh.model.mesh.getElements(2, entity)
        if list(kinds) != [3] or len(tags[0]) != 1 or len(rows[0]) != 4:
            raise ValueError("each named block face must generate one Gmsh quad")
        row = tuple(map(int, rows[0]))
        if set(row) != {mapping[node] for node in quad}:
            raise ValueError("Gmsh mesh quad differs from its four named block corners")
        native_quads[quad] = row
    surfaces = {k: [native_quads[tuple(sorted(face))] for face in rows]
                for k, rows in grid["surfaces"].items()}
    gmsh.model.remove()
    return {"nodes": nodes, "cells": cells, "surfaces": surfaces}


def _write_mesh(gmsh, case, grid, plan, mesh_path):
    gmsh.initialize([], readConfigFiles=False)
    try:
        for name, value in {"General.NumThreads": 1, "General.Verbosity": 2,
                            "Mesh.ElementOrder": 1, "Mesh.MshFileVersion": 4.1,
                            "Mesh.Binary": 1, "Mesh.SaveAll": 0}.items():
            gmsh.option.setNumber(name, value)
        grid = _mesh_blocks(gmsh, case, grid)
        gmsh.model.add(case)
        surfaces, by_name = _add_surface_entities(gmsh, grid["surfaces"])
        grouped = defaultdict(list)
        for domain, role, cell in grid["cells"]:
            grouped[(domain, role)].append(cell)
        if not grouped or not grid["nodes"]:
            raise ValueError("benchmark geometry contains no volume mesh")
        volumes = []
        for (domain, role), rows in sorted(grouped.items()):
            entity = gmsh.model.addDiscreteEntity(3)
            _add_physical(gmsh, 3, [entity], f"volume:{domain}:{role}")
            volumes.append((entity, rows))

        nodes = grid["nodes"]
        tags = sorted(nodes)
        for offset in range(0, len(tags), 8192):
            block = tags[offset:offset+8192]
            gmsh.model.mesh.addNodes(3, volumes[0][0], block,
                                     [xyz for node in block for xyz in nodes[node]])
        element = 1
        for entity, rows in volumes:
            element = _add_elements(gmsh, entity, 5, rows, element)
        for entity, rows in surfaces:
            element = _add_elements(gmsh, entity, 3, rows, element)
        gmsh.model.mesh.reclassifyNodes()
        native_periodic = _periodic_nodes(gmsh, plan["periodic_pairs"], by_name)
        gmsh.write(str(mesh_path))
        return native_periodic
    finally:
        gmsh.finalize()


def produce(case, out_dir):
    """Create one new run directory with native mesh, job and hash manifest."""
    job, plan, physics = benchmark_plan(case)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=False)
    import gmsh

    if gmsh.__version__ != GMSH_VERSION:
        raise ValueError(f"Gmsh {GMSH_VERSION} required, found {gmsh.__version__}")
    grid = geometry.build_geometry(case, physics["target_heights_m"])
    job_path = out_dir / "job.json"
    mesh_path = out_dir / "mesh.msh"
    _write_json(job_path, job)
    native_periodic = _write_mesh(gmsh, case, grid, plan, mesh_path)
    if not mesh_path.is_file() or mesh_path.stat().st_size == 0:
        raise ValueError("Gmsh did not save a native mesh")
    manifest = {
        "schema": MANIFEST_SCHEMA,
        "case": case,
        "gmsh_version": gmsh.__version__,
        "mesh_format": "gmsh-msh-4.1",
        "generation_method": "Gmsh transfinite volume meshing of analytic blocks, then physical regrouping",
        "mesh_file": mesh_path.name,
        "job_file": job_path.name,
        "saved_sha256": file_sha256(mesh_path),
        "job_sha256": file_sha256(job_path),
        "producer_code_sha256": file_sha256(Path(__file__)),
        "geometry_code_sha256": file_sha256(Path(geometry.__file__)),
        "producer_pid": os.getpid(),
        "producer_parent_pid": os.getppid(),
        "native_periodic_node_counts": native_periodic,
        "bl_result": physics,
        "cad_plan": plan,
    }
    _write_json(out_dir / "producer-manifest.json", manifest)
    return manifest


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("case", choices=CASES)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        manifest = produce(args.case, args.out_dir)
    except Exception as exc:
        print(f"am08_benchmark_producer: {exc}", file=sys.stderr)
        return 1
    print(json.dumps({"case": manifest["case"], "saved_sha256": manifest["saved_sha256"]}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
