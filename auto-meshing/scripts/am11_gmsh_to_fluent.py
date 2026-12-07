"""Convert a hash-bound SI Gmsh MSH 4.1 mesh to audited Fluent face-based ASCII."""

import argparse
from collections import Counter
from dataclasses import dataclass
from hashlib import file_digest
import json
from math import fsum, isclose, isfinite
from pathlib import Path
import re


CELL_FORMAT = {"tet4": (4, 2), "hex8": (8, 4), "pyramid5": (5, 5), "prism6": (6, 6)}
GMSH_TYPES = {4: "tet4", 5: "hex8", 6: "prism6", 7: "pyramid5"}
FACE_ZONES = {
    "interior": (2, "interior"),
    "inlet": (10, "velocity-inlet"),
    "outlet": (5, "pressure-outlet"),
    "airfoil_wall": (3, "wall"),
    "top_bottom_wall": (3, "wall"),
    "side_walls": (3, "wall"),
}
_FACES = {
    "tet4": ((0, 2, 1), (0, 1, 3), (1, 2, 3), (2, 0, 3)),
    "hex8": ((0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4),
             (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)),
    "pyramid5": ((0, 3, 2, 1), (0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4)),
    "prism6": ((0, 2, 1), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5)),
}
_SHA256 = re.compile(r"[0-9a-fA-F]{64}")
CELL_LIMIT = 1_000_000


@dataclass(frozen=True)
class Cell:
    family: str
    nodes: tuple


@dataclass(frozen=True)
class Face:
    """Canonical cycle from c0 toward c1, or outward when c1 is zero."""

    nodes: tuple
    c0: int
    c1: int


@dataclass(frozen=True)
class BridgeMesh:
    nodes: dict
    cells: dict
    faces: dict
    volume_m3: float
    gmsh_volume_m3: float | None = None


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _sha256(path):
    with Path(path).open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def _cycle(nodes):
    """Rotate without changing the direction of a node cycle."""
    start = nodes.index(min(nodes))
    return nodes[start:] + nodes[:start]


def _positive_id(value):
    return type(value) is int and value > 0


def _center(points):
    return tuple(fsum(values) / len(points) for values in zip(*points))


def _relative(point, reference):
    return (point[0] - reference[0], point[1] - reference[1], point[2] - reference[2])


def _triple(a, b, c):
    return (a[0]*(b[1]*c[2] - b[2]*c[1]) +
            a[1]*(b[2]*c[0] - b[0]*c[2]) +
            a[2]*(b[0]*c[1] - b[1]*c[0]))


def _face_volume(ring, nodes, center):
    vectors = [_relative(nodes[tag], center) for tag in ring]
    parts = tuple(_triple(vectors[0], vectors[i], vectors[i+1]) for i in range(1, len(ring)-1))
    _require(all(isfinite(v) and v > 0 for v in parts),
             "Degenerate or reversed face orientation in cell shell")
    return fsum(parts) / 6.0


def build_mesh(nodes, cells, boundary_faces):
    """Build canonical outward-facing topology while keeping the original IDs."""
    _require(nodes and 0 < len(cells) < CELL_LIMIT, "Empty mesh or cell count at the exclusive limit")
    _require(set(boundary_faces) == set(FACE_ZONES) - {"interior"}, "Unexpected named boundary zones")
    xyz = {}
    for tag, point in nodes.items():
        _require(_positive_id(tag) and len(point) == 3, "Invalid node identifier or dimension")
        coords = tuple(float(value) for value in point)
        _require(all(isfinite(v) for v in coords), "Nonfinite SI node coordinate")
        xyz[tag] = coords
    cells = dict(cells)
    _require(all(_positive_id(tag) for tag in cells), "Invalid cell identifier")
    incident = {}
    volumes = []
    for tag, cell in sorted(cells.items()):
        _require(isinstance(cell, Cell) and cell.family in CELL_FORMAT, "Unsupported cell family")
        vertices = tuple(cell.nodes)
        _require(len(vertices) == len(set(vertices)) == CELL_FORMAT[cell.family][0]
                 and all(_positive_id(v) and v in xyz for v in vertices),
                 "Invalid cell node incidence")
        cells[tag] = Cell(cell.family, vertices)
        center = _center([xyz[v] for v in vertices])
        cell_volumes = []
        for indices in _FACES[cell.family]:
            cycle = _cycle(tuple(vertices[i] for i in indices))
            try:
                cell_volumes.append(_face_volume(cycle, xyz, center))
            except ValueError as exc:
                raise ValueError(f"Cell {tag}: {exc}") from exc
            key = tuple(sorted(cycle))
            previous = incident.get(key)
            if previous is None:
                incident[key] = Face(cycle, tag, 0)
                continue
            _require(previous.c1 == 0, "Nonmanifold volume face with more than two owners")
            _require(_cycle(cycle[::-1]) == previous.nodes, "Internal face orientation mismatch")
            incident[key] = Face(previous.nodes, previous.c0, tag)
        volumes.append(fsum(cell_volumes))
    named = {}
    for name, rings in boundary_faces.items():
        for ring in rings:
            ring = tuple(ring)
            key = tuple(sorted(ring))
            face = incident.get(key)
            _require(face is not None and face.c1 == 0, f"{name} includes a face outside the exterior")
            _require(key not in named, "Exterior face assigned to more than one named boundary")
            _require(_cycle(ring) in (face.nodes, _cycle(face.nodes[::-1])),
                     "Boundary face node cycle does not match cell topology")
            named[key] = name
    groups = {name: [] for name in FACE_ZONES}
    for key, face in incident.items():
        if face.c1:
            groups["interior"].append(face)
        else:
            _require(key in named, "Exterior face missing a named boundary")
            groups[named[key]].append(face)
    _require(all(groups.values()), "Empty interior or named boundary zone")
    return BridgeMesh(xyz, cells, {name: tuple(rows) for name, rows in groups.items()}, fsum(volumes))


def _blocks(gmsh, dimension, entity=-1):
    types, ids, nodes = gmsh.model.mesh.getElements(dimension, entity)
    for typ, tags, flat in zip(types, ids, nodes):
        widths = GMSH_TYPES if dimension == 3 else {2: 3, 3: 4}
        _require(int(typ) in widths, f"Unsupported first-order element type {typ} in dimension {dimension}")
        family = widths[int(typ)]
        count = CELL_FORMAT[family][0] if dimension == 3 else family
        _require(len(flat) == count * len(tags), "Invalid Gmsh connectivity block")
        for i, tag in enumerate(tags):
            yield int(tag), family, tuple(map(int, flat[i*count:(i+1)*count]))


def read_gmsh(path, *, expected_sha256):
    """Read a fresh Gmsh session and independently integrate source cell volumes."""
    path = Path(path)
    _require(isinstance(expected_sha256, str) and _SHA256.fullmatch(expected_sha256),
             "Expected a 64-character source SHA-256")
    identity = _sha256(path)
    _require(identity == expected_sha256.lower(), "Gmsh source SHA-256 mismatch")
    with path.open("rb") as stream:
        _require(stream.readline(40).strip() == b"$MeshFormat"
                 and stream.readline(40).strip().split() in ([b"4.1", b"0", b"8"], [b"4.1", b"1", b"8"]),
                 "Expected double-precision Gmsh MSH 4.1")
    import gmsh

    _require(not gmsh.isInitialized(), "A fresh Gmsh session is required")
    gmsh.initialize([], readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        try:
            gmsh.open(str(path.resolve()))
        except Exception as exc:  # Gmsh's generated API raises plain Exception.
            raise ValueError(f"Gmsh could not read the MSH file: {exc}") from exc
        physical = [(dim, tag, gmsh.model.getPhysicalName(dim, tag))
                    for dim, tag in gmsh.model.getPhysicalGroups()]
        boundary_names = set(FACE_ZONES) - {"interior"}
        _require(Counter((dim, name) for dim, _, name in physical)
                 == Counter([(2, name) for name in boundary_names] + [(3, "fluid")]),
                 "Gmsh physical groups must declare exactly one fluid and all five named boundaries")
        fluid_tag = next(tag for dim, tag, _ in physical if dim == 3)
        regions = set(gmsh.model.getEntitiesForPhysicalGroup(3, fluid_tag))
        _require(regions == {tag for _, tag in gmsh.model.getEntities(3)}, "Unassigned Gmsh volume entity")
        tags, points, _ = gmsh.model.mesh.getNodes()
        _require(len(points) == 3 * len(tags), "Invalid Gmsh node coordinate block")
        xyz = {int(tag): tuple(map(float, points[3*i:3*(i+1)])) for i, tag in enumerate(tags)}
        _require(len(xyz) == len(tags), "Duplicate Gmsh node tags")
        cells = {}
        for tag, family, ring in _blocks(gmsh, 3):
            _require(tag not in cells, "Duplicate Gmsh volume element tag")
            cells[tag] = Cell(family, ring)
        groups = {}
        for dim, tag, name in physical:
            if dim == 2:
                groups[name] = [ring for entity in gmsh.model.getEntitiesForPhysicalGroup(dim, tag)
                                for _, _, ring in _blocks(gmsh, dim, int(entity))]
        mesh = build_mesh(xyz, cells, groups)
        native_volumes = gmsh.model.mesh.getElementQualities(list(cells), "volume")
        _require(len(native_volumes) == len(cells) and all(isfinite(v) and v > 0 for v in native_volumes),
                 "Gmsh reported a nonpositive or invalid cell volume")
        native_volume = fsum(native_volumes)
        _require(isclose(mesh.volume_m3, native_volume, rel_tol=1e-10),
                 "Cell-shell and Gmsh-integrated volume differ")
    finally:
        gmsh.finalize()
    _require(_sha256(path) == identity, "Gmsh source changed during read")
    return BridgeMesh(mesh.nodes, mesh.cells, mesh.faces, mesh.volume_m3, native_volume)


def _numbering(tags):
    return {tag: i for i, tag in enumerate(sorted(tags), 1)}


def _hex_line(values):
    return " ".join(format(value, "x") for value in values)


def write_fluent_ascii(path, mesh):
    """Write the native inward-to-c0 winding with unchanged SI double coordinates."""
    node_ids, cell_ids = _numbering(mesh.nodes), _numbering(mesh.cells)
    node_count, cell_count = len(node_ids), len(cell_ids)
    face_count = sum(map(len, mesh.faces.values()))
    with Path(path).open("x", encoding="ascii", newline="\n") as stream:
        stream.write('(0 "Gmsh MSH 4.1 bridge; coordinates in metres")\n(2 3)\n')
        stream.write(f"(10 (0 1 {node_count:x} 0 3))\n(10 (1 1 {node_count:x} 1 3)(\n")
        for tag in node_ids:
            stream.write(" ".join(format(value, ".17g") for value in mesh.nodes[tag]) + "\n")
        stream.write(f"))\n(12 (0 1 {cell_count:x} 0))\n(12 (2 1 {cell_count:x} 1 0)(\n")
        for tag in cell_ids:
            stream.write(f"{CELL_FORMAT[mesh.cells[tag].family][1]:x}\n")
        stream.write(f"))\n(13 (0 1 {face_count:x} 0))\n")
        first = 1
        for zone_id, (name, (code, _)) in enumerate(FACE_ZONES.items(), 3):
            faces = mesh.faces[name]
            last = first + len(faces) - 1
            stream.write(f"(13 ({zone_id:x} {first:x} {last:x} {code:x} 0)(\n")
            for face in faces:
                # Fluent's legacy reader takes c0 on the positive-normal side.
                # Keep the outward/c0-to-c1 cycle everywhere except on disk.
                ring = tuple(node_ids[v] for v in face.nodes[::-1])
                owners = (cell_ids[face.c0], cell_ids[face.c1] if face.c1 else 0)
                stream.write(_hex_line((len(ring), *ring, *owners)) + "\n")
            stream.write("))\n")
            first = last + 1
        stream.write("(45 (2 fluid fluid)())\n")
        for zone_id, (name, (_, kind)) in enumerate(FACE_ZONES.items(), 3):
            stream.write(f"(45 ({zone_id} {kind} {name})())\n")


def _section(stream, section, values, *, data=False):
    line = stream.readline().strip()
    match = re.fullmatch(r"\((\d+) \(([^)]+)\)(\(|\))", line)
    _require(match is not None and int(match[1]) == section
             and tuple(int(word, 16) for word in match[2].split()) == values
             and match[3] == ("(" if data else ")"), f"Invalid Fluent section {section} header")


def _close_section(stream):
    _require(stream.readline().strip() == "))", "Fluent data section did not close")


def audit_fluent_ascii(path, source_mesh):
    """Read the ASCII output independently and compare every point, face and owner."""
    path = Path(path)
    digest = _sha256(path)
    node_order, cell_order = sorted(source_mesh.nodes), sorted(source_mesh.cells)
    node_count, cell_count = len(node_order), len(cell_order)
    face_count = sum(map(len, source_mesh.faces.values()))
    centers = [None] + [_center([source_mesh.nodes[v] for v in source_mesh.cells[tag].nodes])
                        for tag in cell_order]
    cell_ids, target_volumes = _numbering(source_mesh.cells), [0.0] * (cell_count + 1)
    with path.open(encoding="ascii") as stream:
        _require(stream.readline().startswith('(0 "') and stream.readline().strip() == "(2 3)",
                 "Invalid Fluent 3D file header")
        _section(stream, 10, (0, 1, node_count, 0, 3))
        _section(stream, 10, (1, 1, node_count, 1, 3), data=True)
        xyz = {}
        for index, tag in enumerate(node_order, 1):
            point = tuple(map(float, stream.readline().split()))
            _require(point == source_mesh.nodes[tag], "Fluent node coordinates changed")
            xyz[index] = point
        _close_section(stream)
        _section(stream, 12, (0, 1, cell_count, 0))
        _section(stream, 12, (2, 1, cell_count, 1, 0), data=True)
        for tag in cell_order:
            _require(int(stream.readline(), 16) == CELL_FORMAT[source_mesh.cells[tag].family][1],
                     "Fluent cell type changed")
        _close_section(stream)
        _section(stream, 13, (0, 1, face_count, 0))
        start = 1
        counts = {}
        for zone_id, (name, (code, _)) in enumerate(FACE_ZONES.items(), 3):
            expected = source_mesh.faces[name]
            end = start + len(expected) - 1
            _section(stream, 13, (zone_id, start, end, code, 0), data=True)
            for face in expected:
                parts = tuple(int(word, 16) for word in stream.readline().split())
                _require(len(parts) in (6, 7) and parts[0] == len(parts)-3, "Invalid Fluent face row")
                ring, c0, c1 = parts[1:-2][::-1], parts[-2], parts[-1]
                _require(all(1 <= v <= node_count for v in ring) and
                         1 <= c0 <= cell_count and 0 <= c1 <= cell_count, "Invalid Fluent face references")
                observed = tuple(node_order[v-1] for v in ring)
                _require(_cycle(observed) == face.nodes and c0 == cell_ids[face.c0]
                         and c1 == cell_ids.get(face.c1, 0), "Fluent face winding or owner changed")
                target_volumes[c0] += _face_volume(ring, xyz, centers[c0])
                if c1:
                    target_volumes[c1] += _face_volume(ring[::-1], xyz, centers[c1])
            _close_section(stream)
            counts[name] = len(expected)
            start = end + 1
        names = [(2, "fluid", "fluid")]
        names.extend((zone_id, kind, name) for zone_id, (name, (_, kind)) in enumerate(FACE_ZONES.items(), 3))
        for zone_id, kind, name in names:
            _require(stream.readline().strip() == f"(45 ({zone_id} {kind} {name})())",
                     "Fluent zone label or boundary type changed")
        _require(not stream.read().strip(), "Unexpected trailing Fluent sections")
    target_volume = fsum(target_volumes)
    _require(isclose(target_volume, source_mesh.volume_m3, rel_tol=1e-12),
             "Fluent ASCII integrated volume differs from Gmsh shell volume")
    _require(_sha256(path) == digest, "Fluent mesh changed during audit")
    return {"status": "pass", "mesh_sha256": digest, "node_count": node_count, "cell_count": cell_count,
            "cell_families": dict(sorted(Counter(cell.family for cell in source_mesh.cells.values()).items())),
            "boundary_faces": {name: count for name, count in counts.items() if name != "interior"},
            "interior_faces": counts["interior"], "face_count": face_count,
            "source_volume_m3": source_mesh.volume_m3, "target_volume_m3": target_volume}


def convert(source_path, output_path, *, expected_sha256, manifest_path=None):
    source_path, output_path = Path(source_path), Path(output_path)
    _require(manifest_path is None or output_path.resolve() != Path(manifest_path).resolve(),
             "The Fluent mesh and manifest require distinct output paths")
    _require(not output_path.exists() and (manifest_path is None or not Path(manifest_path).exists()),
             "Refusing to overwrite a conversion artifact")
    mesh = read_gmsh(source_path, expected_sha256=expected_sha256)
    write_fluent_ascii(output_path, mesh)
    audit = audit_fluent_ascii(output_path, mesh)
    _require(_sha256(source_path) == expected_sha256.lower(), "Source changed during conversion")
    receipt = {
        "schema": "am11-gmsh-fluent-bridge-conversion/v1", "status": "pass",
        "source_file": source_path.name, "fluent_file": output_path.name,
        "source_sha256": expected_sha256.lower(), "fluent_sha256": audit["mesh_sha256"],
        "coordinate_unit": "m", "source_gmsh_volume_m3": mesh.gmsh_volume_m3,
        "node_count": audit["node_count"], "cell_count": audit["cell_count"],
        "cell_families": audit["cell_families"], "boundary_faces": audit["boundary_faces"],
        "source_volume_m3": audit["source_volume_m3"], "target_volume_m3": audit["target_volume_m3"],
        "topology_audit": audit,
    }
    if manifest_path is not None:
        with Path(manifest_path).open("x", encoding="utf8", newline="\n") as stream:
            json.dump(receipt, stream, ensure_ascii=False, allow_nan=False, indent=2)
            stream.write("\n")
    return receipt


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--expected-sha256", required=True)
    parser.add_argument("--manifest", type=Path)
    args = parser.parse_args(argv)
    try:
        report = convert(args.source, args.output, expected_sha256=args.expected_sha256, manifest_path=args.manifest)
    except (ImportError, OSError, RuntimeError, ValueError) as exc:
        parser.exit(2, f"{exc}\n")
    print(json.dumps(report, ensure_ascii=False, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
