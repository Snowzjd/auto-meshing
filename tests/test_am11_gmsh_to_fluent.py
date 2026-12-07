"""Offline AM-11-03 bridge geometry, Fluent serialization, and acceptance gates."""

from collections import Counter
from copy import deepcopy
import hashlib
import math
from pathlib import Path
import re
import sys

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "auto-meshing" / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from am11_gmsh_to_fluent import (  # noqa: E402
    Cell,
    audit_fluent_ascii,
    build_mesh,
    read_gmsh,
    write_fluent_ascii,
)
from am11_fluent_gates import public_evidence  # noqa: E402


@pytest.fixture
def mixed_data():
    # A unit hex and a unit-height triangular prism share the hex's x=1 face.
    nodes = {
        1: (0, 0, 0), 2: (1, 0, 0), 3: (1, 1, 0), 4: (0, 1, 0),
        5: (0, 0, 1), 6: (1, 0, 1), 7: (1, 1, 1), 8: (0, 1, 1),
        9: (2, 0.5, 0), 10: (2, 0.5, 1),
    }
    cells = {
        1: Cell("hex8", (1, 2, 3, 4, 5, 6, 7, 8)),
        2: Cell("prism6", (2, 9, 3, 6, 10, 7)),
    }
    faces = {
        "inlet": [(1, 4, 8, 5)],
        "outlet": [(9, 3, 7, 10)],
        "airfoil_wall": [(2, 9, 10, 6)],
        "top_bottom_wall": [(1, 2, 3, 4), (5, 6, 7, 8), (2, 9, 3), (6, 10, 7)],
        "side_walls": [(1, 2, 6, 5), (4, 3, 7, 8)],
    }
    return nodes, cells, faces


def centroid(ring, nodes):
    return tuple(math.fsum(nodes[node][i] for node in ring) / len(ring) for i in range(3))


def face_normal(ring, nodes):
    points = [nodes[node] for node in ring]
    return tuple(
        math.fsum(
            (a[(i + 1) % 3] - b[(i + 1) % 3]) * (a[(i + 2) % 3] + b[(i + 2) % 3])
            for a, b in zip(points, points[1:] + points[:1])
        )
        for i in range(3)
    )


def owner_projection(ring, c0, c1, nodes, centers):
    target = centers[c1] if c1 else centroid(ring, nodes)
    return math.fsum(normal * (end - begin) for normal, end, begin in
                     zip(face_normal(ring, nodes), target, centers[c0]))


def ascii_face_rows(text):
    zone_names = {
        int(zone, 16): name.strip('"')
        for zone, name in re.findall(r"\(45\s*\(([0-9a-f]+)\s+\S+\s+([^\s)]+)", text)
    }
    for header, payload in re.findall(r"\(13\s*\(([^)]*)\)\s*\((.*?)\)\s*\)", text, re.S):
        zone_id, first, last, zone_type, arity = [int(word, 16) for word in header.split()]
        rows = payload.strip().splitlines()
        assert len(rows) == last - first + 1
        for row in rows:
            values = [int(word, 16) for word in row.split()]
            if arity == 0:
                size, *values = values
            else:
                size = arity
            assert size in (3, 4) and len(values) == size + 2
            yield zone_names[zone_id], zone_type, tuple(values[:-2]), *values[-2:]


def test_mixed_mesh_constructs_outward_owner_to_neighbor_faces(mixed_data):
    _, _, expected = mixed_data
    mesh = build_mesh(*mixed_data)
    assert len(mesh.nodes) == 10 and len(mesh.cells) == 2
    assert set(mesh.faces) == {*expected, "interior"}
    assert len(mesh.faces["interior"]) == 1
    centers = {ident: centroid(cell.nodes, mesh.nodes) for ident, cell in mesh.cells.items()}
    for name, faces in mesh.faces.items():
        assert faces
        for face in faces:
            assert face.c0 > 0 and face.c0 != face.c1
            assert bool(face.c1) == (name == "interior")
            assert owner_projection(face.nodes, face.c0, face.c1, mesh.nodes, centers) > 0
    for name, rings in expected.items():
        assert {frozenset(face.nodes) for face in mesh.faces[name]} == {frozenset(ring) for ring in rings}


def test_ascii_serialization_uses_fluent_native_winding_and_preserves_zones(tmp_path, mixed_data):
    mesh = build_mesh(*mixed_data)
    path = tmp_path / "mixed.msh"
    write_fluent_ascii(path, mesh)
    text = path.read_text(encoding="ascii")
    assert "(2 3)" in text
    assert re.search(r"^\(12\s", text, re.M)
    disk_faces = list(ascii_face_rows(text))
    centers = {ident: centroid(cell.nodes, mesh.nodes) for ident, cell in mesh.cells.items()}
    assert Counter(item[0] for item in disk_faces) == {
        "interior": 1, "inlet": 1, "outlet": 1, "airfoil_wall": 1,
        "top_bottom_wall": 4, "side_walls": 2,
    }
    assert {name: zone_type for name, zone_type, *_ in disk_faces} == {
        "interior": 2, "inlet": 10, "outlet": 5, "airfoil_wall": 3,
        "top_bottom_wall": 3, "side_walls": 3,
    }
    # Fluent V221 stores c1-to-c0 rings. The application-side rings are outward
    # from c0 toward c1; the writer must bridge the two explicit conventions.
    for name, _, ring, c0, c1 in disk_faces:
        assert owner_projection(ring, c0, c1, mesh.nodes, centers) < 0
        assert any(frozenset(face.nodes) == frozenset(ring) and (face.c0, face.c1) == (c0, c1)
                   for face in mesh.faces[name])
    audit = audit_fluent_ascii(path, mesh)
    assert (audit["node_count"], audit["cell_count"], audit["face_count"]) == (10, 2, 10)
    assert audit["source_volume_m3"] == pytest.approx(1.5)
    assert audit["target_volume_m3"] == pytest.approx(1.5)


@pytest.mark.parametrize("problem", ["family", "reversed_cell", "unknown_node", "missing_boundary"])
def test_rejects_invalid_source_topology(mixed_data, problem):
    nodes, cells, faces = mixed_data
    if problem == "family":
        cells[2] = Cell("prism15", cells[2].nodes)
    elif problem == "reversed_cell":
        cells[2] = Cell("prism6", (2, 3, 9, 6, 7, 10))
    elif problem == "unknown_node":
        cells[2] = Cell("prism6", (2, 9, 3, 6, 999, 7))
    else:
        faces["side_walls"].pop()
    with pytest.raises(ValueError):
        build_mesh(nodes, cells, faces)


def test_ascii_audit_rejects_single_face_ring_reversal(tmp_path, mixed_data):
    mesh = build_mesh(*mixed_data)
    path = tmp_path / "mixed.msh"
    write_fluent_ascii(path, mesh)
    text = path.read_text(encoding="ascii")
    face_block = re.search(r"\(13\s*\(([^)]*)\)\s*\((.*?)\)\s*\)", text, re.S)
    arity = int(face_block[1].split()[-1], 16)
    payload = face_block[2]
    ring_line = next(line for line in payload.splitlines() if line.strip())
    words = ring_line.split()
    start = 0 if arity else 1
    size = arity or int(words[0], 16)
    words[start:start + size] = reversed(words[start:start + size])
    shifted = payload.replace(ring_line, " ".join(words), 1)
    path.write_text(text[:face_block.start(2)] + shifted + text[face_block.end(2):], encoding="ascii")
    with pytest.raises(ValueError):
        audit_fluent_ascii(path, mesh)


def test_source_hash_mismatch_rejects_before_opening_mesh(tmp_path):
    path = tmp_path / "changed.msh"
    path.write_bytes(b"$MeshFormat\n4.1 0 8\n$EndMeshFormat\n")
    stale_sha = hashlib.sha256(path.read_bytes()).hexdigest()
    path.write_bytes(path.read_bytes() + b"\n")
    with pytest.raises(ValueError, match=r"(?i)sha|hash|identity"):
        read_gmsh(path, expected_sha256=stale_sha)


def test_public_evidence_blocks_nested_machine_data():
    row = {"status": "limited", "mesh": {"file": "bridge-final.msh.h5", "sha256": "0" * 64}}
    assert public_evidence(row) == row
    for private in ("Q" + ":/" + "run/mesh.msh.h5", "\\\\host" + "\\share" + "\\mesh.msh.h5"):
        invalid = deepcopy(row)
        invalid["mesh"]["file"] = private
        with pytest.raises(ValueError, match="local path"):
            public_evidence(invalid)


@pytest.fixture
def gate_data():
    digest = "2" * 64
    kinds = {"inlet": "velocity-inlet", "outlet": "pressure-outlet", "airfoil_wall": "wall",
             "top_bottom_wall": "wall", "side_walls": "wall"}
    face_counts = {"inlet": 1000, "outlet": 1000, "airfoil_wall": 5900,
                   "top_bottom_wall": 4338, "side_walls": 2500}
    layers = {name: {"faces": face_counts[name], "verified_full_stack_faces": face_counts[name],
                     "violated_faces": 0, "unknown_faces": 0}
              for name in kinds if kinds[name] == "wall"}
    native = {
        "version": "2022 R1", "mesh_path_verified": True, "mesh_check_completed": True,
        "cells": 108450, "cell_zones": 1, "minimum_orthogonal_quality": .15,
        "maximum_skewness": .85, "maximum_aspect_ratio": 20.0, "minimum_volume_m3": 1e-17,
        "total_volume_m3": 1.79744e-8,
        "face_zones": {name: {"type": kind} for name, kind in kinds.items()},
    }
    hdf = {
        "status": "pass", "mesh_sha256": digest, "cell_count": 108450, "node_count": 87720,
        "cell_families": {"hex": 53150, "prism": 55300}, "fluid_components": 1,
        "boundary_faces": face_counts, "wall_sequence_check": {"groups": layers},
        "topology_identity": {"status": "pass", "source_native_volume_m3": 1.79744e-8},
    }
    safety = {
        "independent_reopen": True, "conversion_sha256_verified": True,
        "mesh_identity_verified": True, "resource_guard_verified": True, "all_jobs_clean": True,
    }
    return native, hdf, digest, safety


def verdict(data):
    from am11_bridge_verify import evaluate_bridge_gates

    native, hdf, digest, safety = data
    return evaluate_bridge_gates(native, hdf, mesh_sha256=digest, safety=safety)["status"]


def test_bridge_gate_accepts_mixed_mesh_and_threshold_equality(gate_data):
    assert verdict(gate_data) == "accepted"


@pytest.mark.parametrize(("field", "value", "status"), [
    ("minimum_orthogonal_quality", .10, "limited"),
    ("minimum_orthogonal_quality", .09999, "rejected"),
    ("maximum_skewness", .850001, "limited"),
    ("maximum_skewness", None, "limited"),
    ("minimum_volume_m3", 0, "rejected"),
    ("mesh_check_completed", False, "rejected"),
])
def test_bridge_quality_gate_requires_independent_native_metrics(gate_data, field, value, status):
    gate_data[0][field] = value
    assert verdict(gate_data) == status


def test_bridge_gate_does_not_accept_partial_six_layer_coverage(gate_data):
    hdf = gate_data[1]
    wall = hdf["wall_sequence_check"]["groups"]["airfoil_wall"]
    wall["verified_full_stack_faces"] -= 1
    wall["violated_faces"] = 1
    assert verdict(gate_data) == "limited"


def test_bridge_gate_rejects_unverified_converted_bytes_or_cleanup(gate_data):
    assert verdict(gate_data) == "accepted"
    for field in ("conversion_sha256_verified", "mesh_identity_verified", "all_jobs_clean"):
        changed = deepcopy(gate_data)
        changed[3][field] = False
        assert verdict(changed) == "rejected"


@pytest.mark.parametrize("failure", ["topology", "volume", "boundary_type"])
def test_bridge_gate_rejects_changed_geometry_or_semantics(gate_data, failure):
    native, hdf, _, _ = gate_data
    if failure == "topology":
        hdf["topology_identity"]["status"] = "fail"
    elif failure == "volume":
        native["total_volume_m3"] *= 1000
    else:
        native["face_zones"]["inlet"]["type"] = "wall"
    assert verdict(gate_data) == "rejected"


def test_native_mesh_only_export_checks_actual_paths_and_census(tmp_path):
    from am11_bridge_verify import inspect_mesh_export

    case = tmp_path / "bridge-intermediate.cas.h5"
    mesh = tmp_path / "bridge-final.msh.h5"
    case.write_bytes(b"solver-case")
    mesh.write_bytes(b"meshing-native")
    text = f"""Executable Path: {tmp_path.as_posix()}/v221/ntbin/fluent.exe
> /file/read-mesh "{case.as_posix()}"
Reading a case file as a mesh file results in loss of boundary conditions.
Reading "{case.as_posix()}" ...
nodes: 87720
faces: 305069
cells: 108450
> /file/write-mesh "{mesh.as_posix()}"Writing "{mesh.as_posix()}" ...
writing 6 face zones
writing 1 cell zones
done.
> /exit yes
Transcript Stop Time: captured
"""
    observed = inspect_mesh_export(text, case, mesh)
    assert observed["mesh_sha256"] == hashlib.sha256(mesh.read_bytes()).hexdigest()
    assert not observed["case_solution_settings_carried_over"]
    with pytest.raises(ValueError, match="expected files"):
        inspect_mesh_export(text, case.with_name("other.cas.h5"), mesh)
    with pytest.raises(ValueError, match="cells census"):
        inspect_mesh_export(text.replace("cells: 108450", "cells: 108449"), case, mesh)
