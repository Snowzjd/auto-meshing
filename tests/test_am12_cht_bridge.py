"""Offline checks for the AM-12 multidomain and periodic Fluent bridge."""

from collections import Counter, defaultdict
from copy import deepcopy
import json
import math
from pathlib import Path
import re
import sys

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "auto-meshing" / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from am11_fluent_gates import public_evidence  # noqa: E402
from am12_cht_bridge import audit_fluent_ascii, build_mesh, write_fluent_ascii  # noqa: E402


@pytest.fixture
def contract():
    # Two layers per domain, with deliberately noncontiguous original IDs.
    sections = [[11 + 3 * (4 * z + i) for i in range(4)] for z in range(7)]
    coordinates = ((0, 0), (2, 0), (2, 1), (0, 1))
    nodes = {tag: (*xy, z) for z, tags in enumerate(sections) for tag, xy in zip(tags, coordinates)}
    order = ("cold", "cold", "plate", "plate", "hot", "hot")
    tags = (120, 5, 89, 23, 47, 111)
    cells = [{"id": tag, "type": "hex8", "node_ids": sections[z] + sections[z + 1],
              "domain": domain} for z, (tag, domain) in enumerate(zip(tags, order))]
    boundary_faces = {
        "inlet_cold": [sections[0][::-1]],
        "outlet_hot": [sections[-1]],
        "interface_cold_plate": [sections[2]],
        "interface_hot_plate": [sections[4][::-1]],
        "repeat_source": [],
        "repeat_target": [],
    }
    for z, domain in enumerate(order):
        a, b, c, d = sections[z]
        e, f, g, h = sections[z + 1]
        sides = boundary_faces.setdefault(f"walls_{domain}", [])
        sides.extend(((a, e, h, d), (b, c, g, f)))
        if domain == "cold":
            boundary_faces["repeat_source"].append((a, b, f, e))
            boundary_faces["repeat_target"].insert(0, (c, d, h, g))
        else:
            sides.extend(((a, b, f, e), (c, d, h, g)))

    return {
        "nodes": nodes, "cells": cells, "boundary_faces": boundary_faces,
        "domains": [{"name": name, "kind": kind}
                    for name, kind in (("cold", "fluid"), ("plate", "solid"), ("hot", "fluid"))],
        "interfaces": {
            "interface_cold_plate": {"left_domain": "cold", "right_domain": "plate", "conformal": True},
            "interface_hot_plate": {"left_domain": "plate", "right_domain": "hot", "conformal": True},
        },
        "periodic_pairs": {
            "repeat": {"domain": "cold", "source_boundary": "repeat_source", "target_boundary": "repeat_target",
                       "transform": {"kind": "translation", "vector_m": [0, 1, 0]}, "tolerance_m": 1e-9},
        },
        "ports": {"inlet_cold": {"domain": "cold", "role": "inlet"},
                  "outlet_hot": {"domain": "hot", "role": "pressure_outlet"}},
    }


def _mean(points):
    points = list(points)
    return tuple(math.fsum(axis) / len(points) for axis in zip(*points))


def _normal_projection(ring, nodes, start, end):
    points = [nodes[tag] for tag in ring]
    normal = tuple(
        math.fsum(
            (a[(i + 1) % 3] - b[(i + 1) % 3]) * (a[(i + 2) % 3] + b[(i + 2) % 3])
            for a, b in zip(points, points[1:] + points[:1])
        )
        for i in range(3)
    )
    return math.fsum(n * (hi - lo) for n, lo, hi in zip(normal, start, end))


def _data_sections(text, section):
    pattern = rf"\({section}\s*\(([^)]*)\)\s*\((.*?)\)\s*\)"
    for header, data in re.findall(pattern, text, re.S):
        yield tuple(int(word, 16) for word in header.split()), data.strip().splitlines()


def _zone_sections(text):
    return {int(zone): (kind, name.strip('"')) for zone, kind, name in
            re.findall(r"\(45\s*\(([0-9]+)\s+(\S+)\s+([^\s)]+)", text)}


def _disk_mesh(text):
    zones = _zone_sections(text)
    [((_, start, stop, _, dimension), points)] = list(_data_sections(text, 10))
    assert dimension == 3 and len(points) == stop - start + 1
    nodes = {i: tuple(map(float, point.split())) for i, point in enumerate(points, start)}
    cells_by_zone = {}
    for zone, first, last, *_ in (
        tuple(int(word, 16) for word in header.split())
        for header in re.findall(r"\(12\s*\(([^)]*)\)", text)
    ):
        if zone:
            kind, name = zones[zone]
            assert name not in cells_by_zone
            cells_by_zone[name] = kind, set(range(first, last + 1))
    faces = {}
    for (zone, first, last, code, arity), rows in _data_sections(text, 13):
        assert len(rows) == last - first + 1
        for face_id, row in enumerate(rows, first):
            words = tuple(int(word, 16) for word in row.split())
            size, *values = (arity, *words) if arity else words
            assert len(values) == size + 2
            faces[face_id] = (zones[zone][1], code, tuple(values[:-2]), *values[-2:])
    return zones, nodes, cells_by_zone, faces


def test_application_cycles_are_outward_from_the_correct_owners(contract):
    data = build_mesh(**contract)
    centers = {tag: _mean(data.nodes[node] for node in cell.nodes) for tag, cell in data.cells.items()}
    assert len(data.nodes) == 28 and len(data.cells) == 6
    assert data.domains == {"cold": "fluid", "plate": "solid", "hot": "fluid"}
    for name, rows in data.faces.items():
        assert rows
        for face in rows:
            end = centers[face.c1] if face.c1 else _mean(data.nodes[node] for node in face.nodes)
            assert _normal_projection(face.nodes, data.nodes, centers[face.c0], end) > 0
            if name.startswith("interior-"):
                owner = name.removeprefix("interior-")
                assert data.cell_domains[face.c0] == data.cell_domains[face.c1] == owner
            elif name.startswith("interface_"):
                assert face.c0 and face.c1
                assert data.domains[data.cell_domains[face.c0]] == "fluid"
                assert data.domains[data.cell_domains[face.c1]] == "solid"
            else:
                assert face.c0 and not face.c1


def test_fluent_file_preserves_two_sided_walls_and_translation_bijection(tmp_path, contract):
    data = build_mesh(**contract)
    target = tmp_path / "bridge.msh"
    write_fluent_ascii(target, data)
    text = target.read_text(encoding="ascii")
    zones, nodes, cell_zones, faces = _disk_mesh(text)
    assert max(zones) > 9  # Section 45 decimal IDs must agree with hexadecimal 12/13/18 IDs.
    assert set(nodes.values()) == set(contract["nodes"].values())
    assert {name: kind for name, (kind, _) in cell_zones.items()} == data.domains
    owner_domain = {}
    for name, (_, interval) in cell_zones.items():
        assert len(interval) == 2 and not interval.intersection(owner_domain)
        owner_domain.update(dict.fromkeys(interval, name))
    assert set(owner_domain) == set(range(1, 7))

    counts = Counter(name for name, *_ in faces.values())
    assert counts == {**{label: len(f) for label, f in contract["boundary_faces"].items()},
                      "interior-cold": 1, "interior-plate": 1, "interior-hot": 1}
    nodes_by_id = defaultdict(set)
    for _, _, ring, c0, c1 in faces.values():
        for owner in (c0, c1):
            if owner:
                nodes_by_id[owner].update(ring)
    centers = {owner: _mean(nodes[node] for node in ring) for owner, ring in nodes_by_id.items()}
    for name, code, ring, c0, c1 in faces.values():
        # The Fluent 3D legacy disk ring is c1-to-c0, the reverse of
        # application-side c0-to-c1 and of an exterior outward normal.
        end = centers[c1] if c1 else _mean(nodes[node] for node in ring)
        assert _normal_projection(ring, nodes, centers[c0], end) < 0
        if name in contract["interfaces"]:
            assert code == 3 and c0 > 0 and c1 > 0
            assert owner_domain[c0] in {"cold", "hot"} and owner_domain[c1] == "plate"
        if name.startswith("interior-"):
            assert code == 2 and owner_domain[c0] == owner_domain[c1] == name.removeprefix("interior-")
        if name.startswith("repeat_"):
            assert code == {"repeat_source": 12, "repeat_target": 8}[name] and c1 == 0

    [((first, last, source_zone, target_zone), pairs)] = list(_data_sections(text, 18))
    assert last - first + 1 == len(pairs) == 2
    assert zones[source_zone][1] == "repeat_source" and zones[target_zone][1] == "repeat_target"
    source_faces, target_faces = set(), set()
    for row in pairs:
        source, shadow = (int(word, 16) for word in row.split())
        source_faces.add(source)
        target_faces.add(shadow)
        assert faces[source][0] == "repeat_source" and faces[shadow][0] == "repeat_target"
        source_nodes = {tuple(a+b for a, b in zip(nodes[tag], (0, 1, 0))) for tag in faces[source][2]}
        assert source_nodes == {nodes[tag] for tag in faces[shadow][2]}
    assert len(source_faces) == len(target_faces) == 2

    report = audit_fluent_ascii(target, data)
    assert report["status"] == "pass"
    assert report["node_count"] == 28 and report["cell_count"] == 6
    assert report["face_count"] == sum(counts.values())
    assert report["source_volume_m3"] == pytest.approx(12.)
    assert report["target_volume_m3"] == pytest.approx(12.)
    for name, (kind, interval) in cell_zones.items():
        zone = report["domain_zones"][name]
        assert zone["kind"] == kind and zone["cell_count"] == 2
        assert set(range(zone["first_cell"], zone["last_cell"] + 1)) == interval
        assert zone["source_volume_m3"] == pytest.approx(4.)
        assert zone["target_volume_m3"] == pytest.approx(4.)
    assert set(report["interfaces"]) == set(contract["interfaces"])
    assert set(report["periodic_pairs"]) == set(contract["periodic_pairs"])
    assert public_evidence(json.loads(json.dumps(report))) == report


@pytest.mark.parametrize("defect", [
    "same_domain", "reverse_cycle", "omit_interface", "omit_exterior",
    "periodic_offset", "periodic_missing_face", "periodic_rotation",
])
def test_rejects_interface_and_periodic_contract_defects(contract, defect):
    if defect == "same_domain":
        contract["interfaces"]["interface_cold_plate"]["right_domain"] = "cold"
    elif defect == "reverse_cycle":
        contract["boundary_faces"]["interface_cold_plate"][0] = contract["boundary_faces"]["interface_cold_plate"][0][::-1]
    elif defect == "omit_interface":
        contract["boundary_faces"].pop("interface_cold_plate")
    elif defect == "omit_exterior":
        contract["boundary_faces"]["walls_cold"].pop()
    elif defect == "periodic_offset":
        contract["periodic_pairs"]["repeat"]["transform"]["vector_m"] = [0, 1.02, 0]
    elif defect == "periodic_rotation":
        contract["periodic_pairs"]["repeat"]["transform"] = {
            "kind": "rotation", "axis_point_m": [0, 0, 0], "axis_dir": [0, 0, 1], "angle_deg": 90,
        }
    else:
        contract["boundary_faces"]["repeat_target"].pop()
    with pytest.raises(ValueError):
        build_mesh(**contract)


def test_one_fluid_without_a_solid_retains_internal_and_periodic_faces(tmp_path, contract):
    contract["cells"] = contract["cells"][:2]
    contract["domains"] = contract["domains"][:1]
    contract["interfaces"] = {}
    contract["ports"].pop("outlet_hot")
    keep = {"inlet_cold", "interface_cold_plate", "walls_cold", "repeat_source", "repeat_target"}
    contract["boundary_faces"] = {name: rows for name, rows in contract["boundary_faces"].items() if name in keep}
    contract["boundary_faces"]["end_wall"] = contract["boundary_faces"].pop("interface_cold_plate")
    referenced = {tag for row in contract["cells"] for tag in row["node_ids"]}
    contract["nodes"] = {tag: point for tag, point in contract["nodes"].items() if tag in referenced}
    data = build_mesh(**contract)
    target = tmp_path / "fluid.msh"
    write_fluent_ascii(target, data)

    report = audit_fluent_ascii(target, data)
    assert report["status"] == "pass"
    assert set(report["domain_zones"]) == {"cold"}
    assert len(data.faces["interior-cold"]) == 1 and not report["interfaces"]
    assert set(report["periodic_pairs"]) == {"repeat"}


def test_solver_pairing_mode_preserves_verified_periodic_face_map(tmp_path, contract):
    data = build_mesh(**contract, native_periodic=False)
    target = tmp_path / "solver-pairing.msh"
    write_fluent_ascii(target, data)
    text = target.read_text(encoding="ascii")

    assert not list(_data_sections(text, 18))
    _, _, _, faces = _disk_mesh(text)
    for name, code, _, c0, c1 in faces.values():
        if name.startswith("repeat_"):
            assert code == 3 and c0 and not c1
    report = audit_fluent_ascii(target, data)
    assert report["status"] == "pass"
    assert set(report["periodic_pairs"]) == {"repeat"}
    assert len(data.periodic["repeat"]["face_keys"]) == 2


@pytest.mark.parametrize("tamper", [
    "reverse_wall_winding", "remove_shadow_owner", "repeat_periodic_face", "move_node_without_renumbering",
])
def test_ascii_readback_detects_corrupt_winding_owners_and_periodicity(tmp_path, contract, tamper):
    data = build_mesh(**contract)
    target = tmp_path / "bridge.msh"
    write_fluent_ascii(target, data)
    text = target.read_text(encoding="ascii")
    if tamper == "move_node_without_renumbering":
        block = next(re.finditer(r"\(10\s*\(([^)]*)\)\s*\((.*?)\)\s*\)", text, re.S))
        line = block[2].strip().splitlines()[0]
        x, y, z = line.split()
        payload = block[2].replace(line, f"{float(x)+0.01} {y} {z}", 1)
    elif tamper == "repeat_periodic_face":
        block = re.search(r"\(18\s*\(([^)]*)\)\s*\((.*?)\)\s*\)", text, re.S)
        first, last = block[2].strip().splitlines()
        assert first != last
        payload = block[2].replace(last, first, 1)
    else:
        zones = _zone_sections(text)
        block = next(match for match in re.finditer(r"\(13\s*\(([^)]*)\)\s*\((.*?)\)\s*\)", text, re.S)
                     if zones[int(match[1].split()[0], 16)][1] == "interface_cold_plate")
        [line] = block[2].strip().splitlines()
        words = line.split()
        arity = int(block[1].split()[-1], 16)
        if tamper == "remove_shadow_owner":
            words[-1] = "0"
        else:
            start = 0 if arity else 1
            words[start:-2] = reversed(words[start:-2])
        payload = block[2].replace(line, " ".join(words), 1)
    target.write_text(text[:block.start(2)] + payload + text[block.end(2):], encoding="ascii")
    with pytest.raises(ValueError):
        audit_fluent_ascii(target, data)


def test_public_evidence_rejects_private_nested_receipt_values():
    public = {"status": "accepted", "source_mesh": {"artifact": "bench.msh", "sha256": "a" * 64}}
    assert public_evidence(public) == public
    for path in ("Q" + ":/" + "private/bench.msh", chr(92) * 2 + "host" + chr(92) + "share"):
        corrupted = deepcopy(public)
        corrupted["source_mesh"]["artifact"] = path
        with pytest.raises(ValueError, match="local path"):
            public_evidence(corrupted)
