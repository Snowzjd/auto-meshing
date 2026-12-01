"""Synthetic native-schema input for the AM-04-02 strict layer checker."""
from collections import defaultdict
from pathlib import Path
import sys

import h5py
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "auto-meshing/scripts"))

from inspect_cht_mesh import SPECS, inspect_cht_mesh


def _fixture(defect=None):
    depths = (0., .000100, .000220, .000364)
    if defect == "first":
        depths = (0., .000110, .000230, .000374)
    elif defect == "third":
        depths = (0., .000100, .000220, .000380)
    elif defect == "fourth":
        depths += (.0005368,)
    layer_count = len(depths) - 1
    xyz = [(x, y, z) for d in depths for x in (0., .04) for y, z in
           ((d, d), (.01-d, d), (.01-d, .01-d), (d, .01-d))]
    zones = defaultdict(list)
    rows = {}

    def add(nodes, owner, zone="fluid_interior"):
        key = frozenset(nodes)
        if key in rows:
            rows[key][1].append(owner)
        else:
            row = (tuple(nodes), [owner])
            rows[key] = row
            zones[zone].append(row)

    wall_names = ("fluid_zmin", "fluid_ymax", "fluid_zmax", "fluid_solid_interface")
    cell = 0
    for i, name in enumerate(wall_names):
        j = (i + 1) % 4
        for root in ((i, i + 4, j + 4), (i, j + 4, j)):
            for layer in range(layer_count):
                cell += 1
                lower = [u + layer * 8 for u in root]
                upper = [u + 8 for u in lower]
                add(lower, cell, name if layer == 0 else "fluid_interior")
                add(upper, cell)
                for u, v in zip(lower, lower[1:] + lower[:1]):
                    zone = "fluid_interior"
                    if (u % 8 < 4) == (v % 8 < 4):
                        zone = "inlet" if u % 8 < 4 else "outlet"
                    add([u, v, v + 8, u + 8], cell, zone)
    core = cell + 1
    end_offset = layer_count * 8
    for _, owners in zones["fluid_interior"]:
        if len(owners) == 1:
            owners.append(core)
    add([end_offset + i for i in range(4)], core, "inlet")
    add([end_offset + i for i in range(4, 8)], core, "outlet")
    core_types = [7]
    if defect in ("core_wedge", "bad_end_owner", "ambiguous_core"):
        wedge = core + 1
        # A physical wedge branches from the first z-min third-layer cap.
        # Its lateral quads and far cap abut the residual core. It reaches
        # the outlet end edge through a lateral quad shared with that core.
        base = [end_offset + i for i in (0, 4, 5)]
        rows[frozenset(base)][1][-1] = wedge
        top = list(range(len(xyz), len(xyz) + 3))
        shift = .0001 if defect == "ambiguous_core" else .01
        for u in base:
            x, y, z = xyz[u]
            xyz.append((x + (shift if x == 0 else -shift), y, z + .0005))
        faces_of_wedge = [top, *([u, v, q, p] for u, v, p, q in
                                        zip(base, base[1:] + base[:1], top, top[1:] + top[:1]))]
        for face in faces_of_wedge:
            add(face, wedge)
            add(face, core)
        if defect == "bad_end_owner":
            # The inlet remains globally linked through other core faces
            # but its reassigned owner has no path around the inlet edges.
            zones["inlet"][-1][1][0] = wedge
        core_types.append(6)
    solid = cell + len(core_types) + 1
    for _, owners in zones["fluid_solid_interface"]:
        owners.insert(0, solid)
        if defect == "fluid_c0":
            owners.reverse()
    # Two solid wedges share the extrusion of the interface diagonal (3, 4).
    right, left = solid, solid + 1
    solid_owner_index = 1 if defect == "fluid_c0" else 0
    zones["fluid_solid_interface"][1][1][solid_owner_index] = left
    a, b, c, d = range(len(xyz), len(xyz) + 4)
    xyz.extend((x, -.002, z) for x, z in ((0., 0.), (0., .01), (.04, 0.), (.04, .01)))
    for zone, nodes, owner in (
        ("solid_xmax", (4, 7, d, c), right),
        ("solid_xmin", (0, 3, b, a), left),
        ("solid_zmax", (3, 7, d, b), right),
        ("solid_zmin", (0, 4, c, a), left),
        ("solid_ymin", (b, d, c), right),
        ("solid_ymin", (b, c, a), left),
    ):
        zones[zone].append((nodes, [owner]))
    zones["solid_interior"].append(((3, 4, c, b), [left, right]))

    if defect == "duplicate":
        zones["fluid_ymax"].append(zones["fluid_ymax"][0])
    elif defect == "missing":
        zones["fluid_zmax"].pop()
    elif defect == "solid_owner":
        zones["fluid_solid_interface"][0][1][1] = left
    elif defect == "unknown":
        row = next(row for row in zones["fluid_interior"] if len(row[0]) == 4)
        row[1].remove(1)
        row[1].append(core)
    elif defect == "coincident_ids":
        name = "fluid_zmin"
        nodes, owners = zones[name][0]
        xyz.append(xyz[nodes[0]])
        zones[name][0] = ((len(xyz) - 1, *nodes[1:]), owners)
    ct = [6] * cell + core_types + [6, 6]
    return xyz, dict(zones), ct


def _hdf(path, defect=None):
    xyz, zones, types = _fixture(defect)
    nodes, nn, c0, c1, table = [], [], [], [], []
    for zone_id, (name, rows) in enumerate(zones.items(), 47):
        start = len(nn) + 1
        for cycle, owners in rows:
            nodes.extend(u + 1 for u in cycle)
            nn.append(len(cycle))
            c0.append(owners[0])
            c1.append(owners[1] if len(owners) == 2 else 0)
        table.append((name, zone_id, start, len(nn), SPECS.get(name, (2,))[0], 0, 0, 0))
    with h5py.File(path, "x") as h:
        m = h.create_group("meshes/1")
        m.attrs.update(dimension=3, version=2, units="mm", nodeOffset=0,
                       faceOffset=0, cellOffset=0, nodeCount=len(xyz),
                       faceCount=len(nn), cellCount=len(types))
        h["settings/Version"] = b"22.1"
        h["settings/Cortex Variables"] = b"(meshing-to-solver-scaling-factor 0.001)"
        h["settings/Thread Variables"] = b"(39 (19 solid solid)) (39 (72 fluid fluid))"

        def zone_table(name, rows, columns):
            group = m.create_group(name)
            group.attrs["nZones"] = len(rows)
            values = list(zip(*rows))
            group["name"] = ";".join(values[0]).encode()
            for label, values_by_zone in zip(columns, values[1:]):
                group[label] = values_by_zone

        zone_table("faces/zoneTopology", table,
                   ("id", "minId", "maxId", "zoneType", "faceType", "childZoneId", "shadowZoneId"))
        zone_table("cells/zoneTopology", [("solid", 19, len(types)-1, len(types), 0),
                                        ("fluid", 72, 1, len(types)-2, 0)],
                   ("id", "minId", "maxId", "childZoneId"))

        def section(name, data, size):
            dataset = m.create_dataset(name, data=data)
            dataset.attrs.update(minId=1, maxId=size)

        section("nodes/coords/1", np.asarray(xyz) * 1000, len(xyz))
        for side, data in (("c0", c0), ("c1", c1)):
            section(f"faces/{side}/1", data, len(nn))
            m[f"faces/{side}"].attrs["nSections"] = 1
        node_section = m.create_group("faces/nodes/1")
        node_section.attrs.update(minId=1, maxId=len(nn))
        node_section["nodes"], node_section["nnodes"] = nodes, nn
        m["faces/nodes"].attrs["nSections"] = 1
        type_section = m.create_group("cells/ctype/1")
        type_section.attrs.update(minId=1, maxId=len(types), elementType=0)
        type_section["cell-types"] = types
        m["cells/ctype"].attrs["nSections"] = 1
    return path


def test_synthetic_fixture_has_physical_two_owner_interface(tmp_path):
    result = inspect_cht_mesh(_hdf(tmp_path / "mesh.msh.h5"))
    assert result["passed"], result["checks"]
    assert result["interfaces"]["cross_region_faces"] == 2


@pytest.fixture
def bound_cad(tmp_path, monkeypatch):
    from am0402_layers import scaffold

    paths = tuple(tmp_path / name for name in ("cad.scdoc", "gate.json", "native.json", "reopen.scscript"))
    for path in paths:
        path.write_text(path.name, encoding="utf-8")

    def gate(cad, report_path):
        assert cad == scaffold.source(paths[0])
        assert Path(report_path) == paths[1]
        return tuple(scaffold.source(p) for p in paths[1:])

    monkeypatch.setattr(scaffold, "load_gate", gate)
    return paths[:2]


@pytest.mark.parametrize("owner_order", [None, "fluid_c0"])
def test_three_wedges_from_either_fluid_owner_and_normal_not_slanted(tmp_path, bound_cad, owner_order):
    from am0402_layers import inspect_layers

    path = _hdf(tmp_path / "mesh.msh.h5", owner_order)
    report = inspect_layers(path, *bound_cad)
    assert report["strict_pass"], report
    assert report["status"] == "passed"
    assert report["recovered_wedges"] == report["expected_wedges"] == 24
    assert report["recovered_third_caps"] == 8
    assert len(report["source"]["sha256"]) == 64
    wall = report["walls"]["fluid_solid_interface"]
    assert wall["counts_by_status"] == {"passed": 2, "failed": 0, "needs_review": 0}
    assert wall["area_m2_by_status"]["passed"] == pytest.approx(.0004)
    face = wall["faces"][0]
    assert face["chain"][0]["cell_id"] == 19
    assert face["chain"][-1]["next_cell_id"] == 25
    assert list(face["vertices"].values())[0]["node_ids"] == [4, 12, 20, 28]
    assert [s["max"] for s in wall["vertex_heights_m"]] == pytest.approx([.0001, .00012, .000144])
    assert wall["vertex_total_m"]["min"] == pytest.approx(.000364)


@pytest.mark.parametrize(("defect", "height_key"), [("first", "layer_1_height"), ("third", "layer_3_height")])
def test_rejects_wrong_vertex_height(tmp_path, bound_cad, defect, height_key):
    from am0402_layers import inspect_layers

    report = inspect_layers(_hdf(tmp_path / "mesh.msh.h5", defect), *bound_cad)
    assert report["status"] == "failed"
    assert not report["strict_pass"]
    walls = report["walls"]
    assert all(wall["counts_by_status"]["failed"] == 2 for wall in walls.values())
    assert all(face["height_violations"][height_key] == 3 for wall in walls.values() for face in wall["faces"])


def test_unresolved_wedge_is_unknown(tmp_path, bound_cad):
    from am0402_layers import inspect_layers

    report = inspect_layers(_hdf(tmp_path / "mesh.msh.h5", "unknown"), *bound_cad)
    assert report["status"] == "needs_review"
    assert not report["strict_pass"]
    assert report["unknowns_by_face"]["unresolved_wedge_faces"] == 1


@pytest.mark.parametrize(("defect", "reason"), [
    ("duplicate", "invalid_wall_triangle"),
    ("missing", "wall_count_or_area_incomplete"),
    ("solid_owner", "invalid_wall_owners"),
    ("coincident_ids", "unpaired_root_edge_not_at_end"),
])
def test_rejects_coverage_or_owner_failure(tmp_path, bound_cad, defect, reason):
    from am0402_layers import inspect_layers

    report = inspect_layers(_hdf(tmp_path / "mesh.msh.h5", defect), *bound_cad)
    assert report["status"] == "failed"
    assert not report["strict_pass"]
    assert reason in report["topology_errors_by_face"]


@pytest.mark.parametrize("unsupported", ["shadow", "SI"])
def test_unverified_schema_fails_closed(tmp_path, bound_cad, unsupported):
    from am0402_layers import inspect_layers

    path = _hdf(tmp_path / "mesh.msh.h5")
    with h5py.File(path, "r+") as h:
        mesh = h["meshes/1"]
        if unsupported == "shadow":
            mesh["faces/zoneTopology/shadowZoneId"][0] = 152
        else:
            mesh.attrs["units"] = "m"
    report = inspect_layers(path, *bound_cad)
    assert report["status"] == "needs_review"
    assert not report["strict_pass"]
    assert unsupported.lower() in report["scope_reason"].lower()


def test_cli_writes_exclusive_report(tmp_path, bound_cad):
    import json
    from am0402_layers import main

    mesh = _hdf(tmp_path / "mesh.msh.h5")
    out = tmp_path / "layers.json"
    argv = [str(mesh), "--cad", str(bound_cad[0]), "--cad-report", str(bound_cad[1]), "--out", str(out)]
    assert main(argv) == 0
    first = out.read_bytes()
    assert json.loads(first)["strict_pass"] is True
    with pytest.raises(SystemExit) as exc:
        main(argv)
    assert exc.value.code == 2
    assert out.read_bytes() == first


@pytest.mark.parametrize(("variant", "status", "reason"), [
    ("fourth", "failed", "fourth_layer_continuation"),
    ("core_wedge", "passed", None),
    ("bad_end_owner", "failed", "third_cap_not_joined_to_core_end"),
    ("ambiguous_core", "needs_review", "ambiguous_prism_after_third_layer"),
])
def test_exact_depth_and_local_end_fan(tmp_path, bound_cad, variant, status, reason):
    from am0402_layers import inspect_layers

    mesh = _hdf(tmp_path / "mesh.msh.h5", variant)
    assert inspect_cht_mesh(mesh)["passed"]
    report = inspect_layers(mesh, *bound_cad)
    assert report["status"] == status, (report["topology_errors_by_face"], report["unknowns_by_face"])
    assert report["recovered_wedges"] == 24
    if reason is not None:
        key = "unknowns_by_face" if status == "needs_review" else "topology_errors_by_face"
        assert reason in report[key]
    if variant == "fourth":
        assert report["topology_errors_by_face"][reason] == 8
    if variant == "bad_end_owner":
        assert "disconnected_remaining_fluid_core" not in report["global_errors"]


def test_exact_cell_name_type_pairs(tmp_path, bound_cad):
    from am0402_layers import inspect_layers

    mesh = _hdf(tmp_path / "mesh.msh.h5")
    with h5py.File(mesh, "r+") as h:
        h["meshes/1/cells/zoneTopology/name"][()] = b"fluid;solid"
        h["settings/Thread Variables"][()] = b"(39 (19 solid fluid)) (39 (72 fluid solid))"
    assert inspect_cht_mesh(mesh)["passed"]
    report = inspect_layers(mesh, *bound_cad)
    assert report["status"] == "needs_review"
    assert "name/type pairs" in report["scope_reason"]


def test_missing_hdf_link_audit_returns_review(tmp_path, bound_cad, monkeypatch):
    from am0402_layers import inspect_layers

    mesh = _hdf(tmp_path / "mesh.msh.h5")
    monkeypatch.setattr(h5py.File, "visititems_links", None)
    report = inspect_layers(mesh, *bound_cad)
    assert report["status"] == "needs_review"
    assert "h5py lacks visititems_links" in report["scope_reason"]


def test_wrong_height_image_swapped_during_snapshot_copy(tmp_path, bound_cad, monkeypatch):
    from am0402_layers import inspect_layers

    mesh = _hdf(tmp_path / "mesh.msh.h5")
    replacement = _hdf(tmp_path / "incorrect.msh.h5", "first")
    original_open = Path.open
    read_count = 0

    def swapped_open(path, *args, **kwargs):
        nonlocal read_count
        if path == mesh and args == ("rb",):
            read_count += 1
            if read_count == 2:
                return original_open(replacement, *args, **kwargs)
        return original_open(path, *args, **kwargs)

    monkeypatch.setattr(Path, "open", swapped_open)
    report = inspect_layers(mesh, *bound_cad)
    assert report["status"] == "needs_review"
    assert report["scope_reason"] == "Private snapshot does not match original mesh identity"
    assert "read_image" not in report


def test_both_readers_keep_same_image_during_original_replacement(tmp_path, bound_cad, monkeypatch):
    import am0402_layers as layers

    mesh = _hdf(tmp_path / "mesh.msh.h5")
    replacement = _hdf(tmp_path / "incorrect.msh.h5", "first")
    saved = tmp_path / "saved.msh.h5"
    native_reader = layers.inspect_cht_mesh

    def swapped_inspector(path):
        assert path != mesh
        mesh.replace(saved)
        replacement.replace(mesh)
        try:
            assert native_reader(mesh)["passed"]
            return native_reader(path)
        finally:
            mesh.replace(replacement)
            saved.replace(mesh)

    monkeypatch.setattr(layers, "inspect_cht_mesh", swapped_inspector)
    report = layers.inspect_layers(mesh, *bound_cad)
    assert report["strict_pass"]
    assert report["source"]["sha256"] == report["read_image"]["sha256"]
    assert report["walls"]["fluid_solid_interface"]["vertex_heights_m"][0]["max"] == pytest.approx(.0001)
