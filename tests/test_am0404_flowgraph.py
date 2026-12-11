"""Test the graph comparator on independent synthetic records and counterexamples."""

from copy import deepcopy
import math
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "auto-meshing/scripts"))
import am0404_flowgraph as flowgraph

X = [1, 0, 0]
Y = [0, 1, 0]
NEG_X = [-1, 0, 0]


def node(identity, region, pos):
    return {"id": identity, "region": region, "position_mm": pos}


def segment(label, a, b, length, heading=X):
    return {"label": label, "nodes": [a, b], "length_mm": length,
            "start_direction": heading, "end_direction": heading}


def port(label, node_id, pos, normal, role="outlet"):
    return {"label": label, "node": node_id, "role": role,
            "position_mm": pos, "normal": normal, "area_mm2": 2.0}


def section(label, edge, station, pos, heading=X, area=2.0, clearance=1.5):
    return {"label": label, "segment": edge, "station_mm": station,
            "position_mm": pos, "normal": heading,
            "area_mm2": area, "min_clearance_mm": clearance, "crossings": 1}


def fixture(kind="split"):
    before, middle, after = [0, 0, 0], [4, 0, 0], [4, 3, 0]
    data = {
        "nodes": [node("n0", "upstream", before), node("n1", "junction", middle),
                  node("n2", "north", after)],
        "segments": [segment("inlet_leg", "n0", "n1", 4.0),
                     segment("north_leg", "n1", "n2", 3.0, Y)],
        "ports": [port("inlet", "n0", before, NEG_X, "inlet"), port("north_out", "n2", after, Y)],
        "sections": [section("in_cut", "inlet_leg", 2, [2, 0, 0]),
                     section("north_cut", "north_leg", 1, [4, 1, 0], Y)],
    }
    if kind == "split":
        data["nodes"].append(node("n3", "east", [8, 0, 0]))
        data["segments"].append(segment("east_leg", "n1", "n3", 4.0))
        data["ports"].append(port("east_out", "n3", [8, 0, 0], X))
        data["sections"].append(section("east_cut", "east_leg", 2, [6, 0, 0]))
    elif kind == "contraction":
        data = {
            "nodes": [node("n0", "upstream", before), node("n1", "downstream", [8, 0, 0])],
            "segments": [segment("duct", "n0", "n1", 8.0)],
            "ports": [port("inlet", "n0", before, NEG_X, "inlet"), port("outlet", "n1", [8, 0, 0], X)],
            "sections": [section("before", "duct", 2, [2, 0, 0]),
                         section("throat", "duct", 4, middle, area=1.0, clearance=0.95),
                         section("after", "duct", 6, [6, 0, 0])],
        }
    contract = {**deepcopy(data), "gap_margin_mm": 0.01, "tolerances": {
        "position_mm": 0.01, "angle_rad": 0.02, "area_relative": 0.05,
        "station_mm": 0.01, "length_mm": 0.01, "clearance_mm": 0.02,
    }}
    if kind == "bend":
        contract["turns"] = [{"label": "corner", "region": "junction", "from_segment": "inlet_leg",
                              "to_segment": "north_leg", "angle_rad": math.pi / 2}]
    if kind == "contraction":
        contract["throats"] = [{"label": "local_contraction", "before_section": "before",
                                "throat_section": "throat", "after_section": "after"}]
    return {
        "schema": "am0404.flowgraph-input.v1",
        "origin": "synthetic",
        "units": "mm",
        "contract": contract,
        "observed": deepcopy(data),
    }


def codes(result):
    return {item["code"] for item in result["violations"]}


@pytest.mark.parametrize("kind", ["split", "bend", "contraction"])
def test_matching_cases_and_different_local_ids(kind):
    doc = fixture(kind)
    actual = doc["observed"]
    for entry in actual["nodes"]:
        entry["id"] = "readback-" + entry["id"]
    for entry in actual["segments"]:
        entry["nodes"] = ["readback-" + node for node in entry["nodes"]]
    for entry in actual["ports"]:
        entry["node"] = "readback-" + entry["node"]
    report = flowgraph.validate(doc)
    assert report["outcome"] == "pass"
    assert report["native_graph_extraction"] == "missing"
    assert report["native_verification"] == "missing"
    assert report["topology"]["observed"]["cycle_rank"] == 0


def test_undirected_segment_order_and_section_orientation():
    doc = fixture("contraction")
    actual = doc["observed"]
    edge = actual["segments"][0]
    edge["nodes"].reverse()
    edge["start_direction"] = edge["end_direction"] = NEG_X
    for plane in actual["sections"]:
        plane["station_mm"] = edge["length_mm"] - plane["station_mm"]
        plane["normal"] = NEG_X
    assert flowgraph.validate(doc)["outcome"] == "pass"


def test_port_swap_keeps_graph_but_changes_anchored_identity():
    doc = fixture()
    a, b = doc["observed"]["ports"][1:]
    a["label"], b["label"] = b["label"], a["label"]
    result = flowgraph.validate(doc)
    assert result["topology"]["expected"] == result["topology"]["observed"]
    assert {"port_region_or_role", "port_position", "port_normal"} <= codes(result)


def test_blocked_branch_is_disconnected():
    doc = fixture()
    doc["observed"]["segments"].pop()
    doc["observed"]["sections"].pop()
    result = flowgraph.validate(doc)
    assert {"missing_segment", "missing_section", "components_or_cycle_rank"} <= codes(result)
    assert ["east"] in result["topology"]["observed"]["components"]


@pytest.mark.parametrize("kind", ["bypass", "parallel", "self_loop"])
def test_unexpected_extra_edge_increases_cycle_rank(kind):
    doc = fixture()
    ends = {"bypass": ("n0", "n3"), "parallel": ("n0", "n1"),
            "self_loop": ("n1", "n1")}[kind]
    doc["observed"]["segments"].append(segment("hidden_edge", *ends, 2.0))
    result = flowgraph.validate(doc)
    assert {"unexpected_segment", "components_or_cycle_rank"} <= codes(result)
    assert result["topology"]["observed"]["cycle_rank"] == 1


def test_unexpected_island_is_recorded():
    doc = fixture()
    doc["observed"]["nodes"].append(node("n9", "island", [10, 0, 0]))
    result = flowgraph.validate(doc)
    assert {"unexpected_region", "components_or_cycle_rank"} <= codes(result)
    assert ["island"] in result["topology"]["observed"]["components"]


def test_same_topology_but_missing_throat():
    doc = fixture("contraction")
    throat = doc["observed"]["sections"][1]
    throat.update(area_mm2=2.0, min_clearance_mm=1.5)
    result = flowgraph.validate(doc)
    assert result["topology"]["expected"] == result["topology"]["observed"]
    assert {"throat_profile", "section_area"} <= codes(result)


def test_same_topology_but_no_bend():
    doc = fixture("bend")
    doc["observed"]["segments"][1].update(start_direction=X, end_direction=X)
    result = flowgraph.validate(doc)
    assert result["topology"]["expected"] == result["topology"]["observed"]
    assert result["turns"]["corner"]["observed_rad"] == pytest.approx(0)
    assert {"turn_angle", "segment_directions"} <= codes(result)


def test_throat_gap_and_blocked_traversal_are_independent_violations():
    doc = fixture("contraction")
    doc["observed"]["sections"][1].update(min_clearance_mm=0.738, crossings=0)
    result = flowgraph.validate(doc)
    assert result["required_gap_mm"] == pytest.approx(0.738)
    assert {"section_insufficient_layer_gap", "section_traversal"} <= codes(result)


def test_parallel_edges_pass_when_individually_contract_bound():
    doc = fixture()
    for dataset in (doc["contract"], doc["observed"]):
        dataset["segments"].append(segment("north_parallel", "n1", "n2", 3.5, Y))
        dataset["sections"].append(section("parallel_cut", "north_parallel", 1, [4.1, 1, 0], Y))
    result = flowgraph.validate(doc)
    assert result["outcome"] == "pass"
    assert result["topology"]["observed"]["cycle_rank"] == 1


def test_reject_duplicate_observed_labels_and_native_claims():
    doc = fixture()
    doc["observed"]["ports"].append(doc["observed"]["ports"][0])
    with pytest.raises(ValueError, match="duplicate label"):
        flowgraph.validate(doc)
    doc = fixture()
    doc["origin"] = "fresh_native"
    with pytest.raises(ValueError, match="synthetic"):
        flowgraph.validate(doc)

def test_contract_requires_each_segment_to_have_an_independent_section():
    doc = fixture()
    doc["contract"]["sections"].pop()
    with pytest.raises(ValueError, match="each contract segment"):
        flowgraph.validate(doc)


def test_empty_flow_reference_cannot_pass_by_matching_itself():
    doc = fixture()
    for dataset in (doc["contract"], doc["observed"]):
        dataset["nodes"] = dataset["nodes"][:1]
        dataset["ports"] = dataset["ports"][:1]
        dataset["segments"] = []
        dataset["sections"] = []
    with pytest.raises(ValueError, match="at least one flow segment"):
        flowgraph.validate(doc)


@pytest.mark.parametrize("role", ["inlet", "outlet"])
def test_reference_must_connect_inlet_to_outlet(role):
    doc = fixture()
    for port_record in doc["contract"]["ports"]:
        port_record["role"] = role
    with pytest.raises(ValueError, match="inlet and outlet"):
        flowgraph.validate(doc)


def test_disconnected_reference_is_invalid_even_when_observation_matches():
    doc = fixture()
    for dataset in (doc["contract"], doc["observed"]):
        dataset["nodes"].append(node("n9", "contract_island", [15, 0, 0]))
    with pytest.raises(ValueError, match="one connected flow domain"):
        flowgraph.validate(doc)


def test_coincident_reference_port_anchors_do_not_prove_through_flow():
    doc = fixture("contraction")
    doc["contract"]["ports"][1]["node"] = "n0"
    with pytest.raises(ValueError, match="distinct reachable regions"):
        flowgraph.validate(doc)
