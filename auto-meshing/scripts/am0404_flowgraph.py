"""AM-04-04 offline comparison of a frozen flow-path contract and synthetic observations.

Node IDs are local to each dataset. Region labels name frozen spatial
anchors. Segment labels name individual edges, including parallel edges.
Connectivity is undirected. Directed vectors describe geometry and port
roles only. Sections are independent observations in each ordered
segment's station coordinate. Nothing here extracts a graph from a mesh.
"""

import argparse
import json
import math
from pathlib import Path
import sys

from am0403_curved import DISTANCE_EPS_MM, TOTAL_MM, cross, dot, number, vector

INPUT_SCHEMA = "am0404.flowgraph-input.v1"
OUTPUT_SCHEMA = "am0404.flowgraph-report.v1"


def label(value, name):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{name} must be a nonempty label")
    return value


def indexed(items, key):
    if not isinstance(items, list):
        raise ValueError(f"records indexed by {key} must be a list")
    result = {}
    for item in items:
        entry = label(item[key], key)
        if entry in result:
            raise ValueError(f"duplicate {key}: {entry}")
        result[entry] = item
    return result


def positive(value, name, allow_zero=False):
    value = number(value, name)
    if value < 0 or (value == 0 and not allow_zero):
        raise ValueError(f"{name} must be {'nonnegative' if allow_zero else 'positive'}")
    return value


def direction(value, name):
    value = vector(value, name)
    if abs(math.hypot(*value) - 1) > 1e-9:
        raise ValueError(f"{name} must be a unit vector")
    return value


def angle(a, b):
    return math.atan2(math.hypot(*cross(a, b)), dot(a, b))


def reverse(value):
    return tuple(-component for component in value)


def measure(data):
    """Validate and normalize a graph and its independent geometric measurements."""
    nodes = indexed(data["nodes"], "id")
    regions = indexed(data["nodes"], "region")
    if not nodes:
        raise ValueError("nodes cannot be empty")
    positions = {region: vector(node["position_mm"], "node position_mm")
                 for region, node in regions.items()}
    segments = {}
    for name, edge in indexed(data["segments"], "label").items():
        ends = edge["nodes"]
        if not isinstance(ends, list) or len(ends) != 2 or any(end not in nodes for end in ends):
            raise ValueError(f"invalid endpoints for {name}")
        segments[name] = {
            "ends": tuple(nodes[end]["region"] for end in ends),
            "length": positive(edge["length_mm"], "length_mm"),
            "start": direction(edge["start_direction"], "start_direction"),
            "end": direction(edge["end_direction"], "end_direction"),
        }
    ports = {}
    for name, port in indexed(data["ports"], "label").items():
        if port["role"] not in ("inlet", "outlet") or port["node"] not in nodes:
            raise ValueError(f"invalid role or node for port {name}")
        ports[name] = {
            "region": nodes[port["node"]]["region"],
            "role": port["role"],
            "position": vector(port["position_mm"], "port position_mm"),
            "normal": direction(port["normal"], "port normal"),
            "area": positive(port["area_mm2"], "port area_mm2", allow_zero=True),
        }
    sections = {}
    for name, section in indexed(data["sections"], "label").items():
        segment = section["segment"]
        station = positive(section["station_mm"], "station_mm")
        if segment not in segments or not station < segments[segment]["length"]:
            raise ValueError(f"section {name} must lie inside a known segment")
        if type(section["crossings"]) is not int or section["crossings"] < 0:
            raise ValueError(f"invalid crossing count for {name}")
        sections[name] = {
            "segment": segment,
            "station": station,
            "position": vector(section["position_mm"], "section position_mm"),
            "normal": direction(section["normal"], "section normal"),
            "area": positive(section["area_mm2"], "section area_mm2", allow_zero=True),
            "clearance": positive(section["min_clearance_mm"], "min_clearance_mm", allow_zero=True),
            "crossings": section["crossings"],
        }
    return {"nodes": positions, "segments": segments, "ports": ports, "sections": sections}


def components(graph):
    neighbors = {node: set() for node in graph["nodes"]}
    for edge in graph["segments"].values():
        a, b = edge["ends"]
        neighbors[a].add(b)
        neighbors[b].add(a)
    remaining = set(neighbors)
    parts = []
    while remaining:
        start = remaining.pop()
        pending = [start]
        found = [start]
        while pending:
            node = pending.pop()
            for adjacent in neighbors[node] & remaining:
                remaining.remove(adjacent)
                pending.append(adjacent)
                found.append(adjacent)
        parts.append(sorted(found))
    return {"components": sorted(parts),
            "cycle_rank": len(graph["segments"]) - len(neighbors) + len(parts)}


def compare_names(kind, expected, observed, violations):
    for name in sorted(expected.keys() - observed.keys()):
        violations.append({"code": f"missing_{kind}", "label": name})
    for name in sorted(observed.keys() - expected.keys()):
        violations.append({"code": f"unexpected_{kind}", "label": name})
    return sorted(expected.keys() & observed.keys())


def compare_geometry(kind, name, wanted, actual, tolerances, violations):
    if math.dist(wanted["position"], actual["position"]) > tolerances["position"]:
        violations.append({"code": f"{kind}_position", "label": name})
    if angle(wanted["normal"], actual["normal"]) > tolerances["angle"]:
        violations.append({"code": f"{kind}_normal", "label": name})
    if (actual["area"] <= 0
            or abs(wanted["area"] - actual["area"]) > wanted["area"] * tolerances["area"]):
        violations.append({"code": f"{kind}_area", "label": name})


def turn_angle(graph, join, first, second):
    away = []
    for label in (first, second):
        if label not in graph["segments"]:
            return None
        segment = graph["segments"][label]
        a, b = segment["ends"]
        if a == b or join not in (a, b):
            return None
        away.append(segment["start"] if a == join else reverse(segment["end"]))
    return angle(reverse(away[0]), away[1])


def throat_profile(sections, names):
    before, throat, after = (sections[name] for name in names)
    return (
        before["segment"] == throat["segment"] == after["segment"]
        and before["station"] < throat["station"] < after["station"]
        and 0 < throat["area"] < min(before["area"], after["area"])
    )


def aligned_section(reference, measured, expected, observed):
    """Convert observed station/normal to the reference orientation if reversed."""
    name = reference["segment"]
    if measured["segment"] != name or name not in observed["segments"]:
        return measured
    wanted_ends = expected["segments"][name]["ends"]
    actual_segment = observed["segments"][name]
    if wanted_ends[0] != wanted_ends[1] and actual_segment["ends"] == wanted_ends[::-1]:
        return {**measured, "station": actual_segment["length"] - measured["station"],
                "normal": reverse(measured["normal"])}
    return measured


def validate(document):
    """Compare supplied synthetic topology and geometric measurements to one contract."""
    if (document["schema"] != INPUT_SCHEMA or document["origin"] != "synthetic"
            or document["units"] != "mm"):
        raise ValueError("expected v1 synthetic coordinates in mm and areas in mm²")
    contract = document["contract"]
    expected = measure(contract)
    observed = measure(document["observed"])
    config = contract["tolerances"]
    tolerances = {key: positive(config[field], field) for key, field in (
        ("position", "position_mm"), ("angle", "angle_rad"),
        ("area", "area_relative"), ("station", "station_mm"),
        ("length", "length_mm"), ("clearance", "clearance_mm"),
    )}
    if tolerances["angle"] >= math.pi or tolerances["area"] >= 1:
        raise ValueError("angle tolerance must be below pi and relative area tolerance below 1")
    gap_min = 2 * TOTAL_MM + positive(contract["gap_margin_mm"], "gap_margin_mm", allow_zero=True)
    if not expected["segments"]:
        raise ValueError("contract requires at least one flow segment")
    if len(components(expected)["components"]) != 1:
        raise ValueError("contract must describe one connected flow domain")
    inlets = {port["region"] for port in expected["ports"].values() if port["role"] == "inlet"}
    outlets = {port["region"] for port in expected["ports"].values() if port["role"] == "outlet"}
    if not inlets or not outlets or not any(a != b for a in inlets for b in outlets):
        raise ValueError("contract requires an inlet and outlet on distinct reachable regions")
    if any(port["area"] <= 0 for port in expected["ports"].values()):
        raise ValueError("contract requires positive-area ports")
    if {section["segment"] for section in expected["sections"].values()} != expected["segments"].keys():
        raise ValueError("each contract segment requires a section")
    if any(section["area"] <= 0 or section["clearance"] <= gap_min + DISTANCE_EPS_MM
           or section["crossings"] != 1 for section in expected["sections"].values()):
        raise ValueError("contract sections require positive area, clearance and one traversal")

    violations = []
    snapshots = {name: components(graph) for name, graph in (("expected", expected), ("observed", observed))}
    if snapshots["observed"] != snapshots["expected"]:
        violations.append({"code": "components_or_cycle_rank"})

    for name in compare_names("region", expected["nodes"], observed["nodes"], violations):
        if math.dist(expected["nodes"][name], observed["nodes"][name]) > tolerances["position"]:
            violations.append({"code": "region_position", "label": name})
    for name in compare_names("segment", expected["segments"], observed["segments"], violations):
        wanted, actual = expected["segments"][name], observed["segments"][name]
        if sorted(wanted["ends"]) != sorted(actual["ends"]):
            violations.append({"code": "segment_endpoints", "label": name})
            continue
        if abs(wanted["length"] - actual["length"]) > tolerances["length"]:
            violations.append({"code": "segment_length", "label": name})
        actual_start, actual_end = actual["start"], actual["end"]
        if wanted["ends"] != actual["ends"]:
            actual_start, actual_end = reverse(actual_end), reverse(actual_start)
        if (angle(wanted["start"], actual_start) > tolerances["angle"]
                or angle(wanted["end"], actual_end) > tolerances["angle"]):
            violations.append({"code": "segment_directions", "label": name})

    for name in compare_names("port", expected["ports"], observed["ports"], violations):
        wanted, actual = expected["ports"][name], observed["ports"][name]
        if wanted["region"] != actual["region"] or wanted["role"] != actual["role"]:
            violations.append({"code": "port_region_or_role", "label": name})
        compare_geometry("port", name, wanted, actual, tolerances, violations)

    aligned_sections = {}
    section_measurements = {}
    for name in compare_names("section", expected["sections"], observed["sections"], violations):
        wanted = expected["sections"][name]
        actual = aligned_section(wanted, observed["sections"][name], expected, observed)
        aligned_sections[name] = actual
        section_measurements[name] = {
            "expected_station_mm": wanted["station"], "observed_station_mm": actual["station"],
            "expected_area_mm2": wanted["area"], "observed_area_mm2": actual["area"],
            "expected_clearance_mm": wanted["clearance"], "observed_clearance_mm": actual["clearance"],
            "observed_segment": actual["segment"], "observed_crossings": actual["crossings"],
        }
        if wanted["segment"] != actual["segment"] or actual["crossings"] != 1:
            violations.append({"code": "section_traversal", "label": name})
        if abs(wanted["station"] - actual["station"]) > tolerances["station"]:
            violations.append({"code": "section_station", "label": name})
        compare_geometry("section", name, wanted, actual, tolerances, violations)
        if abs(wanted["clearance"] - actual["clearance"]) > tolerances["clearance"]:
            violations.append({"code": "section_clearance", "label": name})
        if actual["clearance"] <= gap_min + DISTANCE_EPS_MM:
            violations.append({"code": "section_insufficient_layer_gap", "label": name})

    turns = {}
    for name, entry in indexed(contract.get("turns", []), "label").items():
        join = label(entry["region"], "turn region")
        first = label(entry["from_segment"], "from_segment")
        second = label(entry["to_segment"], "to_segment")
        target = positive(entry["angle_rad"], "turn angle_rad")
        reference = turn_angle(expected, join, first, second)
        if first == second or target > math.pi or reference is None or abs(reference - target) > 1e-8:
            raise ValueError(f"invalid frozen turn {name}")
        actual = turn_angle(observed, join, first, second)
        turns[name] = {"expected_rad": target, "observed_rad": actual}
        if actual is None or abs(actual - target) > tolerances["angle"]:
            violations.append({"code": "turn_angle", "label": name})

    throat_profiles = {}
    for name, entry in indexed(contract.get("throats", []), "label").items():
        names = (entry["before_section"], entry["throat_section"], entry["after_section"])
        if not all(section in expected["sections"] for section in names) or not throat_profile(expected["sections"], names):
            raise ValueError(f"invalid frozen throat profile {name}")
        bound = all(section in aligned_sections
                    and aligned_sections[section]["segment"] == expected["sections"][section]["segment"]
                    and aligned_sections[section]["crossings"] == 1 for section in names)
        matches = bound and throat_profile(aligned_sections, names)
        throat_profiles[name] = {"sections": names, "outcome": "pass" if matches else "fail"}
        if not matches:
            violations.append({"code": "throat_profile", "label": name})

    return {
        "schema": OUTPUT_SCHEMA,
        "stage": "offline_preparation",
        "origin": "synthetic",
        "scope": "supplied_flow_multigraph_and_section_measurements",
        "outcome": "fail" if violations else "pass",
        "topology": snapshots,
        "turns": turns,
        "sections": section_measurements,
        "throat_profiles": throat_profiles,
        "required_gap_mm": gap_min,
        "violations": violations,
        "native_graph_extraction": "missing",
        "native_verification": "missing",
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="synthetic contract and observation JSON")
    args = parser.parse_args(argv)
    try:
        report = validate(json.loads(args.input.read_text(encoding="utf-8")))
        print(json.dumps(report, indent=2, allow_nan=False))
    except (OSError, ValueError, KeyError, TypeError) as exc:
        print(f"Invalid synthetic input: {exc}", file=sys.stderr)
        return 2
    return 1 if report["violations"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
