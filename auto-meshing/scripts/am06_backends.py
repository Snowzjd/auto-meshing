"""Versioned AM-06 offline contracts for native observations supplied as data."""

import argparse
import json
import sys
from pathlib import Path

from am05_engine import ContractError, finite, fingerprint, is_hash, nonblank, read_json, require

SCHEMA = "am06-observation/v1"
CASE_CONTRACT = "am06-candidate/v1"
UNIT_TO_M = {"m": 1.0, "mm": 0.001, "cm": 0.01, "um": 0.000001}
MAX_CELLS = 1_000_000


def metric(name, definition, reference, coverage, units, direction, bounds, families, threshold=None):
    return dict(native_name=name, definition=definition, reference=reference, coverage=coverage,
                units=units, direction=direction, physical_bounds=bounds, families=families,
                default_threshold=threshold)


BACKENDS = {
    "gmsh": {
        "version": "4.15.2",
        "candidate_workflow": "CAD and physical groups; first-order volume elements",
        "format": "gmsh-msh-4.1",
        "families": ["tet4", "hex8", "prism6"],
        "configured_profile": "gmsh-4.15.2-first-order-affine-candidate",
        "metrics": {
            "minSJ": metric(
                "minSJ", "Per-element minimum scaled Jacobian reported by getElementQualities",
                "Gmsh 4.15.2 element-specific reference map",
                "minimum_of_getElementQualities_minSJ_over_all_elements", "1", "at_least",
                [-1, 1], ["tet4", "hex8", "prism6"],
            ),
            "minSICN": metric(
                "minSICN", "Per-element minimum signed inverse condition number reported by getElementQualities",
                "Gmsh 4.15.2 element-specific reference map and metric normalization",
                "minimum_of_getElementQualities_minSICN_over_all_elements", "1", "at_least",
                [-1, 1], ["tet4", "hex8", "prism6"],
            ),
        },
    },
    "fluent": {
        "version": "2022 R1",
        "candidate_workflow": "Native Meshing reference workflow; supported-family subset for this contract",
        "format": "fluent-msh-h5",
        "families": ["tet4", "hex8", "prism6"],
        "configured_profile": "fluent-2022-r1-oq-candidate",
        "metrics": {
            "orthogonal_quality": metric(
                "Orthogonal Quality",
                "Fluent cell orthogonality for hex8; minimum of orthogonality and one minus skewness for tet4/prism6",
                "Fluent 2022 R1 cell faces, normals, centroids and neighboring cell centroids",
                "minimum_of_native_cell_orthogonal_quality_over_all_cells", "1", "at_least",
                [0, 1], ["tet4", "hex8", "prism6"], 0.1,
            ),
        },
    },
    "openfoam": {
        "version": "Foundation 13",
        "candidate_workflow": "snappyHexMesh and independent checkMesh; affine subset for this contract",
        "format": "openfoam-polymesh",
        "families": ["hex8", "prism6"],
        "configured_profile": "openfoam-foundation-13-checkmesh-internal-faces-candidate",
        "metrics": {
            "max_nonorthogonality": metric(
                "Face non-orthogonality maximum",
                "Maximum angle between the oriented internal face area vector and owner-to-neighbor centroid vector",
                "OpenFOAM Foundation 13 finite-volume owner/neighbour face geometry",
                "maximum_over_all_internal_faces_boundary_faces_excluded", "deg", "at_most",
                [0, 180], ["hex8", "prism6"],
            ),
        },
    },
}


def outcome(status, detail):
    return dict(status=status, detail=detail)


def yes_or_unknown(value, passed, unknown):
    if value is True:
        return outcome("pass", passed)
    if value is False:
        return outcome("fail", unknown)
    return outcome("unknown", unknown)


def threshold_profile(spec, thresholds, key):
    floor = spec["default_threshold"]
    if key not in thresholds:
        source = "contract_floor" if floor is not None else "unconfirmed"
        return dict(spec, threshold=floor, threshold_source=source)
    requested = thresholds[key]
    low, high = spec["physical_bounds"]
    if not finite(requested) or not low <= requested <= high:
        return dict(spec, threshold=None, threshold_source="invalid_candidate",
                    requested_threshold=requested if finite(requested) else None)
    if floor is not None and requested < floor:
        return dict(spec, threshold=floor, threshold_source="contract_floor",
                    requested_threshold=requested)
    return dict(spec, threshold=requested, threshold_source="declared_candidate")


def metric_result(spec, observation, family_set, sample_count, profile):
    details = dict(spec, profile=profile)
    threshold = spec["threshold"]
    if not isinstance(observation, dict):
        return dict(outcome("unknown", "missing metric observation"), **details)
    if (observation.get("coverage") != spec["coverage"]
            or observation.get("profile") != profile
            or not family_set or not family_set <= set(spec["families"])
            or type(observation.get("observed_count")) is not int
            or type(sample_count) is not int or sample_count <= 0
            or observation["observed_count"] != sample_count):
        return dict(outcome("unknown", "family, coverage or profile not established"), **details)
    low, high = spec["physical_bounds"]
    value = observation.get("value")
    if not finite(value) or not low <= value <= high:
        return dict(outcome("unknown", "value is missing, non-finite or outside the metric range"), **details)
    if not finite(threshold) or not low <= threshold <= high:
        return dict(outcome("unknown", "threshold is unconfirmed"), value=value, **details)
    passed = value >= threshold if spec["direction"] == "at_least" else value <= threshold
    return dict(outcome("pass" if passed else "fail", "native metric threshold comparison"),
                value=value, **details)


def cell_results(domains, expected, backend):
    invalid = outcome("unknown", "per-domain cell family or positive cell count not established")
    invalid_count = outcome("unknown", "integer cell inventory incomplete")
    if not isinstance(domains, dict) or set(domains) != set(expected):
        return invalid, invalid_count, set(), None
    total, families = 0, set()
    for counts in domains.values():
        if (not isinstance(counts, dict) or not counts
                or any(type(count) is not int for count in counts.values())):
            return invalid, invalid_count, set(), None
        if any(count <= 0 for count in counts.values()):
            return invalid, outcome("fail", "nonpositive per-family cell count"), set(), None
        total += sum(counts.values())
        families.update(counts)
    count_result = dict(
        outcome("pass" if total < MAX_CELLS else "fail", "strict total cell-count budget"),
        total=total, maximum_exclusive=MAX_CELLS,
    )
    if not families <= set(backend["families"]):
        return outcome("unknown", "unsupported or higher-order cell family"), count_result, families, None
    return outcome("pass", "supported first-order cell-family inventory"), count_result, families, total


def volume_result(observation, total):
    if not isinstance(observation, dict) or total is None:
        return outcome("unknown", "missing signed volume or supported inventory")
    minimum = observation.get("signed_minimum_m3")
    closed = observation.get("closed")
    if finite(minimum) and minimum <= 0 or closed is False:
        return outcome("fail", "nonpositive signed volume or open cell")
    if (observation.get("method") != "all_cells_verified_affine"
            or type(observation.get("observed_cells")) is not int
            or observation["observed_cells"] != total or closed is not True or not finite(minimum)):
        return outcome("unknown", "cell-wide affine and signed-volume evidence incomplete")
    return outcome("pass", "closed cells with positive signed volumes in the declared affine scope")


def layer_result(observation, tolerances):
    if not tolerances:
        return outcome("not_applicable", "case contract has no targeted layer walls")
    if not isinstance(observation, dict):
        return outcome("unknown", "layer observations are missing")
    violated, complete = False, set()
    for wall, measured in observation.items():
        if wall not in tolerances or not isinstance(measured, dict):
            continue
        faces = measured.get("faces")
        covered = measured.get("verified_three_layer_faces")
        bad = measured.get("violated_faces")
        errors = measured.get("max_relative_errors")
        if (any(type(item) is not int or item < 0 for item in (faces, covered, bad))
                or faces <= 0 or covered + bad > faces):
            continue
        if bad:
            violated = True
        if (measured.get("method") != "independent_wall_to_cap_topology_and_height"
                or not isinstance(errors, list) or len(errors) != 3
                or any(not finite(error) or error < 0 for error in errors)):
            continue
        if covered and any(error > tolerances[wall]["relative_tolerance"] for error in errors):
            violated = True
        if covered == faces and measured.get("target_heights_m") == tolerances[wall]["target_heights_m"]:
            complete.add(wall)
    if violated:
        return outcome("fail", "wall has layer coverage or height violations")
    if complete != set(tolerances):
        return outcome("unknown", "three-layer stack evidence is incomplete")
    return outcome("pass", "all target wall faces have three independently checked layers")


def region_result(expected, observation):
    if (not isinstance(observation, dict)
            or observation.get("method") != "independent_geometry_port_mapping"):
        return outcome("unknown", "geometric port identity has not been established")
    ports = observation.get("ports")
    if not isinstance(ports, dict):
        return outcome("unknown", "missing port inventory")
    return outcome("pass" if ports == expected else "fail", "geometric port-to-region mapping comparison")


def interface_result(expected, observation):
    if not expected:
        return outcome("not_applicable", "case contract has no required interfaces")
    if (not isinstance(observation, dict)
            or observation.get("method") != "independent_face_pairing_and_adjacency"):
        return outcome("unknown", "independent interface identity and adjacency evidence unavailable")
    pairs = observation.get("pairs")
    if not isinstance(pairs, dict):
        return outcome("unknown", "missing interface inventory")
    if set(pairs) != set(expected):
        return outcome("fail", "observed interface names differ from the contract")
    for name, pair in pairs.items():
        if not isinstance(pair, dict) or pair.get("regions") != expected[name]:
            return outcome("fail", "interface regions differ from the contract")
        if pair.get("perfect_pairing") is False or pair.get("opposite_orientation") is False:
            return outcome("fail", "interface pairing or opposing orientation failed")
        counts = [pair.get(key) for key in ("left_face_count", "right_face_count", "paired_face_count")]
        if any(type(count) is not int or count <= 0 for count in counts):
            return outcome("unknown", "interface face inventory is incomplete")
        if len(set(counts)) != 1:
            return outcome("fail", "interface pairing does not cover both sides")
        if pair.get("perfect_pairing") is not True or pair.get("opposite_orientation") is not True:
            return outcome("unknown", "interface pairing or orientation is unconfirmed")
    return outcome("pass", "all interface faces pair across independently identified regions")


def reopen_result(observation, file_format):
    if (not isinstance(observation, dict) or observation.get("format") != file_format
            or observation.get("method") != "independent_native_format_read"
            or not is_hash(observation.get("saved_sha256")) or not is_hash(observation.get("read_sha256"))
            or not is_hash(observation.get("producer_code_sha256"))
            or not is_hash(observation.get("reader_code_sha256"))
            or observation["producer_code_sha256"] == observation["reader_code_sha256"]):
        return outcome("unknown", "native-format independent read identity is unconfirmed")
    return outcome("pass" if observation["saved_sha256"] == observation["read_sha256"] else "fail",
                   "saved and reopened artifact identity comparison")


def case_requirements(case):
    required = {"id", "version", "regions", "ports", "interfaces", "layer_walls", "source_unit"}
    require(isinstance(case, dict) and set(case) == required and nonblank(case["id"])
            and case["version"] == CASE_CONTRACT, "incomplete case contract")
    regions = case["regions"]
    require(isinstance(regions, list) and regions and all(nonblank(region) for region in regions)
            and len(set(regions)) == len(regions), "invalid region contract")
    require(isinstance(case["ports"], dict)
            and all(nonblank(port) and region in regions for port, region in case["ports"].items()),
            "invalid port contract")
    require(isinstance(case["interfaces"], dict) and all(
        nonblank(name) and isinstance(pair, list) and len(pair) == 2 and pair[0] != pair[1]
        and all(region in regions for region in pair) for name, pair in case["interfaces"].items()
    ), "invalid interface contract")
    require(isinstance(case["layer_walls"], dict), "invalid layer-wall contract")
    for wall, criteria in case["layer_walls"].items():
        require(nonblank(wall) and isinstance(criteria, dict)
                and set(criteria) == {"target_heights_m", "relative_tolerance"}, "invalid layer wall")
        heights, tolerance = criteria["target_heights_m"], criteria["relative_tolerance"]
        require(isinstance(heights, list) and len(heights) == 3
                and all(finite(item) and item > 0 for item in heights)
                and finite(tolerance) and 0 < tolerance < 1, "invalid layer heights or tolerance")
    require(isinstance(case["source_unit"], str) and case["source_unit"] in UNIT_TO_M,
            "unsupported source unit")


def evaluate(payload):
    """Evaluate candidate scope and supplied observations without executing a backend."""
    require(isinstance(payload, dict) and payload.get("schema") == SCHEMA,
            "unsupported observation schema")
    case = payload.get("case")
    case_requirements(case)
    identity = payload.get("backend")
    require(isinstance(identity, dict) and set(identity) == {"name", "version"}
            and isinstance(identity["name"], str) and identity["name"] in BACKENDS
            and nonblank(identity["version"]), "invalid backend identity")
    backend = BACKENDS[identity["name"]]
    observation = payload.get("observations")
    require(isinstance(observation, dict), "missing observations")
    origin = payload.get("origin")
    require(isinstance(origin, str) and origin in {"synthetic", "historical_replay", "fresh_native"},
            "invalid evidence origin")
    thresholds = payload.get("thresholds", {})
    require(isinstance(thresholds, dict) and set(thresholds) <= set(backend["metrics"]),
            "metric thresholds belong to a different backend")
    observations_by_metric = observation.get("metrics", {})
    require(isinstance(observations_by_metric, dict) and set(observations_by_metric) <= set(backend["metrics"]),
            "metric observations belong to a different backend")
    require(is_hash(payload.get("case_sha256")) and payload["case_sha256"] == fingerprint(case),
            "case contract digest mismatch")

    cells, cell_count, families, total = cell_results(observation.get("domain_cell_families"), case["regions"], backend)
    unit_scale = observation.get("scale_to_m")
    units = yes_or_unknown(
        observation["mesh_unit"] == "m" and unit_scale == UNIT_TO_M[case["source_unit"]]
        if nonblank(observation.get("mesh_unit")) and finite(unit_scale) else None,
        "source-to-metre scale and SI mesh coordinates agree", "scale or mesh coordinate unit is incorrect or missing",
    )
    profile = backend["configured_profile"]
    sample_count = observation.get("internal_face_count") if identity["name"] == "openfoam" else total
    quality_profile = dict(
        schema="am06-quality-profile/v1", backend=identity, candidate_backend_version=backend["version"],
        configured_profile=profile, cell_geometry_scope="affine_first_order_verified",
        unchecked_items=["boundary_face_nonorthogonality"] if identity["name"] == "openfoam" else [],
        metrics={key: threshold_profile(spec, thresholds, key) for key, spec in backend["metrics"].items()},
    )
    metrics = {
        key: metric_result(spec, observations_by_metric.get(key), families, sample_count, profile)
        for key, spec in quality_profile["metrics"].items()
    }
    statuses = {result["status"] for result in metrics.values()}
    quality_status = ("fail" if "fail" in statuses else "unknown" if "unknown" in statuses else "pass")
    gates = dict(
        units=units,
        regions=region_result(case["ports"], observation.get("regions")),
        interfaces=interface_result(case["interfaces"], observation.get("interfaces")),
        cell_families=cells,
        cell_count=cell_count,
        volume=volume_result(observation.get("volume"), total),
        layers=layer_result(observation.get("layers"), case["layer_walls"]),
        reopen=reopen_result(observation.get("reopen"), backend["format"]),
        quality=outcome(quality_status, "backend-specific metric comparisons"),
    )
    limitations = []
    if total is None or type(total) is not int:
        limitations.append("supported_cell_inventory_incomplete")
    if identity.get("version") != backend["version"]:
        limitations.append("exact_backend_version_unconfirmed")
    if observation.get("cell_geometry") != "affine_first_order_verified":
        limitations.append("nonaffine_or_higher_order_geometry_unverified")
    if identity["name"] == "openfoam" and observation.get("unchecked_items") != ["boundary_face_nonorthogonality"]:
        limitations.append("checkMesh_configuration_or_unchecked_scope_unconfirmed")
    if origin != "synthetic":
        limitations.append("native_origin_unverified_by_offline_evaluator")
    if any(reason in limitations for reason in ("exact_backend_version_unconfirmed",
            "nonaffine_or_higher_order_geometry_unverified", "checkMesh_configuration_or_unchecked_scope_unconfirmed")):
        for result in (gates["quality"], *metrics.values()):
            result.update(outcome("unknown", "version, geometry or check configuration outside candidate scope"))
    if "nonaffine_or_higher_order_geometry_unverified" in limitations and gates["volume"]["status"] != "fail":
        gates["volume"] = outcome("unknown", "positive samples cannot certify the whole cell")
    gate_counts = {status: sum(result["status"] == status for result in gates.values())
                   for status in ("pass", "fail", "unknown", "not_applicable")}
    return dict(mode="offline_preparation", stage_eligibility="blocked", predecessor="AM-05",
                origin=origin, case_id=case["id"], case_contract_sha256=payload["case_sha256"],
                quality_profile_sha256=fingerprint(quality_profile), quality_profile=quality_profile,
                backend=identity, candidate_version=backend["version"], native_validation="pending",
                scope_limitations=limitations, gates=gates, gate_counts=gate_counts, metrics=metrics,
                offline_checks_passed=not limitations and not gate_counts["fail"] and not gate_counts["unknown"])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("observation", type=Path, nargs="?")
    parser.add_argument("--capabilities", action="store_true")
    args = parser.parse_args(argv)
    if args.capabilities and args.observation is None:
        print(json.dumps(dict(mode="offline_preparation", native_validation="pending", backends=BACKENDS),
                         indent=2, ensure_ascii=False))
        return 0
    if args.capabilities or args.observation is None:
        parser.error("supply an observation or --capabilities")
    try:
        result = evaluate(read_json(args.observation))
    except (ContractError, OSError, ValueError) as exc:
        print(str(exc), file=sys.stderr)
        return 2
    print(json.dumps(result, allow_nan=False, indent=2, ensure_ascii=False))
    return 0 if result["offline_checks_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())

