from pathlib import Path

import pytest


@pytest.fixture
def backends(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "auto-meshing/scripts"))
    import am06_backends
    return am06_backends


@pytest.fixture
def payload(backends):
    def make(name="gmsh"):
        spec = backends.BACKENDS[name]
        family = spec["families"][0]
        case = dict(
            id="fixture", version=backends.CASE_CONTRACT, source_unit="mm",
            regions=["fluid", "solid"], ports={"inlet": "fluid", "outlet": "fluid"},
            interfaces={"coupled": ["fluid", "solid"]},
            layer_walls={"duct": dict(target_heights_m=[0.0001, 0.00012, 0.000144], relative_tolerance=0.05)},
        )
        pair = dict(regions=["fluid", "solid"], perfect_pairing=True, opposite_orientation=True,
                    left_face_count=1, right_face_count=1, paired_face_count=1)
        metrics = {}
        thresholds = {}
        for key, metric in spec["metrics"].items():
            thresholds[key] = 65 if name == "openfoam" else 0.1
            metrics[key] = dict(
                value=40 if name == "openfoam" else 0.5, coverage=metric["coverage"],
                observed_count=3 if name == "openfoam" else 4, profile=spec["configured_profile"],
            )
        observations = dict(
            domain_cell_families={"fluid": {family: 2}, "solid": {family: 2}},
            internal_face_count=3, cell_geometry="affine_first_order_verified",
            mesh_unit="m", scale_to_m=0.001,
            volume=dict(signed_minimum_m3=1e-9, observed_cells=4, closed=True, method="all_cells_verified_affine"),
            regions=dict(method="independent_geometry_port_mapping", ports=case["ports"].copy()),
            interfaces=dict(method="independent_face_pairing_and_adjacency", pairs={"coupled": pair}),
            layers={"duct": dict(
                method="independent_wall_to_cap_topology_and_height", target_heights_m=[0.0001, 0.00012, 0.000144],
                faces=12, verified_three_layer_faces=12, violated_faces=0, max_relative_errors=[0.01, 0.02, 0.03],
            )},
            reopen=dict(
                format=spec["format"], method="independent_native_format_read",
                saved_sha256="1" * 64, read_sha256="1" * 64, producer_code_sha256="2" * 64,
                reader_code_sha256="3" * 64,
            ),
            metrics=metrics,
        )
        if name == "openfoam":
            observations["unchecked_items"] = ["boundary_face_nonorthogonality"]
        return dict(
            schema=backends.SCHEMA, case=case, case_sha256=backends.fingerprint(case),
            backend=dict(name=name, version=spec["version"]), origin="synthetic",
            thresholds=thresholds, observations=observations,
        )
    return make


@pytest.mark.parametrize("name", ["gmsh", "fluent", "openfoam"])
def test_candidate_checks_are_only_offline(backends, payload, name):
    result = backends.evaluate(payload(name))
    assert result["offline_checks_passed"]
    assert result["native_validation"] == "pending"
    assert result["stage_eligibility"] == "blocked"
    assert result["gate_counts"] == {"pass": 9, "fail": 0, "unknown": 0, "not_applicable": 0}
    assert all(metric["status"] == "pass" for metric in result["metrics"].values())


def test_gmsh_quantities_unchanged_and_independently_judged(backends, payload):
    request = payload()
    request["observations"]["metrics"]["minSICN"]["value"] = 0.05
    result = backends.evaluate(request)
    scaled, inverse = result["metrics"]["minSJ"], result["metrics"]["minSICN"]
    assert scaled["status"] == "pass" and inverse["status"] == "fail"
    assert scaled["definition"] != inverse["definition"]
    assert result["gates"]["quality"]["status"] == "fail"
    assert not result["offline_checks_passed"]


def test_different_backend_metric_cannot_substitute(backends, payload):
    request = payload()
    request["observations"]["metrics"]["orthogonal_quality"] = {"value": 0.9}
    with pytest.raises(backends.ContractError, match="different backend"):
        backends.evaluate(request)


def test_openfoam_maximum_is_lower_is_better(backends, payload):
    request = payload("openfoam")
    for value, expected in ((64.9, "pass"), (65, "pass"), (65.1, "fail")):
        request["observations"]["metrics"]["max_nonorthogonality"]["value"] = value
        result = backends.evaluate(request)
        metric = result["metrics"]["max_nonorthogonality"]
        assert metric["status"] == expected
        assert metric["units"] == "deg"
        assert metric["direction"] == "at_most"


@pytest.mark.parametrize("value", [None, float("nan"), float("inf"), -float("inf"), True, 10])
def test_unusable_metric_value_is_unknown(backends, payload, value):
    request = payload()
    request["observations"]["metrics"]["minSICN"]["value"] = value
    assert backends.evaluate(request)["metrics"]["minSICN"]["status"] == "unknown"


@pytest.mark.parametrize("threshold", [None, float("nan"), False, -2, "tight"])
def test_unconfirmed_threshold_is_unknown(backends, payload, threshold):
    request = payload()
    request["thresholds"]["minSJ"] = threshold
    assert backends.evaluate(request)["metrics"]["minSJ"]["status"] == "unknown"


def test_candidate_thresholds_default_to_unconfirmed_except_fluent(backends, payload):
    for name in ("gmsh", "fluent", "openfoam"):
        request = payload(name)
        request["thresholds"].clear()
        result = backends.evaluate(request)
        assert result["offline_checks_passed"] is (name == "fluent")
        if name == "fluent":
            assert result["metrics"]["orthogonal_quality"]["threshold"] == 0.1


@pytest.mark.parametrize(("change", "gate", "expected"), [
    ("version", "quality", "unknown"),
    ("wrong_scale", "units", "fail"),
    ("wrong_port", "regions", "fail"),
    ("labels_only", "regions", "unknown"),
    ("missing_interface", "interfaces", "fail"),
    ("bad_interface", "interfaces", "fail"),
    ("missing_layer", "layers", "unknown"),
    ("layer_size", "layers", "fail"),
    ("labels_layer", "layers", "unknown"),
    ("signed_volume", "volume", "fail"),
    ("same_reader", "reopen", "unknown"),
    ("changed_reopen", "reopen", "fail"),
    ("wrong_format", "reopen", "unknown"),
    ("high_order", "cell_families", "unknown"),
    ("center_sample", "volume", "unknown"),
    ("partial_metric", "quality", "unknown"),
])
def test_common_evidence_and_scope_do_not_overstate_completion(backends, payload, change, gate, expected):
    request = payload()
    obs = request["observations"]
    if change == "version":
        request["backend"]["version"] = "4.15"
    elif change == "wrong_scale":
        obs["scale_to_m"] = 1.0
    elif change == "wrong_port":
        obs["regions"]["ports"]["outlet"] = "solid"
    elif change == "labels_only":
        obs["regions"]["method"] = "native_physical_groups_only"
    elif change == "missing_interface":
        obs["interfaces"]["pairs"].clear()
    elif change == "bad_interface":
        obs["interfaces"]["pairs"]["coupled"]["paired_face_count"] = 2
    elif change == "missing_layer":
        obs["layers"]["duct"]["verified_three_layer_faces"] -= 1
    elif change == "layer_size":
        obs["layers"]["duct"]["max_relative_errors"][1] = 0.1
    elif change == "labels_layer":
        obs["layers"]["duct"]["method"] = "requested_layer_count"
    elif change == "signed_volume":
        obs["volume"]["signed_minimum_m3"] = -1e-9
    elif change == "same_reader":
        obs["reopen"]["reader_code_sha256"] = obs["reopen"]["producer_code_sha256"]
    elif change == "changed_reopen":
        obs["reopen"]["read_sha256"] = "4" * 64
    elif change == "wrong_format":
        obs["reopen"]["format"] = "converted-fluent"
    elif change == "high_order":
        obs["domain_cell_families"]["fluid"] = {"tet10": 2}
    elif change == "center_sample":
        obs["cell_geometry"] = "cell_center_jacobian_only"
    elif change == "partial_metric":
        obs["metrics"]["minSJ"]["observed_count"] = 3
    result = backends.evaluate(request)
    assert result["gates"][gate]["status"] == expected
    assert not result["offline_checks_passed"]
    if change in {"high_order", "center_sample"}:
        assert all(c["status"] == "unknown" for c in result["metrics"].values())


def test_openfoam_requires_profile_and_unchecked_scope(backends, payload):
    request = payload("openfoam")
    request["observations"].pop("unchecked_items")
    result = backends.evaluate(request)
    assert result["gates"]["quality"]["status"] == "unknown"


@pytest.mark.parametrize("origin", ["historical_replay", "fresh_native"])
def test_origin_claim_does_not_certify_backend(backends, payload, origin):
    request = payload()
    request["origin"] = origin
    result = backends.evaluate(request)
    assert result["native_validation"] == "pending"
    assert not result["offline_checks_passed"]


def test_case_contract_must_match_digest(backends, payload):
    request = payload()
    request["case"]["source_unit"] = "cm"
    with pytest.raises(backends.ContractError, match="digest mismatch"):
        backends.evaluate(request)



def test_fluent_threshold_cannot_relax_floor(backends, payload):
    request = payload("fluent")
    request["thresholds"]["orthogonal_quality"] = 0.01
    request["observations"]["metrics"]["orthogonal_quality"]["value"] = 0.02
    result = backends.evaluate(request)
    metric = result["metrics"]["orthogonal_quality"]
    assert metric["threshold"] == 0.1
    assert metric["requested_threshold"] == 0.01
    assert metric["status"] == "fail"
    assert not result["offline_checks_passed"]
    request["thresholds"]["orthogonal_quality"] = 0.2
    request["observations"]["metrics"]["orthogonal_quality"]["value"] = 0.15
    stricter = backends.evaluate(request)["metrics"]["orthogonal_quality"]
    assert stricter["threshold"] == 0.2 and stricter["status"] == "fail"


def test_nonaffine_scope_keeps_known_negative_volume_failure(backends, payload):
    request = payload()
    request["observations"]["cell_geometry"] = "nonaffine"
    request["observations"]["volume"]["signed_minimum_m3"] = -1e-9
    result = backends.evaluate(request)
    assert result["gates"]["volume"]["status"] == "fail"
    assert not result["offline_checks_passed"]




def test_quality_configuration_has_separate_digest(backends, payload):
    request = payload()
    first = backends.evaluate(request)
    request["thresholds"]["minSJ"] = 0.8
    stricter = backends.evaluate(request)
    assert first["case_contract_sha256"] == stricter["case_contract_sha256"]
    assert first["quality_profile_sha256"] != stricter["quality_profile_sha256"]
    assert first["metrics"]["minSJ"]["status"] == "pass"
    assert stricter["metrics"]["minSJ"]["status"] == "fail"
    profile = stricter["quality_profile"]
    assert stricter["quality_profile_sha256"] == backends.fingerprint(profile)
    assert profile["backend"] == {"name": "gmsh", "version": "4.15.2"}
    assert profile["metrics"]["minSJ"]["threshold_source"] == "declared_candidate"
    assert profile["metrics"]["minSJ"]["threshold"] == 0.8
    assert profile["metrics"]["minSJ"]["coverage"]
    assert profile["metrics"]["minSJ"]["families"]
    request["backend"]["version"] = "4.15.3"
    assert backends.evaluate(request)["quality_profile_sha256"] != stricter["quality_profile_sha256"]


def test_quality_digest_distinguishes_threshold_source(backends, payload):
    explicit = payload("fluent")
    preset = payload("fluent")
    preset["thresholds"].clear()
    result_explicit = backends.evaluate(explicit)
    result_preset = backends.evaluate(preset)
    assert result_explicit["quality_profile_sha256"] != result_preset["quality_profile_sha256"]
    assert result_explicit["metrics"]["orthogonal_quality"]["threshold"] == 0.1
    assert result_preset["metrics"]["orthogonal_quality"]["threshold"] == 0.1


@pytest.mark.parametrize(("count", "expected"), [
    (999_999, "pass"), (1_000_000, "fail"), (1_000_001, "fail"), (0, "fail"), (-1, "fail"),
])
def test_strict_cell_count_budget(backends, payload, count, expected):
    request = payload()
    obs = request["observations"]
    obs["domain_cell_families"] = {"fluid": {"tet4": count - 1}, "solid": {"tet4": 1}}
    obs["volume"]["observed_cells"] = count
    for metric in obs["metrics"].values():
        metric["observed_count"] = count
    result = backends.evaluate(request)
    assert result["gates"]["cell_count"]["status"] == expected
    assert result["offline_checks_passed"] is (expected == "pass")
