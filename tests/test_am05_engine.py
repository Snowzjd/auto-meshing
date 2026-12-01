import hashlib
import json
import shutil
from pathlib import Path

import pytest


@pytest.fixture
def engine(monkeypatch):
    scripts = Path(__file__).resolve().parents[1] / "auto-meshing/scripts"
    monkeypatch.syspath_prepend(str(scripts))
    import am05_engine
    return am05_engine


def ref(path):
    data = path.read_bytes()
    return dict(path=path.name, bytes=len(data), sha256=hashlib.sha256(data).hexdigest())


@pytest.fixture
def scenario(engine, tmp_path):
    artifacts, runs = tmp_path / "artifacts", tmp_path / "runs"
    artifacts.mkdir()
    runs.mkdir()
    source, output = artifacts / "input.txt", artifacts / "output.txt"
    source.write_text("synthetic input", encoding="utf-8")
    output.write_text("synthetic artifact", encoding="utf-8")
    context = dict(
        stage="AM-05", case_id="case-01", case_scope="synthetic test", run_id="run-01", units="SI",
        contract=dict(version="test/v1", not_applicable={}), backend=dict(name="gmsh", version="4.15.2"),
        producer=dict(name="fixture", version="1", code_sha256="1" * 64, dependencies_sha256="3" * 64),
        reader=dict(name="fixture-reader", version="1", code_sha256="2" * 64, dependencies_sha256="3" * 64),
        inputs=[ref(source)], parameters=dict(size_m=0.001),
        predecessors=[dict(stage="AM-04", accepted=True, origin="fresh_native")],
        budget=dict(max_elapsed_s=100, min_available_bytes=1000),
    )
    identity = engine.fingerprint(context)
    events = [
        dict(op="resource_sample", elapsed_s=0, available_bytes=2000),
        dict(op="import_ok", elapsed_s=1),
        dict(op="resource_sample", elapsed_s=2, available_bytes=2000),
        dict(op="mesh_written", elapsed_s=3, artifact=ref(output)),
        dict(op="reopened", elapsed_s=4, artifact=ref(output), reader=context["reader"].copy()),
    ]
    for gate in engine.GATES:
        evidence = dict(
            run_id=context["run_id"], binding_sha256=identity, gate=gate, outcome="pass",
            origin="synthetic", artifact=ref(output), parents=[ref(source)],
            producer=context["producer"].copy(), reader=context["reader"].copy(),
            units="SI", method="synthetic fixture", reason=None,
        )
        events.append(dict(op="gate", elapsed_s=len(events), evidence=evidence))
    events.append(dict(op="finish", elapsed_s=len(events)))
    return dict(schema=engine.SCHEMA, context=context, events=events), artifacts, runs


def test_checks_pass_but_forged_predecessor_cannot_unlock_stage(engine, scenario):
    result = engine.simulate(*scenario)
    assert result["job_state"] == "completed"
    assert result["offline_checks_passed"]
    assert result["gate_counts"]["pass"] == len(engine.GATES)
    assert result["stage_eligibility"] == "blocked"
    assert result["predecessor"] == {
        "stage": "AM-04", "status": "independent_qualification_required", "untrusted_claim_count": 1,
    }
    assert "accepted" not in result


def test_atomic_exclusivity_and_exact_resume(engine, scenario):
    request, _, runs = scenario
    partial = engine.simulate(*scenario, max_events=4)
    assert partial["job_state"] == "written"
    assert partial["incomplete_gate_count"] == len(engine.GATES)
    saved = runs / "case-01" / "run-01" / "checkpoint-000004.json"
    prior = saved.read_bytes()
    with pytest.raises(engine.ContractError, match="directory already exists"):
        engine.simulate(*scenario)
    finished = engine.simulate(*scenario, resume=True)
    assert finished["offline_checks_passed"]
    assert saved.read_bytes() == prior
    assert finished["checkpoint_index"] == len(request["events"])
    assert engine.simulate(*scenario, resume=True) == finished


def test_publish_does_not_replace_checkpoint(engine, tmp_path):
    path = tmp_path / "checkpoint.json"
    engine.publish(path, {"first": True})
    with pytest.raises(engine.ContractError, match="publication conflict"):
        engine.publish(path, {"second": True})
    assert json.loads(path.read_bytes()) == {"first": True}
    assert list(tmp_path.iterdir()) == [path]


@pytest.mark.parametrize(("key", "field", "replacement"), [
    ("contract", "version", "test/v2"),
    ("backend", "version", "4.14.1"),
    ("producer", "code_sha256", "4" * 64),
    ("producer", "dependencies_sha256", "4" * 64),
    ("reader", "version", "2"),
    ("parameters", "size_m", 0.002),
    ("budget", "min_available_bytes", 1001),
])
def test_binding_change_refuses_checkpoint(engine, scenario, key, field, replacement):
    request, _, _ = scenario
    engine.simulate(*scenario, max_events=3)
    request["context"][key][field] = replacement
    with pytest.raises(engine.ContractError, match="checkpoint does not match"):
        engine.simulate(*scenario, resume=True)


@pytest.mark.parametrize("file_name", ["input.txt", "output.txt"])
def test_artifact_byte_changes_refuse_checkpoint(engine, scenario, file_name):
    _, artifacts, _ = scenario
    engine.simulate(*scenario, max_events=4)
    (artifacts / file_name).write_bytes(b"changed")
    with pytest.raises(engine.ContractError, match="artifact identity changed|checkpoint does not match"):
        engine.simulate(*scenario, resume=True)


def test_copied_checkpoint_cannot_rebind_to_new_run(engine, scenario):
    request, _, runs = scenario
    engine.simulate(*scenario, max_events=3)
    request["context"]["run_id"] = "run-02"
    shutil.copytree(runs / "case-01/run-01", runs / "case-01/run-02")
    with pytest.raises(engine.ContractError, match="checkpoint does not match"):
        engine.simulate(*scenario, resume=True)


@pytest.mark.parametrize("change", ["gap", "modified", "future_plan", "partial"])
def test_incomplete_or_modified_checkpoint_refused(engine, scenario, change):
    request, _, runs = scenario
    engine.simulate(*scenario, max_events=3)
    path = runs / "case-01/run-01/checkpoint-000002.json"
    if change == "gap":
        path.unlink()
    elif change == "partial":
        path.write_text("{", encoding="utf-8")
    elif change == "modified":
        data = json.loads(path.read_bytes())
        data["state"]["phase"] = "completed"
        path.write_text(json.dumps(data), encoding="utf-8")
    else:
        request["events"][-1]["elapsed_s"] += 1
    with pytest.raises(ValueError):
        engine.simulate(*scenario, resume=True)


@pytest.mark.parametrize(("field", "replacement"), [
    ("run_id", "old-run"),
    ("binding_sha256", "4" * 64),
    ("artifact", dict(path="output.txt", bytes=2, sha256="3" * 64)),
    ("parents", []),
    ("reader", {}),
])
def test_cross_run_evidence_is_rejected(engine, scenario, field, replacement):
    request, _, runs = scenario
    request["events"][5]["evidence"][field] = replacement
    result = engine.simulate(*scenario)
    assert result["failure"] == "simulation_contract_error"
    assert result["restart_from"] == "new_run_id_with_current_inputs"
    saved = runs / "case-01/run-01/checkpoint-000006.json"
    assert json.loads(saved.read_bytes())["error"]
    assert not result["offline_checks_passed"]


@pytest.mark.parametrize("origin", ["historical_replay", "fresh_native"])
def test_untrusted_provenance_cannot_be_promoted(engine, scenario, origin):
    request, _, _ = scenario
    request["events"][5]["evidence"]["origin"] = origin
    result = engine.simulate(*scenario)
    assert not result["offline_checks_passed"]
    assert result["gates"]["units"]["outcome"] == "needs_review"
    assert result["gates"]["units"]["origin"] == origin


@pytest.mark.parametrize("mode", ["missing", "unknown", "exemption", "skipped_reopen"])
def test_missing_unknown_unapproved_exemption_and_skipped_reopen_fail(engine, scenario, mode):
    events = scenario[0]["events"]
    if mode == "missing":
        events.pop(5)
    elif mode == "unknown":
        events[5]["evidence"].update(outcome="needs_review", reason="no evidence")
    elif mode == "exemption":
        events[5]["evidence"].update(outcome="not_applicable", reason="unapproved")
    else:
        events.pop(4)
    result = engine.simulate(*scenario)
    assert not result["offline_checks_passed"]
    if mode in {"missing", "unknown"}:
        assert result["incomplete_gate_count"] == 1
    else:
        assert result["failure"] == "simulation_contract_error"


@pytest.mark.parametrize(("event", "expected"), [
    (dict(op="resource_sample", elapsed_s=1, available_bytes=999), "simulated_low_memory"),
    (dict(op="import_ok", elapsed_s=100), "simulated_timeout"),
    (dict(op="interrupted", elapsed_s=1), "simulated_interrupted"),
    (dict(op="import_failure", elapsed_s=1), "simulated_import_failure"),
])
def test_simulated_fault_retained(engine, scenario, event, expected):
    request, _, _ = scenario
    request["events"][1] = event
    result = engine.simulate(*scenario)
    assert result["failure"] == expected
    assert result["job_state"] == "failed"
    assert result["mode"] == "offline_preparation"
    assert engine.simulate(*scenario, resume=True) == result


def test_naming_failure_and_batch_required_aggregation(engine, scenario):
    request, artifacts, runs = scenario
    bad_case = dict(request, context=dict(request["context"], case_id="case-bad"))
    bad_case["events"] = [
        dict(op="import_ok", elapsed_s=1), dict(op="naming_failure", elapsed_s=2),
    ]
    group = [dict(request=request, required=True), dict(request=bad_case, required=True)]
    result = engine.batch(group, artifacts, runs)
    assert result["required_unpassed_count"] == 1
    assert result["incomplete_case_count"] == 1
    assert result["cases"][1]["failure"] == "simulated_naming_failure"
    assert not result["offline_checks_passed"]


def test_trailing_events_record_invalid_state(engine, scenario):
    request, _, _ = scenario
    request["events"].append(dict(op="resource_sample", elapsed_s=90, available_bytes=3000))
    result = engine.simulate(*scenario)
    assert result["error"] == "trailing events after finish"
    with pytest.raises(engine.ContractError, match="records invalid evidence"):
        engine.simulate(*scenario, resume=True)



def test_concurrent_initial_writers_have_one_owner(engine, scenario):
    from concurrent.futures import ThreadPoolExecutor
    from threading import Barrier

    start = Barrier(2)

    def worker():
        start.wait(timeout=5)
        try:
            return engine.simulate(*scenario, max_events=2)["job_state"]
        except engine.ContractError as exc:
            return str(exc)

    with ThreadPoolExecutor(max_workers=2) as pool:
        jobs = [pool.submit(worker) for _ in range(2)]
        results = [job.result(timeout=5) for job in jobs]
    assert results.count("imported") == 1
    assert sum("directory already exists" in result for result in results) == 1


def test_file_identity_refuses_hardlink_output_alias(engine, scenario):
    import os

    request, artifacts, _ = scenario
    output = artifacts / "output.txt"
    output.unlink()
    os.link(artifacts / "input.txt", output)
    request["events"][3]["artifact"] = ref(output)
    result = engine.simulate(*scenario)
    assert result["failure"] == "simulation_contract_error"
    assert "output path aliases an input" in result["error"]




@pytest.mark.parametrize(("position", "window"), [(0, "pre_start"), (2, "mesh_in_progress")])
def test_required_resource_windows_cannot_be_omitted(engine, scenario, position, window):
    request, _, _ = scenario
    request["events"].pop(position)
    result = engine.simulate(*scenario)
    assert result["job_state"] == "completed"
    assert result["simulated_resource_samples"][window] == "missing"
    assert result["incomplete_resource_sample_count"] == 1
    assert not result["offline_checks_passed"]


def test_resource_samples_after_write_do_not_satisfy_running_window(engine, scenario):
    request, _, _ = scenario
    sample = request["events"].pop(2)
    sample["elapsed_s"] = 3
    request["events"].insert(3, sample)
    result = engine.simulate(*scenario)
    assert result["simulated_resource_samples"] == {"pre_start": "pass", "mesh_in_progress": "missing"}
    assert not result["offline_checks_passed"]
