from copy import deepcopy
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import pytest


REPO = Path(__file__).resolve().parents[1]


@pytest.fixture
def adapter(monkeypatch):
    monkeypatch.syspath_prepend(str(REPO / "auto-meshing/scripts"))
    import am05_cht_adapter

    return am05_cht_adapter


def temporary_stage(case, name, inputs=(), expected_exit=0):
    output = case / (name + ".json")
    executable = Path(sys.executable)
    script = case / (name + ".py")
    return SimpleNamespace(
        name=name, argv=lambda _: [str(executable), "-B", "-u", "-X", "utf8", str(script)],
        script=script, creates=output, output=output, artifacts=(), inputs=inputs,
        native_guard=False, exit_code=expected_exit, checks=(("passed", True),),
    )


def runtime_receipt(attempt, path, stage, argv, exit_code):
    path.write_text(json.dumps({
        "schema": "am05-native-command/v1", "stage": stage,
        "attempt": attempt.name, "requested_argv": argv,
        "status": "completed" if exit_code == 0 else "process_failed",
        "returncode": exit_code, "cleanup_verified": True, "source_unchanged": True,
    }), encoding="utf-8")


@pytest.mark.skipif(sys.platform != "win32", reason="local pinned CHT route")
def test_frozen_cht_plan_keeps_all_stages_and_writes_no_run_data(adapter, tmp_path):
    if not (REPO / "runs/am04-solid-fluid-20261130/AM04-02-file-identities.json").is_file():
        pytest.skip("Original local V221 artifacts are unavailable")
    before = sys.path.copy()
    case = tmp_path / "planned"
    supported = adapter.supported(REPO)
    plan, steps = adapter.frozen_plan(REPO, case)
    assert not case.exists() and sys.path == before
    assert plan["original_cad"] == supported["source"][0]
    assert len(steps) == adapter.STAGE_COUNT == 23
    assert [item.name for item in steps][12:16] == [
        "save-reopen-02", "final-solver-02", "final-inspect-02", "verify-final-retention",
    ]
    assert steps[-1].name == "seal-cht-branch" and steps[-1].exit_code == 1
    first = adapter.direct_argv(steps[0], case)
    assert Path(first[5]).name == "am0402_cad.py"
    assert first[first.index("--cad") + 1] == str(case / "input/fluid_plate.scdoc")
    assert "run_guarded.py" not in [Path(arg).name for arg in first]
    assert all(str(case) in str(item.output) for item in steps)
    assert adapter.PRIVATE_SSD_STAGES == {"roundtrip-02", "final-solver-02"}
    assert any(Path(row["path"]).suffix == ".c" for row in plan["source_pins"])


def test_stage_receipts_bind_inputs_outputs_and_expected_nonzero_runner_exit(adapter, tmp_path):
    case = tmp_path / "cht"
    (case / "adapter-receipts").mkdir(parents=True)
    first = temporary_stage(case, "first")
    second = temporary_stage(case, "second", inputs=(first.output,), expected_exit=1)
    by_name = {step.name: step for step in (first, second)}
    fires = []

    def runner(label, argv, *, expected_exit):
        assert Path(argv[5]).stem == label
        fires.append((label, expected_exit))
        path = tmp_path / (label + "-process.json")
        runtime_receipt(tmp_path, path, label, argv, expected_exit)
        by_name[label].output.write_text('{"passed":true}', encoding="utf-8")
        return adapter.identity(path)

    outputs = {}
    records = adapter.run_steps(case, tmp_path, {"source_pins": []}, (first, second), runner, outputs)
    assert fires == [("first", 0), ("second", 1)]
    receipt = json.loads(Path(records[-1]["path"]).read_bytes())
    assert receipt["inputs"] == [outputs[first.output]]
    assert receipt["products"] == [outputs[second.output]]
    assert receipt["runner"]["path"] == str(tmp_path / "second-process.json")
    assert receipt["expected_exit"] == 1
    with pytest.raises(ValueError, match="Stale"):
        adapter.run_steps(case, tmp_path, {"source_pins": []}, (first, second), runner, {})
    assert fires == [("first", 0), ("second", 1)]


@pytest.mark.parametrize("mode", ["foreign_guard", "foreign_stage", "mutated_input", "looks_truthy"])
def test_stage_rejects_inconsistent_runtime_or_evidence(adapter, tmp_path, mode):
    attempt = tmp_path / "attempt"
    case = attempt / "cht"
    (case / "adapter-receipts").mkdir(parents=True)
    incoming = case / "input.scdoc"
    incoming.write_text("input", encoding="utf-8")
    step = temporary_stage(case, "stage", inputs=(incoming,))

    def runner(label, argv, *, expected_exit):
        path = (tmp_path if mode == "foreign_guard" else attempt) / "native.json"
        runtime_receipt(attempt, path, "other-stage" if mode == "foreign_stage" else label, argv, expected_exit)
        if mode == "mutated_input":
            incoming.write_text("changed", encoding="utf-8")
        step.output.write_text('{"passed":1}' if mode == "looks_truthy" else '{"passed":true}',
                               encoding="utf-8")
        return adapter.identity(path)

    with pytest.raises(ValueError, match="Outside attempt|bound Job evidence|Artifact identity changed|stage gate failed"):
        adapter.run_steps(case, attempt, {"source_pins": []}, (step,), runner,
                          {incoming: adapter.identity(incoming)})
    assert not list((case / "adapter-receipts").iterdir())


@pytest.fixture
def nominal():
    return {
        "counts": {"cells": 259542, "encoded_cell_types": {"2": 166074, "4": 30604, "6": 45420,
                                                            "7": 17444}},
        "quality": {
            "fluid": {"name": "fluid", "min_oq": "0.1101811143", "min_volume": "2.427606772e-12",
                      "below_threshold": 0},
            "solid": {"name": "solid", "min_oq": "0.1175612670", "min_volume": "6.266653634e-13",
                      "below_threshold": 0},
        },
        "layer_faces": {name: {"passed": count, "failed": 0, "needs_review": 0}
                        for name, count in zip(("interface", "wall1", "wall2", "wall3"),
                                               (3792, 3776, 3794, 3778), strict=True)},
        "interface": {"zone": "fluid_solid_interface", "faces": 3792, "cross_region_faces": 3792,
                      "shared_node_count": 1997, "per_region_components": {"fluid": 1, "solid": 1},
                      "combined_components": 1},
    }


def test_metrics_reject_partial_quality_layers_interfaces_and_census(adapter, nominal):
    result = adapter.reviewed_metrics(nominal)
    assert result["minimum_orthogonal_quality"] == 0.1101811143
    assert result["minimum_volume_m3"] == 6.266653634e-13
    assert result["strict_wall_faces"] == 15140
    for fields, value, reason in (
        (("quality", "solid", "min_oq"), "nan", "quality"),
        (("quality", "fluid", "min_oq"), "0.0999", "quality"),
        (("layer_faces", "wall1", "needs_review"), 1, "layer"),
        (("interface", "cross_region_faces"), 3791, "continuity"),
        (("counts", "encoded_cell_types", "2"), 166073, "census"),
    ):
        invalid = deepcopy(nominal)
        node = invalid
        for key in fields[:-1]:
            node = node[key]
        node[fields[-1]] = value
        with pytest.raises(ValueError, match=reason):
            adapter.reviewed_metrics(invalid)
