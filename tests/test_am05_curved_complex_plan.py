"""Read-only plan checks. Native route fixtures are required only for the seven archive tests."""
import hashlib
import importlib.util
import json
from pathlib import Path

import pytest


REPO = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "am05_route_plan", REPO / "auto-meshing/scripts/am05_curved_complex_plan.py")
planner = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(planner)


def ref(path):
    content = path.read_bytes()
    return {"path": str(path), "bytes": len(content), "sha256": hashlib.sha256(content).hexdigest()}


def test_read_rejects_foreign_bytes(tmp_path):
    path = tmp_path / "manifest.json"
    path.write_text('{"a":1}', encoding="utf8")
    identity = ref(path)
    assert planner.read(identity) == {"a": 1}
    path.write_text('{"a":2}', encoding="utf8")
    with pytest.raises(ValueError, match="Archive identity changed"):
        planner.read(identity)


def test_refuse_scope_or_missing_predecessor_before_planning(tmp_path):
    with pytest.raises(ValueError, match="Unsupported"):
        planner.build("C04", tmp_path, REPO)
    with pytest.raises(ValueError, match="predecessor"):
        planner.build("F02", tmp_path, REPO)
    with pytest.raises(ValueError, match="repository"):
        planner.build("F03", REPO / "runs" / "scratch", REPO)


def test_historical_product_must_be_generated_by_an_earlier_stage(tmp_path):
    archive = tmp_path / "archive"
    archive.mkdir()
    old = archive / "F03-cad"
    later = archive / "F03-shell"
    orphan = archive / "failed-attempt" / "suspect.mesh"
    shell_file = later / "shell.msh"
    invocation = {"producers": [], "plan": {"path": "historical"}}
    receipt = {"cad": {"path": str(old / "F03.scdoc")}}
    dest = tmp_path / "fresh"
    for bad, reason in ((shell_file, "Forward or self"), (orphan, "Unmapped archival")):
        template = {"inputs": [{"path": str(bad)}], "argv": [str(old), str(bad)]}
        stages = {"cad": (old, template, invocation, "passed"),
                  "shell": (later, {}, invocation, "passed")}
        with pytest.raises(ValueError, match=reason):
            planner.convert("F03", archive, receipt, stages, dest, {}, None, None)
    assert not dest.exists()


@pytest.mark.parametrize("case,prior", [
    ("C00", None), ("C01", "C00"), ("C02", "C01"), ("C03", "C02"),
    ("F03", None), ("F02", "F03"), ("F01", "F02"),
])
def test_qualified_archive_route_is_fresh_and_ordered(case, prior, tmp_path):
    # The public CI repository does not include licensed local run artifacts.
    archive_name = "curved" if case.startswith("C") else "complex"
    historic = REPO / "runs" / ("am04-" + archive_name + "-20261130") / (case + "-acceptance.json")
    if not historic.is_file():
        pytest.skip("licensed reference archive is not installed")
    receipt = json.loads(historic.read_bytes())
    if not Path(receipt["cad"]["path"]).is_file():
        pytest.skip("reference SSD is unavailable")
    dest = tmp_path / "fresh"
    previous = (tmp_path / prior / (prior + "-acceptance.json")) if prior else None
    plan = planner.build(case, dest, REPO, predecessor=previous)
    stages = {s["role"]: s for s in plan["stages"]}
    assert len(stages) == len(plan["stages"]) == 11
    assert list(stages)[0] == "cad" and not dest.exists()
    seen = {}
    for role, row in stages.items():
        assert Path(row["run_dir"]).parent == dest
        assert Path(row["record_dir"]).parent == dest
        assert Path(row["ssd_override"]) == dest
        assert row["argv"][row["argv"].index("--run-dir")+1] == row["run_dir"]
        for path, producer in row["dynamic_inputs"].items():
            if producer.startswith("predecessor:"):
                assert producer == "predecessor:" + prior and Path(path) == previous
            else:
                assert path in seen[producer]
                assert Path(path).is_relative_to(dest)
        assert str(Path(row["run_dir"]) / "result.json") in row["products"]
        seen[role] = row["products"]
    assert plan["checkpoint_after"] == "final-save"
    assert plan["final_mesh"] in seen["final-save"] and plan["cad"] in seen["cad"]
    assert stages["solver-reopen"]["dynamic_inputs"][plan["final_mesh"]] == "final-save"
    assert stages["inspection"]["dynamic_inputs"][plan["solver_report"]] == "solver-reopen"
    assert plan["inspection_report"] in seen["inspection"]
    assert plan["seal"]["predecessor_case"] == prior
    assert ((plan["seal"]["predecessor"] == str(previous)) if prior else plan["seal"]["predecessor"] is None)
    assert Path(plan["seal"]["output"]).parent == dest
    if case.startswith("C"):
        assert plan["resume_roles"] == ["solver-reopen", "inspection", "wall-lineage"]
        assert plan["seal"]["argv"].count("--transform") == 6
    else:
        assert plan["resume_roles"] == ["solver-reopen", "inspection"]
        assert "prefill" in stages and plan["seal"]["argv"] is None
    if case == "F03":
        assert "native_coordinate_mesh.py" in {Path(x["path"]).name for x in plan["code_inputs"]}
        assert Path(stages["inspection"]["template"]["path"]).name == "F03-inspect-final-02-plan.json"
        assert Path(stages["shell"]["template"]["path"]).name == "F03-shell-04-plan.json"

