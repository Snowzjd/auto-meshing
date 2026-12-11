import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "auto-meshing" / "scripts"))
import am05_cli
from am05_runtime import GateError


def fixture_task(repo, case, task_id):
    return {"case": case, "stage": am05_cli.CASE_TO_STAGE[case], "task_id": task_id}


def test_batch_only_passes_predecessor_to_its_own_family(monkeypatch, tmp_path):
    monkeypatch.setattr(am05_cli, "public_task", fixture_task)
    seen = []

    def execute(repo, root, job, runtime, *, deadline, predecessor):
        seen.append((job["case"], predecessor))
        return {**job, "phase": "accepted", "evidence": {"sealed": job["case"]}}

    monkeypatch.setattr(am05_cli, "run_one", execute)
    case_order = ("C00", "C01", "C02", "C03", "F03", "F02", "F01")
    report = am05_cli.batch(tmp_path, tmp_path, case_order, {}, seconds=5, name="fixture")
    assert report["phase"] == "accepted"
    assert seen == [("C00", None), ("C01", "C00"), ("C02", "C01"),
                    ("C03", "C02"), ("F03", None), ("F02", "F03"), ("F01", "F02")]


def test_batch_records_invalid_capability_and_remaining_cases(monkeypatch, tmp_path):
    def task(repo, case, task_id):
        if case == "W01":
            raise GateError("input_contract", "wrong input")
        return fixture_task(repo, case, task_id)

    def execute(repo, root, job, runtime, *, deadline, predecessor):
        return {**job, "phase": "accepted", "evidence": {}}

    monkeypatch.setattr(am05_cli, "public_task", task)
    monkeypatch.setattr(am05_cli, "run_one", execute)
    result = am05_cli.batch(tmp_path, tmp_path, ("AM03", "W01", "W02"), {}, seconds=5, name="fixture")
    assert result["phase"] == "incomplete"
    assert [row["phase"] for row in result["cases"]] == ["accepted", "refused", "not_run"]
    assert result["cases"][1]["error"]["kind"] == "input_contract"
