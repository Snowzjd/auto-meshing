import sys
import json
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "auto-meshing" / "scripts"))
from am05_runtime import Attempt, BACKEND, GateError, identity, qualify, restore, summarize


@pytest.fixture
def strict_task(tmp_path):
    cad = tmp_path / "source.scdoc"
    cad.write_text("test bytes", encoding="utf-8")
    supported = {"source": [identity(cad)], "contract": [identity(cad)]}
    job = {"schema": "am05-task/v1", "task_id": "f03-test", "stage": "AM-04-04",
           "case": "F03", "units": "mm", "backend": BACKEND, **supported}
    return job, supported


def test_public_task_rejects_wrong_units_identity_and_stage(strict_task):
    job, supported = strict_task
    assert qualify(job, supported) == job
    for changed in (dict(job, units="m"), dict(job, stage="AM-04-03"),
                    dict(job, backend={**BACKEND, "version": "25.2"}),
                    dict(job, source=[])):
        with pytest.raises(GateError):
            qualify(changed, supported)
    Path(job["source"][0]["path"]).write_text("wrong source", encoding="utf-8")
    with pytest.raises(GateError, match="changed"):
        qualify(job, supported)


def test_checkpoint_and_recovery_are_bound_to_saved_bytes(tmp_path, strict_task):
    job, _ = strict_task
    config = {"adapter": "fixture 1"}
    run = Attempt(tmp_path, job, config)
    with pytest.raises(GateError, match="cannot become"):
        run.advance("accepted")
    run.advance("prepared")
    run.advance("executing")
    mesh = run.path / "mesh.msh.h5"
    mesh.write_bytes(b"test mesh")
    receipt = run.path / "native.log"
    receipt.write_bytes(b"test native save")
    ref = run.checkpoint(identity(mesh), identity(receipt))
    with pytest.raises(GateError, match="recoverable"):
        restore(ref, job, config, tmp_path)
    run.advance("waiting")
    run.finish()
    checkpoint, saved = restore(ref, job, config, tmp_path)
    assert checkpoint["attempt"] == run.id and saved == mesh
    with pytest.raises(GateError, match="identity"):
        restore(ref, job, {"adapter": "different"}, tmp_path)
    journal = run.path / "state-001.json"
    state = journal.read_bytes()
    journal.unlink()
    with pytest.raises(GateError, match="state sequence"):
        restore(ref, job, config, tmp_path)
    journal.write_text(json.dumps({**json.loads(state), "attempt": "foreign"}), encoding="utf-8")
    with pytest.raises(GateError, match="foreign state"):
        restore(ref, job, config, tmp_path)
    journal.write_bytes(state)
    mesh.write_bytes(b"corrupt")
    with pytest.raises(GateError, match="changed"):
        restore(ref, job, config, tmp_path)


def test_batch_preserves_incomplete_cases(strict_task):
    job, _ = strict_task
    other = {**job, "task_id": "next"}
    result = {"task_id": job["task_id"], "phase": "aborted", "stage": job["stage"], "case": job["case"]}
    report = summarize([job, other], [result])
    assert report["phase"] == "incomplete"
    assert [entry["phase"] for entry in report["cases"]] == ["aborted", "not_run"]
