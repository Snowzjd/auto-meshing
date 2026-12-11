"""AM-05 task contracts and durable execution records for the verified V221 routes."""

import hashlib
import os
import re
import stat
import uuid
from datetime import datetime, timezone
from pathlib import Path

from am05_engine import fingerprint, publish, read_json


CASES = {
    "AM-03": ("AM03",),
    "AM-04-01": ("BASE", "L01", "L02", "W01", "W02", "H01", "H02"),
    "AM-04-02": ("CHT",),
    "AM-04-03": ("C00", "C01", "C02", "C03"),
    "AM-04-04": ("F03", "F02", "F01"),
}
BACKEND = {"product": "fluent", "version": "22.1", "family": "hexcore_hybrid"}
TRANSITIONS = {
    "preparing": {"prepared", "failed"},
    "prepared": {"executing", "saved", "waiting", "failed"},
    "executing": {"saved", "aborted", "failed"},
    "saved": {"reopening", "reopened", "waiting", "failed"},
    "reopening": {"reopened", "aborted", "failed"},
    "reopened": {"checking", "failed"},
    "checking": {"accepted", "aborted", "waiting", "failed"},
    "waiting": set(),
    "aborted": set(),
    "failed": set(),
    "accepted": set(),
}
RERUN = "start_from_native_cad_in_a_new_attempt"


class GateError(ValueError):
    def __init__(self, kind, message):
        super().__init__(message)
        self.kind = kind


def require(condition, kind, message):
    if not condition:
        raise GateError(kind, message)


def utc():
    return datetime.now(timezone.utc).isoformat()


def trusted_path(path, kind):
    path = Path(os.path.abspath(path))
    for component in [*reversed(path.parents), path]:
        info = component.lstat()
        require(not stat.S_ISLNK(info.st_mode)
                and not getattr(info, "st_file_attributes", 0) & 0x400,
                "artifact_identity", f"Redirected path: {component}")
    require(kind(path), "artifact_identity", f"Invalid artifact path: {path}")
    return path


def identity(path, *, inside=None, allow_empty=False):
    path = trusted_path(path, Path.is_file)
    if inside is not None:
        require(path.is_relative_to(inside), "artifact_identity", f"Outside attempt: {path}")
    with path.open("rb") as stream:
        before = os.fstat(stream.fileno())
        require(stat.S_ISREG(before.st_mode) and (allow_empty or before.st_size > 0),
                "artifact_identity", f"Empty or irregular artifact: {path}")
        if inside is not None:
            require(before.st_nlink == 1, "artifact_identity", f"Aliased attempt output: {path}")
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
        after = os.fstat(stream.fileno())
    require((before.st_size, before.st_mtime_ns, before.st_ino) ==
            (after.st_size, after.st_mtime_ns, after.st_ino),
            "artifact_identity", f"Artifact changed during verification: {path}")
    return {"path": str(path), "bytes": after.st_size, "sha256": digest}


def verify(ref, *, inside=None):
    require(isinstance(ref, dict) and set(ref) == {"path", "bytes", "sha256"},
            "artifact_identity", "Invalid file reference")
    actual = identity(ref["path"], inside=inside)
    require(actual == ref, "artifact_identity", f"Artifact identity changed: {ref['path']}")
    return Path(actual["path"])


def qualify(job, supported):
    expected = {"schema", "task_id", "stage", "case", "units", "backend", "source", "contract"}
    require(isinstance(job, dict) and set(job) == expected and job["schema"] == "am05-task/v1",
            "input_contract", "Invalid task schema")
    require(isinstance(job["task_id"], str) and
            re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,63}", job["task_id"]),
            "input_contract", "Invalid task ID")
    require(job["units"] == "mm", "input_contract", "This capability requires millimetres")
    require(job["backend"] == BACKEND, "unsupported", "Unsupported backend or cell family")
    stage, case = job["stage"], job["case"]
    require(isinstance(stage, str) and isinstance(case, str) and case in CASES.get(stage, ()),
            "unsupported", "Case does not match a verified stage")
    require(job["source"] == supported["source"] and job["contract"] == supported["contract"],
            "input_contract", "CAD input or frozen contract differs from the verified capability")
    for ref in [*job["source"], *job["contract"]]:
        verify(ref)
    return job


class Attempt:
    """Append-only state plus one exclusive result and saved boundary per attempt."""

    def __init__(self, root, task, runtime, *, parent=None, invocation=None):
        self.root = trusted_path(root, Path.is_dir)
        self.id = uuid.uuid4().hex
        self.path = self.root / self.id
        self.path.mkdir(exist_ok=False)
        self.task = task
        self.binding = fingerprint({"task": task, "runtime": runtime})
        self.parent = parent
        self.phase = "preparing"
        self.started_at = utc()
        self.index = 0
        publish(self.path / "attempt.json", {
            "schema": "am05-attempt/v1", "attempt": self.id, "parent": parent,
            "started_at": self.started_at, "binding_sha256": self.binding,
            "task": task, "runtime": runtime, "invocation": invocation or {},
        })
        self._record({})

    def _record(self, detail):
        publish(self.path / f"state-{self.index:03d}.json", {
            "phase": self.phase, "attempt": self.id,
            "binding_sha256": self.binding, "at": utc(), "detail": detail,
        })
        self.index += 1

    def advance(self, phase, **detail):
        require(phase in TRANSITIONS[self.phase], "state", f"{self.phase} cannot become {phase}")
        self.phase = phase
        self._record(detail)

    def checkpoint(self, mesh, saving_receipt, *, prerequisites=None):
        require(self.phase == "executing", "state", "Checkpoint requires a completed native save")
        verify(mesh, inside=self.path)
        verify(saving_receipt, inside=self.path)
        publish(self.path / "checkpoint.json", {
            "schema": "am05-native-checkpoint/v1", "attempt": self.id,
            "binding_sha256": self.binding, "phase": "saved", "mesh": mesh,
            "saving_receipt": saving_receipt, "prerequisites": prerequisites or [],
            "attempt_record": identity(self.path / "attempt.json"),
        })
        checkpoint = identity(self.path / "checkpoint.json")
        self.advance("saved", checkpoint=checkpoint)
        return checkpoint

    def finish(self, *, evidence=None, error=None):
        require(not TRANSITIONS[self.phase], "state", "Cannot publish an unfinished result")
        result = {
            "schema": "am05-result/v1", "phase": self.phase, "attempt": self.id,
            "task_id": self.task["task_id"], "stage": self.task["stage"], "case": self.task["case"],
            "binding_sha256": self.binding, "parent": self.parent, "started_at": self.started_at,
            "finished_at": utc(), "evidence": evidence or {}, "error": error,
        }
        publish(self.path / "result.json", result)
        return result


def restore(checkpoint_ref, task, runtime, attempts_root):
    attempts_root = trusted_path(attempts_root, Path.is_dir)
    path = verify(checkpoint_ref, inside=attempts_root)
    source = path.parent
    record = read_json(path)
    require(isinstance(record, dict) and source.parent == attempts_root and path.name == "checkpoint.json"
            and re.fullmatch(r"[0-9a-f]{32}", source.name)
            and record.get("attempt") == source.name
            and record.get("schema") == "am05-native-checkpoint/v1"
            and record.get("phase") == "saved",
            "restore_refused", "Checkpoint is not bound to its producing attempt")
    manifest_path = verify(record["attempt_record"], inside=source)
    manifest = read_json(manifest_path)
    expected = fingerprint({"task": task, "runtime": runtime})
    require(manifest_path.name == "attempt.json" and manifest["attempt"] == source.name
            and manifest["task"] == task and manifest["runtime"] == runtime
            and expected == record["binding_sha256"] == manifest["binding_sha256"],
            "restore_refused", "Checkpoint identity differs from the current task or runtime")
    entries = sorted(source.glob("state-*.json"))
    require(bool(entries) and [entry.name for entry in entries] ==
            [f"state-{index:03d}.json" for index in range(len(entries))],
            "restore_refused", "Checkpoint state sequence has missing or unexpected records")
    journal = [read_json(verify(identity(entry, inside=source), inside=source)) for entry in entries]
    require(all(isinstance(state, dict) and state.get("attempt") == source.name
                and state.get("binding_sha256") == expected and isinstance(state.get("detail"), dict)
                for state in journal),
            "restore_refused", "Checkpoint journal has a foreign state")
    phases = [state.get("phase") for state in journal]
    require(phases[0] == "preparing" and all(
        after in TRANSITIONS.get(before, set()) for before, after in zip(phases, phases[1:])
    ), "restore_refused", "Checkpoint journal contains an illegal transition")
    require(any(state["phase"] == "saved" and state["detail"].get("checkpoint") == checkpoint_ref
                for state in journal) and phases[-1] in {"waiting", "aborted"},
            "restore_refused", "Checkpoint lacks a recoverable saved state")
    result = read_json(verify(identity(source / "result.json", inside=source), inside=source))
    require(isinstance(result, dict) and result.get("attempt") == source.name
            and result.get("phase") == phases[-1] and result.get("binding_sha256") == expected,
            "restore_refused", "Checkpoint terminal result does not match the journal")
    verified_mesh = verify(record["mesh"], inside=source)
    verify(record["saving_receipt"], inside=source)
    for ref in record["prerequisites"]:
        verify(ref, inside=source)
    return record, verified_mesh


def summarize(planned, results):
    items = {(row["stage"], row["case"], row["task_id"]): row for row in results}
    cases = []
    for task in planned:
        key = (task["stage"], task["case"], task["task_id"])
        cases.append(items.pop(key, {"stage": key[0], "case": key[1], "task_id": key[2],
                                    "phase": "not_run"}))
    require(not items and len(results) == len({r["task_id"] for r in results}),
            "batch", "Duplicate or unexpected batch results")
    return {"schema": "am05-batch/v1", "cases": cases,
            "phase": "accepted" if cases and all(x["phase"] == "accepted" for x in cases)
            else "incomplete"}
