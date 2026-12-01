"""Offline AM-05 lifecycle and evidence evaluator. No native programs are launched."""

import argparse
import hashlib
import json
import math
import os
import re
import stat
import sys
import tempfile
from pathlib import Path

SCHEMA = "am05-simulation/v1"
CHECKPOINT = "am05-checkpoint/v2"
PREDECESSORS = {"AM-05": "AM-04", "AM-06": "AM-05"}
GATES = ("units", "regions", "interfaces", "cell_families", "volume", "quality", "layers", "reopen")
RESOURCE_WINDOWS = {"ready": "pre_start", "imported": "mesh_in_progress"}
OUTCOMES = {"pass", "fail", "missing", "needs_review", "not_applicable"}
ORIGINS = {"synthetic", "historical_replay", "fresh_native"}
OPERATIONS = {
    "resource_sample", "import_ok", "import_failure", "naming_failure",
    "interrupted", "mesh_written", "reopened", "gate", "finish",
}


class ContractError(ValueError):
    """The request or evidence failed its declared contract."""


def require(condition, message):
    if not condition:
        raise ContractError(message)


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
                      allow_nan=False).encode("utf-8")


def fingerprint(value):
    return hashlib.sha256(canonical(value)).hexdigest()


def nonblank(value):
    return isinstance(value, str) and bool(value.strip())


def is_hash(value):
    return isinstance(value, str) and re.fullmatch("[0-9a-f]{64}", value) is not None


def finite(value):
    return type(value) in (int, float) and -math.inf < value < math.inf


def safe_name(value):
    return (
        isinstance(value, str)
        and re.fullmatch(r"[A-Za-z0-9_-]{1,64}", value) is not None
        and re.fullmatch(r"CON|PRN|AUX|NUL|COM[0-9]|LPT[0-9]", value, re.I) is None
    )


def safe_path(root, relative):
    require(isinstance(relative, str), "missing relative path")
    parts = relative.split("/")
    for part in parts:
        require(re.fullmatch(r"[A-Za-z0-9_-][A-Za-z0-9_.-]*", part) is not None
                and not part.endswith(".") and safe_name(part.split(".")[0]), "unsafe path")
    path = root
    for part in parts:
        path = path / part
        try:
            info = path.lstat()
        except FileNotFoundError:
            continue
        require(not stat.S_ISLNK(info.st_mode)
                and not getattr(info, "st_file_attributes", 0) & 0x400,
                "link or reparse path")
    return path


def artifact(root, declared):
    require(isinstance(declared, dict) and set(declared) == {"path", "bytes", "sha256"},
            "invalid artifact reference")
    require(is_hash(declared["sha256"]) and type(declared["bytes"]) is int
            and declared["bytes"] > 0, "invalid artifact identity")
    path = safe_path(root, declared["path"])
    require(path.is_file(), f"missing artifact {declared['path']}")
    digest = hashlib.sha256()
    length = 0
    with path.open("rb") as stream:
        while block := stream.read(1024 * 1024):
            length += len(block)
            digest.update(block)
    require(length == declared["bytes"] and digest.hexdigest() == declared["sha256"],
            f"artifact identity changed: {declared['path']}")
    return declared


def binding(request, root):
    """Return the canonical context and verify the current source bytes."""
    require(isinstance(request, dict) and set(request) == {"schema", "context", "events"}
            and request["schema"] == SCHEMA, "unsupported simulation schema")
    context = request["context"]
    fields = {"stage", "case_id", "case_scope", "run_id", "units", "contract", "backend",
              "producer", "reader", "inputs", "parameters", "predecessors", "budget"}
    require(isinstance(context, dict) and set(context) == fields, "incomplete run context")
    require(isinstance(context["stage"], str) and context["stage"] in PREDECESSORS
            and safe_name(context["case_id"]) and safe_name(context["run_id"])
            and nonblank(context["case_scope"]), "invalid stage or case identity")
    require(context["units"] == "SI", "simulation requires SI output units")
    contract = context["contract"]
    require(isinstance(contract, dict) and set(contract) == {"version", "not_applicable"}
            and nonblank(contract["version"]), "invalid gate contract")
    exceptions = contract["not_applicable"]
    require(isinstance(exceptions, dict) and set(exceptions) <= {"interfaces", "layers"}
            and all(nonblank(reason) for reason in exceptions.values()), "invalid applicability")
    backend = context["backend"]
    require(isinstance(backend, dict) and set(backend) == {"name", "version"}
            and all(nonblank(item) for item in backend.values()), "invalid backend identity")
    for key in ("producer", "reader"):
        tool = context[key]
        require(isinstance(tool, dict) and set(tool) == {"name", "version", "code_sha256", "dependencies_sha256"}
                and nonblank(tool["name"]) and nonblank(tool["version"])
                and is_hash(tool["code_sha256"]) and is_hash(tool["dependencies_sha256"]),
                f"invalid {key} identity")
    require(context["producer"]["code_sha256"] != context["reader"]["code_sha256"],
            "independent reader code identity required")
    inputs = context["inputs"]
    require(isinstance(inputs, list) and inputs, "missing inputs")
    paths = [artifact(root, ref)["path"].casefold() for ref in inputs]
    require(len(set(paths)) == len(paths), "duplicate input path")
    require(isinstance(context["parameters"], dict), "invalid parameter inventory")
    require(isinstance(context["predecessors"], list), "invalid predecessor claims")
    budget = context["budget"]
    require(isinstance(budget, dict) and set(budget) == {"max_elapsed_s", "min_available_bytes"}
            and finite(budget["max_elapsed_s"]) and budget["max_elapsed_s"] > 0
            and type(budget["min_available_bytes"]) is int and budget["min_available_bytes"] > 0,
            "invalid simulated budget")
    events = request["events"]
    require(isinstance(events, list) and events, "missing simulation events")
    return fingerprint(context)


def validate_evidence(evidence, state, context, identity, root):
    fields = {"run_id", "binding_sha256", "gate", "outcome", "origin", "artifact", "parents",
              "producer", "reader", "units", "method", "reason"}
    require(isinstance(evidence, dict) and set(evidence) == fields, "incomplete gate evidence")
    gate, origin, outcome = (evidence[key] for key in ("gate", "origin", "outcome"))
    require(isinstance(gate, str) and gate in GATES and gate not in state["gates"],
            "invalid or duplicate gate")
    require(isinstance(origin, str) and origin in ORIGINS and isinstance(outcome, str)
            and outcome in OUTCOMES, "invalid origin or outcome")
    require(evidence["run_id"] == context["run_id"] and evidence["binding_sha256"] == identity,
            "foreign run or context in gate evidence")
    require(all(evidence[key] == context[key] for key in ("producer", "reader", "units")),
            "gate toolchain or units differ")
    require(nonblank(evidence["method"]), "missing gate method")
    require(evidence["artifact"] == state["artifact"]
            and evidence["parents"] == context["inputs"], "gate artifact lineage differs")
    artifact(root, evidence["artifact"])
    if outcome == "not_applicable":
        allowed = context["contract"]["not_applicable"].get(gate)
        require(allowed is not None and evidence["reason"] == allowed, "unapproved gate exemption")
    if outcome in {"fail", "missing", "needs_review"}:
        require(nonblank(evidence["reason"]), "missing reason for unresolved gate")
    if origin != "synthetic":
        outcome = "needs_review"
    return {
        "outcome": outcome, "declared_outcome": evidence["outcome"], "origin": origin,
        "evidence_sha256": fingerprint(evidence),
        "reason": evidence["reason"] if origin == "synthetic" else "origin_requires_independent_validation",
    }


def initial_state():
    return dict(phase="ready", elapsed_s=0, artifact=None, gates={}, failure=None,
                resource_samples=dict.fromkeys(RESOURCE_WINDOWS.values(), "missing"))


def advance(state, event, request, identity, root):
    context = request["context"]
    require(isinstance(event, dict), "invalid simulation event")
    op = event.get("op")
    require(isinstance(op, str) and op in OPERATIONS, "unknown simulation event")
    payload = {
        "resource_sample": {"available_bytes"}, "mesh_written": {"artifact"},
        "reopened": {"artifact", "reader"}, "gate": {"evidence"},
    }
    require(set(event) == {"op", "elapsed_s"} | payload.get(op, set()), "invalid event fields")
    elapsed = event["elapsed_s"]
    require(finite(elapsed) and elapsed >= state["elapsed_s"], "invalid simulated clock")
    state = dict(state, elapsed_s=elapsed, gates=dict(state["gates"]),
                 resource_samples=dict(state["resource_samples"]))
    budget = context["budget"]
    if elapsed >= budget["max_elapsed_s"]:
        return dict(state, phase="failed", failure="simulated_timeout")
    if op == "resource_sample":
        available = event["available_bytes"]
        require(type(available) is int and available >= 0, "invalid simulated memory sample")
        low_memory = available < budget["min_available_bytes"]
        window = RESOURCE_WINDOWS.get(state["phase"])
        if window is not None:
            state["resource_samples"][window] = "fail" if low_memory else "pass"
        if low_memory:
            return dict(state, phase="failed", failure="simulated_low_memory")
        return state
    if op in {"import_failure", "naming_failure", "interrupted"}:
        expected = {"import_failure": {"ready"}, "naming_failure": {"imported", "reopened"},
                    "interrupted": {"ready", "imported", "written", "reopened"}}
        require(state["phase"] in expected[op], "out-of-order failure event")
        return dict(state, phase="failed", failure=f"simulated_{op}")
    expected = {"import_ok": "ready", "mesh_written": "imported", "reopened": "written",
                "gate": "reopened", "finish": "reopened"}
    require(state["phase"] == expected[op], f"out-of-order {op}")
    if op == "import_ok":
        state["phase"] = "imported"
    elif op == "mesh_written":
        ref = artifact(root, event["artifact"])
        output = safe_path(root, ref["path"])
        require(not any(output.samefile(safe_path(root, source["path"])) for source in context["inputs"]),
                "output path aliases an input")
        state.update(phase="written", artifact=ref)
    elif op == "reopened":
        require(event["reader"] == context["reader"] and event["artifact"] == state["artifact"],
                "independent reopen identity differs")
        artifact(root, state["artifact"])
        state["phase"] = "reopened"
    elif op == "gate":
        evidence = event["evidence"]
        gate_result = validate_evidence(evidence, state, context, identity, root)
        state["gates"][evidence["gate"]] = gate_result
    else:
        state["phase"] = "completed"
    return state


def read_json(path):
    def unique(pairs):
        values = {}
        for key, value in pairs:
            require(key not in values, f"duplicate JSON key {key}")
            values[key] = value
        return values

    with path.open(encoding="utf-8") as stream:
        return json.load(stream, object_pairs_hook=unique)


def publish(path, value):
    """Publish a complete file without replacing even a competing writer's file."""
    encoded = canonical(value) + b"\n"
    fd, name = tempfile.mkstemp(prefix=".pending-", dir=path.parent)
    try:
        with os.fdopen(fd, "wb") as stream:
            stream.write(encoded)
            stream.flush()
            os.fsync(stream.fileno())
        os.link(name, path)
    except FileExistsError as exc:
        raise ContractError(f"checkpoint publication conflict: {path.name}") from exc
    finally:
        os.unlink(name)


def checkpoint(identity, event_plan, index, state, error):
    return dict(schema=CHECKPOINT, binding_sha256=identity, events_sha256=event_plan,
                index=index, state=state, error=error)


def checkpoint_path(directory, index):
    return safe_path(directory, f"checkpoint-{index:06d}.json")


def transition(state, event, request, identity, root, *, last):
    try:
        updated = advance(state, event, request, identity, root)
        require(updated["phase"] != "completed" or last, "trailing events after finish")
        return updated, None
    except (ValueError, OSError) as exc:
        return dict(state, phase="failed", failure="simulation_contract_error"), str(exc)


def report(request, state, identity, index, error):
    context = request["context"]
    gates = {gate: state["gates"].get(gate, dict(outcome="missing")) for gate in GATES}
    counts = {outcome: sum(item["outcome"] == outcome for item in gates.values())
              for outcome in sorted(OUTCOMES)}
    incomplete = counts["missing"] + counts["needs_review"]
    resource_samples = state["resource_samples"]
    incomplete_resources = sum(sample == "missing" for sample in resource_samples.values())
    passed = (state["phase"] == "completed" and not incomplete and not counts["fail"]
              and all(sample == "pass" for sample in resource_samples.values()))
    return dict(
        mode="offline_preparation", case_id=context["case_id"], case_scope=context["case_scope"],
        run_id=context["run_id"], binding_sha256=identity, checkpoint_index=index,
        job_state=state["phase"], offline_checks_passed=passed, artifact=state["artifact"],
        gates=gates, gate_counts=counts, incomplete_gate_count=incomplete,
        simulated_resource_samples=resource_samples, incomplete_resource_sample_count=incomplete_resources,
        failure=state["failure"], error=error,
        restart_from="new_run_id_with_current_inputs" if state["failure"] else None,
        stage_eligibility="blocked", predecessor=dict(
            stage=PREDECESSORS[context["stage"]], status="independent_qualification_required",
            untrusted_claim_count=len(context["predecessors"]),
        ),
    )


def simulate(request, artifact_root, run_root, *, resume=False, max_events=None):
    """Evaluate a fixed synthetic event plan and return a bounded preparation report."""
    require(max_events is None or type(max_events) is int and max_events > 0, "invalid event limit")
    root, run_root = Path(artifact_root).resolve(strict=True), Path(run_root).resolve(strict=True)
    identity = binding(request, root)
    context, events = request["context"], request["events"]
    event_plan = fingerprint(events)
    directory = safe_path(run_root, context["case_id"])
    directory.mkdir(exist_ok=True)
    directory = safe_path(directory, context["run_id"])
    state, error, index = initial_state(), None, 0
    if resume:
        require(directory.is_dir(), "checkpoint directory missing")
        entries = sorted(p.name for p in directory.iterdir())
        expected = [checkpoint_path(directory, step).name for step in range(len(entries))]
        require(entries and entries == expected and len(entries) <= len(events) + 1,
                "incomplete checkpoint chain or concurrent writer")
        for index in range(len(entries)):
            if index:
                require(state["phase"] not in {"completed", "failed"}, "checkpoint after terminal state")
                state, error = transition(state, events[index - 1], request, identity, root, last=index == len(events))
            restored = read_json(checkpoint_path(directory, index))
            require(canonical(restored) == canonical(checkpoint(identity, event_plan, index, state, error)),
                    "checkpoint does not match current run, replay or artifact identity")
        require(error is None, "checkpoint records invalid evidence; start a new run")
    else:
        try:
            directory.mkdir()
        except FileExistsError as exc:
            raise ContractError("run directory already exists; use exact resume or a new run ID") from exc
        publish(checkpoint_path(directory, 0), checkpoint(identity, event_plan, 0, state, None))
    stop = len(events) if max_events is None else min(len(events), index + max_events)
    while index < stop and state["phase"] not in {"completed", "failed"}:
        state, error = transition(state, events[index], request, identity, root, last=index + 1 == len(events))
        index += 1
        publish(checkpoint_path(directory, index), checkpoint(identity, event_plan, index, state, error))
    binding(request, root)
    if state["artifact"] is not None:
        artifact(root, state["artifact"])
    return report(request, state, identity, index, error)


def batch(cases, artifact_root, run_root):
    require(isinstance(cases, list) and cases, "empty batch")
    results = []
    case_ids = set()
    for item in cases:
        require(isinstance(item, dict) and set(item) == {"required", "request"}
                and type(item["required"]) is bool, "invalid batch entry")
        request = item["request"]
        context = request.get("context") if isinstance(request, dict) else None
        name = context.get("case_id") if isinstance(context, dict) else None
        require(safe_name(name) and name.casefold() not in case_ids, "invalid or duplicate batch case ID")
        case_ids.add(name.casefold())
        try:
            result = simulate(request, artifact_root, run_root)
        except (ValueError, OSError) as exc:
            result = dict(case_id=name, job_state="invalid", offline_checks_passed=False,
                          incomplete_gate_count=len(GATES), incomplete_resource_sample_count=len(RESOURCE_WINDOWS),
                          error=str(exc))
        results.append(dict(result, required=item["required"]))
    required = [result for result in results if result["required"]]
    require(required, "batch requires at least one mandatory case")
    return dict(
        mode="offline_preparation", stage_eligibility="blocked", cases=results,
        offline_checks_passed=all(result["offline_checks_passed"] for result in required),
        incomplete_case_count=sum(result["job_state"] not in {"completed", "failed"}
                                  or result["incomplete_gate_count"] > 0
                                  or result["incomplete_resource_sample_count"] > 0 for result in results),
        required_unpassed_count=sum(not result["offline_checks_passed"] for result in required),
    )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("request", type=Path)
    parser.add_argument("--artifact-root", type=Path, required=True)
    parser.add_argument("--run-root", type=Path, required=True)
    parser.add_argument("--batch", action="store_true")
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--max-events", type=int)
    args = parser.parse_args(argv)
    try:
        request = read_json(args.request)
        if args.batch:
            require(not args.resume and args.max_events is None, "batch does not use resume or event limits")
            result = batch(request, args.artifact_root, args.run_root)
        else:
            result = simulate(request, args.artifact_root, args.run_root,
                              resume=args.resume, max_events=args.max_events)
    except (ValueError, OSError) as exc:
        print(str(exc), file=sys.stderr)
        return 2
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0 if result["offline_checks_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())

