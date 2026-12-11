"""Unified AM-05 native entry for verified Fluent V221 public fixtures."""

import argparse
from pathlib import Path
import re
import sys
import time

from am05_engine import publish, read_json
from am05_native import NativeRunner, configuration, local_paths, rect_archives, rectangular
from am05_process import NativeSlotUnavailable, native_slot
from am05_runtime import (Attempt, BACKEND, CASES, GateError, RERUN, TRANSITIONS,
                          identity, qualify, require, restore, summarize, trusted_path, verify)


REPO = Path(__file__).resolve().parents[2]
CASE_TO_STAGE = {case: stage for stage, cases in CASES.items() for case in cases}
FINAL_ORDER = tuple(CASE_TO_STAGE)
STABILITY_ORDER = ("BASE", "CHT", "F03") * 2
PREVIOUS = {"C01": "C00", "C02": "C01", "C03": "C02", "F02": "F03", "F01": "F02"}


def capability(repo, case):
    require(case in CASE_TO_STAGE, "unsupported", f"Unknown case {case}")
    stage = CASE_TO_STAGE[case]
    if stage in {"AM-03", "AM-04-01"}:
        return rect_archives(repo, case)
    if case == "CHT":
        import am05_cht_adapter
        return am05_cht_adapter.supported(repo)
    import am05_curved_complex_adapter
    return am05_curved_complex_adapter.supported(repo, case)


def public_task(repo, case, task_id=None):
    supported = capability(repo, case)
    return {"schema": "am05-task/v1", "task_id": task_id or case,
            "stage": CASE_TO_STAGE[case], "case": case, "units": "mm",
            "backend": BACKEND, **supported}


def confirm_result(attempt, evidence):
    for key in ("mesh", "solver"):
        verify(evidence[key], inside=attempt.path)
    require(bool(evidence["checks"]), "evidence", "No independent evidence")
    for ref in evidence["checks"]:
        verify(ref, inside=attempt.path)
    if evidence.get("sealed"):
        verify(evidence["sealed"], inside=attempt.path)


def run_one(repo, attempts, job, runtime, *, predecessor=None, deadline=None, checkpoint=None,
            pause_saved=False, abort_label=None):
    case = job.get("case") if isinstance(job, dict) else None
    require(isinstance(case, str), "input_contract", "Task needs a string case ID")
    qualify(job, capability(repo, case))
    require(not (checkpoint or pause_saved) or case == "F03", "restore_refused",
            f"Saved-stage recovery is verified by design only for F03; {RERUN}")
    source = None
    if checkpoint:
        source, _ = restore(checkpoint, job, runtime, attempts)
    attempt = Attempt(attempts, job, runtime, parent=source["attempt"] if source else None,
                      invocation={"predecessor": predecessor, "pause_after_save": pause_saved,
                                  "controlled_abort_at": abort_label, "resume": checkpoint})
    runner = NativeRunner(repo, attempt, deadline=deadline, abort_label=abort_label)
    try:
        attempt.advance("prepared")
        if case in {"AM03", *CASES["AM-04-01"], "CHT"}:
            attempt.advance("executing")
            if case == "CHT":
                import am05_cht_adapter
                evidence = am05_cht_adapter.run(repo, attempt.path, runner)
            else:
                evidence = rectangular(repo, attempt, runner)
            attempt.advance("saved", mesh=evidence["mesh"], recovery_available=False)
            attempt.advance("reopened", solver=evidence["solver"],
                            observed_after_legacy_runner=True)
            attempt.advance("checking")
        else:
            import am05_curved_complex_adapter
            if source is None:
                attempt.advance("executing")
                saved = am05_curved_complex_adapter.generate(
                    repo, case, attempt.path, runner, predecessor=predecessor,
                )
                if case == "F03":
                    ref = attempt.checkpoint(saved["mesh"], saved["saving_receipt"],
                                             prerequisites=saved["prerequisites"])
                    if pause_saved:
                        attempt.advance("waiting", reason="intentional_post_save_pause", checkpoint=ref)
                        return attempt.finish(evidence={"checkpoint": ref})
                else:
                    attempt.advance("saved", mesh=saved["mesh"], recovery_available=False)
            else:
                saved = source
                attempt.advance("saved", parent_checkpoint=checkpoint)
            attempt.advance("reopening")
            def on_reopen(solver, metrics):
                attempt.advance("reopened", solver=solver, metrics=metrics)
                attempt.advance("checking")

            evidence = am05_curved_complex_adapter.validate(
                repo, case, attempt.path, runner, saved, predecessor=predecessor,
                resume=bool(source), on_reopen=on_reopen,
            )
        confirm_result(attempt, evidence)
        for ref in [*runtime["engine"], *(runtime[name] for name in (
            "protection", "python", "fluent", "spaceclaim",
        ))]:
            verify(ref)
        if deadline is not None and time.monotonic() >= deadline:
            attempt.advance("waiting", reason="budget_exhausted_after_checks")
            return attempt.finish(evidence=evidence, error={"kind": "budget_exhausted"})
        attempt.advance("accepted")
        return attempt.finish(evidence=evidence)
    except (ValueError, OSError, KeyError, TypeError) as exc:
        kind = getattr(exc, "kind", "execution_contract")
        outcome = "failed"
        if kind in {"resource_wait", "budget_exhausted"} and "waiting" in TRANSITIONS[attempt.phase]:
            outcome = "waiting"
        elif kind in {"aborted", "timed_out", "budget_exhausted", "resource_wait"} \
                and "aborted" in TRANSITIONS[attempt.phase]:
            outcome = "aborted"
        if outcome not in TRANSITIONS[attempt.phase]:
            raise
        attempt.advance(outcome, reason=kind)
        return attempt.finish(error={"kind": kind, "message": str(exc), "safe_rerun": RERUN})


def approved_root(path, *, exists):
    parent = trusted_path(Path(path).absolute().parent, Path.is_dir)
    root = parent / Path(path).name
    require(parent == trusted_path(local_paths(REPO)["ssd_home"], Path.is_dir)
            and re.fullmatch(r"am05-[a-z0-9][a-z0-9-]{0,79}", root.name),
            "workspace", "Use a dedicated am05-* subdirectory of the validated local SSD root")
    return trusted_path(root, Path.is_dir) if exists else root


def new_root(path):
    target = approved_root(path, exists=False)
    target.mkdir(exist_ok=False)
    return target


def batch(repo, root, order, runtime, *, seconds, name):
    tasks, plan_errors = [], {}
    for index, case in enumerate(order, 1):
        task_id = f"{name}-{index:02d}-{case}"
        try:
            tasks.append(public_task(repo, case, task_id))
        except (ValueError, OSError, KeyError, TypeError) as exc:
            tasks.append({"case": case, "stage": CASE_TO_STAGE[case], "task_id": task_id})
            plan_errors[task_id] = {"kind": getattr(exc, "kind", "qualification"), "message": str(exc)}
    publish(root / "batch-plan.json", {
        "schema": "am05-batch-plan/v1", "tasks": tasks, "runtime": runtime,
        "budget_seconds": seconds, "failure_policy": "stop_at_first_unaccepted",
        "planning_errors": plan_errors,
    })
    started = time.monotonic()
    deadline = started + seconds
    results = []
    sealed = {}
    for task in tasks:
        if time.monotonic() >= deadline:
            break
        print(f"Running {task['task_id']}", flush=True)
        try:
            task_id = task["task_id"]
            case = task["case"]
            if task_id in plan_errors:
                error = plan_errors[task_id]
                raise GateError(error["kind"], error["message"])
            result = run_one(repo, root, task, runtime, deadline=deadline,
                             predecessor=sealed.get(PREVIOUS.get(case)))
        except (ValueError, OSError, KeyError, TypeError) as exc:
            result = {**{k: task[k] for k in ("task_id", "stage", "case")}, "phase": "refused",
                      "error": {"kind": getattr(exc, "kind", "preflight"), "message": str(exc)}}
        results.append(result)
        print(f"{task['task_id']} {result['phase']}", flush=True)
        if result["phase"] != "accepted":
            break
        if result["evidence"].get("sealed"):
            sealed[case] = result["evidence"]["sealed"]
    report = summarize(tasks, results)
    report.update(seconds_elapsed=round(time.monotonic() - started, 3),
                  budget_seconds=seconds, budget_elapsed=time.monotonic() >= deadline)
    publish(root / "batch-result.json", report)
    return report


def main(argv=None):
    import json

    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_subparsers(dest="command", required=True)
    describe = action.add_parser("task", help="Print a verified public task contract")
    describe.add_argument("case", choices=FINAL_ORDER)
    run = action.add_parser("run", help="Execute one native task")
    choice = run.add_mutually_exclusive_group(required=True)
    choice.add_argument("--case", choices=FINAL_ORDER)
    choice.add_argument("--task", type=Path)
    run.add_argument("--root", type=Path, required=True, help="Existing private SSD attempts root")
    run.add_argument("--predecessor", type=Path)
    run.add_argument("--resume", type=Path)
    run.add_argument("--pause-after-save", action="store_true")
    run.add_argument("--controlled-abort-at")
    run.add_argument("--timeout", type=float, default=1800)
    suite = action.add_parser("batch", help="Execute a predefined ordered native matrix in a new SSD root")
    suite.add_argument("suite", choices=("stability", "regression"))
    suite.add_argument("--root", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        if args.command == "task":
            print(json.dumps(public_task(REPO, args.case), ensure_ascii=False, indent=2))
            return 0
        runtime = configuration(REPO)
        with native_slot():
            if args.command == "batch":
                root = new_root(args.root)
                stable = args.suite == "stability"
                report = batch(REPO, root, STABILITY_ORDER if stable else FINAL_ORDER, runtime,
                               seconds=5400 if stable else 14400, name=args.suite)
            else:
                require(0 < args.timeout <= 14400, "budget", "One-task timeout is out of range")
                task = public_task(REPO, args.case) if args.case else read_json(args.task)
                predecessor = identity(args.predecessor) if args.predecessor else None
                checkpoint = identity(args.resume) if args.resume else None
                report = run_one(REPO, approved_root(args.root, exists=True), task, runtime, predecessor=predecessor,
                                 deadline=time.monotonic() + args.timeout, checkpoint=checkpoint,
                                 pause_saved=args.pause_after_save, abort_label=args.controlled_abort_at)
        print(json.dumps(report, ensure_ascii=False, indent=2))
        return int(report["phase"] != "accepted")
    except (NativeSlotUnavailable, ValueError, OSError, KeyError, TypeError) as exc:
        print(json.dumps({"phase": "refused", "reason": getattr(exc, "kind", "preflight"),
                          "message": str(exc)}, ensure_ascii=False), file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
