"""Adapt the frozen AM-04-02 dual-region replay to the AM-05 supervisor."""

from decimal import Decimal
import hashlib
import os
from pathlib import Path
import shutil
import sys
from types import ModuleType

from am05_engine import publish, read_json
from am05_runtime import identity, require, trusted_path, verify


CAD_SHA = "a7950c60d3b1c05fb19c501e8b43a220c0db08c07d512f39c1af02ddcff68135"
MANIFEST_SHA = "ca668e4b33becddf6b6992683ac77459c74d6e8b6b28925282441cb583ba6ded"
ACCEPTANCE_SHA = "34a519f0a5608f49942d8a12a315c20671f15d2171357312068a999d03598a90"
PLANNER_SHA = "9152f7a4e459780e7f85a16093f361e72873e401eea7bb51d3a90ec77821ddc3"
LEGACY_GUARD_SHA = "17f9c2d24b6cf9116940500eb55a3cbb7ec142903e8672870aaacd2a2eb55774"
CENSUS_SOURCE_SHA = "cf4a7b8b16423eea4ce6e703cdf2d88ed61df4b5924f2fae179f1ce59523db22"
SIBLINGS = ("AM-03", "BASE", "L01", "L02", "W01", "W02", "H01", "H02")
STAGE_COUNT = 23
PRIVATE_SSD_STAGES = {"roundtrip-02", "final-solver-02"}


def frozen_ref(path, sha256):
    ref = identity(path)
    require(ref["sha256"] == sha256, "artifact_identity", f"Frozen CHT identity changed: {path}")
    return ref


def supported(repo):
    """Return exact input and contract identities for the public two-body case."""
    archive = Path(repo) / "runs/am04-solid-fluid-20261130"
    manifest = frozen_ref(archive / "AM04-02-file-identities.json", MANIFEST_SHA)
    cad = [ref for ref in read_json(verify(manifest))["files"]
           if Path(ref["path"]).suffix.lower() == ".scdoc" and ref["sha256"] == CAD_SHA]
    require(len(cad) == 1, "input_contract", "Expected one frozen native CHT source")
    verify(cad[0])
    return {
        "source": cad,
        "contract": [
            manifest,
            frozen_ref(archive / "AM04-02-acceptance.json", ACCEPTANCE_SHA),
        ],
    }


def execute_module(name, ref):
    path = Path(ref["path"])
    raw = path.read_bytes()
    require(len(raw) == ref["bytes"] and hashlib.sha256(raw).hexdigest() == ref["sha256"],
            "artifact_identity", f"Frozen CHT module changed before loading: {path}")
    module = ModuleType(name)
    module.__file__ = str(path)
    sys.modules[name] = module
    exec(compile(raw, str(path), "exec"), module.__dict__)
    return module


def frozen_plan(repo, case):
    runs = Path(repo) / "runs"
    planner = frozen_ref(runs / "am04-curved-20261130/replay_cht_regression.py", PLANNER_SHA)
    legacy_guard = frozen_ref(runs / "am04-solid-fluid-20261129/tools/run_guarded.py", LEGACY_GUARD_SHA)
    legacy_name, planner_name = "run_guarded", "_am05_frozen_cht_replay"
    original_modules = {name: sys.modules.get(name) for name in (legacy_name, planner_name)}
    original_search_path = sys.path.copy()
    try:
        execute_module(legacy_name, legacy_guard)
        replay = execute_module(planner_name, planner)
        steps = replay.stages(case)
        plan = replay.plan_for(case, steps)
    finally:
        sys.path[:] = original_search_path
        for name, module in original_modules.items():
            if module is None:
                sys.modules.pop(name, None)
            else:
                sys.modules[name] = module
    require(len(steps) == STAGE_COUNT and steps[-1].name == "seal-cht-branch",
            "input_contract", "Unexpected frozen CHT stage sequence")
    plan["source_pins"].append(frozen_ref(
        Path(repo) / "auto-meshing/scripts/export_v221_spatial_metrics.c", CENSUS_SOURCE_SHA
    ))
    for ref in plan["source_pins"]:
        verify(ref)
    return plan, steps


def same_bytes(first, second):
    return all(first[key] == second[key] for key in ("bytes", "sha256"))


def direct_argv(step, case):
    argv = step.argv(case)
    if step.native_guard:
        # The new supervisor already owns the complete process tree. The
        # frozen CHT sealer checks the native reports and launch transcripts.
        argv = argv[argv.index("--") + 1:]
    require(Path(argv[0]).resolve(strict=True) == Path(sys.executable).resolve(strict=True)
            and argv[1:5] == ["-B", "-u", "-X", "utf8"] and Path(argv[5]) == step.script,
            "input_contract", f"Unexpected frozen CHT command: {step.name}")
    return argv


def run_steps(case, attempt_dir, plan, steps, runner, outputs):
    receipts = []
    for step in steps:
        paths = tuple(dict.fromkeys((step.creates, step.output, *step.artifacts)))
        require(all(path.is_relative_to(case) and not os.path.lexists(path) for path in paths),
                "artifact_identity", f"Stale or out-of-scope CHT output: {step.name}")
        inputs = [outputs[path] for path in step.inputs]
        for ref in [*plan["source_pins"], *inputs]:
            verify(ref)
        argv = direct_argv(step, case)
        options = {"expected_exit": step.exit_code}
        if step.name in PRIVATE_SSD_STAGES:
            options["ssd_override"] = attempt_dir
        guarded = runner(step.name, argv, **options)
        guard_result = read_json(verify(guarded, inside=attempt_dir))
        require(guard_result["schema"] == "am05-native-command/v1" and guard_result["stage"] == step.name
                and guard_result["attempt"] == attempt_dir.name and guard_result["requested_argv"] == argv
                and guard_result["status"] == ("completed" if step.exit_code == 0 else "process_failed")
                and guard_result["returncode"] == step.exit_code and guard_result["cleanup_verified"] is True
                and guard_result["source_unchanged"] is True,
                "inspection", f"Current CHT stage lacks bound Job evidence: {step.name}")
        products = {path: identity(path, inside=case) for path in (step.output, *step.artifacts)}
        data = read_json(step.output)
        require(all(type(data.get(key)) is type(value) and data[key] == value for key, value in step.checks)
                and data.get("sources_unchanged", data.get("inputs_unchanged", True)) is True,
                "inspection", f"Frozen CHT stage gate failed: {step.name}")
        for ref in [*plan["source_pins"], *inputs, *products.values()]:
            verify(ref)
        outputs.update(products)
        path = case / "adapter-receipts" / (step.name + ".json")
        publish(path, {
            "status": "passed", "stage": step.name, "command": argv,
            "expected_exit": step.exit_code, "runner": guarded,
            "inputs": inputs, "products": list(products.values()),
        })
        receipts.append(identity(path, inside=case))
    return receipts


def reviewed_metrics(report):
    rows = report["quality"].values()
    counts, layers, interface = (report[key] for key in ("counts", "layer_faces", "interface"))
    cells = counts["cells"]
    require(type(cells) is int and cells == 259542
            and sum(counts["encoded_cell_types"].values()) == cells,
            "inspection", "CHT final native census changed")
    minima = {row["name"]: (Decimal(row["min_oq"]), Decimal(row["min_volume"])) for row in rows}
    require(len(rows) == 2 and minima.keys() == {"fluid", "solid"}
            and all(oq.is_finite() and volume.is_finite() and oq >= Decimal("0.1") and volume > 0
                    for oq, volume in minima.values())
            and all(row["below_threshold"] == 0 for row in rows),
            "inspection", "CHT per-region quality or volume gate failed")
    wall_faces = sum(row["passed"] for row in layers.values())
    require(len(layers) == 4 and wall_faces == 15140
            and all(row["failed"] == row["needs_review"] == 0 for row in layers.values()),
            "inspection", "CHT strict three-layer coverage failed")
    require(interface["zone"] == "fluid_solid_interface"
            and interface["faces"] == interface["cross_region_faces"] == 3792
            and interface["shared_node_count"] == 1997
            and interface["per_region_components"] == {"fluid": 1, "solid": 1}
            and interface["combined_components"] == 1,
            "inspection", "CHT common-interface continuity failed")
    return {
        "cells": cells, "cell_types": counts["encoded_cell_types"],
        "minimum_orthogonal_quality": float(min(oq for oq, _ in minima.values())),
        "minimum_volume_m3": float(min(volume for _, volume in minima.values())),
        "region_quality": report["quality"],
        "strict_wall_faces": wall_faces, "violated_faces": 0, "unknown_faces": 0,
        "interface_faces": interface["faces"], "shared_interface_nodes": interface["shared_node_count"],
    }


def accepted_result(case, outputs, receipts, plan_ref):
    final_path = case / "save-reopen-02/final.msh.h5"
    solver_path = case / "final-solver-02/result.json"
    branch_path = case / "evidence/new-cht-chain.json"
    mesh, solver, branch = (outputs[path] for path in (final_path, solver_path, branch_path))
    for ref in (mesh, solver, branch):
        verify(ref, inside=case)
    report = read_json(branch_path)
    require(report["candidate_mesh_checks_passed"] is True and report["engineering_acceptance"] is False
            and report["regressions"] == dict.fromkeys(SIBLINGS, "pending")
            and not any((case / "no-reused-regressions").iterdir()) and report["final"] == mesh,
            "inspection", "CHT branch seal lacks this case or contains sibling evidence")

    reopen = read_json(solver_path)
    copy = reopen["inputs_before"]["solver_mesh"]
    require(reopen["status"] == "acquired" and reopen["inputs_unchanged"] is True
            and reopen["native"]["version"] == "2022 R1"
            and reopen["inputs_before"]["saved_mesh"] == mesh and same_bytes(copy, mesh),
            "reopen", "V221 independent Solver did not use the final CHT mesh")
    verify(copy, inside=case)
    for ref in report["evidence"]:
        verify(ref, inside=case)
    require(len(receipts) == STAGE_COUNT, "inspection", "Incomplete CHT execution records")
    checks = [
        branch, outputs[case / "final-inspect-02/interface.json"],
        outputs[case / "final-inspect-02/layers.json"],
        outputs[case / "evidence/final-02-quality-audit.json"],
        outputs[case / "evidence/final-02-solver-shadow.json"],
        outputs[case / "evidence/final-02-cell-census.json"],
    ]
    for ref in checks:
        verify(ref, inside=case)
    return {
        "mesh": mesh, "solver": solver, "checks": checks, "metrics": reviewed_metrics(report),
        "provenance": {"plan": plan_ref, "stage_receipts": receipts,
                       "cad": outputs[case / "input/fluid_plate.scdoc"],
                       "native_solver_input": copy},
    }


def run(repo, attempt_dir, runner):
    """Run all 23 pinned stages and return fresh CHT acceptance evidence."""
    repo = Path(repo).resolve(strict=True)
    attempt_dir = trusted_path(attempt_dir, Path.is_dir)
    case = attempt_dir / "cht"
    inputs = supported(repo)
    plan, steps = frozen_plan(repo, case)
    source = inputs["source"][0]
    require(plan["original_cad"] == source, "input_contract", "Frozen CHT plan CAD differs")
    case.mkdir()
    for directory in ("input", "evidence", "adapter-receipts", "no-reused-regressions"):
        (case / directory).mkdir()
    cad = case / "input/fluid_plate.scdoc"
    with verify(source).open("rb") as incoming, cad.open("xb") as outgoing:
        shutil.copyfileobj(incoming, outgoing)
    copied = identity(cad, inside=case)
    require(same_bytes(copied, source), "artifact_identity", "CHT input copy differs from native CAD")
    verify(source)
    plan_path = case / "adapter-plan.json"
    publish(plan_path, {
        "schema": "am05-cht-adapter-plan/v1", "input": inputs, "copied_cad": copied,
        "source_pins": plan["source_pins"], "stages": [
            {"label": step.name, "command": direct_argv(step, case), "expected_exit": step.exit_code,
             "inputs": list(map(str, step.inputs)), "result": str(step.output),
             "scope_override": str(attempt_dir) if step.name in PRIVATE_SSD_STAGES else None}
            for step in steps
        ],
    })
    plan_ref = identity(plan_path, inside=case)
    outputs = {cad: copied}
    receipts = run_steps(case, attempt_dir, plan, steps, runner, outputs)
    for ref in [plan_ref, *receipts, *inputs["contract"], *outputs.values()]:
        verify(ref)
    return accepted_result(case, outputs, receipts, plan_ref)
