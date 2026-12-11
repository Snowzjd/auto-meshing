"""Drive the frozen curved and complex V221 stage plans through AM-05."""

import math
import shutil
from pathlib import Path

from am05_curved_complex_plan import PHASES, build
from am05_runtime import GateError, fingerprint, identity, publish, read_json, verify


SSD_PRODUCERS = {
    "complex_cad.py", "complex_native_stage.py", "complex_shell.py",
    "curved_cad.py", "curved_native.py",
}
FILE_KEYS = {"path", "bytes", "sha256"}


def require(condition, message):
    if not condition:
        raise GateError("native_evidence", message)


def verified_json(ref, *, inside=None):
    path = verify(ref, inside=inside)
    data = read_json(path)
    verify(ref, inside=inside)
    return data


def supported(repo, case):
    """Return the pinned public CAD recipe and acceptance contract."""
    for category, (number, digest, cases) in PHASES.items():
        if case in cases:
            archive = Path(repo) / "runs" / f"am04-{category}-20261130"
            stage = identity(archive / f"AM04-{number}-acceptance.json")
            require(stage["sha256"] == digest, "Unrecognized AM-04 acceptance inventory")
            formal = verified_json(stage)
            row = next(r for r in formal["curved_cases" if category == "curved"
                                         else "individual_cases"] if r["case"] == case)
            case_report = verified_json(row["receipt"])
            contract = case_report["contract"]
            freeze = verified_json(formal["implementation_freeze"])
            producer = next(ref for ref in freeze["pins"]
                            if Path(ref["path"]) == archive / f"{category}_cad.py")
            verify(producer)
            verify(contract)
            return {"source": [producer, contract], "contract": [contract]}
    raise GateError("unsupported", "Unknown curved or complex case")


def make_plan(repo, case, attempt, predecessor):
    prior_path = None
    if predecessor is not None:
        prior_ref = predecessor if isinstance(predecessor, dict) else identity(predecessor)
        prior_path = verify(prior_ref)
        require(prior_path.parent.parent == attempt.parent and prior_path.parent != attempt,
                "Predecessor must be in a sibling AM-05 attempt")
        prior = verified_json(prior_ref)
        run = verified_json(identity(prior_path.parent / "result.json"))
        require(run.get("schema") == "am05-result/v1" and run.get("phase") == "accepted"
                and run.get("attempt") == prior_path.parent.name and run.get("case") == prior.get("case")
                and run.get("evidence", {}).get("sealed") == prior_ref,
                "Predecessor is not a terminal accepted AM-05 attempt")
        mesh = prior.get("mesh", prior.get("final_mesh"))
        require(prior.get("case_accepted") is True and mesh == run["evidence"].get("mesh"),
                "Predecessor seal does not bind the accepted mesh")
        verify(mesh, inside=prior_path.parent)
    plan = build(case, attempt, repo, predecessor=prior_path)
    if prior_path is not None:
        require(prior["case"] == plan["seal"]["predecessor_case"]
                and prior["contract"] == plan["contract"] and run["stage"] == plan["phase"],
                "Wrong predecessor case or contract")
        verify(prior_ref)
    return plan, prior_ref if prior_path is not None else None


def referenced_files(value):
    """Enumerate file identity records embedded in a native report."""
    if isinstance(value, dict):
        if set(value) == FILE_KEYS:
            yield value
        else:
            for item in value.values():
                yield from referenced_files(item)
    elif isinstance(value, list):
        for item in value:
            yield from referenced_files(item)


def record_stage(stage, attempt, runner, artifacts, substitutions=None):
    substitutions = substitutions or {}
    role = stage["role"]
    output = Path(stage["run_dir"])
    guard = Path(stage["record_dir"])
    require(not output.exists() and not guard.exists(), f"Stage already exists: {role}")
    inputs = list(stage["fixed_inputs"])
    for planned_path, producer in stage["dynamic_inputs"].items():
        actual_path = substitutions.get(planned_path, planned_path)
        require(actual_path in artifacts and artifacts[actual_path][0] == producer,
                f"Unverified input for {role}: {actual_path}")
        inputs.append(artifacts[actual_path][1])
    for ref in inputs:
        verify(ref)
    argv = [substitutions.get(token, token) for token in stage["argv"]]
    label = stage["key"].replace("/", "-")
    options = ({"ssd_override": attempt} if Path(argv[5]).name in SSD_PRODUCERS else {})
    native_ref = runner(label, argv, **options)
    native = verified_json(native_ref, inside=attempt)
    require(native.get("schema") == "am05-native-command/v1"
            and native.get("attempt") == attempt.name and native.get("stage") == label
            and native.get("requested_argv") == argv and native.get("status") == "completed"
            and native.get("returncode") == 0 and native.get("cleanup_verified") is True
            and bool(native.get("resources")), f"Unverified native process receipt for {role}")
    for ref in inputs:
        verify(ref)
    products = [identity(path, inside=attempt) for path in stage["products"]]
    report_ref = next(ref for ref in products if Path(ref["path"]) == output / "result.json")
    report = verified_json(report_ref, inside=attempt)
    require(report.get("status") == stage["status"]
            and all(report.get(key) is True for key in ("sources_unchanged", "inputs_unchanged", "unchanged")
                    if key in report), f"Native stage did not pass: {role}")
    local_refs = {ref["path"]: ref for ref in products}
    for ref in [native_ref, *referenced_files(report), *referenced_files(native)]:
        path = Path(ref["path"])
        verify(ref, inside=attempt if path.is_relative_to(attempt) else None)
        if path.is_relative_to(attempt):
            require(ref["path"] not in local_refs or local_refs[ref["path"]] == ref,
                    f"Inconsistent file references in {role}")
            local_refs[ref["path"]] = ref
    # The frozen curved seal expects adjacent stage evidence. Map the
    # observed private Job cleanup and samples into its existing interface.
    guard.mkdir(exist_ok=False)
    sample = native["resources"]
    summary_path = guard / "summary.json"
    publish(summary_path, {
        "status": "process_completed", "live_tracked": [], "unverified_tracked": [],
        "samples": len(sample), "preflight_available_bytes": sample[0]["available"],
        "preflight_commit_headroom_bytes": sample[0]["commit"],
        "sampled_min_commit_headroom_bytes": min(row["commit"] for row in sample),
        "tree_completeness": "private_windows_job_verified_empty",
        "process_receipt": native_ref,
    })
    summary_ref = identity(summary_path, inside=attempt)
    completion_path = guard / "completion.json"
    publish(completion_path, {
        "return_code": native["returncode"], "sources_unchanged": True,
        "result": report_ref, "summary": summary_ref, "invocation": native_ref,
    })
    completion_ref = identity(completion_path, inside=attempt)
    for ref in products:
        artifacts[ref["path"]] = (role, ref)
    return {
        "role": role, "report": report_ref, "execution": native_ref,
        "summary": summary_ref, "completion": completion_ref, "products": products,
        "local_evidence": list(local_refs.values()),
    }


def cortex_identity(report, attempt):
    process = verified_json(report["process"], inside=attempt)
    tracked = [row for row in process["tracked"] if row["pid"] == report["cortex_pid"]]
    require(process.get("return_code") == 0 and not process["live_tracked"]
            and not process["unverified_tracked"] and len(tracked) == 1
            and type(tracked[0]["create_time"]) in (int, float)
            and math.isfinite(tracked[0]["create_time"]) and tracked[0]["create_time"] > 0,
            "Fluent Cortex identity is absent or its session did not exit")
    verify(report["transcript"], inside=attempt)
    return (tracked[0]["pid"], tracked[0]["create_time"])


def check_generation(plan, attempt, records, final_mesh):
    by_role = {row["role"]: row for row in records}
    reports = plan["seal"]["reports"]
    cad = verified_json(by_role["cad"]["report"], inside=attempt)
    cad_ref = identity(plan["cad"], inside=attempt)
    require(cad.get("case") == plan["case_id"] and cad.get("cad") == cad_ref
            and cad.get("contract") == plan["contract"] and cad.get("sources_unchanged") is True
            and set(cad["stages"]) == {"build", "independent_reopen"},
            "Fresh independently reopened CAD identity differs")
    cursor_role = "shell" if "shell" in by_role else "radial-shell"
    shell_ref = by_role[cursor_role]["report"]
    shell = verified_json(shell_ref, inside=attempt)
    cursor = shell["shell"]
    if "prefill" in by_role:
        prefill = verified_json(by_role["prefill"]["report"], inside=attempt)
        source_ref = by_role["surface"]["report"]
        source = verified_json(source_ref, inside=attempt)
        require(shell["case"] == prefill["case"] == source["case"] == plan["case_id"]
                and shell["inputs_unchanged"] is True and prefill["failed"] == 0
                and prefill["inputs_unchanged"] is True and prefill["passed"] == prefill["wall_faces"]
                and shell_ref in prefill["inputs"] and cursor in prefill["inputs"]
                and shell["inputs"][4] == source_ref and source["cad"] == cad_ref
                and source["contract"] == plan["contract"] and source["sources_unchanged"] is True,
                "Complex surface or prefill is not bound to this CAD and shell")
    for role in ("shell-save", "core-fill", "normalize", "interior-merge", "final-save"):
        step = verified_json(by_role[role]["report"], inside=attempt)
        require(Path(reports[role]) == Path(by_role[role]["report"]["path"])
                and step["inputs_before"][:2] == [cursor, cad_ref]
                and step["sources_unchanged"] is True and step["operation"] == role
                and all(step["product_zones"].get(key) for key in ("cells", "faces")),
                f"Unbound native transform: {role}")
        cortex_identity(step, attempt)
        if role == "final-save":
            transfer = step["transfer"]
            require(verify(transfer["product"], inside=attempt) ==
                    Path(step["product"]["path"]).with_name("transfer.msh.h5")
                    and transfer["product"] in step["inputs_before"]
                    and cortex_identity(transfer, attempt)[1] < cortex_identity(step, attempt)[1],
                    "Final native save does not bind the verified transfer session")
        cursor = step["product"]
        verify(cursor, inside=attempt)
    require(cursor == final_mesh, "Final save does not bind the declared mesh")
    return cad_ref


def generate(repo, case, attempt_dir, runner, predecessor=None):
    attempt = Path(attempt_dir).resolve(strict=True)
    plan, prior = make_plan(repo, case, attempt, predecessor)
    publish(attempt / "curved-complex-plan.json", plan)
    artifacts = {prior["path"]: ("predecessor:" + plan["seal"]["predecessor_case"], prior)} if prior else {}
    records = []
    for stage in plan["stages"]:
        if stage["role"] in plan["resume_roles"]:
            break
        records.append(record_stage(stage, attempt, runner, artifacts))
    mesh = identity(plan["final_mesh"], inside=attempt)
    cad_ref = check_generation(plan, attempt, records, mesh)
    bundle_path = attempt / "generation-evidence.json"
    publish(bundle_path, {
        "schema": "am05.curved-complex-generation/v1", "case": case,
        "plan": fingerprint(plan), "contract": plan["contract"], "cad": cad_ref,
        "mesh": mesh, "stages": records,
    })
    bundle = identity(bundle_path, inside=attempt)
    prerequisites = {ref["path"]: ref for row in records
                     for ref in [row["completion"], row["summary"], *row["local_evidence"]]}
    prerequisites[bundle["path"]] = bundle
    return {"mesh": mesh, "saving_receipt": records[-1]["execution"],
            "prerequisites": list(prerequisites.values())}


def load_generation(repo, case, attempt, saved, predecessor):
    bundle_refs = [ref for ref in saved["prerequisites"]
                   if Path(ref["path"]).name == "generation-evidence.json"]
    require(len(bundle_refs) == 1, "Missing or ambiguous saved generation evidence")
    bundle_ref = bundle_refs[0]
    bundle = verified_json(bundle_ref, inside=attempt)
    plan, prior = make_plan(repo, case, attempt, predecessor)
    require(bundle["schema"] == "am05.curved-complex-generation/v1" and bundle["case"] == case
            and bundle["plan"] == fingerprint(plan) and bundle["contract"] == plan["contract"]
            and bundle["mesh"] == saved["mesh"],
            "Generation evidence does not match this run plan")
    expected_roles = [stage["role"] for stage in plan["stages"] if stage["role"] not in plan["resume_roles"]]
    require([row["role"] for row in bundle["stages"]] == expected_roles
            and bundle["stages"][-1]["execution"] == saved["saving_receipt"],
            "Incomplete generation evidence or incorrect save receipt")
    claims = {ref["path"]: ref for ref in saved["prerequisites"]}
    for ref in saved["prerequisites"]:
        verify(ref, inside=attempt)
    artifacts = {prior["path"]: ("predecessor:" + plan["seal"]["predecessor_case"], prior)} if prior else {}
    for row in bundle["stages"]:
        for ref in [row["report"], row["execution"], row["completion"], row["summary"],
                    *row["products"], *row["local_evidence"]]:
            require(claims.get(ref["path"]) == ref, "Unpinned saved generation artifact")
        for ref in row["products"]:
            artifacts[ref["path"]] = (row["role"], ref)
    require(check_generation(plan, attempt, bundle["stages"], saved["mesh"]) == bundle["cad"],
            "Saved generation CAD differs")
    return plan, bundle, artifacts


def recover_mesh(parent_plan, plan, attempt, saved, artifacts):
    old_mesh = verify(saved["mesh"])
    new_mesh = Path(plan["final_mesh"])
    new_mesh.parent.mkdir(exist_ok=False)
    with old_mesh.open("rb") as src, new_mesh.open("xb") as dst:
        shutil.copyfileobj(src, dst)
    mesh = identity(new_mesh, inside=attempt)
    require(all(mesh[key] == saved["mesh"][key] for key in ("bytes", "sha256")),
            "Recovered mesh bytes differ from the saved artifact")
    verify(saved["mesh"])
    artifacts[mesh["path"]] = ("final-save", mesh)
    substitutions = {}
    old_roles = {step["role"]: step for step in parent_plan["stages"]}
    for step in plan["stages"]:
        for path, role in step["dynamic_inputs"].items():
            if path == plan["final_mesh"] or role in plan["resume_roles"] or role.startswith("predecessor:"):
                continue
            original = Path(old_roles[role]["run_dir"]) / Path(path).name
            require(str(original) in artifacts, "Unpinned restored stage dependency")
            substitutions[path] = str(original)
    return mesh, substitutions


def check_solver(plan, solver, mesh, cad, attempt, saved_report, source):
    contract = verified_json(plan["contract"])
    oq, volume, cells = (solver[key] for key in ("orthogonal_quality_minimum", "min_cell_volume_m3", "cells"))
    require(solver.get("status") == "solver_reopened" and solver.get("sources_unchanged") is True
            and solver.get("inputs_before", [])[:2] == [mesh, cad]
            and solver.get("mesh_check_completed") is True and solver.get("coordinate_unit") == "m"
            and type(oq) in (int, float) and math.isfinite(oq) and contract["minimum_orthogonal_quality"] <= oq <= 1
            and type(volume) in (int, float) and math.isfinite(volume) and volume > 0
            and type(cells) is int and 0 < cells < contract["cell_count"]["max_exclusive"],
            "Independent Solver metrics or readback identity failed")
    verify(solver["input_copy"], inside=attempt)
    require(cortex_identity(saved_report, source)[1] < cortex_identity(solver, attempt)[1],
            "Solver Cortex is not a later independent process than the final save")
    require(all(solver["input_copy"][k] == mesh[k] for k in ("bytes", "sha256")),
            "Solver did not reopen a byte-identical mesh")
    return {"cells": cells, "minimum_orthogonal_quality": oq, "minimum_volume_m3": volume}


def validate(repo, case, attempt_dir, runner, saved, predecessor=None, resume=False, *, on_reopen=None):
    attempt = Path(attempt_dir).resolve(strict=True)
    source = Path(saved["mesh"]["path"]).parent.parent
    require((not resume and source == attempt) or (resume and case == "F03" and source != attempt
            and source.parent == attempt.parent), "Unsupported checkpoint recovery location or case")
    parent_plan, bundle, artifacts = load_generation(repo, case, source, saved, predecessor)
    if resume:
        plan, _ = make_plan(repo, case, attempt, predecessor)
        publish(attempt / "curved-complex-plan.json", plan)
        mesh, substitutions = recover_mesh(parent_plan, plan, attempt, saved, artifacts)
    else:
        plan, mesh, substitutions = parent_plan, saved["mesh"], {}
    stages = {step["role"]: step for step in plan["stages"]}
    reopened = record_stage(stages["solver-reopen"], attempt, runner, artifacts, substitutions)
    solver = verified_json(reopened["report"], inside=attempt)
    saved_report = verified_json(bundle["stages"][-1]["report"], inside=source)
    metrics = check_solver(plan, solver, mesh, bundle["cad"], attempt, saved_report, source)
    if on_reopen is not None:
        on_reopen(reopened["report"], metrics.copy())
    checked = [record_stage(stages[role], attempt, runner, artifacts, substitutions)
               for role in plan["resume_roles"] if role != "solver-reopen"]
    check_refs = [row["report"] for row in checked]
    inspection = verified_json(check_refs[0], inside=attempt)
    seal = plan["seal"]
    seal_path = Path(seal["output"])
    verify(seal["source"])
    if seal["argv"]:
        ref = runner(f"{case}-seal", seal["argv"])
        status = verified_json(ref, inside=attempt)
        require(status.get("cleanup_verified") is True and status.get("status") == "completed"
                and status.get("attempt") == attempt.name and status.get("requested_argv") == seal["argv"],
                "Frozen curved seal process not verified")
        result = verified_json(identity(seal_path, inside=attempt), inside=attempt)
        require(result.get("case_accepted") is True and result.get("case") == case
                and result.get("mesh") == mesh and result.get("cad") == bundle["cad"]
                and result.get("contract") == plan["contract"], "Frozen curved seal did not accept this mesh")
        metrics["wall_faces"] = inspection["topology"]["walls"]
    else:
        layers, domain = inspection["layers"], inspection["domain"]
        require(inspection["case"] == case and inspection["inputs_unchanged"] is True
                and inspection["inputs"][:3] == [mesh, reopened["report"], bundle["cad"]]
                and layers["violated"] == layers["unknown"] == 0
                and 0 < layers["wall_faces"] == layers["third_caps_with_core"]
                and domain["cells"] == metrics["cells"] and domain["min_signed_volume_mm3"] > 0
                and domain["fluid_components"] == 1,
                "Complex independent inspection does not bind accepted mesh or all wall layers")
        metrics["wall_faces"] = layers["wall_faces"]
        publish(seal_path, {
            "schema": "am0404.case-acceptance.v1", "case": case, "case_accepted": True,
            "phase_done": False, "contract": plan["contract"], "cad": bundle["cad"],
            "final_mesh": mesh, "solver": reopened["report"], "independent_inspection": check_refs[0],
            "domain": domain, "geometry": inspection["geometry"], "layers": layers,
            "wall_lineage": inspection["wall_lineage"],
            "minimum_orthogonal_quality": metrics["minimum_orthogonal_quality"],
            "generation_attempt": source.name, "recovered": resume,
            "stage_evidence": [ref for row in [*bundle["stages"], reopened, *checked]
                               for ref in (row["execution"], row["completion"], row["report"])],
        })
    verify(mesh, inside=attempt)
    return {"mesh": mesh, "solver": reopened["report"], "checks": check_refs,
            "metrics": metrics, "sealed": identity(seal_path, inside=attempt)}
