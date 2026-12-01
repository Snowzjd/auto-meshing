"""Read-only AM-05 route planning for the seven frozen curved and complex cases.

Only predecessor metadata, frozen programs and contracts are taken from the archive.
Each native command is private adapter data. No directories or processes are created.
"""
import hashlib
import json
from pathlib import Path


PHASES = {
    "curved": ("03", "0e1d81586c28cf56da1dd549f9f8acb72ddb405b5a461bce419dc8e066425c5f",
               ("C00", "C01", "C02", "C03")),
    "complex": ("04", "c804baacd459db510f2939a78c7bbe851ef8c96fd80894568b4c78375e1cc8be",
                ("F03", "F02", "F01")),
}
NATIVE = ("shell-save", "core-fill", "normalize", "interior-merge", "final-save", "solver-reopen")


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check(ref):
    path = Path(ref["path"])
    require(path.is_absolute() and path.stat().st_size == ref["bytes"]
            and digest(path) == ref["sha256"], f"Archive identity changed: {path}")
    return path


def read(ref):
    path = Path(ref["path"])
    raw = path.read_bytes()
    require(path.is_absolute() and len(raw) == ref["bytes"]
            and hashlib.sha256(raw).hexdigest() == ref["sha256"], f"Archive identity changed: {path}")
    return json.loads(raw)


def expected(case, curved):
    if curved:
        rows = [("cad", "curved_cad.py", "passed"),
                ("scaffold", f"curved_scaffold_v{2 if case == 'C00' else 3}.py", "native_scaffold_unqualified"),
                ("radial-shell", "rebuild_curved_shell.py", "closed_radial_shell_unqualified")]
        native = "curved_native.py"
    else:
        rows = [("cad", "complex_cad.py", "passed"), ("surface", "complex_native_stage.py", "native_surface_unqualified"),
                ("shell", "complex_shell.py", "closed_complex_shell_unqualified"),
                ("prefill", "check_shell_prefill.py", "prefill_wall_certified")]
        native = "complex_native_stage.py"
    rows += [(role, native, "solver_reopened" if role == "solver-reopen" else role.replace("-", "_") + "_observed")
             for role in NATIVE]
    rows.append(("inspection", "inspect_curved_mesh.py" if curved else "inspect_complex_mesh.py", "mesh_case_gates_passed"))
    if curved:
        rows.append(("wall-lineage", "bind_wall_lineage.py", "wall_lineage_passed"))
    return rows


def archived_stages(case, curved, archive, receipt):
    roles = {status: (role, script) for role, script, status in expected(case, curved)}
    refs = receipt["identity_inventory" if curved else "stage_evidence"]
    selected = {}
    for ref in refs:
        if Path(ref["path"]).name != "completion.json":
            continue
        done = read(ref)
        if not curved and Path(done["result"]["path"]).parent.name.startswith(case + "-inspect-"):
            if done["result"] != receipt["independent_inspection"]:
                continue  # A provisional F03 inspection predates the final coordinate check.
        previous = read(done["result"])
        status = previous["status"]
        require(status in roles, f"Unexpected historical stage status {status}")
        role, script = roles[status]
        inv = read(done["invocation"])
        template = read(inv["plan"])
        argv = template["argv"]
        origin = Path(template["run_dir"])
        require(done["return_code"] == 0 and done["sources_unchanged"] is True
                and role not in selected and template["schema"] == "am0403.stage-plan.v1"
                and Path(inv["plan"]["path"]).parent == archive
                and inv["argv"] == argv and inv["inputs"] == template["inputs"]
                and Path(template["record_dir"]) == Path(ref["path"]).parent
                and Path(done["result"]["path"]) == origin / "result.json"
                and argv[1:5] == ["-B", "-u", "-X", "utf8"]
                and Path(argv[5]) == archive / script
                and argv.count("--run-dir") == 1 and Path(argv[argv.index("--run-dir")+1]) == origin,
                f"Unbound historical invocation for {case}/{role}")
        if "--case" in argv:
            require(argv[argv.index("--case")+1] == case, "Wrong case in historical command")
        if "--operation" in argv:
            require(argv[argv.index("--operation")+1] == role, "Wrong historical operation")
        selected[role] = (origin, template, inv, status)
    ordered = {role: selected[role] for role, _, _ in expected(case, curved)}
    return ordered


def convert(case, archive, receipt, stages, dest, pins, prior_case, predecessor):
    directories = {old: role for role, (old, *_) in stages.items()}
    require(len(directories) == len(stages), "Aliased historical stage directories")
    archive_root = Path(receipt["cad"]["path"]).parent.parent
    require(all(old.parent == archive_root for old in directories), "Mixed historical run roots")
    require(not dest.is_relative_to(archive_root) and not archive_root.is_relative_to(dest),
            "Attempt overlaps the protected historical SSD area")
    prior_template = archive / (prior_case + "-acceptance.json") if prior_case else None
    materials, products = {}, {}
    current_pins = {}
    superseded = {}
    for role, (old, template, invocation, status) in stages.items():
        output = dest / (case + "-" + role)
        products[role] = {str(output / "result.json")}
        fixed, dynamic = {}, {}
        paths = {old: output}
        for ref in [*template["inputs"], *invocation["producers"]]:
            path = Path(ref["path"])
            if path == prior_template:
                paths[path] = predecessor
                dynamic[str(predecessor)] = "predecessor:" + prior_case
            elif path.parent in directories:
                producer = directories[path.parent]
                require(producer in materials, f"Forward or self dependency: {path}")
                target = Path(materials[producer]["run_dir"]) / path.name
                paths[path] = target
                dynamic[str(target)] = producer
                products[producer].add(str(target))
            else:
                require(not path.is_relative_to(archive_root), f"Unmapped archival mesh input: {path}")
                frozen = pins.get(path, ref)
                if frozen != ref:
                    require(path.suffix == ".py", f"Changed non-code stage input: {path}")
                    superseded[(str(path), ref["sha256"])] = {"archived": ref, "frozen": frozen}
                if current_pins.get(path) != frozen:
                    check(frozen)
                    current_pins[path] = frozen
                fixed[str(path)] = frozen
        argv = []
        for value in template["argv"]:
            path = Path(value)
            if path.is_absolute():
                require(path in paths or str(path) in fixed, f"Unbound command path: {path}")
                value = str(paths.get(path, path))
            argv.append(value)
        materials[role] = dict(key=case + "/" + role, role=role, status=status, template=invocation["plan"],
                               argv=argv, run_dir=str(output), record_dir=str(output.with_name(output.name+"-guard")),
                               ssd_override=str(dest), fixed_inputs=list(fixed.values()), dynamic_inputs=dynamic)
    for role in materials:
        materials[role]["products"] = sorted(products[role])
    return materials, list(superseded.values())


def build(case_id, attempt_dir: Path, repo: Path, *, predecessor: Path | None = None):
    """Build private adapter arguments and dependencies for an isolated attempt.

    The caller binds predecessor to a qualified earlier AM-05 attempt before dispatch.
    SSD overrides apply only to private child module globals, leaving frozen sources intact.
    A curved seal also consumes the fresh sibling guard completion records for all steps.
    """
    category = next((name for name, (_, _, cases) in PHASES.items() if case_id in cases), None)
    require(category is not None, "Unsupported curved or complex case")
    number, expected_digest, cases = PHASES[category]
    curved = category == "curved"
    repo = Path(repo).resolve(strict=True)
    archive = repo / "runs" / f"am04-{category}-20261130"
    require(Path(attempt_dir).is_absolute(), "Attempt root must be absolute")
    dest = Path(attempt_dir).resolve()
    require(not dest.is_relative_to(repo) and not repo.is_relative_to(dest), "Attempt overlaps the repository")
    prior_index = cases.index(case_id) - 1
    prior = cases[prior_index] if prior_index >= 0 else None
    require((predecessor is not None) == (prior is not None), "Supply the correct predecessor receipt for this case")
    if predecessor is not None:
        require(Path(predecessor).is_absolute(), "Predecessor receipt must be absolute")
        predecessor = Path(predecessor).resolve()
        require(not predecessor.is_relative_to(repo) and not predecessor.is_relative_to(dest),
                "Expected predecessor in a separate AM-05 attempt")
    formal = archive / f"AM04-{number}-acceptance.json"
    raw = formal.read_bytes()
    require(hashlib.sha256(raw).hexdigest() == expected_digest, "Unrecognized phase acceptance")
    acceptance = json.loads(raw)
    rows = acceptance["curved_cases" if curved else "individual_cases"]
    require([r["case"] for r in rows] == list(cases), "Formal case matrix changed")
    row = next(r for r in rows if r["case"] == case_id)
    inventory = {Path(x["path"]): x for x in read(acceptance["file_identity_manifest"])["files"]}
    pins = {Path(x["path"]): x for x in read(acceptance["implementation_freeze"])["pins"]}
    # A frozen checker can import code beyond the original stage argv, including
    # the final complex-shell coordinate verifier added after the first F03 trial.
    code_inputs = [x for path, x in pins.items() if path.suffix.lower() == ".py"]
    for source in code_inputs:
        check(source)
    ref = row["receipt"]
    receipt = read(ref)
    require(inventory.get(archive / (case_id + "-acceptance.json")) == ref and receipt["case"] == case_id
            and receipt["case_accepted"] is True and receipt["cad"] == row["cad"]
            and receipt["mesh" if curved else "final_mesh"] == row["mesh"], "Broken archival case binding")
    contract = receipt["contract"]
    require(check(contract) == archive / "case-contract.json", "Unexpected case contract")
    if predecessor is not None:
        require(not predecessor.is_relative_to(Path(row["cad"]["path"]).parent.parent),
                "Expected a fresh predecessor outside the historical run area")
    historical = archived_stages(case_id, curved, archive, receipt)
    stages, superseded = convert(case_id, archive, receipt, historical, dest, pins, prior, predecessor)
    reports = {role: str(Path(s["run_dir"]) / "result.json") for role, s in stages.items()}
    mesh = str(Path(stages["final-save"]["run_dir"]) / Path(row["mesh"]["path"]).name)
    cad = str(Path(stages["cad"]["run_dir"]) / Path(row["cad"]["path"]).name)
    require(mesh in stages["solver-reopen"]["dynamic_inputs"] and mesh in stages["inspection"]["dynamic_inputs"]
            and cad in stages["solver-reopen"]["dynamic_inputs"], "Incomplete final mesh/Solver/CAD binding")
    seal_tool = archive / ("seal_curved_case.py" if curved else "run_complex_volume.py")
    seal_ref = pins[seal_tool]
    check(seal_ref)
    seal = dict(source=seal_ref, predecessor_case=prior, predecessor=str(predecessor) if prior else None,
                output=str(dest / (case_id + "-acceptance.json")), reports=reports, argv=None)
    if curved:
        argv = [*stages["cad"]["argv"][:5], str(seal_tool), "--case", case_id, "--contract", contract["path"],
                "--cad-report", reports["cad"], "--scaffold-report", reports["scaffold"],
                "--solver-report", reports["solver-reopen"], "--inspection", reports["inspection"],
                "--wall-lineage", reports["wall-lineage"], "--output", seal["output"]]
        if prior:
            argv.extend(["--predecessor", str(predecessor)])
        for role in ("radial-shell", *NATIVE[:-1]):
            argv.extend(["--transform", reports[role]])
        seal["argv"] = argv
    return dict(schema="am05.curved-complex-plan/v1", case_id=case_id, phase="AM-04-"+number,
                attempt_dir=str(dest), archive={"path":str(formal),"bytes":len(raw),"sha256":expected_digest},
                template_receipt=ref, implementation_freeze=acceptance["implementation_freeze"],
                code_inputs=code_inputs, superseded_code=superseded, contract=contract, cad=cad, final_mesh=mesh,
                checkpoint_after="final-save", resume_roles=list(stages)[list(stages).index("solver-reopen"):],
                solver_report=reports["solver-reopen"], inspection_report=reports["inspection"],
                seal=seal, stages=list(stages.values()))

