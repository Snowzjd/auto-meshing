from pathlib import Path
import sys

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "auto-meshing" / "scripts"
sys.path.insert(0, str(SCRIPTS))
import am05_curved_complex_adapter as adapter
from am05_curved_complex_adapter import generate, make_plan, supported, validate
from am05_runtime import GateError, identity, publish, read_json


REPO = SCRIPTS.parents[1]


class RecordedFixture:
    """Materialize benign fixture files to exercise the orchestration only."""

    def __init__(self, attempt, *, fault=None):
        self.attempt = attempt
        self.fault = fault
        self.calls = []

    def __call__(self, label, argv, *, ssd_override=None):
        role = label[4:]
        self.calls.append((role, argv))
        plan = read_json(self.attempt / "curved-complex-plan.json")
        if role == "seal":
            published = Path(plan["seal"]["output"])
            publish(published, dict(case=plan["case_id"], case_accepted=True,
                      mesh=identity(plan["final_mesh"]), cad=identity(plan["cad"]), contract=plan["contract"]))
        else:
            stage = next(step for step in plan["stages"] if step["role"] == role)
            folder = Path(stage["run_dir"])
            folder.mkdir(exist_ok=False)
            files = {}
            for path in stage["products"]:
                obj = Path(path)
                if obj.name != "result.json":
                    obj.write_bytes(obj.name.encode())
                    files[obj.name] = identity(obj)
            expected_override = {"cad", "surface", "shell", "shell-save", "core-fill", "normalize",
                                 "interior-merge", "final-save", "solver-reopen"}
            assert ssd_override == (self.attempt if role in expected_override else None)
            report = self.report(plan, stage, argv, files, folder)
            publish(folder / "result.json", report)
        receipt = self.attempt / (label + "-execution.json")
        publish(receipt, {
            "schema": "am05-native-command/v1", "stage": label, "attempt": self.attempt.name,
            "requested_argv": argv, "status": "completed", "returncode": 0,
            "cleanup_verified": role != self.fault,
            "resources": [{"elapsed_s": 1, "available": 12, "commit": 13, "disk": 14}],
        })
        return identity(receipt)

    def report(self, plan, stage, argv, files, folder):
        role, case = stage["role"], plan["case_id"]
        flags = {argv[i][2:]: argv[i+1] for i in range(6, len(argv)-1) if argv[i].startswith("--")
                 and not argv[i+1].startswith("--")}
        inp = lambda flag: identity(flags[flag])
        row = dict(status=stage["status"], case=case, sources_unchanged=True)

        def cortex(name, ordinal):
            pid = 101 + ordinal
            process = folder / (name + ".json")
            transcript = folder / (name + ".trn")
            transcript.write_text(name, encoding="utf-8")
            publish(process, dict(return_code=0, live_tracked=[], unverified_tracked=[],
                                  tracked=[dict(pid=pid, create_time=ordinal)]))
            return dict(process=identity(process), transcript=identity(transcript), cortex_pid=pid)
        if role == "cad":
            row.update(cad=files[case+".scdoc"], contract=plan["contract"],
                       stages=dict(build={}, independent_reopen={}))
        elif role in ("surface", "scaffold"):
            row.update(cad=inp("cad"), contract=plan["contract"])
        elif role == "radial-shell":
            row.update(shell=files["shell.msh"])
        elif role == "shell":
            row.update(shell=files["shell.msh"], inputs_unchanged=True,
                       inputs=[inp("surface"), inp("cad"), inp("cad-report"),
                               inp("contract"), inp("surface-report")])
        elif role == "prefill":
            shell = read_json(Path(flags["shell-report"]))
            row.update(failed=0, passed=1, wall_faces=1, inputs_unchanged=True,
                       inputs=[inp("shell-report"), shell["shell"]])
        elif role in ("shell-save", "core-fill", "normalize", "interior-merge", "final-save"):
            row.update(product=next(iter(files.values())), operation=role,
                       product_zones=dict(cells=["fluid"], faces=["wall"]),
                       inputs_before=[inp("mesh"), inp("cad")], **cortex("producer", 4))
            if role == "final-save":
                transferred = folder / "transfer.msh.h5"
                transferred.write_bytes(b"transfer")
                row["transfer"] = dict(product=identity(transferred), **cortex("transfer", 3))
                row["inputs_before"].append(row["transfer"]["product"])
        elif role == "solver-reopen":
            copied = folder / "input_copy.fixture"
            copied.write_bytes(Path(flags["mesh"]).read_bytes())
            row.update(input_copy=identity(copied), **cortex("reopen", 5),
                       inputs_before=[inp("mesh"), inp("cad")], coordinate_unit="m",
                       orthogonal_quality_minimum=.11, min_cell_volume_m3=1e-12,
                       cells=200, mesh_check_completed=True)
        elif role == "inspection":
            row.update(inputs=[inp("mesh"), inp("solver-report"), inp("cad")], inputs_unchanged=True,
                       domain=dict(cells=200, fluid_components=1, min_signed_volume_mm3=1.),
                       topology=dict(walls=1), geometry={}, wall_lineage={},
                       layers=dict(violated=0, unknown=0, wall_faces=1, third_caps_with_core=1))
        return row


@pytest.fixture
def local_route(monkeypatch, tmp_path):
    contract = tmp_path / "contract.json"
    publish(contract, dict(minimum_orthogonal_quality=.1, cell_count=dict(max_exclusive=1000000)))
    seal_source = identity(contract)

    def route(case, attempt, repo, predecessor=None):
        curved = case == "C00"
        roles = {
            "cad": ("curved_cad.py" if curved else "complex_cad.py", "passed", {"cad": case+".scdoc"}),
            **({"scaffold": ("fixture.py", "native_scaffold_unqualified", {"scaffold": "volume.msh.h5"}),
                "radial-shell": ("fixture.py", "closed_radial_shell_unqualified", {"mesh": "shell.msh"})}
               if curved else
               {"surface": ("complex_native_stage.py", "native_surface_unqualified", {"surface": "surface.msh.h5"}),
                "shell": ("complex_shell.py", "closed_complex_shell_unqualified",
                          {"mesh": "shell.msh", "lineage": "lineage.json"}),
                "prefill": ("fixture.py", "prefill_wall_certified", {})}),
            **{role: ("curved_native.py" if curved else "complex_native_stage.py",
                      role.replace("-", "_")+"_observed", {"mesh": filename})
               for role, filename in (("shell-save","native-shell.msh.h5"), ("core-fill","raw-fill.msh.h5"),
                                      ("normalize","normalized.cas.h5"), ("interior-merge","merged.cas.h5"),
                                      ("final-save","final.msh.h5"))},
            "solver-reopen": ("curved_native.py" if curved else "complex_native_stage.py", "solver_reopened", {}),
            "inspection": ("fixture.py", "mesh_case_gates_passed", {}),
        }
        if curved:
            roles["wall-lineage"] = ("fixture.py", "wall_lineage_passed", {})
        rows, born, reports = [], {}, {}
        for role, (program, status, outputs) in roles.items():
            work = attempt / (case + "-" + role)
            files = {key: str(work / name) for key, name in outputs.items()}
            report = str(work / "result.json")
            selected_flags = {"cad": "cad", "cad-report": "cad-report"} if born else {}
            if role in {"shell", "prefill", "inspection"} and not curved:
                selected_flags.update({"shell-report": "shell-report"} if role != "shell"
                                      else {"surface": "surface", "surface-report": "surface-report"})
            if role in {"shell-save", "core-fill", "normalize", "interior-merge", "final-save",
                        "solver-reopen", "inspection"}:
                selected_flags["mesh"] = "mesh"
            if role == "inspection":
                selected_flags["solver-report"] = "solver-reopen-report"
            inputs = {born[key][0]: born[key][1] for key in selected_flags.values()}
            args = [sys.executable, "-B", "-u", "-X", "utf8", str(repo / program), "--case", case,
                    "--contract", str(contract), "--run-dir", str(work)]
            for flag, key in selected_flags.items():
                args += ["--"+flag, born[key][0]]
            rows.append(dict(role=role, key=case+"/"+role, status=status, argv=args, run_dir=str(work),
                             record_dir=str(work)+"-guard", fixed_inputs=[seal_source],
                             dynamic_inputs=inputs, products=[report, *files.values()]))
            reports[role] = report
            born[role+"-report"] = (report, role)
            born.update({key: (path, role) for key, path in files.items()})
        return dict(case_id=case, phase="AM-04-03" if curved else "AM-04-04", contract=seal_source,
                    cad=born["cad"][0], final_mesh=born["mesh"][0], stages=rows,
                    resume_roles=["solver-reopen", "inspection", *(["wall-lineage"] if curved else [])],
                    seal=dict(source=seal_source, output=str(attempt / (case+"-acceptance.json")),
                              argv=[sys.executable, "fixture-seal"] if curved else None, reports=reports))

    monkeypatch.setattr(adapter, "build", route)
    return seal_source


@pytest.mark.parametrize("case", ["C00", "C01", "C02", "C03", "F03", "F02", "F01"])
def test_supported_records_public_recipe_and_frozen_contract(case):
    category = "curved" if case.startswith("C") else "complex"
    if not (REPO / "runs" / f"am04-{category}-20261130" / f"{case}-acceptance.json").is_file():
        pytest.skip("local frozen route archive is not installed")
    result = supported(REPO, case)
    assert result["source"][0]["path"].endswith("curved_cad.py" if case.startswith("C") else "complex_cad.py")
    assert result["source"][1] == result["contract"][0]


@pytest.mark.parametrize("case", ["C00", "F03"])
def test_stages_publish_exclusive_generating_and_independent_receipts(tmp_path, case, local_route):
    attempt = tmp_path / "native"
    attempt.mkdir()
    runner = RecordedFixture(attempt)
    saved = generate(REPO, case, attempt, runner)
    assert runner.calls[-1][0] == "final-save"
    assert Path(saved["mesh"]["path"]).is_file()
    assert "solver-reopen" not in {role for role, _ in runner.calls}
    callbacks = []
    evidence = validate(REPO, case, attempt, runner, saved,
                        on_reopen=lambda report, metrics: callbacks.append((runner.calls[-1][0], report, metrics)))
    assert callbacks[0][:2] == ("solver-reopen", evidence["solver"])
    assert evidence["mesh"] == saved["mesh"]
    assert evidence["metrics"]["cells"] == 200
    assert read_json(Path(evidence["sealed"]["path"]))["case_accepted"] is True
    assert [role for role, _ in runner.calls][-2:] == (["wall-lineage", "seal"] if case == "C00"
                                                           else ["solver-reopen", "inspection"])


def test_guard_gate_refuses_before_advancing(tmp_path, local_route):
    attempt = tmp_path / "native"
    attempt.mkdir()
    fixture = RecordedFixture(attempt, fault="prefill")
    with pytest.raises(GateError, match="Unverified native process receipt for prefill"):
        generate(REPO, "F03", attempt, fixture)
    assert fixture.calls[-1][0] == "prefill"
    assert not (attempt / "F03-prefill-guard" / "completion.json").exists()
    assert not (attempt / "generation-evidence.json").exists()


def test_saved_boundary_routing_can_resume_fresh_inspection(tmp_path, local_route):
    first = tmp_path / "gen"
    restored = tmp_path / "resume"
    first.mkdir()
    restored.mkdir()
    saved = generate(REPO, "F03", first, RecordedFixture(first))
    fixture = RecordedFixture(restored)
    new = validate(REPO, "F03", restored, fixture, saved, resume=True)
    assert [role for role, _ in fixture.calls] == ["solver-reopen", "inspection"]
    assert Path(new["mesh"]["path"]).is_relative_to(restored)
    assert new["mesh"]["sha256"] == saved["mesh"]["sha256"]
    assert Path(new["solver"]["path"]).is_relative_to(restored)
    assert read_json(Path(new["sealed"]["path"]))["generation_attempt"] == first.name


def test_corrupt_saved_prerequisite_refuses_without_solver(tmp_path, local_route):
    first, second = (tmp_path / name for name in ("gen", "resume"))
    first.mkdir()
    second.mkdir()
    saved = generate(REPO, "F03", first, RecordedFixture(first))
    target = first / "F03-shell/lineage.json"
    target.write_bytes(b"changed")
    runner = RecordedFixture(second)
    with pytest.raises(GateError, match="Artifact identity changed"):
        validate(REPO, "F03", second, runner, saved, resume=True)
    assert runner.calls == []


def test_requires_terminal_accepted_predecessor(tmp_path, local_route):
    prior, now = (tmp_path / name for name in ("prior", "now"))
    prior.mkdir()
    now.mkdir()
    mesh_path = prior / "mesh.msh.h5"
    mesh_path.write_bytes(b"mesh")
    seal = prior / "F03-acceptance.json"
    mesh = identity(mesh_path)
    publish(seal, dict(case="F03", case_accepted=True, contract=local_route, final_mesh=mesh))
    publish(prior / "result.json", dict(schema="am05-result/v1", phase="failed",
            attempt=prior.name, case="F03", stage="AM-04-04", evidence=dict(sealed=identity(seal), mesh=mesh)))
    with pytest.raises(GateError, match="terminal accepted AM-05"):
        make_plan(REPO, "F02", now, identity(seal))
