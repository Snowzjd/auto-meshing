"""Offline V221 transcript, engineering policy, and airfoil journal contract."""

from copy import deepcopy
import json
from pathlib import Path
import sys

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "auto-meshing" / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from am11_fluent_gates import (  # noqa: E402
    EXPECTED_BOUNDARIES,
    evaluate_gates,
    parse_meshing_skewness,
    parse_solver_transcript,
    public_evidence,
)
from am11_fluent_journal import write_meshing_journal, write_solver_journal  # noqa: E402

DIGEST = "a" * 64
SAFETY = {"independent_reopen": True, "meshing_cleanup_verified": True,
          "solver_cleanup_verified": True, "mesh_identity_verified": True, "resource_guard_verified": True}


@pytest.fixture
def transcript(tmp_path):
    mesh = tmp_path / "mesh.msh.h5"
    mesh.write_bytes(b"offline fixture identity")
    executable = (tmp_path / "v221" / "fluent" / "fluent.exe").as_posix()
    # V221 format follows independently reopened repository mesh transcripts.
    text = f"""Transcript Start Time: captured
Current Directory: "{tmp_path.as_posix()}"
Build Time: logged Build Id: 10213
Executable Path: {executable}
Cortex Process ID: 55052

> /file/read-case "{mesh.as_posix()}"Fast-loading "hdfio.bin"
Done.
Reading from workstation:"{mesh.as_posix()}" in NODE0 mode ...
  Reading mesh ...
      48000 cells,     1 cell zone  ...
         48000 mixed cells,  zone id: 142
Done.

> /mesh/check
 Domain Extents:
   x-coordinate: min (m) = 0, max (m) = 8e-3
   minimum volume (m3): 3.743976e-15
     total volume (m3): 1.79744e-08
 Checking mesh.....................................
Done.

> /mesh/quality
Mesh Quality:
Minimum Orthogonal Quality =  1.90301e-01 cell 47678 on zone 142 (ID: 487316 on partition: 1)
Maximum Aspect Ratio =  2.39468e+01 cell 194024 on zone 142 (ID: 385509 on partition: 1)
Maximum Skewness = 0.744

> /define/boundary-conditions/list-zones
  id  name                  type                material      kind
 142  fluid                 fluid               air           cell
   3  airfoil_wall          wall                air           face
   4  top_bottom_wall       wall                air           face
   5  side_walls            wall                air           face
   6  inlet                 velocity-inlet                    face
   8  outlet                pressure-outlet                   face
 146  interior-146          interior                          face

> /exit yes
Transcript Stop Time: captured
"""
    return text, mesh


def hdf_fixture():
    coverage = {wall: {"faces": 28, "verified_full_stack_faces": 28, "unknown_faces": 0, "violated_faces": 0}
                for wall in EXPECTED_BOUNDARIES - {"inlet", "outlet"}}
    return {
        "schema": "am11-fluent-hdf-inspection/v1", "status": "pass", "mesh_sha256": DIGEST, "cell_count": 48000,
        "cell_families": {"hex": 14000, "poly": 10000, "prism": 14000, "pyramid": 8000, "tet": 2000},
        "fluid_components": 1, "boundary_faces": {name: 28 for name in EXPECTED_BOUNDARIES},
        "wall_sequence_check": {"groups": coverage},
    }


def evaluate(native, hdf=None, safety=None):
    return evaluate_gates(native, hdf_fixture() if hdf is None else hdf,
                          mesh_sha256=DIGEST, safety=SAFETY if safety is None else safety)


def test_one_native_v221_solver_reopen_reports_real_metrics(transcript):
    text, mesh = transcript
    row = parse_solver_transcript(text, mesh)
    assert row["cortex_pid"] == 55052
    assert row["mesh_path_verified"]
    assert row["cells"] == 48000
    assert row["minimum_orthogonal_quality"] == pytest.approx(0.190301)
    assert row["maximum_aspect_ratio"] == pytest.approx(23.9468)
    assert row["maximum_skewness"] == pytest.approx(.744)
    assert row["minimum_volume_m3"] == pytest.approx(3.743976e-15, rel=1.e-9)
    assert evaluate(row)["status"] == "accepted"
    assert not evaluate(row)["meshing_optimization_target_met"]


def test_solver_checks_actual_path_and_completeness(transcript):
    text, mesh = transcript
    with pytest.raises(ValueError, match="expected mesh"):
        parse_solver_transcript(text.replace('Reading from workstation:"' + mesh.as_posix(),
                                             'Reading from workstation:"' + mesh.with_name("another.msh.h5").as_posix()),
                                mesh)
    with pytest.raises(ValueError, match="command sequence"):
        parse_solver_transcript(text + "\n> /mesh/quality\n")
    with pytest.raises(ValueError, match="No completed"):
        parse_solver_transcript(text.replace("Checking mesh.....................................\nDone.", "Checking mesh."))
    with pytest.raises(ValueError, match="reported a mesh diagnostic"):
        parse_solver_transcript(text.replace("Checking mesh.", "22 cells with negative volumes\nChecking mesh."))
    with pytest.raises(ValueError, match="Duplicate or misplaced"):
        parse_solver_transcript(text + "\nMinimum Orthogonal Quality = 0.95\n", mesh)


@pytest.mark.parametrize(("oq", "expected"), [(.15, "accepted"), (.14999, "limited"), (.10, "limited"), (.099999, "rejected")])
def test_orthogonal_quality_hard_floor_and_enhanced_phase_target(transcript, oq, expected):
    text, mesh = transcript
    row = parse_solver_transcript(text, mesh)
    result = evaluate({**row, "minimum_orthogonal_quality": oq})
    assert result["status"] == expected
    if expected == "limited":
        assert "native_oq_below_phase_target" in result["warnings"]
    elif expected == "rejected":
        assert "hard_orthogonal_quality" in result["hard_failures"]


def test_unknown_or_excess_skewness_stays_limited(transcript):
    text, mesh = transcript
    row = parse_solver_transcript(text.replace("Maximum Skewness = 0.744\n", ""), mesh)
    assert row["maximum_skewness"] is None
    result = evaluate(row)
    assert result["status"] == "limited"
    assert "native_max_skewness_unavailable" in result["warnings"]
    assert evaluate({**row, "maximum_skewness": .85})["status"] == "accepted"
    assert evaluate({**row, "maximum_skewness": .8501})["status"] == "limited"
    assert evaluate({**row, "maximum_skewness": 1.001})["status"] == "rejected"
    verbose = text.replace("> /mesh/quality", "> /mesh/check-verbosity 2\n\n> /mesh/quality")
    assert parse_solver_transcript(verbose, mesh)["maximum_skewness"] == pytest.approx(.744)


def test_native_meshing_volume_skewness_is_bound_to_read_file(tmp_path):
    mesh = tmp_path / "mesh.msh.h5"
    path = mesh.as_posix()
    executable = (tmp_path / "v221/fluent/fluent.exe").as_posix()
    text = f"""Executable Path: {executable}
> /file/read-mesh "{path}"Reading "{path}" ...
cells: 67773
> /report/quality-method skewness volume
> /report/cell-quality-limits fluid ()quality limits (min max ave) = (1.3e-10 0.81509939 0.142)
> /exit yes
Transcript Stop Time: captured
"""
    assert parse_meshing_skewness(text, mesh, 67773) == pytest.approx(.81509939)
    with pytest.raises(ValueError, match="different mesh"):
        parse_meshing_skewness(text, mesh.with_name("another.msh.h5"), 67773)
    with pytest.raises(ValueError, match="different cell count"):
        parse_meshing_skewness(text, mesh, 67772)
    with pytest.raises(ValueError, match="volume skewness method"):
        parse_meshing_skewness(text.replace("skewness volume", "orthogonal-quality volume"), mesh, 67773)


def test_topology_and_runtime_proof_fail_closed(transcript):
    text, mesh = transcript
    row = parse_solver_transcript(text, mesh)
    for update, failure in [
        ({"cells": 1_000_000}, "exclusive_cell_limit"),
        ({"minimum_volume_m3": 0}, "positive_volume"),
        ({"cell_zones": 2}, "single_connected_fluid"),
        ({"mesh_path_verified": False}, "fresh_mesh_reopen"),
    ]:
        result = evaluate({**row, **update})
        assert result["status"] == "rejected" and failure in result["hard_failures"]
    broken = deepcopy(hdf_fixture())
    broken["boundary_faces"].pop("airfoil_wall")
    assert "named_boundaries" in evaluate(row, broken)["hard_failures"]
    broken = {**hdf_fixture(), "mesh_sha256": "0" * 64}
    assert "mesh_identity" in evaluate(row, broken)["hard_failures"]
    assert "runtime_safety" in evaluate(row, safety={**SAFETY, "solver_cleanup_verified": False})["hard_failures"]


def test_partial_layer_coverage_is_not_simulation_grade(transcript):
    text, mesh = transcript
    broken = deepcopy(hdf_fixture())
    broken["wall_sequence_check"]["groups"]["airfoil_wall"].update(
        verified_full_stack_faces=27, unknown_faces=1)
    result = evaluate(parse_solver_transcript(text, mesh), broken)
    assert result["status"] == "limited"
    assert "phase_wall_layers" in result["phase_limitations"]


def test_evidence_rejects_paths_and_unfiltered_log_fields(tmp_path):
    record = {"status": "limited", "mesh": "mesh.msh.h5", "mesh_sha256": DIGEST,
              "native": {"elapsed_s": 0.4, "maximum_skewness": None}}
    assert public_evidence(record) == record
    drive = "X" + ":" + "/" + "private" + "/mesh.msh.h5"
    unc = "\\\\" + "machine" + "\\" + "shared" + "\\" + "mesh.msh.h5"
    for value in (drive, unc, "/" + "home" + "/operator/mesh.msh.h5"):
        with pytest.raises(ValueError, match="local path"):
            public_evidence({**record, "native": {"details": [value]}})
    with pytest.raises(ValueError, match="private"):
        public_evidence({**record, "raw_transcript": "unfiltered native output"})


def test_native_journals_pin_target_layers_and_save_only_after_witness(tmp_path):
    cad = tmp_path / "foil.scdoc"
    cad.write_bytes(b"offline CAD identity")
    journal = write_meshing_journal(tmp_path, cad, first_height_mm=0.0018260832231987184)
    native = (tmp_path / "native-workflow.py").read_text(encoding="utf-8")
    config = json.loads((tmp_path / "meshing-input.json").read_bytes())
    assert config["cad"] == cad.as_posix()
    assert config["first_height_mm"] == pytest.approx(.00182608, rel=1.e-5)
    assert config["layers"] == 6 and config["growth_rate"] == 1.15 and config["surface_min_mm"] <= .03
    assert "'BOICellsPerGap': 4.0" in native
    assert "'BOICurvatureNormalAngle': 10.0" in native
    assert "'OffsetMethodType': 'uniform'" in native
    assert "poly-hexcore" in native
    assert "VolumeMeshImprove" in native
    text = journal.read_text(encoding="utf-8")
    assert text.index("file-exists?") < text.index("/file/write-mesh")
    solver = write_solver_journal(tmp_path, tmp_path / "mesh.msh.h5").read_text(encoding="utf-8")
    ordered = ["/file/read-case", "/mesh/check", "/mesh/quality", "/define/boundary-conditions/list-zones", "/exit yes"]
    assert [solver.index(x) for x in ordered] == sorted(solver.index(x) for x in ordered)
    with pytest.raises(ValueError, match="sizing"):
        write_meshing_journal(tmp_path, cad, first_height_mm=.0018, surface_min_mm=.04)
