"""Native OpenFOAM metrics, portable packages and guarded execution."""

from hashlib import sha256
from importlib.util import find_spec
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch


REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "auto-meshing" / "scripts"
RUNS = REPO / "runs" / "am14-20261211"
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from am14_openfoam_backend import build_openfoam_case, detect_openfoam, run_openfoam_case, verify_openfoam_case
from am14_openfoam_inspector import (
    CELL_FAMILIES,
    evaluate_openfoam_metrics,
    inspect_openfoam_case,
    parse_boundary_file,
    parse_checkmesh_log,
)
from tools.prepare_release import scan_text


CHECKMESH = """Create polyMesh for time = constant

Mesh stats
    points:           27
    internal points:  1
    faces:            36
    internal faces:   12
    cells:            8
    boundary patches: 3

Overall number of cells of each type:
    hexahedra:     6
    prisms:        1
    wedges:        0
    pyramids:      0
    tet wedges:    0
    tetrahedra:    0
    polyhedra:     1
    Breakdown of polyhedra by number of faces:
        faces   number of cells
            5   1

Checking geometry...
    Max aspect ratio = 2.5 OK.
    Min volume = 6.25e-9. Max volume = 8.0e-9. Total volume = 5.5e-8. Cell volumes OK.
    Mesh non-orthogonality Max: 22 average: 7.2
    Non-orthogonality check OK.
    Max skewness = 0.6 OK.
Mesh OK.

End
"""

BOUNDARY = """
FoamFile
{
    version 2.0;
    format ascii;
    class polyBoundaryMesh;
    location "constant/polyMesh";
    object boundary;
}
3  // Patches with contiguous face ranges
(
    inlet
    {
        type patch;
        nFaces 4;
        startFace 12;
    }
    "outlet"
    {
        type patch;
        nFaces 4;
        startFace 16;
    }
    walls
    {
        type wall;
        inGroups List<word> 1(wall);
        nFaces 16;
        startFace 20;
    }
)
"""


class InspectionTests(unittest.TestCase):
    def test_parse_census_and_native_quality(self):
        metrics = parse_checkmesh_log(CHECKMESH)
        self.assertEqual((metrics["cells_total"], metrics["points_total"], metrics["faces_total"]), (8, 27, 36))
        self.assertEqual(metrics["cell_families"], dict(zip(CELL_FAMILIES, (6, 1, 0, 0, 0, 0, 1))))
        self.assertEqual(metrics["max_non_orthogonality_deg"], 22)
        self.assertEqual(metrics["avg_non_orthogonality_deg"], 7.2)
        self.assertEqual(metrics["max_skewness"], 0.6)
        self.assertEqual(metrics["min_cell_volume_m3"], 6.25e-9)
        self.assertEqual(metrics["max_aspect_ratio"], 2.5)
        self.assertEqual(metrics["failed_mesh_checks"], 0)
        self.assertTrue(metrics["mesh_ok"])
        self.assertEqual(evaluate_openfoam_metrics(metrics)["status"], "accepted")

    def test_true_native_failure_and_nonpositive_volume_are_hard_failures(self):
        samples = (
            (CHECKMESH.replace("Mesh OK.", "Failed 2 mesh checks."), "checkmesh_not_ok"),
            (CHECKMESH.replace("6.25e-9", "-1e-10"), "nonpositive_or_missing_cell_volume"),
        )
        for source, gate in samples:
            with self.subTest(gate=gate):
                result = evaluate_openfoam_metrics(parse_checkmesh_log(source))
                self.assertEqual(result["status"], "rejected")
                self.assertIn(gate, result["failed_gates"])

    def test_quality_limit_retains_observed_metrics(self):
        source = CHECKMESH.replace("Max: 22", "Max: 72").replace("0.6 OK.", "4.5, 1 highly skew face.")
        metrics = parse_checkmesh_log(source)
        self.assertTrue(metrics["mesh_ok"])
        self.assertEqual(metrics["max_skewness"], 4.5)
        result = evaluate_openfoam_metrics(metrics)
        self.assertEqual(result["status"], "limited")
        self.assertEqual(set(result["failed_gates"]), {"max_non_orthogonality_deg", "max_skewness"})

    def test_truncated_log_and_mismatched_census_never_accept(self):
        for source in (CHECKMESH.replace("Mesh OK.", ""), CHECKMESH.replace("cells:            8",
                                                                          "cells:            9")):
            self.assertEqual(evaluate_openfoam_metrics(parse_checkmesh_log(source))["status"], "rejected")
        with self.assertRaises(ValueError):
            parse_checkmesh_log("Mesh OK.")

    def test_boundary_patch_parser_validates_framing_and_face_ranges(self):
        patches = parse_boundary_file(BOUNDARY)
        self.assertEqual(set(patches), {"inlet", "outlet", "walls"})
        self.assertEqual(patches["walls"], {"type": "wall", "nFaces": 16, "startFace": 20})
        for bad in (BOUNDARY.replace("3  //", "2  //"), BOUNDARY.replace("startFace 20", "startFace 19"),
                    BOUNDARY.replace('"outlet"', "inlet"), BOUNDARY.replace("format ascii", "format binary")):
            with self.assertRaises(ValueError):
                parse_boundary_file(bad)

    def test_inspection_binds_native_inputs_and_rejects_extraneous_patch(self):
        with tempfile.TemporaryDirectory() as temp:
            case = Path(temp)
            log = case / "checkMesh.log"
            log.write_text(CHECKMESH, encoding="utf-8")
            boundary = case / "constant" / "polyMesh" / "boundary"
            boundary.parent.mkdir(parents=True)
            boundary.write_text(BOUNDARY, encoding="utf-8")
            report = inspect_openfoam_case(case, expected_patches={"inlet", "outlet", "walls"})
            self.assertEqual(report["schema"], "am14-openfoam-inspection/v1")
            self.assertEqual(report["status"], "accepted")
            self.assertEqual(report["input_sha256"]["checkMesh.log"], sha256(log.read_bytes()).hexdigest())
            saved = (case / "openfoam-inspection.json").read_bytes()
            self.assertEqual(json.loads(saved), report)
            self.assertEqual(list(scan_text(saved)), [])
            rejected = inspect_openfoam_case(case, expected_patches={"inlet", "outlet"})
            self.assertEqual(rejected["status"], "rejected")
            self.assertIn("unexpected_boundary_patches", rejected["failed_gates"])


class OpenFOAMCaseTests(unittest.TestCase):
    def test_base_package_is_portable_and_detects_byte_tampering(self):
        with tempfile.TemporaryDirectory() as temp:
            case = Path(temp) / "case"
            build_openfoam_case(case, n_layers=6, first_layer_m=0.000125, expansion_ratio=1.15)
            self.assertEqual(verify_openfoam_case(case)["status"], "verified")
            manifest = json.loads((case / "case-manifest.json").read_bytes())
            self.assertEqual(manifest["schema"], "am14-openfoam-case/v1")
            self.assertEqual(manifest["cell_family"], "snappy_hex_dominant")
            checksums = (case / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
            covered = {}
            for line in checksums:
                digest, name = line.split("  ", 1)
                covered[name] = digest
                self.assertEqual(sha256((case / name).read_bytes()).hexdigest(), digest)
                self.assertFalse(Path(name).is_absolute())
            self.assertIn("case-manifest.json", covered)
            self.assertEqual(
                set(covered), {item.relative_to(case).as_posix() for item in case.rglob("*") if item.is_file()}
                - {"SHA256SUMS"},
            )
            for item in case.rglob("*"):
                if item.is_file():
                    self.assertEqual(list(scan_text(item.read_bytes())), [], item.name)
            geometry = (case / "constant" / "triSurface" / "geometry.stl").read_text(encoding="utf-8")
            for name in ("inlet", "outlet", "walls"):
                self.assertIn(f"solid {name}\n", geometry)
                self.assertIn(f"endsolid {name}", geometry)
            snappy = case / "system" / "snappyHexMeshDict"
            content = snappy.read_text(encoding="utf-8")
            self.assertRegex(content, r"nSurfaceLayers\s+6\s*;")
            self.assertRegex(content, r"firstLayerThickness\s+0\.000125\s*;")
            self.assertRegex(content, r"expansionRatio\s+1\.15\s*;")
            self.assertRegex(content, r"locationInMesh\s+\(")
            snappy.write_text(content + "\n// changed", encoding="utf-8")
            with self.assertRaises(ValueError):
                verify_openfoam_case(case)

    def test_unavailable_host_keeps_verified_package(self):
        with tempfile.TemporaryDirectory() as temp:
            case = Path(temp) / "case"
            build_openfoam_case(case)
            with patch("am14_openfoam_backend.detect_openfoam", return_value={
                "available": False, "tools": {}, "reason": "missing OpenFOAM commands",
            }):
                report = run_openfoam_case(case)
            self.assertEqual(report["status"], "unavailable_on_host")
            self.assertNotIn("metrics", report)
            self.assertFalse((case / "openfoam-inspection.json").exists())
            verify_openfoam_case(case)

    @unittest.skipUnless(find_spec("gmsh"), "requires Gmsh for STEP triangulation")
    def test_step_is_triangulated_to_self_contained_surface(self):
        import gmsh

        RUNS.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=RUNS, prefix="foam-step-") as temp:
            root = Path(temp)
            step = root / "fixture.step"
            gmsh.initialize([], readConfigFiles=False)
            try:
                gmsh.option.setNumber("General.Terminal", 0)
                gmsh.model.add("box")
                gmsh.model.occ.addBox(0, 0, 0, 40, 10, 10)
                gmsh.model.occ.synchronize()
                gmsh.write(str(step))
            finally:
                gmsh.finalize()
            case = root / "case"
            manifest = build_openfoam_case(case, step_path=step)
            for measured, expected in zip(manifest["bounds_m"]["max"], (0.04, 0.01, 0.01), strict=True):
                self.assertAlmostEqual(measured, expected, places=10)
            verify_openfoam_case(case)
            geometry = case / "constant" / "triSurface" / "geometry.stl"
            self.assertIn(b"facet normal", geometry.read_bytes())
            self.assertFalse((case / step.name).exists())
            self.assertEqual(list(scan_text((case / "case-manifest.json").read_bytes())), [])


@unittest.skipUnless(detect_openfoam()["available"], "requires a native OpenFOAM host")
class NativeOpenFOAMTests(unittest.TestCase):
    def test_blockmesh_snappy_and_checkmesh_accept_base(self):
        RUNS.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=RUNS, prefix="foam-native-") as temp:
            case = Path(temp) / "case"
            build_openfoam_case(case)
            result = run_openfoam_case(case, timeout_s=300)
            report_path = case / "openfoam-inspection.json"
            tail = (case / "checkMesh.log").read_text(encoding="utf-8", errors="replace")[-3000:] if (
                case / "checkMesh.log"
            ).is_file() else ""
            self.assertTrue(report_path.is_file(), f"{result}\n{tail}")
            report = json.loads(report_path.read_bytes())
            self.assertEqual(report["status"], "accepted", f"{report}\n{tail}")
            self.assertGreater(report["metrics"]["cells_total"], 0)
            for name in ("inlet", "outlet", "walls"):
                self.assertGreater(report["patches"][name]["nFaces"], 0)
            self.assertEqual(list(scan_text(report_path.read_bytes())), [])


if __name__ == "__main__":
    unittest.main()
