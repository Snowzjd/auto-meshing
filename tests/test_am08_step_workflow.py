"""Contract, file-identity and native disk round-trip tests for external STEP."""

from hashlib import file_digest, sha256
import importlib.util
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "auto-meshing" / "scripts"
RUNS = ROOT / "runs" / "am08-04-20261207"
CLI = SCRIPTS / "am08_step_workflow.py"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from am08_cad_contract import plan_cad_job
from am08_step_occ import _step_digest


def read_json(path):
    return json.loads(path.read_bytes())


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def run_python(*args, without_packages=False):
    flags = ["-S"] if without_packages else []
    return subprocess.run(
        [sys.executable, *flags, "-B", "-X", "utf8", *map(str, args)], cwd=ROOT,
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        encoding="utf-8", errors="replace", timeout=1200,
    )


def offline_job(case_path, digest_value):
    return {
        "schema": "am08-cad-job/v1",
        "geometry": {"path": case_path, "format": "step", "source_unit": "mm", "sha256": digest_value},
        "mesh_family": "all_hex",
        "domains": [{"name": "fluid", "kind": "fluid"}, {"name": "solid_fin", "kind": "solid"}],
        "interfaces": {"fluid_interface": {"left_domain": "fluid", "right_domain": "solid_fin",
                                           "conformal": True}},
        "ports": {"fluid_inlet": {"domain": "fluid", "role": "inlet"},
                  "fluid_outlet": {"domain": "fluid", "role": "outlet"}},
        "quality_gates": {"backend": "gmsh", "thresholds": {"minSJ": .2, "minSICN": .2}},
    }


class StepInputTests(unittest.TestCase):
    def setUp(self):
        RUNS.mkdir(parents=True, exist_ok=True)
        temp = tempfile.TemporaryDirectory(dir=RUNS, prefix="step-offline-")
        self.addCleanup(temp.cleanup)
        self.folder = Path(temp.name)

    def test_sha_mismatch_fails_before_native_import(self):
        step = self.folder / "FIN-CHT-3D.step"
        original = b"ISO-10303-21;\nEND-ISO-10303-21;\n"
        step.write_bytes(original.replace(b"END", b"EnD"))
        job = offline_job(step.name, sha256(original).hexdigest())
        self.assertEqual(plan_cad_job(job)["status"], "planned")
        path = self.folder / "job.json"
        write_json(path, job)
        dest = self.folder / "rejected"
        result = run_python(CLI, "mesh-step", "--job", path, "--out-dir", dest, without_packages=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertRegex(result.stdout.lower(), r"sha.?256.*mismatch|hash.*mismatch|mismatch.*(sha.?256|hash)")
        self.assertFalse((dest / "mesh.msh").exists())

    def test_invalid_contract_rejected_before_native_import(self):
        step = self.folder / "FIN-CHT-3D.step"
        step.write_bytes(b"placeholder for offline contract validation")
        job = offline_job(step.name, digest(step))
        job["mesh_family"] = "hybrid-but-claim-all-hex"
        path = self.folder / "job.json"
        write_json(path, job)
        result = run_python(CLI, "mesh-step", "--job", path, "--out-dir",
                            self.folder / "bad-family", without_packages=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("mesh_family", result.stdout)

    def test_length_unit_gate_accepts_degree_angles_and_rejects_wrong_lengths(self):
        # Minimal lexical fixture for the offline units gate. It is never meshed.
        template = (b"ISO-10303-21;\nDATA;\n#1 = "
                    b"( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n"
                    b"#2 = ( CONVERSION_BASED_UNIT('DEGREE',#3) NAMED_UNIT(*) PLANE_ANGLE_UNIT() );\n"
                    b"ENDSEC;\nEND-ISO-10303-21;\n")
        step = self.folder / "units.step"
        step.write_bytes(template)
        self.assertEqual(_step_digest(step, "mm", digest(step)), digest(step))
        with self.assertRaisesRegex(ValueError, "source_unit"):
            _step_digest(step, "m", digest(step))
        step.write_bytes(template.replace(b"PLANE_ANGLE_UNIT()", b"LENGTH_UNIT()"))
        with self.assertRaisesRegex(ValueError, "source_unit"):
            _step_digest(step, "mm", digest(step))


# Independent native operations used by the test oracle. No project mesh or CAD builder is imported.
_MESH_CENSUS = """
import json, math, sys
import gmsh
gmsh.initialize([], readConfigFiles=False)
try:
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.open(sys.argv[1])
    node_tags, coords, _ = gmsh.model.mesh.getNodes()
    nodes = dict(zip(node_tags, zip(coords[0::3], coords[1::3], coords[2::3])))
    bounds = [[min(coords[k::3]), max(coords[k::3])] for k in range(3)]
    count = 0
    volumes = {}
    for dimension, group in gmsh.model.getPhysicalGroups(3):
        prefix, name, role = gmsh.model.getPhysicalName(dimension, group).split(":")
        assert prefix == "volume"
        for tag in gmsh.model.getEntitiesForPhysicalGroup(dimension, group):
            kinds, elements, _ = gmsh.model.mesh.getElements(dimension, tag)
            assert list(kinds) == [5]
            measure = gmsh.model.mesh.getElementQualities(elements[0], "volume")
            assert min(measure) > 0
            count += len(elements[0])
            volumes[name] = volumes.get(name, 0.0) + math.fsum(measure)
    interfaces = {}
    for dimension, group in gmsh.model.getPhysicalGroups(2):
        name = gmsh.model.getPhysicalName(dimension, group)
        if not name.endswith("_interface"):
            continue
        planes = [set(), set(), set()]
        face_areas = []
        for tag in gmsh.model.getEntitiesForPhysicalGroup(dimension, group):
            kinds, _, connect = gmsh.model.mesh.getElements(dimension, tag)
            assert list(kinds) == [3]
            for k in range(0, len(connect[0]), 4):
                xyz = [nodes[node] for node in connect[0][k:k+4]]
                lengths = [max(p)-min(p) for p in zip(*xyz)]
                normal, = (axis for axis, width in enumerate(lengths) if width < 1e-12)
                planes[normal].add(round(xyz[0][normal], 12))
                face_areas.append(math.prod(width for i,width in enumerate(lengths) if i != normal))
        interfaces[name] = {"planes": [sorted(group) for group in planes], "area": math.fsum(face_areas)}
    print(json.dumps({"bounds": bounds, "count": count, "domain_volumes": volumes, "interfaces": interfaces}))
finally:
    gmsh.finalize()
"""

_STRETCH_STEP = """
import gmsh, sys
gmsh.initialize([], readConfigFiles=False)
try:
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.option.setString("Geometry.OCCTargetUnit", "MM")
    occ = gmsh.model.occ
    solids = occ.importShapes(sys.argv[1], highestDimOnly=True)
    assert len(solids) == 3 and all(dim == 3 for dim, tag in solids)
    occ.synchronize()
    boxes = []
    for solid in solids:
        vertices = gmsh.model.getBoundary([solid], combined=False, oriented=False, recursive=True)
        points = [gmsh.model.getValue(0, tag, []) for dim, tag in vertices if dim == 0]
        bounds = [(min(p[k] for p in points), max(p[k] for p in points)) for k in range(3)]
        boxes.append(bounds)
    # Rebuild the three measured cuboids to retain analytic Plane/Line faces.
    # A general nonuniform OCC dilation can replace planar surfaces by splines.
    gmsh.model.add("revised-external-step")
    volumes = []
    for (x0,x1), (y0,y1), (z0,z1) in boxes:
        volumes.append((3, occ.addBox(x0, y0, z0, 1.125*(x1-x0), y1-y0, z1-z0)))
    occ.fragment(volumes[:1], volumes[1:])
    occ.synchronize()
    gmsh.write(sys.argv[2])
finally:
    gmsh.finalize()
"""


@unittest.skipUnless(importlib.util.find_spec("gmsh"), "requires native Gmsh 4.15.2")
class LiveStepTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        RUNS.mkdir(parents=True, exist_ok=True)
        cls.temp = tempfile.TemporaryDirectory(dir=RUNS, prefix="step-live-test-")
        cls.addClassCleanup(cls.temp.cleanup)
        cls.folder = Path(cls.temp.name)
        cls.suite = cls.folder / "suite"
        cls.suite_run = run_python(CLI, "run-suite", "--out-root", cls.suite,
                                   "--python", sys.executable)

    def check_suite(self):
        self.assertEqual(self.suite_run.returncode, 0, self.suite_run.stdout)
        report = read_json(self.suite / "AM08-04-step-acceptance.json")
        self.assertEqual(report["schema"], "am08-04-step-acceptance/v1")
        self.assertEqual(report["status"], "pass")
        return report

    def check_box(self, mesh, expected_length_mm):
        run = run_python("-c", _MESH_CENSUS, mesh)
        self.assertEqual(run.returncode, 0, run.stdout)
        facts = json.loads(run.stdout)
        spans = [hi-lo for lo, hi in facts["bounds"]]
        for actual, wanted in zip(spans, (expected_length_mm*.001, .002, .003)):
            self.assertTrue(math.isclose(actual, wanted, rel_tol=1e-8, abs_tol=1e-11), facts)
        expected = {"cold_fluid":1.2, "hot_fluid":1.2, "solid_plate":.6}
        self.assertEqual(set(facts["domain_volumes"]), set(expected))
        for domain, height_mm in expected.items():
            predicted = expected_length_mm * 2 * height_mm * 1e-9
            self.assertTrue(math.isclose(facts["domain_volumes"][domain], predicted, rel_tol=1e-7), facts)
        contact_planes = {"cold_fluid_interface": .0012, "hot_fluid_interface": .0018}
        self.assertEqual(set(facts["interfaces"]), set(contact_planes))
        for name, z in contact_planes.items():
            contact = facts["interfaces"][name]
            self.assertEqual(contact["planes"], [[], [], [z]])
            self.assertTrue(math.isclose(contact["area"], expected_length_mm * 2e-6, rel_tol=1e-8))
        return facts

    def test_real_step_hash_bindings_mesh_census_and_gci(self):
        accepted = self.check_suite()
        self.assertEqual(set(accepted["cases"]), {"PCHE-2F1S","FIN-CHT-3D"})
        for case, result in accepted["cases"].items():
            with self.subTest(case=case):
                self.assertEqual(result["status"], "pass")
                root = self.suite / case
                job = read_json(root / "cad/job.json")
                step = root / "cad" / job["geometry"]["path"]
                self.assertEqual(job["geometry"]["source_unit"], "mm")
                self.assertTrue(step.read_bytes().lstrip().startswith(b"ISO-10303-21;"))
                self.assertEqual(digest(step), job["geometry"]["sha256"])
                self.assertEqual(digest(step), result["step_sha256"])
                levels = ("coarse","medium","fine") if case == "PCHE-2F1S" else ("medium",)
                self.assertEqual(set(result["grids"]), set(levels))
                for level in levels:
                    row = result["grids"][level]
                    self.assertEqual(digest(root / level / "mesh.msh"), row["mesh_sha256"])
                    self.assertEqual(row["n_layers"], 6)
                    self.assertGreater(row["target_wall_faces"], 0)
                    self.assertEqual(row["verified_faces"], row["target_wall_faces"])
                    self.assertEqual(row["violated_faces"], 0)
                    self.assertEqual(row["unknown_faces"], 0)
                    self.assertLessEqual(row["max_layer_relative_error"], .05)
                    self.assertGreaterEqual(min(row["minSJ"], row["minSICN"]), .2)
                    self.assertGreater(row["paired_interface_faces"], 0)
                    if case == "PCHE-2F1S":
                        self.assertGreater(row["matched_periodic_faces"], 0)
        pche = self.suite / "PCHE-2F1S"
        triad_path = pche / "triad-manifest.json"
        triad = read_json(triad_path)
        self.assertEqual(triad["status"], "pass")
        self.assertGreaterEqual(min(triad["r21"], triad["r32"]), 1.3)
        self.assertEqual(len({row["mesh_sha256"] for row in triad["grids"].values()}), 3)
        self.assertEqual(len({tuple(row["target_heights_m"]) for row in triad["grids"].values()}), 1)
        facts = self.check_box(pche / "coarse/mesh.msh", 12.0)
        self.assertEqual(facts["count"], triad["grids"]["coarse"]["cell_count"])
        gci = read_json(pche / "gci/report.json")
        self.assertEqual(gci["metric_origin"], "synthetic_verification_only")
        self.assertEqual(gci["status"], "pass")
        self.assertEqual(gci["binding"]["triad_manifest_sha256"], digest(triad_path))
        self.assertEqual(gci["binding"]["observations_sha256"], digest(pche / "gci/observations.json"))
        for level, row in triad["grids"].items():
            self.assertEqual(gci["grids"][level]["mesh_sha256"], row["mesh_sha256"])
        power_laws = {"synthetic_nusselt_number": (2.0, 6.8, .06),
                      "synthetic_pressure_drop_pa": (1.75, 1500., 12.)}
        self.assertEqual(set(gci["metrics"]), set(power_laws))
        for name, (power, limit, fine_error) in power_laws.items():
            metric = gci["metrics"][name]
            self.assertEqual(metric["classification"], "monotonic_convergence")
            self.assertAlmostEqual(metric["apparent_order_p"], power, places=8)
            self.assertAlmostEqual(metric["richardson_extrapolated_21"], limit, places=8)
            self.assertAlmostEqual(metric["gci_fine_21"], 1.25*fine_error/(limit+fine_error), places=10)
        for fmt in ("md","csv","tex"):
            table = (pche / "gci" / f"table.{fmt}").read_text(encoding="utf-8")
            self.assertIn("synthetic_verification_only", table)

    def test_fin_mesh_preserves_two_staggered_ribs_and_every_contact_face(self):
        self.check_suite()
        mesh = self.suite / "FIN-CHT-3D/medium/mesh.msh"
        run = run_python("-c", _MESH_CENSUS, mesh)
        self.assertEqual(run.returncode, 0, run.stdout)
        facts = json.loads(run.stdout)
        self.assertEqual(set(facts["interfaces"]), {"fluid_interface"})
        # The two ribs sit at different x, y, and z positions. The exposed
        # base and both rib tops/sides together form eleven contact planes.
        interface = facts["interfaces"]["fluid_interface"]
        self.assertEqual(interface["planes"], [[.0007,.0022,.0031,.0048],
                                                [.0006,.0013,.002,.00275], [0,.0007,.00125]])
        ribs_mm3 = 1.5 * .7 * .7 + 1.7 * .75 * 1.25
        area_mm2 = 6*4 + 2*(1.5+.7)*.7 + 2*(1.7+.75)*1.25
        self.assertTrue(math.isclose(interface["area"], area_mm2*1e-6, rel_tol=1e-8))
        expected = {"solid_fin": 6*4*.6+ribs_mm3, "fluid": 6*4*2.4-ribs_mm3}
        self.assertEqual(set(facts["domain_volumes"]), set(expected))
        for name, volume_mm3 in expected.items():
            self.assertTrue(math.isclose(facts["domain_volumes"][name], volume_mm3*1e-9, rel_tol=1e-7), facts)

    def test_one_byte_real_step_tamper_stops_meshing(self):
        self.check_suite()
        source = self.suite / "FIN-CHT-3D/cad"
        altered = self.folder / "tampered-step"
        altered.mkdir()
        job = read_json(source / "job.json")
        original = source / job["geometry"]["path"]
        copy = altered / job["geometry"]["path"]
        copy.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(original, copy)
        with copy.open("r+b") as stream:
            old = stream.read(1)
            stream.seek(0)
            stream.write(bytes([old[0] ^ 1]))
        self.assertEqual(copy.stat().st_size, original.stat().st_size)
        write_json(altered / "job.json", job)
        output = altered / "attempt"
        run = run_python(CLI, "mesh-step", "--job", altered / "job.json",
                         "--out-dir", output, "--level", "medium")
        self.assertNotEqual(run.returncode, 0)
        self.assertRegex(run.stdout.lower(), r"sha.?256.*mismatch|hash.*mismatch|mismatch.*(sha.?256|hash)")
        self.assertFalse((output / "mesh.msh").exists())

    def test_mesh_follows_changed_external_step_dimensions(self):
        self.check_suite()
        source = self.suite / "PCHE-2F1S/cad"
        varied = self.folder / "stretched-external-step"
        varied.mkdir()
        job = read_json(source / "job.json")
        relative = job["geometry"]["path"]
        step = varied / relative
        step.parent.mkdir(parents=True, exist_ok=True)
        changed = run_python("-c", _STRETCH_STEP, source / relative, step)
        self.assertEqual(changed.returncode, 0, changed.stdout)
        self.assertNotEqual(digest(step), job["geometry"]["sha256"])
        job["geometry"]["sha256"] = digest(step)
        write_json(varied / "job.json", job)
        dest = varied / "mesh"
        run = run_python(CLI, "mesh-step", "--job", varied / "job.json",
                         "--out-dir", dest, "--level", "coarse")
        self.assertEqual(run.returncode, 0, run.stdout)
        self.check_box(dest / "mesh.msh", 13.5)


if __name__ == "__main__":
    unittest.main()
