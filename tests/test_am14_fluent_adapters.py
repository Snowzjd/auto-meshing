"""Offline coverage of AM-14 Fluent script rendering and release claims."""

import ast
import json
from pathlib import Path
import sys
import unittest
from unittest.mock import Mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "auto-meshing" / "scripts"))

from am14_fluent_adapters import fluent_adapter_capabilities, render_fluent_adapter
from tools.prepare_release import scan_text


VERIFIED = "verified_limited_public_cases"
CANDIDATE = "unverified_adapter_candidate"


def _embedded_program(journal):
    expression = next(line.strip() for line in journal.splitlines() if line.strip().startswith("(%py-exec "))
    python_expression = json.loads(expression.removeprefix("(%py-exec ").removesuffix(")"))
    join = ast.parse(python_expression).body[0].value.args[0]
    return "\n".join(ast.literal_eval(join.args[0]))


def _fake_workflow():
    names = (
        "Import Geometry", "Add Local Sizing", "Generate the Surface Mesh", "Describe Geometry",
        "Update Boundaries", "Update Regions", "Add Boundary Layers", "wall_layers", "Generate the Volume Mesh",
    )
    workflow = Mock()
    workflow.TaskObject = {name: Mock() for name in names}
    for task in workflow.TaskObject.values():
        task.Errors.getState.return_value = []
        task.State.getState.return_value = "Up-to-date"
    return workflow


class FluentAdapterTests(unittest.TestCase):
    def test_release_and_interface_coverage(self):
        versions = fluent_adapter_capabilities()["versions"]
        self.assertIn("V221", versions)
        self.assertIn("V252+", versions)
        for version in (*versions, "V252", "V261"):
            interfaces = ("tui_journal", "watertight_workflow")
            if version != "V221":
                interfaces += ("pyfluent_grpc",)
            for interface in interfaces:
                with self.subTest(version=version, interface=interface):
                    row = render_fluent_adapter(version, interface=interface)
                    self.assertEqual(row["schema"], "am14-fluent-adapter/v1")
                    self.assertEqual(row["version"], version)
                    self.assertEqual(row["interface"], interface)
                    self.assertEqual(row["verification_status"], VERIFIED if version == "V221" else CANDIDATE)
                    self.assertEqual(row["execution_status"], "not_run")
                    self.assertFalse(row["process_started"])
                    self.assertEqual(list(scan_text(row["artifact_content"].encode())), [])
                    self.assertEqual(list(scan_text(json.dumps(row).encode())), [])

    def test_v221_public_family_scope_and_grpc_rejection(self):
        for family in ("hexcore", "poly_hexcore", "polyhedral", "tetrahedral"):
            with self.subTest(family=family):
                row = render_fluent_adapter("2022 R1", mesh_family=family)
                expected = VERIFIED if family in ("hexcore", "poly_hexcore") else CANDIDATE
                self.assertEqual(row["verification_status"], expected)
                self.assertEqual(row["mesh_family"], family)
                self.assertTrue(any("Solver TUI lacks /file/write-mesh" in item for item in row["quirks"]))
        with self.assertRaisesRegex(ValueError, "unsupported_control_interface"):
            render_fluent_adapter("V221", interface="pyfluent_grpc")

    def test_tui_is_meshing_export_of_existing_cells(self):
        row = render_fluent_adapter("V221", input_mesh="meshes/import.msh.h5", processors=2, layers=7)
        self.assertEqual(row["artifact_name"], "hx_case.jou")
        self.assertIn("-meshing", row["launch"]["argv"])
        self.assertIn("-t2", row["launch"]["argv"])
        self.assertIn("meshes/import.msh.h5", row["artifact_content"])
        self.assertIn("/mesh/check-mesh", row["artifact_content"])
        self.assertIn("/file/write-mesh", row["artifact_content"])
        self.assertFalse(row["layers_applied_by_artifact"])
        self.assertEqual(row["layers"], 7)

    def test_watertight_configures_scoped_prism_layers_in_mm(self):
        row = render_fluent_adapter("V221", interface="watertight_workflow", mesh_family="poly_hexcore",
                                    input_mesh="surfaces/duct.msh", layers=8, first_layer_m=0.0003,
                                    growth_rate=1.15)
        journal = row["artifact_content"]
        program = _embedded_program(journal)
        compile(program, "embedded", "exec")
        namespace = {}
        exec(program.split("launch_directory =", 1)[0], namespace)
        workflow = _fake_workflow()
        namespace["generate_volume"](workflow)
        layer_task = workflow.TaskObject["Add Boundary Layers"]
        settings = layer_task.Arguments.setState.call_args.args[0]
        self.assertAlmostEqual(settings["FirstHeight"], 0.3)
        self.assertEqual(settings["NumberOfLayers"], 8)
        self.assertEqual(settings["Rate"], 1.15)
        self.assertEqual(settings["FaceScope"]["GrowOn"], "only-walls")
        layer_task.AddChildToTask.assert_called_once_with()
        layer_task.InsertCompoundChildTask.assert_called_once_with()
        selected = workflow.TaskObject["Generate the Volume Mesh"].Arguments.setState.call_args.args[0]
        self.assertEqual(selected["VolumeFill"], "poly-hexcore")
        self.assertNotIn("PrismLayers", selected)
        self.assertIn('(if (file-exists? "hx_case-workflow-complete")', journal)

    def test_zero_layers_and_tet_routes(self):
        row = render_fluent_adapter("V252", interface="watertight_workflow", mesh_family="tet", layers=0)
        self.assertEqual(row["mesh_family"], "tetrahedral")
        namespace = {}
        exec(_embedded_program(row["artifact_content"]).split("launch_directory =", 1)[0], namespace)
        workflow = _fake_workflow()
        namespace["generate_volume"](workflow)
        layer_task = workflow.TaskObject["Add Boundary Layers"]
        layer_task.Arguments.setState.assert_called_once_with({"AddChild": "no"})
        layer_task.AddChildToTask.assert_not_called()
        self.assertIs(workflow.TaskObject["Generate the Volume Mesh"].Arguments.setState.call_args.args[0]["PrismLayers"], False)

    def test_pyfluent_configured_version_and_future_profile(self):
        for version, expected in (("V222", "22.2.0"), ("V252", "25.2.0"), ("V261", "26.1.0"),
                                  ("V252+", "{detected_version}")):
            with self.subTest(version=version):
                row = render_fluent_adapter(version, interface="pyfluent_grpc", processors=8)
                source = row["artifact_content"]
                compile(source, row["artifact_name"], "exec")
                self.assertEqual(row["verification_status"], CANDIDATE)
                self.assertEqual(row["launch"]["product_version"], expected)
                self.assertEqual(row["launch"]["processor_count"], 8)
                self.assertIn("from ansys.fluent.core import launch_fluent", source)
                self.assertIn("launch_fluent(**options)", source)
                self.assertEqual("AM14_FLUENT_PRODUCT_VERSION" in source, version == "V252+")

    def test_invalid_paths_and_options_fail_before_emission(self):
        drive_path = "C" + chr(58) + chr(92) + "mesh.msh"
        inputs = ("../mesh.msh", "/mesh.msh", drive_path, "sub//mesh.msh", "mesh.msh;exit", "aux.msh")
        for source in inputs:
            with self.subTest(source=source), self.assertRaises(ValueError):
                render_fluent_adapter("V241", input_mesh=source)
        defaults = ({"case_name": "../case"}, {"mesh_family": "all_hex"}, {"processors": False},
                    {"layers": -1}, {"first_layer_m": float("inf")}, {"growth_rate": 0},
                    {"input_mesh": "Hx_case-output.msh.h5"})
        for kwargs in defaults:
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                render_fluent_adapter("V241", **kwargs)
        with self.assertRaises(ValueError):
            render_fluent_adapter("V220")


if __name__ == "__main__":
    unittest.main()
