"""Read-only discovery and Fluent launch-plan policy tests."""

import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "auto-meshing" / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from am10_fluent_versions import FluentVersionAdapter, discover_fluent_installations, fluent_version_matrix


class VersionMatrixTests(unittest.TestCase):
    def test_only_v221_has_public_native_evidence(self):
        matrix = fluent_version_matrix()
        expected = ("V221", "V222", "V231", "V232", "V241", "V242", "V251", "V252+")
        self.assertEqual(matrix["schema"], "am10-fluent-version-matrix/v1")
        self.assertEqual(tuple(matrix["versions"]), expected)
        for release, row in matrix["versions"].items():
            with self.subTest(release=release):
                self.assertEqual(row["verification_status"], "verified_limited_public_cases"
                                 if release == "V221" else "unverified_adapter_candidate")
                self.assertEqual(
                    set(row["mesh_families"]), {"tet", "hexcore", "poly_hexcore", "polyhedral"})
                self.assertIn("tui_journal", row["interfaces"])
                self.assertIn("watertight_workflow", row["interfaces"])
                self.assertEqual(set(row["interfaces"]), set(row["default_launch_parameters"]))
                if release != "V252+":
                    self.assertEqual(row["environment_variable"], "AWP_ROOT" + release[1:])
                if release != "V221":
                    self.assertIn("pyfluent_grpc", row["interfaces"])
                    self.assertTrue(all(
                        state == "unverified_adapter_candidate"
                        for mode in row["interface_profiles"].values()
                        for state in mode["mesh_family_status"].values()))
        matrix["versions"]["V221"]["interfaces"].clear()
        self.assertTrue(fluent_version_matrix()["versions"]["V221"]["interfaces"])


class InstallationDiscoveryTests(unittest.TestCase):
    def setUp(self):
        run = ROOT / "runs" / "am10-20261207"
        run.mkdir(exist_ok=True, parents=True)
        self.temp = tempfile.TemporaryDirectory(dir=run, prefix="fluent-layout-")
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    @staticmethod
    def binary(root, *layout):
        path = root.joinpath(*layout)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b"test fixture; never executable")
        return path

    def test_discover_present_versions_from_env_path_and_explicit_roots(self):
        v221 = self.root / "v221"
        v231 = self.root / "programs" / "v231"
        v241 = self.root / "v241"
        v251 = self.root / "license-free" / "v251"
        v261 = self.root / "license-free" / "v261"
        e221 = self.binary(v221, "fluent", "ntbin", "win64", "fluent.exe")
        e231 = self.binary(v231, "fluent", "bin", "fluent")
        e241 = self.binary(v241, "bin", "fluent")
        e251 = self.binary(v251, "fluent.exe")
        e261 = self.binary(v261, "fluent", "bin", "fluent")
        environment = {
            "AWP_ROOT221": str(v221),
            "AWP_ROOT231": f'"{v231}"',
            "AWP_ROOT242": str(self.root / "absent"),
            "Path": os.pathsep.join([str(e221.parent), str(e241.parent)]),
        }

        with patch.object(subprocess, "Popen", side_effect=AssertionError("attempted Fluent execution")):
            results = discover_fluent_installations(environment, extra_roots=[self.root / "license-free"])
        probes = {row["version"]: row for row in results}
        self.assertEqual(set(probes), {"V221", "V231", "V241", "V251", "V261"})
        self.assertEqual(probes["V221"]["sources"], ["AWP_ROOT221", "PATH"])
        self.assertEqual(probes["V241"]["source"], "PATH")
        self.assertEqual(probes["V251"]["source"], "extra_roots")
        self.assertEqual(probes["V261"]["profile"], "V252+")
        self.assertEqual(probes["V261"]["capability_status"], "unverified")
        for version, executable in zip(("V221", "V231", "V241", "V251", "V261"),
                                       (e221, e231, e241, e251, e261)):
            self.assertEqual(probes[version]["executable"], str(executable.resolve()))
            self.assertTrue(probes[version]["executable_exists"])

    def test_discovery_fails_closed_on_conflicting_or_unavailable_release(self):
        misconfigured = self.root / "v251"
        unnamed = self.root / "custom_name"
        self.binary(misconfigured, "fluent", "bin", "fluent")
        hidden_name = self.binary(unnamed, "fluent")
        self.binary(self.root / "ignored" / "nested" / "v241", "fluent")
        rows = discover_fluent_installations(
            {"AWP_ROOT231": str(misconfigured)}, extra_roots=[self.root / "ignored", hidden_name])
        self.assertEqual(len(rows), 2)
        self.assertEqual([row["version"] for row in rows], [None, None])
        self.assertEqual([row["version_resolution"] for row in rows], ["conflicting_hints", "undetected"])
        self.assertEqual(rows[0]["version_hints"], ["V231", "V251"])
        self.assertTrue(all(row["capability_status"] == "unverified" for row in rows))


class FluentAdapterTests(unittest.TestCase):
    def test_v221_journal_and_watertight_plans_keep_documented_argv_order(self):
        adapter = FluentVersionAdapter("2022 R1")
        with patch.object(subprocess, "Popen", side_effect=AssertionError("attempted Fluent execution")):
            plan = adapter.plan("controls/offline model.jou", mode="watertight_workflow",
                                mesh_family="hexcore", processors=4)
        self.assertEqual(plan["status"], "planned")
        self.assertEqual(plan["capability_status"], "verified_limited_public_cases")
        self.assertEqual(plan["driver"], "fluent_watertight_journal")
        self.assertEqual(plan["argv"], ["{fluent_executable}", "3ddp", "-meshing", "-g",
                                        "-t4", "-i", "controls/offline model.jou"])
        self.assertFalse(plan["process_started"])
        self.assertEqual(plan["execution_mode"], "plan_only")

    def test_unverified_major_release_rejected_unless_explicitly_allowed(self):
        for version in ("V222", "V231", "V241", "V251", "V252", "V261"):
            with self.subTest(version=version):
                adapter = FluentVersionAdapter(version)
                no = adapter.plan("demo.jou")
                self.assertEqual(no["status"], "rejected")
                self.assertEqual(no["capability_status"], "unverified")
                self.assertTrue(no["requires_allow_unverified_version"])
                self.assertEqual(no["reason"]["code"], "unverified_version_requires_opt_in")
                self.assertIsNone(no["argv"])
                yes = adapter.plan("demo.jou", allow_unverified_version=True)
                self.assertEqual(yes["status"], "planned")
                self.assertEqual(yes["capability_status"], "unverified")
                self.assertEqual(yes["argv"][-1], "demo.jou")
                self.assertFalse(yes["process_started"])

    def test_grpc_is_a_release_bound_client_plan_and_never_executes(self):
        adapter = FluentVersionAdapter("V261")
        plan = adapter.plan(mode="pyfluent_grpc", mesh_family="tet", processors=3,
                            allow_unverified_version=True)
        self.assertEqual(plan["status"], "planned")
        self.assertEqual(plan["profile"], "V252+")
        self.assertEqual(plan["driver"], "pyfluent_launch_fluent")
        self.assertEqual(plan["driver_parameters"]["product_version"], "26.1.0")
        self.assertEqual(plan["driver_parameters"]["processor_count"], 3)
        self.assertIsNone(plan["argv"])
        self.assertFalse(plan["process_started"])

    def test_reject_unsupported_cell_family_control_and_binary_version(self):
        default = FluentVersionAdapter("V221")
        self.assertEqual(default.plan(mesh_family="all_hex")["reason"]["code"], "unsupported_mesh_family")
        self.assertEqual(default.plan(mode="pyfluent_grpc")["reason"]["code"], "unsupported_control_interface")
        self.assertEqual(default.plan(mesh_family="tet")["reason"]["code"], "unverified_version_requires_opt_in")
        wrong_binary = FluentVersionAdapter("V231", "suite/v241/fluent/bin/fluent")
        self.assertEqual(wrong_binary.plan(allow_unverified_version=True)["reason"]["code"],
                         "executable_version_mismatch")
        with self.assertRaisesRegex(ValueError, "processors"):
            default.plan(processors=True)


if __name__ == "__main__":
    unittest.main()
