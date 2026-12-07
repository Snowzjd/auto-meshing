import hashlib
import os
from pathlib import Path
import stat
import tempfile
import unittest
from unittest.mock import patch
import warnings
import zipfile

from tools.prepare_release import build_candidate, verify_candidate


class ReleasePreparationTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.folder = Path(directory.name)
        self.root = self.folder / "source"
        self.root.mkdir()
        self.output = self.folder / "release"

    def write(self, name, data):
        path = self.root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        return path

    def build(self, *names, generated=None):
        return build_candidate(self.root, self.output, allowlist=names, generated=generated or {})

    def test_manifest_hashes_archive_bytes_and_ignores_unlisted_files(self):
        source = b"Public synthetic fixture.\r\n"
        self.write("examples/job.json", source)
        self.write("runs/private/model.scdoc", b"private artifact")
        self.write("00_Project_Management/log.md", b"private notes")
        self.write("auto-meshing/scripts/am0402_example.py", b"future code")
        self.write("vendor/manual.pdf", b"manual")

        audit = self.build("examples/job.json", generated={"README.md": "Candidate\n"})

        self.assertEqual(audit["candidate_status"], "built")
        self.assertEqual(audit["archive_verification_status"], "passed")
        self.assertEqual(audit["publication_status"], "not_publishable")
        archive_path = self.output / audit["archive"]["path"]
        self.assertEqual(hashlib.sha256(archive_path.read_bytes()).hexdigest(), audit["archive"]["sha256"])
        manifest = (self.output / "MANIFEST.sha256").read_bytes()
        self.assertEqual(hashlib.sha256(manifest).hexdigest(), audit["archive"]["manifest_sha256"])
        with zipfile.ZipFile(archive_path) as archive:
            self.assertCountEqual(archive.namelist(), ["examples/job.json", "README.md", "MANIFEST.sha256"])
            self.assertEqual(archive.read("examples/job.json"), source)
            self.assertEqual(archive.read("MANIFEST.sha256"), manifest)
            for digest, name in (line.split("  ", 1) for line in manifest.decode().splitlines()):
                data = archive.read(name)
                self.assertEqual(digest, hashlib.sha256(data).hexdigest())
        self.assertCountEqual([row["origin"] for row in audit["files"]],
                              ["generated_document", "allowlisted_source"])

    def test_reproducible_archive_and_exclusive_output(self):
        self.write("README.md", b"content\n")
        first = self.build("README.md")
        second = build_candidate(
            self.root, self.folder / "release-2", allowlist=("README.md",), generated={},
        )
        self.assertEqual(first["archive"], second["archive"])
        with self.assertRaises(FileExistsError):
            self.build("README.md")
        self.assertTrue((self.output / first["archive"]["path"]).is_file())

    def test_audit_reports_only_file_line_and_category_for_sensitive_content(self):
        token = "sk-proj-" + "A" * 24
        machine_path = 'C:' + chr(92) + 'Users' + chr(92) + 'Example' + chr(92) + 'secret'
        self.write("notes.md", f"Heading\n{token}\n{machine_path}\n".encode())
        self.write("vendor.txt", (b"Copyright 2020 "
            + b"ANSYS, Inc.\n"))
        self.write("opaque.txt", b"preamble\x00 binary\n")
        audit = self.build("notes.md", "vendor.txt", "opaque.txt")
        self.assertEqual(audit["candidate_status"], "rejected")
        self.assertIsNone(audit["archive"])
        self.assertEqual(
            audit["findings"],
            [
                {"file": "notes.md", "line": 2, "category": "credential_token"},
                {"file": "notes.md", "line": 3, "category": "machine_path"},
                {"file": "vendor.txt", "line": 1, "category": "vendor_material"},
                {"file": "opaque.txt", "line": 1, "category": "binary_control_character"},
            ],
        )
        report = (self.output / "release-audit.json").read_text(encoding="utf-8")
        self.assertNotIn(token, report)
        self.assertNotIn(machine_path, report)
        self.assertEqual([path.name for path in self.output.iterdir()], ["release-audit.json"])

    def test_rejects_traversal_blocked_tree_binary_extension_and_duplicates(self):
        self.write("README.md", b"review\n")
        audit = self.build(
            "../escaped.md", "runs/debug.md", "vendor/instructions.md",
            ".env", "scene.step", "README.md", "readme.md", "missing.txt",
        )
        self.assertEqual(audit["findings"][:5], [
            {"file": None, "line": None, "category": "invalid_allowlist_path"},
        ] * 5)
        self.assertEqual([item["category"] for item in audit["findings"][5:]],
                         ["duplicate_archive_path", "missing_source"])
        self.assertIsNone(audit["archive"])

    def test_rejects_windows_device_names_and_trailing_dot_or_space(self):
        names = ("NUL.txt", "safe/PrN.log.md", "AUX/data.txt", "LPT1.py", "CoM9.md",
                 "folder./file.txt", "folder /file.txt", "trailer.md.", "trailer.md ",
                 "CONIN$.txt", "COM¹.txt")
        self.write("console.txt", b"valid device-name prefix\n")
        audit = self.build("console.txt", *names)
        self.assertEqual(audit["findings"], [
            {"file": None, "line": None, "category": "invalid_allowlist_path"},
        ] * len(names))
        self.assertIsNone(audit["archive"])

    def test_archive_readback_rejects_damage_without_exposing_a_candidate(self):
        self.write("README.md", b"public fixture\n")
        cases = {
            "payload": "archive_member_checksum_mismatch",
            "size": "archive_member_size_mismatch",
            "entry-set": "archive_member_set_mismatch",
            "duplicate": "duplicate_archive_member",
            "symlink": "non_regular_archive_member",
            "embedded-manifest": "embedded_manifest_mismatch",
            "external-manifest": "external_manifest_mismatch",
            "malformed": "archive_io_or_decode_error",
        }
        for case, category in cases.items():
            with self.subTest(case=case):
                self.output = self.folder / case

                def verify_damaged(archive_path, manifest_path, rows, manifest):
                    if case == "external-manifest":
                        manifest_path.write_bytes(b"invalid external manifest")
                    elif case == "malformed":
                        archive_path.write_bytes(b"invalid archive")
                    else:
                        with zipfile.ZipFile(archive_path) as archive:
                            entries = [(entry, archive.read(entry)) for entry in archive.infolist()]
                        with zipfile.ZipFile(archive_path, "w") as archive:
                            for entry, data in entries:
                                if entry.filename == "README.md":
                                    if case == "entry-set":
                                        continue
                                    if case == "payload":
                                        data = b"x" + data[1:]
                                    if case == "size":
                                        data += b"!"
                                    if case == "symlink":
                                        entry.external_attr = (stat.S_IFLNK | 0o777) << 16
                                    if case == "duplicate":
                                        with warnings.catch_warnings():
                                            warnings.filterwarnings("ignore", message="Duplicate name:")
                                            archive.writestr(entry, data)
                                            archive.writestr(entry, data)
                                        continue
                                if entry.filename == "MANIFEST.sha256" and case == "embedded-manifest":
                                    data = b"x" + data[1:]
                                archive.writestr(entry, data)
                    verify_candidate(archive_path, manifest_path, rows, manifest)

                with patch("tools.prepare_release.verify_candidate", side_effect=verify_damaged):
                    audit = self.build("README.md")

                self.assertEqual(audit["archive_verification_status"], "failed")
                self.assertEqual(audit["candidate_status"], "rejected")
                self.assertEqual(audit["findings"], [
                    {"file": "auto-meshing-local-review.zip", "line": None, "category": category},
                ])
                self.assertIsNone(audit["archive"])
                self.assertEqual([path.name for path in self.output.iterdir()], ["release-audit.json"])

    def test_rejects_symlink_file_and_ancestor(self):
        target = self.folder / "outside"
        target.mkdir()
        (target / "data.txt").write_bytes(b"outside root")
        try:
            (self.root / "linked.txt").symlink_to(target / "data.txt")
            (self.root / "linked").symlink_to(target, target_is_directory=True)
        except (NotImplementedError, OSError) as exc:
            self.skipTest(f"Unable to create local test symlinks ({type(exc).__name__})")
        audit = self.build("linked.txt", "linked/data.txt")
        self.assertEqual([item["category"] for item in audit["findings"]],
                         ["link_or_reparse_point", "link_or_reparse_point"])
        self.assertIsNone(audit["archive"])


    @unittest.skipUnless(os.name == "nt", "Windows directory junction test")
    def test_rejects_windows_junction_before_reading_or_creating_output(self):
        import _winapi

        target = self.folder / "outside"
        target.mkdir()
        (target / "data.txt").write_bytes(b"outside root")
        junction = self.root / "linked"
        _winapi.CreateJunction(str(target), str(junction))

        audit = self.build("linked/data.txt")
        self.assertEqual(audit["findings"], [
            {"file": "linked/data.txt", "line": None, "category": "link_or_reparse_point"},
        ])
        self.assertIsNone(audit["archive"])
        with self.assertRaisesRegex(ValueError, "link_or_reparse_point"):
            build_candidate(self.root, junction / "attempt", allowlist=(), generated={})
        self.assertFalse((target / "attempt").exists())

if __name__ == "__main__":
    unittest.main()
