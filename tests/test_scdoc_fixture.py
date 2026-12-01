import json
import importlib.util
import runpy
import subprocess
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[1]
GENERATOR = ROOT / "auto-meshing" / "scripts" / "generate_scdoc_fixture.py"


class FakeSpaceClaim:
    """Exercise the generated scripts' contracts; this is not CAD evidence."""

    def __init__(self):
        self.bodies = []
        self.groups = []
        self.share_tolerance = None
        owner = self

        class Point:
            @staticmethod
            def Create(x, y, z):
                return types.SimpleNamespace(X=x, Y=y, Z=z)

        class Shape:
            def __init__(self, bounds, volume=None):
                self.bounds = bounds
                self.Volume = volume

            def GetBoundingBox(self, *_args):
                b = self.bounds
                return types.SimpleNamespace(MinCorner=Point.Create(*b[:3]),
                                             MaxCorner=Point.Create(*b[3:]))

        class BlockBody:
            @staticmethod
            def Create(lo, hi, _mode):
                b = [lo.X, lo.Y, lo.Z, hi.X, hi.Y, hi.Z]
                volume = (b[3]-b[0])*(b[4]-b[1])*(b[5]-b[2])
                body = types.SimpleNamespace(Name="", Shape=Shape(b, volume), Faces=[])
                for axis in range(3):
                    for side in (0, 3):
                        face_b = list(b)
                        face_b[axis] = face_b[axis+3] = b[axis+side]
                        face = type("Face", (), {})()
                        face.Shape = Shape(face_b)
                        body.Faces.append(face)
                owner.bodies.append(body)
                return types.SimpleNamespace(Success=True, CreatedBody=body)

        class RenameObject:
            @staticmethod
            def Execute(body, name):
                body.Name = name
                return types.SimpleNamespace(Success=True)

        class ForceShare:
            @staticmethod
            def FindAndFix(options):
                owner.share_tolerance = options.Tolerance
                return types.SimpleNamespace(Success=True)

        class NamedSelection:
            @staticmethod
            def Create(faces, _empty):
                group = types.SimpleNamespace(Name="temp", Members=faces)
                owner.groups.append(group)
                return types.SimpleNamespace(Success=True, CreatedNamedSelection=group)

            @staticmethod
            def Rename(_old, name):
                owner.groups[-1].Name = name
                return types.SimpleNamespace(Success=True)

        class DocumentSave:
            @staticmethod
            def Execute(path):
                Path(path).write_bytes(b"fake-native-model")

        class DocumentOpen:
            @staticmethod
            def Execute(path):
                assert Path(path).exists()
                return types.SimpleNamespace(Success=True)

        class FaceSelection:
            @staticmethod
            def Create(*faces):
                return list(faces)

        class BodySelection:
            Create = staticmethod(lambda body: body)

        class Root:
            GetAllBodies = staticmethod(lambda: owner.bodies)

        self.globals = {
            "Point": Point, "Matrix": types.SimpleNamespace(Identity=None),
            "BlockBody": BlockBody, "ExtrudeType": types.SimpleNamespace(ForceIndependent=1),
            "RenameObject": RenameObject, "BodySelection": BodySelection,
            "ForceShare": ForceShare, "ForceShareOptions": types.SimpleNamespace,
            "NamedSelection": NamedSelection, "FaceSelection": FaceSelection,
            "Selection": types.SimpleNamespace(Empty=lambda: None),
            "WindowHelper": types.SimpleNamespace(GetGroups=lambda: owner.groups),
            "GetRootPart": lambda: Root(), "DocumentSave": DocumentSave,
            "DocumentOpen": DocumentOpen,
        }

    def run(self, script):
        modules = {name: types.ModuleType(name) for name in
                   ("SpaceClaim", "SpaceClaim.Api", "SpaceClaim.Api.V21")}
        with patch.dict(sys.modules, modules):
            runpy.run_path(str(script), init_globals=self.globals)


class FixtureTests(unittest.TestCase):
    def generate(self, directory):
        proc = subprocess.run([sys.executable, str(GENERATOR), "--output-dir", str(directory)],
                              text=True, capture_output=True, check=True)
        return {key: Path(value) for key, value in json.loads(proc.stdout).items()}

    def test_build_reopen_and_corrupt_membership(self):
        with tempfile.TemporaryDirectory() as tmp:
            paths = self.generate(Path(tmp) / "夹具")
            for key in ("build_script", "reopen_script"):
                compile(paths[key].read_text(encoding="utf-8"), str(paths[key]), "exec")
            cad = FakeSpaceClaim()
            cad.run(paths["build_script"])
            self.assertEqual(cad.share_tolerance, 1e-6)
            build = json.loads(paths["build_report"].read_text())
            self.assertEqual(build["status"], "passed")
            self.assertEqual(build["snapshot"]["groups"]["fluid_solid_interface"]["count"], 2)
            self.assertAlmostEqual(build["snapshot"]["bodies"]["fluid"]["volume_mm3"], 4000.0)
            cad.run(paths["reopen_script"])
            self.assertEqual(json.loads(paths["reopen_report"].read_text())["status"], "passed")
            cad.groups[0].Members = []
            with self.assertRaises(RuntimeError):
                cad.run(paths["reopen_script"])
            self.assertEqual(json.loads(paths["reopen_report"].read_text())["status"], "failed")

    def test_nonempty_output_directory_is_preserved(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            sentinel = directory / "keep.txt"
            sentinel.write_text("keep")
            proc = subprocess.run([sys.executable, str(GENERATOR), "--output-dir", str(directory)],
                                  text=True, capture_output=True)
            self.assertNotEqual(proc.returncode, 0)
            self.assertEqual(sentinel.read_text(), "keep")
            self.assertEqual(list(directory.iterdir()), [sentinel])

    def test_generate_function_returns_paths_and_guards_reentry(self):
        spec = importlib.util.spec_from_file_location("scdoc_fixture", GENERATOR)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        with tempfile.TemporaryDirectory() as tmp:
            paths = module.generate(Path(tmp) / "fresh")
            self.assertEqual(set(paths), {"build_script", "reopen_script", "model",
                                          "build_report", "reopen_report"})
            self.assertTrue(all(isinstance(path, Path) for path in paths.values()))
            self.assertTrue(paths["build_script"].is_file())
            with self.assertRaises(ValueError):
                module.generate(Path(tmp) / "fresh")


if __name__ == "__main__":
    unittest.main()
