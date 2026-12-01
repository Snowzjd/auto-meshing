#!/usr/bin/env python3
"""Emit independent SpaceClaim V21 builder and reopen-audit scripts.

This creates scripts only. Run each in a fresh SpaceClaim session and separately
test the resulting file in the target meshing application.
"""
import argparse
import json
from pathlib import Path


COMMON = r'''# SpaceClaim V21 / IronPython 2.7
import json
import os
import traceback
from SpaceClaim.Api.V21 import *

MODEL = __MODEL__
REPORT = __REPORT__
EXPECTED = {
    "fluid": (0, 0, 0, 40, 10, 10),
    "solid": (0, -2, 0, 40, 0, 10),
}
FACES = {
    "inlet": [("fluid", 0, 0)],
    "outlet": [("fluid", 0, 40)],
    "fluid_ymax": [("fluid", 1, 10)],
    "fluid_zmin": [("fluid", 2, 0)],
    "fluid_zmax": [("fluid", 2, 10)],
    "solid_xmin": [("solid", 0, 0)],
    "solid_xmax": [("solid", 0, 40)],
    "solid_ymin": [("solid", 1, -2)],
    "solid_zmin": [("solid", 2, 0)],
    "solid_zmax": [("solid", 2, 10)],
    "fluid_solid_interface": [("fluid", 1, 0), ("solid", 1, 0)],
}

def bbox(shape):
    try:
        box = shape.GetBoundingBox(Matrix.Identity, True)
    except TypeError:
        box = shape.GetBoundingBox(Matrix.Identity)
    return [float(v) * 1000.0 for p in (box.MinCorner, box.MaxCorner)
            for v in (p.X, p.Y, p.Z)]

def close(a, b):
    return abs(float(a) - float(b)) <= 0.0001

def bodies_by_box():
    bodies = list(GetRootPart().GetAllBodies())
    if len(bodies) != 2:
        raise ValueError("Expected exactly two bodies, got %d" % len(bodies))
    found = {}
    for name, target in EXPECTED.items():
        matches = [b for b in bodies if all(close(a, e) for a, e in zip(bbox(b.Shape), target))]
        if len(matches) != 1:
            raise ValueError("Body bounding box is ambiguous for " + name)
        body = matches[0]
        volume = float(body.Shape.Volume) * 1e9
        expected_volume = 4000.0 if name == "fluid" else 800.0
        if abs(volume - expected_volume) > 0.001:
            raise ValueError("Incorrect volume for " + name)
        if len(list(body.Faces)) != 6:
            raise ValueError("Expected six faces for " + name)
        found[name] = body
    return found

def find_face(body, axis, coordinate):
    found = []
    for face in body.Faces:
        b = bbox(face.Shape)
        if close(b[axis], coordinate) and close(b[axis+3], coordinate):
            found.append(face)
    if len(found) != 1:
        raise ValueError("Expected unique face at axis %s coordinate %s, got %d" % (axis, coordinate, len(found)))
    return found[0]

def selected_faces(bodies, name):
    return [find_face(bodies[body], axis, coord) for body, axis, coord in FACES[name]]

def snapshot():
    bodies = bodies_by_box()
    for name, body in bodies.items():
        if body.Name != name:
            raise ValueError("Incorrect body name: " + str(body.Name))
    groups = list(WindowHelper.GetGroups())
    groups_by_name = dict((g.Name, g) for g in groups)
    if len(groups) != 11 or set(groups_by_name) != set(FACES):
        raise ValueError("Expected exactly the eleven specified face groups")
    details = {}
    for name in sorted(FACES):
        members = list(groups_by_name[name].Members)
        expected = selected_faces(bodies, name)
        if len(members) != len(expected) or set(members) != set(expected):
            raise ValueError("Incorrect face membership for " + name)
        details[name] = {"count": len(members), "face_bbox_mm": [bbox(f.Shape) for f in members]}
    return {"bodies": {name: {"bbox_mm": bbox(body.Shape),
                        "volume_mm3": float(body.Shape.Volume)*1e9,
                        "face_count": len(list(body.Faces))}
                       for name, body in bodies.items()}, "groups": details}

def write_report(report):
    with open(REPORT, "w") as stream:
        json.dump(report, stream, indent=2, sort_keys=True)

def run(action, phase):
    report = {"phase": phase, "status": "failed", "model": MODEL,
              "force_share_tolerance_m": 1e-6,
              "mesh_conformity": "not_tested"}
    try:
        report["snapshot"] = action()
        report["status"] = "passed"
    except Exception:
        report["error"] = traceback.format_exc()
    write_report(report)
    if report["status"] != "passed":
        raise RuntimeError(report["error"])
'''

BUILD = r'''
def build():
    if list(GetRootPart().GetAllBodies()) or list(WindowHelper.GetGroups()):
        raise ValueError("Builder requires a fresh empty document")
    if os.path.exists(MODEL):
        raise ValueError("Refusing to overwrite native model")
    for name in ("fluid", "solid"):
        b = EXPECTED[name]
        result = BlockBody.Create(Point.Create(b[0]/1000.0,b[1]/1000.0,b[2]/1000.0),
                                  Point.Create(b[3]/1000.0,b[4]/1000.0,b[5]/1000.0),
                                  ExtrudeType.ForceIndependent)
        if not result.Success or result.CreatedBody is None:
            raise RuntimeError("Block creation failed for " + name)
    bodies = bodies_by_box()
    for name, body in bodies.items():
        result = RenameObject.Execute(BodySelection.Create(body), name)
        if not result.Success:
            raise RuntimeError("Body rename failed for " + name)
    options = ForceShareOptions()
    options.Tolerance = 1e-6  # metres = 0.001 mm
    share = ForceShare.FindAndFix(options)
    if not share.Success:
        raise RuntimeError("ForceShare reported failure")
    # ForceShare is topology-changing: all later selections are rebuilt.
    bodies = bodies_by_box()
    for name in sorted(FACES):
        faces = selected_faces(bodies, name)
        result = NamedSelection.Create(FaceSelection.Create(*faces), Selection.Empty())
        if not result.Success or result.CreatedNamedSelection is None:
            raise RuntimeError("Group creation failed for " + name)
        renamed = NamedSelection.Rename(result.CreatedNamedSelection.Name, name)
        if not renamed.Success:
            raise RuntimeError("Group rename failed for " + name)
    result = snapshot()
    DocumentSave.Execute(MODEL)
    if not os.path.isfile(MODEL) or os.path.getsize(MODEL) == 0:
        raise RuntimeError("Native model was not saved")
    return result

run(build, "build")
'''

REOPEN = r'''
def reopen():
    if not os.path.isfile(MODEL):
        raise ValueError("Native model does not exist")
    opened = DocumentOpen.Execute(MODEL)
    if opened is not None and not opened.Success:
        raise RuntimeError("Native document open failed")
    return snapshot()

run(reopen, "independent_reopen")
'''


def generate(output_dir):
    """Generate scripts in an empty output directory and return their paths."""
    output = Path(output_dir).resolve()
    output.mkdir(parents=True, exist_ok=True)
    if any(output.iterdir()):
        raise ValueError("output directory must be empty")
    model = output / "fluid_plate.scdoc"
    paths = {"build_script": output / "build.py", "reopen_script": output / "reopen.py",
             "model": model, "build_report": output / "build-report.json",
             "reopen_report": output / "reopen-report.json"}
    for phase, body in (("build", BUILD), ("reopen", REOPEN)):
        common = COMMON.replace("__MODEL__", "u" + json.dumps(model.as_posix(), ensure_ascii=True))
        common = common.replace("__REPORT__", "u" + json.dumps(paths[phase + "_report"].as_posix(), ensure_ascii=True))
        paths[phase + "_script"].write_text(common + body, encoding="utf-8")
    return paths


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args(argv)
    try:
        paths = generate(args.output_dir)
    except ValueError as exc:
        parser.error(str(exc))
    print(json.dumps({key: str(value) for key, value in paths.items()}, indent=2))


if __name__ == "__main__":
    main()
