#!/usr/bin/env python3
"""Generate a deterministic, public, closed rectangular-duct STL fixture."""

import argparse
import hashlib
import json
from pathlib import Path


STL_NAME = "duct_40x10x10mm.stl"
CONTRACT_NAME = "duct_40x10x10mm.json"

# Four corners of each face, ordered counterclockwise when viewed from outside.
FACES = (
    ("inlet", (-1, 0, 0), ((0, 0, 0), (0, 0, 10), (0, 10, 10), (0, 10, 0))),
    ("outlet", (1, 0, 0), ((40, 0, 0), (40, 10, 0), (40, 10, 10), (40, 0, 10))),
    ("wall_ymin", (0, -1, 0), ((0, 0, 0), (40, 0, 0), (40, 0, 10), (0, 0, 10))),
    ("wall_ymax", (0, 1, 0), ((0, 10, 0), (0, 10, 10), (40, 10, 10), (40, 10, 0))),
    ("wall_zmin", (0, 0, -1), ((0, 0, 0), (0, 10, 0), (40, 10, 0), (40, 0, 0))),
    ("wall_zmax", (0, 0, 1), ((0, 0, 10), (40, 0, 10), (40, 10, 10), (0, 10, 10))),
)


def stl_bytes():
    """Return ASCII STL with six separately named solids and outward winding."""
    lines = []
    for name, normal, corners in FACES:
        lines.append(f"solid {name}")
        for indices in ((0, 1, 2), (0, 2, 3)):
            lines.append("  facet normal " + " ".join(map(str, normal)))
            lines.append("    outer loop")
            for index in indices:
                lines.append("      vertex " + " ".join(map(str, corners[index])))
            lines.extend(("    endloop", "  endfacet"))
        lines.append(f"endsolid {name}")
    return ("\n".join(lines) + "\n").encode("ascii")


def generate(output_dir):
    """Create both files exclusively; never overwrite pre-existing output."""
    directory = Path(output_dir)
    directory.mkdir(parents=True, exist_ok=True)
    stl_path = directory / STL_NAME
    contract_path = directory / CONTRACT_NAME
    payload = stl_bytes()
    contract = {
        "schema_version": 1,
        "description": "Synthetic public closed rectangular fluid duct",
        "input_file": STL_NAME,
        "input_sha256": hashlib.sha256(payload).hexdigest(),
        "units": {"length": "mm", "area": "mm^2", "volume": "mm^3"},
        "dimensions": {"x": 40, "y": 10, "z": 10},
        "bounds": {"min": [0, 0, 0], "max": [40, 10, 10]},
        "expected_boundary_names": [face[0] for face in FACES],
        "boundary_areas": {
            "inlet": 100, "outlet": 100,
            "wall_ymin": 400, "wall_ymax": 400,
            "wall_zmin": 400, "wall_zmax": 400,
        },
        "total_surface_area": 1800,
        "enclosed_volume": 4000,
        "triangles": 12,
    }
    contract_bytes = (json.dumps(contract, indent=2, ensure_ascii=True) + "\n").encode("ascii")
    created = []
    try:
        # Check both paths up front; exclusive creation also covers races.
        for path in (stl_path, contract_path):
            if path.exists():
                raise FileExistsError(f"Output already exists: {path}")
        for path, content in ((stl_path, payload), (contract_path, contract_bytes)):
            with path.open("xb") as stream:
                created.append(path)
                stream.write(content)
    except (OSError, ValueError):
        for path in reversed(created):
            path.unlink(missing_ok=True)
        raise
    return stl_path, contract_path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", required=True, type=Path, help="Directory for the two new fixture files")
    args = parser.parse_args()
    try:
        paths = generate(args.output_dir)
    except OSError as exc:
        parser.exit(1, f"Error: {exc}\n")
    for path in paths:
        print(path)


if __name__ == "__main__":
    main()
