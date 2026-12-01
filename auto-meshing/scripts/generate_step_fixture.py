#!/usr/bin/env python3
"""Create a public, closed, rectangular duct as an AP203 STEP solid."""

import argparse
import hashlib
import json
import math
from pathlib import Path


STEP_NAME = "duct_40x10x10mm.step"
CONTRACT_NAME = "duct_40x10x10mm.step.json"
FACES = (
    ("inlet", (-1, 0, 0), ((0, 0, 0), (0, 0, 10), (0, 10, 10), (0, 10, 0))),
    ("outlet", (1, 0, 0), ((40, 0, 0), (40, 10, 0), (40, 10, 10), (40, 0, 10))),
    ("wall_ymin", (0, -1, 0), ((0, 0, 0), (40, 0, 0), (40, 0, 10), (0, 0, 10))),
    ("wall_ymax", (0, 1, 0), ((0, 10, 0), (0, 10, 10), (40, 10, 10), (40, 10, 0))),
    ("wall_zmin", (0, 0, -1), ((0, 0, 0), (0, 10, 0), (40, 10, 0), (40, 0, 0))),
    ("wall_zmax", (0, 0, 1), ((0, 0, 10), (40, 0, 10), (40, 10, 10), (0, 10, 10))),
)


class StepBuilder:
    def __init__(self):
        self.entities = []

    def add(self, value):
        self.entities.append(value)
        return f"#{len(self.entities)}"


def numbers(values):
    return ",".join(f"{float(v):.12g}." if float(v).is_integer() else f"{float(v):.12g}" for v in values)


def step_bytes():
    """Build an AP203 faceted-by-planes, analytic, manifold BRep solid."""
    b = StepBuilder()
    app = b.add("APPLICATION_CONTEXT('configuration controlled 3d designs of mechanical parts and assemblies')")
    b.add(f"APPLICATION_PROTOCOL_DEFINITION('international standard','config_control_design',1994,{app})")
    prodctx = b.add(f"PRODUCT_CONTEXT('',{app},'mechanical')")
    product = b.add(f"PRODUCT('synthetic_duct','synthetic_duct','',({prodctx}))")
    form = b.add(f"PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE('','',{product},.NOT_KNOWN.)")
    defctx = b.add(f"PRODUCT_DEFINITION_CONTEXT('part definition',{app},'design')")
    definition = b.add(f"PRODUCT_DEFINITION('design','',{form},{defctx})")
    shape = b.add(f"PRODUCT_DEFINITION_SHAPE('','',{definition})")
    length = b.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))")
    angle = b.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))")
    solid_angle = b.add("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())")
    uncertainty = b.add(f"UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-7),{length},'distance_accuracy_value','')")
    context = b.add(f"(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT(({uncertainty}))GLOBAL_UNIT_ASSIGNED_CONTEXT(({length},{angle},{solid_angle}))REPRESENTATION_CONTEXT('',''))")
    points, vertices, edges = {}, {}, {}

    def vertex(coords):
        if coords not in vertices:
            points[coords] = b.add(f"CARTESIAN_POINT('',({numbers(coords)}))")
            vertices[coords] = b.add(f"VERTEX_POINT('',{points[coords]})")
        return vertices[coords]

    def direction(values):
        return b.add(f"DIRECTION('',({numbers(values)}))")

    def oriented_edge(a, c):
        key = tuple(sorted((a, c)))
        if key not in edges:
            start, end = key
            va, vc = vertex(start), vertex(end)
            delta = tuple(end[i] - start[i] for i in range(3))
            magnitude = math.sqrt(sum(x*x for x in delta))
            vec = b.add(f"VECTOR('',{direction(tuple(x/magnitude for x in delta))},{magnitude:.12g}.)")
            line = b.add(f"LINE('',{points[start]},{vec})")
            edges[key] = b.add(f"EDGE_CURVE('',{va},{vc},{line},.T.)")
        sense = '.T.' if (a, c) == key else '.F.'
        return b.add(f"ORIENTED_EDGE('',*,*,{edges[key]},{sense})")

    face_ids = []
    for name, normal, corners in FACES:
        loop = b.add(f"EDGE_LOOP('',({','.join(oriented_edge(corners[i], corners[(i+1)%4]) for i in range(4))}))")
        bound = b.add(f"FACE_OUTER_BOUND('',{loop},.T.)")
        delta = tuple(corners[1][i] - corners[0][i] for i in range(3))
        magnitude = math.sqrt(sum(x*x for x in delta))
        axis = b.add(f"AXIS2_PLACEMENT_3D('',{points[corners[0]]},{direction(normal)},{direction(tuple(x/magnitude for x in delta))})")
        plane = b.add(f"PLANE('',{axis})")
        face_ids.append(b.add(f"ADVANCED_FACE('{name}',({bound}),{plane},.T.)"))
    shell = b.add(f"CLOSED_SHELL('',({','.join(face_ids)}))")
    solid = b.add(f"MANIFOLD_SOLID_BREP('synthetic_duct',{shell})")
    representation = b.add(f"ADVANCED_BREP_SHAPE_REPRESENTATION('',({solid}),{context})")
    b.add(f"SHAPE_DEFINITION_REPRESENTATION({shape},{representation})")
    header = ("ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('Synthetic public rectangular duct'),'2;1');\n"
              "FILE_NAME('duct_40x10x10mm.step','2000-01-01T00:00:00',(''),(''),'','','');\n"
              "FILE_SCHEMA(('CONFIG_CONTROL_DESIGN'));\nENDSEC;\nDATA;\n")
    body = "".join(f"#{i}={entity};\n" for i, entity in enumerate(b.entities, 1))
    return (header + body + "ENDSEC;\nEND-ISO-10303-21;\n").encode("ascii")


def generate(output_dir):
    directory = Path(output_dir)
    directory.mkdir(parents=True, exist_ok=True)
    step_path, contract_path = directory / STEP_NAME, directory / CONTRACT_NAME
    payload = step_bytes()
    contract = {
        "schema_version": 1, "description": "Synthetic public rectangular fluid duct STEP solid",
        "input_file": STEP_NAME, "input_sha256": hashlib.sha256(payload).hexdigest(),
        "units": {"length": "mm", "area": "mm^2", "volume": "mm^3"},
        "dimensions": {"x": 40, "y": 10, "z": 10},
        "bounds": {"min": [0, 0, 0], "max": [40, 10, 10]},
        "expected_boundary_names": [face[0] for face in FACES],
        "boundary_areas": {"inlet": 100, "outlet": 100, "wall_ymin": 400,
                           "wall_ymax": 400, "wall_zmin": 400, "wall_zmax": 400},
        "total_surface_area": 1800, "enclosed_volume": 4000,
        "name_transfer": "ADVANCED_FACE labels; preservation on import is unverified",
    }
    contract_bytes = (json.dumps(contract, indent=2) + "\n").encode("ascii")
    created = []
    try:
        for path in (step_path, contract_path):
            if path.exists():
                raise FileExistsError(f"Output already exists: {path}")
        for path, content in ((step_path, payload), (contract_path, contract_bytes)):
            with path.open("xb") as stream:
                created.append(path)
                stream.write(content)
    except (OSError, ValueError):
        for path in reversed(created):
            path.unlink(missing_ok=True)
        raise
    return step_path, contract_path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args()
    try:
        paths = generate(args.output_dir)
    except OSError as exc:
        parser.exit(1, f"Error: {exc}\n")
    for path in paths:
        print(path)


if __name__ == "__main__":
    main()
