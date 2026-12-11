"""Portable snappyHexMesh case generation and native execution."""

from collections import Counter
from hashlib import sha256
from itertools import product
import json
from math import ceil, isfinite, prod, sqrt
from pathlib import Path
import re
import shutil
import stat
import struct
import subprocess
from time import monotonic

from am14_openfoam_inspector import inspect_openfoam_case


_REQUIRED_TOOLS = ("blockMesh", "snappyHexMesh", "checkMesh")
_OPTIONAL_TOOLS = ("surfaceFeatureExtract", "foamMeshToFluent")
_SYSTEM = (
    "system/controlDict", "system/fvSchemes", "system/fvSolution",
    "system/blockMeshDict", "system/surfaceFeatureExtractDict", "system/snappyHexMeshDict",
)
_STL = "constant/triSurface/geometry.stl"
_MANIFEST = "case-manifest.json"
_SUMS = "SHA256SUMS"
_PAYLOAD = {*_SYSTEM, _STL, "Allrun.sh"}
_NAME = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")
_NUMBER = r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?"
_TRIPLE = rf"({_NUMBER})\s+({_NUMBER})\s+({_NUMBER})"
_FACET = re.compile(
    rf"facet\s+normal\s+{_TRIPLE}\s+outer\s+loop\s+vertex\s+{_TRIPLE}"
    rf"\s+vertex\s+{_TRIPLE}\s+vertex\s+{_TRIPLE}\s+endloop\s+endfacet\s*",
    re.IGNORECASE,
)
_BASE_BOUNDS_M = ((0.0, 0.0, 0.0), (0.04, 0.01, 0.01))


def _tool_paths():
    return {name: shutil.which(name) for name in (*_REQUIRED_TOOLS, *_OPTIONAL_TOOLS)}


def _availability(paths):
    missing = [name for name in _REQUIRED_TOOLS if not paths[name]]
    return {
        "available": not missing,
        "tools": {name: path is not None for name, path in paths.items()},
        "reason": f"Missing OpenFOAM commands on PATH: {', '.join(missing)}" if missing else "Required commands found on PATH",
    }


def detect_openfoam():
    """Probe executable availability without running native commands."""
    return _availability(_tool_paths())


def _sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _vector(values):
    return " ".join(format(value, ".17g") for value in values)


def _box_vertices(low, high):
    x0, y0, z0 = low
    x1, y1, z1 = high
    return (
        (x0, y0, z0), (x1, y0, z0), (x1, y1, z0), (x0, y1, z0),
        (x0, y0, z1), (x1, y0, z1), (x1, y1, z1), (x0, y1, z1),
    )


def _base_facets():
    vertices = _box_vertices(*_BASE_BOUNDS_M)
    faces = (
        ("inlet", (0, 4, 7, 3)), ("outlet", (1, 2, 6, 5)),
        ("walls", (0, 1, 5, 4)), ("walls", (3, 7, 6, 2)),
        ("walls", (0, 3, 2, 1)), ("walls", (4, 5, 6, 7)),
    )
    patches = {"inlet": [], "outlet": [], "walls": []}
    for name, (a, b, c, d) in faces:
        patches[name].extend(((vertices[a], vertices[b], vertices[c]), (vertices[a], vertices[c], vertices[d])))
    return patches


def _render_stl(patches):
    lines = []
    for name, facets in patches.items():
        lines.append(f"solid {name}")
        for a, b, c in facets:
            normal = _cross(_sub(b, a), _sub(c, a))
            length = sqrt(_dot(normal, normal))
            lines.extend((
                f"  facet normal {_vector(x / length for x in normal)}",
                "    outer loop", *(f"      vertex {_vector(vertex)}" for vertex in (a, b, c)),
                "    endloop", "  endfacet",
            ))
        lines.append(f"endsolid {name}")
    return ("\n".join(lines) + "\n").encode("ascii")


def _ascii_stl(data):
    lines = iter(data.decode("ascii").splitlines())
    patches = {}
    for line in lines:
        if not line.strip():
            continue
        header = line.split()
        if len(header) not in {1, 2} or header[0].lower() != "solid":
            raise ValueError("Expected an ASCII STL solid header")
        name = header[1] if len(header) == 2 else "walls"
        if not _NAME.fullmatch(name) or name in patches:
            raise ValueError("STL solid names must be unique OpenFOAM words")
        body = []
        for line in lines:
            if line.strip().lower().split()[:1] == ["endsolid"]:
                footer = line.split()
                if len(footer) > 2 or (len(footer) == 2 and footer[1] != name):
                    raise ValueError("STL solid declarations do not match")
                break
            body.append(line)
        else:
            raise ValueError("Unterminated STL solid")
        content = "\n".join(body).strip()
        facets = []
        offset = 0
        while offset < len(content):
            match = _FACET.match(content, offset)
            if match is None:
                raise ValueError("Malformed ASCII STL facet")
            values = tuple(map(float, match.groups()))
            if not all(map(isfinite, values)):
                raise ValueError("Nonfinite ASCII STL values")
            facets.append((values[3:6], values[6:9], values[9:12]))
            offset = match.end()
        if not facets:
            raise ValueError("Empty STL solid")
        patches[name] = facets
    if not patches:
        raise ValueError("STL contains no solids")
    return patches


def _read_stl(path):
    if path.suffix.lower() != ".stl":
        raise ValueError("Expected an STL file")
    data = path.read_bytes()
    if len(data) >= 84:
        count = struct.unpack_from("<I", data, 80)[0]
        if count and len(data) == 84 + count * 50:
            facets = []
            for entry in struct.iter_unpack("<12fH", data[84:]):
                if not all(map(isfinite, entry[:12])):
                    raise ValueError("Nonfinite binary STL values")
                facets.append((entry[3:6], entry[6:9], entry[9:12]))
            return {"walls": facets}, None, "binary_stl"
    try:
        patches = _ascii_stl(data)
    except UnicodeDecodeError as exc:
        raise ValueError("Invalid STL file") from exc
    # Copy validated ASCII data exactly when it contains no extra labels or controls.
    if not all(byte in (9, 10, 13) or 32 <= byte <= 126 for byte in data):
        raise ValueError("Unsafe control character in ASCII STL")
    return patches, data, "ascii_stl"


def _step_facets(path, base_size):
    if path.suffix.lower() not in {".step", ".stp"} or not path.is_file():
        raise ValueError("Expected an existing STEP file")
    try:
        import gmsh
    except (ImportError, OSError) as exc:
        raise ValueError("STEP export requires a working Gmsh Python module") from exc
    if gmsh.isInitialized():
        raise ValueError("STEP export requires an independent Gmsh session")
    gmsh.initialize([], readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setString("Geometry.OCCTargetUnit", "MM")
        gmsh.model.occ.importShapes(str(path), highestDimOnly=True, format="step")
        gmsh.model.occ.synchronize()
        volumes = gmsh.model.getEntities(3)
        if len(volumes) != 1:
            raise ValueError("STEP must contain one closed fluid volume")
        lo_x, lo_y, lo_z, hi_x, hi_y, hi_z = gmsh.model.getBoundingBox(*volumes[0])
        span = max(hi_x - lo_x, hi_y - lo_y, hi_z - lo_z)
        gmsh.option.setNumber("Mesh.MeshSizeMax", min(base_size * 500.0, span / 10.0))
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 20)
        gmsh.model.mesh.generate(2)
        tags, coordinates, _ = gmsh.model.mesh.getNodes()
        nodes = {int(tag): tuple(float(coordinates[3 * index + axis]) * 0.001 for axis in range(3))
                 for index, tag in enumerate(tags)}
        facets = []
        # Gmsh already orients the surface mesh against the volume boundary.
        for dim, face in gmsh.model.getBoundary(volumes, oriented=False):
            types, _, connectivity = gmsh.model.mesh.getElements(dim, face)
            for element_type, entries in zip(types, connectivity):
                if int(element_type) != 2:
                    raise ValueError("Expected first-order Gmsh surface triangles")
                for start in range(0, len(entries), 3):
                    a, b, c = (nodes[int(tag)] for tag in entries[start:start + 3])
                    facets.append((a, b, c))
        return {"walls": facets}
    finally:
        gmsh.finalize()


def _geometry(patches):
    facets = [facet for triangles in patches.values() for facet in triangles]
    if not facets or len(facets) > 250_000:
        raise ValueError("Geometry must contain between 1 and 250,000 triangles")
    vertices = {v for facet in facets for v in facet}
    if not all(isfinite(value) for v in vertices for value in v):
        raise ValueError("Nonfinite STL coordinates")
    low = tuple(min(v[axis] for v in vertices) for axis in range(3))
    high = tuple(max(v[axis] for v in vertices) for axis in range(3))
    spans = _sub(high, low)
    if any(span <= 0.0 for span in spans):
        raise ValueError("Geometry must enclose a three-dimensional volume")
    face_normals = [_cross(_sub(b, a), _sub(c, a)) for a, b, c in facets]
    if any(not isfinite(_dot(normal, normal)) or _dot(normal, normal) <= 0 for normal in face_normals):
        raise ValueError("STL contains a degenerate triangle")
    edges = Counter((a, b) for triangle in facets for a, b in zip(triangle, (*triangle[1:], triangle[0])))
    if any(n != 1 or edges[b, a] != 1 for (a, b), n in edges.items()):
        raise ValueError("STL must be watertight with consistently oriented facets")
    six_volume = sum(_dot(_sub(a, low), _cross(_sub(b, low), _sub(c, low))) for a, b, c in facets)
    if not isfinite(six_volume) or six_volume == 0:
        raise ValueError("STL has zero or invalid enclosed volume")
    return low, high, facets, six_volume < 0.0


def _ray_hit(point, direction, triangle, tolerance):
    a, b, c = triangle
    side1, side2 = _sub(b, a), _sub(c, a)
    cross = _cross(direction, side2)
    det = _dot(side1, cross)
    if abs(det) <= tolerance * tolerance:
        return None
    offset = _sub(point, a)
    u = _dot(offset, cross) / det
    side = _cross(offset, side1)
    v = _dot(direction, side) / det
    distance = _dot(side2, side) / det
    if min(u, v) >= -1e-12 and u + v <= 1.0 + 1e-12 and distance > tolerance:
        return distance
    return None


def _inside(point, facets, tolerance):
    votes = 0
    for direction in ((1.0, 0.321, 0.773), (0.287, 1.0, 0.517), (0.422, 0.733, 1.0)):
        hits = sorted(distance for triangle in facets
                      if (distance := _ray_hit(point, direction, triangle, tolerance)) is not None)
        crossings = sum(index == 0 or distance - hits[index - 1] > tolerance
                        for index, distance in enumerate(hits))
        votes += crossings % 2
    return votes >= 2


def _location(low, high, facets, grid_low, grid_high, counts):
    span = _sub(high, low)
    tolerance = max(span) * 1e-10
    fractions = (0.4631, 0.2917, 0.7093, 0.1637, 0.8419)
    for ratios in product(fractions, repeat=3):
        point = tuple(a + ratio * delta for a, ratio, delta in zip(low, ratios, span))
        offsets = [(x - a) * n / (b - a) for x, a, b, n in zip(point, grid_low, grid_high, counts)]
        if all(abs(offset - round(offset)) > 1e-6 for offset in offsets) and _inside(point, facets, tolerance):
            return point
    raise ValueError("Could not establish an interior locationInMesh for this geometry")


def _header(name):
    return f"FoamFile\n{{\n    version 2.0;\n    format ascii;\n    class dictionary;\n    object {name};\n}}\n\n"


def _block(low, high, counts):
    vertices = "\n".join(f"    ({_vector(point)})" for point in _box_vertices(low, high))
    return f"""convertToMeters 1;
vertices
(
{vertices}
);
blocks
(
    hex (0 1 2 3 4 5 6 7) ({_vector(counts)}) simpleGrading (1 1 1)
);
edges ();
boundary
(
    background
    {{
        type patch;
        faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7));
    }}
);
mergePatchPairs ();
"""


def _snappy(patches, location, n_layers, first, growth, *, aligned_base):
    geometry_regions = "\n".join(f"            {name} {{ name {name}; }}" for name in patches)
    refinement_regions = "\n".join(
        f"                {name} {{ level (1 1); patchInfo {{ type {kind}; }} }}" for name, kind in patches.items()
    )
    layers = "\n".join(f'        "{name}|geometry_{name}" {{ nSurfaceLayers {n_layers}; }}'
                       for name, kind in patches.items() if kind == "wall")
    # Refine the whole BASE duct uniformly. Interior level transitions near
    # an otherwise planar wall can produce concave cells after layer growth.
    interior = "geometry { mode inside; levels ((1e15 1)); }" if aligned_base else ""
    smooth_patch = 0 if aligned_base else 5
    layer_feature_angle = 110 if aligned_base else 60
    # Keep the planar duct normals and layer thickness local at creases.
    # Decouple face merge from featureAngle to retain the 90-degree corners.
    crease_controls = "mergePatchFacesAngle 10;\n    layerTerminationAngle 110;" if aligned_base else ""
    surface_normal_smoothing = 0 if aligned_base else 1
    thickness_smoothing = 0 if aligned_base else 10
    thickness_to_medial = 0.9 if aligned_base else 0.3
    medial_angle = 105 if aligned_base else 90
    return f"""castellatedMesh true;
snap true;
addLayers true;
singleRegionName false;
geometry
{{
    geometry.stl
    {{
        type triSurfaceMesh;
        name geometry;
        regions
        {{
{geometry_regions}
        }}
    }}
}}
castellatedMeshControls
{{
    maxLocalCells 1000000;
    maxGlobalCells 1000000;
    minRefinementCells 0;
    maxLoadUnbalance 0.10;
    nCellsBetweenLevels 2;
    features ();
    refinementSurfaces
    {{
        geometry
        {{
            level (1 1);
            regions
            {{
{refinement_regions}
            }}
        }}
    }}
    resolveFeatureAngle 30;
    refinementRegions {{ {interior} }}
    locationInMesh ({_vector(location)});
    allowFreeStandingZoneFaces true;
}}
snapControls
{{
    nSmoothPatch {smooth_patch};
    tolerance 2.0;
    nSolveIter 30;
    nRelaxIter 5;
    nFeatureSnapIter 10;
    implicitFeatureSnap true;
    explicitFeatureSnap false;
    multiRegionFeatureSnap false;
}}
addLayersControls
{{
    relativeSizes false;
    layers
    {{
{layers}
    }}
    firstLayerThickness {first!r};
    expansionRatio {growth!r};
    minThickness {first * 0.25!r};
    nGrow 0;
    featureAngle {layer_feature_angle};
    {crease_controls}
    nRelaxIter 5;
    nSmoothSurfaceNormals {surface_normal_smoothing};
    nSmoothNormals 3;
    nSmoothThickness {thickness_smoothing};
    maxFaceThicknessRatio 0.5;
    maxThicknessToMedialRatio {thickness_to_medial};
    minMedialAxisAngle {medial_angle};
    minMedianAxisAngle {medial_angle};
    nBufferCellsNoExtrude 0;
    nLayerIter 60;
}}
meshQualityControls
{{
    maxNonOrtho 65;
    maxBoundarySkewness 4;
    maxInternalSkewness 4;
    maxConcave 80;
    minVol 1e-16;
    minTetQuality 1e-15;
    minArea -1;
    minTwist 0.02;
    minDeterminant 0.001;
    minFaceWeight 0.05;
    minVolRatio 0.01;
    minTriangleTwist -1;
    nSmoothScale 4;
    errorReduction 0.75;
}}
mergeTolerance 1e-6;
"""


_CONTROL = """application snappyHexMesh;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime 1;
deltaT 1;
writeControl timeStep;
writeInterval 1;
purgeWrite 0;
writeFormat ascii;
writePrecision 12;
writeCompression off;
timeFormat general;
timePrecision 6;
runTimeModifiable false;
"""

_SCHEMES = """ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
"""

_FEATURES = """geometry.stl
{
    extractionMethod extractFromSurface;
    extractFromSurfaceCoeffs { includedAngle 150; }
    writeObj no;
}
"""

_ALLRUN = """#!/bin/sh
set -eu
cd -- "$(dirname "$0")"
blockMesh > blockMesh.log 2>&1
if feature_tool=$(command -v surfaceFeatureExtract); then
    "$feature_tool" > surfaceFeatureExtract.log 2>&1
fi
snappyHexMesh -overwrite > snappyHexMesh.log 2>&1
checkMesh -allGeometry -allTopology -constant > checkMesh.log 2>&1
"""


def _template_files(patches, low, high, counts, location, n_layers, first, growth, *, aligned_base):
    bodies = {
        "controlDict": _CONTROL, "fvSchemes": _SCHEMES, "fvSolution": "solvers {}\n",
        "blockMeshDict": _block(low, high, counts), "surfaceFeatureExtractDict": _FEATURES,
        "snappyHexMeshDict": _snappy(patches, location, n_layers, first, growth, aligned_base=aligned_base),
    }
    files = {f"system/{name}": (_header(name) + body).encode("ascii") for name, body in bodies.items()}
    files["Allrun.sh"] = _ALLRUN.encode("ascii")
    return files


def _sha(data):
    return sha256(data).hexdigest()


def _write(path, data):
    with path.open("xb") as stream:
        stream.write(data)


def _json_bytes(value):
    return (json.dumps(value, indent=2, allow_nan=False) + "\n").encode("utf-8")


def build_openfoam_case(output_dir, *, preset="BASE", step_path=None, stl_path=None, n_layers=3,
                        first_layer_m=1e-4, expansion_ratio=1.2, base_cell_size_m=0.002):
    """Build a hash-bound, relocatable SI mesh recipe for one closed flow volume."""
    if preset != "BASE" or (step_path is not None and stl_path is not None):
        raise ValueError("Choose BASE or one external STEP or STL")
    positive = (first_layer_m, expansion_ratio, base_cell_size_m)
    if (type(n_layers) is not int or not 1 <= n_layers <= 30
            or any(type(x) not in (float, int) or not isfinite(x) or x <= 0 for x in positive)
            or not 1 <= expansion_ratio <= 3):
        raise ValueError("Invalid layer count, layer thickness, expansion ratio or base cell size")
    output = Path(output_dir)
    if output.exists() or output.is_symlink():
        raise FileExistsError("OpenFOAM output directory already exists")
    copied = None
    if step_path is not None:
        regions = _step_facets(Path(step_path), base_cell_size_m)
        origin = "step"
    elif stl_path is not None:
        regions, copied, origin = _read_stl(Path(stl_path))
    else:
        regions = _base_facets()
        origin = "BASE"
    low, high, facets, reverse = _geometry(regions)
    if reverse:
        regions = {name: [(a, c, b) for a, b, c in triangles] for name, triangles in regions.items()}
        copied = None
    surface = copied if copied is not None else _render_stl(regions)
    pad = base_cell_size_m
    spans = tuple(extent / pad + 2 for extent in _sub(high, low))
    if any(not isfinite(span) or span > 100_000 for span in spans):
        raise ValueError("Background spacing implies an invalid block size")
    counts = tuple(max(5, ceil(span)) for span in spans)
    aligned_base = origin == "BASE"
    if aligned_base:
        # Place each duct plane close to a grid plane without coinciding
        # with it. The small offset keeps the STL intersections well defined.
        pitch = tuple(extent / (count - 2) for extent, count in zip(_sub(high, low), counts))
        grid_low = tuple(x - 1.03 * dx for x, dx in zip(low, pitch))
        grid_high = tuple(x + 0.97 * dx for x, dx in zip(high, pitch))
    else:
        grid_low = tuple(x - 0.83 * pad for x in low)
        grid_high = tuple(x + 1.17 * pad for x in high)
    if prod(counts) > 250_000:
        raise ValueError("Background grid exceeds the 250,000 cell export limit")
    location = _location(low, high, facets, grid_low, grid_high, counts)
    if "background" in regions:
        raise ValueError("The background patch name is reserved")
    patches = {name: "patch" if name.lower() in {"inlet", "outlet"} else "wall" for name in regions}
    files = _template_files(patches, grid_low, grid_high, counts, location, n_layers, first_layer_m,
                            expansion_ratio, aligned_base=aligned_base)
    files[_STL] = surface
    manifest = {
        "schema": "am14-openfoam-case/v1",
        "cell_family": "snappy_hex_dominant",
        "geometry_source": origin,
        "unit": "m",
        "bounds_m": {"min": low, "max": high},
        "background_bounds_m": {"min": grid_low, "max": grid_high},
        "background_cells": counts,
        "base_cell_size_m": base_cell_size_m,
        "location_in_mesh_m": location,
        "patches": patches,
        "surface_triangles": len(facets),
        "feature_snapping": {"mode": "implicit", "optional_extraction": "diagnostic_only"},
        "layers": {"n_layers": n_layers, "first_layer_m": first_layer_m, "expansion_ratio": expansion_ratio},
        "files": {name: _sha(data) for name, data in sorted(files.items())},
    }
    files[_MANIFEST] = _json_bytes(manifest)
    checksums = "".join(f"{_sha(data)}  {name}\n" for name, data in sorted(files.items()))
    files[_SUMS] = checksums.encode("ascii")
    output.mkdir(parents=True, exist_ok=False)
    for name, data in files.items():
        path = output / name
        path.parent.mkdir(parents=True, exist_ok=True)
        _write(path, data)
    (output / "Allrun.sh").chmod(0o755)
    return verify_openfoam_case(output)["manifest"]


def _regular(path, directory=False):
    info = path.lstat()
    expected = stat.S_ISDIR if directory else stat.S_ISREG
    if not expected(info.st_mode) or getattr(info, "st_file_attributes", 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT:
        raise ValueError("Expected a regular OpenFOAM case path without redirection")


def _verify(case_dir):
    _regular(case_dir, directory=True)
    for name in ("system", "constant", "constant/triSurface"):
        _regular(case_dir / name, directory=True)
    for name in _PAYLOAD | {_MANIFEST, _SUMS}:
        _regular(case_dir / name)
    sums = {}
    for line in (case_dir / _SUMS).read_bytes().decode("ascii").splitlines(keepends=True):
        match = re.fullmatch(r"([a-f0-9]{64})  ([A-Za-z0-9_.-]+(?:/[A-Za-z0-9_.-]+)*)\n", line)
        if match is None or match[2] not in _PAYLOAD | {_MANIFEST} or match[2] in sums:
            raise ValueError("Invalid OpenFOAM SHA256SUMS inventory")
        sums[match[2]] = match[1]
    if set(sums) != _PAYLOAD | {_MANIFEST}:
        raise ValueError("Incomplete OpenFOAM SHA256SUMS inventory")
    files = {name: (case_dir / name).read_bytes() for name in sums}
    if any(_sha(data) != sums[name] for name, data in files.items()):
        raise ValueError("OpenFOAM SHA-256 mismatch")
    for name, data in files.items():
        text = data.decode("ascii")
        if re.search(r"(?<![\w/])[A-Za-z]\x3a[\\/]|\x5c\x5c|(?<![\w/:])/(?!bin/sh\b)[\w.-]", text):
            raise ValueError(f"Absolute path in OpenFOAM package: {name}")
        if any(ord(char) < 32 and char not in "\r\n\t" for char in text):
            raise ValueError(f"Unexpected control character in OpenFOAM package: {name}")
    manifest = json.loads(files[_MANIFEST])
    if (manifest.get("schema") != "am14-openfoam-case/v1"
            or manifest.get("cell_family") != "snappy_hex_dominant"
            or manifest.get("files") != {name: sums[name] for name in _PAYLOAD}):
        raise ValueError("Inconsistent OpenFOAM case manifest")
    patches = manifest.get("patches")
    if (not isinstance(patches, dict) or not patches
            or any(not _NAME.fullmatch(name) or kind not in {"wall", "patch"} for name, kind in patches.items())):
        raise ValueError("Invalid OpenFOAM patch declarations")
    regions = _ascii_stl(files[_STL])
    if patches.keys() != regions.keys():
        raise ValueError("STL patch inventory differs from the manifest")
    if "background" in patches:
        raise ValueError("The background patch name is reserved")
    low, high, facets, reverse = _geometry(regions)
    if reverse or manifest.get("bounds_m") != {"min": list(low), "max": list(high)}:
        raise ValueError("STL orientation or coordinates differ from the manifest")
    try:
        background = manifest["background_bounds_m"]
        counts = manifest["background_cells"]
        location = manifest["location_in_mesh_m"]
        layers = manifest["layers"]
        expected = _template_files(patches, background["min"], background["max"], counts, location,
                                   layers["n_layers"], layers["first_layer_m"], layers["expansion_ratio"],
                                   aligned_base=manifest.get("geometry_source") == "BASE")
    except (KeyError, TypeError, OverflowError) as exc:
        raise ValueError("Invalid geometry or layer data in the OpenFOAM manifest") from exc
    if not _inside(location, facets, max(_sub(high, low)) * 1e-10):
        raise ValueError("OpenFOAM seed point is outside the STL volume")
    if any(data != files[name] for name, data in expected.items()):
        raise ValueError("OpenFOAM recipes differ from the generated templates")
    return {"status": "verified", "files_verified": len(sums), "manifest": manifest}


def verify_openfoam_case(case_dir):
    """Check package inventory, bytes, path portability and declared STL regions."""
    try:
        return _verify(Path(case_dir))
    except (OSError, AttributeError, TypeError) as exc:
        raise ValueError("Missing or invalid OpenFOAM case files") from exc


def _runtime_log(data, root, executable):
    text = (data or b"").decode("utf-8", errors="replace")
    for path, label in ((str(root), "."), (str(executable), Path(executable).name)):
        text = text.replace(path, label).replace(path.replace("\\", "/"), label)
    text = re.sub(r"(?m)^(\s*(?:Exec|Case|Host|Build|Arch|PID)\s*:) .*?$", r"\1 [redacted]", text)
    text = re.sub(r"(?<![\w/])[A-Za-z]\x3a[\\/][^\s\"']+|(?<![:/\w])/(?:[\w.-]+/)+[\w.-]+",
                  "[path]", text)
    return text.encode("utf-8")


def run_openfoam_case(case_dir, *, timeout_s=300):
    """Run native meshing serially and report only measured checkMesh evidence."""
    if type(timeout_s) not in (float, int) or not isfinite(timeout_s) or timeout_s <= 0:
        raise ValueError("timeout_s must be finite and positive")
    availability = detect_openfoam()
    if not availability["available"]:
        return {"status": "unavailable_on_host", "reason": availability["reason"], "tools": availability["tools"]}
    paths = _tool_paths()
    manifest = verify_openfoam_case(case_dir)["manifest"]
    root = Path(case_dir).resolve()
    commands = [("blockMesh", ()), ("surfaceFeatureExtract", ()), ("snappyHexMesh", ("-overwrite",)),
                ("checkMesh", ("-allGeometry", "-allTopology", "-constant"))]
    results = ["constant/polyMesh", "openfoam-inspection.json", *(f"{name}.log" for name, _ in commands)]
    if any((root / name).exists() or (root / name).is_symlink() for name in results):
        raise ValueError("Use a fresh case directory for native meshing")
    deadline = monotonic() + timeout_s
    stages = {}
    for name, args in commands:
        executable = paths[name]
        if executable is None:
            if name == "surfaceFeatureExtract":
                continue
            return {"status": "unavailable_on_host", "reason": f"{name} no longer available on PATH"}
        try:
            run = subprocess.run([executable, *args], cwd=root, stdout=subprocess.PIPE,
                                 stderr=subprocess.STDOUT, timeout=max(0.001, deadline - monotonic()), check=False)
        except subprocess.TimeoutExpired as exc:
            _write(root / f"{name}.log", _runtime_log(exc.stdout, root, executable))
            return {"status": "rejected", "reason": "timeout", "failed_stage": name, "stages": stages}
        except OSError:
            return {"status": "unavailable_on_host", "reason": f"Unable to start {name}", "stages": stages}
        _write(root / f"{name}.log", _runtime_log(run.stdout, root, executable))
        stages[name] = run.returncode
        if run.returncode and name != "checkMesh":
            return {"status": "rejected", "reason": "native_command_failed", "failed_stage": name, "stages": stages}
    try:
        inspection = inspect_openfoam_case(root, expected_patches=manifest["patches"])
    except (ValueError, OSError):
        return {"status": "rejected", "reason": "unreadable_native_inspection", "stages": stages}
    if stages["checkMesh"]:
        inspection["status"] = "rejected"
        inspection["failed_gates"].append("checkMesh_nonzero_exit")
    inspection["stages"] = stages
    path = root / "openfoam-inspection.json"
    _regular(path)
    pending = path.with_suffix(".pending")
    _write(pending, _json_bytes(inspection))
    pending.replace(path)
    return inspection
