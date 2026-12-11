"""Public OCC STEP export and fail-closed import of orthogonal solid assemblies.

Import supports connected rectilinear bodies with axis-aligned planar faces
and straight edges; one native volume is required per declared domain.
Coordinates in the output are metres. The CAD job description carries a JSON
am08-step-semantics/v1 record: one interior point per domain in source units
and named exterior face selectors by owning domain, axis and low/high side.
Selectors name the imported geometry; all dimensions, occupancy and face
areas come from the disk STEP read back by OpenCASCADE.
"""

from bisect import bisect_left, bisect_right
from collections import defaultdict
from hashlib import file_digest, sha256
from itertools import product
import json
from math import fsum, isclose, isfinite, prod
from pathlib import Path
import re


CASES = ("PCHE-2F1S", "FIN-CHT-3D")
SEMANTIC_SCHEMA = "am08-step-semantics/v1"
GMSH_VERSION = "4.15.2"
OCC_TOL_MM = 1e-8
AREA_REL_TOL = 1e-8
MM = 1e-3
UNITS_MM = {"m": 1000.0, "mm": 1.0, "cm": 10.0, "um": 0.001}
_UNIT_BY_PREFIX = {b"$": "m", b".MILLI.": "mm", b".CENTI.": "cm", b".MICRO.": "um"}
_AXES = {"x": 0, "y": 1, "z": 2}
_SIDES = {"low": -1, "high": 1}
_STEP_TEXT = re.compile(rb"/\*.*?\*/|'(?:''|[^'])*'", re.DOTALL)
_STEP_LENGTH = re.compile(rb"\bLENGTH_UNIT\s*\(\s*\)")
_STEP_METRE = re.compile(rb"\bSI_UNIT\s*\(\s*(\$|\.[A-Z]+\.)\s*,\s*\.METRE\.\s*\)")


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def step_semantics(case):
    if case == "PCHE-2F1S":
        seeds = {"cold_fluid": [1, 1, 0.6], "solid_plate": [1, 1, 1.5],
                 "hot_fluid": [1, 1, 2.4]}
        fluids = ("cold_fluid", "hot_fluid")
    elif case == "FIN-CHT-3D":
        seeds = {"fluid": [1, 1, 1.6], "solid_fin": [1, 1, -0.3]}
        fluids = ("fluid",)
    else:
        raise ValueError(f"unsupported STEP export case: {case}")
    cuts = {
        f"{domain}_{name}": {"domain": domain, "axis": "x", "side": side}
        for domain in fluids for name, side in (("inlet", "low"), ("outlet", "high"))
    }
    if case == "PCHE-2F1S":
        cuts.update(cold_span_minus={"domain": "cold_fluid", "axis": "y", "side": "low"},
                    cold_span_plus={"domain": "cold_fluid", "axis": "y", "side": "high"})
    return {"schema": SEMANTIC_SCHEMA, "domain_seeds": seeds, "external_boundaries": cuts}


def _gmsh():
    import gmsh
    _require(gmsh.__version__ == GMSH_VERSION, f"Gmsh {GMSH_VERSION} is required")
    return gmsh


def _build_assembly(occ, case):
    box = occ.addBox
    if case == "PCHE-2F1S":
        names = ("cold_fluid", "solid_plate", "hot_fluid")
        inputs = [(3, box(0, 0, z, 12, 2, height))
                  for z, height in ((0, 1.2), (1.2, 0.6), (1.8, 1.2))]
    else:
        names = ("fluid", "solid_fin")
        base = (3, box(0, 0, -0.6, 6, 4, 0.6))
        fins = [(3, box(0.7, 0.6, 0, 1.5, 0.7, 0.7)),
                (3, box(3.1, 2.0, 0, 1.7, 0.75, 1.25))]
        solid, _ = occ.fuse([base], fins)
        _require(len(solid) == 1 and solid[0][0] == 3, "FIN ribs did not fuse into one base")
        envelope = [(3, box(0, 0, 0, 6, 4, 2.4))]
        fluid, _ = occ.cut(envelope, solid, removeTool=False)
        _require(len(fluid) == 1 and fluid[0][0] == 3, "FIN fluid cut did not leave one channel")
        inputs = fluid + solid
    volumes, lineage = occ.fragment(inputs[:1], inputs[1:])
    _require(len(volumes) == len(names) and len(lineage) == len(names)
             and all(len(items) == 1 and items[0][0] == 3 for items in lineage),
             "Assembly fragmentation did not preserve a single volume for each domain")
    return dict(zip(names, (items[0][1] for items in lineage)))


def export_step(case, path):
    """Create the public OCC assembly and write a fresh millimetre STEP file."""
    semantics = step_semantics(case)
    path = Path(path)
    _require(path.suffix.lower() in (".step", ".stp") and not path.exists(),
             "STEP output must be a new .step or .stp file")
    gmsh = _gmsh()
    gmsh.initialize([], readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add(case)
        occ = gmsh.model.occ
        names = _build_assembly(occ, case)
        occ.synchronize()
        for name, tag in names.items():
            # OCC STEP labels are not relied on after writing.
            gmsh.model.setEntityName(3, tag, name)
        gmsh.write(str(path))
    finally:
        gmsh.finalize()
    _require(path.is_file() and path.stat().st_size > 0, "OpenCASCADE failed to write STEP")
    return semantics


def _step_digest(path, source_unit, expected):
    """Verify the disk bytes and their supported SI length declaration."""
    data = path.read_bytes()
    actual = sha256(data).hexdigest()
    _require(isinstance(expected, str) and re.fullmatch("[0-9a-fA-F]{64}", expected)
             and actual == expected.lower(), "STEP SHA-256 mismatch")
    _require(data.lstrip().startswith(b"ISO-10303-21;")
             and data.rstrip().endswith(b"END-ISO-10303-21;"), "not a STEP Part 21 file")
    unit_records = [record for record in _STEP_TEXT.sub(b"", data).split(b";")
                    if _STEP_LENGTH.search(record)]
    _require(bool(unit_records), "STEP has no SI length unit declaration")
    for record in unit_records:
        prefixes = _STEP_METRE.findall(record)
        _require(len(prefixes) == 1 and _UNIT_BY_PREFIX.get(prefixes[0]) == source_unit
                 and b"CONVERSION_BASED_UNIT" not in record,
                 "STEP length must use a single declared SI source unit matching geometry.source_unit")
    return actual


def _unique_json(pairs):
    result = {}
    for key, value in pairs:
        _require(key not in result, f"duplicate STEP selector field: {key}")
        result[key] = value
    return result


def _semantic_spec(raw_job, plan):
    description = raw_job.get("description")
    _require(isinstance(description, str), "job.description must carry STEP selectors")
    try:
        spec = json.loads(description, object_pairs_hook=_unique_json)
    except ValueError as exc:
        raise ValueError("job.description is not a valid STEP semantic selector JSON") from exc
    _require(isinstance(spec, dict) and set(spec) == {"schema", "domain_seeds", "external_boundaries"}
             and spec["schema"] == SEMANTIC_SCHEMA, f"STEP selectors must use {SEMANTIC_SCHEMA}")
    domains = {entry["name"]: entry["kind"] for entry in plan["domains"]}
    seeds = spec["domain_seeds"]
    _require(isinstance(seeds, dict) and set(seeds) == set(domains),
             "STEP domain_seeds must contain one interior point for every declared domain")
    factor = UNITS_MM[plan["geometry"]["source_unit"]]
    points = {}
    for name, value in seeds.items():
        _require(isinstance(value, list) and len(value) == 3 and all(type(x) in (float, int) for x in value),
                 f"invalid STEP interior point for {name}")
        try:
            point = tuple(x * factor for x in value)
        except OverflowError as exc:
            raise ValueError(f"invalid STEP interior point for {name}") from exc
        _require(all(map(isfinite, point)), f"invalid STEP interior point for {name}")
        points[name] = point
    expected = {name: port["domain"] for name, port in plan["ports"].items()}
    for pair in plan["periodic_pairs"].values():
        for side in ("source_boundary", "target_boundary"):
            name = pair[side]
            _require(name not in expected, f"STEP boundary name reused: {name}")
            expected[name] = pair["domain"]
    selectors = spec["external_boundaries"]
    _require(isinstance(selectors, dict) and set(selectors) == set(expected),
             "STEP external_boundaries must match all declared ports and periodic boundaries")
    cuts = {}
    for name, row in selectors.items():
        _require(isinstance(row, dict) and set(row) == {"domain", "axis", "side"}
                 and row["domain"] == expected[name]
                 and isinstance(row["axis"], str) and row["axis"] in _AXES
                 and isinstance(row["side"], str) and row["side"] in _SIDES,
                 f"invalid STEP exterior selector for {name}")
        cuts[name] = (row["domain"], _AXES[row["axis"]], _SIDES[row["side"]])
    _require(len(set(cuts.values())) == len(cuts), "STEP exterior selectors overlap")
    return points, cuts


def _boundary_tags(model, dim, tag):
    return [t for _, t in model.getBoundary([(dim, tag)], combined=False, oriented=False)]


def _orthogonal_face(model, occ, face):
    _require(model.getType(2, face) == "Plane", "STEP face must be planar and orthogonal")
    xyz = set()
    for edge in _boundary_tags(model, 2, face):
        _require(model.getType(1, edge) == "Line", "STEP edge must be straight")
        points = [tuple(map(float, model.getValue(0, p, []))) for p in _boundary_tags(model, 1, edge)]
        _require(len(points) == 2 and all(len(p) == 3 and all(map(isfinite, p)) for p in points)
                 and sum(abs(a-b) > OCC_TOL_MM for a,b in zip(*points)) == 1,
                 "STEP edge must vary along exactly one Cartesian axis")
        xyz.update(points)
    _require(len(xyz) >= 4, "STEP planar face has fewer than four distinct vertices")
    extent = [max(line) - min(line) for line in zip(*xyz)]
    flat = [axis for axis, size in enumerate(extent) if size <= OCC_TOL_MM]
    _require(len(flat) == 1, "STEP face is not orthogonal to a Cartesian axis")
    axis = flat[0]
    centroid = occ.getCenterOfMass(2, face)
    area = occ.getMass(2, face)
    _require(isfinite(area) and area > 0 and all(map(isfinite, centroid)),
             "STEP face has invalid area or centroid")
    return axis, centroid[axis], area, xyz


def _canonical_axis(values):
    distinct = []
    for value in sorted(set(values)):
        if not distinct or value - distinct[-1] > OCC_TOL_MM:
            distinct.append(0.0 if value == 0.0 else value)
    _require(len(distinct) >= 2, "STEP assembly must have three nonzero coordinate spans")
    return distinct


def _axis_index(axis, coordinate):
    left = bisect_left(axis, coordinate - OCC_TOL_MM)
    right = bisect_right(axis, coordinate + OCC_TOL_MM)
    _require(right - left == 1, "STEP face plane has ambiguous or missing Cartesian position")
    return left


def _body_contains(model, tag, point, strict=False):
    if not model.isInside(3, tag, list(point), parametric=False):
        return False
    if not strict:
        return True
    for axis, direction in product(range(3), (-1, 1)):
        trial = list(point)
        trial[axis] += 1e-6 * direction
        if not model.isInside(3, tag, trial, parametric=False):
            return False
    return True


def _map_bodies(model, tags, seeds):
    bodies = {}
    for name, point in seeds.items():
        matches = [tag for tag in tags if _body_contains(model, tag, point, strict=True)]
        _require(len(matches) == 1 and matches[0] not in bodies.values(),
                 f"STEP domain seed must match exactly one distinct interior body: {name}")
        bodies[name] = matches[0]
    return bodies


def _cartesian_regions(model, occ, bodies, axes):
    dims = [range(len(axis)-1) for axis in axes]
    _require(prod(map(len, dims)) <= 100000, "STEP Cartesian arrangement exceeds supported block budget")
    regions = {}
    volumes = defaultdict(list)
    spans = {}
    for ijk in product(*dims):
        middle = tuple((axis[i] + axis[i+1]) / 2.0 for axis, i in zip(axes, ijk))
        owners = [d for d, tag in bodies.items() if _body_contains(model, tag, middle)]
        _require(len(owners) <= 1, "STEP domain volumes overlap")
        if not owners:
            continue
        name = owners[0]
        regions[ijk] = name
        volumes[name].append(prod(axis[i+1]-axis[i] for axis, i in zip(axes, ijk)))
        low, high = spans.setdefault(name, ([float("inf")]*3, [-float("inf")]*3))
        for axis, i in enumerate(ijk):
            low[axis] = min(low[axis], i)
            high[axis] = max(high[axis], i+1)
    for name, tag in bodies.items():
        native = occ.getMass(3, tag)
        _require(native > 0 and isclose(fsum(volumes[name]), native, rel_tol=AREA_REL_TOL),
                 f"Cartesian block volume does not match imported solid {name}")
    return regions, spans


def _adjacent(ijk, axis, side):
    neighbor = list(ijk)
    neighbor[axis] += side
    return tuple(neighbor)


def _classify_faces(model, axes, regions, faces_by_body, spans, cuts, plan):
    declared_interfaces = {}
    for name, interface in plan["interfaces"].items():
        pair = frozenset((interface["left_domain"], interface["right_domain"]))
        _require(interface["conformal"] and pair not in declared_interfaces,
                 "require exactly one declared conformal name per touching STEP domain pair")
        declared_interfaces[pair] = name

    expected_area, native_patches = {}, defaultdict(list)
    for domain, faces in faces_by_body.items():
        for tag, (axis, plane, area, _) in faces.items():
            expected_area[(domain, tag)] = area
            native_patches[(domain, axis, _axis_index(axes[axis], plane))].append(tag)
    cut_names = {selector: name for name, selector in cuts.items()}
    boundaries, observed_areas, named_areas = {}, defaultdict(list), defaultdict(list)
    named_tiles, interface_names, per_group_native_faces = defaultdict(set), set(), defaultdict(set)
    for ijk, domain in regions.items():
        for axis, side in product(range(3), (-1, 1)):
            other = regions.get(_adjacent(ijk, axis, side))
            if domain == other:
                continue
            i = ijk[axis] + (side == 1)
            midpoint = [(values[k]+values[k+1])/2 for values, k in zip(axes, ijk)]
            midpoint[axis] = axes[axis][i]
            tags = [tag for tag in native_patches[(domain,axis,i)]
                    if model.isInside(2, tag, midpoint, parametric=False)]
            _require(len(tags) == 1, f"Cartesian patch lacks a unique imported STEP face on {domain}")
            area = prod(values[k+1]-values[k] for a, (values,k) in enumerate(zip(axes,ijk)) if a != axis)
            observed_areas[(domain, tags[0])].append(area)
            if other:
                pair = frozenset((domain, other))
                _require(pair in declared_interfaces, f"undeclared imported STEP interface: {sorted(pair)}")
                interface = declared_interfaces[pair]
                interface_names.add(interface)
                per_group_native_faces[(interface, domain)].add(tags[0])
                if domain < other:
                    named_areas[interface].append(area)
                continue
            if i == spans[domain][side == 1][axis] and (name := cut_names.get((domain, axis, side))):
                boundaries[(ijk,axis,side)] = name
                named_areas[name].append(area)
                named_tiles[name].add(tuple(k for a,k in enumerate(ijk) if axis != a))
                per_group_native_faces[(name,domain)].add(tags[0])
    for key, area in expected_area.items():
        _require(isclose(fsum(observed_areas[key]), area, rel_tol=AREA_REL_TOL),
                 f"Cartesian face coverage differs from native STEP area in {key[0]}")
    _require(interface_names == set(declared_interfaces.values()),
             "one or more declared conformal interfaces were not found in imported STEP")
    _require(set(boundaries.values()) == set(cuts),
             "one or more named port/periodic STEP faces did not match an exterior plane")
    return boundaries, named_areas, named_tiles, per_group_native_faces


def _check_periodic(plan, cuts, spans, axes_mm, tiles):
    for name, pair in plan["periodic_pairs"].items():
        source, target = pair["source_boundary"], pair["target_boundary"]
        domain, axis, side = cuts[source]
        _require(cuts[target] == (domain,axis,-side), f"STEP periodic pair {name} must join opposite domain planes")
        transform = pair["transform"]
        _require(transform["kind"] == "translation", "orthogonal STEP import supports axis translations only")
        expected = [0.] * 3
        expected[axis] = (
            axes_mm[axis][spans[domain][side < 0][axis]]
            - axes_mm[axis][spans[domain][side > 0][axis]]
        ) * MM
        _require(all(abs(a-b) <= pair["tolerance_m"] for a,b in zip(expected,transform["vector_m"]))
                 and tiles[source] == tiles[target],
                 f"STEP periodic pair {name} does not geometrically match its translation")


def _minimum_gaps(axes, regions, boundaries, plan):
    fluids = {d["name"] for d in plan["domains"] if d["kind"] == "fluid"}
    gaps = {}
    for ijk, domain in regions.items():
        if domain not in fluids:
            continue
        for axis in range(3):
            if regions.get(_adjacent(ijk, axis, -1)) == domain or (ijk,axis,-1) in boundaries:
                continue
            end = ijk
            while regions.get(neighbor := _adjacent(end, axis, 1)) == domain:
                end = neighbor
            if (end,axis,1) not in boundaries:
                gap = (axes[axis][end[axis]+1] - axes[axis][ijk[axis]]) * MM
                gaps[domain] = min(gap, gaps.get(domain, float("inf")))
    for group in plan["boundary_layers"].values():
        if group["mode"] != "physics":
            continue
        domain = group["domain"]
        used = group["physics_result"]["min_gap_m"]
        _require(domain in gaps and used <= gaps[domain] + OCC_TOL_MM * MM,
                 f"physics min_gap_m exceeds certified opposing-wall clearance for {domain}")
    return gaps


def _import_native(gmsh, path, seeds, cuts, plan):
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.option.setString("Geometry.OCCTargetUnit", "MM")
    gmsh.model.add("imported_step")
    occ = gmsh.model.occ
    imported = occ.importShapes(str(path), highestDimOnly=True, format="step")
    occ.synchronize()
    _require(len(imported) == len(seeds) and set(imported) == set(gmsh.model.getEntities(3)),
             "imported STEP must contain one native volume per declared domain")
    tags = [tag for _, tag in imported]
    bodies = _map_bodies(gmsh.model, tags, seeds)
    faces_by_body, points = {}, set()
    for name, tag in bodies.items():
        faces = {f: _orthogonal_face(gmsh.model, occ, f) for f in _boundary_tags(gmsh.model, 3, tag)}
        _require(bool(faces), f"imported body {name} has no native faces")
        faces_by_body[name] = faces
        points.update(p for *_, xyz in faces.values() for p in xyz)
    axes = [_canonical_axis(line) for line in zip(*points)]
    regions, spans = _cartesian_regions(gmsh.model, occ, bodies, axes)
    boundaries, areas, tiles, native_faces = _classify_faces(
        gmsh.model, axes, regions, faces_by_body, spans, cuts, plan
    )
    _check_periodic(plan, cuts, spans, axes, tiles)
    gaps = _minimum_gaps(axes, regions, boundaries, plan)
    evidence = {
        "method": "Gmsh OCC importShapes from a verified disk STEP file",
        "source_unit": plan["geometry"]["source_unit"],
        "coordinate_unit": "m",
        "imported_volumes": len(bodies),
        "cartesian_domain_blocks": len(regions),
        "minimum_opposing_wall_clearance_m": gaps,
        "domains": {
            name: {
                "volume_m3": occ.getMass(3, tag) * MM**3,
                "centroid_m": [c * MM for c in occ.getCenterOfMass(3, tag)],
                "bbox_m": [[axes[a][spans[name][i][a]] * MM for a in range(3)] for i in (0,1)],
                "cad_faces": len(faces_by_body[name]),
            }
            for name, tag in bodies.items()
        },
        "named_face_area_m2": {name: fsum(values)*MM**2 for name, values in sorted(areas.items())},
        "named_native_face_count_by_domain": {
            name: {domain: len(faces) for (group, domain), faces in native_faces.items() if group == name}
            for name in sorted(areas)
        },
    }
    return {"axes_m": tuple(tuple(x*MM for x in axis) for axis in axes), "regions": regions,
            "boundaries": boundaries, "evidence": evidence}


def import_step(path, raw_job, plan, expected_sha):
    """Open a hash-bound STEP model and return certified SI block topology."""
    path = Path(path)
    source = plan["geometry"]["source_unit"]
    _require(plan["geometry"]["format"] == "step" and plan["geometry"].get("sha256") == expected_sha,
             "STEP importer requires a planned STEP geometry SHA-256")
    digest = _step_digest(path, source, expected_sha)
    seeds, cuts = _semantic_spec(raw_job, plan)
    gmsh = _gmsh()
    gmsh.initialize([], readConfigFiles=False)
    try:
        assembly = _import_native(gmsh, path, seeds, cuts, plan)
    finally:
        gmsh.finalize()
    with path.open("rb") as stream:
        _require(file_digest(stream, "sha256").hexdigest() == digest, "STEP changed during native import")
    assembly["evidence"]["step_sha256"] = digest
    return assembly
