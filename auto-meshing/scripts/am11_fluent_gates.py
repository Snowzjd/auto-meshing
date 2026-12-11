"""V221 native Solver transcript parsing and AM-11-02 engineering gates."""

import json
import math
from pathlib import Path
import re

SCHEMA = "am11-fluent-airfoil-gates/v1"
EXPECTED_BOUNDARIES = frozenset({"inlet", "outlet", "airfoil_wall", "top_bottom_wall", "side_walls"})
HARD_OQ = .10
TARGET_OQ = .15
OPTIMIZATION_OQ = .20
MAX_SKEWNESS = .85
EXCLUSIVE_CELL_LIMIT = 1_000_000
_REQUIRED_SAFETY = (
    "independent_reopen", "meshing_cleanup_verified", "solver_cleanup_verified",
    "mesh_identity_verified", "resource_guard_verified",
)
_NUM = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][+-]?\d+)?"
_COMMAND = re.compile(r"(?m)^[ \t]*>[ \t]*(?P<command>/\S+)(?P<args>[^\n]*)$")
_NATIVE_ERROR = re.compile(
    r"(?im)^\s*(?:error(?: object| at [^:\r\n]+)?\s*:|fatal(?: error)?\b|"
    r"warning\s*:|traceback\b|failed to\b|mesh check failed\b|invalid mesh\b|"
    r"(?:negative|non[- ]positive) (?:cell )?volumes? (?:found|detected)\b|"
    r"[1-9]\d*\s+(?:cells? with )?(?:negative|non[- ]positive) (?:cell )?volumes?\b)"
    r"|invalid command\s*\["
)
_SHA256 = re.compile(r"[a-f0-9]{64}")


def _one(pattern, text, label):
    matches = re.findall(pattern, text, re.I | re.M)
    if len(matches) != 1:
        raise ValueError(f"Missing or ambiguous {label}")
    return matches[0]


def _one_metric(pattern, section, transcript, label):
    raw = _one(pattern, section, label)
    if len(re.findall(pattern, transcript, re.I | re.M)) != 1:
        raise ValueError(f"Duplicate or misplaced {label}")
    value = float(raw)
    if not math.isfinite(value):
        raise ValueError(f"Nonfinite {label}")
    return value


def _native_file(path, directory):
    candidate = Path(path)
    if not candidate.is_absolute():
        if directory is None:
            raise ValueError("Solver transcript gives a relative input without a working directory")
        candidate = Path(directory) / candidate
    return candidate.resolve()


def _read_arguments(text):
    # The native console can append a DLL loading message on the same line.
    quoted = re.match(r'^\s*"([^"\r\n]+)"(?:\s*Fast-loading\s+.+)?\s*$', text, re.I)
    plain = re.match(r"^\s*([^\s\"]+)(?:\s+Fast-loading\s+.+)?\s*$", text, re.I)
    if not quoted and not plain:
        raise ValueError("Unexpected Solver read-case echo")
    return (quoted or plain).group(1)


def _native_zones(text):
    rows = re.findall(r"^\s*(\d+)\s+(\S+)\s+(\S+)\s+(?:[^\r\n]*?\s+)?(cell|face)\s*$",
                      text, re.M | re.I)
    if not rows or len({row[0] for row in rows}) != len(rows) or len({row[1] for row in rows}) != len(rows):
        raise ValueError("Missing or ambiguous native zone listing")
    by_name = {name: {"id": int(zone), "type": kind.lower(), "entity": entity.lower()}
               for zone, name, kind, entity in rows}
    return {name: props for name, props in by_name.items() if props["entity"] == "face"}


def parse_solver_transcript(text, expected_mesh=None):
    """Read one V221 Solver transcript; verify the actual read path if supplied.

    The explicit transcript has the current directory and executable identity.
    It may omit the startup banner found in Fluent's separate automatic log.
    Solver's default quality query does not necessarily report skewness.
    """
    text = text.replace("\r\n", "\n").replace("\r", "\n")
    executable = _one(r"^Executable Path:\s*(.+?)\s*$", text, "native executable identity")
    if re.search(r"(?:^|[\\/])v221[\\/].*[\\/]fluent\.exe$", executable, re.I) is None:
        raise ValueError("Transcript does not identify Fluent V221")
    pid = int(_one(r"^Cortex Process ID:\s*(\d+)\s*$", text, "native Cortex process id"))
    if pid <= 0:
        raise ValueError("Invalid Cortex process id")
    commands = list(_COMMAND.finditer(text))
    sequence = [row["command"].lower() for row in commands]
    base = ["/file/read-case", "/mesh/check", "/mesh/quality", "/define/boundary-conditions/list-zones"]
    verbose_base = base[:2] + ["/mesh/check-verbosity"] + base[2:]
    supported_sequences = [prefix + tail for prefix in (base, verbose_base) for tail in
                           (["/exit"], ["/report/volume-integrals/maximum", "/exit"])]
    if sequence not in supported_sequences:
        raise ValueError("Unexpected or ambiguous native Solver command sequence")
    if commands[-1]["args"].strip().lower() != "yes":
        raise ValueError("Native Solver did not confirm exit")
    sections = [text[row.end():commands[i + 1].start()] for i, row in enumerate(commands[:-1])]
    if _NATIVE_ERROR.search("\n".join(sections)):
        raise ValueError("Native Solver reported a mesh diagnostic or runtime error")
    by_command = dict(zip(sequence, sections))
    if "/mesh/check-verbosity" in by_command:
        inline = commands[2]["args"].strip()
        prompted = re.findall(r"(?m)^\s*([0-3])\s*$", by_command["/mesh/check-verbosity"])
        if inline != "2" and (inline or prompted != ["2"]):
            raise ValueError("Unexpected native mesh-check verbosity parameter")
    for cmd, row in zip(sequence, commands):
        if cmd in base[1:] and row["args"].strip():
            raise ValueError("Unexpected argument to native mesh validation query")
    read, check, quality, zones = (by_command[key] for key in base)
    if not re.search(r"\bChecking mesh\.*\s*Done\.", check, re.I):
        raise ValueError("No completed native Solver mesh/check")
    _one(r"^Transcript Stop Time:\s*[^\n]+$", text, "native transcript stop")
    cells, cell_zones = _one(r"^\s*(\d+) cells,\s+(\d+) cell zones?(?:\s*\.\.\.)?\s*$", read, "native cell count")
    requested = _read_arguments(commands[0]["args"])
    actual = _one(r'^\s*Reading from [^"\n]*"([^"\n]+)"[^\n]*$', read, "actual native read path")
    if expected_mesh is not None:
        directory = _one(r'^Current Directory:\s*"([^"\n]+)"\s*$', text, "native working directory")
        wanted = Path(expected_mesh).resolve()
        if wanted != _native_file(requested, directory) or wanted != _native_file(actual, directory):
            raise ValueError("Native Solver did not read the expected mesh file")
    oq = _one_metric(r"^\s*Minimum Orthogonal Quality\s*=\s*(" + _NUM + r")\b", quality, text,
                     "native orthogonal quality")
    aspect = _one_metric(r"^\s*Maximum Aspect Ratio\s*=\s*(" + _NUM + r")\b", quality, text,
                         "native aspect ratio")
    skew_pattern = r"^\s*Maximum (?:Cell )?(?:Equiangle )?Skewness\s*[:=]\s*(" + _NUM + r")\b"
    skew = (_one_metric(skew_pattern, quality, text, "native maximum skewness")
            if re.search(skew_pattern, quality, re.I | re.M) else None)
    maximum_query = "/report/volume-integrals/maximum"
    if maximum_query in by_command:
        skew = _parse_native_skewness_report(commands[-2]["args"], by_command[maximum_query], skew)
    min_volume = _one_metric(r"^\s*minimum volume \(m3\):\s*(" + _NUM + r")\s*$", check, text,
                             "native minimum cell volume")
    total_volume = _one_metric(r"^\s*total volume \(m3\):\s*(" + _NUM + r")\s*$", check, text,
                               "native total volume")
    return {"version": "2022 R1", "cortex_pid": pid, "mesh_path_verified": expected_mesh is not None,
            "cells": int(cells), "cell_zones": int(cell_zones), "minimum_orthogonal_quality": oq,
            "maximum_aspect_ratio": aspect, "maximum_skewness": skew, "minimum_volume_m3": min_volume,
            "total_volume_m3": total_volume, "mesh_check_completed": True, "face_zones": _native_zones(zones)}


def parse_meshing_skewness(text, expected_mesh, expected_cells):
    """Validate a V221 native volume-skewness query on the named saved mesh."""
    executable = _one(r"^Executable Path:\s*(.+?)\s*$", text, "native executable identity")
    if re.search(r"(?:^|[\\/])v221[\\/].*[\\/]fluent\.exe$", executable, re.I) is None:
        raise ValueError("Skewness transcript does not identify Fluent V221")
    path, opened = _one(r'^> /file/read-mesh "([^"]+)"\s*Reading "([^"]+)"',
                        text, "native mesh read")
    if any(Path(value).resolve() != Path(expected_mesh).resolve() for value in (path, opened)):
        raise ValueError("Skewness query read a different mesh")
    cells = int(_one(r"^cells:\s*(\d+)\s*$", text, "native cell count"))
    if cells != expected_cells or _NATIVE_ERROR.search(text):
        raise ValueError("Skewness query reported an error or a different cell count")
    _one(r"^> /report/quality-method skewness volume\s*$", text, "native volume skewness method")
    values = [float(value) for value in _one(
        r"^> /report/cell-quality-limits fluid \(\)\s*quality limits \(min max ave\) = \(("
        + _NUM + r")\s+(" + _NUM + r")\s+(" + _NUM + r")\)\s*$", text, "native fluid skewness")]
    minimum, maximum, mean = values
    if not 0 <= minimum <= mean <= maximum <= 1:
        raise ValueError("Invalid native fluid skewness statistics")
    _one(r"^> /exit yes\s*\nTranscript Stop Time:", text, "native transcript closure")
    return maximum


def _parse_native_skewness_report(args, section, already):
    query = args + "\n" + section
    if not re.search(r"\bequiangle[- ]skew(?:ness)?\b", query, re.I):
        raise ValueError("Native maximum query does not identify the equiangle skewness variable")
    # A separate maximum report is accepted only if it labels the measured scalar.
    matches = re.findall(r"(?im)^\s*Maximum (?:Cell )?Equiangle[ -]Skew(?:ness)?\s*[:=]\s*(" + _NUM + r")\b",
                         section)
    if len(matches) != 1 or already is not None:
        raise ValueError("Native skewness maximum is missing or ambiguous")
    return float(matches[0])


def _number(value, lower, upper=None):
    if type(value) not in (int, float):
        return False
    try:
        return math.isfinite(value) and value >= lower and (upper is None or value <= upper)
    except OverflowError:
        return False


def _named_zones(native, hdf):
    solver = native.get("face_zones")
    hdf_faces = hdf.get("boundary_faces")
    if not isinstance(solver, dict) or not isinstance(hdf_faces, dict):
        return False

    def solver_type(name):
        zone = solver.get(name)
        return zone.get("type") if isinstance(zone, dict) else None

    return (all(type(hdf_faces.get(name)) is int and hdf_faces[name] > 0 for name in EXPECTED_BOUNDARIES)
            and solver_type("inlet") in {"velocity-inlet", "pressure-inlet", "mass-flow-inlet"}
            and solver_type("outlet") in {"pressure-outlet", "outflow"}
            and all(solver_type(wall) == "wall" for wall in EXPECTED_BOUNDARIES - {"inlet", "outlet"}))


def _layer_result(hdf):
    """Use measured layer coverage supplied by the independent mesh reader."""
    layers = hdf.get("wall_sequence_check")
    rows = layers.get("groups") if isinstance(layers, dict) else None
    faces = hdf.get("boundary_faces")
    if not isinstance(rows, dict) or not isinstance(faces, dict):
        return "unknown"
    for wall in EXPECTED_BOUNDARIES - {"inlet", "outlet"}:
        row = rows.get(wall)
        if not isinstance(row, dict):
            return "unknown"
        count = row.get("faces")
        if (type(count) is not int or count <= 0 or count != faces.get(wall)
                or row.get("verified_full_stack_faces") != count or row.get("unknown_faces") != 0
                or row.get("violated_faces") != 0):
            return "limited"
    return "pass"


def evaluate_gates(native, hdf, *, mesh_sha256, safety):
    """Classify one fresh Solver reopen bound to an independent HDF inspection.

    Hard rejects are distinct from a mesh safe enough to inspect with evidence
    short of the enhanced phase-change/variable-property targets.
    """
    if not all(isinstance(v, dict) for v in (native, hdf, safety)):
        raise ValueError("Expected structured Solver, HDF and runtime safety evidence")
    count, oq = native.get("cells"), native.get("minimum_orthogonal_quality")
    skew, aspect = native.get("maximum_skewness"), native.get("maximum_aspect_ratio")
    minimum, total = native.get("minimum_volume_m3"), native.get("total_volume_m3")
    families = hdf.get("cell_families")
    types_ok = (
        isinstance(families, dict) and bool(families) and
        set(families) <= {"hex", "poly", "prism", "pyramid", "tet"} and
        all(type(value) is int and value >= 0 for value in families.values()) and
        sum(families.values()) == count
    )
    gates = {
        "fresh_mesh_reopen": native.get("version") == "2022 R1" and native.get("mesh_path_verified") is True
                            and native.get("mesh_check_completed") is True,
        "runtime_safety": all(safety.get(field) is True for field in _REQUIRED_SAFETY),
        "mesh_identity": isinstance(mesh_sha256, str) and bool(_SHA256.fullmatch(mesh_sha256))
                         and hdf.get("mesh_sha256") == mesh_sha256,
        "exclusive_cell_limit": type(count) is int and 0 < count < EXCLUSIVE_CELL_LIMIT,
        "native_cell_count_matches_hdf": type(hdf.get("cell_count")) is int and count == hdf.get("cell_count"),
        "cell_family_census": types_ok,
        "poly_hexcore_family_evidence": types_ok and all(families.get(k, 0) > 0 for k in ("hex", "poly")),
        "single_connected_fluid": type(native.get("cell_zones")) is int and native["cell_zones"] == 1
                                  and type(hdf.get("fluid_components")) is int and hdf["fluid_components"] == 1,
        "named_boundaries": _named_zones(native, hdf),
        "hdf_topology": hdf.get("status") == "pass",
        "positive_volume": _number(minimum, 0) and minimum > 0 and _number(total, minimum),
        "measured_aspect_ratio": _number(aspect, 1),
        "native_skewness_value_valid": skew is None or _number(skew, 0, 1),
        "hard_orthogonal_quality": _number(oq, HARD_OQ, 1),
    }
    targets = {
        "phase_orthogonal_quality": _number(oq, TARGET_OQ, 1),
        "phase_max_skewness": _number(skew, 0, MAX_SKEWNESS),
        "phase_wall_layers": _layer_result(hdf) == "pass",
    }
    hard_failed = [name for name, passed in gates.items() if not passed]
    phase_failed = [name for name, passed in targets.items() if not passed]
    warnings = []
    if _number(oq, HARD_OQ, 1) and oq < TARGET_OQ:
        warnings.append("native_oq_below_phase_target")
    if skew is None:
        warnings.append("native_max_skewness_unavailable")
    if not targets["phase_wall_layers"]:
        warnings.append("phase_layer_coverage_not_verified")
    return {"schema": SCHEMA, "status": "rejected" if hard_failed else "limited" if phase_failed else "accepted",
            "hard_gates": gates, "phase_gates": targets, "hard_failures": hard_failed,
            "phase_limitations": phase_failed, "warnings": warnings,
            "thresholds": {"hard_minimum_oq": HARD_OQ, "phase_minimum_oq": TARGET_OQ,
                           "meshing_optimization_target_oq": OPTIMIZATION_OQ,
                           "phase_maximum_skewness": MAX_SKEWNESS,
                           "exclusive_cell_limit": EXCLUSIVE_CELL_LIMIT},
            "meshing_optimization_target_met": _number(oq, OPTIMIZATION_OQ, 1)}


_PATH = re.compile(
    r"(?ix)(?<![\w/])[a-z]:[\\/]|(?<![\w\\])\\\\[\w.-]+[\\/]|\bfile:/+|"
    r"(?<![\w/:])/(?:home|mnt|users|volumes|media|root|opt|usr/local|tmp)(?:/|\b)"
)
_SENSITIVE_KEY = re.compile(
    r"(?i)(?:absolute_?path|(?:^|_)cwd$|(?:^|_)argv$|raw_(?:console|transcript)|"
    r"(?:^|_)hostname|licen[cs]e_(?:path|server|key)|api_?key|access_?token|password)"
)


def public_evidence(record):
    """Reject private path/host fields before serializing public evidence."""
    if not isinstance(record, dict):
        raise ValueError("Public evidence must be a structured object")

    def validate(value):
        if isinstance(value, str):
            if _PATH.search(value) or "\x00" in value:
                raise ValueError("Public evidence includes a local path or control character")
        elif isinstance(value, dict):
            for key, item in value.items():
                if not isinstance(key, str) or _SENSITIVE_KEY.search(key):
                    raise ValueError("Public evidence includes a private or invalid field key")
                validate(key)
                validate(item)
        elif isinstance(value, (list, tuple)):
            for item in value:
                validate(item)
        elif value is not None and type(value) not in (bool, int, float):
            raise ValueError("Public evidence includes a non-JSON object")

    validate(record)
    return json.loads(json.dumps(record, ensure_ascii=False, allow_nan=False))
