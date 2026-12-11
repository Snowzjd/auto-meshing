"""Read native OpenFOAM topology and quality without converting metrics."""

from collections.abc import Mapping
from hashlib import sha256
import json
from math import isfinite
from pathlib import Path
import re


SCHEMA = "am14-openfoam-inspection/v1"
CELL_FAMILIES = ("hexahedra", "prisms", "wedges", "pyramids", "tet_wedges", "tetrahedra", "polyhedra")
_NUMBER = r"[-+]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][-+]?[0-9]+)?"
_WORD = re.compile(r"[a-zA-Z_][a-zA-Z0-9_.:\-]*")
_BOUNDARY_TOKEN = re.compile(
    r'\s+|//[^\n]*|/\*[\s\S]*?\*/|"(?:[^"\\]|\\.)*"|[{}()\[\];]|[^\s{}()\[\];"]+'
)
_QUALITY_PATTERNS = {
    "max_non_orthogonality_deg": r"Mesh\s+non[- ]orthogonality\s+Max\s*[:=]\s*",
    "avg_non_orthogonality_deg": r"Mesh\s+non[- ]orthogonality[^\n]*?average\s*[:=]\s*",
    "max_skewness": r"(?:Max|Maximum)\s+skewness\s*[:=]\s*",
    "min_cell_volume_m3": r"(?:Min|Minimum)\s+(?:cell\s+)?volume\s*[:=]\s*",
    "max_aspect_ratio": r"(?:Max|Maximum)\s+aspect\s+ratio\s*[:=]\s*",
}


def _one(text, pattern, convert, field):
    values = {convert(value) for value in re.findall(pattern, text, re.IGNORECASE | re.MULTILINE)}
    if len(values) > 1:
        raise ValueError(f"Conflicting checkMesh observations for {field}")
    return next(iter(values), None)


def parse_checkmesh_log(text):
    """Read one checkMesh snapshot. Missing observations remain null."""
    if not isinstance(text, str):
        raise ValueError("checkMesh output must be text")
    text = text.replace("\r\n", "\n")
    if not re.search(r"^\s*Mesh stats\s*$", text, re.IGNORECASE | re.MULTILINE):
        raise ValueError("Missing native checkMesh mesh statistics")
    metrics = {
        f"{name}_total": _one(text, rf"^[ \t]*{name}[ \t]*:[ \t]*([0-9]+)[ \t]*$", int, name)
        for name in ("cells", "points", "faces")
    }
    for field, label in (("internal_faces_total", "internal faces"), ("boundary_patches_total", "boundary patches")):
        metrics[field] = _one(text, rf"^[ \t]*{label}[ \t]*:[ \t]*([0-9]+)[ \t]*$", int, field)
    families = {}
    for family in CELL_FAMILIES:
        name = r"[ _-]*".join(family.split("_"))
        count = _one(text, rf"^[ \t]*{name}[ \t]*:[ \t]*([0-9]+)(?=[ \t]|$)", int, family)
        families[family] = count
    metrics["cell_families"] = families
    for field, pattern in _QUALITY_PATTERNS.items():
        value = _one(text, rf"^[ \t]*{pattern}({_NUMBER})(?=[ \t,]|\.(?:[ \t]|$)|$)", float, field)
        metrics[field] = value if value is not None and isfinite(value) else None
    failed = _one(text, r"^[ \t]*Failed[ \t]+([0-9]+)[ \t]+mesh[ \t]+checks?\.?[ \t]*$", int,
                  "failed_mesh_checks")
    mesh_ok = re.search(r"^[ \t]*Mesh[ \t]+OK\.?[ \t]*$", text, re.IGNORECASE | re.MULTILINE) is not None
    metrics["mesh_ok"] = mesh_ok and failed in (None, 0)
    metrics["failed_mesh_checks"] = 0 if failed is None and mesh_ok else failed
    return metrics


class _BoundaryReader:
    """Read the ASCII OpenFOAM dictionary framing and patch list."""

    def __init__(self, text):
        tokens = []
        end = 0
        for match in _BOUNDARY_TOKEN.finditer(text):
            token = match.group()
            if match.start() != end:
                raise ValueError("Invalid boundary file token")
            end = match.end()
            if not token.isspace() and not token.startswith(("//", "/*")):
                tokens.append(token)
        if end != len(text):
            raise ValueError("Invalid boundary file suffix")
        self.tokens = iter(tokens)
        self.current = next(self.tokens, None)

    def take(self, expected=None):
        token = self.current
        if token is None or (expected is not None and token != expected):
            raise ValueError("Malformed OpenFOAM boundary file")
        self.current = next(self.tokens, None)
        return token

    def integer(self):
        token = self.take()
        if not re.fullmatch(r"[0-9]+", token):
            raise ValueError("A boundary count must be a nonnegative integer")
        return int(token)

    def value(self):
        stack = []
        values = []
        starts = {"(": ")", "[": "]", "{": "}"}
        if self.current == "{":
            stack.append("}")
            values.append(self.take("{"))
            while stack:
                self._value_token(stack, values, starts)
            if self.current == ";":
                self.take(";")
        else:
            while self.current != ";" or stack:
                self._value_token(stack, values, starts)
            self.take(";")
        return values

    def _value_token(self, stack, values, starts):
        token = self.take()
        if token in starts:
            stack.append(starts[token])
        elif token in starts.values():
            if not stack or stack.pop() != token:
                raise ValueError("Unbalanced OpenFOAM dictionary value")
        values.append(token)

    def dictionary(self):
        self.take("{")
        fields = {}
        while self.current != "}":
            name = self.take()
            if not _WORD.fullmatch(name) or name in fields:
                raise ValueError("Invalid or duplicate boundary field")
            fields[name] = self.value()
        self.take("}")
        return fields


def _patch_word(token):
    token = token.removeprefix('"').removesuffix('"')
    if not _WORD.fullmatch(token):
        raise ValueError("Invalid OpenFOAM patch name or type")
    return token


def parse_boundary_file(text):
    """Read patch types and contiguous face ranges from an ASCII boundary file."""
    reader = _BoundaryReader(text)
    if reader.current == "FoamFile":
        reader.take("FoamFile")
        header = reader.dictionary()
        if header.get("format", ["ascii"]) != ["ascii"]:
            raise ValueError("The OpenFOAM boundary file must be ASCII")
    count = reader.integer()
    reader.take("(")
    patches = {}
    previous_end = None
    for _ in range(count):
        name = _patch_word(reader.take())
        if name in patches:
            raise ValueError("Duplicate patch name")
        fields = reader.dictionary()
        if not all(len(fields.get(field, ())) == 1 for field in ("type", "nFaces", "startFace")):
            raise ValueError("Incomplete patch type or face range")
        n_faces, start = (fields[field][0] for field in ("nFaces", "startFace"))
        if not all(re.fullmatch(r"[0-9]+", value) for value in (n_faces, start)):
            raise ValueError("Invalid patch face range")
        n_faces, start = int(n_faces), int(start)
        if previous_end is not None and start != previous_end:
            raise ValueError("Noncontiguous OpenFOAM boundary face ranges")
        previous_end = start + n_faces
        patches[name] = {"type": _patch_word(fields["type"][0]), "nFaces": n_faces, "startFace": start}
    reader.take(")")
    if reader.current == ";":
        reader.take(";")
    if reader.current is not None:
        raise ValueError("Unexpected OpenFOAM boundary data after the patch list")
    return patches


def _number(value):
    try:
        return type(value) in (int, float) and isfinite(value)
    except OverflowError:
        return False


def evaluate_openfoam_metrics(metrics, *, max_non_ortho_deg=65.0, max_skewness=4.0):
    """Apply topology and native metric gates. Incomplete evidence fails closed."""
    if not isinstance(metrics, Mapping):
        raise ValueError("OpenFOAM metrics must be a mapping")
    if (not _number(max_non_ortho_deg) or not 0 <= max_non_ortho_deg <= 180
            or not _number(max_skewness) or max_skewness < 0):
        raise ValueError("Invalid OpenFOAM quality thresholds")
    hard, soft = [], []
    cells = metrics.get("cells_total")
    families = metrics.get("cell_families")
    if any(type(metrics.get(key)) is not int or metrics[key] <= 0
           for key in ("cells_total", "points_total", "faces_total")):
        hard.append("invalid_mesh_census")
    if (not isinstance(families, Mapping) or set(families) != set(CELL_FAMILIES)
            or any(type(value) is not int or value < 0 for value in families.values())
            or sum(families.values()) != cells):
        hard.append("invalid_cell_family_census")
    if (metrics.get("mesh_ok") is not True or type(metrics.get("failed_mesh_checks")) is not int
            or metrics["failed_mesh_checks"] != 0):
        hard.append("checkmesh_not_ok")
    volume = metrics.get("min_cell_volume_m3")
    if not _number(volume) or volume <= 0:
        hard.append("nonpositive_or_missing_cell_volume")
    aspect_ratio = metrics.get("max_aspect_ratio")
    if not _number(aspect_ratio) or aspect_ratio <= 0:
        hard.append("invalid_aspect_ratio")
    non_ortho = metrics.get("max_non_orthogonality_deg")
    average = metrics.get("avg_non_orthogonality_deg")
    if not _number(non_ortho) or not _number(average) or not 0 <= average <= non_ortho <= 180:
        hard.append("invalid_non_orthogonality")
    elif non_ortho > max_non_ortho_deg:
        soft.append("max_non_orthogonality_deg")
    skewness = metrics.get("max_skewness")
    if not _number(skewness) or skewness < 0:
        hard.append("invalid_skewness")
    elif skewness > max_skewness:
        soft.append("max_skewness")
    return {"status": "rejected" if hard else "limited" if soft else "accepted",
            "failed_gates": hard + soft,
            "thresholds": {"max_non_orthogonality_deg": max_non_ortho_deg, "max_skewness": max_skewness}}


def inspect_openfoam_case(case_dir, *, expected_patches=None, max_non_ortho_deg=65.0, max_skewness=4.0):
    """Inspect the saved native mesh and bind the report to the inspected inputs."""
    case_dir = Path(case_dir)
    log = (case_dir / "checkMesh.log").read_bytes()
    boundary = (case_dir / "constant" / "polyMesh" / "boundary").read_bytes()
    metrics = parse_checkmesh_log(log.decode("utf-8"))
    patches = parse_boundary_file(boundary.decode("utf-8"))
    result = evaluate_openfoam_metrics(metrics, max_non_ortho_deg=max_non_ortho_deg, max_skewness=max_skewness)
    nonempty = {name for name, patch in patches.items() if patch["nFaces"] > 0}
    ends = [patch["startFace"] + patch["nFaces"] for patch in patches.values()]
    first = next(iter(patches.values()), {}).get("startFace")
    if (not nonempty or max(ends, default=None) != metrics["faces_total"]
            or metrics["internal_faces_total"] not in (None, first)
            or metrics["boundary_patches_total"] not in (None, len(patches))):
        result["failed_gates"].append("invalid_boundary_face_census")
        result["status"] = "rejected"
    if expected_patches is not None and set(expected_patches) != nonempty:
        result["failed_gates"].append("unexpected_boundary_patches")
        result["status"] = "rejected"
    report = {
        "schema": SCHEMA, "backend": "openfoam", "cell_family": "snappy_hex_dominant",
        **result, "metrics": metrics, "patches": patches,
        "input_sha256": {"checkMesh.log": sha256(log).hexdigest(),
                         "constant/polyMesh/boundary": sha256(boundary).hexdigest()},
    }
    (case_dir / "openfoam-inspection.json").write_text(
        json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8", newline="\n"
    )
    return report
