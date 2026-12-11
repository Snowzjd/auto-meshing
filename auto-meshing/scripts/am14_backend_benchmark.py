"""Compare measured mesh evidence while preserving each backend's native metrics."""

from hashlib import sha256
import json
from math import isfinite
from pathlib import Path
import re

from am08_cad_contract import _reject_json_constant, _unique_json_keys


SCHEMA = "am14-backend-comparison/v1"
METRICS = {
    "gmsh": ("gmsh_min_sj", "gmsh_min_sicn"),
    "fluent": ("fluent_min_oq", "fluent_max_skewness"),
    "openfoam": ("openfoam_max_non_ortho_deg", "openfoam_max_skewness", "openfoam_min_cell_volume_m3"),
}
FAMILIES = {
    "all_hex", "hybrid_hex8_prism6", "hexcore", "poly_hexcore",
    "snappy_hex_dominant", "polyhedral", "tetrahedral",
}
STATUS = {"pass": "accepted", "accepted": "accepted", "limited": "limited",
          "rejected": "rejected", "fail": "rejected"}


def _label(value):
    # Labels are identifiers or short display text. Paths belong to the caller.
    if (not isinstance(value, str) or not value.strip() or len(value) > 160
            or any(not char.isprintable() for char in value)
            or re.search(r"(?<!\w)(?:[A-Za-z]:[\\/]|/|\\\\)", value)):
        raise ValueError("Invalid evidence label")
    return value


def _row(backend, case, version, family, cells, status, native):
    if ((family is not None and family not in FAMILIES)
            or (cells is not None and (type(cells) is not int or cells <= 0)) or status not in STATUS):
        raise ValueError("Invalid evidence family, cell count or status")
    values = dict.fromkeys(key for keys in METRICS.values() for key in keys)
    for key, value in zip(METRICS[backend], native, strict=True):
        if value is not None and (type(value) not in (int, float) or not isfinite(value)):
            raise ValueError(f"Invalid native metric {key}")
        values[key] = value
    if all(value is None for value in values.values()):
        raise ValueError("No measured native quality fields")
    return {"backend": backend, "case": _label(case), "version": _label(version) if version is not None else None,
            "cell_family": family, "cells_total": cells, "status": STATUS[status], **values}


def _gmsh(case, version, metrics, status, minima=None, *, family=None, cells=None):
    minima = {} if minima is None else minima
    quality = []
    for key in ("minSJ", "minSICN"):
        record = minima.get(key, {})
        quality.append(record.get("minimum", record.get("min", metrics.get(key))))
    return _row("gmsh", case, version, family or metrics.get("mesh_family"),
                cells if cells is not None else metrics.get("cell_count"), status, quality)


def _fluent(case, solver, family, status, native_skewness=None):
    version = solver.get("version")
    if version == "2022 R1":
        version = "V221"
    if native_skewness is None:
        native_skewness = solver.get("maximum_skewness")
    return _row("fluent", case, version, family, solver.get("cells"), status,
                (solver.get("minimum_orthogonal_quality"), native_skewness))


def _rows(report):
    """Schema-directed extraction. ASCII bridge receipts contain no Fluent quality."""
    schema = report["schema"]
    cases = report.get("cases")
    if schema == "am06-phase-acceptance/v1":
        for row in cases:
            if row.get("phase") != "unsupported":
                families = {kind for domain in row["cell_family_summary"].values() for kind in domain}
                family = "all_hex" if families == {"hex8"} else None
                yield _gmsh(row["case_name"], report["backend"]["version"], row, row["phase"],
                            family=family, cells=row["total_cells"])
    elif schema in {"am08-03-public-evidence/v1", "am12-02-hx-benchmarks-evidence/v1"}:
        for row in cases:
            version = row.get("gmsh_version") or report["backend"]["version"]
            yield _gmsh(row["case"], version, row.get("metrics", row.get("summary")), row["status"],
                        row.get("native_quality"))
    elif schema == "am08-04-step-evidence/v1":
        for case, row in cases.items():
            for grid, proof in row["grids"].items():
                yield _gmsh(f"{case} ({grid})", report["backend"]["gmsh_version"], proof["metrics"],
                            proof["status"], proof["native_quality"])
    elif schema == "am09-gci-triad-evidence/v1":
        mesh = report["native_triad"]
        for label, grid in mesh["grids"].items():
            yield _gmsh(f'{mesh["case"]} ({label})', mesh["gmsh_version"], grid, grid["status"])
    elif schema == "am10-gmsh-f01-comparison/v1":
        for row in report["attempts"]:
            yield _gmsh(f'{row["case"]} ({row["route"]})', row["gmsh_version"], row, row["status"],
                        row["native_quality"])
    elif schema == "am11-01-airfoil-step-gmsh-evidence/v1":
        row = report["native_reopen"]
        families = set(row["cell_families"])
        family = "hybrid_hex8_prism6" if families == {"hex8", "prism6"} else None
        yield _gmsh("NACA 0020 airfoil fin", report["backend"]["gmsh_version"], row, row["status"],
                    row["native_quality"], family=family)
    elif schema == "am11-02-fluent-v221-airfoil-evidence/v1":
        for row in report["attempts"]:
            yield _fluent(f'NACA 0020 airfoil fin ({row["name"]})', row["solver_reopen"],
                          row["mesh_family"], row["status"])
    elif schema == "am11-03-gmsh-to-fluent-airfoil/v1":
        families = set(report["hdf_inspection"]["cell_families"])
        family = "hybrid_hex8_prism6" if families == {"hex", "prism"} else None
        yield _fluent("NACA 0020 airfoil fin (bridge)", report["solver_reopen"], family, report["status"])
    elif schema == "am12-01-cht-bridge-evidence/v1":
        families = {kind for domain in report["conversion"]["domain_zones"].values()
                    for kind in domain["cell_families"]}
        solver = dict(report["solver_mesh_reopen"], cells=report["mesh_hdf"]["cell_count"])
        yield _fluent(report["benchmark"], solver, "all_hex" if families == {"hex8"} else None,
                      report["status"], report["meshing_quality"]["maximum_volume_skewness"])
    elif schema == "am14-openfoam-inspection/v1":
        if report["backend"] != "openfoam" or report["cell_family"] != "snappy_hex_dominant":
            raise ValueError("Invalid OpenFOAM inspection identity")
        metrics = report["metrics"]
        yield _row("openfoam", report.get("case", "OpenFOAM"), report.get("version"),
                   report["cell_family"], metrics.get("cells_total"), report["status"],
                   (metrics.get("max_non_orthogonality_deg"), metrics.get("max_skewness"),
                    metrics.get("min_cell_volume_m3")))
    else:
        raise ValueError("Unsupported backend evidence schema")


_COLUMNS = (
    ("case", "Case"), ("backend", "Backend"), ("cell_family", "Mesh family"),
    ("cells_total", "Cells"), ("status", "Status"), ("gmsh_min_sj", "Gmsh minSJ"),
    ("gmsh_min_sicn", "Gmsh minSICN"), ("fluent_min_oq", "Fluent min OQ"),
    ("fluent_max_skewness", "Fluent max skew"), ("openfoam_max_non_ortho_deg", "OF max non-orth. (deg)"),
    ("openfoam_max_skewness", "OF max skew"), ("openfoam_min_cell_volume_m3", "OF min volume (m3)"),
)
_TEX_HEADERS = (
    "Case", "Backend", "Mesh family", "Cells", "Gate",
    r"\shortstack{Gmsh\\minSJ}", r"\shortstack{Gmsh\\minSICN}",
    r"\shortstack{Fluent\\min OQ}", r"\shortstack{Fluent\\max skew}",
    r"\shortstack{OF\\non-orth. (deg)}", r"\shortstack{OF\\max skew}",
    r"\shortstack{OF\\min vol. (m$^3$)}",
)
_TEX_REPLACEMENTS = {
    "\\": r"\textbackslash{}", "{": r"\{", "}": r"\}", "_": r"\_", "%": r"\%",
    "&": r"\&", "#": r"\#", "$": r"\$", "~": r"\textasciitilde{}", "^": r"\textasciicircum{}",
    "|": r"\textbar{}", "<": r"\textless{}", ">": r"\textgreater{}",
}


def _display(value, missing):
    if value is None:
        return missing
    return f"{value:.6g}" if isinstance(value, float) else str(value)


def _markdown(rows):
    lines = ["# Native mesh quality by backend", "",
             "Quality columns use the named backend's native definitions. OF denotes OpenFOAM.", "",
             "| " + " | ".join(title for _, title in _COLUMNS) + " |",
             "| " + " | ".join("---" for _ in _COLUMNS) + " |"]
    for row in rows:
        values = [_display(row[key], "—").replace("\\", "\\\\").replace("|", r"\|") for key, _ in _COLUMNS]
        lines.append("| " + " | ".join(values) + " |")
    return "\n".join(lines) + "\n"


def _latex(rows):
    eol = r" \\"
    lines = [
        r"% Requires \usepackage{booktabs}. The table spans both columns.",
        r"\begin{table*}[t]", r"\centering",
        r"\caption{Native mesh quality. OF: OpenFOAM. Gates: A accepted, L limited, R rejected.}",
        r"\scriptsize", r"\setlength{\tabcolsep}{1.2pt}",
        r"\begin{tabular}{@{}p{0.14\textwidth}lp{0.11\textwidth}rlrrrrrrr@{}}",
        r"\toprule", " & ".join(_TEX_HEADERS) + eol, r"\midrule",
    ]
    for row in rows:
        values = []
        for key, _ in _COLUMNS:
            value = row[key]
            raw = f"{value:.3g}" if isinstance(value, float) else _display(value, "---")
            if key == "backend" and raw == "openfoam":
                raw = "OF"
            if key == "status":
                raw = raw[0].upper()
            escaped = "".join(_TEX_REPLACEMENTS.get(char, char) for char in raw)
            if key == "cell_family":
                escaped = escaped.replace(r"\_", r"\_\allowbreak{}")
            values.append(escaped)
        lines.append(" & ".join(values) + eol)
    lines.extend((r"\bottomrule", r"\end{tabular}", r"\end{table*}"))
    return "\n".join(lines) + "\n"


def build_comparison(evidence_paths, *, out_dir=None):
    """Read public evidence JSON and optionally write three portable reports."""
    rows = []
    for path in evidence_paths:
        data = Path(path).read_bytes()
        report = json.loads(data.decode("utf-8-sig"), object_pairs_hook=_unique_json_keys,
                            parse_constant=_reject_json_constant)
        if not isinstance(report, dict):
            raise ValueError("Expected a backend evidence object")
        try:
            extracted = list(_rows(report))
        except (AttributeError, KeyError, TypeError) as exc:
            raise ValueError("Incomplete backend evidence") from exc
        provenance = {"evidence_schema": report["schema"], "evidence_sha256": sha256(data).hexdigest()}
        rows.extend({**row, **provenance} for row in extracted)
    if not rows:
        raise ValueError("Comparison requires at least one measured mesh")
    result = {"schema": SCHEMA, "metric_policy": "native_only_no_conversion", "rows": rows}
    if out_dir is not None:
        out = Path(out_dir)
        outputs = {
            "comparison.json": json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
            "comparison.md": _markdown(rows),
            "comparison.tex": _latex(rows),
        }
        out.mkdir(parents=True, exist_ok=True)
        if any((out / name).exists() or (out / name).is_symlink() for name in outputs):
            raise FileExistsError("Comparison outputs already exist")
        for name, content in outputs.items():
            with (out / name).open("x", encoding="utf-8", newline="\n") as stream:
                stream.write(content)
    return result
