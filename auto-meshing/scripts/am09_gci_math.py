"""Calculate three-grid Celik/Roache GCI and export publication tables.

Supply grids keyed by fine, medium and coarse, or an array in that order
(with optional distinct level keys). Each row carries the observed metrics
and a mesh identity. A common optional volume is the same V on all rows.
Numeric errors and GCI values in JSON are fractions. Tables use percentages.
The metric origin is declared evidence provenance, not certified by this
calculator. An optional binding receipt can be carried through the report.
"""

import argparse
import csv
from decimal import Decimal
import html
import io
import json
import math
from pathlib import Path
import re


REQUEST_SCHEMA = "am09-gci-request/v1"
REPORT_SCHEMA = "am09-gci-report/v1"
LEVELS = ("fine", "medium", "coarse")
ORIGINS = ("solver_verified", "synthetic_verification_only")
RESIDUAL_LIMIT = 1e-10
STATUS_SCOPE = "Pass means the numerical calculation completed. Assess grid independence from the convergence and asymptotic-range results."
_HASH = re.compile(r"[0-9a-fA-F]{64}\Z")


def _object(value, context):
    if not isinstance(value, dict):
        raise ValueError(f"{context} must be an object")
    return value


def _number(value, context, positive=False):
    if type(value) not in (int, float):
        raise ValueError(f"{context} must be a finite number")
    try:
        result = float(value)
    except OverflowError as exc:
        raise ValueError(f"{context} is outside the numeric range") from exc
    if not math.isfinite(result) or (positive and result <= 0.0):
        detail = "a positive finite number" if positive else "a finite number"
        raise ValueError(f"{context} must be {detail}")
    return result


def _label(value, context):
    if (not isinstance(value, str) or not value.strip()
            or any(ord(char) < 32 or ord(char) == 127 for char in value)):
        raise ValueError(f"{context} must be a nonempty string without control characters")
    return value


def _sha(value, context):
    if not isinstance(value, str) or _HASH.fullmatch(value) is None:
        raise ValueError(f"{context} must be a 64-character hexadecimal SHA-256")
    return value.lower()


def _grid_mapping(value):
    if isinstance(value, list) and len(value) == 3:
        rows = [_object(row, "grid row") for row in value]
        if any("level" in row for row in rows):
            if any(not isinstance(row.get("level"), str) for row in rows):
                raise ValueError("Every ordered grid row must have a level when any level is given")
            value = {row["level"]: row for row in rows}
        elif all(isinstance(row.get("label"), str) and row["label"] in LEVELS for row in rows):
            value = {row["label"]: row for row in rows}
        else:
            value = dict(zip(LEVELS, rows))
    if not isinstance(value, dict) or set(value) != set(LEVELS):
        raise ValueError("grids must contain exactly fine, medium and coarse")
    return value


def _parse_grids(request):
    raw = _grid_mapping(request.get("grids"))
    grids, names = {}, None
    for level in LEVELS:
        row = _object(raw[level], f"grids.{level}")
        label = _label(row.get("label"), f"{level}.label")
        cells = row.get("cell_count")
        if type(cells) is not int or cells <= 0:
            raise ValueError(f"{level}.cell_count must be a positive integer")
        dimension = row.get("dimension", request.get("dimension", 3))
        if type(dimension) is not int or dimension not in (2, 3):
            raise ValueError(f"{level}.dimension must be 2 or 3")
        if "dimension" in request and dimension != request["dimension"]:
            raise ValueError(f"{level}.dimension differs from the request dimension")
        metrics = _object(row.get("metrics"), f"{level}.metrics")
        if not metrics:
            raise ValueError(f"{level}.metrics must contain at least one value")
        metrics = {_label(key, "metric name"): _number(value, f"{level}.metrics.{key}")
                   for key, value in metrics.items()}
        if names is None:
            names = set(metrics)
        elif set(metrics) != names:
            raise ValueError("metrics must contain the same names on all three grids")
        grids[level] = {
            "label": label, "cell_count": cells, "dimension": dimension,
            "mesh_sha256": _sha(row.get("mesh_sha256"), f"{level}.mesh_sha256"),
            "first_cell_height_m": _number(row.get("first_cell_height_m"),
                                           f"{level}.first_cell_height_m", positive=True),
            "metrics": metrics,
        }
        if "domain_volume_m3" in row:
            grids[level]["domain_volume_m3"] = _number(row["domain_volume_m3"],
                                                       f"{level}.domain_volume_m3", positive=True)
    rows = [grids[level] for level in LEVELS]
    fine, medium, coarse = [row["cell_count"] for row in rows]
    if not fine > medium > coarse:
        raise ValueError("cell_count order must be fine > medium > coarse > 0")
    if len({row["mesh_sha256"] for row in rows}) != 3:
        raise ValueError("mesh_sha256 must be distinct for all three grids")
    if len({row["dimension"] for row in rows}) != 1:
        raise ValueError("dimension must be the same on all three grids")
    volumes = {row.get("domain_volume_m3") for row in rows}
    if len(volumes) != 1:
        raise ValueError("domain_volume_m3 must be absent on all grids or identical on all grids")
    heights = [row["first_cell_height_m"] for row in rows]
    if max(heights) / min(heights) > 1.01:
        raise ValueError("first_cell_height_m maximum pairwise relative drift exceeds 1%")
    return grids


def _binding(value):
    receipt = _object(value, "binding")
    for key, item in receipt.items():
        if key in ("triad_manifest_sha256", "observations_sha256"):
            _sha(item, f"binding.{key}")
        elif key == "mesh_files_verified":
            if type(item) is not bool:
                raise ValueError("binding.mesh_files_verified must be boolean")
        elif key == "solver_receipt_sha256_by_grid":
            digests = _object(item, f"binding.{key}")
            if set(digests) != set(LEVELS):
                raise ValueError(f"binding.{key} must contain all three grids")
            for level, digest in digests.items():
                _sha(digest, f"binding.{key}.{level}")
        else:
            raise ValueError(f"unknown binding field: {key}")
    return receipt


def _log_ratio(larger, smaller):
    """Use log1p for adjacent values and avoid overflowing ratios."""
    try:
        delta = (larger - smaller) / smaller
    except OverflowError:
        delta = math.inf
    if math.isfinite(delta):
        return math.log1p(delta)
    return math.log(larger) - math.log(smaller)


def _tail_difference(x, ratio, sign):
    """log(1-s*exp(-ratio*x)) - log(1-s*exp(-x))."""
    t = min(x, ratio * x)
    delta = abs(ratio - 1.0) * x
    numerator = math.exp(-t) * -math.expm1(-delta)
    direction = 1 if ratio >= 1.0 else -1
    if sign == 1:
        den = -math.expm1(-t)
        if den == 0.0:
            return math.log(ratio)
        fraction = numerator / den
        if not math.isfinite(fraction):
            return math.log(-math.expm1(-ratio*x)) - math.log(-math.expm1(-x))
        return direction * math.log1p(fraction)
    return -direction * math.log1p(numerator / (1.0 + math.exp(-t - delta)))


def _bisect(function, lo, hi):
    left, right = function(lo), function(hi)
    if left == 0.0:
        return lo
    if right == 0.0:
        return hi
    if (left < 0.0) == (right < 0.0):
        raise ArithmeticError("Celik root is not bracketed")
    for _ in range(256):
        mid = lo + 0.5 * (hi - lo)
        if mid == lo or mid == hi:
            break
        value = function(mid)
        if value == 0.0:
            return mid
        if (value < 0.0) == (left < 0.0):
            lo, left = mid, value
        else:
            hi, right = mid, value
    return lo if abs(left) < abs(right) else hi


def _root_above(function, lo, increasing):
    hi = max(1.0, lo * 2.0)
    for _ in range(1024):
        value = function(hi)
        if (value >= 0.0 if increasing else value <= 0.0):
            return _bisect(function, lo, hi)
        hi *= 2.0
        if not math.isfinite(hi):
            break
    raise ArithmeticError("positive Celik root exceeds numeric range")


def _negative_branch_derivative(x, ratio):
    """Derivative of monotonic B in the only range needing a minimum, 2<ratio<3."""
    if ratio*x < 1e-2:
        first = (ratio - 3.0) / 2.0
        quadratic = (ratio**2 - 1.0) * x / 12.0
        quartic = (ratio**4 - 1.0) * x**3 / 720.0
        return first + quadratic - quartic
    first = ratio / math.expm1(ratio*x) if ratio*x < 709.0 else 0.0
    second = 1.0 / math.expm1(x) if x < 709.0 else 0.0
    return ratio - 2.0 + first - second


def _order(a, b, log_difference_ratio, sign):
    """Find all positive fixed points by the exact topology of two branches.

    For x=p*ln(r21), rho=ln(r32)/ln(r21) and L=ln(abs(e32/e21)), the
    implicit equation is L=A(x) or L=B(x). A(x)=rho*x+D(x) is strictly
    increasing and B(x)=A(x)-2*x; D is the difference of logarithmic
    tails. In the monotonic case B is decreasing when 1<rho<=2 and
    strictly convex for rho>2. The latter has at most one turning point.
    The oscillatory case has a B root only if rho>2, when the A solution
    guarantees ambiguity. This avoids fixed-point iteration branch bias.
    """
    limit = RESIDUAL_LIMIT
    rho = 3.0 if b == 3.0 * a else b / a
    L = log_difference_ratio
    if a == b:
        x, branch = L, "equal_refinement"
    else:
        A0 = math.log(rho) if sign == 1 else 0.0

        def A(value):
            return rho * value + _tail_difference(value, rho, sign)

        def B(value):
            return (rho - 2.0) * value + _tail_difference(value, rho, sign)

        plus = L > A0
        if sign == -1:
            if rho > 2.0:
                raise ArithmeticError("ambiguous positive apparent order on two Celik branches")
            x, branch = _root_above(lambda v: A(v) - L, 0.0, True), "positive"
        elif rho <= 2.0:
            if plus:
                x, branch = _root_above(lambda v: A(v) - L, 0.0, True), "positive"
            elif 1.0 < rho and L < A0:
                x, branch = _root_above(lambda v: B(v) - L, 0.0, False), "negative"
            else:
                raise ArithmeticError("no positive apparent order solves the Celik equation")
        elif plus:
            raise ArithmeticError("ambiguous positive apparent order on two Celik branches")
        elif rho >= 3.0:
            raise ArithmeticError("no positive apparent order solves the Celik equation")
        else:
            minimum = _root_above(lambda v: _negative_branch_derivative(v, rho), 0.0, True)
            bottom = B(minimum)
            if math.isclose(L, bottom, rel_tol=1e-13, abs_tol=1e-15):
                raise ArithmeticError("Celik root at or near a turning point is not identifiable")
            if L < bottom:
                raise ArithmeticError("no positive apparent order solves the Celik equation")
            if L < A0:
                raise ArithmeticError("ambiguous positive apparent order on the negative Celik branch")
            x, branch = _root_above(lambda v: B(v) - L, minimum, True), "negative"

    p = x / a
    if not (math.isfinite(p) and p > 0.0):
        raise ArithmeticError("apparent order is nonpositive or outside the numeric range")
    # Re-evaluate at the returned p, not only at the solver's scaled variable.
    x = p * a
    q = (1.0 - rho) * x - _tail_difference(x, rho, sign)
    right = abs(math.fsum((L, q))) / a
    residual = abs(p - right)
    if not math.isfinite(residual) or residual >= limit:
        raise ArithmeticError("apparent order does not meet the Celik equation residual limit")
    return p, x, p * b, residual, branch


def _metric(values, a, b, factor):
    fine, medium, coarse = values
    e21 = _number(medium - fine, "epsilon_21")
    e32 = _number(coarse - medium, "epsilon_32")
    result = {
        "values": dict(zip(LEVELS, values)), "epsilon_21": e21, "epsilon_32": e32,
        "classification": None, "status": "not_applicable", "apparent_order_p": None,
        "equation_residual": None, "celik_branch": None, "richardson_extrapolated_21": None,
        "relative_error_21": None, "relative_error_32": None,
        "extrapolated_relative_error_21": None, "gci_fine_21": None, "gci_medium_32": None,
        "asymptotic_ratio": None, "warnings": [],
    }
    warnings = result["warnings"]

    def record(key, operation):
        try:
            value = operation()
            if math.isfinite(value):
                result[key] = value
            else:
                warnings.append(f"{key} is outside the finite numeric range")
        except ZeroDivisionError:
            warnings.append(f"{key} is undefined because its reference value is zero")
        except (OverflowError, ValueError):
            warnings.append(f"{key} is outside the finite numeric range")

    def divide_exponential(value, x):
        if x < 1.0:
            return value / math.expm1(x)
        return value * math.exp(-x) / -math.expm1(-x)

    record("relative_error_21", lambda: abs(e21) / abs(fine))
    record("relative_error_32", lambda: abs(e32) / abs(medium))
    if e21 == 0.0 or e32 == 0.0:
        result["classification"] = "exact_zero_change"
        warnings.append("At least one successive difference is exactly zero, so order and GCI are undefined.")
        return result
    if abs(e21) >= abs(e32):
        result["classification"] = "divergent"
        warnings.append("Fine-to-medium change does not decrease, so no convergence GCI is reported.")
        return result
    sign = 1 if (e21 > 0.0) == (e32 > 0.0) else -1
    result["classification"] = "monotonic_convergence" if sign == 1 else "oscillatory_convergence"
    try:
        p, x, y, residual, branch = _order(a, b, _log_ratio(abs(e32), abs(e21)), sign)
    except (ArithmeticError, ValueError) as exc:
        result["status"] = "unresolved_order"
        warnings.append(str(exc))
        return result
    result.update(apparent_order_p=p, equation_residual=residual, celik_branch=branch)
    if branch == "negative":
        warnings.append("Only the negative signed branch of the absolute-value Celik equation has a positive root.")
    record("richardson_extrapolated_21", lambda: fine - divide_exponential(e21, x))
    extrapolated = result["richardson_extrapolated_21"]
    if extrapolated is not None:
        record("extrapolated_relative_error_21", lambda: abs(fine - extrapolated) / abs(extrapolated))
    if result["relative_error_21"] is not None:
        record("gci_fine_21", lambda: factor * divide_exponential(result["relative_error_21"], x))
    if result["relative_error_32"] is not None:
        record("gci_medium_32", lambda: factor * divide_exponential(result["relative_error_32"], y))
    for key in ("gci_fine_21", "gci_medium_32"):
        if result[key] == 0.0:
            result[key] = None
            warnings.append(f"{key} is below the representable positive numeric range")
    g21, g32 = result["gci_fine_21"], result["gci_medium_32"]
    if g21 is not None and g32 is not None:
        record("asymptotic_ratio", lambda: math.exp(math.fsum((math.log(g32), -math.log(g21), -x))))
    ratio = result["asymptotic_ratio"]
    if ratio is not None and not 0.85 <= ratio <= 1.15:
        warnings.append("Asymptotic range ratio is outside [0.85, 1.15].")
    keys = ("gci_fine_21", "gci_medium_32", "asymptotic_ratio", "extrapolated_relative_error_21")
    result["status"] = "computed" if all(result[key] is not None for key in keys) else "partial"
    return result


def calculate_gci(request):
    """Validate an AM-09 request and return a provenance-labelled GCI report."""
    request = _object(request, "request")
    if request.get("schema") != REQUEST_SCHEMA:
        raise ValueError(f"request schema must be {REQUEST_SCHEMA}")
    origin = request.get("metric_origin")
    if origin not in ORIGINS:
        raise ValueError("metric_origin must be solver_verified or synthetic_verification_only")
    if "dimension" in request and (type(request["dimension"]) is not int or request["dimension"] not in (2, 3)):
        raise ValueError("dimension must be 2 or 3")
    factor = _number(request.get("safety_factor", 1.25), "safety_factor", positive=True)
    grids = _parse_grids(request)
    fine, medium, coarse = (grids[level]["cell_count"] for level in LEVELS)
    dimension = grids["fine"]["dimension"]
    volume = grids["fine"].get("domain_volume_m3")
    log_v = math.log(volume) if volume is not None else 0.0
    warnings = []
    if volume is not None and dimension == 2:
        warnings.append("For dimension=2 with domain_volume_m3, supplied V is used algebraically. "
                        "Equivalent sizes have units m^(3/2); the common V cancels from refinement ratios.")
    for row in grids.values():
        row["equivalent_h"] = _number(math.exp((log_v - math.log(row["cell_count"])) / dimension),
                                      "equivalent_h", positive=True)
    a, b = _log_ratio(fine, medium) / dimension, _log_ratio(medium, coarse) / dimension
    for multiple in (1, 2, 3):
        if medium ** (multiple + 1) == fine ** multiple * coarse:
            # Keep exact algebraic branch boundaries independent of rounding in log().
            b = multiple * a
            break
    try:
        r21, r32 = math.exp(a), math.exp(b)
    except OverflowError as exc:
        raise ValueError("refinement ratios exceed the numeric range") from exc
    for label, ratio in (("r21", r21), ("r32", r32)):
        if not math.isfinite(ratio) or ratio <= 1.0:
            raise ValueError(f"{label} must be representable and strictly greater than one")
        if ratio < 1.3:
            warnings.append(f"{label} is below 1.3.")
    metrics = {name: _metric([grids[level]["metrics"][name] for level in LEVELS], a, b, factor)
               for name in sorted(grids["fine"]["metrics"])}
    report = {
        "schema": REPORT_SCHEMA, "metric_origin": origin,
        "status": "pass" if all(item["status"] == "computed" for item in metrics.values()) else "inconclusive",
        "status_scope": STATUS_SCOPE,
        "dimension": dimension, "domain_volume_m3": volume,
        "equivalent_h_units": "dimensionless" if volume is None else ("m" if dimension == 3 else "m^(3/2)"),
        "r21": r21, "r32": r32, "safety_factor": factor, "grids": grids,
        "metrics": metrics, "warnings": warnings,
    }
    if "binding" in request:
        report["binding"] = _binding(request["binding"])
    return report


_COLUMNS = (
    "Metric", "Fine", "Medium", "Coarse", "Classification", "Status", "p",
    "Extrapolated", "e_a21 (%)", "e_ext21 (%)", "e_a32 (%)",
    "GCI fine21 (%)", "GCI medium32 (%)", "R_asym",
)


def _table_rows(report):
    errors = ("relative_error_21", "extrapolated_relative_error_21", "relative_error_32",
              "gci_fine_21", "gci_medium_32")
    for name, metric in report["metrics"].items():
        yield [name, *(metric["values"][level] for level in LEVELS), metric["classification"],
               metric["status"], metric["apparent_order_p"], metric["richardson_extrapolated_21"],
               *(_percent(metric[key]) for key in errors), metric["asymptotic_ratio"]]


def _percent(value):
    if value is None:
        return None
    # Decimal scaling preserves even valid ratios near the upper float limit.
    return Decimal(str(value)) * 100


def _display(value):
    if value is None:
        return "—"
    if isinstance(value, str):
        return value
    if value == 0:
        return "0"
    return format(value, ".8g")


def _format_md(value):
    return html.escape(_display(value), quote=False).replace("\\", "\\\\").replace("|", "\\|").replace("`", "\\`")


def _summary_text(report):
    return (f"Metric origin: {report['metric_origin']}. "
            f"Refinement ratios r21 = {_display(report['r21'])}, r32 = {_display(report['r32'])}. "
            f"Safety factor = {_display(report['safety_factor'])}.")


def _notes(report):
    return [*report["warnings"],
            *(f"{name}: {warning}" for name, metric in report["metrics"].items() for warning in metric["warnings"])]


def render_markdown(report):
    rows = [f"**{_format_md(_summary_text(report))}**", "",
            _format_md(STATUS_SCOPE), "",
            "| " + " | ".join(_COLUMNS) + " |",
            "| " + " | ".join("---" for _ in _COLUMNS) + " |"]
    rows.extend("| " + " | ".join(map(_format_md, row)) + " |" for row in _table_rows(report))
    if notes := _notes(report):
        rows.extend(["", *(f"- {_format_md(note)}" for note in notes)])
    return "\n".join(rows) + "\n"


def render_csv(report):
    stream = io.StringIO(newline="")
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow((*_COLUMNS, "Metric origin", "r21", "r32", "Safety factor", "Status scope", "Warnings"))
    for row, metric in zip(_table_rows(report), report["metrics"].values()):
        # Retain values for CSV readers and protect user-supplied metric names in spreadsheets.
        if row[0].lstrip().startswith(("=", "+", "-", "@")):
            row[0] = "'" + row[0]
        warnings = [*report["warnings"], *metric["warnings"]]
        writer.writerow((*row, report["metric_origin"], report["r21"], report["r32"],
                         report["safety_factor"], STATUS_SCOPE, " | ".join(warnings)))
    return stream.getvalue()


def _format_tex(value):
    if value is None:
        return "--"
    escapes = {"\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "$": r"\$", "#": r"\#",
               "_": r"\_", "{": r"\{", "}": r"\}", "~": r"\textasciitilde{}",
               "^": r"\textasciicircum{}", "<": r"\textless{}", ">": r"\textgreater{}"}
    return "".join(escapes.get(char, char) for char in _display(value))


def render_latex(report):
    # Two compact panels fit a full-width journal float and keep the numeric
    # columns distinct from potentially long classification labels.
    def panel(headers, rows):
        lines = [r"\begin{tabular}{p{0.25\textwidth}rrrrrr}", r"\toprule",
                 " & ".join(headers) + r" \\", r"\midrule"]
        lines.extend(" & ".join(map(_format_tex, row)) + r" \\" for row in rows)
        return [*lines, r"\bottomrule", r"\end{tabular}"]

    rows = list(_table_rows(report))
    counts = [str(report["grids"][level]["cell_count"]) for level in LEVELS]
    heights = [_display(report["grids"][level]["first_cell_height_m"]) for level in LEVELS]
    lines = [r"% Requires \usepackage{booktabs}", f"% Metric origin: {report['metric_origin']}",
             r"\begin{table*}[htbp]", r"\centering",
             r"\caption{" + _format_tex(_summary_text(report)) + "}",
             r"\small", r"\setlength{\tabcolsep}{4pt}",
             "Fine / medium / coarse cells: " + " / ".join(counts)
             + r"; $y_1$ (m): " + " / ".join(heights) + r".\par\smallskip"]
    lines.extend(panel(("Metric", r"$\phi_1$", r"$\phi_2$", r"$\phi_3$", r"$p$", r"$\phi_{\rm ext}^{21}$", r"$R_{\rm asym}$"),
                       ([row[i] for i in (0, 1, 2, 3, 6, 7, 13)] for row in rows)))
    lines.append(r"\par\medskip")
    lines.extend(panel(("Metric", r"$e_a^{21}$", r"$e_{\rm ext}^{21}$", r"$e_a^{32}$",
                        r"GCI$_{\rm fine}^{21}$", r"GCI$_{\rm med}^{32}$", "Units"),
                       ([row[i] for i in (0, 8, 9, 10, 11, 12)] + ["%"] for row in rows)))
    lines.extend([r"\par\smallskip", r"\footnotesize", _format_tex(STATUS_SCOPE) + r"\par"])
    lines.extend(_format_tex(f"{row[0]}: {row[4]} ({row[5]}).") + r"\par" for row in rows)
    if notes := _notes(report):
        lines.extend(_format_tex(note) + r"\par" for note in notes)
    lines.append(r"\end{table*}")
    return "\n".join(lines) + "\n"


def _unique_object(items):
    result = {}
    for key, value in items:
        if key in result:
            raise ValueError(f"duplicate JSON field: {key}")
        result[key] = value
    return result


def _reject_constant(value):
    raise ValueError(f"{value} is not a valid JSON number")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("request", type=Path)
    for option in ("out", "md", "csv", "tex"):
        parser.add_argument(f"--{option}", type=Path)
    args = parser.parse_args(argv)
    paths = [path.resolve() for path in (args.request, args.out, args.md, args.csv, args.tex) if path is not None]
    try:
        if len(set(paths)) != len(paths):
            raise ValueError("request and output paths must be distinct")
        request = json.loads(args.request.read_text(encoding="utf-8-sig"),
                             object_pairs_hook=_unique_object, parse_constant=_reject_constant)
        report = calculate_gci(request)
        payload = json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
        exports = ((args.out, lambda: payload), (args.md, lambda: render_markdown(report)),
                   (args.csv, lambda: render_csv(report)), (args.tex, lambda: render_latex(report)))
        for path, render in exports:
            if path is not None:
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(render(), encoding="utf-8", newline="\n")
        if args.out is None:
            print(payload, end="")
    except (OSError, ValueError, ArithmeticError) as exc:
        parser.exit(2, f"am09_gci_math: {exc}\n")
    return 0 if report["status"] == "pass" else 1


if __name__ == "__main__":
    raise SystemExit(main())
