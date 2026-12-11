"""Build and verify portable Fluent mesh handoff bundles."""

import argparse
from hashlib import file_digest
import json
from math import isfinite
from pathlib import Path
import re
import shutil
import stat
import sys


SCHEMA = "am13-solver-handoff/v1"
MANIFEST = "handoff-manifest.json"
JOURNAL = "fluent_check_mesh.jou"
CHECKSUMS = "SHA256SUMS"
_DIGEST = re.compile(r"[0-9a-f]{64}", re.IGNORECASE)
_FILENAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]*")
_LABEL = re.compile(r"[\w.-]+(?:(?: |:)[\w.-]+)*")
_SCHEMA_NAME = re.compile(r"[a-z0-9_.-]+/v[0-9]+")
_DEVICE = re.compile(r"CON|PRN|AUX|NUL|COM[1-9]|LPT[1-9]", re.IGNORECASE)
_ABSOLUTE_PATH = re.compile(
    rb"(?<![\w/])[A-Za-z]:[\\/]+[\w.-]+(?:[\\/][\w.-]+|\.[\w-]+)|\\\\[\w.-]+[\\/][\w.-]+|"
    rb"(?<![:/\w])/(?:[\w.-]+/)+[\w.-]+|\bfile\x3a/+", re.IGNORECASE,
)
_TEXT_DRIVE = re.compile(rb"(?<![\w/])[A-Za-z]:[\\/]")
_PASS = {"pass", "accepted", "verified"}
_BRIDGE_SCHEMA = "am12-cht-bridge-conversion/v1"

_SUMMARY = (
    "node_count", "cell_count", "face_count", "mesh_family", "cells_by_domain", "cell_families",
    "volumes_by_domain_m3", "source_volume_m3", "target_volume_m3",
    "paired_interface_faces", "matched_periodic_faces",
)
_QUALITY = (
    "minSJ", "minSICN", "minimum_orthogonal_quality", "minimum_orthogonal_quality_by_domain",
    "maximum_skewness", "maximum_volume_skewness", "maximum_aspect_ratio",
    "minimum_volume_m3", "min_cell_volume_m3", "min_det_jacobian_m3", "mesh_check",
)
_LAYERS = (
    "status", "n_layers", "layer_count", "target_wall_faces", "verified_faces", "violated_faces",
    "unknown_faces", "max_layer_relative_error", "max_total_height_relative_error",
    "faces", "verified_n_layer_faces", "verified_full_stack_faces", "relative_tolerance",
)
_GROUPS = {
    "domain_zones": ("kind", "cell_count", "cell_families", "target_volume_m3"),
    "face_zones": ("type", "face_count"),
    "interfaces": ("fluid_domain", "solid_domain", "face_count", "paired_face_count", "encoding"),
    "periodic_pairs": ("domain", "source_boundary", "target_boundary", "face_count",
                       "max_node_error_m", "export_mode", "translation_m"),
}


def _require(ok, message):
    if not ok:
        raise ValueError(message)


def _file_info(path):
    info = path.lstat()
    _require(stat.S_ISREG(info.st_mode) and not getattr(info, "st_file_attributes", 0) &
             stat.FILE_ATTRIBUTE_REPARSE_POINT, "Expected a regular file without link redirection")
    return info


def _identity(path):
    before = _file_info(path)
    with path.open("rb") as stream:
        digest = file_digest(stream, "sha256").hexdigest()
    after = _file_info(path)
    fields = ("st_dev", "st_ino", "st_size", "st_mtime_ns", "st_ctime_ns")
    _require(all(getattr(before, k) == getattr(after, k) for k in fields), "Input changed while hashing")
    return digest, after.st_size


def _mesh_name(name):
    _require(_FILENAME.fullmatch(name) and not _DEVICE.fullmatch(name.split(".", 1)[0]),
             "Mesh filename must be portable and use letters, digits, dots, underscores or hyphens")
    _require(name.lower().endswith((".msh", ".msh.h5")), "Expected a Fluent .msh or .msh.h5 mesh")
    return name


def _mesh_format(path):
    with path.open("rb") as stream:
        head = stream.read(8192)
        if path.name.lower().endswith(".msh.h5"):
            _require(head.startswith(b"\x89HDF\r\n\x1a\n"), "Missing HDF5 mesh signature")
            mesh_format = "fluent_msh_h5"
        else:
            _require(not head.lstrip().startswith(b"$MeshFormat"),
                     "Gmsh MSH cannot be opened by the Fluent check journal. Use mesh --bridge-fluent")
            _require(re.match(rb"\s*\(\s*[02](?:\s|\()", head) and re.search(rb"\(\s*2\s+[23]\s*\)", head),
                     "Missing Fluent MSH format header")
            mesh_format = "fluent_msh"
        tail = b""
        while head:
            block = tail + head
            _require(not _ABSOLUTE_PATH.search(block)
                     and (mesh_format != "fluent_msh" or not _TEXT_DRIVE.search(block)),
                     "Mesh contains a local absolute path")
            tail = head[-4096:]
            head = stream.read(1024 * 1024)
    return mesh_format


def _unique_object(pairs):
    result = dict(pairs)
    _require(len(result) == len(pairs), "Duplicate JSON object key")
    return result


def _read_json(path):
    _file_info(path)
    return json.loads(path.read_text(encoding="utf-8-sig"), object_pairs_hook=_unique_object)


def _mapping(value):
    _require(isinstance(value, dict), "Expected a JSON object")
    return value


def _label(value):
    return isinstance(value, str) and bool(_LABEL.fullmatch(value))


def _safe_summary(value):
    if value is None or type(value) in (bool, int) or _label(value):
        return
    if isinstance(value, float) and isfinite(value):
        return
    if isinstance(value, dict):
        for key, item in value.items():
            _require(_label(key), "Unsafe inspection summary key")
            _safe_summary(item)
        return
    if isinstance(value, (list, tuple)):
        for item in value:
            _safe_summary(item)
        return
    raise ValueError("Unsafe or unsupported value in inspection summary")


def _select(report, fields):
    report = _mapping(report)
    selected = {key: report[key] for key in fields if key in report}
    _safe_summary(selected)
    return selected


def _groups(report):
    return {
        key: {name: _select(row, fields) for name, row in _mapping(report[key]).items()}
        for key, fields in _GROUPS.items() if key in report
    }


def _bind_inspection(report, digest):
    _require(report.get("status") in _PASS, "Inspection report does not establish acceptance")
    identities = [
        report[key] for key in ("mesh_sha256", "fluent_sha256", "final_hdf5_sha256", "read_sha256", "saved_sha256")
        if key in report
    ]
    _require(identities and all(isinstance(value, str) and value.lower() == digest for value in identities),
             "Inspection SHA-256 does not match the packaged mesh")
    if report.get("schema") == _BRIDGE_SCHEMA or "topology_audit" in report:
        audit = _mapping(report["topology_audit"])
        census = ("node_count", "cell_count", "face_count")
        _require(audit.get("status") == "pass" and audit.get("mesh_sha256") == digest
                 and all(type(audit.get(key)) is int and audit[key] > 0 for key in census),
                 "Bridge topology audit does not bind the packaged mesh")
        for key in (*_SUMMARY, *_GROUPS):
            _require(key not in report or report[key] == audit.get(key),
                     "Bridge summary disagrees with its topology audit")


def _native_hdf_summary(report, digest):
    hdf_key, hash_key = {
        "am12-cht-bridge-acceptance/v1": ("mesh_hdf", "hdf_sha256"),
        "am11-03-gmsh-to-fluent-airfoil/v1": ("hdf_inspection", "mesh_sha256"),
    }.get(report.get("schema"), (None, None))
    if hdf_key is None:
        return {}, {}, {}
    hdf = _mapping(report.get(hdf_key))
    _require(hdf.get(hash_key) == digest and hdf.get("status") == "pass",
             "Independent native inspection does not bind the packaged mesh")
    summary = _select(hdf, _SUMMARY + ("native_face_count", "global_volume_m3"))
    layer_groups = {
        "wall_layers": hdf.get("wall_layers"),
        "interface_fluid_side_layers": hdf.get("interface_fluid_side_layers"),
        "wall_sequence_check": _mapping(hdf.get("wall_sequence_check", {})).get("groups"),
    }
    layers = {"status": "pass"}
    for label, rows in layer_groups.items():
        if rows is not None:
            layers[label] = {name.replace("/", ":"): _select(row, _LAYERS)
                             for name, row in _mapping(rows).items()}
    rows_by_kind = (
        ("domain_zones", hdf.get("domains", {}), ("kind", "cell_count", "native_volume_m3")),
        ("face_zones", hdf.get("boundary_zones", {}), ("type", "faces", "face_count")),
        ("interfaces", hdf.get("interfaces", {}), ("paired_faces", "fluid_domain", "solid_domain", "encoding")),
        ("periodic_pairs", hdf.get("periodic_pairs", {}),
         ("domain", "native_source", "native_target", "vector_m", "paired_faces", "max_vertex_error_m")),
    )
    groups = {key: {name: _select(row, fields) for name, row in _mapping(rows).items()}
              for key, rows, fields in rows_by_kind}
    return summary, layers, groups


def _inspection_summary(inspection, digest):
    if inspection is None:
        return {"status": "not_supplied", "scope": "artifact_integrity_only",
                "summary": {}, "native_quality": {}, "boundary_layers": {}}
    report = _mapping(inspection if isinstance(inspection, dict) else _read_json(Path(inspection)))
    schema = report.get("schema")
    _require(schema is None or isinstance(schema, str) and _SCHEMA_NAME.fullmatch(schema),
             "Invalid inspection schema name")
    upstream = {}
    if schema == "am12-hx-matrix/v1":
        cases = report.get("cases")
        _require(isinstance(cases, list), "Expected benchmark matrix cases")
        matches = [row for row in cases if isinstance(row, dict)
                   and isinstance(row.get("bridge"), dict) and row["bridge"].get("fluent_sha256") == digest]
        _require(len(matches) == 1 and matches[0].get("status") == "pass",
                 "No unique accepted benchmark row binds the packaged mesh")
        upstream = _mapping(matches[0].get("summary", {}))
        report = matches[0]["bridge"]
        bridge_audit = _mapping(report.get("topology_audit", {}))
        _require(bridge_audit and all(upstream.get(key) == bridge_audit.get(key)
                                     for key in ("cell_count", "node_count")),
                 "Benchmark inspection census differs from the bridge audit")

    elif schema == "auto-mesh-hx-result/v1":
        product = report
        bridge_record = _mapping(product.get("bridge"))
        evidence = _mapping(product.get("evidence"))
        report = _mapping(bridge_record.get("audit"))
        _require(product.get("status") == "pass" and bridge_record.get("status") == "pass"
                 and bridge_record.get("sha256") == digest
                 and product.get("mesh_sha256") == report.get("source_sha256") == evidence.get("source_sha256"),
                 "Unified mesh result does not bind both native and bridged artifacts")
        upstream = _mapping(evidence.get("summary", {}))
        _require(all(key not in upstream or upstream[key] == report.get(key)
                     for key in ("cell_count", "node_count")), "Unified mesh and bridge census disagree")
        upstream = {**upstream, **_select(evidence.get("native_quality", {}), _QUALITY),
                    **_select(evidence.get("boundary_layers", {}), _LAYERS)}

    _bind_inspection(report, digest)
    bridge = report.get("schema") == _BRIDGE_SCHEMA
    _require(schema not in {"am12-hx-matrix/v1", "auto-mesh-hx-result/v1"} or bridge,
             "Missing recognized Fluent bridge audit")
    native_summary, native_layers, native_groups = _native_hdf_summary(report, digest)
    flat_summary = report.get("summary", {})
    summary = {**native_summary, **_select(report, _SUMMARY), **_select(flat_summary, _SUMMARY)}
    native_quality = {**_select(report, _QUALITY), **_select(flat_summary, _QUALITY),
                      **_select(report.get("native_quality", {}), _QUALITY)}
    boundary_layers = {**native_layers, **_select(flat_summary, _LAYERS),
                       **_select(report.get("boundary_layers", {}), _LAYERS)}
    for key in ("solver_mesh_reopen", "solver_reopen", "meshing_quality"):
        native_quality.update(_select(report.get(key, {}), _QUALITY))
    if upstream:
        native_quality = {"gmsh_source": _select(upstream, _QUALITY)}
        layers = _select(upstream, _LAYERS)
        boundary_layers = {"gmsh_source": {"status": "pass", **layers}} if layers else {}
    result = {
        "status": report["status"], "source_schema": schema,
        "scope": "offline_bridge_conservation" if bridge else "supplied_mesh_inspection",
        "mesh_sha256": digest, "summary": summary, "native_quality": native_quality,
        "boundary_layers": boundary_layers, **native_groups, **_groups(report),
    }
    if bridge:
        source_hash = report.get("source_sha256")
        _require(isinstance(source_hash, str) and _DIGEST.fullmatch(source_hash), "Missing bridge source identity")
        result["source_mesh_sha256"] = source_hash.lower()
    _safe_summary({key: value for key, value in result.items() if key != "source_schema"})
    return result


def _journal(mesh_name):
    return (f'/file/read-case "{mesh_name}"\n/mesh/check\n/report/summary\n/exit yes\n').encode("ascii")


def build_handoff(mesh, out_dir, *, inspection=None, case_name=None):
    """Copy a Fluent mesh to an exclusive directory and return its bundle manifest."""
    source, target = Path(mesh), Path(out_dir)
    name = _mesh_name(source.name)
    default_name = name[:-7] if name.lower().endswith(".msh.h5") else name[:-4]
    case_name = case_name if case_name is not None else default_name
    _require(_label(case_name) and ":" not in case_name, "Case name must be a portable label")
    identity = _identity(source)
    mesh_format = _mesh_format(source)
    summary = _inspection_summary(inspection, identity[0])
    manifest = {
        "schema": SCHEMA, "case_name": case_name,
        "mesh": {"file": name, "format": mesh_format, "size_bytes": identity[1], "sha256": identity[0]},
        "inspection": summary, "journal": JOURNAL,
    }
    target.mkdir(parents=True, exist_ok=False)
    with source.open("rb") as incoming, (target / name).open("xb") as outgoing:
        shutil.copyfileobj(incoming, outgoing)
    _require(_identity(source) == _identity(target / name) == identity, "Mesh changed during packaging")
    (target / MANIFEST).write_bytes((json.dumps(manifest, indent=2, ensure_ascii=False, allow_nan=False)
                                     + "\n").encode("utf-8"))
    (target / JOURNAL).write_bytes(_journal(name))
    (target / CHECKSUMS).write_bytes("".join(
        f"{_identity(target / file)[0]}  {file}\n" for file in sorted((name, MANIFEST, JOURNAL))
    ).encode("ascii"))
    verify_handoff(target)
    return manifest


def _verify(root):
    info = root.lstat()
    _require(stat.S_ISDIR(info.st_mode) and not getattr(info, "st_file_attributes", 0) &
             stat.FILE_ATTRIBUTE_REPARSE_POINT, "Expected a bundle directory without link redirection")
    _file_info(root / CHECKSUMS)
    sums = {}
    checksum_text = (root / CHECKSUMS).read_bytes().decode("ascii")
    _require(checksum_text.endswith("\n"), "SHA256SUMS requires a terminal newline")
    for line in checksum_text[:-1].split("\n"):
        matches = re.fullmatch(r"([a-f0-9]{64})  ([A-Za-z0-9][A-Za-z0-9._-]*)", line)
        _require(matches is not None and matches[2] not in sums and matches[2] not in {".", ".."},
                 "Malformed or duplicate SHA256SUMS entry")
        sums[matches[2]] = matches[1]
    _require(len(sums) == 3 and {MANIFEST, JOURNAL} <= sums.keys() and CHECKSUMS not in sums,
             "Unexpected checksum inventory")
    _require({entry.name for entry in root.iterdir()} == {*sums, CHECKSUMS}, "Bundle inventory changed")
    sizes = {}
    for name, expected in sums.items():
        actual, sizes[name] = _identity(root / name)
        _require(actual == expected, f"SHA-256 mismatch for {name}")

    manifest = _mapping(_read_json(root / MANIFEST))
    _require(set(manifest) == {"schema", "case_name", "mesh", "inspection", "journal"}
             and manifest["schema"] == SCHEMA and manifest["journal"] == JOURNAL
             and _label(manifest["case_name"]) and ":" not in manifest["case_name"],
             "Malformed handoff manifest")
    mesh = _mapping(manifest["mesh"])
    name, = sums.keys() - {MANIFEST, JOURNAL}
    _mesh_name(name)
    _require(type(mesh.get("size_bytes")) is int and mesh == {
        "file": name, "format": _mesh_format(root / name), "size_bytes": sizes[name], "sha256": sums[name]
    }, "Mesh manifest is inconsistent with the package")
    inspection = _mapping(manifest["inspection"])
    if inspection.get("status") == "not_supplied":
        _require(inspection == _inspection_summary(None, sums[name]), "Invalid uninspected mesh record")
    else:
        _require(inspection.get("status") in _PASS and inspection.get("mesh_sha256") == sums[name]
                 and inspection.get("scope") in {"offline_bridge_conservation", "supplied_mesh_inspection"},
                 "Inspection manifest is inconsistent with the package")
        schema = inspection.get("source_schema")
        _require(schema is None or isinstance(schema, str) and _SCHEMA_NAME.fullmatch(schema),
                 "Invalid inspection schema name")
        _safe_summary({key: value for key, value in inspection.items() if key != "source_schema"})
    _require((root / JOURNAL).read_bytes() == _journal(name), "Fluent journal differs from the portable template")
    return {"status": "pass", "manifest": manifest, "mesh_sha256": sums[name], "files_verified": len(sums)}


def verify_handoff(out_dir):
    """Reopen the package, verify identity and reject altered payloads or manifests."""
    try:
        return _verify(Path(out_dir))
    except (OSError, TypeError, RecursionError) as exc:
        raise ValueError("Unreadable or malformed handoff package") from exc


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--mesh", type=Path)
    mode.add_argument("--verify", metavar="DIR", type=Path)
    parser.add_argument("--out-dir", type=Path)
    parser.add_argument("--inspection", type=Path)
    parser.add_argument("--case-name")
    args = parser.parse_args(argv)
    if args.mesh and args.out_dir is None:
        parser.error("--mesh requires --out-dir")
    if args.verify and any((args.out_dir, args.inspection, args.case_name)):
        parser.error("--verify takes only the bundle directory")
    try:
        result = (verify_handoff(args.verify) if args.verify else
                  build_handoff(args.mesh, args.out_dir, inspection=args.inspection, case_name=args.case_name))
    except (OSError, ValueError, TypeError) as exc:
        print(f"Handoff failed: {exc}", file=sys.stderr)
        return 1
    print(json.dumps(result, ensure_ascii=False, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
