#!/usr/bin/env python3
"""Fill an existing native CAD prism shell with V221; do not certify CAD provenance."""
import argparse
import json
import math
import re
from pathlib import Path

WALLS = ("wall_ymin", "wall_ymax", "wall_zmin", "wall_zmax")
BC_LOSS = "Reading a case file as a mesh file results in loss of boundary conditions."
ZONES = "/define/boundary-conditions/list-zones"
SOLVER_CHECK = "\n/mesh/check\n/mesh/quality\n" + ZONES
HELPERS = (
    "generate_mixed_surface_fixture.py", "repair_planar_duct_layers.py",
    "run_v221_repaired_layer_benchmark.py", "inspect_fluent_mesh.py",
    "inspect_cht_mesh.py", "inspect_boundary_layers.py", "inspect_v221_solver_mesh.py",
    "run_v221_benchmark.py",
)


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def hashes(paths):
    return {str(Path(p)): r.sha(Path(p)) if Path(p).is_file() else None for p in paths}


def freeze(out, frozen):
    current = hashes(sorted(p for p in out.rglob("*") if p.is_file()))
    require(all(current.get(p) == h for p, h in frozen.items()), "artifact identity changed")
    frozen.update(current)


def check_native(text, console, command, allow_bc_loss, evidence, retired_ids=()):
    lines = (text + "\n" + console).splitlines()
    notices = sorted({s.strip() for s in lines if re.match(r"\s*warning\b", s, re.I)
                      or "loss of boundary conditions" in s.lower()})
    evidence["notices"] = notices
    def known(s):
        if allow_bc_loss and re.sub(r"(?i)^warning:\s*", "", s) == BC_LOSS:
            return True
        match=re.fullmatch(r'Warning: zone (\d+) does not exist(?:done\.)?',s)
        if not (match and int(match[1]) in retired_ids):
            return False
        for source in (text, console):
            read=re.search(r'(?m)^>\s*/file/read-mesh\b',source)
            check=re.search(r'(?m)^>\s*/mesh/check-mesh\b',source)
            hits=list(re.finditer(re.escape(s),source))
            if hits and (not read or not check or any(not read.start()<h.start()<check.start() for h in hits)):
                return False
        return True
    require(all(known(s) for s in notices), f"unexpected native notices: {notices}")
    errors = (r"(?im)^\s*(?:error\b|fatal\b|invalid command\b)|"
              r"\b(?:auto[ -]mesh failed|mesh check failed|mesh check aborted)\b")
    match = re.search(errors, text + "\n" + console)
    require(not match, "native error: " + (match[0].strip() if match else ""))
    blocks = re.split(r"(?m)^>[ \t]*", text)
    checks = [b for b in blocks if b.splitlines() and b.splitlines()[0].strip() == command]
    done = r"(?im)^\s*(?:done\.?|mesh check completed(?: successfully)?\.?)\s*$|checking (?:the )?mesh[^\n]*done\."
    require(len(checks) == 1 and re.search(done, checks[0]), f"no completed native {command}")
    bad=re.search(r'(?i)\b[1-9]\d*\s+(?:(?:invalid|degenerate|inverted|isolated|left-handed)\s+(?:cells?|faces?|nodes?)|cells?\s+with\s+(?:non-positive|negative)\s+volumes?)',checks[0])
    require(not bad, 'Native check reports bad entities')
    if command=='/mesh/check-mesh':
        volumes=re.findall(r'(?im)^\s*minimum volume:\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)',checks[0])
        require(len(volumes)==1 and math.isfinite(float(volumes[0])) and float(volumes[0])>0
                and 'Checking face handedness.' in checks[0], 'Missing positive native volume or handedness check')


def observed(text):
    rows = re.findall(r"(?m)^[ \t]*(\d+)[ \t]+(\S+)[ \t]+(\S+)[ \t]+.*?\b(cell|face)[ \t]*$", text)
    return [(int(i), n, t, k) for i, n, t, k in rows]


def validate_zones(rows, cells, rings=(), cap_pair=False):
    expected = {n: ("fluid", "cell") for n in cells}
    expected.update({n: ("wall", "face") for n in WALLS})
    expected.update(inlet=("velocity-inlet", "face"), outlet=("pressure-outlet", "face"))
    if rings:
        expected.update({rings[0]: expected["inlet"], rings[1]: expected["outlet"]})
    if cap_pair:
        expected.update({'prism-cap': ('wall', 'face'), 'prism-cap-shadow': ('wall', 'face')})
    actual = {n: (t, k) for _, n, t, k in rows if (t, k) != ("interior", "face")}
    require(len({i for i, *_ in rows}) == len({n for _, n, _, _ in rows}) == len(rows)
            and actual == expected, f"unexpected solver zones: {rows}")


def retired_prism_cap_id(raw_rows, converted_rows, normalized_rows, text, target):
    ids = [i for i, name, t, k in raw_rows if (name, t, k) == ('prism-cap', 'wall', 'face')]
    require(len(ids) == 1, 'Original prism-cap wall ID not established')
    cap_id = ids[0]
    require((cap_id, 'prism-cap', 'interior', 'face') in converted_rows,
            'Same-ID prism-cap interior conversion not established')
    merge = ['/mesh/modify-zones/merge-zones', f'Zone(1) [()] {target}',
             'Zone(2) [()] prism-cap', 'Zone(3) [()]', f'merged zones into {target}.']
    blocks = re.split(r'(?m)^>[ \t]*', text)[1:]
    require(any([line.strip() for line in block.splitlines() if line.strip()][:len(merge)] == merge
                for block in blocks), 'Native prism-cap merge into chosen target not established')
    require(not any(i == cap_id or name == 'prism-cap' for i, name, *_ in normalized_rows),
            'prism-cap retirement not established')
    return cap_id


def cap_linkage(path):
    """Require a shared face with one native prism and one core owner."""
    from inspect_fluent_mesh import _sections, _scalar
    with r.h5py.File(path, 'r') as f:
        m=f['meshes/1']; nf=_scalar(m.attrs, 'faceCount'); z=m['faces/zoneTopology']
        names=z['name'][0].decode().split(';'); i=names.index('prism-cap')
        lo,hi=int(z['minId'][i]),int(z['maxId'][i])
        require(1<=lo<=hi<=nf, 'Cap face range outside storage')
        a=_sections(m['faces/c0'],nf,'array')[lo-1:hi]
        b=_sections(m['faces/c1'],nf,'array')[lo-1:hi]
        cz=m['cells/zoneTopology']; cn=cz['name'][0].decode().split(';'); p=cn.index('prism-cells-1')
        p0,p1=int(cz['minId'][p]),int(cz['maxId'][p])
        nc=_scalar(m.attrs,'cellCount')
        inside_a=(a>=p0)&(a<=p1); inside_b=(b>=p0)&(b<=p1)
        require(hi-lo+1==15140 and len(a)==len(b)==15140 and 1<=p0<=p1<=nc and p1-p0+1==45420 and
                r.np.all((a>0)&(a<=nc)&(b>0)&(b<=nc)&(inside_a^inside_b)),
                'Cap lacks shared prism/core adjacency')
    return {'shared_cap_faces':hi-lo+1,'prism_cells':p1-p0+1,
            'all_faces_have_distinct_prism_and_core_owners':True}


def zone_sizes(mesh, kind):
    with r.h5py.File(mesh, "r") as h:
        z = h[f"meshes/1/{kind}/zoneTopology"]
        names = []
        for value in z["name"][:].reshape(-1):
            names.extend(value.decode("ascii").rstrip("\0;").split(";"))
        lo, hi = z["minId"][:].reshape(-1), z["maxId"][:].reshape(-1)
    require(len(names) == len(set(names)) == len(lo) == len(hi)
            and all(int(b) >= int(a) > 0 for a, b in zip(lo, hi)), f"invalid {kind} topology")
    return {n: int(b) - int(a) + 1 for n, a, b in zip(names, lo, hi)}


def solver_metrics(text, count, record):
    m = r.parse_reopen(text, expected_cell_zones=count)
    record["metrics"] = m
    require(all(math.isfinite(m[k]) and m[k] > 0 for k in
                ("cells", "minimum_volume_m3", "minimum_orthogonal_quality")), "nonpositive or invalid solver metric")
    totals = re.findall(r"(?im)^\s*total volume\s*\(m3\)\s*:\s*([0-9.eE+-]+)[ \t]*$", text)
    require(len(totals) == 1, "missing or ambiguous native total volume")
    m["total_volume_m3"] = float(totals[0])
    require(math.isfinite(m["total_volume_m3"]) and m["total_volume_m3"] > 0, "invalid total volume")
    return m


def execute(a, out, shell, exe, sources, frozen, evidence):
    q = r.quoted
    native, raw, case, final = (out / n for n in
                                ("native-shell.msh.h5", "raw.msh.h5", "normalized.cas.h5", "final.msh.h5"))

    def stage(name, commands, meshing, product=None, retired_ids=()):
        require(hashes(sources) == sources, "source identity changed before " + name)
        freeze(out, frozen)
        if product is not None:
            require(not product.exists(), f"refusing to overwrite {product}")
        text = r.stage(exe, out, name, commands, meshing, a.timeout)
        freeze(out, frozen)
        entry = evidence[name] = {}
        if not meshing:
            entry["zones"] = observed(text)
        console = (out / (name + "-console.txt")).read_text(encoding="utf-8", errors="replace")
        check_native(text, console, "/mesh/check-mesh" if meshing else "/mesh/check",
                     name == "mesh-transfer", entry, retired_ids)
        require(product is None or product.is_file(), f"missing product from {name}")
        require(hashes(sources) == sources, "source identity changed after " + name)
        return text

    stage("shell-save", "/file/read-mesh " + q(shell) + "\n/mesh/check-mesh\n/file/write-mesh " + q(native),
          True, native)
    sizes = zone_sizes(native, "faces")
    rings = ("inlet-quad:1", "outlet-quad:1")
    evidence["shell_face_zone_counts"] = sizes
    require(set(WALLS + rings + ("inlet", "outlet", "prism-cap")) <= sizes.keys()
            and zone_sizes(native, "cells") == {"prism-cells-1": 45420}, "unexpected native shell topology")
    counts = {w: sizes[w] for w in WALLS}
    require(3 * sum(counts.values()) == 45420, "native wall/prism counts disagree")
    baseline = r.extract_layer_paths(native)
    require(baseline and all(v.shape == (3, 3) and r.np.isfinite(v).all() for v in baseline.values()),
            "native shell does not establish complete three-layer paths")

    fill = stage("core-fill", "/file/read-mesh " + q(native) +
                 "\n/mesh/hexcore/controls/octree-hexcore? no"
                 f"\n/mesh/hexcore/controls/maximum-cell-length {a.max_cell_length:.17g}"
                 # A reopened shell has no scoped growth controls: V221 asks
                 # directly for the quad/tet transition, not a prism option.
                 "\n/mesh/auto-mesh\n\npyramids\nhexcore\nyes\nyes\n/file/write-mesh " +
                 q(raw) + "\n/mesh/check-mesh", True, raw)
    require(re.search(r"(?m)^>\s*/mesh/auto-mesh\s*$", fill) and "Merging Domains..." in fill,
            "native hexcore fill completion not established")
    pre = stage("raw-reopen", "/file/read-case " + q(raw) + SOLVER_CHECK, False)
    raw_metrics = solver_metrics(pre, 2, evidence["raw-reopen"])
    rows = evidence["raw-reopen"]["zones"]
    try:
        z = r.zone_names(pre)
    except RuntimeError as exc:
        raise RuntimeError(f"{exc}; observed zones: {rows}") from exc
    require((z["prisms"], z["inlet_extra"], z["outlet_extra"]) == ("prism-cells-1", *rings),
            f"unexpected raw zone names: {rows}")
    validate_zones(rows, (z["core"], z["prisms"]), rings, cap_pair=True)
    evidence['cap_linkage_before_normalization']=cap_linkage(raw)
    converted = out / "hanging-converted.cas.h5"
    normalize = stage("normalize", "/file/read-case " + q(raw) +
                      "\n/define/boundary-conditions/zone-type\nprism-cap\ninterior\n" + r.merge(z["core"], z["prisms"]) +
                      "/mesh/modify-zones/zone-name\n" + z["core"] + "\nfluid\n" +
                      r.merge("inlet", rings[0]) + r.merge("outlet", rings[1]) +
                      "/mesh/polyhedra/convert-hanging-nodes" + SOLVER_CHECK +
                      "\n/file/write-case " + q(converted), False, converted)
    require("Converting cells with hanging nodes and edges to polyhedra" in normalize,
            "hanging-node conversion not established")
    converted_rows = evidence["normalize"]["zones"]
    validate_zones(converted_rows, ("fluid",))

    # Match v5t/v5u: reopen the converted case in a fresh solver and merge the cap first.
    interiors = [(i, name) for i, name, t, k in converted_rows if (t, k) == ("interior", "face")]
    other_interiors = [(i, name) for i, name in interiors if name != "prism-cap"]
    require(other_interiors and any(name == "prism-cap" for _, name in interiors),
            "Missing converted prism-cap or target interior")
    target_id, target = max(other_interiors)
    require(target_id > max(i for i, _, t, k in converted_rows if k == "face" and t != "interior"),
            "Interior zone cannot be normalized to the required leading range")
    interior_merges = r.merge(target, "prism-cap") + "".join(
        r.merge(target, name) for _, name in other_interiors if name != target)
    interior_normalize = stage("interior-normalize", "/file/read-case " + q(converted) + "\n" +
                               interior_merges + SOLVER_CHECK + "\n/file/write-case " + q(case), False, case)
    normalized_rows = evidence["interior-normalize"]["zones"]
    validate_zones(normalized_rows, ("fluid",))
    # Allow notices for proven retired IDs only during the intermediate mesher import.
    retired=tuple(i for i,name,_,_ in rows if name in rings)
    require(len(retired)==2 and not set(retired)&{i for i,*_ in normalized_rows},
            'End-ring retirement not established')
    cap_id = retired_prism_cap_id(rows, converted_rows, normalized_rows, interior_normalize, target)
    transfer=out/'mesh-transfer.msh.h5'
    stage("mesh-transfer", "/file/read-mesh " + q(case) + "\n/mesh/check-mesh\n/file/write-mesh " + q(transfer),
          True, transfer, (*retired, cap_id))
    evidence['retired_end_ring_zone_ids']=retired
    evidence['retired_prism_cap_zone_id'] = cap_id
    stage("mesh-save", "/file/read-mesh " + q(transfer) + "\n/mesh/check-mesh\n/file/write-mesh " + q(final),
          True, final)
    prehash = frozen[str(final)]
    reopened = stage("final-reopen", "/file/read-case " + q(final) + SOLVER_CHECK, False)
    metrics = solver_metrics(reopened, 1, evidence["final-reopen"])
    validate_zones(evidence["final-reopen"]["zones"], ("fluid",))

    def transcript(name):
        p = out / (name + "-console.txt")
        return {"path": str(p), "sha256": frozen[str(p)]}

    manifest = out / "solver-si-evidence.json"
    r.write_json(manifest, {
        "schema": "v221-solver-si-evidence-v1", "mesh_path": str(final),
        "mesh_sha256_before_reopen": prehash, "mesh_sha256_after_reopen": r.sha(final),
        "coordinate_unit": "m", "coordinate_scale": 1, "save_transcript": transcript("mesh-save"),
        "reopen_transcript": transcript("final-reopen"), "save_notices": evidence["mesh-save"]["notices"],
    })
    structure = r.inspect_solver_mesh(final, manifest)
    r.write_json(out / "structure.json", structure)
    layers = r.inspect_layers(final, 3, r.CONTRACT, solver_evidence=manifest)
    r.write_json(out / "layers.json", layers)
    final_sizes, walls = zone_sizes(final, "faces"), {}
    require(set(layers["walls"]) == set(WALLS), f"unexpected inspected walls: {list(layers['walls'])}")
    require(layers['requested_layers']==3 and layers['height_contract']==r.CONTRACT and sum(counts.values())==15140,
            'Wrong final layer contract or scope')
    for w, n in counts.items():
        height = layers["walls"][w]["height_contract"]
        walls[w] = {"source_faces": n, "final_faces": final_sizes[w], "height_contract": height,
                    "passed": final_sizes[w] == n and height["all_faces_satisfied"] is True
                    and layers['walls'][w]['wall_face_count']==n
                    and layers['walls'][w]['identifiable_stack_face_count']==n
                    and layers['walls'][w]['unresolved_face_count']==0
                    and height['face_count_by_status']=={'satisfied':n,'violated':0,'unknown':0}}
    paths = {"raw_to_final": r.compare_paths(raw, final), "shell_to_final": r.compare_paths(native, final)}
    end = r.extract_layer_paths(final)
    paths["shell_to_final"]["exact_coordinates"] = set(end) == set(baseline) and all(
        r.np.array_equal(end[k], v) for k, v in baseline.items())
    gates = {"structure": structure["passed"] is True, "walls": all(w["passed"] for w in walls.values()),
             "hexahedra": int(structure["counts"]["encoded_cell_types"].get("4", 0)) > 0,
             "cell_count": metrics["cells"] < 1_000_000 and raw_metrics["cells"] < 1_000_000,
             "total_volume": abs(metrics["total_volume_m3"]/4e-6-1)<=1e-6,
             "raw_orthogonal_quality": raw_metrics["minimum_orthogonal_quality"] >= .1,
             "final_orthogonal_quality": metrics["minimum_orthogonal_quality"] >= .1,
             "exact_shell_paths": paths["shell_to_final"]["exact_coordinates"]}
    return {"status": "numerical_gates_pass_pending_CAD_provenance" if all(gates.values()) else "generated_unqualified",
            "gates": gates, "metrics": metrics, "raw_metrics": raw_metrics, "walls": walls, "paths": paths,
            "requested_layers": 3, "height_contract": r.CONTRACT,
            "scope": "Boundary names and types only; CAD provenance and shell lineage not certified."}


def main():
    global r
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--shell", type=Path, required=True)
    p.add_argument("--fluent", type=Path, required=True)
    p.add_argument("--run-dir", type=Path, required=True)
    p.add_argument("--max-cell-length", type=float, default=.0005, help="SI metres")
    p.add_argument("--timeout", type=int, default=900)
    a = p.parse_args()
    out, shell, exe = a.run_dir.resolve(), a.shell.resolve(), a.fluent.resolve()
    out.mkdir(parents=True, exist_ok=False)
    evidence, frozen = {}, {}
    try:
        import run_v221_repaired_layer_benchmark as r
        require(a.timeout > 0 and math.isfinite(a.max_cell_length) and a.max_cell_length > 0,
                "timeout and maximum cell length must be positive and finite")
        here = Path(__file__).resolve()
        sources = hashes([shell, exe, here, *(here.parent / n for n in HELPERS)])
        require(all(sources.values()), "missing shell, executable or helper source")
        r.write_json(out / "source-hashes-before.json", sources)
        try:
            require(all(c.isprintable() or c in "\r\n\t" for c in shell.read_bytes().decode("ascii")),
                    "shell must be printable Fluent ASCII")
            result = execute(a, out, shell, exe, sources, frozen, evidence)
        finally:
            after = hashes(sources)
            r.write_json(out / "source-hashes-after.json", after)
        require(after == sources, "source identity changed during run")
        freeze(out, frozen)
        result.update(source_hashes=after, artifact_hashes=frozen, native_evidence=evidence)
        r.write_json(out / "result.json", result)
        return 0 if result['status']=='numerical_gates_pass_pending_CAD_provenance' else 1
    except Exception as exc:
        failure = {"status": "failed", "error": str(exc), "native_evidence": evidence, "artifact_hashes": frozen}
        (out / "failure.json").write_text(json.dumps(failure, indent=2) + "\n", encoding="utf-8")
        raise


if __name__ == "__main__":
    raise SystemExit(main())
