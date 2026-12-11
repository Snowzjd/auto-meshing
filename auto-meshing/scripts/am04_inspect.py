#!/usr/bin/env python3
'''AM04 final structure/SI and wall-layer inspections; no mesh transformations.

The legacy SI manifest may additionally carry geometry_sha256 (canonical object
hash) and/or geometry (an absolute path/bytes/SHA-256 JSON file reference).
If supplied, both bindings are checked. A legacy unbound manifest still has
to pass native-log and HDF checks against the explicit measured geometry.
'''
from collections import Counter, defaultdict
import math
from pathlib import Path
import re

import numpy as np

from am04_geometry import (CELL_LIMIT, LAYERS, SIDES, WALL_NAMES, file_ref,
                           fresh_height_contract, geometry_sha256, number, read_json_record,
                           specs, validate_ref, verify_geometry_provenance)
from am04_surface import _planar_zone
from inspect_boundary_layers import _height_contract_result, _normal, _prism_step_details, _stats
from inspect_fluent_mesh import CELL_TYPE_LABELS, UnsupportedMesh
from inspect_v221_solver_mesh import _command_section, _same_path, _sha, read_solver_mesh
from run_v221_benchmark import contains_fluent_error, parse_reopen

ZONE_TYPES = {2: 'interior', 15: 'interior', 3: 'wall', 5: 'pressure-outlet', 10: 'velocity-inlet'}
NATIVE_VERSION = r'(?:ANSYS Fluent 2022 R1|fluent22\.1\.0|ANSYS_FLUENT 22\.1)'
ALLOWED_SAVE_NOTICES = frozenset({
    'Reading a case file as a mesh file results in loss of boundary conditions.',
    'Warning: zone 31 does not exist', 'Warning: zone 32 does not existdone.'})


def _check_si_bounds(bounds, geometry, label):
    expected = np.asarray(geometry['bounds_mm'], dtype=float).reshape(2, 3) * 0.001
    bounds = np.asarray(bounds, dtype=float)
    if (bounds.shape != (2, 3) or not np.isfinite(bounds).all() or
            not np.allclose(bounds, expected, rtol=0, atol=1e-8)):
        raise UnsupportedMesh(label + ' geometry bounds mismatch')


def _check_si_volume(volume, geometry):
    volume = number(volume, 'native total volume', positive=True)
    if abs(volume / (geometry['volume_mm3'] * 1e-9) - 1) > 1e-6:
        raise UnsupportedMesh('Native SI total volume mismatch')
    return volume


def _bind_geometry(manifest, digest):
    if 'geometry_sha256' in manifest and manifest['geometry_sha256'] != digest:
        raise UnsupportedMesh('SI manifest geometry hash mismatch')
    if 'geometry' not in manifest:
        return None
    ref = validate_ref(manifest['geometry'], 'SI manifest geometry')
    recorded, actual = read_json_record(ref['path'])
    if (any(actual[key] != ref[key] for key in ('bytes', 'sha256')) or
            geometry_sha256(recorded) != digest):
        raise UnsupportedMesh('SI manifest geometry file binding mismatch')
    return actual


def _evidence(mesh, manifest_path, geometry, geometry_digest):
    try:
        manifest, manifest_ref = read_json_record(manifest_path)
        if manifest['schema'] != 'v221-solver-si-evidence-v1':
            raise UnsupportedMesh('Unsupported SI evidence schema')
        if manifest['coordinate_unit'] != 'm' or number(manifest['coordinate_scale'], 'SI coordinate scale') != 1:
            raise UnsupportedMesh('SI evidence must declare m and scale 1')
        if not Path(manifest['mesh_path']).is_absolute() or not _same_path(manifest['mesh_path'], mesh):
            raise UnsupportedMesh('Manifest mesh path mismatch')
        digest = _sha(mesh)
        if any(manifest[key] != digest for key in ('mesh_sha256_before_reopen', 'mesh_sha256_after_reopen')):
            raise UnsupportedMesh('Mesh hash differs from captured reopen hashes')
        geometry_ref = _bind_geometry(manifest, geometry_digest)
        logs = {}
        for label in ('save_transcript', 'reopen_transcript'):
            record = manifest[label]
            path = Path(record['path'])
            if not path.is_absolute():
                raise UnsupportedMesh('Nonabsolute transcript path: ' + label)
            payload = path.read_bytes()
            # Check exactly the bytes that are parsed.
            import hashlib
            if (hashlib.sha256(payload).hexdigest() != record['sha256'] or
                    ('bytes' in record and (type(record['bytes']) is not int or record['bytes'] != len(payload)))):
                raise UnsupportedMesh('Mismatched transcript bytes: ' + label)
            logs[label] = payload.decode('utf-8', errors='replace')
        save, reopen = logs['save_transcript'], logs['reopen_transcript']
        save_command = '/file/write-mesh' if mesh.name.endswith('.msh.h5') else '/file/write-case'
        for text, command in ((save, save_command), (reopen, '/file/read-case')):
            command_path = _command_section(text, command)
            if not Path(command_path).is_absolute() or not _same_path(command_path, mesh):
                raise UnsupportedMesh('Native command path mismatch: ' + command)
            if not re.search(NATIVE_VERSION, text, re.I) or contains_fluent_error(text):
                raise UnsupportedMesh('Native transcript has an error or does not identify V221')
        notices = [line.strip() for line in save.splitlines() if re.match(r'^\s*Warning:', line, re.I)
                   or 'loss of boundary conditions' in line.lower()]
        if any(n not in ALLOWED_SAVE_NOTICES for n in notices) or manifest.get('save_notices', []) != notices:
            raise UnsupportedMesh('Native save notices are unrecognized or not explicitly disclosed')
        write = re.search(r'(?m)^(?:Meshing)?>\s*' + re.escape(save_command) + r'\s+"[^"\r\n]+"', save)
        if not write or not re.search(r'(?is)(?:Writing mesh\s*\.\.\.|writing\s+\d+\s+face zones).*?Done\.', save[write.end():]):
            raise UnsupportedMesh('Native case save not completed')
        metrics = parse_reopen(reopen, expected_cell_zones=1)
        read = re.search(r'(?m)^(?:Meshing)?>\s*/file/read-case\s+"[^"\r\n]+"', reopen)
        start = reopen.index('/define/boundary-conditions/list-zones', read.end())
        zone_text = reopen[start:reopen.index('/exit', start)]
        native_zones = [{'zone_id': int(i), 'name': name, 'type': typ, 'kind': kind}
                        for i, name, typ, kind in re.findall(
                            r'(?m)^\s*(\d+)\s+(\S+)\s+(\S+)\s+.*?\b(cell|face)\s*$', zone_text)]
        if len(native_zones) < 8 or len({z['zone_id'] for z in native_zones}) != len(native_zones):
            raise UnsupportedMesh('Missing or duplicate native zone table')
        cells = [z for z in native_zones if z['kind'] == 'cell']
        external = [z for z in native_zones if z['kind'] == 'face' and z['type'] != 'interior']
        expected_types = {name: ZONE_TYPES[kind] for name, (kind, _, _) in SIDES.items()}
        if (len(cells) != 1 or cells[0]['type'] != 'fluid' or cells[0]['name'] != 'fluid' or
                len(external) != 6 or {z['name']: z['type'] for z in external} != expected_types):
            raise UnsupportedMesh('Native zone names, types or fluid count mismatch')
        bounds = []
        for axis in 'xyz':
            pattern = (rf'{axis}-coordinate:\s*min\s*\(m\)\s*=\s*([\d.eE+\-]+),'
                       r'\s*max\s*\(m\)\s*=\s*([\d.eE+\-]+)')
            found = list(re.finditer(pattern, reopen, re.I))
            if len(found) != 1 or found[0].start() < read.end():
                raise UnsupportedMesh('Missing or ambiguous native SI bounds after read')
            bounds.append([float(v) for v in found[0].groups()])
        native_bounds = np.asarray(bounds).T
        _check_si_bounds(native_bounds, geometry, 'Native SI')
        volume = _check_si_volume(metrics['total_volume_m3'], geometry)
        count = number(metrics['cells'], 'native cell count', positive=True)
        if count >= CELL_LIMIT or not count.is_integer():
            raise UnsupportedMesh('Native cell count outside contract')
        if file_ref(manifest_path) != manifest_ref:
            raise UnsupportedMesh('SI manifest changed during inspection')
        evidence = {'mesh_sha256': digest, 'manifest_sha256': manifest_ref['sha256'],
                    'save_transcript_sha256': manifest['save_transcript']['sha256'],
                    'reopen_transcript_sha256': manifest['reopen_transcript']['sha256'],
                    'native_bounds_m': native_bounds.tolist(), 'native_cell_count': int(count),
                    'native_total_volume_m3': volume, 'coordinate_unit': 'm', 'coordinate_scale': 1,
                    'native_zones': native_zones, 'save_notices': notices,
                    'geometry_sha256': geometry_digest,
                    'manifest_geometry_bound': geometry_ref is not None or 'geometry_sha256' in manifest}
        if geometry_ref is not None:
            evidence['geometry'] = geometry_ref
        return evidence
    except (KeyError, TypeError, ValueError, OSError, UnicodeError, IndexError, AttributeError) as exc:
        if isinstance(exc, UnsupportedMesh):
            raise
        raise UnsupportedMesh('Invalid SI provenance: ' + str(exc)) from exc


def _components(ncell, c0, c1, interior_last):
    parent = list(range(ncell))
    size = [1] * ncell
    degree = bytearray(ncell)
    components = ncell

    def root(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b in zip(c0[:interior_last], c1[:interior_last]):
        a, b = int(a) - 1, int(b) - 1
        degree[a] = degree[b] = 1
        ra, rb = root(a), root(b)
        if ra != rb:
            if size[ra] < size[rb]:
                ra, rb = rb, ra
            parent[rb] = ra
            size[ra] += size[rb]
            components -= 1
    if components != 1 or not all(degree):
        raise UnsupportedMesh('Disconnected or isolated cells')
    return components


def _is_type(encoded, *prefixes):
    return CELL_TYPE_LABELS[int(encoded)].lower().startswith(prefixes)


def _inspect_structure(path, manifest_path, geometry):
    if manifest_path is None:
        raise ValueError('Explicit native solver SI evidence is required')
    path, manifest_path = Path(path).resolve(), Path(manifest_path).resolve()
    geometry = verify_geometry_provenance(geometry)
    planes = specs(geometry, 0.001)
    evidence = _evidence(path, manifest_path, geometry, geometry_sha256(geometry))
    data = read_solver_mesh(path)
    xyz, nn, ids, c0, c1, zones, ct = (data[k] for k in ('xyz', 'nn', 'ids', 'c0', 'c1', 'zones', 'ct'))
    nnode, nface, ncell = (data[k] for k in ('node_count', 'face_count', 'cell_count'))
    last = data['interior_last']
    if ncell != evidence['native_cell_count']:
        raise UnsupportedMesh('Cell count mismatch with native reopen')
    if not any(_is_type(k, 'hex') for k in np.unique(ct)):
        raise UnsupportedMesh('Final mesh contains no encoded hexahedra')
    native_expected = {(data['fluid_zone_id'], 'fluid', 'fluid', 'cell')}
    native_expected.update((z['zone_id'], z['name'], ZONE_TYPES[z['zone_type']], 'face') for z in zones)
    native_actual = {(z['zone_id'], z['name'], z['type'], z['kind']) for z in evidence['native_zones']}
    if native_expected != native_actual or len(native_expected) != len(zones) + 1:
        raise UnsupportedMesh('Native and HDF zone identity/type mismatch')
    used = np.unique(ids) - 1
    used_xyz = xyz[used]
    mesh_bounds = np.array([used_xyz.min(axis=0), used_xyz.max(axis=0)])
    _check_si_bounds(mesh_bounds, geometry, 'HDF used-node')
    components = _components(ncell, c0, c1, last)
    offsets = np.r_[0, np.cumsum(nn)]
    for face in range(last):
        local = ids[offsets[face]:offsets[face + 1]]
        if len(local) < 3 or len(set(local)) != len(local):
            raise UnsupportedMesh('Invalid interior face connectivity')
    surfaces, boundary_edges = {}, Counter()
    for zone in data['boundaries']:
        name = zone['name']
        count, area, overlap, delta, _ = _planar_zone(
            xyz, ids, offsets, zone, planes[name], geometry['areas_mm2'][name] * 1e-6,
            plane_tol=1e-8, area_tol=1e-10, edges=boundary_edges, coverage_bounds=mesh_bounds)
        surfaces[name] = {'face_count': count, 'union_area_m2': area, 'overlap_area_m2': overlap,
                          'symmetric_difference_m2': delta}
    if not boundary_edges or any(v != 2 for v in boundary_edges.values()):
        raise UnsupportedMesh('Outer boundary is not edge-manifold')
    if _sha(path) != evidence['mesh_sha256']:
        raise UnsupportedMesh('Mesh changed during inspection')
    type_counts = {str(int(k)): int(v) for k, v in zip(*np.unique(ct, return_counts=True))}
    result = {'scope': 'V221 solver-SI duct structure and planar boundary geometry only',
              'source': {'path': str(path), 'bytes': path.stat().st_size, 'sha256': evidence['mesh_sha256']},
              'unit_evidence': evidence,
              'counts': {'nodes': nnode, 'faces': nface, 'cells': ncell, 'interior_faces': last,
                         'stored_nodes': nnode, 'used_face_nodes': len(used), 'unused_stored_nodes': nnode - len(used),
                         'encoded_cell_types': type_counts, 'cell_types': type_counts},
              'cell_type_labels': {str(k): v for k, v in CELL_TYPE_LABELS.items()},
              'cell_components': components, 'boundary_edge_count': len(boundary_edges),
              'boundaries': surfaces, 'passed': True,
              'limitations': ['No cell quality, positive cell-volume, inflation-height, solver-convergence, or 3D cell self-intersection certification.',
                              'Evidence manifest records provenance and is not a cryptographic attestation of native execution.']}
    return result, data, offsets


def inspect_solver_mesh(path, manifest_path, geometry):
    return _inspect_structure(path, manifest_path, geometry)[0]


def _layer_parameters(requested_layers, contract):
    if type(requested_layers) is not int or requested_layers != LAYERS:
        raise ValueError('AM04 requires exactly three layers')
    reference = fresh_height_contract()
    if type(contract) is not dict or set(contract) != set(reference):
        raise ValueError('AM04 requires the frozen height contract')
    values = {k: number(v, k) for k, v in contract.items()}
    if values != reference:
        raise ValueError('AM04 height contract was changed')
    return values


def _check_names(depth, requested_layers):
    for i in range(depth):
        yield f'layer_{i + 1}_height'
        if i:
            yield f'layer_{i}_to_{i + 1}_growth'
    if depth == requested_layers:
        yield 'total_height'


def _status_counts(counter):
    return {status: counter[status] for status in ('satisfied', 'violated', 'unknown')}


def _check_layer_node_maps(sequences, requested_layers, violations):
    used = set(sequences)
    for depth in range(1, requested_layers + 1):
        descendants = [path[depth] for path in sequences.values() if len(path) > depth]
        unique = set(descendants)
        if len(descendants) != len(sequences):
            violations['incomplete_layer_node_map'] += 1
        if len(unique) != len(descendants):
            violations['noninjective_layer_node_map'] += 1
        if used & unique:
            violations['overlapping_layer_node_maps'] += 1
        used.update(unique)


def _layer_reports(data, offsets, requested_layers, contract, geometry):
    xyz, ids = data['xyz'], data['ids'] - 1
    c0, c1, ct = data['c0'] - 1, data['c1'] - 1, data['ct']
    faces = [ids[offsets[i]:offsets[i + 1]].tolist() for i in range(data['nface'])]
    cells = [[] for _ in range(data['ncell'])]
    for i, (a, b) in enumerate(zip(c0, c1)):
        cells[a].append(i)
        if b >= 0:
            cells[b].append(i)
    # These checks concern only topology in the final artifact, not source-to-
    # final identities. A wall node shared by two walls still has one path.
    global_sequences = {}
    shared_sides = defaultdict(list)
    end_faces = tuple(range(z['first'] - 1, z['last']) for z in data['boundaries']
                      if z['name'] in ('inlet', 'outlet'))
    wedge_cells, third_caps = set(), set()
    cap_owners = []
    topology_failure = Counter()
    walls = {}
    severity = {'satisfied': 0, 'unknown': 1, 'violated': 2}
    for zone in data['boundaries']:
        name = zone['name']
        if name not in WALL_NAMES:
            continue
        axis = geometry['planes'][name][0]
        sign = 1 if SIDES[name][2] == 0 else -1
        counts, failures, areas = Counter(), Counter(), Counter()
        heights = [[] for _ in range(requested_layers)]
        ratios = [[] for _ in range(requested_layers - 1)]
        examples, contract_examples = [], []
        contract_counts, contract_areas, contract_failures = Counter(), Counter(), Counter()
        vertex_status, performed = Counter(), Counter()
        unique_status = {}
        for fid in range(zone['first'] - 1, zone['last']):
            area = float(np.linalg.norm(_normal(xyz[faces[fid]])))
            cell, base, means, visited, termination = int(c0[fid]), fid, [], set(), None
            paths = {v: [] for v in faces[fid]}
            sequences = {v: [v] for v in faces[fid]}
            root = faces[fid]
            root_edges = [tuple(sorted((u, v))) for u, v in zip(root, root[1:] + root[:1])]
            for depth_index in range(requested_layers):
                if cell < 0 or cell in visited:
                    termination = 'boundary_or_cycle_before_requested_depth'
                    break
                if len(faces[base]) != 3 or not _is_type(ct[cell], 'wedge', 'prism'):
                    termination = 'not_triangular_wedge'
                    break
                visited.add(cell)
                cap, height, reason, mapping = _prism_step_details(base, cells[cell], faces, xyz, axis, sign)
                if reason:
                    termination = reason
                    break
                a, b = int(c0[cap]), int(c1[cap])
                if cell not in (a, b):
                    termination = 'inconsistent_cap_adjacency'
                    break
                if cell in wedge_cells:
                    topology_failure['reused_wedge'] += 1
                wedge_cells.add(cell)
                for u, v in root_edges:
                    left, right = sequences[u][-1], sequences[v][-1]
                    quad = {left, right, mapping[left][0], mapping[right][0]}
                    sides = [f for f in cells[cell] if f not in (base, cap)
                             and len(faces[f]) == 4 and set(faces[f]) == quad]
                    if len(sides) == 1:
                        shared_sides[depth_index, u, v].append((sides[0], cell))
                    else:
                        topology_failure['nonunique_layer_side'] += 1
                means.append(height)
                for origin, sequence in sequences.items():
                    next_vertex, edge_height = mapping[sequence[-1]]
                    sequence.append(next_vertex)
                    paths[origin].append(edge_height)
                cell, base = (b if a == cell else a), cap
            depth = len(means)
            if depth == requested_layers:
                if base in third_caps:
                    topology_failure['reused_third_cap'] += 1
                third_caps.add(base)
                cap_owners.append(cell)
            counts[depth] += 1
            areas[depth] += area
            if termination:
                failures[termination] += 1
                if len(examples) < 20:
                    examples.append({'face_id': fid + 1, 'centroid_m': np.mean(xyz[faces[fid]], axis=0).tolist(),
                                     'identifiable_depth': depth, 'termination_reason': termination})
            for i, value in enumerate(means):
                heights[i].append(value)
                if i:
                    ratios[i - 1].append(value / means[i - 1])
            status, violations = _height_contract_result(paths, depth, requested_layers, contract)
            contract_counts[status] += 1
            contract_areas[status] += area
            contract_failures.update(violations)
            if status != 'satisfied' and len(contract_examples) < 20:
                contract_examples.append({'face_id': fid + 1, 'status': status, 'identifiable_depth': depth,
                                          'violations_by_vertex_path': violations,
                                          'normal_heights_m_by_wall_node': {str(k + 1): v for k, v in paths.items()}})
            for origin, values in paths.items():
                node_status, _ = _height_contract_result({origin: values}, depth, requested_layers, contract)
                vertex_status[node_status] += 1
                performed.update(_check_names(depth, requested_layers))
                previous = unique_status.get(origin, 'satisfied')
                unique_status[origin] = max((previous, node_status), key=severity.__getitem__)
                sequence = sequences[origin]
                prior = global_sequences.get(origin, sequence)
                common = min(len(prior), len(sequence))
                if prior[:common] != sequence[:common]:
                    topology_failure['inconsistent_shared_node_path'] += 1
                    global_sequences[origin] = prior
                else:
                    global_sequences[origin] = prior if len(prior) >= len(sequence) else sequence
        total, area_total = sum(counts.values()), sum(areas.values())
        found = counts[requested_layers]
        vertex_total = sum(vertex_status.values())
        walls[name] = {'wall_face_count': total, 'wall_area_m2': area_total,
                       'identifiable_stack_face_count': found,
                       'identifiable_stack_face_fraction': found / total if total else None,
                       'identifiable_stack_area_fraction': areas[requested_layers] / area_total if area_total else None,
                       'face_count_by_identifiable_depth': {str(k): counts[k] for k in range(requested_layers + 1)},
                       'area_m2_by_identifiable_depth': {str(k): areas[k] for k in range(requested_layers + 1)},
                       'normal_height_m_by_layer': [_stats(v) for v in heights],
                       'successive_height_ratio_by_layer': [_stats(v) for v in ratios],
                       'unresolved_face_count': total - found, 'unresolved_face_examples': examples,
                       'examples_truncated': total - found > len(examples), 'termination_reasons': dict(failures),
                       'height_contract': {'face_count_by_status': _status_counts(contract_counts),
                                           'area_m2_by_status': _status_counts(contract_areas),
                                           'violation_counts_by_vertex_path': dict(contract_failures),
                                           'non_satisfied_face_examples': contract_examples,
                                           'examples_truncated': contract_counts['violated'] + contract_counts['unknown'] > len(contract_examples),
                                           'all_faces_satisfied': total > 0 and contract_counts['satisfied'] == total,
                                           'unique_wall_node_count': len(unique_status),
                                           'unique_wall_node_count_by_status': _status_counts(Counter(unique_status.values())),
                                           'vertex_path_count': vertex_total,
                                           'vertex_path_count_by_status': _status_counts(vertex_status),
                                           'performed_check_counts': {k: performed[k] for k in _check_names(requested_layers, requested_layers)},
                                           'expected_check_counts': {k: vertex_total for k in _check_names(requested_layers, requested_layers)}}}
    for entries in shared_sides.values():
        face, cell = entries[0]
        owners = {int(c0[face]), int(c1[face])}
        if len(entries) == 2:
            other_face, other_cell = entries[1]
            conforming = (face == other_face and face < data['interior_last']
                          and other_cell != cell and owners == {cell, other_cell})
        else:
            conforming = (len(entries) == 1 and owners == {cell, -1}
                          and any(face in end for end in end_faces))
        if not conforming:
            topology_failure['nonconforming_layer_side'] += 1
    _check_layer_node_maps(global_sequences, requested_layers, topology_failure)
    bad = sum(owner < 0 or owner in wedge_cells for owner in cap_owners)
    if bad:
        topology_failure['third_cap_without_nonlayer_owner'] = bad
    wall_total = sum(w['wall_face_count'] for w in walls.values())
    topology = {'distinct_wedges': len(wedge_cells), 'expected_wedges': requested_layers * wall_total,
                'distinct_third_caps': len(third_caps), 'expected_third_caps': wall_total,
                'violations': dict(topology_failure)}
    passed = (set(walls) == set(WALL_NAMES) and not topology_failure and
              len(wedge_cells) == requested_layers * wall_total and len(third_caps) == wall_total and
              all(w['height_contract']['all_faces_satisfied'] for w in walls.values()))
    return walls, topology, passed


def inspect_layers(path, requested_layers, height_contract, solver_evidence, geometry):
    contract = _layer_parameters(requested_layers, height_contract)
    structure, data, offsets = _inspect_structure(path, solver_evidence, geometry)
    walls, topology, passed = _layer_reports(data, offsets, requested_layers, contract, geometry)
    if _sha(Path(path).resolve()) != structure['source']['sha256']:
        raise UnsupportedMesh('Mesh changed during layer inspection')
    return {'scope': 'V221 measured rectangular duct: wall-normal wedge topology and height inspection',
            'source': structure['source'], 'geometry_sha256': structure['unit_evidence']['geometry_sha256'],
            'requested_layers': requested_layers, 'walls': walls, 'height_contract': contract,
            'final_layer_topology': topology, 'passed': passed,
            'interpretation': 'Identifiable stacks alone do not establish generated inflation layers; compare source lineage and prescribed thickness/transition evidence.',
            'limitations': ['Collapsed, split-side and non-prismatic corner cells remain unclassified; zero identifiable is not proof that layers are absent.',
                            'Per-layer summaries are face means. The height contract checks each projected node path; cap-normal and edge-normal alignment thresholds are 0.8 and 0.5 respectively.',
                            'No source-to-final identity, cell quality, y+, solver convergence, or physical validity claim.']}
