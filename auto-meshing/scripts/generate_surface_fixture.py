#!/usr/bin/env python3
"""Generate a synthetic six-zone Fluent ASCII surface mesh in metres."""

import argparse
import hashlib
import json
from pathlib import Path

from generate_fixture import FACES


MESH_NAME = "duct_40x10x10mm_surface.msh"
CONTRACT_NAME = "duct_40x10x10mm_surface.msh.json"


def surface_bytes():
    """Return twelve outward triangles using eight shared nodes, with no cells."""
    nodes = sorted({corner for _, _, corners in FACES for corner in corners})
    node_ids = {node: index for index, node in enumerate(nodes, start=1)}
    lines = [
        '(0 "Synthetic public rectangular duct surface; coordinates in metres")',
        '(2 3)',
        f'(10 (0 1 {len(nodes):x} 0 3))',
        f'(10 (1 1 {len(nodes):x} 1 3)(',
    ]
    for node in nodes:
        lines.append(' '.join(f'{value / 1000:.6f}' for value in node))
    lines.extend(['))', '(13 (0 1 c 0))'])
    for zone_id, (_, _, corners) in enumerate(FACES, start=2):
        first = 2 * (zone_id - 2) + 1
        last = first + 1
        # Fluent section 13: zone id, first/last face, wall type, triangle type.
        lines.append(f'(13 ({zone_id:x} {first:x} {last:x} 3 3)(')
        for indices in ((0, 1, 2), (0, 2, 3)):
            lines.append(' '.join(f'{node_ids[corners[index]]:x}' for index in indices) + ' 0 0')
        lines.append('))')
    for zone_id, (name, _, _) in enumerate(FACES, start=2):
        lines.append(f'(45 ({zone_id:x} wall {name})())')
    return ('\n'.join(lines) + '\n').encode('ascii')


def generate(output_dir):
    directory = Path(output_dir)
    directory.mkdir(parents=True, exist_ok=True)
    mesh_path, contract_path = directory / MESH_NAME, directory / CONTRACT_NAME
    payload = surface_bytes()
    contract = {
        'schema_version': 1,
        'description': 'Synthetic public duct surface mesh, no volume cells',
        'input_file': MESH_NAME,
        'input_sha256': hashlib.sha256(payload).hexdigest(),
        'units': {'length': 'm', 'area': 'm^2', 'volume': 'm^3'},
        'dimensions': {'x': 0.04, 'y': 0.01, 'z': 0.01},
        'bounds': {'min': [0, 0, 0], 'max': [0.04, 0.01, 0.01]},
        'expected_boundary_names': [face[0] for face in FACES],
        'boundary_areas': {'inlet': 0.0001, 'outlet': 0.0001, 'wall_ymin': 0.0004,
                           'wall_ymax': 0.0004, 'wall_zmin': 0.0004, 'wall_zmax': 0.0004},
        'total_surface_area': 0.0018,
        'enclosed_volume': 0.000004,
        'nodes': 8,
        'triangles': 12,
        'volume_cells': 0,
        'zone_type': 'wall',
        'note': 'Names are surface identifiers; all input zones use wall type and require physical boundary assignment later.',
    }
    contract_bytes = (json.dumps(contract, indent=2) + '\n').encode('ascii')
    created = []
    try:
        for path in (mesh_path, contract_path):
            if path.exists():
                raise FileExistsError(f'Output already exists: {path}')
        for path, content in ((mesh_path, payload), (contract_path, contract_bytes)):
            with path.open('xb') as stream:
                created.append(path)
                stream.write(content)
    except (OSError, ValueError):
        for path in reversed(created):
            path.unlink(missing_ok=True)
        raise
    return mesh_path, contract_path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', required=True, type=Path)
    args = parser.parse_args()
    try:
        paths = generate(args.output_dir)
    except OSError as exc:
        parser.exit(1, f'Error: {exc}\n')
    for path in paths:
        print(path)


if __name__ == '__main__':
    main()
