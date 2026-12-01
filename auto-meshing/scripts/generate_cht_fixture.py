#!/usr/bin/env python3
"""Generate a synthetic two-region Fluent ASCII surface mesh in metres."""

import argparse
import hashlib
import json
from pathlib import Path

MESH_NAME = 'cht_40x10x10_40x2x10mm_surface.msh'
CONTRACT_NAME = MESH_NAME + '.json'

# Coordinates in millimetres. The interface winding is outward from fluid;
# the solid uses the same triangles in reverse. Exterior windings are outward.
FACES = (
    ('inlet', ((0,0,0),(0,0,10),(0,10,10),(0,10,0))),
    ('outlet', ((40,0,0),(40,10,0),(40,10,10),(40,0,10))),
    ('fluid_ymax', ((0,10,0),(0,10,10),(40,10,10),(40,10,0))),
    ('fluid_zmin', ((0,0,0),(0,10,0),(40,10,0),(40,0,0))),
    ('fluid_zmax', ((0,0,10),(40,0,10),(40,10,10),(0,10,10))),
    ('solid_xmin', ((0,-2,0),(0,-2,10),(0,0,10),(0,0,0))),
    ('solid_xmax', ((40,-2,0),(40,0,0),(40,0,10),(40,-2,10))),
    ('solid_ymin', ((0,-2,0),(40,-2,0),(40,-2,10),(0,-2,10))),
    ('solid_zmin', ((0,-2,0),(0,0,0),(40,0,0),(40,-2,0))),
    ('solid_zmax', ((0,-2,10),(40,-2,10),(40,0,10),(0,0,10))),
    ('fluid_solid_interface', ((0,0,0),(40,0,0),(40,0,10),(0,0,10))),
)


def surface_bytes():
    """Return 22 triangles and 12 shared nodes, without volume cells."""
    nodes = sorted({node for _, corners in FACES for node in corners})
    ids = {node: i for i, node in enumerate(nodes, 1)}
    lines = ['(0 "Synthetic public CHT surface; coordinates in metres")', '(2 3)',
             f'(10 (0 1 {len(nodes):x} 0 3))', f'(10 (1 1 {len(nodes):x} 1 3)(']
    lines.extend(' '.join(f'{v / 1000:.6f}' for v in node) for node in nodes)
    lines.extend(['))', '(13 (0 1 16 0))'])
    for zone_id, (_, corners) in enumerate(FACES, 2):
        first = 2 * (zone_id - 2) + 1
        lines.append(f'(13 ({zone_id:x} {first:x} {first + 1:x} 3 3)(')
        for indices in ((0, 1, 2), (0, 2, 3)):
            lines.append(' '.join(f'{ids[corners[i]]:x}' for i in indices) + ' 0 0')
        lines.append('))')
    for zone_id, (name, _) in enumerate(FACES, 2):
        lines.append(f'(45 ({zone_id} wall {name})())')
    return ('\n'.join(lines) + '\n').encode('ascii')


def generate(output_dir):
    directory = Path(output_dir)
    directory.mkdir(parents=True, exist_ok=True)
    mesh_path, contract_path = directory / MESH_NAME, directory / CONTRACT_NAME
    payload = surface_bytes()
    areas = {'inlet': .0001, 'outlet': .0001, 'fluid_ymax': .0004,
             'fluid_zmin': .0004, 'fluid_zmax': .0004,
             'solid_xmin': .00002, 'solid_xmax': .00002, 'solid_ymin': .0004,
             'solid_zmin': .00008, 'solid_zmax': .00008,
             'fluid_solid_interface': .0004}
    contract = {
        'schema_version': 1,
        'description': 'Synthetic public two-region surface mesh; no volume cells',
        'input_file': MESH_NAME,
        'input_sha256': hashlib.sha256(payload).hexdigest(),
        'units': {'length': 'm', 'area': 'm^2', 'volume': 'm^3'},
        'regions': {
            'fluid': {'bounds': {'min': [0, 0, 0], 'max': [.04, .01, .01]},
                      'volume': .000004, 'interface_orientation': 'outward'},
            'solid': {'bounds': {'min': [0, -.002, 0], 'max': [.04, 0, .01]},
                      'volume': .0000008, 'interface_orientation': 'reverse'},
        },
        'bounds': {'min': [0, -.002, 0], 'max': [.04, .01, .01]},
        'expected_boundary_names': [name for name, _ in FACES],
        'boundary_areas': areas,
        'interface': {'zone': 'fluid_solid_interface', 'incident_regions': ['fluid', 'solid'],
                      'area': .0004, 'triangles': 2, 'plane': 'y=0'},
        'union_exterior_area': .002, 'unique_surface_area': .0024,
        'nodes': 12, 'triangles': 22, 'volume_cells': 0, 'zone_type': 'wall',
        'note': 'Single shared interface is represented once with zero cell references. Region incidence is geometric metadata; the file has no volume cells. Import and meshing compatibility are unverified.',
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
