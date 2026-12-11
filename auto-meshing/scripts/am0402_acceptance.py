"""Offline AM-04-02 acceptance. Never runs Fluent or SpaceClaim."""
import argparse
import csv
from decimal import Decimal, InvalidOperation, localcontext
import io
import json
import math
import re
import sys
from pathlib import Path

from run_v221_native_layer_benchmark import (
    frozen_bytes, plain_local_file, same_path, same_source, source, unchanged,
)

INPUT_SCHEMA = 'am0402.acceptance-input.v1'
OUTPUT_SCHEMA = 'am0402.acceptance.v1'
EXPECTED = {'fluid': Decimal('4e-6'), 'solid': Decimal('8e-7')}
COLUMNS = ('cellnumber', 'x-coordinate', 'y-coordinate', 'z-coordinate',
           'cell-zone', 'cell-id', 'cell-volume', 'orthogonal-quality')
WALLS = {'fluid_solid_interface', 'fluid_ymax', 'fluid_zmin', 'fluid_zmax'}
NUM = r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?'
# Match the whole top-level prompt before applying the command allowlist.
COMMAND = re.compile(r'(?m)^[ \t]*(?:/[^\s>]*)?>[ \t]*([^\n]*)(?:\n|$)')


def require(value, reason):
    if not value:
        raise ValueError(reason)


def only(pattern, text, label, flags=re.M):
    found = re.findall(pattern, text, flags)
    require(len(found) == 1, f'Expected exactly one {label}; found {len(found)}')
    return found[0]


def decimal(text):
    require(bool(re.fullmatch(NUM, text)) and len(text) < 50, 'Invalid numeric field')
    result = Decimal(text)
    require(result.is_finite() and -100 <= result.adjusted() <= 100, 'Numeric field outside supported range')
    return result


def whole(text):
    value = decimal(text)
    require(0 < value <= 2**53 and value == value.to_integral_value(), 'Invalid positive integer identity')
    return int(value)


def close(a, b, tolerance=Decimal('2e-6')):
    return abs(a - b) <= tolerance * max(abs(a), abs(b))


def same_printed(a, b):
    return abs(a - b) <= (Decimal(10) ** a.as_tuple().exponent +
                          Decimal(10) ** b.as_tuple().exponent) / 2


def check_export(section, directory, export_path):
    for pattern, label in (
        (r'^Surfaces\(1\) \[\(\)\] \(\)\s*$', 'empty surface selection'),
        (r'^space is assumed to be the delimiter \[no\] yes\s*$', 'comma delimiter'),
        (r'^if Cell-Centered not chosen, node values of scalars are reported \[no\] yes\s*$', 'cell centering'),
        (r'^wrote ascii data on cells\s*$', 'successful cell export'),
        (r'^Done\.\s*$', 'completed cell export'),
    ):
        only(pattern, section, label)
    fields = re.findall(r'^ASCII scalar\((\d+)\)>\s*(\S+)\s*$', section, re.M)
    require(fields == list(zip('12345', ('orthogonal-quality', 'cell-volume', 'cell-id', 'cell-zone', 'q'))),
            'Native ASCII scalar selections do not match the verified V221 export format')
    def resolve(value):
        path = Path(value.strip().strip('"'))
        return path if path.is_absolute() else Path(directory) / path
    requested = only(r'^ASCII file name \[\] (.+)$', section, 'ASCII output path')
    written = only(r'^Writing "([^"\n]+)"\.\.\.\s*$', section, 'actual ASCII output path')
    require(all(same_path(resolve(p), export_path) for p in (requested, written)),
            'Native ASCII export path does not match the bound CSV')


def parse_solver(text, mesh_path, export_path):
    """Parse the observed V221 transcript dialect, scoped to one read and export."""
    directory = only(r'^Current Directory: "([^"\n]+)"\s*$', text, 'transcript working directory')
    exe = only(r'^Executable Path: (.+)$', text, 'native executable path').strip()
    require(bool(re.search(r'[/\\]v221[/\\].*[/\\]fluent\.exe$', exe, re.I)), 'Not a V221 Fluent transcript')
    pid = whole(only(r'^Cortex Process ID: (\d+)\s*$', text, 'Cortex PID'))
    build_id = only(r'Build Id: (\d+)\s*$', text, 'build ID')
    started = only(r'^Transcript Start Time: ([^\n]+)$', text, 'transcript start')
    ended = only(r'^Transcript Stop Time: ([^\n]+)$', text, 'transcript stop')
    commands = list(COMMAND.finditer(text))
    actual = [match[1].strip() for match in commands]
    require(len(actual) == 6 and actual[0].startswith('/file/read-case ')
            and set(actual[1:4]) == {'/mesh/check', '/mesh/quality', '/define/boundary-conditions/list-zones'}
            and actual[4:] == ['/file/export/ascii', '/exit yes'],
            'Expected one read, read-only mesh queries, one export and exit in the same transcript')
    sections = [text[m.end():commands[i+1].start() if i+1 < len(commands) else len(text)]
                for i, m in enumerate(commands)]
    require(not re.search(r'^\s*(?:Error:|Fatal:|Warning:|Invalid command|Failed to)', '\n'.join(sections), re.M | re.I),
            'Native inspection or export reported an error/warning')
    read_path = only(r'^Reading from [^"\n]*"([^"\n]+)"[^\n]*$', sections[0], 'actual read path')
    require(same_path(read_path, mesh_path), 'Transcript read path does not match the bound Solver mesh')
    requested = Path(actual[0].removeprefix('/file/read-case ').strip().strip('"'))
    require(same_path(requested if requested.is_absolute() else Path(directory) / requested, mesh_path),
            'Transcript read command does not match the bound Solver mesh')
    only(r'^Mesh is now scaled to meters\.\s*$', sections[0], 'native scale confirmation')
    read_total = whole(only(r'^\s*(\d+) cells,\s+2 cell zones \.\.\.\s*$', sections[0], 'two-zone cell count'))
    pairs = re.findall(r'^\s*(\d+) [^\n]*?\bcells,\s+zone id: (\d+)\s*$', sections[0], re.M)
    counts = {whole(zone): whole(count) for count, zone in pairs}
    require(len(pairs) == len(counts) == 2 and sum(counts.values()) == read_total, 'Invalid native cell-zone totals')
    check = sections[actual.index('/mesh/check')]
    only(r'^ Checking mesh\.+\s*\nDone\.\s*$', check, 'completed mesh check')
    minimum_v, total_v = [decimal(only(r'^\s*' + key + r' volume \(m3\):\s*(' + NUM + r')\s*$',
                                    check, key + ' volume')) for key in ('minimum', 'total')]
    require(0 < minimum_v <= total_v, 'Non-positive mesh-check volume')
    quality = sections[actual.index('/mesh/quality')]
    oq, zone, cell = only(r'^Minimum Orthogonal Quality\s*=\s*(' + NUM +
                          r') cell \d+ on zone (\d+) \(ID: (\d+) on partition: \d+\) at location [^\n]+$',
                          quality, 'global Orthogonal Quality minimum')
    listing = sections[actual.index('/define/boundary-conditions/list-zones')]
    rows = re.findall(r'^\s*(\d+)\s+(\S+)\s+(\S+)\s+[^\n]*\bcell\s*$', listing, re.M)
    by_zone = {whole(z): name for z, name, kind in rows if name == kind and name in EXPECTED}
    require(len(rows) == len(by_zone) == 2 and set(by_zone) == set(counts)
            and set(by_zone.values()) == set(EXPECTED), 'Native list-zones did not bind distinct fluid and solid')
    check_export(sections[4], directory, export_path)
    require(whole(zone) in counts, 'Global minimum references an unknown zone')
    return dict(pid=pid, executable=exe, build_id=build_id, transcript_start=started,
                transcript_stop=ended, counts=counts, by_zone=by_zone, minimum_oq=decimal(oq),
                minimum_oq_cell=(whole(zone), whole(cell)), minimum_volume=minimum_v, total_volume=total_v)


def read_quality(stream, native, saved_regions):
    """Aggregate the observed V221 CSV without deriving quality from geometry."""
    reader = csv.reader(stream, strict=True)
    require(tuple(x.strip() for x in next(reader, ())) == COLUMNS, 'Unexpected native ASCII CSV column names')
    stats = {name: dict(cell_count=0, minimum_orthogonal_quality=None, count_oq_lt_0_1=0,
                        minimum_volume_m3=None, total_volume_m3=Decimal(0)) for name in EXPECTED}
    seen_cells, seen_rows = set(), set()
    expected_rows = sum(native['counts'].values())
    global_cell_oq = None
    with localcontext() as ctx:
        ctx.prec = 50
        for line, row in enumerate(reader, 2):
            require(len(row) == len(COLUMNS), f'Invalid quality CSV row {line}')
            number, x, y, z, zone, cell, vol, oq = [value.strip() for value in row]
            number, zone, cell = map(whole, (number, zone, cell))
            require(zone in native['by_zone'], f'Unknown zone at CSV row {line}')
            key = (zone, cell)
            require(number not in seen_rows and key not in seen_cells and 1 <= number <= expected_rows,
                    f'Duplicate or out of range cell identity at CSV row {line}')
            seen_rows.add(number)
            seen_cells.add(key)
            name = native['by_zone'][zone]
            xx, yy, zz = map(decimal, (x, y, z))
            tolerance = Decimal('1e-8')
            ylow, yhigh = (Decimal(0), Decimal('.01')) if name == 'fluid' else (Decimal('-.002'), Decimal(0))
            require(-tolerance <= xx <= Decimal('.04') + tolerance and
                    ylow - tolerance <= yy <= yhigh + tolerance and
                    -tolerance <= zz <= Decimal('.01') + tolerance, f'Centroid outside {name}: row {line}')
            vol, oq = map(decimal, (vol, oq))
            require(0 < vol <= EXPECTED[name] and 0 <= oq <= 1, f'Invalid volume or OQ: row {line}')
            require(oq.as_tuple().exponent <= -9, f'Insufficient OQ precision at row {line}')
            # A printed threshold or its rounding interval does not prove the lower bound.
            half_ulp = Decimal(10) ** oq.as_tuple().exponent / 2
            values = stats[name]
            values['cell_count'] += 1
            values['count_oq_lt_0_1'] += int(oq < Decimal('.1'))
            values['threshold_ambiguous'] = values.get('threshold_ambiguous', 0) + int(
                oq - half_ulp < Decimal('.1') <= oq + half_ulp)
            values['total_volume_m3'] += vol
            for key_name, value in (('minimum_volume_m3', vol), ('minimum_orthogonal_quality', oq)):
                if values[key_name] is None or value < values[key_name]:
                    values[key_name] = value
            if key == native['minimum_oq_cell']:
                global_cell_oq = oq
        require(len(seen_rows) == expected_rows, 'Quality export does not cover the native cell census')
        for zone, name in native['by_zone'].items():
            row = stats[name]
            saved = saved_regions[name]
            require(row['cell_count'] == native['counts'][zone] == saved['cells'], f'{name}: inconsistent cell count')
            for field, saved_key in (('minimum_volume_m3', 'min_m3'), ('total_volume_m3', 'total_m3')):
                require(close(row[field], Decimal(str(saved[saved_key]))),
                        f'{name}: native {field} differs from independent signed-volume evidence')
            require(close(row['total_volume_m3'], EXPECTED[name]), f'{name}: wrong physical volume')
        minimum_oq = min(v['minimum_orthogonal_quality'] for v in stats.values())
        require(global_cell_oq == minimum_oq and same_printed(minimum_oq, native['minimum_oq']),
                'Global native OQ value or its identified cell does not match the complete CSV')
        require(close(min(v['minimum_volume_m3'] for v in stats.values()), native['minimum_volume']) and
                close(sum(v['total_volume_m3'] for v in stats.values()), native['total_volume']),
                'CSV volumes disagree with native mesh-check summary')
    return stats


def check_layers(record, topology):
    require(record['strict_pass'] is True and record['status'] == 'passed',
            record.get('scope_reason', 'Layer inspector did not pass'))
    for key in ('topology_errors_by_face', 'unknowns_by_face', 'global_errors', 'node_map_counts'):
        require(not record[key], f'Unresolved layer evidence: {key}')
    require(set(record['walls']) == WALLS, 'Unexpected layer wall coverage')
    roots, wedges, caps = set(), set(), set()
    for name, wall in record['walls'].items():
        n = wall['face_count']
        surface = topology['surfaces'][name]
        require(n == len(wall['faces']) == surface['faces'] > 0 and
                wall['counts_by_status'] == {'passed': n, 'failed': 0, 'needs_review': 0} and
                math.isclose(wall['area_m2'], surface['area_m2'], rel_tol=1e-6), f'{name}: incomplete wall evidence')
        for face in wall['faces']:
            chain = face['chain']
            require(face['status'] == 'passed' and not any(face[k] for k in ('errors', 'unknowns', 'height_violations'))
                    and face['face_id'] not in roots and len(chain) == len(face['vertices']) == 3,
                    f'{name}: missing or invalid wedge chain')
            base = face['face_id']
            roots.add(base)
            next_cell = chain[0]['cell_id']
            for step in chain:
                require(step['base_face_id'] == base and step['cell_id'] == next_cell and
                        next_cell not in wedges and step['next_cell_id'], f'{name}: invalid wedge adjacency')
                wedges.add(next_cell)
                base, next_cell = step['cap_face_id'], step['next_cell_id']
            require(base not in caps, f'{name}: duplicate third cap')
            caps.add(base)
    require(len(wedges) == record['recovered_wedges'] == record['expected_wedges'] == 3 * len(roots) and
            len(caps) == record['recovered_third_caps'] == record['expected_third_caps'] == len(roots),
            'Incomplete unique wedge/cap coverage')
    return dict(wall_faces={k: v['face_count'] for k, v in record['walls'].items()},
                wedge_count=len(wedges), third_caps=len(caps))


def unique_object(pairs):
    result = dict(pairs)
    require(len(result) == len(pairs), 'Duplicate JSON keys')
    return result


def parse_json(data):
    def invalid(value):
        raise ValueError(f'Unsupported JSON constant {value}')
    return json.loads(data, object_pairs_hook=unique_object, parse_constant=invalid)


def bind_inputs(manifest_path):
    manifest = source(Path(manifest_path).absolute())
    inputs = parse_json(frozen_bytes(manifest))
    required = {'schema', 'cad', 'cad_gate', 'saved_mesh'}
    optional = {'solver_mesh', 'solver_transcript', 'quality_csv', 'scaffold_mesh', 'preservation_map'}
    require(isinstance(inputs, dict) and required <= set(inputs) <= required | optional and
            inputs['schema'] == INPUT_SCHEMA, 'Unsupported acceptance input schema or unexpected fields')
    solver = {'solver_mesh', 'solver_transcript', 'quality_csv'}
    require(not solver.intersection(inputs) or solver <= set(inputs), 'Provide all three Solver evidence files together')
    require('preservation_map' not in inputs or 'scaffold_mesh' in inputs, 'A preservation map requires a scaffold')
    refs = {}
    for key, record in inputs.items():
        if key == 'schema':
            continue
        require(isinstance(record, dict) and set(record) == {'path', 'sha256', 'bytes'}, f'{key}: invalid source record')
        current = source(record['path'])
        require(same_source(current, record), f'{key}: input hash or size does not match')
        refs[key] = current
    if 'solver_mesh' in refs:
        require(all(refs['solver_mesh'][k] == refs['saved_mesh'][k] for k in ('sha256', 'bytes')),
                'Solver mesh is not a byte-identical copy of the saved mesh')
    return manifest, refs


def transcript_bytes(raw):
    for encoding in ('utf-8-sig', 'gb18030'):
        try:
            return raw.decode(encoding).replace('\r\n', '\n')
        except UnicodeDecodeError:
            continue
    raise ValueError('Unknown V221 transcript encoding')


UNVERIFIED = {
    'solver_cell_identity_coverage': 'CSV checks unique export rows and zone/cell pairs, zone counts and aggregate statistics, and the global minimum cell. Need a native Solver cell census or native ID map to independently bind every exported cell to the reopened mesh.',
    'fresh_solver': 'Need native process start/exit acquisition with process identities and read-time SHA binding proving generation exited before the independent Solver opened this copy.',
    'solver_conformal_interface': 'Need V221 native reciprocal shadow thread and owner-zone IDs plus a face table with shared node-ID reverse rings or explicit native shadow-node and face pairing, and a native inventory showing no nonconformal, sliding, intersection or interpolation interfaces.',
    'same_run_lineage': 'Need a CAD/scaffold/shell/raw/final generation seal and native constructor/conversion mapping provenance; geometry preservation alone cannot establish this history.',
    'am03_am0401_regression': 'Need current-run AM-03 and seven AM-04-01 frozen-artifact identities, official check commands and result evidence.',
}


def evaluate(manifest_path, *, adapters=None):
    """Check real artifacts by default. Adapter injection is for software fixtures only."""
    from am0402_interface import inspect_interface, verify_preservation
    from am0402_layers import inspect_layers
    from am0402_scaffold import load_gate

    readers = dict(interface=inspect_interface, layers=inspect_layers, cad=load_gate, preserve=verify_preservation)
    readers.update(adapters or {})
    report = dict(schema=OUTPUT_SCHEMA, accepted=False, engineering_acceptance='needs_review',
                  evidence_mode='native_offline' if adapters is None else 'software_fixture', source={}, checks={})
    checks = report['checks']
    errors = (OSError, ValueError, KeyError, TypeError, RuntimeError, IndexError, OverflowError,
              InvalidOperation, csv.Error)

    def stage(name, operation):
        try:
            result = operation()
        except errors as exc:
            checks[name] = dict(passed=False, reason=str(exc))
            return None
        checks[name] = dict(passed=True)
        return result

    def pending(name, reason):
        checks[name] = dict(passed=False, reason=reason)

    for key, reason in UNVERIFIED.items():
        pending(key, reason)
    bound = stage('source_bindings', lambda: bind_inputs(manifest_path))
    if bound is None:
        return report
    manifest, refs = bound
    report['source'] = dict(manifest=manifest, **refs)
    mesh = refs['saved_mesh']

    def gate():
        records = readers['cad'](refs['cad'], refs['cad_gate']['path'])
        require(same_source(records[0], refs['cad_gate']), 'CAD gate identity mismatch')
        return records

    def native_interface():
        obj = readers['interface'](mesh['path'])
        require(obj['passed'] is True and obj['status'] == 'passed', obj.get('reason', 'Saved interface did not pass'))
        require(same_source(obj['source'], mesh), 'Saved interface input identity mismatch')
        return obj

    gate_records = stage('cad_gate', gate)
    topology = stage('saved_interface_and_volumes', native_interface)
    if topology is not None:
        interface = topology['surfaces']['fluid_solid_interface']
        report['interface'] = dict(physical_face_count=interface['faces'], shared_node_count=interface['nodes'],
                                   area_m2=interface['area_m2'])
        report['saved_regions'] = topology['signed_cell_volumes']

    def layers():
        record = readers['layers'](mesh['path'], refs['cad']['path'], refs['cad_gate']['path'])
        for actual, expected in ((record['source'], mesh), (record['cad'], refs['cad']),
                                 (record['cad_gate'], refs['cad_gate'])):
            require(same_source(actual, expected), 'Layer evidence source mismatch')
        return check_layers(record, topology)

    if topology is not None and gate_records is not None:
        report['layers'] = stage('all_wall_layers', layers)
    else:
        pending('all_wall_layers', 'Requires the independently verified CAD gate and saved interface')

    def preserve():
        mapping = parse_json(frozen_bytes(refs['preservation_map'])) if 'preservation_map' in refs else None
        obj = readers['preserve'](refs['scaffold_mesh']['path'], mesh['path'], mapping)
        require(obj['passed'] is True and obj['status'] == 'passed', obj.get('reason', 'Preservation did not pass'))
        for key, ref in (('scaffold', refs['scaffold_mesh']), ('candidate', mesh)):
            require(same_source(obj[key]['source'], ref), 'Preservation input identity mismatch')
        return obj['preserved_counts']

    if 'scaffold_mesh' in refs:
        report['preserved_counts'] = stage('solid_interface_preservation', preserve)
    else:
        pending('solid_interface_preservation', 'No bound scaffold mesh provided')

    if 'solver_transcript' in refs:
        def transcript():
            text = transcript_bytes(frozen_bytes(refs['solver_transcript']))
            return parse_solver(text, refs['solver_mesh']['path'], refs['quality_csv']['path'])

        native = stage('solver_transcript', transcript)
        if native is not None:
            report['solver_observed'] = native
        if native is not None and topology is not None:
            def quality():
                with io.TextIOWrapper(io.BytesIO(frozen_bytes(refs['quality_csv'])), encoding='utf-8-sig', newline='') as stream:
                    return read_quality(stream, native, report['saved_regions'])

            stats = stage('native_per_region_quality', quality)
            if stats is not None:
                report['regions'] = stats
                deficient = [name for name, row in stats.items() if row['count_oq_lt_0_1']]
                ambiguous = [name for name, row in stats.items() if row['threshold_ambiguous']]
                if deficient:
                    pending('native_per_region_quality', 'OQ below 0.1: ' + ', '.join(deficient))
                    checks['native_per_region_quality']['status'] = 'confirmed_violation'
                    report['engineering_acceptance'] = 'failed'
                elif ambiguous:
                    pending('native_per_region_quality', 'OQ unresolved at printing precision: ' + ', '.join(ambiguous))
                    checks['native_per_region_quality']['status'] = 'needs_review'
        else:
            pending('native_per_region_quality', 'Requires the bound Solver transcript and independent saved-mesh volumes')
    else:
        pending('solver_transcript', 'No bound Solver mesh, native transcript or quality CSV provided')
        pending('native_per_region_quality', 'No bound native per-cell Orthogonal Quality export')

    def recheck():
        for ref in (manifest, *refs.values(), *(gate_records or ())):
            unchanged(ref)
        return True

    integrity = stage('unchanged_sources', recheck)
    if not integrity:
        for key in ('cad_gate', 'saved_interface_and_volumes', 'all_wall_layers', 'solid_interface_preservation',
                    'solver_transcript', 'native_per_region_quality'):
            if checks[key]['passed'] or checks[key].get('status') == 'confirmed_violation':
                pending(key, 'Artifact changed during acceptance; stage result is invalid')
        report['engineering_acceptance'] = 'needs_review'
    report['software_fixture_passed'] = (adapters is not None and
                                         all(v['passed'] for key, v in checks.items() if key not in UNVERIFIED))
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('manifest', help=f'JSON {INPUT_SCHEMA} with SHA-256 source records')
    parser.add_argument('--output', type=Path, help='Write a new JSON report without overwriting')
    opts = parser.parse_args(argv)
    report = evaluate(opts.manifest)
    text = json.dumps(report, indent=2, allow_nan=False, default=str) + '\n'
    if opts.output:
        with opts.output.open('x', encoding='utf-8') as stream:
            stream.write(text)
    else:
        sys.stdout.write(text)
    return 0 if report['accepted'] else 2


if __name__ == '__main__':
    raise SystemExit(main())
