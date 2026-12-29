"""Verified external Gaussian opt/frequency imports; never native receipts.

This module has no scheduler or native execution entry points. The caller owns
the workflow lock and checks that activation cannot invalidate running work.
Every use rechecks immutable snapshots and revalidates the actual Gaussian text.
"""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import math
import re
import uuid

import numpy as np

from . import common, gaussian_helpers as gaussian, xyz_helpers as xyz


def _fail(message):
    raise common.NeedsReview('Manual Opt import rejected: ' + message)


def _compact(route):
    return re.sub(r'\s+', '', str(route)).lower()


def _signature(route):
    """Finite grammar: unknown options are rejected, not silently discarded."""
    body = re.sub(r'^\s*#[pnt]?\s*', '', str(route), flags=re.I).lower()
    models = list(re.finditer(r'(?<![\w])([a-z][a-z0-9-]*)\s*/\s*([a-z0-9+*-]+(?:\([^)]*\))?)', body))
    if len(models) != 1:
        _fail('Cannot verify the functional and basis set. Specify both as in the project configuration.')
    model = models[0]
    signature = {'model': _compact(model.group(0)), 'dispersion': None, 'scrf': None}
    value = _compact(body[:model.start()] + ' ' + body[model.end():])
    options = {}
    names = ('empiricaldispersion', 'symmetry', 'nosymm', 'guess', 'scrf', 'freq', 'geom', 'opt', 'em')
    while value:
        name = next((name for name in names if value.startswith(name)), None)
        if name is None:
            _fail('Unsupported or model-changing route keyword: ' + value[:70])
        value = value[len(name):]
        argument = None
        if value.startswith('='):
            value = value[1:]
            if value.startswith('('):
                depth = 0
                end = None
                for i, char in enumerate(value):
                    depth += (char == '(') - (char == ')')
                    if depth == 0:
                        end = i + 1
                        break
                if end is None:
                    _fail('Unclosed parentheses in the route section.')
                argument, value = value[1:end-1], value[end:]
            else:
                # For scalar arguments, stop at the next recognized keyword.
                match = re.match(r'(?:gd3bj|gd3|gd2|none|read|check|allcheck|noraman|raman|'
                                 r'tight|verytight|calcfc|calcall|cartesian|gdiis|rfo|'
                                 r'maxcycles=\d+|maxstep=\d+)', value)
                if not match:
                    _fail('Use an unambiguous route syntax. Enclose multiple options in parentheses.')
                argument, value = match.group(0), value[match.end():]
        if name in options:
            _fail('Duplicate route keyword: ' + name)
        options[name] = argument
    for name, argument in options.items():
        if name in ('em', 'empiricaldispersion'):
            if signature['dispersion'] is not None or argument not in ('gd3bj', 'gd3', 'gd2'):
                _fail('The dispersion correction is duplicated or cannot be verified.')
            signature['dispersion'] = argument
        elif name == 'scrf':
            if not argument:
                _fail('Specify the solvent model explicitly.')
            parts = argument.split(',')
            if len(set(parts)) != len(parts):
                _fail('Duplicate SCRF option.')
            signature['scrf'] = sorted(parts)
        elif name == 'opt':
            if argument is not None:
                for option in argument.split(','):
                    if (option not in ('tight', 'verytight', 'calcfc', 'calcall', 'cartesian', 'gdiis', 'rfo')
                            and not re.fullmatch(r'(?:maxcycles|maxstep)=\d+', option)):
                        _fail('Unsupported constraint, transition state, or unverified optimization option: ' + option)
        elif name == 'freq':
            if argument not in (None, 'noraman', 'raman'):
                _fail('The frequency options are unsupported. Provide a complete standard frequency calculation.')
        elif name == 'nosymm':
            if argument is not None:
                _fail('NoSymm takes no options.')
        elif name == 'symmetry':
            if argument != 'none':
                _fail('The supported symmetry option is Symmetry=None.')
        elif name in ('geom', 'guess'):
            # Self-contained Cartesian inputs make checkpoint files optional.
            # A bare checkpoint reference cannot prove which molecule was used.
            _fail('Provide a self-contained GJF with full Cartesian coordinates and no Geom/Guess checkpoint dependencies.')
    return signature, options


def _read_input(path):
    lines = Path(path).read_text(encoding='utf-8-sig', errors='strict').splitlines()
    if any(re.match(r'\s*--link1--', line, re.I) for line in lines):
        _fail('Explicit Link1 in a GJF is unsupported. Provide a single Opt Freq input or separate Opt and Freq file pairs.')
    start = next((i for i, line in enumerate(lines) if line.lstrip().startswith('#')), None)
    if start is None:
        _fail('The GJF file has no route section.')
    if any(line.strip() and not line.lstrip().startswith('%') for line in lines[:start]):
        _fail('Unrecognized content precedes the GJF route section.')
    i = start
    routes = []
    while i < len(lines) and lines[i].strip():
        routes.append(lines[i].strip()); i += 1
    route = ' '.join(routes)
    while i < len(lines) and not lines[i].strip(): i += 1
    while i < len(lines) and lines[i].strip(): i += 1  # title
    while i < len(lines) and not lines[i].strip(): i += 1
    if i >= len(lines) or not re.fullmatch(r'\s*[+-]?\d+\s+\d+\s*', lines[i]):
        _fail('The GJF must include explicit total charge, spin multiplicity, and coordinates.')
    charge, multiplicity = map(int, lines[i].split()); i += 1
    symbols, coordinates = [], []
    while i < len(lines) and lines[i].strip():
        parts = lines[i].replace(',', ' ').split(); i += 1
        if len(parts) == 5 and parts[1] == '0':
            parts.pop(1)
        if len(parts) != 4 or not re.fullmatch(r'[A-Za-z]{1,2}', parts[0]):
            _fail('Provide unconstrained Cartesian coordinates in the original atom order. Frozen atoms and Z-matrices are unsupported.')
        try:
            row = [float(x.replace('D', 'E').replace('d', 'e')) for x in parts[1:]]
        except ValueError:
            _fail('The GJF coordinates must be numeric.')
        if not all(math.isfinite(x) for x in row):
            _fail('The GJF contains nonfinite coordinates.')
        symbols.append(parts[0].capitalize()); coordinates.append(row)
    if any(line.strip() for line in lines[i:]):
        _fail('Additional input follows the coordinates (such as constraints or a custom basis set). Use the full standard project Opt/Freq input.')
    return {'route': route, 'charge': charge, 'multiplicity': multiplicity,
            'symbols': symbols, 'coordinates_A': coordinates}


def _geometry_agreement(a, b, message, tolerance=2e-5):
    if len(a) != len(b) or not a:
        _fail(message + '. Atom counts differ.')
    rmsd, transform = xyz.kabsch_rmsd(a, b, return_transform=True)
    transformed = np.asarray(a) @ np.asarray(transform['rotation']) + np.asarray(transform['translation'])
    maximum = float(np.linalg.norm(transformed - np.asarray(b), axis=1).max())
    if maximum > tolerance:
        _fail(message + f'. Maximum coordinate displacement: {maximum:.6g} Å.')
    return {'fixed_map_rmsd_A': rmsd, 'max_displacement_A': maximum, 'tolerance_A': tolerance}


def _optimization_marker(lines, tables, parsed, requested, role):
    """Identify the real Opt completion, not the Freq Link103 Hessian check."""
    markers = [i+1 for i, line in enumerate(lines) if re.match(r'^\s*Optimization completed\.', line)]
    if not markers:
        _fail('The Optimization completed. marker is missing. Normal termination alone cannot establish convergence.')
    if role != 'combined':
        return markers[-1]
    frequency_sets = [s for s in parsed.get('frequency_sets', []) if s.get('frequencies_cm1')]
    if not frequency_sets:
        _fail('Complete frequency results are missing.')
    start = frequency_sets[-1]['line_number']
    before = [n for n in markers if n < start]
    later = [n for n in markers if n > start]
    if not before:
        _fail('There is no converged optimization before the frequency results.')
    if not later:
        return before[-1]
    # Accept only the single auto-generated two-step Opt/Freq chain. A marker
    # after the frequency table is the Link103 *check*, not another geometry
    # optimization. Refuse any ambiguity or evidence of a changed geometry.
    from . import stages
    _, orientation_warnings = gaussian._orientation_tables(lines)
    if orientation_warnings:
        _fail('The coordinate tables are incomplete or anomalous, so the post-frequency geometry cannot be verified.')
    routes = parsed.get('routes', [])
    links = [i+1 for i, s in enumerate(lines) if re.match(
        r'^\s*Link1:\s*Proceeding to internal job step number\s+2\.?\s*$', s, re.I)]
    if (len(routes) != 2 or len(links) != 1 or len(later) != 1
            or parsed.get('normal_termination_count') != 2
            or not stages.route_chain_valid(parsed, requested, 'opt')
            or not (before[-1] < links[0] < routes[1]['line_number'] < start < later[0])):
        _fail('The optimization marker after the frequencies cannot be verified as an internal frequency convergence check.')
    termination = [i+1 for i, s in enumerate(lines) if re.match(r'^\s*Normal termination of Gaussian', s, re.I)]
    if len(termination) != 2 or not (before[-1] < termination[0] < links[0] < later[0] < termination[1]):
        _fail('The completion order of the internal Gaussian steps cannot be verified.')
    frequency_rows = frequency_sets[-1].get('row_line_numbers', [])
    if not frequency_rows or max(frequency_rows) >= later[0]:
        _fail('The frequency results and subsequent check have an unverified order.')
    entries = [i+1 for i, s in enumerate(lines) if re.match(
        r'^\s*\(Enter\s+.*[/\\]l103\.exe\)\s*$', s, re.I) and max(frequency_rows) < i+1 < later[0]]
    if len(entries) != 1:
        _fail('The post-frequency convergence report lacks Link 103 evidence.')
    leaves = [i+1 for i, s in enumerate(lines) if re.match(r'^\s*Leave Link\s+103\b', s, re.I)
              and later[0] < i+1 < termination[1]]
    if len(leaves) != 1:
        _fail('The post-frequency Link 103 exit record cannot be verified.')
    check = lines[entries[-1]-1:later[0]-1]
    for label in ('Maximum Force', 'RMS Force', 'Maximum Displacement', 'RMS Displacement'):
        token = re.escape(label).replace(r'\ ',r'\s+')
        if not any(re.match(r'^\s*'+token+r'\s+\S+\s+\S+\s+YES\s*$', s, re.I) for s in check):
            _fail('Some post-frequency Link 103 convergence criteria were not met.')
    if any(start < t['line_number'] < termination[1] for t in tables):
        _fail('A new coordinate table follows the frequencies, so the geometry cannot be established as unchanged.')
    if any(re.match(r'^\s*(?:SCF Done:|Link1:\s*Proceeding|Entering Gaussian System)', s, re.I)
           for s in lines[start:termination[1]-1]):
        _fail('A new calculation step follows the frequencies, so the geometry cannot be established as unchanged.')
    opt_table = next((t for t in reversed(tables) if t['end_line_number'] < before[-1]), None)
    freq_table = next((t for t in reversed(tables) if t['end_line_number'] < start), None)
    if opt_table is None or freq_table is None:
        _fail('The optimization or frequency geometry lacks coordinate evidence.')
    if [r['element'] for r in opt_table['rows']] != [r['element'] for r in freq_table['rows']]:
        _fail('The optimization and frequency geometries have different atom orders.')
    _geometry_agreement([r['coordinates_A'] for r in opt_table['rows']],
                        [r['coordinates_A'] for r in freq_table['rows']],
                        'Optimization and frequency geometries differ')
    return before[-1]


def _validate_pair(gjf, log, cfg, reference, expected, role):
    from . import stages
    inp = _read_input(gjf)
    signature, options = _signature(inp['route'])
    if signature != expected:
        _fail('The final functional, basis set, solvent, or dispersion correction differs from the project settings.')
    if (role == 'combined' and not {'opt', 'freq'} <= set(options)
            or role == 'opt' and ('opt' not in options or 'freq' in options)
            or role == 'freq' and ('freq' not in options or 'opt' in options)):
        _fail('The input calculation type does not match the selected import mode: ' + role)
    symbols = [a['element'] for a in sorted(reference['atoms'], key=lambda a: a['original_id'])]
    if inp['symbols'] != symbols:
        _fail('The GJF atom count, elements, or atom order differs from the original structure.')
    if inp['charge'] != cfg['charge'] or inp['multiplicity'] != cfg['multiplicity']:
        _fail('The GJF charge or multiplicity differs from the project settings.')
    initial_qc = xyz.validate_coordinates(inp['coordinates_A'], reference, symbols=symbols)
    if not initial_qc['valid']:
        _fail('The GJF failed a structure, atom mapping, or chirality check: ' + str(initial_qc['errors'][:4]))
    text = Path(log).read_text(encoding='utf-8', errors='replace')
    parsed = gaussian.parse_gaussian_text(text, source_name=str(Path(log)))
    if not parsed.get('success') or parsed.get('error_termination_count'):
        _fail('The log is incomplete or contains a failed calculation. Provide the full log of the successful final calculation.')
    qc = stages.gaussian_qc(parsed, reference, cfg, {'route': inp['route'],
             'source_conformer': {'coordinates_A': inp['coordinates_A']}},
             'opt' if role != 'opt' else 'sp')
    # An opt-only job changes its coordinates. All its other native checks,
    # including final-job geometry, atom order and SCF energy, still apply.
    if role == 'opt':
        qc['issues'] = [issue for issue in qc['issues'] if issue != 'Fixed optimized geometry changed']
        qc['passed'] = not qc['issues']
    if not qc['passed']:
        _fail('; '.join(qc['issues']))
    lines = text.splitlines()
    tables, _ = gaussian._orientation_tables(lines)
    route_start = parsed['routes'][0]['line_number']
    first_table = next((t for t in tables if t['line_number'] > route_start), None)
    if first_table is None or [r['element'] for r in first_table['rows']] != symbols:
        _fail('The log has no verifiable initial coordinates.')
    initial_match = _geometry_agreement(inp['coordinates_A'], [r['coordinates_A'] for r in first_table['rows']],
                                        'The initial geometries in the GJF and log differ')
    optimization_match = None
    if role in ('opt', 'combined'):
        opt_marker = _optimization_marker(lines, tables, parsed, inp['route'], role)
        opt_table = next((t for t in reversed(tables) if t['end_line_number'] < opt_marker), None)
        if opt_table is None:
            _fail('The converged optimization lacks full geometry data.')
        optimization_match = _geometry_agreement([r['coordinates_A'] for r in opt_table['rows']],
                       parsed['final_coordinates_A'], 'The converged optimization geometry differs from the final frequency or result geometry')
    if role == 'freq':
        _geometry_agreement(inp['coordinates_A'], parsed['final_coordinates_A'], 'The frequency calculation changed the input geometry')
    parsed['neflow_qc'] = qc
    return {'parsed': parsed, 'input': inp, 'model': signature, 'initial_geometry_agreement': initial_match,
            'optimized_geometry_agreement': optimization_match}


def validate_files(project, task, gjf, log, *, freq_gjf=None, freq_log=None):
    """Read-only validation; raises NeedsReview on any unsupported or bad data."""
    project = Path(project)
    cfg = common.load_config(project)
    reference = common.read_json(project/'structure.json')
    if bool(freq_gjf) != bool(freq_log):
        _fail('For a separate frequency calculation, provide both frequency.gjf and frequency.log.')
    if task.get('route') != cfg['methods']['opt_route']:
        _fail('The original conformer Opt route differs from the project settings.')
    expected, _ = _signature(cfg['methods']['opt_route'])
    paths = {'opt_gjf': Path(gjf).expanduser().resolve(), 'opt_log': Path(log).expanduser().resolve()}
    if freq_gjf:
        paths.update(freq_gjf=Path(freq_gjf).expanduser().resolve(), freq_log=Path(freq_log).expanduser().resolve())
    for path in paths.values():
        if not path.is_file(): _fail('File does not exist: ' + str(path))
    if len(set(paths.values())) != len(paths):
        _fail('Each input or output role requires a distinct file.')
    before = {name: common.sha256(path) for name, path in paths.items()}
    opt = _validate_pair(paths['opt_gjf'], paths['opt_log'], cfg, reference, expected,
                         'opt' if freq_gjf else 'combined')
    final = opt
    split_match = None
    if freq_gjf:
        final = _validate_pair(paths['freq_gjf'], paths['freq_log'], cfg, reference, expected, 'freq')
        split_match = _geometry_agreement(opt['parsed']['final_coordinates_A'], final['parsed']['final_coordinates_A'],
                                          'The separate Opt and Freq calculations use different final geometries')
        if abs(opt['parsed']['final_scf_energy_hartree'] - final['parsed']['final_scf_energy_hartree']) > 1e-5:
            _fail('The electronic energies of the separate Opt and Freq calculations differ by more than 1e-5 hartree.')
    after = {name: common.sha256(path) for name, path in paths.items()}
    if before != after:
        _fail('The input files changed during validation.')
    parsed = final['parsed']
    return {'passed': True, 'issues': [], 'schema_version': 1, 'origin': 'external_manual_gaussian',
            'conformer_id': task['tag'], 'task_index': task['index'],
            'mode': 'split_opt_freq' if freq_gjf else 'combined_opt_freq',
            'config_sha256': common.sha256(project/'config.json'),
            'structure_sha256': common.sha256(project/'structure.json'),
            'original_tasks_sha256': common.sha256(project/'stages/opt/tasks.json'),
            'original_task_identity': {'index': task['index'], 'tag': task['tag'], 'route': task['route']},
            'inputs': {name: {'path': str(path), 'sha256': before[name]} for name, path in paths.items()},
            'model': expected, 'parsed': parsed, 'opt_parsed': opt['parsed'],
            'input': final['input'], 'opt_input': opt['input'],
            'initial_geometry_agreement': opt['initial_geometry_agreement'],
            'optimized_geometry_agreement': opt['optimized_geometry_agreement'],
            'split_geometry_agreement': split_match,
            'frequency_count': len(parsed['frequencies_cm1']),
            'minimum_frequency_cm1': min(parsed['frequencies_cm1']) if parsed['frequencies_cm1'] else None,
            'fixed_original_index_mapping_assumed': True,
            'atom_reordering_performed': False,
            'quantum_jobs_submitted': 0, 'checkpoint_required': False}


def prepare_import(project, task, gjf, log, *, freq_gjf=None, freq_log=None):
    """Snapshot validated external evidence; activation is a separate action."""
    project = Path(project)
    result = validate_files(project, task, gjf, log, freq_gjf=freq_gjf, freq_log=freq_log)
    import_id = 'manual_' + datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ') + '_' + uuid.uuid4().hex[:12]
    folder = common.project_path(project, 'audit/manual_opt/imports/' + import_id)
    folder.mkdir(parents=True, exist_ok=False)
    copied = {}
    for role, item in result['inputs'].items():
        suffix = '.gjf' if role.endswith('gjf') else '.log'
        target = folder/(role + suffix)
        data = Path(item['path']).read_bytes()
        if hashlib.sha256(data).hexdigest() != item['sha256']:
            _fail('A file changed before copying: ' + item['path'])
        with target.open('xb') as stream: stream.write(data)
        copied[role] = {'path': str(target), 'sha256': common.sha256(target), 'original_path': item['path']}
    # Validate the retained snapshots themselves, not an earlier source view.
    verified = validate_files(project, task, copied['opt_gjf']['path'], copied['opt_log']['path'],
        freq_gjf=copied.get('freq_gjf', {}).get('path'), freq_log=copied.get('freq_log', {}).get('path'))
    parsed_path = folder/'parsed.json'
    common.atomic_json(parsed_path, verified['parsed'])
    manifest = {key: value for key, value in verified.items() if key not in ('parsed', 'opt_parsed')}
    manifest.update(import_id=import_id, imported_UTC=datetime.now(timezone.utc).isoformat(),
                    inputs=copied, parsed_path=str(parsed_path), parsed_sha256=common.sha256(parsed_path),
                    native_execution_receipt_created=False)
    path = folder/'manifest.json'
    common.atomic_json(path, manifest)
    return {'import_id': import_id, 'manifest_path': str(path), 'manifest_sha256': common.sha256(path)}


def _registry(project):
    path = common.project_path(project, 'audit/manual_opt/accepted.json')
    return path, common.read_json(path) if path.is_file() else {'schema_version': 1, 'accepted': {}, 'history': []}


def activate_import(project, task, manifest_ref):
    """Caller holds workflow lock and has verified project/scheduler guards."""
    manifest_path = common.project_path(project, manifest_ref['manifest_path'])
    if common.sha256(manifest_path) != manifest_ref['manifest_sha256']:
        _fail('The import manifest checksum changed.')
    manifest = common.read_json(manifest_path)
    _verify_manifest(project, task, manifest, manifest_ref)
    path, registry = _registry(project)
    old = registry['accepted'].get(task['tag'])
    if old == manifest_ref:
        return accepted_task(project, task)
    registry['history'].append({'conformer_id': task['tag'], 'previous': old, 'accepted': manifest_ref,
                                'time': datetime.now(timezone.utc).isoformat()})
    registry['accepted'][task['tag']] = dict(manifest_ref)
    common.atomic_json(path, registry)
    common.event(project, {'event': 'manual_opt_import_activated', 'conformer_id': task['tag'],
                          'import_id': manifest['import_id'], 'manifest_sha256': manifest_ref['manifest_sha256'],
                          'origin': 'external_manual_gaussian', 'quantum_jobs_submitted': 0})
    return accepted_task(project, task)


def _verify_manifest(project, task, manifest, manifest_ref):
    project = Path(project)
    if (manifest.get('origin') != 'external_manual_gaussian' or manifest.get('passed') is not True
            or manifest.get('import_id') != manifest_ref['import_id']
            or manifest.get('original_task_identity') != {'index': task['index'], 'tag': task['tag'], 'route': task['route']}):
        _fail('The import record does not belong to this conformer or is not a valid external result.')
    for field, relative in [('config_sha256', 'config.json'), ('structure_sha256', 'structure.json'),
                            ('original_tasks_sha256', 'stages/opt/tasks.json')]:
        if common.sha256(project/relative) != manifest.get(field):
            _fail('The project configuration, structure, or task list changed after import.')
    manifest_path = common.project_path(project, manifest_ref['manifest_path'])
    folder = manifest_path.parent
    expected_folder = common.project_path(project, 'audit/manual_opt/imports/' + manifest['import_id'])
    if folder != expected_folder or manifest_path.name != 'manifest.json':
        _fail('The import evidence is in an unexpected location.')
    paths = {}
    for role, item in manifest['inputs'].items():
        path = common.project_path(project, item['path'])
        if path.parent != folder or not path.is_file() or common.sha256(path) != item['sha256']:
            _fail('The saved external input or log failed verification: ' + str(path))
        paths[role] = path
    expected_roles = {'opt_gjf', 'opt_log'} | ({'freq_gjf', 'freq_log'} if manifest['mode'] == 'split_opt_freq' else set())
    if set(paths) != expected_roles:
        _fail('The record of imported inputs and logs is incomplete.')
    parsed_path = common.project_path(project, manifest['parsed_path'])
    if parsed_path.parent != folder or common.sha256(parsed_path) != manifest['parsed_sha256']:
        _fail('The parsed import failed verification.')
    current = validate_files(project, task, paths['opt_gjf'], paths['opt_log'],
                              freq_gjf=paths.get('freq_gjf'), freq_log=paths.get('freq_log'))
    if current['parsed'] != common.read_json(parsed_path):
        _fail('Reparsing the external log produced results that differ from the saved results.')
    return current


def accepted_task(project, task):
    """Return accepted evidence after raw-file and science revalidation."""
    registry_path, registry = _registry(project)
    item = registry.get('accepted', {}).get(task['tag'])
    if item is None:
        return None
    manifest_path = common.project_path(project, item['manifest_path'])
    if not manifest_path.is_file() or common.sha256(manifest_path) != item['manifest_sha256']:
        _fail('The manual import manifest failed verification.')
    manifest = common.read_json(manifest_path)
    current = _verify_manifest(project, task, manifest, item)
    role = 'freq_log' if manifest['mode'] == 'split_opt_freq' else 'opt_log'
    gjf_role = 'freq_gjf' if role == 'freq_log' else 'opt_gjf'
    sources = {item['path']: item['sha256'] for item in manifest['inputs'].values()}
    sources.update({str(manifest_path): item['manifest_sha256'], str(registry_path): common.sha256(registry_path),
                    manifest['parsed_path']: manifest['parsed_sha256']})
    provenance = {'origin': 'external_manual_gaussian', 'import_id': manifest['import_id'],
                  'manifest_path': str(manifest_path), 'manifest_sha256': item['manifest_sha256'],
                  'original_conformer_id': task['tag'], 'mode': manifest['mode'],
                  'imported_UTC': manifest['imported_UTC'], 'input_files': manifest['inputs'],
                  'fixed_original_index_mapping_assumed': True, 'atom_reordering_performed': False,
                  'native_execution_receipt_created': False}
    return {'parsed': current['parsed'], 'log': manifest['inputs'][role]['path'],
            'log_sha256': manifest['inputs'][role]['sha256'], 'parsed_path': manifest['parsed_path'],
            'input_sha256': manifest['inputs'][gjf_role]['sha256'], 'import_id': manifest['import_id'],
            'provenance': provenance, 'sources': sources}


def validate_accepted_log(project, log):
    """Resolve a retained opt/frequency log only through its accepted binding."""
    target = common.project_path(project, log)
    _, registry = _registry(project)
    if not registry.get('accepted'):
        if target.is_relative_to(common.project_path(project, 'audit/manual_opt/imports')):
            _fail('Validate and activate this external log before using it.')
        return None
    tasks = common.read_json(Path(project)/'stages/opt/tasks.json')
    for task in tasks:
        item = registry['accepted'].get(task['tag'])
        if item is None:
            continue
        path = common.project_path(project, item['manifest_path'])
        if common.sha256(path) != item['manifest_sha256']:
            _fail('The manual import manifest failed verification.')
        manifest = common.read_json(path)
        if str(target) in [value['path'] for key, value in manifest['inputs'].items() if key.endswith('_log')]:
            result = accepted_task(project, task)
            if Path(result['log']) != target:
                _fail('Thermochemistry requires the verified final frequency log.')
            return result
    if target.is_relative_to(common.project_path(project, 'audit/manual_opt/imports')):
        _fail('This external log is inactive or has been superseded by a new import.')
    return None
