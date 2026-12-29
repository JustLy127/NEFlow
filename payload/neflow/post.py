"""Audited thermochemistry and NMR/ECD ensemble postprocessing.

Only native Shermo provides thermal quantities. No shielding reference or chemical
shift conversion occurs here. Pure numerical functions are usable for replay
tests without starting Gaussian, Shermo, Multiwfn or Slurm.
"""
from __future__ import annotations

from pathlib import Path
from copy import deepcopy
import json
import math
import re

from . import common, gaussian_helpers

NUMBER = r'[+-]?(?:(?:\d+(?:\.\d*)?)|(?:\.\d+))(?:[EeDd][+-]?\d+)?'
HARTREE_KCAL = 627.5094740631
R_KCAL = 8.31446261815324 / 4184.0
ECD_COVERAGE_FWHM = 2.0
SHERMO_VERSION = '2.6.2'
SHERMO_TEMPLATES = {'2.3.4': 'shermo_settings.ini', SHERMO_VERSION: 'shermo_2_6_2_settings.ini'}


def _number(value):
    result = float(str(value).replace('D', 'E').replace('d', 'e'))
    if not math.isfinite(result):
        raise ValueError('Nonfinite numerical source')
    return result


def boltzmann(g_hartree, temperature_K=298.15):
    """Normalized weights, using energy differences to avoid underflow."""
    energies = [_number(g) for g in g_hartree]
    temperature = _number(temperature_K)
    if not energies or temperature <= 0:
        raise ValueError('Gibbs energies and a positive temperature are required')
    minimum = min(energies)
    relative = [(g - minimum) * HARTREE_KCAL for g in energies]
    factors = [math.exp(-g / (R_KCAL * temperature)) for g in relative]
    total = math.fsum(factors)
    weights = [f / total for f in factors]
    if any(w < 0 for w in weights) or abs(math.fsum(weights) - 1) > 1e-12:
        raise ValueError('Invalid Boltzmann normalization')
    return relative, weights


def parse_shermo(text, symbols, high_energy, thermo, *, multiplicity=1,
                 expected_frequencies=None, expected_version=None):
    """Validate native Shermo thermochemistry against its recorded inputs."""
    banners = re.findall(r'^[ \t]*Version[ \t]+(\S+)', text, re.M)
    if len(banners) != 1 or banners[0] not in SHERMO_TEMPLATES:
        raise ValueError('Missing, ambiguous or unsupported Shermo version')
    version = banners[0]
    if expected_version is not None and version != expected_version:
        raise ValueError(f'Expected Shermo {expected_version}, found {version}')
    parameters = [
        ('T_K', 'Temperature'), ('P_atm', 'Pressure'),
        ('sclZPE', 'Scale factor of vibrational frequencies for ZPE'),
        ('sclheat', 'Scale factor of vibrational frequencies for U(T)-U(0)'),
        ('sclS', 'Scale factor of vibrational frequencies for S(T)'),
        ('sclCV', 'Scale factor of vibrational frequencies for CV'),
    ]
    observed = {}
    for key, label in parameters:
        match = re.search(re.escape(label) + r':\s*(' + NUMBER + ')', text)
        if not match or abs(_number(match.group(1)) - _number(thermo[key])) > 1e-8:
            raise ValueError('Shermo parameter mismatch: ' + key)
        observed[key] = _number(match.group(1))
    if thermo['ilowfreq'] != 2 or "Low frequencies treatment: Grimme's interpolation for entropy" not in text:
        raise ValueError('Expected the recorded Grimme entropy interpolation')
    if version == SHERMO_VERSION:
        thresholds = re.findall(r'Vibrational frequency threshold used in the interpolation is\s+('
                                + NUMBER + r')\s+cm\^-1', text)
        if len(thresholds) != 1 or _number(thresholds[0]) != 100:
            raise ValueError('Expected a Shermo interpolation threshold of 100 cm^-1')
        observed['intpvib'] = _number(thresholds[0])
    if 'Default atomic masses: Same as the output file' not in text:
        raise ValueError('Shermo atomic mass source differs')
    spin = re.search(r'Spin multiplicity:\s*(\d+)', text)
    if not spin or int(spin.group(1)) != multiplicity:
        raise ValueError('Shermo spin multiplicity differs')
    atoms = re.findall(r'Atom\s+(\d+)\s+\(\s*([A-Z][a-z]?)\s*\)\s+Mass:\s*(' + NUMBER + r')\s+amu', text)
    if [int(a[0]) for a in atoms] != list(range(1, len(symbols) + 1)) or [a[1] for a in atoms] != list(symbols):
        raise ValueError('Shermo atom count or fixed atom order differs')
    if any(_number(a[2]) <= 0 for a in atoms):
        raise ValueError('Invalid atomic mass in Shermo output')
    count = re.search(r'There are\s+(\d+)\s+frequencies\s*\(cm\^-1\):([^\n]*(?:\n(?!\s*Note:)[^\n]*)*)', text)
    if not count:
        raise ValueError('Shermo frequency list is absent')
    frequencies = []
    for line in count.group(2).splitlines():
        fields = line.split()
        if not fields:
            continue
        if any(not re.fullmatch(NUMBER, field) for field in fields):
            break
        frequencies.extend(_number(field) for field in fields)
    if len(frequencies) != int(count.group(1)) or not frequencies or any(f <= 0 for f in frequencies):
        raise ValueError('Incomplete, zero or imaginary Shermo vibrational frequencies')
    if expected_frequencies is not None:
        if len(expected_frequencies) != len(frequencies) or any(abs(a - b) > .061 for a, b in zip(frequencies, expected_frequencies)):
            raise ValueError('Shermo frequencies differ from same-conformer Gaussian source')
    electronic = [_number(v) for v in re.findall(r'Electronic energy:\s*(' + NUMBER + r')\s*a.u.', text)]
    energy = _number(high_energy)
    if not electronic or any(abs(v - energy) > 5.1e-8 for v in electronic):
        raise ValueError('Shermo did not use the same-conformer SP energy override')
    correction = re.search(r'Thermal correction to G:[^\n]*?(' + NUMBER + r')\s*a.u.', text)
    totals = re.findall(r'Sum of electronic energy and thermal correction to G:\s*(' + NUMBER + r')\s*a.u.', text)
    if not correction or len(totals) != 1:
        raise ValueError('Missing or ambiguous native Gibbs energy')
    thermal_g = _number(correction.group(1)); total_g = _number(totals[0])
    if abs(total_g - energy - thermal_g) > 6e-7:
        raise ValueError('Gibbs energy composition failed; no extra electronic/CDS term is allowed')
    symmetry = re.search(r'Rotational symmetry number:\s*(\d+)', text)
    group = re.search(r'^\s*Point group:\s*(\S+)', text, re.M)
    if not symmetry or int(symmetry.group(1)) < 1 or not group:
        raise ValueError('Shermo molecular symmetry metadata is absent')
    return {'native_version': version, 'printed_settings': observed,
            'frequency_count': len(frequencies), 'printed_frequencies_cm1': frequencies,
            'atomic_masses_amu': [_number(a[2]) for a in atoms],
            'point_group': group.group(1), 'rotational_symmetry_number': int(symmetry.group(1)),
            'electronic_energy_hartree': energy, 'G_thermal_hartree_printed': thermal_g,
            'G_total_hartree': total_g, 'G_total_print_precision_hartree': 1e-7,
            'G_thermal_print_precision_hartree': 1e-6,
            'energy_composition': 'native G = SP electronic energy + thermal G; electronic/CDS included once'}


def weighted_shieldings(structure, matrix, weights):
    """Return raw fixed-atom averages plus separately grouped methyl signals."""
    atoms = sorted(structure['atoms'], key=lambda a: a['original_id'])
    symbols = [a['element'] for a in atoms]
    ids = [a['original_id'] for a in atoms]
    if ids != list(range(1, len(atoms) + 1)) or not matrix or len(matrix) != len(weights):
        raise ValueError('Shielding matrix, weights or fixed atom mapping are invalid')
    weights = [_number(p) for p in weights]
    if any(p < 0 for p in weights) or abs(math.fsum(weights) - 1) > 1e-12:
        raise ValueError('Shielding weights must be finite, nonnegative and normalized')
    converted = []
    for source in matrix:
        if len(source) != len(atoms):
            raise ValueError('Incomplete conformer shielding matrix')
        if source and isinstance(source[0], dict):
            if [r['atom_id'] for r in source] != ids or [r['element'] for r in source] != symbols:
                raise ValueError('Per-conformer shielding atom order differs')
            converted.append([_number(r['isotropic_ppm']) for r in source])
        else:
            converted.append([_number(v) for v in source])
    raw = []
    for atom_id, symbol in zip(ids, symbols):
        mean = math.fsum(p * row[atom_id - 1] for p, row in zip(weights, converted))
        raw.append({'atom_id': atom_id, 'element': symbol, 'weighted_sigma_ppm': mean})
    adjacency = {i: [] for i in ids}
    for bond in structure['bonds']:
        adjacency[bond['a']].append(bond['b']); adjacency[bond['b']].append(bond['a'])
    grouped = {}; occupied = set()
    for group in structure.get('methyl_groups', []):
        parent = group['parent_atom_id']; members = sorted(group['hydrogen_atom_ids'])
        if parent not in adjacency or symbols[parent - 1] != 'C' or len(members) != 3 or len(set(members)) != 3:
            raise ValueError('Invalid confirmed methyl group')
        if occupied.intersection(members) or any(i not in adjacency or symbols[i - 1] != 'H' or adjacency[i] != [parent] for i in members):
            raise ValueError('Methyl group membership overlaps or conflicts with bond mapping')
        if sorted(i for i in adjacency[parent] if symbols[i - 1] == 'H') != members or len(adjacency[parent]) != 4:
            raise ValueError('Confirmed methyl carbon must have three hydrogens and one other bond')
        occupied.update(members)
        grouped[min(members)] = {'atom_ids': ';'.join(map(str, members)), 'nucleus': '1H',
                                'weighted_sigma_ppm': math.fsum(raw[i - 1]['weighted_sigma_ppm'] for i in members) / 3,
                                'equivalence': 'three equivalent methyl hydrogens; group mean',
                                'parent_atom_id': parent}
    rows = []
    for atom in raw:
        i, symbol = atom['atom_id'], atom['element']
        if symbol not in ['C', 'H']:
            continue
        if i in occupied:
            if i in grouped:
                rows.append(grouped[i])
            continue
        parent = adjacency[i][0] if symbol == 'H' and len(adjacency[i]) == 1 else ''
        note = 'individual mapped nucleus'
        if parent and symbols[parent - 1] == 'O':
            note = 'exchangeable O-H hydrogen; individual mapped nucleus'
        rows.append({'atom_ids': str(i), 'nucleus': '13C' if symbol == 'C' else '1H',
                     'weighted_sigma_ppm': atom['weighted_sigma_ppm'],
                     'equivalence': note, 'parent_atom_id': parent})
    return {'rows': rows, 'raw_per_atom': raw, 'raw_per_conformer': converted,
            'grouped_methyl_count': len(grouped), 'raw_requested_nucleus_count': sum(s in ['C', 'H'] for s in symbols)}


def parse_td(text, expected_states, *, final_start_line=1):
    """Read complete Gaussian excitation/rotatory tables without cclib merging."""
    if isinstance(expected_states, bool) or not isinstance(expected_states, int) or expected_states < 1:
        raise ValueError('Positive expected TD state count is required')
    lines = text.splitlines()[max(0, final_start_line - 1):]
    excited = {}
    excitation = re.compile(r'^\s*Excited State\s+(\d+):\s+(.+?)\s+(' + NUMBER + r')\s+eV\s+(' + NUMBER + r')\s+nm\s+f\s*=\s*(' + NUMBER + ')', re.I)
    tables = {'length': [], 'velocity': []}
    active = None
    for line in lines:
        match = excitation.match(line)
        if match:
            i = int(match.group(1))
            if i in excited:
                raise ValueError('Duplicate Gaussian TD excitation state identifier')
            excited[i] = {'state': i, 'symmetry': match.group(2).strip(),
                          'energy_eV': _number(match.group(3)), 'wavelength_nm': _number(match.group(4)),
                          'oscillator_strength': _number(match.group(5))}
        if 'state' in line.lower() and re.search(r'R\s*\(\s*(?:length|velocity)\s*\)', line, re.I):
            tokens = line.split(); columns = {}
            for index, token in enumerate(tokens):
                for kind in tables:
                    if re.fullmatch(r'R\(' + kind + r'\)', token, re.I):
                        columns[kind] = index
            if not columns:
                raise ValueError('Unrecognized Gaussian rotatory strength table header')
            active = {'columns': columns, 'rows': {}}
            for kind in columns:
                tables[kind].append(active)
            continue
        if active is not None:
            fields = line.split()
            if fields and fields[0].isdigit() and all(re.fullmatch(NUMBER, token) for token in fields[1:]):
                if any(index >= len(fields) for index in active['columns'].values()):
                    raise ValueError('Truncated rotatory strength row')
                i = int(fields[0])
                if i in active['rows']:
                    raise ValueError('Duplicate TD rotatory state identifier')
                active['rows'][i] = {kind: _number(fields[index]) for kind, index in active['columns'].items()}
            elif fields:
                active = None
    required = list(range(1, expected_states + 1))
    if sorted(excited) != required:
        raise ValueError('Gaussian TD excitation count is incomplete or unexpected')
    selected = {}
    for kind in tables:
        if not tables[kind] or sorted(tables[kind][-1]['rows']) != required:
            raise ValueError('Incomplete Gaussian ' + kind + ' rotatory strengths')
        selected[kind] = tables[kind][-1]['rows']
    result = []
    for i in required:
        row = excited[i]
        if row['energy_eV'] <= 0 or row['wavelength_nm'] <= 0 or row['oscillator_strength'] < 0:
            raise ValueError('Invalid Gaussian electronic excitation')
        if abs(1239.8419843320026 / row['energy_eV'] - row['wavelength_nm']) > .2:
            raise ValueError('Gaussian excitation energy and wavelength are inconsistent')
        row.update(rotatory_length_cgs=selected['length'][i]['length'],
                   rotatory_velocity_cgs=selected['velocity'][i]['velocity'])
        result.append(row)
    return result


def _write_same(path, value):
    path = Path(path)
    if path.exists():
        if common.read_json(path) != value:
            raise RuntimeError('Frozen postprocessing record differs: ' + str(path))
    else:
        common.atomic_json(path, value)


def _complete(project, relative):
    path = common.project_path(project, relative)
    value = common.read_json(path)
    if value.get('complete') is not True:
        raise RuntimeError('Upstream stage is not scientifically complete: ' + str(path))
    rows = value.get('conformers', [])
    ids = [row['id'] for row in rows]
    if not ids or len(ids) != len(set(ids)) or any(not re.fullmatch(r'conf\d{4,}', str(i)) for i in ids):
        raise RuntimeError('Empty or duplicate upstream conformer identifiers')
    for name, digest in value.get('sources', {}).items():
        if common.sha256(common.project_path(project, name)) != digest:
            raise RuntimeError('Upstream stage completion source changed: ' + str(name))
    return path, value, {row['id']: row for row in rows}


def _native_gaussian(project, path, symbols, cfg, route_key, *, requested_route=None):
    path = common.project_path(project, path)
    if route_key == 'opt_route':
        from . import manual_opt
        external = manual_opt.validate_accepted_log(project, path)
        if external is not None:
            parsed = external['parsed']
            if (parsed.get('elements') != list(symbols) or parsed.get('charge') != cfg['charge']
                    or parsed.get('multiplicity') != cfg['multiplicity']):
                raise common.NeedsReview('Imported optimization mapping or state differs')
            return parsed
    completed = common.read_json(path.parent / 'completed.json')
    digest = common.sha256(path)
    if completed.get('complete') is not True or completed.get('exit_code') != 0 or completed.get('output_sha256') != digest:
        raise RuntimeError('Native Gaussian success receipt/hash mismatch: ' + str(path))
    for field in ['inputs', 'outputs']:
        if not isinstance(completed.get(field), dict) or not completed[field]:
            raise RuntimeError('Native Gaussian completion manifest is absent: ' + field)
        for name, expected in completed[field].items():
            if common.sha256(common.project_path(project, name)) != expected:
                raise RuntimeError('Native Gaussian source/result changed: ' + str(name))
    input_file = path.parent / 'input.gjf'
    if common.sha256(input_file) != completed.get('input_sha256'):
        raise RuntimeError('Native Gaussian input hash differs')
    parsed = gaussian_helpers.parse_gaussian(path, cclib_fallback=False)
    if not parsed['success'] or parsed['elements'] != list(symbols) or parsed.get('charge') != cfg['charge'] or parsed.get('multiplicity') != cfg['multiplicity']:
        raise RuntimeError('Native Gaussian state, mapping or termination failed: ' + str(path))
    from . import stages
    stage = {'opt_route': 'opt', 'sp_route': 'sp', 'property_route': 'property'}[route_key]
    tasks = common.read_json(common.project_path(project, 'stages/' + stage + '/tasks.json'))
    from .recovery import active_task
    tasks = [active_task(project, stage, t) if 'index' in t else t for t in tasks]
    matching = [t for t in tasks if common.project_path(project, t['workdir']) == path.parent]
    expected_route = requested_route or cfg['methods'][route_key]
    if route_key == 'property_route' and cfg.get('workflow') == 'ecd':
        from .profiles import property_methods
        if expected_route not in [row['route'] for row in property_methods(cfg)]:
            raise RuntimeError('Unregistered ECD response route')
    if len(matching) != 1 or matching[0]['inputs'] != completed['inputs'] or matching[0]['route'] != expected_route:
        raise RuntimeError('Native Gaussian frozen task differs: ' + str(path))
    qc = stages.gaussian_qc(parsed, common.read_json(Path(project) / 'structure.json'), cfg, matching[0], stage)
    if not qc['passed'] or completed.get('qc', {}).get('passed') is not True:
        raise RuntimeError('Native Gaussian no longer passes scientific QC: ' + str(path))
    return parsed


def property_branches(cfg, record, primary):
    """Account for every selected functional and every retained conformer."""
    from .profiles import property_methods
    methods = property_methods(cfg)
    groups = record.get('functional_results')
    if groups is None:
        if len(methods) != 1:
            raise RuntimeError('Multi-functional ECD property collection is missing its branches')
        return [(methods[0], primary)]
    if not isinstance(groups, list) or [g.get('id') for g in groups] != [m['id'] for m in methods]:
        raise RuntimeError('ECD functional collection differs from requested methods')
    result = []
    for method, group in zip(methods, groups):
        rows = group.get('conformers', [])
        ids = [row.get('id') for row in rows]
        if (group.get('complete') is not True or group.get('route') != method['route']
                or len(ids) != len(set(ids)) or set(ids) != set(primary)
                or any(row.get('functional_id', method['id']) != method['id']
                       or row.get('route', method['route']) != method['route'] for row in rows)):
            raise RuntimeError('Incomplete or mismatched ECD functional/conformer collection: ' + method['id'])
        result.append((method, {row['id']: row for row in rows}))
    if groups[0]['conformers'] != record['conformers']:
        raise RuntimeError('Primary ECD property collection differs from its functional branch')
    return result


def _ecd_native_curve(project, cfg, ecd, sources, raw_dir, tag, *, retained_only=False):
    _, width, bounds = _ecd_parameters({'ecd': ecd})
    listing = raw_dir / 'multiple.txt'
    output = raw_dir / 'multiwfn.stdout'
    curve = raw_dir / 'spectrum_curve.txt'
    if any('"' in str(log) or '\n' in str(log) or '\r' in str(log) for log, _ in sources):
        raise common.NeedsReview('Unsupported quote or newline in Multiwfn source path')
    listing_text = ''.join('"' + str(log) + '" ' + format(p, '.17g') + '\n' for log, p in sources)
    if listing.exists():
        if listing.read_text(encoding='utf-8') != listing_text:
            raise common.NeedsReview('Frozen Multiwfn source list or populations differ')
    elif retained_only:
        raise common.NeedsReview('Retained Multiwfn source list is missing')
    else:
        listing.write_text(listing_text, encoding='utf-8')
    if retained_only and not all(path.is_file() for path in (output, curve)):
        raise common.NeedsReview('Retained Multiwfn transcript or curve is missing')
    receipt = common.run_native(project, 'post', tag, [str(Path(cfg['workspace_root']) / 'bin/Multiwfn'), str(listing)],
                                raw_dir, stdin_bytes=multiwfn_input(ecd), stdout_path=output, timeout=300)
    validate_multiwfn_transcript(output.read_text(encoding='utf-8', errors='replace'), width, bounds, sources)
    return receipt, _curve(curve, bounds)


def render_ecd(project, cfg, ecd, method, native, ids, weights, provenance, raw_dir, result_dir, *,
               tag, retained_raw=None):
    """Render one frozen TD dataset; directories and identity belong to this attempt."""
    raw_dir = common.project_path(project, raw_dir); raw_dir.mkdir(parents=True, exist_ok=True)
    result_dir = common.project_path(project, result_dir); result_dir.mkdir(parents=True, exist_ok=True)
    ecd, width, bounds = _ecd_parameters({'ecd': ecd})
    if len(native) != len(ids) or len(ids) != len(weights) or len(set(ids)) != len(ids):
        raise RuntimeError('ECD geometry/weight/log identities are incomplete')
    if any(_number(p) < 0 for p in weights) or abs(math.fsum(weights) - 1) > 1e-12:
        raise RuntimeError('ECD populations are not normalized')
    match = re.search(r'NStates\s*=\s*(\d+)', method['route'], re.I)
    if not match:
        raise RuntimeError('Explicit TD NStates is required')
    transitions = []
    for i, (log, parsed) in zip(ids, native):
        states = parse_td(log.read_text(encoding='utf-8', errors='replace'), int(match.group(1)), final_start_line=parsed['final_job_start_line'])
        coverage = td_coverage(states, width, bounds)
        transitions.append({'id': i, 'functional_id': method['id'], 'functional_label': method['label'],
                            'states': states, 'coverage': coverage, 'log': str(log), 'log_sha256': common.sha256(log)})
    # Coverage is a diagnostic for omitted high-energy transitions, not a
    # prerequisite for broadening the accepted transitions at requested bounds.
    # Keep the numeric transition record unchanged for old immutable caches.
    from .ecd_recovery import coverage_summary
    coverage = coverage_summary([dict(method, conformers=transitions)], ecd)
    advisory = {'coverage': coverage, 'coverage_policy': 'advisory',
                'coverage_warning': coverage.get('warning'),
                'excited_state_convergence_verified': False}
    transition_record = {'functional_id': method['id'], 'route': method['route'],
                         'conformers': transitions, 'provenance': provenance}
    sources = [(log, p) for (log, _), p in zip(native, weights)]
    retained_curve = None
    if retained_raw is not None:
        retained_raw = common.project_path(project, retained_raw)
        try:
            previous = retained_raw/'transitions.json'
            if previous.exists() and common.read_json(previous) != transition_record:
                raise common.NeedsReview('Retained Multiwfn transitions or provenance differ')
            with common.reusable_native_only():
                retained_curve = _ecd_native_curve(project, cfg, ecd, sources, retained_raw, tag, retained_only=True)
        except (RuntimeError, OSError, ValueError, KeyError, TypeError):
            # Preserve rejected evidence and let the versioned attempt render.
            pass
        else:
            raw_dir = retained_raw
    trans_path = raw_dir / 'transitions.json'
    _write_same(trans_path, transition_record)
    # Commit the inexpensive scientific inputs separately from native rendering.
    # If SI/HTML generation failed later, this cache reuses the accepted curve.
    request = {'parameters': ecd, 'method': method, 'conformer_ids': ids,
               'populations': weights, 'provenance': provenance,
               'source_log_sha256': {str(log): common.sha256(log) for log, _ in native}}
    cache = raw_dir / 'rendered.json'
    if cache.exists():
        saved = common.read_json(cache)
        if saved.get('request') != request or saved.get('complete') is not True:
            raise common.NeedsReview('Retained ECD rendering belongs to different inputs or settings')
        record=saved.get('record',{})
        target=common.project_path(project,record.get('curve_csv','missing_curve'))
        expected_paths={str(output) for output in (raw_dir/'multiwfn.stdout',raw_dir/'spectrum_curve.txt',target,trans_path)}
        if (set(saved.get('output_sha256',{}))!=expected_paths
                or record.get('id')!=method['id'] or record.get('route')!=method['route']
                or record.get('representation')!=ecd['representation'] or record.get('fwhm_eV')!=width
                or record.get('range_nm')!=bounds or record.get('source_log_sha256')!=request['source_log_sha256']):
            raise common.NeedsReview('Retained ECD curve manifest is incomplete or mismatched')
        for name, digest in saved.get('output_sha256', {}).items():
            if common.sha256(common.project_path(project, name)) != digest:
                raise common.NeedsReview('Retained ECD rendering changed: ' + name)
        if (record.get('native_curve_sha256')!=common.sha256(raw_dir/'spectrum_curve.txt')
                or record.get('transitions_sha256')!=common.sha256(trans_path)):
            raise common.NeedsReview('Retained ECD curve or transition digest differs')
        for name,digest in record.get('native_receipt',{}).get('output_sha256',{}).items():
            if common.sha256(common.project_path(project,name))!=digest:
                raise common.NeedsReview('Retained Multiwfn native receipt output changed')
        validate_multiwfn_transcript((raw_dir/'multiwfn.stdout').read_text(encoding='utf-8',errors='replace'),
                                    width,bounds,sources)
        _curve(raw_dir/'spectrum_curve.txt',bounds)
        # Enrich an accepted pre-1.4.2 cache only in the returned metadata;
        # retained native files and their original completion receipt stay exact.
        return dict(record, **advisory), transitions
    if retained_curve is None:
        retained_curve = _ecd_native_curve(project, cfg, ecd, sources, raw_dir, tag)
    receipt, curve_rows = retained_curve
    output = raw_dir / 'multiwfn.stdout'
    curve = raw_dir / 'spectrum_curve.txt'
    target = result_dir / 'weighted_ecd.csv'
    from .reports import _csv
    _csv(target, [{'wavelength_nm': x, 'ecd_arb': y} for x, y in curve_rows], ['wavelength_nm', 'ecd_arb'])
    record = {'id': method['id'], 'label': method['label'], 'route': method['route'],
              'curve_csv': str(target), 'transitions': str(trans_path), 'transitions_sha256': common.sha256(trans_path),
              'representation': ecd['representation'], 'broadening': 'Gaussian', 'fwhm_eV': width, 'range_nm': bounds,
              'intensity_unit': 'Multiwfn delta molar absorption coefficient (arb.)',
              'coverage_margin_FWHM': ECD_COVERAGE_FWHM, 'spectrum_unshifted_unscaled': True,
              'native_receipt': receipt, 'native_curve': str(curve), 'native_curve_sha256': common.sha256(curve),
              'source_log_sha256': {str(log): common.sha256(log) for log, _ in native},
              **advisory}
    common.atomic_json(cache, {'complete': True, 'request': request, 'record': record,
        'output_sha256': {str(p):common.sha256(p) for p in (output,curve,target,trans_path)}})
    return record, transitions


def _thermo_sources(project):
    cfg = common.load_config(project)
    opt_path, _, opt = _complete(project, 'stages/opt/retained.json')
    sp_path, _, sp = _complete(project, 'stages/sp/result.json')
    if set(opt) != set(sp):
        raise RuntimeError('Optimized and SP conformer sets differ')
    return cfg, opt, sp, {'opt_retained_sha256': common.sha256(opt_path),
                         'sp_result_sha256': common.sha256(sp_path),
                         'config_sha256': common.sha256(Path(project) / 'config.json')}


def prepare(project, stage='thermo'):
    if stage != 'thermo':
        raise ValueError('post.prepare only supports thermo')
    project = Path(project)
    _, opt, sp, provenance = _thermo_sources(project)
    tasks = []
    for index, (conf_id, row) in enumerate(opt.items()):
        workdir = common.project_path(project, 'stages/thermo/' + conf_id)
        workdir.mkdir(parents=True, exist_ok=True)
        tasks.append({'index': index, 'tag': conf_id, 'id': conf_id, 'workdir': str(workdir),
                      'opt_log': row['opt_log'], 'sp_log': sp[conf_id]['log'],
                      'provenance': provenance})
    _write_same(project / 'stages/thermo/tasks.json', tasks)
    return tasks


def _same_thermal_settings(actual, expected):
    """Compare ordered Shermo directives, including any mass overrides."""
    def directives(text):
        commands = (line.partition('//')[0].strip() for line in text.splitlines())
        return [line for line in commands if line]
    return directives(actual) == directives(expected)


def _settings(cfg, version=SHERMO_VERSION):
    baseline = Path(__file__).parent / 'resources' / SHERMO_TEMPLATES[version]
    if not baseline.is_file():
        raise RuntimeError('Validated complete Shermo settings baseline is missing')
    text = baseline.read_text(encoding='utf-8')
    thermal = cfg['thermochemistry']
    values = {'T': thermal['T_K'], 'P': thermal['P_atm'],
              **{k: thermal[k] for k in ['sclZPE', 'sclheat', 'sclS', 'sclCV', 'ilowfreq']},
              'imode': 0, 'conc': 0, 'defmass': 3}
    for key, value in values.items():
        pattern = r'^\s*' + re.escape(key) + r'\s*=.*$'
        if len(re.findall(pattern, text, re.M)) != 1:
            raise RuntimeError('Shermo baseline has missing/duplicate setting: ' + key)
        text = re.sub(pattern, key + '= ' + str(value), text, flags=re.M)
    return text


def _recorded_settings_match(path, cfg, receipt):
    version = receipt.get('native_version')
    return (version in SHERMO_TEMPLATES
            and common.sha256(path) == receipt.get('settings_sha256')
            and _same_thermal_settings(path.read_text(encoding='utf-8'), _settings(cfg, version)))


def run_task(project, stage, index):
    if not isinstance(index, int) or isinstance(index, bool) or index < 0:
        raise ValueError('Thermo task index must be a nonnegative integer')
    with common.locked(project, 'worker_thermo_' + str(index)):
        return _run_task(project, stage, index)


def _run_task(project, stage, index):
    if stage != 'thermo':
        raise ValueError('post.run_task only supports thermo')
    project = Path(project)
    cfg, opt, sp, upstream = _thermo_sources(project)
    task = common.read_json(project / 'stages/thermo/tasks.json')[index]
    from .recovery import active_task
    task = active_task(project, stage, task)
    if task['index'] != index or task['provenance'] != upstream:
        raise RuntimeError('Thermo task input manifest changed')
    conf_id = task['id']; symbols = opt[conf_id]['symbols']
    if task['opt_log'] != opt[conf_id]['opt_log'] or task['sp_log'] != sp[conf_id]['log']:
        raise RuntimeError('Thermo task points to another conformer source')
    opt_log = common.project_path(project, task['opt_log']); sp_log = common.project_path(project, task['sp_log'])
    native_opt = _native_gaussian(project, opt_log, symbols, cfg, 'opt_route')
    native_sp = _native_gaussian(project, sp_log, symbols, cfg, 'sp_route')
    energy = _number(sp[conf_id]['energy_hartree'])
    if abs(energy - native_sp['final_scf_energy_hartree']) > 1e-12:
        raise RuntimeError('SP electronic energy differs from native Gaussian log')
    folder = common.project_path(project, task['workdir']); folder.mkdir(parents=True, exist_ok=True)
    provenance = dict(upstream, opt_log_sha256=common.sha256(opt_log), sp_log_sha256=common.sha256(sp_log))
    output = folder / 'shermo.stdout'; completed = folder / 'completed.json'
    if completed.exists():
        receipt = common.read_json(completed)
        if receipt.get('complete') is not True or receipt.get('provenance') != provenance or receipt.get('output_sha256') != common.sha256(output):
            raise RuntimeError('Existing thermochemistry receipt is stale or incomplete')
        if not _recorded_settings_match(folder / 'settings.ini', cfg, receipt):
            raise RuntimeError('Existing thermochemistry settings were modified')
        return receipt
    settings = folder / 'settings.ini'; text = _settings(cfg)
    if settings.exists() and not _same_thermal_settings(settings.read_text(encoding='utf-8'), text):
        raise RuntimeError('Existing thermochemistry settings differ')
    if not settings.exists():
        settings.write_text(text, encoding='utf-8')
    thermal = cfg['thermochemistry']
    argv = [str(Path(cfg['workspace_root']) / 'bin/Shermo'), str(opt_log),
            '-T', str(thermal['T_K']), '-P', str(thermal['P_atm'])]
    for key in ['sclZPE', 'sclheat', 'sclS', 'sclCV', 'ilowfreq']:
        argv += ['-' + key, str(thermal[key])]
    argv += ['-E', repr(energy)]
    receipt = common.run_native(project, 'thermo', conf_id, argv, folder,
                                stdout_path=output, timeout=120)
    parsed = parse_shermo(output.read_text(encoding='utf-8', errors='replace'), symbols, energy,
                          thermal, multiplicity=cfg['multiplicity'], expected_frequencies=native_opt['frequencies_cm1'],
                          expected_version=SHERMO_VERSION)
    result = dict(parsed, id=conf_id, complete=True, provenance=provenance,
                  opt_log=str(opt_log), sp_log=str(sp_log), stdout=str(output),
                  output_sha256=common.sha256(output), settings_sha256=common.sha256(settings),
                  exit_code=0, native_receipt=receipt)
    common.atomic_json(folder / 'parsed.json', result)
    common.atomic_json(completed, result)
    return result


def collect(project, stage='thermo'):
    if stage != 'thermo':
        raise ValueError('post.collect only supports thermo')
    project = Path(project)
    cfg, opt, sp, upstream = _thermo_sources(project)
    tasks = common.read_json(project / 'stages/thermo/tasks.json')
    if [task['index'] for task in tasks] != list(range(len(opt))) or {t['id'] for t in tasks} != set(opt):
        raise RuntimeError('Thermochemistry tasks do not account for all retained conformers')
    rows = []
    sources = {}
    for task in tasks:
        from .recovery import active_task
        task = active_task(project, stage, task)
        folder = common.project_path(project, task['workdir'])
        receipt_path = folder / 'completed.json'
        receipt = common.read_json(receipt_path)
        if receipt.get('complete') is not True or task['provenance'] != upstream or receipt.get('id') != task['id']:
            raise RuntimeError('Incomplete thermochemistry task')
        conf_id = task['id']
        expected = dict(upstream, opt_log_sha256=common.sha256(common.project_path(project, opt[conf_id]['opt_log'])),
                        sp_log_sha256=common.sha256(common.project_path(project, sp[conf_id]['log'])))
        if receipt.get('provenance') != expected:
            raise RuntimeError('Thermochemistry receipt references different conformer sources')
        if receipt['output_sha256'] != common.sha256(common.project_path(project, receipt['stdout'])):
            raise RuntimeError('Thermochemistry stdout changed after completion')
        rows.append(receipt)
        if not _recorded_settings_match(folder / 'settings.ini', cfg, receipt):
            raise RuntimeError('Thermochemistry settings changed after completion')
        sources[str(receipt_path)] = common.sha256(receipt_path)
    result = {'complete': True, 'conformers': rows, 'provenance': upstream, 'sources': sources}
    _write_same(project / 'stages/thermo/result.json', result)
    return result


def _ecd_parameters(cfg):
    ecd = cfg.get('ecd')
    if not isinstance(ecd, dict) or ecd.get('representation') not in ['length', 'velocity']:
        raise ValueError('Explicit ECD length/velocity representation is required')
    width = _number(ecd.get('fwhm_eV'))
    bounds = ecd.get('range_nm')
    if width <= 0 or not isinstance(bounds, list) or len(bounds) != 2:
        raise ValueError('Explicit positive ECD FWHM and wavelength range are required')
    lower, upper = map(_number, bounds)
    if not 0 < lower < upper:
        raise ValueError('ECD wavelength bounds must be positive and ascending')
    return ecd, width, [lower, upper]


def multiwfn_input(ecd):
    """Native menu protocol, with Gaussian broadening and explicit nm range."""
    cfg = {'ecd': ecd}
    ecd, width, bounds = _ecd_parameters(cfg)
    representation = 1 if ecd['representation'] == 'length' else 2
    # Native 2026.10.18 menu: 6/2=Gaussian; menu 3 requires a tick step too.
    # The tick step affects axis labeling only, not the spectral calculation.
    tick = (bounds[1] - bounds[0]) / 6
    return ('11\n4\n' + str(representation) + '\n6\n2\n3\n'
            + f'{bounds[0]:.12g},{bounds[1]:.12g},{tick:.12g}\n8\n{width:.12g}\n2\n-3\nq\n').encode('ascii')


def _curve(path, bounds):
    rows = []
    for line in Path(path).read_text(encoding='utf-8', errors='replace').splitlines():
        if not line.strip() or line.lstrip().startswith('#'):
            continue
        fields = line.split()
        if len(fields) != 2:
            raise ValueError('Unexpected Multiwfn ECD curve column count')
        rows.append([_number(v) for v in fields])
    if len(rows) < 2 or any(r[0] <= 0 for r in rows):
        raise ValueError('ECD curve is absent or has too few valid points')
    xs = [r[0] for r in rows]
    changes = [b - a for a, b in zip(xs, xs[1:])]
    if not (all(d > 0 for d in changes) or all(d < 0 for d in changes)):
        raise ValueError('ECD wavelength grid must be monotonic')
    tolerance = max(abs(d) for d in changes) * 1.1 + 1e-6
    if abs(min(xs) - bounds[0]) > tolerance or abs(max(xs) - bounds[1]) > tolerance:
        raise ValueError('Native ECD curve endpoints differ from requested wavelength range')
    return rows


def td_coverage(states, width_eV, bounds_nm):
    """Advisory two-FWHM margin; this is not proof of TD convergence."""
    width = _number(width_eV)
    boundary = 1239.8419843320026 / _number(bounds_nm[0])
    highest = max(_number(s['energy_eV']) for s in states)
    required = boundary + ECD_COVERAGE_FWHM * width
    return {'passed': highest >= required, 'highest_excitation_eV': highest,
            'shortwave_boundary_eV': boundary, 'required_highest_eV': required,
            'coverage_margin_FWHM': ECD_COVERAGE_FWHM}


def validate_multiwfn_transcript(transcript, width, bounds, expected_sources=None):
    # The native multiple.txt loader first announces plain-text input before it
    # reads the listed Gaussian files. This is an expected, validated note.
    # Gaussian fallback to another orientation is also a documented native note.
    # Remove only those precise phrases from the error scan; other failures stay
    # fatal, and the system/path/weight checks below still prove successful load.
    checked = transcript
    benign = [r'Unable\s+to\s+load\s+geometry\s+in\s+input\s+orientation']
    if expected_sources is not None:
        benign.append(r'Unable\s+to\s+recognize\s+information\s+from\s+this\s+file,\s*so\s+it\s+is\s+simply\s+treated\s+as\s+a\s+plain\s+text\s+file\s+and\s+no\s+information\s+is\s+loaded\s+temporarily')
    for phrase in benign:
        checked = re.sub(r'(?<=Note:)\s*' + phrase, ' known native fallback', checked, flags=re.I)
    if re.search(r'\b(?:error|unable|abnormal|invalid)\b', checked, re.I):
        raise RuntimeError('Native Multiwfn reported an input or execution error')
    widths = re.findall(r'FWHM\), current:\s*(' + NUMBER + r')\s*eV', transcript)
    functions = re.findall(r'Select broadening function, current:\s*(\w+)', transcript)
    if not widths or abs(_number(widths[-1]) - width) > 5.1e-6 or not functions or functions[-1].lower() != 'gaussian':
        raise RuntimeError('Native Multiwfn spectrum broadening does not match request')
    weighted_export = 'The curve data corresponding to weighted spectrum has been exported to spectrum_curve.txt' in transcript
    single_export = 'Curve data has been exported to spectrum_curve.txt' in transcript
    if weighted_export == single_export:
        raise RuntimeError('Native Multiwfn ECD curve export confirmation is missing or conflicting')
    ranges = re.findall(r'Set lower and upper limit of X-axis, current:\s*(' + NUMBER + r')\s+to\s+(' + NUMBER + ')', transcript)
    if not ranges or any(abs(_number(value) - bound) > 5.1e-6 for value,bound in zip(ranges[-1],bounds)):
        raise RuntimeError('Native Multiwfn wavelength bounds do not match request')
    if expected_sources is not None:
        counts = re.findall(r'There are\s+(\d+)\s+systems', transcript)
        if not counts or not expected_sources or int(counts[-1]) != len(expected_sources):
            raise RuntimeError('Native Multiwfn system count differs from the requested conformers')
        weight_lines = re.findall(r'^[ \t]*Loading[ \t]+(.+?)[ \t]+Weight:[ \t]*([^\r\n]*)', transcript, re.M)
        legend_lines = re.findall(r'^[ \t]*Loading[ \t]+(.+?)[ \t]+Legend:[ \t]*([^\r\n]*)', transcript, re.M)
        if len(expected_sources) == 1:
            source, weight = expected_sources[0]
            if abs(_number(weight) - 1.0) > 5.1e-5:
                raise RuntimeError('A single ECD conformer must have unit population')
            if single_export:
                if weight_lines or len(legend_lines) != 1:
                    raise RuntimeError('Native Multiwfn single-system load evidence is missing or conflicting')
                observed, legend = legend_lines[0]
                percentage = re.fullmatch(r'1\s*\(\s*(' + NUMBER + r')\s*%\s*\)', legend.strip())
                if (observed.strip().strip('"') != str(source) or percentage is None
                        or abs(_number(percentage[1]) - 100.0) > 5.1e-3):
                    raise RuntimeError('Native Multiwfn loaded a different conformer path or percentage')
                return
        if not weighted_export or legend_lines or len(weight_lines) != len(expected_sources):
            raise RuntimeError('Native Multiwfn weighted load evidence is missing or conflicting')
        for (observed, observed_weight), (source, weight) in zip(weight_lines, expected_sources):
            if (observed.strip().strip('"') != str(source)
                    or re.fullmatch(NUMBER, observed_weight.strip()) is None
                    or abs(_number(observed_weight) - _number(weight)) > 5.1e-5):
                raise RuntimeError('Native Multiwfn loaded a different conformer path or weight')


def aggregate(project, *, rendering_override=None, attempt_id=None, output_dir=None, computation_only=False,
              rendering_caches=None, reuse_original_native=False):
    project = Path(project)
    cfg, opt, sp, provenance = _thermo_sources(project)
    original_cfg = cfg
    if rendering_override is not None:
        if cfg['workflow'] != 'ecd':
            raise common.WorkflowError('Rendering overrides apply only to ECD')
        _ecd_parameters({'ecd': rendering_override})
        cfg = deepcopy(cfg); cfg['ecd'] = deepcopy(rendering_override)
    if attempt_id is not None and not re.fullmatch(r'[A-Za-z0-9_-]{1,100}',str(attempt_id)):
        raise common.WorkflowError('Invalid ECD rendering attempt identifier')
    property_path, property_record, properties = _complete(project, 'stages/property/result.json')
    thermo_path, _, thermal = _complete(project, 'stages/thermo/result.json')
    if set(opt) != set(properties) or set(opt) != set(thermal):
        raise RuntimeError('Conformer identities differ between properties, energies and thermochemistry')
    ids = list(opt)
    for conf_id in ids:
        opt_log = common.project_path(project, opt[conf_id]['opt_log'])
        sp_log = common.project_path(project, sp[conf_id]['log'])
        if thermal[conf_id]['provenance'] != dict(provenance, opt_log_sha256=common.sha256(opt_log), sp_log_sha256=common.sha256(sp_log)):
            raise RuntimeError('Thermochemistry provenance is stale')
        shermo_stdout = common.project_path(project, thermal[conf_id]['stdout'])
        if common.sha256(shermo_stdout) != thermal[conf_id]['output_sha256']:
            raise RuntimeError('Native Shermo output hash differs')
        settings = shermo_stdout.parent / 'settings.ini'
        if not _recorded_settings_match(settings, cfg, thermal[conf_id]):
            raise RuntimeError('Native Shermo settings differ from frozen method profile')
        parsed_opt = _native_gaussian(project, opt_log, opt[conf_id]['symbols'], cfg, 'opt_route')
        parsed_sp = _native_gaussian(project, sp_log, opt[conf_id]['symbols'], cfg, 'sp_route')
        native_thermal = parse_shermo(shermo_stdout.read_text(encoding='utf-8', errors='replace'),
            opt[conf_id]['symbols'], parsed_sp['final_scf_energy_hartree'], cfg['thermochemistry'],
            multiplicity=cfg['multiplicity'], expected_frequencies=parsed_opt['frequencies_cm1'],
            expected_version=thermal[conf_id]['native_version'])
        if abs(native_thermal['G_total_hartree'] - _number(thermal[conf_id]['G_total_hartree'])) > 1e-12:
            raise RuntimeError('Recorded Gibbs energy differs from native Shermo output')
    relative, weights = boltzmann([thermal[i]['G_total_hartree'] for i in ids], cfg['thermochemistry']['T_K'])
    result_dir = common.project_path(project, output_dir or 'results'); result_dir.mkdir(parents=True, exist_ok=True)
    raw_dir = common.project_path(project, 'stages/post' + ('/ecd_renders/'+attempt_id if attempt_id else '')); raw_dir.mkdir(parents=True, exist_ok=True)
    provenance.update(property_result_sha256=common.sha256(property_path), thermo_result_sha256=common.sha256(thermo_path))
    populations = [{'id': i, 'G_total_hartree': thermal[i]['G_total_hartree'],
                    'relative_G_kcal_mol': dg, 'population': p} for i, dg, p in zip(ids, relative, weights)]
    common.atomic_json(raw_dir / 'populations.json', populations)
    structure = common.read_json(project / 'structure.json')
    symbols = [a['element'] for a in sorted(structure['atoms'], key=lambda a: a['original_id'])]
    if cfg['workflow'] == 'nmr':
        native = []
        for i in ids:
            row = properties[i]; log = common.project_path(project, row['log'])
            if row.get('log_sha256') != common.sha256(log):
                raise RuntimeError('Property result log hash differs')
            parsed = _native_gaussian(project, log, symbols, cfg, 'property_route')
            native.append((log, parsed))
        matrix = []
        for i, (log, parsed) in zip(ids, native):
            if not parsed.get('nmr_usable_as_completed_result'):
                raise RuntimeError('Incomplete native GIAO shielding table: ' + i)
            matrix.append(parsed['nmr_isotropic_rows'])
        values = weighted_shieldings(structure, matrix, weights)
        common.atomic_json(raw_dir / 'raw_shieldings.json', dict(conformer_ids=ids, atom_ids=list(range(1, len(symbols) + 1)),
                           symbols=symbols, **{k:v for k,v in values.items() if k != 'rows'}))
        target = result_dir / 'weighted_shieldings.csv'
        from .reports import _csv
        _csv(target, values['rows'], ['atom_ids', 'nucleus', 'weighted_sigma_ppm', 'equivalence', 'parent_atom_id'])
        result = {'complete': True, 'workflow': 'nmr', 'deliverables': [str(target)],
                  'raw_requested_nucleus_count': values['raw_requested_nucleus_count'],
                  'reported_signal_count': len(values['rows']), 'unit': 'ppm',
                  'quantity': 'Boltzmann-weighted isotropic shielding, with explicitly grouped equivalent methyl protons',
                  'shielding_reference_used': False, 'chemical_shifts_computed': False}
    elif cfg['workflow'] == 'ecd':
        branches = property_branches(cfg, property_record, properties)
        # Validate every branch before starting any rendering. No failed
        # conformer may be dropped and its remaining weights renormalized.
        validated = []
        for method, rows in branches:
            native = []
            for i in ids:
                row = rows[i]; log = common.project_path(project, row['log'])
                if row.get('log_sha256') != common.sha256(log):
                    raise RuntimeError('Property result log hash differs: ' + method['id'] + '/' + i)
                parsed = _native_gaussian(project, log, symbols, cfg, 'property_route', requested_route=method['route'])
                native.append((log, parsed))
            validated.append((method, native))
        from . import ecd_recovery
        computation = ecd_recovery.export_computation(project, original_cfg, structure, opt, sp, thermal,
                                                      validated, populations, provenance)
        if computation_only:
            return computation
        coverage = ecd_recovery.coverage_summary(computation['datasets'], cfg['ecd'])
        functional_results = []; transitions = []; deliverables = []
        for method, native in validated:
            single = len(validated) == 1
            folder = raw_dir if single else raw_dir / method['id']
            retained_raw = None
            if rendering_caches and method['id'] in rendering_caches:
                folder = common.project_path(project,rendering_caches[method['id']])
                if not (folder/'rendered.json').is_file():
                    raise common.NeedsReview('Requested reusable ECD curve cache is absent')
            elif reuse_original_native and attempt_id and cfg['ecd'] == original_cfg['ecd']:
                original_raw = project/'stages/post'
                candidate = original_raw if single else original_raw/method['id']
                if not (candidate/'rendered.json').exists():
                    retained_raw = candidate
            destination = result_dir if single else result_dir / 'ecd' / method['id']
            record, rows = render_ecd(project, cfg, cfg['ecd'], method, native, ids, weights, provenance,
                                      folder, destination, tag='ecd' if single else 'ecd_' + method['id'],
                                      retained_raw=retained_raw)
            functional_results.append(record); transitions.extend(rows)
            deliverables.extend([record['curve_csv'], record['transitions']])
        primary = functional_results[0]
        target = result_dir / 'weighted_ecd.csv'
        if Path(primary['curve_csv']) != target:
            from .publication import immutable_bytes
            immutable_bytes(target,Path(primary['curve_csv']).read_bytes())
            deliverables.append(str(target))
        result = {'complete': True, 'workflow': 'ecd', 'deliverables': [str(target)],
                  'functional_results': functional_results, 'primary_functional_id': primary['id'],
                  'coverage': coverage, 'coverage_policy': 'advisory',
                  'coverage_warning': coverage.get('warning'),
                  'excited_state_convergence_verified': False,
                  **{key: primary[key] for key in ['representation', 'broadening', 'fwhm_eV', 'range_nm',
                     'intensity_unit', 'coverage_margin_FWHM', 'spectrum_unshifted_unscaled',
                     'native_receipt', 'native_curve', 'native_curve_sha256']}}
        result['deliverables'] = list(dict.fromkeys([str(target), *deliverables]))
    else:
        raise RuntimeError('Unsupported workflow')
    result.update(provenance=provenance, populations=populations, population_sum=math.fsum(weights))
    if cfg['workflow'] == 'ecd':
        result['rendering_parameters'] = deepcopy(cfg['ecd'])
        result['original_rendering_parameters'] = deepcopy(original_cfg['ecd'])
        result['rendering_attempt_id'] = attempt_id
        result['computation_manifest'] = str(project/'results/computation/completed.json')
    from . import reports
    result['deliverables'].extend(reports.generate(project, cfg, structure, result, opt, sp, thermal,
        raw_values=values if cfg['workflow']=='nmr' else None,
        property_rows=transitions if cfg['workflow']=='ecd' else None,output_dir=result_dir))
    result['deliverable_sha256'] = {str(path): common.sha256(path) for path in result['deliverables']}
    common.atomic_json(result_dir / 'result.json', result)
    common.event(project, {'type': 'scientific_aggregation_complete', 'workflow': cfg['workflow'], 'deliverables': result['deliverables']})
    return result
