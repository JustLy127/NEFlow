"""Versioned ECD rendering from completed, checksum-validated quantum results.

No entry point here submits work or recomputes geometries, energies or TDDFT.
Each native Multiwfn request receives a fresh directory and audit identity.
"""
from copy import deepcopy
from datetime import datetime, timezone
from pathlib import Path
import math
import uuid

from . import common, engine, post, profiles


def _completed(project):
    project, cfg, state = engine._load(project)
    if state.get('status') != 'COMPLETE' or cfg['workflow'] != 'ecd':
        raise common.NeedsReview('ECD replot requires a completed ECD project with intact result files')
    return project, cfg, state['result'], common.sha256(project / 'results/result.json')


def _datasets(cfg, result, project):
    methods = profiles.property_methods(cfg)
    rows = result.get('functional_results')
    if rows is None:
        if len(methods) != 1:
            raise common.NeedsReview('Completed result is missing functional datasets')
        rows = [dict(methods[0], curve_csv=str(project / 'results/weighted_ecd.csv'),
                     transitions=str(project / 'stages/post/transitions.json'),
                     **{k: result[k] for k in ('representation', 'fwhm_eV', 'range_nm')})]
    if [r.get('id') for r in rows] != [m['id'] for m in methods]:
        raise common.NeedsReview('Completed functional datasets differ from configured methods')
    return [dict(row, route=method['route'], label=method['label']) for row, method in zip(rows, methods)]


def _index(project, result_sha):
    path = common.project_path(project, 'results/replots/index.json')
    if not path.exists():
        return {'schema_version': 1, 'source_result_sha256': result_sha, 'attempts': []}
    value = common.read_json(path)
    if value.get('schema_version') != 1 or value.get('source_result_sha256') != result_sha:
        raise common.NeedsReview('Replot index refers to another completed result')
    if not isinstance(value.get('attempts'), list):
        raise common.NeedsReview('Invalid replot index')
    seen = set()
    for row in value['attempts']:
        if row.get('id') in seen:
            raise common.NeedsReview('Duplicate replot attempt identifier')
        seen.add(row.get('id'))
        path = common.project_path(project, row['manifest'])
        if common.sha256(path) != row.get('manifest_sha256'):
            raise common.NeedsReview('Retained replot manifest changed')
        manifest = common.read_json(path)
        if manifest.get('complete') is not True or manifest.get('source_result_sha256') != result_sha:
            raise common.NeedsReview('Incomplete or unrelated replot in success index')
        for name, expected in manifest.get('deliverable_sha256', {}).items():
            if common.sha256(common.project_path(project, name)) != expected:
                raise common.NeedsReview('Retained replot output changed: ' + name)
    return value


def available_datasets(project):
    """Return method labels and the last successful rendering parameters."""
    project, cfg, result, digest = _completed(project)
    rows = _datasets(cfg, result, project)
    index = _index(project, digest)
    for row in rows:
        row['parameters'] = {key: deepcopy(row[key]) for key in ('representation', 'fwhm_eV', 'range_nm')}
        for attempt in index['attempts']:
            if attempt['functional_id'] == row['id']:
                manifest = common.read_json(common.project_path(project, attempt['manifest']))
                row['parameters'] = deepcopy(manifest['parameters'])
    return rows


def _select(rows, functional):
    if functional is None:
        return rows[0]
    token = str(functional).strip().casefold()
    option = next((x for x in profiles.ecd_functional_options()
                   if token in {str(x['id']), x['key'].casefold(), x['slug'], x['label'].casefold()}), None)
    matches = [row for row in rows if token in {row['id'].casefold(), row['label'].casefold()}
               or (option is not None and row['id'] == option['slug'])]
    if len(matches) != 1:
        raise common.WorkflowError('Select a functional that was actually calculated for this project')
    return matches[0]


def current_parameters(project, functional=None):
    return deepcopy(_select(available_datasets(project), functional)['parameters'])


def _validated_sources(project, cfg, result, method, *, source_manifest=None):
    """Reparse the accepted same-conformer sources; this launches no programs."""
    _, opt, sp, provenance = post._thermo_sources(project)
    prop_path, record, primary = post._complete(project, 'stages/property/result.json')
    thermo_path, _, thermal = post._complete(project, 'stages/thermo/result.json')
    provenance.update(property_result_sha256=common.sha256(prop_path), thermo_result_sha256=common.sha256(thermo_path))
    if provenance != result.get('provenance'):
        raise common.NeedsReview('Completed ECD source provenance changed')
    branches = post.property_branches(cfg, record, primary)
    row = next((rows for selected, rows in branches if selected['id'] == method['id']), None)
    ids = list(opt)
    if row is None or set(row) != set(opt) or set(thermal) != set(opt):
        raise common.NeedsReview('Retained ECD conformer sets differ')
    native = []; symbols = [a['element'] for a in sorted(common.read_json(project / 'structure.json')['atoms'], key=lambda a: a['original_id'])]
    source_manifest = common.project_path(project, source_manifest or project / 'results/result.json')
    source_hashes = {str(project / 'config.json'): common.sha256(project / 'config.json'),
                     str(source_manifest): common.sha256(source_manifest),
                     str(prop_path): common.sha256(prop_path), str(thermo_path): common.sha256(thermo_path)}
    for identifier in ids:
        o = common.project_path(project, opt[identifier]['opt_log']); s = common.project_path(project, sp[identifier]['log'])
        th = thermal[identifier]; out = common.project_path(project, th['stdout'])
        expected = {k: provenance[k] for k in ('opt_retained_sha256', 'sp_result_sha256', 'config_sha256')}
        expected.update(opt_log_sha256=common.sha256(o), sp_log_sha256=common.sha256(s))
        if th.get('provenance') != expected or common.sha256(out) != th.get('output_sha256'):
            raise common.NeedsReview('Thermochemistry source changed')
        settings = out.parent / 'settings.ini'
        if not post._recorded_settings_match(settings, cfg, th):
            raise common.NeedsReview('Thermochemistry settings changed')
        parsed_opt = post._native_gaussian(project, o, symbols, cfg, 'opt_route')
        parsed_sp = post._native_gaussian(project, s, symbols, cfg, 'sp_route')
        native_thermal = post.parse_shermo(out.read_text(encoding='utf-8', errors='replace'), symbols,
            parsed_sp['final_scf_energy_hartree'], cfg['thermochemistry'], multiplicity=cfg['multiplicity'],
            expected_frequencies=parsed_opt['frequencies_cm1'], expected_version=th['native_version'])
        if abs(native_thermal['G_total_hartree'] - post._number(th['G_total_hartree'])) > 1e-12:
            raise common.NeedsReview('Thermochemistry value changed')
        log = common.project_path(project, row[identifier]['log'])
        if common.sha256(log) != row[identifier].get('log_sha256'):
            raise common.NeedsReview('Original TDDFT log changed')
        parsed = post._native_gaussian(project, log, symbols, cfg, 'property_route', requested_route=method['route'])
        native.append((log, parsed))
        for source in (o, s, out, settings, log):
            source_hashes[str(source)] = common.sha256(source)
    relative, weights = post.boltzmann([thermal[i]['G_total_hartree'] for i in ids], cfg['thermochemistry']['T_K'])
    population_rows = result.get('populations', [])
    if ([x.get('id') for x in population_rows] != ids
            or any(abs(post._number(row['population']) - p) > 1e-12
                   or abs(post._number(row['G_total_hartree']) - post._number(thermal[i]['G_total_hartree'])) > 1e-12
                   for row, i, p in zip(population_rows, ids, weights))
            or abs(math.fsum(weights) - 1) > 1e-12):
        raise common.NeedsReview('Completed ECD populations differ from accepted Gibbs energies')
    return native, ids, weights, provenance, source_hashes


def replot(project, functional=None, fwhm=None, range_nm=None):
    project = Path(project).resolve()
    with common.locked(project, 'ecd_replot'):
        project, cfg, result, result_sha = _completed(project)
        selected = _select(available_datasets(project), functional)
        ecd = deepcopy(selected['parameters'])
        if fwhm is not None:
            ecd['fwhm_eV'] = fwhm
        if range_nm is not None:
            ecd['range_nm'] = list(range_nm)
        post._ecd_parameters({'ecd': ecd})
        native, ids, weights, provenance, sources = _validated_sources(project, cfg, result, selected)
        identifier = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ_') + uuid.uuid4().hex[:12]
        folder = common.project_path(project, 'results/replots/' + identifier)
        folder.mkdir(parents=True, exist_ok=False)
        request = {'schema_version': 1, 'id': identifier, 'functional_id': selected['id'],
                   'source_result_sha256': result_sha, 'parameters': ecd, 'sources': sources,
                   'conformer_ids': ids, 'populations': weights, 'quantum_jobs_submitted': 0}
        common.atomic_json(folder / 'request.json', request)
        common.event(project, {'type': 'ecd_replot_started', 'id': identifier, 'request_sha256': common.sha256(folder / 'request.json')})
        try:
            rendered, _ = post.render_ecd(project, cfg, ecd, selected, native, ids, weights, provenance,
                                          folder / 'native', folder, tag='replot_' + identifier)
            from . import reports
            figure = folder / 'weighted_ecd.svg'
            reports.ecd_figure(Path(rendered['curve_csv']), figure, selected['label'])
            from .publication import immutable_text
            explanation = folder / 'ECD_plotting_notes.txt'
            immutable_text(explanation, 'ECD postprocessing results\n\n' + reports.ecd_coverage_text(rendered)
                           + 'This rendering uses validated calculation data. The original results and previous spectra remain available.\n',
                           encoding='utf-8-sig')
            for name, expected in sources.items():
                if common.sha256(common.project_path(project, name)) != expected:
                    raise common.NeedsReview('ECD replot source changed during rendering')
            deliverables = [rendered['curve_csv'], str(figure), str(explanation), rendered['transitions'], rendered['native_curve']]
            manifest = dict(request, complete=True, functional_label=selected['label'], route=selected['route'],
                            rendering=rendered, deliverables=deliverables,
                            deliverable_sha256={name: common.sha256(name) for name in deliverables},
                            reused_original_si={name: digest for name, digest in result.get('deliverable_sha256', {}).items()
                                                if str(name).endswith('.docx')})
            path = folder / 'completed.json'; common.atomic_json(path, manifest)
            index = _index(project, result_sha)
            index['attempts'].append({'id': identifier, 'functional_id': selected['id'], 'manifest': str(path),
                                      'manifest_sha256': common.sha256(path)})
            common.atomic_json(project / 'results/replots/index.json', index)
            common.event(project, {'type': 'ecd_replot_complete', 'id': identifier, 'manifest': str(path),
                                   'manifest_sha256': common.sha256(path), 'quantum_jobs_submitted': 0})
            return manifest
        except Exception as exc:
            common.atomic_json(folder / 'failed.json', dict(request, complete=False, error=type(exc).__name__ + ': ' + str(exc)))
            common.event(project, {'type': 'ecd_replot_failed', 'id': identifier, 'error': str(exc), 'quantum_jobs_submitted': 0})
            raise
