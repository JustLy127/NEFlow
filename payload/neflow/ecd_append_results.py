"""Validate reused ensembles and publish independent TD-only ECD additions."""
from copy import deepcopy
from datetime import datetime, timezone
from pathlib import Path
import math
import uuid

from . import common, engine, post, profiles, replot as original_replot


def _check_hashes(project, hashes):
    for name, digest in hashes.items():
        path = common.project_path(project, name)
        if not path.is_file() or common.sha256(path) != digest:
            raise common.NeedsReview('ECD source changed: ' + str(path))


def validated_parent(project):
    """Revalidate original native results and populations without launching work."""
    project, cfg, state = engine._load(project)
    if cfg.get('workflow') != 'ecd' or state.get('status') != 'COMPLETE':
        raise common.NeedsReview('Append ECD requires an intact completed ECD project')
    result = state['result']
    source = project / 'results/result.json'
    hashes = {str(source): common.sha256(source), **result['deliverable_sha256']}
    # Every original functional is accounted for. Validation includes native
    # opt/SP receipts, method/geometry checks, Shermo and population recomputation.
    for method in profiles.property_methods(cfg):
        _, ids, weights, provenance, sources = original_replot._validated_sources(
            project, cfg, result, method, source_manifest=source)
        hashes.update(sources)
    _, opt, sp, _ = post._thermo_sources(project)
    _, _, thermal = post._complete(project, 'stages/thermo/result.json')
    structure = common.read_json(project / 'structure.json')
    if ids != list(opt) or set(thermal) != set(ids):
        raise common.NeedsReview('Reused ensemble identities differ')
    # Pin the QC/dedup/manual evidence as well as the numeric source files.
    for relative in ('config.json', 'structure.json', 'state.json',
                     'stages/opt/retained.json', 'stages/opt/result.json',
                     'stages/opt/duplicate_review.json', 'stages/sp/result.json',
                     'stages/property/result.json', 'stages/thermo/result.json',
                     'audit/frozen_inputs.json', 'audit/recovery/active_tasks.json'):
        path = common.project_path(project, relative)
        if path.is_file():
            hashes[str(path)] = common.sha256(path)
            if path.suffix == '.json':
                data = common.read_json(path)
                if isinstance(data, dict):
                    hashes.update(data.get('sources', {}))
    for group in (opt, sp):
        for row in group.values():
            log = common.project_path(project, row.get('opt_log') or row['log'])
            completion = log.parent / 'completed.json'
            if completion.is_file():
                hashes[str(completion)] = common.sha256(completion)
                record = common.read_json(completion)
                hashes.update(record.get('inputs', {})); hashes.update(record.get('outputs', {}))
    _check_hashes(project, hashes)
    # Preserve the already published populations exactly, after numerical checks.
    populations = deepcopy(result['populations'])
    relative, recalculated = post.boltzmann([thermal[cid]['G_total_hartree'] for cid in ids],
                                          cfg['thermochemistry']['T_K'])
    if ([row['id'] for row in populations] != ids or
            any(abs(post._number(row['population']) - weight) > 1e-12
                or abs(post._number(row['relative_G_kcal_mol']) - dg) > 1e-9
                for row, weight, dg in zip(populations, recalculated, relative))):
        raise common.NeedsReview('Published ensemble populations differ')
    return {'cfg': cfg, 'structure': structure, 'opt': opt, 'sp': sp,
            'thermal': thermal, 'populations': populations, 'conformer_ids': ids,
            'source_hashes': hashes, 'source_result_sha256': common.sha256(source)}


def snapshot(parent):
    return {key: deepcopy(parent[key]) for key in
            ('source_hashes', 'source_result_sha256', 'conformer_ids', 'populations')}


def validate_snapshot(project, saved):
    _check_hashes(project, saved['source_hashes'])
    parent = validated_parent(project)
    if snapshot(parent) != saved:
        raise common.NeedsReview('Reused ensemble differs from the frozen ECD addition request')
    return parent


def _validated_td(project, request, tasks, native):
    from . import ecd_append
    ids = request['conformer_ids']
    if [t.get('conformer_id') for t in tasks] != ids or len(native) != len(ids):
        raise common.NeedsReview('Appended TD set does not cover every retained conformer')
    accepted = []
    hashes = {}
    for identifier, task, value in zip(ids, tasks, native):
        checked = ecd_append.validate_td(project, request, task)
        if checked is None or value is None or checked != value:
            raise common.NeedsReview('Unaccepted or changed TD result: ' + identifier)
        log, parsed = checked
        if task['route'] != request['method']['route']:
            raise common.NeedsReview('Appended functional route changed')
        accepted.append((log, parsed))
        receipt = log.parent / 'completed.json'
        hashes[str(receipt)] = common.sha256(receipt)
        data = common.read_json(receipt)
        for key in ('inputs', 'outputs'):
            hashes.update(data[key])
        hashes[str(log)] = common.sha256(log)
    _check_hashes(project, hashes)
    return accepted, hashes


def _publish(project, request, tasks, native, *, output_dir, raw_dir, tag, ecd,
             job_id=None, replot_source=None):
    parent = validate_snapshot(project, request['parent_snapshot'])
    accepted, td_hashes = _validated_td(project, request, tasks, native)
    cfg = deepcopy(request['cfg']); cfg['ecd'] = deepcopy(ecd)
    post._ecd_parameters(cfg)
    # The inherited scientific stages are fixed; only the TD route/rendering
    # is permitted to differ in the derived report configuration.
    for key in ('opt_route', 'sp_route'):
        if cfg['methods'][key] != parent['cfg']['methods'][key]:
            raise common.NeedsReview('Appended request changed an upstream method')
    for key in ('thermochemistry', 'charge', 'multiplicity', 'solvent'):
        if cfg[key] != parent['cfg'][key]:
            raise common.NeedsReview('Appended request changed reused conditions')
    if profiles.property_methods(cfg) != [request['method']]:
        raise common.NeedsReview('Appended functional profile differs')
    result_dir = common.project_path(project, output_dir)
    raw_dir = common.project_path(project, raw_dir)
    ids = request['conformer_ids']; populations = deepcopy(parent['populations'])
    weights = [row['population'] for row in populations]
    reqpath = common.project_path(project, 'ecd_additions/' + request['id'] + '/request.json')
    if job_id is None:
        state_path = reqpath.parent / 'state.json'
        if state_path.is_file():
            jobs = common.read_json(state_path).get('batches', [])
            job_id = ';'.join(str(row['job_id']) for row in jobs if row.get('job_id'))
    provenance = {'parent_result_sha256': parent['source_result_sha256'],
                  'append_request_sha256': common.sha256(reqpath),
                  'reused_source_sha256': parent['source_hashes'], 'td_source_sha256': td_hashes}
    record, rows = post.render_ecd(project, cfg, ecd, request['method'], accepted, ids, weights,
                                  provenance, raw_dir, result_dir, tag=tag)
    # Put all small deliverables inside this result directory so downloading
    # it alone includes transitions and the complete report.
    from .publication import immutable_bytes
    transition_file = result_dir / 'transitions.json'
    immutable_bytes(transition_file, Path(record['transitions']).read_bytes())
    record = dict(record, transitions=str(transition_file), transitions_sha256=common.sha256(transition_file))
    result = {'complete': True, 'workflow': 'ecd', 'output_dir': str(result_dir),
              'deliverables': [record['curve_csv'], str(transition_file)],
              'functional_results': [record], 'primary_functional_id': record['id'],
              'coverage': record['coverage'], 'coverage_policy': 'advisory',
              'coverage_warning': record.get('coverage_warning'),
              'excited_state_convergence_verified': False,
              **{key: record[key] for key in ('representation', 'broadening', 'fwhm_eV', 'range_nm',
                  'intensity_unit', 'coverage_margin_FWHM', 'spectrum_unshifted_unscaled',
                  'native_receipt', 'native_curve', 'native_curve_sha256')},
              'provenance': provenance, 'populations': populations, 'population_sum': math.fsum(weights),
              'rendering_parameters': deepcopy(ecd), 'original_rendering_parameters': deepcopy(request['cfg']['ecd']),
              'ecd_append': {'attempt': request['id'], 'functional_id': request['method']['id'],
                  'functional_label': request['method']['label'], 'request': str(reqpath),
                  'reused_stages': ['search', 'opt', 'sp', 'thermo'],
                  'new_stage': 'TDDFT', 'job_id': job_id, 'conformer_ids': ids,
                  'original_result': str(project / 'results/result.json'),
                  'original_result_sha256': parent['source_result_sha256'],
                  'reused_populations_exactly': True, 'replot_source': replot_source}}
    from . import reports
    result['deliverables'].extend(reports.generate(project, cfg, parent['structure'], result,
        parent['opt'], parent['sp'], parent['thermal'], property_rows=rows, output_dir=result_dir))
    # Inputs must still agree after rendering/report generation.
    _check_hashes(project, parent['source_hashes']); _check_hashes(project, td_hashes)
    result['deliverables'] = list(dict.fromkeys(result['deliverables']))
    result['deliverable_sha256'] = {name: common.sha256(name) for name in result['deliverables']}
    post._write_same(result_dir / 'result.json', result)
    return result


def finish(project, request, tasks, native, *, job_id=None):
    project = Path(project).resolve()
    return _publish(project, request, tasks, native, output_dir=request['output_dir'],
                    raw_dir=request['raw_dir'], tag=request['id'] + '_ecd',
                    ecd=request['cfg']['ecd'], job_id=job_id)


def _completed_addition(project, attempt):
    from . import ecd_append
    _, request, state, tasks = ecd_append._read(project, attempt)
    if state.get('status') != 'COMPLETE':
        raise common.NeedsReview('Replot requires a completed ECD addition')
    result = ecd_append._check_final(project, request, state)
    source = common.project_path(project, request['output_dir']) / 'result.json'
    return request, state, tasks, result, source


def _replot_index(project, request, source):
    path = common.project_path(project, request['output_dir']) / 'replots/index.json'
    digest = common.sha256(source)
    if not path.exists():
        return {'source_result_sha256': digest, 'attempts': []}
    data = common.read_json(path)
    if data.get('source_result_sha256') != digest or not isinstance(data.get('attempts'), list):
        raise common.NeedsReview('Appended replot index differs from its source')
    for row in data['attempts']:
        target = common.project_path(project, row['manifest'])
        if common.sha256(target) != row['manifest_sha256']:
            raise common.NeedsReview('Appended replot manifest changed')
        result = common.read_json(target)
        if result.get('complete') is not True or result.get('ecd_append', {}).get('attempt') != request['id']:
            raise common.NeedsReview('Unrelated appended replot result')
        _check_hashes(project, result['deliverable_sha256'])
        for row in result.get('functional_results', []):
            _check_hashes(project, {row['native_curve']: row['native_curve_sha256'],
                                   row['transitions']: row['transitions_sha256']})
            _check_hashes(project, row.get('native_receipt', {}).get('output_sha256', {}))
    return data


def current_parameters(project, attempt):
    project = Path(project).resolve()
    request, _, _, result, source = _completed_addition(project, attempt)
    index = _replot_index(project, request, source)
    if index['attempts']:
        result = common.read_json(common.project_path(project, index['attempts'][-1]['manifest']))
    return deepcopy(result['rendering_parameters'])


def replot(project, attempt, *, fwhm=None, range_nm=None):
    project = Path(project).resolve()
    with common.locked(project, 'ecd_append_replot'):
        request, state, tasks, result, source = _completed_addition(project, attempt)
        params = current_parameters(project, attempt)
        if fwhm is not None: params['fwhm_eV'] = fwhm
        if range_nm is not None: params['range_nm'] = list(range_nm)
        post._ecd_parameters({'ecd': params})
        from . import ecd_append
        native = [ecd_append.validate_td(project, request, task) for task in tasks]
        identifier = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ_') + uuid.uuid4().hex[:12]
        folder = common.project_path(project, request['output_dir']) / 'replots' / identifier
        folder.mkdir(parents=True, exist_ok=False)
        operation = {'id': identifier, 'parameters': params, 'source_result_sha256': common.sha256(source),
                     'source_result': str(source), 'quantum_jobs_submitted': 0}
        common.atomic_json(folder / 'request.json', operation)
        try:
            rendered = _publish(project, request, tasks, native, output_dir=folder, raw_dir=folder / 'native',
                                tag=attempt + '_replot_' + identifier, ecd=params,
                                replot_source=operation)
            if common.sha256(source) != operation['source_result_sha256']:
                raise common.NeedsReview('Source addition changed during replot')
            index = _replot_index(project, request, source)
            index['attempts'].append({'id': identifier, 'manifest': str(folder / 'result.json'),
                                     'manifest_sha256': common.sha256(folder / 'result.json')})
            common.atomic_json(folder.parent / 'index.json', index)
            return dict(rendered, status='COMPLETE', quantum_jobs_submitted=0)
        except Exception as exc:
            common.atomic_json(folder / 'failed.json', dict(operation, complete=False,
                               error=type(exc).__name__ + ': ' + str(exc)))
            raise
