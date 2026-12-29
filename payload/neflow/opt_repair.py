"""User supplied opt+frequency results, with explicit external provenance.

Imports never run Gaussian, fabricate native receipts, or accept an incomplete
ensemble. Only the normal collector can mark optimization complete afterwards.
"""
from pathlib import Path
import json
import math
import os
import uuid

from . import common


def _json(path):
    return common.read_json(path) if Path(path).is_file() else {}


def _tail(path, lines=12, limit=5000):
    """Bound diagnostic memory even when the Gaussian output is large."""
    if not Path(path).is_file():
        return ''
    with Path(path).open('rb') as stream:
        stream.seek(0, 2); stream.seek(max(0, stream.tell()-20000))
        text = stream.read(20000).decode('utf-8', errors='replace')
    return '\n'.join(text.splitlines()[-lines:])[-limit:]


def inspect(project):
    """Refresh the human-readable diagnostic; does not query/submit Slurm."""
    from . import recovery, stages, manual_opt
    project = Path(project).resolve()
    cfg = common.load_config(project)
    state = _json(project/'state.json')
    review = _json(project/'stages/opt/duplicate_review.json')
    merged = {r['duplicate']:r['representative'] for r in review.get('duplicates',[])}
    collected = state.get('stages',{}).get('opt',{}).get('status') == 'COMPLETE'
    rows = []
    for original in _json(project/'stages/opt/tasks.json') or []:
        row = {'tag': original['tag'], 'index': original['index']}
        try:
            task = recovery.active_task(project, 'opt', original)
            folder = common.project_path(project, task['workdir'])
            row.update(log=str(folder/'gaussian.log'), input=str(folder/'input.gjf'))
            external = manual_opt.accepted_task(project, task)
            if external is not None:
                row.update(status='IMPORTED', reason=('Manual repair accepted, collected, and checked for duplicates' if collected else
                           'Manual repair accepted. Waiting for collection and deduplication of all optimized conformers'),
                           log=external['log'], import_id=external['import_id'])
                parsed = external['parsed']
            else:
                parsed = _json(folder/'parsed.json')
                completed = stages._completed(project, task)
                if completed is not None:
                    row.update(status='VALID', reason='The original calculation passed scientific validation')
                else:
                    qc = parsed.get('neflow_qc', {})
                    if not qc and (folder/'gaussian.log').is_file():
                        from . import gaussian_helpers
                        parsed = gaussian_helpers.parse_gaussian(folder/'gaussian.log', cclib_fallback=False)
                        qc = stages.gaussian_qc(parsed, stages._reference(project), cfg, task, 'opt')
                    issues = qc.get('issues', [])
                    native = {}
                    try:
                        native = recovery._native_record(project, folder)
                    except (common.WorkflowError, OSError, ValueError, KeyError, TypeError) as exc:
                        row['native_evidence_error'] = str(exc)
                    if native.get('request'):
                        try:
                            phase_path = Path(native['request']).with_name('worker_phase.json')
                            row['worker_phase'] = _json(common.project_path(project, phase_path))
                        except (common.WorkflowError, OSError, ValueError) as exc:
                            row['worker_phase_error'] = str(exc)
                    if native.get('kind') == 'successful' and qc.get('passed') is True and not issues:
                        step = ('the worker stopped before saving the audit receipt'
                                if native.get('receipt_reconciliation') else
                                'the worker stopped before recording task completion')
                        row.update(status='RECOVERABLE_NATIVE_SUCCESS',
                                   reason='Gaussian succeeded and passed scientific validation. Evidence indicates '
                                          +step+'. Use Inspect and recover to complete the task with zero Gaussian reruns.')
                    else:
                        detail = '; '.join(str(x) for x in issues) or _json(folder/'failure.json').get('error')
                        row.update(status='UNRESOLVED', reason=detail or
                            'No completion record passed all checks. Review the Gaussian and Slurm logs and audit records below. A job leaving the queue is not proof of success.')
            fs = parsed.get('frequencies_cm1') or []
            row.update(frequency_count=len(fs),
                       nonpositive_frequencies_cm1=[x for x in fs if isinstance(x, (int,float)) and x <= 0],
                       normal_termination_count=parsed.get('normal_termination_count'),
                       error_termination_count=parsed.get('error_termination_count'))
            if row['status'] == 'UNRESOLVED':
                row['gaussian_errors'] = [
                    {'line_number':e.get('line_number'),'message':str(e.get('message',''))[:700],
                     'preceding_lines':[str(x)[:700] for x in e.get('preceding_lines',[])[-3:]]}
                    for e in parsed.get('errors',[])[-3:]]
                row['log_tail'] = _tail(folder/'gaussian.log')
                row['worker_error'] = _json(folder/'failure.json').get('error')
            if row['tag'] in merged:
                row.update(deduplicated_into=merged[row['tag']])
                row['reason'] += '. Merged into '+merged[row['tag']]+' during Opt deduplication. The original result is retained'
        except Exception as exc:
            row.update(status='EVIDENCE_ERROR', reason=type(exc).__name__+': '+str(exc))
        row['import_directory'] = str(project/'stages/opt/manual_import'/original['tag'])
        if row['status'] in {'UNRESOLVED','EVIDENCE_ERROR'}:
            inbox=common.project_path(project,row['import_directory'])
            inbox.mkdir(parents=True,exist_ok=True)
            readme=common.project_path(project,inbox/'README_manual_repair.txt')
            if not readme.exists():
                try:
                    with readme.open('x',encoding='utf-8') as stream:
                        stream.write('Conformer: '+original['tag']+'\nUpload repaired.gjf and repaired.log.\n'
                            'For separate Opt and Freq calculations, also upload frequency.gjf and frequency.log.\n'
                            'Keep the final method, charge, spin, and original atom order. Use explicit Cartesian coordinates.\n'
                            'A checkpoint file is optional. Provide converged optimization and complete, positive frequencies.\n'
                            'In the NEFlow wizard, choose Continue existing project, then Import manually repaired Opt results.\n'
                            'Upload files here, then validate and confirm the import in the wizard.\n')
                except FileExistsError:
                    pass
            job = state.get('stages',{}).get('opt',{}).get('job_id')
            if job:
                candidates = sorted((project/'audit/slurm').glob('*-'+str(job)+'_*.err'))
                entry=state['stages']['opt']; indices=entry.get('retry_indices')
                index=indices.index(original['index']) if indices and original['index'] in indices else original['index']
                files=[p for p in candidates if p.name.endswith('_'+str(index)+'.err')]
                row['slurm_diagnostics']=[{'path':str(p),'tail':_tail(common.project_path(project,p),8,2500)} for p in files]
                if not files:
                    row['slurm_diagnostics']=[{'path':str(project/'audit/slurm'/('opt-'+str(job)+'_'+str(index)+'.err')),
                                              'tail':'No log has been created. See audit/slurm/ for related stdout and audit records.'}]
        rows.append(row)
    report = {'project': str(project), 'workflow_status': state.get('status'),
              'attention': state.get('attention'), 'tasks': rows,
              'unresolved_count': sum(r['status'] not in {'VALID','IMPORTED'} for r in rows),
              'submitted_by_this_call': False}
    folder = common.project_path(project, 'stages/opt')
    folder.mkdir(parents=True, exist_ok=True)
    lines = ['NEFlow Opt status and manual repair instructions', 'This file summarizes the current status. The original logs and audit records are retained.',
             'Project: '+str(project), 'Workflow status: '+str(report['workflow_status']),
             'Reason for pause: '+json.dumps(report['attention'], ensure_ascii=False), '']
    for row in rows:
        lines.extend([row['tag']+'  '+row['status'], '  Reason: '+row['reason'],
                      '  Gaussian log: '+row.get('log','Not found'),
                      '  Input: '+row.get('input','Not found'),
                      '  Frequency count: '+str(row.get('frequency_count'))+
                      '. Nonpositive frequencies (cm^-1): '+str(row.get('nonpositive_frequencies_cm1', [])),
                      '  Suggested upload folder for manual repair files: '+row['import_directory'], ''])
        if row.get('worker_error'):
            lines.append('  Original NEFlow error: '+str(row['worker_error'])[:5000])
        for error in row.get('gaussian_errors',[]):
            lines.append('  Original Gaussian error (line '+str(error['line_number'])+'): '+error['message'])
            lines.extend('    '+line for line in error['preceding_lines'])
        if row.get('log_tail'):
            lines.extend(['  End of the Gaussian log (verbatim):',row['log_tail']])
        for slurm in row.get('slurm_diagnostics',[]):
            lines.extend(['  Slurm error log: '+slurm['path'],slurm['tail']])
    lines.extend(['Original Slurm log folder: '+str(project/'audit/slurm'),
        'If Gaussian finished with a missing audit record, use Inspect and recover before considering a rerun.',
        'If Gaussian failed or produced imaginary frequencies, optimize the affected conformer and compute its frequencies manually. Provide the input GJF and full log.',
        'Place repaired.gjf and repaired.log in the folder above. For separate calculations, also add frequency.gjf and frequency.log.',
        'The GJF must include explicit Cartesian coordinates. A checkpoint file is optional. Checkpoint-dependent inputs without verifiable coordinates cannot be accepted.',
        'Preserve the final functional, basis set, solvent, dispersion correction, charge, multiplicity, and original atom numbering. Optimization options such as the step limit may be adjusted.',
        'Provide complete, strictly positive frequencies. Import requires the same model, atom mapping, connectivity, and chirality.',
        'Run bash start.sh, select Continue existing project, then Import manually repaired Opt results. Inspect the result and confirm the import.',
        'After import, resume standard recovery. NEFlow collects and deduplicates all valid Opt results again, then uses the new geometries and frequencies for single-point, property, and thermochemistry calculations.',
        'Resolve the remaining failed conformers before continuing the ensemble.',
        'Opt results can only be replaced before downstream calculations start, ensuring that energies, shieldings, and populations refer to one ensemble.'])
    path = common.project_path(project, folder/'OPT_STATUS.txt')
    with common.locked(project, 'opt_status'):
        temporary = path.with_name('.OPT_STATUS.'+uuid.uuid4().hex+'.tmp')
        temporary.write_text('\n'.join(lines)+'\n', encoding='utf-8')
        os.replace(temporary, path)
    report['status_file'] = str(path)
    return report


def _guard(project, tag, backend):
    from . import engine, recovery, stages
    project, cfg, state = engine._load(project)
    if state['status'] == 'COMPLETE':
        raise common.NeedsReview('This project has published results. Its Opt results cannot be replaced.')
    entry = state['stages'].get('opt', {})
    if entry.get('status') not in {'FAILED','NEEDS_REVIEW','SUBMITTED'}:
        raise common.NeedsReview('Manual repair imports require a submitted, incomplete Opt stage.')
    folder = project/'stages/opt'
    if any((folder/name).exists() for name in ('result.json','retained.json')):
        raise common.NeedsReview('The optimized ensemble is frozen. Its results cannot be replaced.')
    for stage in ('sp','property','thermo'):
        row = state['stages'].get(stage, {})
        downstream = common.project_path(project, 'stages/'+stage)
        if row.get('status') != 'PENDING' or (downstream.exists() and any(downstream.iterdir())):
            raise common.NeedsReview('The downstream stage is prepared or running. Import would mix results: '+stage)
    for relative in ('results','stages/post'):
        downstream=common.project_path(project,relative)
        if downstream.exists() and any(downstream.iterdir()):
            raise common.NeedsReview('A downstream summary already exists. Opt sources cannot be replaced: '+relative)
    entries = [entry, *state.get('controllers', {}).values(), *state.get('recovery_requests', {}).values()]
    if any(e.get('status') in engine.UNCERTAIN for e in entries):
        raise common.NeedsReview('Use Inspect and recover to reconcile a pending submission request.')
    jobs = sorted({e['job_id'] for e in entries if e.get('job_id') and not e.get('consumed')})
    # Always query the opt array, even when a prior controller consumed it.
    if entry.get('job_id') and entry['job_id'] not in jobs:
        jobs.append(entry['job_id'])
    if not entry.get('job_id'):
        raise common.NeedsReview('The original Opt job ID is missing, so the end of the task cannot be verified.')
    originals = engine._tasks(project, 'opt', entry)
    indices = entry.get('retry_indices', list(range(len(originals))))
    if (not isinstance(indices, list) or not indices or len(indices) != len(set(indices))
            or any(type(i) is not int or i < 0 or i >= len(originals) for i in indices)):
        raise common.NeedsReview('The Opt array has invalid task indices. Its completeness cannot be verified.')
    observed = backend.query(jobs)
    for job in jobs:
        seen = observed.get(job, {'state':'UNKNOWN'})
        ids, values = seen.get('accounting_job_ids', []), seen.get('accounting_states', [])
        if (engine._state(seen) not in engine.FAILED | {'COMPLETED'} or seen.get('query_errors')
                or seen.get('queue_states') or not ids or len(ids) != len(values)
                or len(ids) != len(set(ids))
                or any(engine._state(v) not in engine.FAILED | {'COMPLETED'} for v in values)):
            raise common.NeedsReview('The import is paused because the job is active or its status is uncertain: '+job)
        if job == entry['job_id']:
            expected = {job+'_'+str(i) for i in range(len(indices))}
            if not expected.issubset(ids) or set(ids) - expected - {job}:
                raise common.NeedsReview('The import is paused because Opt array accounting is incomplete or inconsistent: '+job)
    matches = [t for t in originals if t.get('tag') == tag]
    if len(matches) != 1:
        raise common.WorkflowError('Could not identify a unique original Opt conformer: '+str(tag))
    task = recovery.active_task(project, 'opt', matches[0])
    recovery._check_inputs(task)
    if stages._completed(project, task) is not None:
        raise common.NeedsReview('This conformer already has a valid original completion record: '+tag)
    return project, cfg, state, task, observed


def import_result(project, tag, gjf, log, *, freq_gjf=None, freq_log=None,
                  execute=False, backend=None):
    """Preview or activate a repair. No scheduler/native submission occurs."""
    from . import engine, manual_opt
    project = Path(project).resolve()
    backend = backend or engine.NativeSlurm(project)
    with common.locked(project):
        project, cfg, state, task, observed = _guard(project, tag, backend)
        check = manual_opt.validate_files(project, task, gjf, log, freq_gjf=freq_gjf, freq_log=freq_log)
        previous = manual_opt.accepted_task(project, task)
        if previous is not None:
            previous_hashes = {role:item['sha256'] for role,item in previous['provenance']['input_files'].items()}
            supplied_hashes = {role:item['sha256'] for role,item in check['inputs'].items()}
            if previous_hashes != supplied_hashes:
                raise common.NeedsReview('This conformer already has an accepted manual repair. A new file cannot replace the accepted source.')
            if execute:
                return {'status':'ALREADY_IMPORTED','conformer':tag,'import_id':previous['import_id'],
                        'next_action':'recover','submitted_by_this_call':False,'additional_quantum_jobs':0}
        if not execute:
            return {'status':'VALIDATED', 'safe':True, 'conformer':tag, 'validation':check,
                    'submitted_by_this_call':False, 'additional_quantum_jobs':0}
        manifest = manual_opt.prepare_import(project, task, gjf, log,
                                             freq_gjf=freq_gjf, freq_log=freq_log)
        manual_opt.activate_import(project, task, manifest)
        accepted = manual_opt.accepted_task(project, task)
        if accepted is None:
            raise common.NeedsReview('The manual repair did not establish a verifiable active source.')
        state.setdefault('manual_opt_imports', {})[tag] = {
            'import_id': accepted['import_id'], 'provenance': accepted['provenance']}
        state['stages']['opt'].update(status='NEEDS_REVIEW', observed=observed[state['stages']['opt']['job_id']])
        state.update(status='NEEDS_ATTENTION', attention={'stage':'opt', 'code':'MANUAL_OPT_IMPORTED',
            'reason':'Manual repair verified and registered. Use Inspect and recover to collect every conformer before continuing.'})
        engine._save(project, state)
        common.event(project, {'event':'MANUAL_OPT_IMPORTED', 'conformer':tag,
                              'import_id':accepted['import_id'], 'quantum_jobs_submitted':0})
    status = inspect(project)
    return {'status':'IMPORTED', 'conformer':tag, 'import_id':accepted['import_id'],
            'unresolved_count':status['unresolved_count'], 'status_file':status['status_file'],
            'next_action':'recover', 'submitted_by_this_call':False, 'additional_quantum_jobs':0}
