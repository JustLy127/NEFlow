"""Explicit, bounded task recovery without changing the frozen scientific plan.

Native results are reused only through their original audited receipts. New
attempts have separate work directories; the original task manifest is immutable.
There is deliberately no generic checkpoint adapter: an interrupted native task
without a complete reusable receipt is retried from its unchanged input.
"""
from __future__ import annotations

from pathlib import Path
import copy
import hashlib
import json
import os
import re
import shutil
import uuid

from . import common

MAX_RETRIES = 2


def _digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, ensure_ascii=False,
                                     separators=(',', ':'), allow_nan=False).encode()).hexdigest()


def _mapping(project):
    path = common.project_path(project, 'audit/recovery/active_tasks.json')
    if not path.exists():
        return {'schema_version': 1, 'tasks': {}, 'collections': {}}
    data = common.read_json(path)
    if data.get('schema_version') != 1 or not isinstance(data.get('tasks'), dict):
        raise common.NeedsReview('Malformed recovery attempt map')
    return data


def active_task(project, stage, original):
    """Resolve a versioned retry without rewriting the original tasks.json."""
    row = _mapping(project).get('tasks', {}).get(stage + ':' + str(original['index']))
    if row is None:
        return original
    manifest = common.project_path(project, 'stages/' + stage + '/tasks.json')
    if common.sha256(manifest) != row.get('tasks_sha256') or _digest(original) != row.get('original_task_sha256'):
        raise common.NeedsReview('Original task differs from its recovery authorization')
    path = common.project_path(project, row['task_file'])
    if common.sha256(path) != row.get('task_sha256'):
        raise common.NeedsReview('Recovery attempt manifest changed')
    task = common.read_json(path)
    if task.get('index') != original['index'] or task.get('tag', task.get('id')) != original.get('tag', original.get('id')):
        raise common.NeedsReview('Recovery attempt identity changed')
    common.project_path(project, task['workdir'])
    _check_inputs(task)
    return task


def collection_folder(project, stage, original):
    row = _mapping(project).get('collections', {}).get(stage)
    if not row:
        return Path(original)
    for name, digest in row['inputs'].items():
        path = common.project_path(project, name)
        if not path.is_file() or common.sha256(path) != digest:
            raise common.NeedsReview('Collection recovery input changed: ' + str(path))
    return common.project_path(project, row['workdir'])


def _check_inputs(task):
    for name, digest in task.get('inputs', {}).items():
        if not Path(name).is_file() or common.sha256(name) != digest:
            raise common.NeedsReview('Frozen task input is missing or changed: ' + str(name))


def _completed(project, stage, task):
    if stage != 'thermo':
        from . import stages
        return stages.task_completion(project, stage, task) is not None
    path = common.project_path(project, task['workdir']) / 'completed.json'
    if not path.is_file():
        return False
    receipt = common.read_json(path)
    if receipt.get('complete') is not True or receipt.get('id') != task['id']:
        raise common.NeedsReview('Thermochemistry completion identity changed')
    if receipt.get('provenance') != dict(task['provenance'],
            opt_log_sha256=common.sha256(task['opt_log']), sp_log_sha256=common.sha256(task['sp_log'])):
        raise common.NeedsReview('Thermochemistry provenance changed')
    for key, filekey in (('output_sha256', 'stdout'), ('settings_sha256', None)):
        target = Path(receipt[filekey]) if filekey else Path(task['workdir'])/'settings.ini'
        if not target.is_file() or common.sha256(target) != receipt.get(key):
            raise common.NeedsReview('Thermochemistry completion output changed')
    return True


def _native_record(project, cwd):
    """Inspect, never launch, the native request/result for one work directory."""
    found = []
    for file in common.project_path(project, 'audit/native').glob('*/request.json'):
        req = common.read_json(file)
        if Path(req.get('cwd', '')).resolve() == Path(cwd).resolve():
            found.append((file, req))
    if not found:
        return {'kind': 'absent'}
    if len(found) != 1:
        raise common.NeedsReview('Multiple native requests in one task directory require explicit review')
    path, req = found[0]
    resultpath = path.with_name('result.json')
    if not resultpath.exists():
        return {'kind': 'incomplete', 'request': str(path), 'request_sha256': common.sha256(path)}
    value = common.read_json(resultpath)
    if value.get('request_sha256') != common.sha256(path):
        raise common.NeedsReview('Native request/result checksum differs')
    for name, digest in value.get('output_sha256', {}).items():
        target = common.project_path(project, name)
        if not target.is_file() or common.sha256(target) != digest:
            raise common.NeedsReview('Retained native output checksum differs: ' + str(target))
    if req.get('stdin') and common.sha256(common.project_path(project, req['stdin'])) != req.get('stdin_sha256'):
        raise common.NeedsReview('Retained native input checksum differs')
    row = {'request': str(path), 'request_sha256': common.sha256(path),
           'result': str(resultpath), 'result_sha256': common.sha256(resultpath)}
    successful = type(value.get('exit_code')) is int and value['exit_code'] == 0 and value.get('timeout') is False and not value.get('failure')
    if value.get('exit_code') == 0 and not successful:
        raise common.NeedsReview('Native success fields are malformed or inconsistent')
    if successful:
        auditpath = path.with_name('audit_receipt.json')
        if not auditpath.exists():
            from . import audit_reconcile
            try:
                proof = audit_reconcile.inspect(project, path)
            except (common.WorkflowError, OSError, ValueError, KeyError) as exc:
                raise common.NeedsReview('Successful native output lacks its original audit receipt; '+str(exc)) from exc
            audit = proof['receipt']
            row['receipt_reconciliation'] = {
                'required': True, 'method': proof['method'],
                'original_event_id': audit['event_id'],
                'evidence_sha256': _digest(proof)}
        else:
            audit = common.read_json(auditpath)
        command = [str(Path(common.load_config(project)['workspace_root'])/'envs/analysis/bin/python'),
                   '-B', '-m', 'neflow.native', '--request', str(path)]
        if (type(audit.get('exit_code')) is not int or audit['exit_code'] != 0 or audit.get('timeout') is not False or audit.get('error')
                or audit.get('task_id') != req.get('audit_task') or audit.get('command_argv') != command
                or set(value.get('output_sha256', {})) != {req['stdout'], req['stderr']}
                or value.get('argv') != req.get('argv')
                or value.get('stdout') != req.get('stdout') or value.get('stderr') != req.get('stderr')
                or value.get('input_sha256') != req.get('stdin_sha256')
                or value.get('audit_task') != req.get('audit_task')):
            raise common.NeedsReview('Native audit/output manifest does not prove this exact successful request')
        row.update(kind='successful', audit_sha256=common.sha256(auditpath) if auditpath.exists() else None)
    else:
        row['kind'] = 'failed'
    return row


def _gaussian_reparse_qc(project, stage, task):
    from . import gaussian_helpers, stages
    log=Path(task['workdir'])/'gaussian.log'
    cfg=common.load_config(project)
    parsed = gaussian_helpers.parse_gaussian(log, cclib_fallback=False)
    qc = stages.gaussian_qc(parsed, stages._reference(project), cfg, task, stage)
    if not qc['passed']:
        raise common.NeedsReview('Native scientific result requires review: ' + '; '.join(qc['issues']))
    if stage=='property' and cfg['workflow']=='ecd':
        from .post import parse_td
        count=re.search(r'nstates\s*=\s*(\d+)',task['route'],re.I)
        parse_td(log.read_text(encoding='utf-8',errors='replace'),int(count.group(1)) if count else 3,
                 final_start_line=parsed['final_job_start_line'])


def plan(project, *, backend=None, exclude_request_id=None):
    """Inspect immutable evidence and current Slurm state; submit nothing."""
    from . import engine
    project, cfg, state = engine._load(project)
    backend = backend or engine.NativeSlurm(project)
    names, deps = engine.workflow_graph(cfg)
    mapping = _mapping(project)
    blockers, actions, manifests = [], [], {}
    if state['status'] == 'COMPLETE':
        return {'status': 'COMPLETE', 'safe': True, 'actions': [], 'blockers': [],
                'additional_task_jobs': 0, 'additional_quantum_jobs': 0,
                'submitted_by_this_call': False, 'config_sha256': state['config_sha256']}
    entries = [*state['stages'].values(), *state.get('controllers', {}).values(),
               *state.get('recovery_requests', {}).values()]
    for entry in entries:
        if entry.get('status') in engine.UNCERTAIN:
            token = entry.get('token')
            try:
                matches = backend.reconcile(token) if token else []
            except Exception as exc:
                matches = []; detail = str(exc)
            else:
                detail = ''
            if len(matches)==1:
                actions.append({'action':'reconcile','token':token,'job_id':matches[0],
                                'reason':'Adopt the uniquely found existing submission; submit no new job'})
            else:
                blockers.append('Resolve uncertain submission before recovery: ' + str(token)
                                + '; matches=' + repr(matches) + ('; '+detail if detail else ''))
    jobs = [e['job_id'] for e in entries if e.get('job_id')]
    observed = backend.query(sorted(set(jobs))) if jobs else {}
    for row in [*state.get('controllers', {}).values(), *[r for k,r in state.get('recovery_requests', {}).items() if k != exclude_request_id]]:
        if row.get('consumed') or row.get('job_id') == os.environ.get('SLURM_JOB_ID'):
            continue
        seen = observed.get(row.get('job_id'), {'state': 'UNKNOWN'})
        if row.get('job_id') and (engine._state(seen) in engine.ACTIVE or engine._state(seen) == 'UNKNOWN'):
            blockers.append('A live or unverified controller may still change this project: ' + row['job_id'])
    for stage in names:
        entry = state['stages'][stage]
        if entry['status'] not in {'FAILED', 'NEEDS_REVIEW'}:
            continue
        seen = observed.get(entry.get('job_id'), entry.get('observed', {'state': 'UNKNOWN'}))
        if entry.get('job_id') and (engine._state(seen) in engine.ACTIVE or engine._state(seen) == 'UNKNOWN'
                or any(s in engine.ACTIVE for s in seen.get('queue_states', []))):
            blockers.append('Stage still has active or unverified Slurm tasks: ' + stage)
            continue
        manifest = project/'stages'/stage/'tasks.json'
        if not manifest.exists():
            if entry.get('job_id'):
                blockers.append('Submitted stage lost its frozen task manifest: ' + stage)
            else:
                action = {'stage': stage, 'action': 'prepare', 'reason': 'No native task was submitted'}
                if stage == 'gfn0' and (project/'stages/gfn0/input_geometry_screen.json').exists():
                    try:
                        from . import md_frame_screen
                        action['md_frame_screen'] = md_frame_screen.recovery_preview(project, entry)
                        action['reason'] = 'Revalidate MD candidates, preserve and quarantine geometric rejections, then prepare GFN0 without rerunning MD'
                    except Exception as exc:
                        blockers.append('gfn0 MD screening: ' + str(exc))
                        continue
                actions.append(action)
            continue
        try:
            if not entry.get('tasks_sha256') and not entry.get('job_id'):
                actions.append({'stage':stage,'action':'prepare','reason':'Prepared files precede a committed submit intent; revalidate and reuse preparation'})
                continue
            originals = engine._tasks(project, stage, entry)
            manifests[stage] = common.sha256(manifest)
            pending = 0
            for original in originals:
                task = active_task(project, stage, original)
                tag = task.get('tag', task.get('id'))
                action = {'stage': stage, 'index': task['index'], 'tag': tag}
                _check_inputs(task)
                if _completed(project, stage, task):
                    action['action'] = 'reuse'
                else:
                    native = _native_record(project, task['workdir'])
                    action['evidence'] = native
                    if native['kind'] == 'successful':
                        if stage in {'opt','sp','property'}:
                            _gaussian_reparse_qc(project, stage, task)
                        action['action'] = 'reparse'
                    else:
                        key = stage + ':' + str(task['index'])
                        retries = mapping.get('tasks', {}).get(key, {}).get('attempt', 0)
                        if retries >= MAX_RETRIES:
                            raise common.NeedsReview('Two explicitly authorized retries already exhausted: '+stage+'/'+str(tag))
                        action.update(action='retry', next_attempt=retries+1,
                                      restart='unchanged input; full original MD duration where applicable')
                    pending += 1
                actions.append(action)
            review = project/'stages'/stage/'duplicate_review.json'
            if stage == 'opt' and review.exists():
                check = common.read_json(review)
                if (cfg.get('selection', {}).get('duplicate_policy') == 'manual'
                        and check.get('pending') and not (project/'audit/duplicate_decisions.json').exists()):
                    blockers.append('Optimization completed. Open Post-optimization duplicate review in the wizard to confirm the pending conformers: '+str(review))
                    actions.append({'stage':'opt','action':'duplicate_review','evidence':str(review),
                                    'next_command':'duplicate-review','native_opt_complete':True,
                                    'optimization_jobs':0})
            collector = {'stage': stage, 'action': 'collect'}
            if pending == 0 and stage in {'gfn0','gfn2'}:
                cwd = collection_folder(project, stage, project/'stages'/stage)
                native = _native_record(project, cwd)
                if native['kind'] in {'failed','incomplete'}:
                    attempt = mapping.get('collections', {}).get(stage, {}).get('attempt', 0)
                    if attempt >= MAX_RETRIES:
                        raise common.NeedsReview('Collection retry limit reached: '+stage)
                    collector.update(action='retry_collection', next_attempt=attempt+1, evidence=native)
            actions.append(collector)
        except Exception as exc:
            blockers.append(stage+': '+str(exc))
    if all(state['stages'][s]['status'] == 'COMPLETE' for s in names):
        pending=[]
        for identifier,row in state.get('recovery_requests',{}).items():
            commit=project/'audit/recovery'/identifier/'delivery_commit.json'
            if commit.exists() and common.read_json(commit).get('phase')=='PREPARED':
                value=common.read_json(commit)
                path=common.project_path(project,value['result_manifest'])
                if common.sha256(path)!=value['result_manifest_sha256'] or value['config_sha256']!=state['config_sha256']:
                    blockers.append('Prepared delivery changed; preserve its evidence: '+identifier)
                elif row.get('job_id')!=os.environ.get('SLURM_JOB_ID') and row.get('job_id') and engine._state(observed.get(row['job_id'])) not in engine.FAILED|{'COMPLETED'}:
                    blockers.append('Prepared delivery controller is still active or unverified: '+identifier)
                else:
                    pending.append({'stage':'aggregate','action':'commit_delivery','source_request':identifier,
                                    'reason':'Publish already validated versioned reports; no report or native rerun'})
        if pending:
            actions.extend(pending[:1])
        else:
            actions.append({'stage': 'aggregate', 'action': 'aggregate',
                            'reason': 'Reuse accepted science and native curves; retry final delivery into a new version'})
    if not actions and not blockers:
        actions.append({'action':'advance', 'reason':'Continue prepared/pending work or recover a failed controller'})
    output = {'status': 'RECOVERY_REVIEW' if blockers else 'RECOVERY_READY', 'safe': not blockers,
              'project': str(project), 'actions': actions, 'blockers': blockers,
              'config_sha256': state['config_sha256'], 'tasks_sha256': manifests,
              'additional_task_jobs': sum(a['action']=='retry' for a in actions),
              'additional_quantum_jobs': sum(a['action']=='retry' and a['stage'] in {'opt','sp','property'} for a in actions),
              'additional_collection_native_calls':sum(a['action']=='retry_collection' for a in actions),
              'retry_limit_per_task': MAX_RETRIES, 'automatic_retries': False,
              'checkpoint_resume_supported': False, 'submitted_by_this_call': False}
    output['plan_sha256'] = _digest(output)
    return output


def _copy_attempt(project, stage, original, attempt, request_id):
    previous = active_task(project, stage, original)
    old = common.project_path(project, previous['workdir'])
    folder = common.project_path(project, 'stages/'+stage+'/attempts/'+request_id+'/'+str(original['index']))
    folder.mkdir(parents=True, exist_ok=True)
    task = copy.deepcopy(original)
    task['workdir'] = str(folder)
    inputs = dict(task.get('inputs', {}))
    for name, digest in list(inputs.items()):
        source = Path(name).resolve()
        if source.parent == Path(original['workdir']):
            destination = folder/source.name
            if destination.exists() and common.sha256(destination) != digest:
                raise common.NeedsReview('New attempt input already differs')
            if not destination.exists():
                shutil.copyfile(source, destination)
            del inputs[name];inputs[str(destination)] = digest
            for field, value in list(task.items()):
                if value == name:
                    task[field] = str(destination)
    task['inputs'] = inputs
    task['recovery'] = {'request_id': request_id, 'attempt': attempt,
                        'previous_workdir': str(old), 'checkpoint_reused': False}
    _check_inputs(task)
    manifest = folder/'task.json'
    if manifest.exists() and common.read_json(manifest) != task:
        raise common.NeedsReview('Attempt was already prepared with different inputs')
    if not manifest.exists():
        common.atomic_json(manifest, task)
    return {'attempt': attempt, 'task_file': str(manifest), 'task_sha256': common.sha256(manifest),
            'tasks_sha256': common.sha256(Path(project)/'stages'/stage/'tasks.json'),
            'original_task_sha256': _digest(original), 'previous_workdir': str(old)}


def _request_script(project, cfg, backend, request_id, token):
    from . import engine
    return engine._write_script(project, cfg, 'controller', offline=bool(getattr(backend,'offline',False)),
        controller_token=token, controller_action=['recovery-worker','--project',str(project),'--request-id',request_id])


def _atomic_bytes(path,data):
    path=Path(path)
    if path.is_symlink():raise common.NeedsReview('Symlink delivery output refused')
    path.parent.mkdir(parents=True,exist_ok=True)
    temporary=path.with_name('.'+path.name+'.'+uuid.uuid4().hex)
    with temporary.open('xb') as out:
        out.write(data);out.flush();os.fsync(out.fileno())
    os.replace(temporary,path)


def _publish_delivery(project,cfg,state,source_request,current_request):
    """Replayable two-file publication after validating the versioned manifest."""
    from . import engine
    folder=common.project_path(project,'audit/recovery/'+source_request)
    journal=folder/'delivery_commit.json';commit=common.read_json(journal)
    manifest=common.project_path(project,commit['result_manifest'])
    if (commit['config_sha256']!=common.sha256(project/'config.json')
            or common.sha256(manifest)!=commit['result_manifest_sha256']):
        raise common.NeedsReview('Prepared report delivery differs from its commit intent')
    result=common.read_json(manifest)
    candidate=dict(state,status='COMPLETE',result=result,result_manifest_sha256=common.sha256(manifest))
    engine._validate_final_result(project,cfg,candidate,manifest_path=manifest)
    canonical=common.project_path(project,'results/result.json')
    prior=commit.get('prior_result_manifest_sha256')
    if canonical.exists():
        digest=common.sha256(canonical)
        if digest not in {prior,commit['result_manifest_sha256']}:
            raise common.NeedsReview('Canonical result changed since report commit preparation')
        if digest==prior:
            backup=folder/('previous_result_'+digest+'.json')
            if backup.exists() and common.sha256(backup)!=digest:
                raise common.NeedsReview('Retained previous result backup changed')
            if not backup.exists():_atomic_bytes(backup,canonical.read_bytes())
    elif prior is not None:
        raise common.NeedsReview('Previous result disappeared before report publication')
    _atomic_bytes(canonical,manifest.read_bytes())
    state.update(status='COMPLETE',result=result,result_manifest_sha256=commit['result_manifest_sha256'])
    state.setdefault('completed',engine._now());state.pop('attention',None)
    for identifier in {source_request,current_request}:
        state['recovery_requests'][identifier].update(consumed=True,recovery_completed=True,
            status='APPLIED',delivery_manifest=str(manifest))
    engine._validate_final_result(project,cfg,state)
    engine._save(project,state)
    commit.update(phase='COMMITTED',completed=engine._now())
    common.atomic_json(journal,commit)
    return {'status':'COMPLETE','project':str(project),'result':result,
            'additional_quantum_jobs':0,'submitted_by_this_call':False}


def _recover_delivery(project,cfg,state,request_id,request,adapter):
    """Report-only attempts always have new destinations, preserving partial SI."""
    from . import engine
    action=request['actions'][0]
    source=action.get('source_request',request_id)
    folder=common.project_path(project,'audit/recovery/'+source)
    journal=folder/'delivery_commit.json'
    if not journal.exists():
        destination=common.project_path(project,'results/recovery/'+request_id)
        result=adapter.aggregate(project,output_dir=destination)
        manifest=destination/'result.json'
        candidate=dict(state,status='COMPLETE',result=result,result_manifest_sha256=common.sha256(manifest))
        engine._validate_final_result(project,cfg,candidate,manifest_path=manifest)
        canonical=project/'results/result.json'
        common.atomic_json(journal,{'phase':'PREPARED','config_sha256':common.sha256(project/'config.json'),
            'result_manifest':str(manifest),'result_manifest_sha256':common.sha256(manifest),
            'prior_result_manifest_sha256':common.sha256(canonical) if canonical.exists() else None,
            'quantum_jobs_submitted':0})
    return _publish_delivery(project,cfg,state,source,request_id)


def recover(project, *, execute=False, backend=None):
    """Explicit recovery entry: compute work is scheduled, never run on login."""
    from . import engine
    if not execute:
        return plan(project, backend=backend)
    backend = backend or engine.NativeSlurm(project)
    with common.locked(project, 'workflow'):
        project,cfg,state = engine._load(project)
        # Resolve accepted-but-unacknowledged sbatch first, without reissuing it.
        entries = [*state['stages'].items(), *[('controller',e) for e in state['controllers'].values()],
                   *[('recovery',e) for e in state.get('recovery_requests',{}).values()]]
        had_uncertain = any(e.get('status') in engine.UNCERTAIN for _,e in entries)
        for name, entry in entries:
            if not engine._reconcile(project,state,entry,backend,name):
                return {'status':state['status'],'attention':state['attention'],'submitted_by_this_call':False}
        if had_uncertain:
            # A zero-cost reconciliation choice must not become an approval
            # for newly discovered expensive retries. Show a refreshed plan.
            for name,item in state['stages'].items():
                if item.get('status')=='SUBMITTED' and item.get('job_id'):
                    seen=backend.query([item['job_id']]).get(item['job_id'],{'state':'UNKNOWN'})
                    item['observed']=seen
                    if engine._state(seen) in engine.FAILED and not any(s in engine.ACTIVE for s in seen.get('queue_states',[])):
                        item.update(status='FAILED',error='Reconciled Slurm stage ended: '+engine._state(seen))
            state.update(status='NEEDS_ATTENTION',attention={'kind':'recovery',
                'reason':'Submission IDs reconciled; inspect the refreshed plan before approving additional compute'})
            engine._save(project,state)
            return {'status':'SUBMISSION_RECONCILED','submitted_by_this_call':False,
                    'next':'Review the refreshed recovery plan before approving any additional compute'}
        for entry in state.get('recovery_requests',{}).values():
            if entry.get('status')=='SUBMITTED' and not entry.get('consumed'):
                seen = backend.query([entry['job_id']]).get(entry['job_id'],{'state':'UNKNOWN'})
                if engine._state(seen) not in engine.FAILED|{'COMPLETED'}:
                    return {'status':'RECOVERY_SUBMITTED','job_id':entry['job_id'],'submitted_by_this_call':False}
                entry['consumed']=True
        review = plan(project,backend=backend)
        if not review['safe'] or review['status']=='COMPLETE':
            return review
        request_id = 'recovery_'+uuid.uuid4().hex[:16]
        folder = common.project_path(project, 'audit/recovery/'+request_id)
        common.atomic_json(folder/'request.json',review)
        entry = {'request_id':request_id,'request_sha256':common.sha256(folder/'request.json'),
                 'token':engine._new_token(project,'recover'),'consumed':False}
        state.setdefault('recovery_requests',{})[request_id] = entry
        script = _request_script(project,cfg,backend,request_id,entry['token'])
        engine._submit(project,state,entry,backend,script,[],'recovery')
        engine._save(project,state)
        return {'status':entry['status'],'request_id':request_id,'job_id':entry.get('job_id'),
                'additional_task_jobs':review['additional_task_jobs'],
                'additional_quantum_jobs':review['additional_quantum_jobs'],
                'submitted_by_this_call':entry['status']=='SUBMITTED'}


def worker(project, request_id, *, backend=None, stages_module=None, post_module=None):
    """Apply an authorized recovery on a compute node, then resume orchestration."""
    from . import engine, stages, post
    if not request_id.startswith('recovery_') or any(c not in 'recovery_0123456789abcdef' for c in request_id):
        raise common.WorkflowError('Invalid recovery request id')
    backend = backend or engine.NativeSlurm(project)
    if not getattr(backend,'offline',False) and not os.environ.get('SLURM_JOB_ID'):
        raise common.WorkflowError('Recovery worker requires a compute-node allocation')
    adapters = {'thermo':post_module or post}
    science = stages_module or stages
    with common.locked(project,'workflow'):
        project,cfg,state = engine._load(project)
        entry = state.get('recovery_requests',{}).get(request_id)
        folder = common.project_path(project,'audit/recovery/'+request_id)
        if not entry or common.sha256(folder/'request.json') != entry['request_sha256']:
            raise common.NeedsReview('Recovery authorization is absent or changed')
        request = common.read_json(folder/'request.json')
        if request['config_sha256'] != common.sha256(project/'config.json'):
            raise common.NeedsReview('Recovery frozen configuration differs')
        if entry.get('consumed') and entry.get('recovery_completed'):
            if len(request['actions'])==1 and request['actions'][0]['action'] in {'aggregate','commit_delivery'}:
                source=request['actions'][0].get('source_request',request_id)
                commit=project/'audit/recovery'/source/'delivery_commit.json'
                if commit.exists() and common.read_json(commit).get('phase')=='PREPARED':
                    return _publish_delivery(project,cfg,state,source,request_id)
            return {'status':'RECOVERY_ALREADY_APPLIED','submitted_by_this_call':False}
        for stage,digest in request.get('tasks_sha256',{}).items():
            if common.sha256(project/'stages'/stage/'tasks.json') != digest:
                raise common.NeedsReview('Recovery frozen task manifest differs: '+stage)
        # Check scheduler again: state may have changed since user reviewed.
        current = plan(project,backend=backend,exclude_request_id=request_id)
        if current['blockers']:
            raise common.NeedsReview('Recovery no longer safe: '+'; '.join(current['blockers']))
        entry['consumed']=True
        engine._save(project,state)
        mapping = _mapping(project)
        retry_groups = {}
        try:
            if len(request['actions'])==1 and request['actions'][0]['action'] in {'aggregate','commit_delivery'}:
                return _recover_delivery(project,cfg,state,request_id,request,post_module or post)
            for action in request['actions']:
                stage = action.get('stage');kind=action['action']
                adapter = adapters.get(stage,science)
                if kind in {'reuse','aggregate','advance'}:
                    continue
                if kind in {'reparse','retry'}:
                    original=common.read_json(project/'stages'/stage/'tasks.json')[action['index']]
                    task=active_task(project,stage,original)
                    if _completed(project,stage,task):
                        continue
                    if kind=='reparse':
                        proof=_native_record(project,task['workdir'])
                        if proof.get('kind')!='successful':
                            raise common.NeedsReview('Cached native result is no longer reusable')
                        old=Path(task['workdir'])/'parsed.json'
                        if old.exists():
                            backup=folder/'reparsed_evidence'/stage/(str(action['index'])+'_parsed.json')
                            backup.parent.mkdir(parents=True,exist_ok=True)
                            if not backup.exists():shutil.copyfile(old,backup)
                        with common.reusable_native_only():
                            adapter.run_task(project,stage,action['index'])
                    else:
                        key=stage+':'+str(action['index'])
                        if mapping['tasks'].get(key,{}).get('attempt',0) >= action['next_attempt']:
                            raise common.NeedsReview('Retry intent already exists; reconcile its submitted attempt')
                        row=_copy_attempt(project,stage,original,action['next_attempt'],request_id)
                        row['previous_attempt']=mapping['tasks'].get(key)
                        mapping['tasks'][key]=row
                        common.atomic_json(project/'audit/recovery/active_tasks.json',mapping)
                        retry_groups.setdefault(stage,[]).append(action['index'])
                elif kind=='retry_collection':
                    source=project/'stages'/stage
                    attemptdir=source/'collection_attempts'/request_id
                    attemptdir.mkdir(parents=True,exist_ok=True)
                    mapping.setdefault('collections',{})[stage]={'attempt':action['next_attempt'],
                        'workdir':str(attemptdir),'inputs':{str(source/name):common.sha256(source/name)
                                                          for name in ('isomers.xyz','isostat.stdin')}}
                    common.atomic_json(project/'audit/recovery/active_tasks.json',mapping)
                    state['stages'][stage]['status']='NEEDS_REVIEW'
                elif kind=='collect':
                    if stage not in retry_groups:
                        state['stages'][stage]['status']='NEEDS_REVIEW'
                elif kind=='prepare':
                    item=state['stages'][stage]
                    if action.get('md_frame_screen'):
                        from . import md_frame_screen
                        checked = md_frame_screen.recovery_preview(project, item)
                        if checked != action['md_frame_screen']:
                            raise common.NeedsReview('MD screening recovery evidence changed since the reviewed plan')
                    history=copy.deepcopy(item);history.pop('attempt_history',None)
                    item.setdefault('attempt_history',[]).append(history)
                    for key in ('token','job_id','observed','script','script_sha256','submission_error','error'):
                        item.pop(key,None)
                    item['status']='PENDING'
            for stage,indices in retry_groups.items():
                item=state['stages'][stage]
                history=copy.deepcopy(item);history.pop('attempt_history',None)
                item.setdefault('attempt_history',[]).append(history)
                for key in ('token','job_id','observed','script','script_sha256','submission_error','error'):
                    item.pop(key,None)
                item['status']='PREPARED';item['retry_indices']=indices;item['recovery_request_id']=request_id
                engine._save(project,state)
                script=engine._write_script(project,cfg,stage,len(indices),offline=bool(getattr(backend,'offline',False)),
                                            retry_id=request_id,task_indices=indices)
                if not engine._submit(project,state,item,backend,script,[],stage):
                    return {'status':state['status'],'attention':state['attention']}
            for item in state['controllers'].values():
                if item.get('consumed'):continue
                # The reviewed plan proved no live/unknown controller remains.
                item.update(consumed=True,recovered_by=request_id, recovery_original_status=item.get('status'), status='RECOVERED')
            state['status']='RUNNING';state.pop('attention',None)
            entry.update(recovery_completed=True,status='APPLIED')
            engine._save(project,state)
            common.atomic_json(folder/'applied.json',{'complete':True,'request_sha256':entry['request_sha256'],
                               'retry_groups':retry_groups,'reparsed_without_native_rerun':[
                                   a for a in request['actions'] if a['action']=='reparse']})
        except Exception as exc:
            state.update(status='NEEDS_ATTENTION',attention={'stage':'recovery','reason':type(exc).__name__+': '+str(exc)})
            entry['error']=str(exc);engine._save(project,state)
            raise
    return engine.advance(project,execute=True,backend=backend,stages_module=stages_module,post_module=post_module)
