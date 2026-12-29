"""Independent, resumable TD-only additions to completed ECD projects.

Parent config/state/results are read-only. Each addition owns a frozen request,
task manifests, submission intents, retries and a separate complete result set.
"""
from copy import deepcopy
from pathlib import Path
import hashlib
import json
import os
import re
import shlex
import uuid

from . import common, engine, stages, post, profiles
from .resource_planner import stage_resources
from . import ecd_append_results as science


def _digest(value):
    return hashlib.sha256(json.dumps(value,sort_keys=True,allow_nan=False,separators=(',',':')).encode()).hexdigest()


def _folder(project, attempt):
    if not isinstance(attempt,str) or not re.fullmatch(r'add_[a-z0-9_]+_[0-9a-f]{12}',attempt):
        raise common.WorkflowError('Invalid ECD addition identifier')
    return common.project_path(project,'ecd_additions/'+attempt)


def _save(folder, state):
    state['updated']=engine._now()
    common.atomic_json(folder/'state.json',state)


def _read(project, attempt):
    folder=_folder(project,attempt)
    request=common.read_json(folder/'request.json');state=common.read_json(folder/'state.json')
    if request.get('id')!=attempt or state.get('request_sha256')!=common.sha256(folder/'request.json'):
        raise common.NeedsReview('ECD addition request changed')
    if state.get('tasks_sha256')!=common.sha256(folder/'tasks.json'):
        raise common.NeedsReview('ECD addition tasks changed')
    tasks=common.read_json(folder/'tasks.json')
    if [t['conformer_id'] for t in tasks]!=request['conformer_ids']:
        raise common.NeedsReview('ECD addition conformer set differs')
    if [t.get('index') for t in tasks]!=list(range(len(tasks))):
        raise common.NeedsReview('ECD addition task indices differ')
    for entry in [*state.get('batches',[]),*state.get('controllers',[])]:
        if entry.get('script_sha256'):
            script=common.project_path(project,entry['script'])
            if not script.is_file() or common.sha256(script)!=entry['script_sha256']:
                raise common.NeedsReview('ECD addition submitted script changed: '+str(script))
    for key,item in state.get('active_tasks',{}).items():
        f=common.project_path(project,item['file'])
        if common.sha256(f)!=item['sha256']:raise common.NeedsReview('ECD retry task changed')
        t=common.read_json(f);index=int(key)
        if t['index']!=index or t['conformer_id']!=tasks[index]['conformer_id']:
            raise common.NeedsReview('ECD retry atom/conformer identity changed')
        tasks[index]=t
    return folder,request,state,tasks


def _summary(request,state):
    batches=state.get('batches',[])
    return {'attempt':request['id'],'status':state['status'],'method':request['method'],
            'output_dir':request['output_dir'],'task_count':len(request['conformer_ids']),
            'conformer_ids':request['conformer_ids'],'job_id':batches[-1].get('job_id') if batches else None,
            'attention':state.get('attention'),'submitted_by_this_call':False,
            'quantum_jobs_submitted':0,'reused_stages':['search','opt','sp','thermo']}


def status(project,attempt=None):
    project=Path(project).resolve()
    if attempt:
        folder=_folder(project,attempt)
        if not (folder/'state.json').exists():
            r=common.read_json(folder/'request.json')
            return {'attempt':r['id'],'status':'CREATION_INCOMPLETE','method':r['method'],
                    'output_dir':r['output_dir'],'task_count':len(r['conformer_ids']),
                    'conformer_ids':r['conformer_ids'],'quantum_jobs_to_submit':len(r['conformer_ids']),
                    'submitted_by_this_call':False,'quantum_jobs_submitted':0}
        _,r,s,_=_read(project,attempt)
        if s['status']=='COMPLETE':_check_final(project,r,s)
        return _summary(r,s)
    rows=[]
    for path in sorted(common.project_path(project,'ecd_additions').glob('add_*/request.json')):
        if not (path.parent/'state.json').exists():
            r=common.read_json(path)
            rows.append({'attempt':r['id'],'status':'CREATION_INCOMPLETE','method':r['method'],
                         'output_dir':r['output_dir'],'task_count':len(r['conformer_ids'])})
        else:rows.append(status(project,path.parent.name))
    return {'project':str(project),'attempts':rows}


def _settings(context,functional,nstates,basis):
    cfg=deepcopy(context['cfg']);original=profiles.property_methods(cfg)[0]['route']
    b=re.search(r'/([^\s]+)',original);n=re.search(r'NStates\s*=\s*(\d+)',original,re.I)
    basis=basis if basis is not None else profiles.ECD_DEFAULT_BASIS
    nstates=nstates if nstates is not None else (int(n.group(1)) if n else None)
    # Built-in Gaussian bases only: no Gen/GenECP/custom external basis input.
    if not isinstance(basis,str) or not re.fullmatch(r'[A-Za-z0-9+*,()_-]+',basis) or basis.casefold() in {'gen','genecp','chkbasis'}:
        raise common.WorkflowError('Use a self-contained Gaussian built-in basis name')
    if isinstance(nstates,bool) or not isinstance(nstates,int) or not 1<=nstates<=1000:
        raise common.WorkflowError('TD excited-state count must be an integer from 1 to 1000')
    profiles.select_ecd_functionals(cfg,[functional],basis=profiles.gaussian_basis(basis),nstates=nstates)
    method=cfg['methods']['property_methods'][0]
    cfg['methods']['property_route']=method['route']
    return cfg,deepcopy(method)


def _same_proposal(request,cfg,method,snapshot,signature):
    if any(request.get(k)!=v for k,v in {'cfg':cfg,'method':method,'parent_snapshot':snapshot,
            'signature':signature,'conformer_ids':snapshot['conformer_ids']}.items()):
        raise common.NeedsReview('Existing ECD addition differs from its frozen source/settings')


def _proposal(project,functional,nstates=None,basis=None):
    context=science.validated_parent(project)
    cfg,method=_settings(context,functional,nstates,basis)
    snapshot={'source_hashes':context['source_hashes'],'source_result_sha256':context['source_result_sha256'],
              'populations':context['populations'],'conformer_ids':list(context['opt'])}
    signature=_digest({'parent':snapshot,'method':method,'ecd':cfg['ecd']})
    for old in status(project)['attempts']:
        if old['status']=='CREATION_INCOMPLETE':
            request=common.read_json(_folder(project,old['attempt'])/'request.json')
            if request['signature']==signature:
                _same_proposal(request,cfg,method,snapshot,signature)
                return context,request,dict(old,existing=False,resume_creation=True,
                    quantum_jobs_to_submit=len(request['conformer_ids']))
            continue
        _,request,state,_=_read(project,old['attempt'])
        if request['signature']==signature:
            _same_proposal(request,cfg,method,snapshot,signature)
            _,_,_,tasks=_read(project,old['attempt'])
            unresolved=any(x.get('status') in {'SUBMITTING','SUBMISSION_UNKNOWN'} for x in [*state['batches'],*state['controllers']] if not x.get('consumed'))
            count=0 if state['status'] in {'COMPLETE','RUNNING','SUBMITTING'} or unresolved else sum(validate_td(project,request,t) is None for t in tasks)
            return context,request,dict(old,quantum_jobs_to_submit=count,existing=True)
    for original in profiles.property_methods(context['cfg']):
        if original['route'].casefold()==method['route'].casefold():
            return context,None,{'status':'ORIGINAL_REUSED','attempt':None,'method':method,
                'output_dir':str(project/'results'),'task_count':0,'quantum_jobs_to_submit':0,
                'conformer_ids':list(context['opt']),'submitted_by_this_call':False}
    attempt='add_'+method['id']+'_'+signature[:12]
    name='results_'+method['id'];i=1
    reserved={x['output_dir'] for x in status(project)['attempts']}
    output=common.project_path(project,name)
    while output.exists() or str(output) in reserved:
        i+=1;output=common.project_path(project,name+'_'+format(i,'03d'))
    folder=_folder(project,attempt)
    request={'schema_version':1,'id':attempt,'signature':signature,'method':method,'cfg':cfg,
        'parent_snapshot':snapshot,'conformer_ids':list(context['opt']),
        'output_dir':str(output),'raw_dir':str(folder/'post')}
    preview={'status':'PLANNED','attempt':attempt,'method':method,'output_dir':str(output),
        'task_count':len(context['opt']),'quantum_jobs_to_submit':len(context['opt']),
        'conformer_ids':request['conformer_ids'],'reused_stages':['search','opt','sp','thermo'],
        'submitted_by_this_call':False,'resources':stage_resources(cfg,'property'),
        'resource_note':'TD CPU/memory inherited from the original project; changed basis/state count is not a performance benchmark'}
    return context,request,preview


def plan(project,functional,*,nstates=None,basis=None):
    return _proposal(Path(project).resolve(),functional,nstates,basis)[2]


def _task(project,request,conformer,index,folder):
    cfg=request['cfg'];resource=stage_resources(cfg,'property');cwd=common.project_path(project,folder)
    text=stages.gaussian_input(request['method']['route'],conformer['symbols'],conformer['coordinates_A'],
        charge=cfg['charge'],multiplicity=cfg['multiplicity'],cores=resource['cores'],memory_GB=resource['gaussian_mem_GB'],
        title='NEFlow '+request['id']+' '+conformer['id']+' TDDFT')
    stages._immutable(cwd/'input.gjf',text.encode())
    req=_folder(project,request['id'])/'request.json'
    return {'index':index,'tag':request['id']+'_'+conformer['id'],'conformer_id':conformer['id'],
        'functional_id':request['method']['id'],'functional_label':request['method']['label'],
        'workdir':str(cwd),'route':request['method']['route'],'source_conformer':conformer,
        'input_sha256':common.sha256(cwd/'input.gjf'),
        'inputs':stages._manifest([cwd/'input.gjf',req,project/'config.json',project/'structure.json'])}


def create(project,functional,*,nstates=None,basis=None,execute=False,backend=None):
    project=Path(project).resolve()
    if not execute:return plan(project,functional,nstates=nstates,basis=basis)
    with common.locked(project,'ecd_append'):
        context,request,preview=_proposal(project,functional,nstates,basis)
        if request is None:return preview
        folder=_folder(project,request['id'])
        if not preview.get('existing'):
            common.require_workspace(context['cfg'])
            if folder.exists():
                if (not preview.get('resume_creation') or (folder/'state.json').exists()
                        or (folder/'jobs').exists() or (folder/'slurm').exists()
                        or common.read_json(folder/'request.json')!=request):
                    raise common.NeedsReview('Unrecognized incomplete creation; preserve and inspect '+str(folder))
            stages._save_json(folder/'request.json',request)
            tasks=[_task(project,request,context['opt'][cid],i,folder/'tasks'/cid)
                   for i,cid in enumerate(request['conformer_ids'])]
            stages._save_json(folder/'tasks.json',tasks)
            _save(folder,{'schema_version':1,'status':'PREPARED','request_sha256':common.sha256(folder/'request.json'),
                'tasks_sha256':common.sha256(folder/'tasks.json'),'batches':[],'controllers':[], 'active_tasks':{}})
    return advance(project,request['id'],execute=True,backend=backend)


def _script(project,request,entry,*,controller=False,offline=False):
    cfg=request['cfg'];resource=stage_resources(cfg,'controller' if controller else 'property')
    root=Path(cfg['workspace_root']);q=shlex.quote;folder=_folder(project,request['id'])
    target=folder/'jobs'/(entry['token']+'.sbatch');logs=folder/'slurm';logs.mkdir(parents=True,exist_ok=True)
    cores=engine._positive(resource['cores'],'cores');memory=engine._positive(resource['slurm_mem_GB'],'memory')
    hours=engine._positive(resource['walltime_hours'],'walltime')
    if not float(cores).is_integer() or not float(hours).is_integer():raise common.WorkflowError('Invalid resources')
    partition=engine._safe_option(cfg['resources']['partition'],'partition')
    scheduler=cfg.get('scheduler',{})
    if scheduler.get('type','slurm')!='slurm' or scheduler.get('partition',partition)!=partition:
        raise common.WorkflowError('Slurm configuration differs')
    lines=['#!/bin/bash','#SBATCH --partition='+partition,'#SBATCH --nodes=1','#SBATCH --ntasks=1',
        '#SBATCH --cpus-per-task='+cores,'#SBATCH --mem='+memory+'G','#SBATCH --time='+str(int(float(hours)))+':00:00',
        '#SBATCH --output='+q(str(logs/(entry['token']+'-%A_%a.out'))),
        '#SBATCH --error='+q(str(logs/(entry['token']+'-%A_%a.err')))]
    for key in ('account','qos'):
        value=scheduler.get(key,cfg['resources'].get(key))
        if value is not None:lines.append('#SBATCH --'+key+'='+engine._safe_option(value,key))
    if not controller:lines.append(engine._directive(len(entry['indices']),cfg,offline))
    lines+=['set -euo pipefail','source '+q(str(root/'env.sh')),'export NEFLOW_ROOT='+q(str(root)),
        'export PYTHONPATH='+q(str(common.CORE_ROOT.resolve())),'export PYTHONDONTWRITEBYTECODE=1',
        'export PYTHONFAULTHANDLER=1','export OMP_NUM_THREADS='+cores,'export MKL_NUM_THREADS=1',
        'export OPENBLAS_NUM_THREADS=1','export OMP_STACKSIZE=500M','ulimit -s unlimited','cd '+q(str(project))]
    python=str(root/'envs/analysis/bin/python');runner=str(root/'_control/audited_run.py')
    if controller:
        command=[python,'-B','-m','neflow.cli','ecd-append-advance','--project',str(project),'--attempt',request['id'],
            '--execute','--controller-token',entry['token']]
        lines.append('exec '+shlex.join([python,'-B',runner,'--task',entry['token'],'--cwd',str(project),'--timeout','3500','--',*command]))
    else:
        scratch=Path(cfg.get('scratch_root',str(project/'scratch')))
        if not scratch.is_absolute() or any(p.is_symlink() for p in (scratch,*scratch.parents)):
            raise common.WorkflowError('Invalid scratch path')
        scratch=scratch/('neflow_'+hashlib.sha256(str(project).encode()).hexdigest()[:16])/request['id']
        lines+=['array_index=${SLURM_ARRAY_TASK_ID:?}','[[ "$array_index" =~ ^[0-9]+$ ]]',
            'task_ids=('+' '.join(map(str,entry['indices']))+')','idx=${task_ids[$array_index]}',
            'export NMR_ECD_SCRATCH='+q(str(scratch))+'/"${SLURM_ARRAY_JOB_ID}_${array_index}"','mkdir -p "$NMR_ECD_SCRATCH"']
        command=shlex.join([python,'-B','-m','neflow.cli','ecd-append-worker','--project',str(project),'--attempt',request['id']])
        lines.append('exec '+shlex.join([python,'-B',runner,'--task'])+' '+q(entry['token']+'_')+'"$idx"'+
            ' --cwd "$PWD" --timeout '+str(int(float(hours)*3600)-120)+' -- '+command+' --index "$idx"')
    stages._immutable(target,('\n'.join(lines)+'\n').encode())
    return target


def _submit(project,folder,request,state,entry,backend,controller=False):
    script=_script(project,request,entry,controller=controller,offline=getattr(backend,'offline',False))
    entry.update(status='SUBMITTING',script=str(script),script_sha256=common.sha256(script),submission_started=engine._now())
    _save(folder,state)
    try:
        job=engine._jobid(backend.submit(script,entry['token'],entry.get('dependencies',[])))
    except engine.SubmissionRejected as exc:
        entry.update(status='REJECTED',error=str(exc));state.update(status='NEEDS_ATTENTION',attention=str(exc));_save(folder,state);return False
    except Exception as exc:
        entry.update(status='SUBMISSION_UNKNOWN',error=str(exc));state.update(status='NEEDS_ATTENTION',attention='Submission outcome unknown; reconcile before another submit');_save(folder,state);return False
    entry.update(status='SUBMITTED',job_id=job);_save(folder,state);return True


def _reconcile(project,folder,state,entry,backend):
    if entry.get('status') not in {'SUBMITTING','SUBMISSION_UNKNOWN'}:return True
    try:matches=sorted({engine._jobid(j) for j in backend.reconcile(entry['token'])})
    except Exception as exc:matches=[];entry['reconciliation_error']=str(exc)
    if len(matches)!=1:
        state.update(status='NEEDS_ATTENTION',attention='Ambiguous submission; no duplicate job submitted: '+entry['token']);_save(folder,state);return False
    entry.update(status='SUBMITTED',job_id=matches[0]);_save(folder,state);return True


def _observed(entry,backend):
    if entry.get('status')=='REJECTED':return 'REJECTED'
    if not entry.get('job_id'):return 'UNKNOWN'
    value=engine.query_submitted_job(backend,entry)
    entry['observed']=value
    if value.get('query_errors') or any(engine._state(x) in engine.ACTIVE for x in value.get('queue_states',[])):
        return 'UNKNOWN' if value.get('query_errors') else 'RUNNING'
    return engine._state(value.get('state','UNKNOWN'))


def validate_td(project,request,task):
    stages._check_manifest(task['inputs']);receipt=stages._completed(project,task)
    if receipt is None:return None
    cwd=common.project_path(project,task['workdir']);log=cwd/'gaussian.log'
    if receipt.get('output_sha256')!=common.sha256(log) or receipt.get('input_sha256')!=task['input_sha256']:
        raise common.NeedsReview('Appended TD input/output checksum differs')
    _native_evidence(project,request,task,receipt)
    parsed=stages.gaussian.parse_gaussian(log,cclib_fallback=False)
    qc=stages.gaussian_qc(parsed,common.read_json(project/'structure.json'),request['cfg'],task,'property')
    if not qc['passed'] or receipt.get('qc',{}).get('passed') is not True:
        raise common.NeedsReview('Appended TD failed scientific validation: '+task['conformer_id'])
    count=int(re.search(r'NStates\s*=\s*(\d+)',task['route'],re.I).group(1))
    post.parse_td(log.read_text(errors='replace'),count,final_start_line=parsed['final_job_start_line'])
    return log,parsed


def _native_evidence(project,request,task,completed,*,allow_failed=False):
    """Read-only native execution provenance check, including its audit receipt."""
    cwd=common.project_path(project,task['workdir']);cfg=request['cfg']
    label=re.sub('[^A-Za-z0-9_-]','_','property_'+task['tag'])
    identity=hashlib.sha256((str(cwd)+'\0'+label).encode()).hexdigest()[:24]
    folder=common.project_path(project,'audit/native/'+identity)
    reqpath=folder/'request.json';req=common.read_json(reqpath)
    result=common.read_json(folder/'result.json');audit=common.read_json(folder/'audit_receipt.json')
    stdin=cwd/'input.gjf';stdout=cwd/'gaussian.log';stderr=cwd/'gaussian.stderr'
    expected_task=cfg['audit_task'][:65]+'_native_'+identity
    argv=[str(Path(cfg['workspace_root'])/'bin/gaussian16')]
    expected={'project':str(project.resolve()),'cwd':str(cwd),'argv':argv,'stdin':str(stdin),
        'stdin_sha256':common.sha256(stdin),'stdout':str(stdout),'stderr':str(stderr),'audit_task':expected_task,
        'result':str(folder/'result.json')}
    if any(req.get(k)!=v for k,v in expected.items()):raise common.NeedsReview('Native TD request identity changed')
    if result.get('request_sha256')!=common.sha256(reqpath) or (completed is not None and result!=completed.get('native')):
        raise common.NeedsReview('Native TD result is not the recorded execution')
    if not allow_failed and (type(result.get('exit_code')) is not int or result['exit_code']!=0 or result.get('timeout') is not False or result.get('failure')):
        raise common.NeedsReview('Native TD execution did not succeed')
    expected_result={'argv':argv,'stdout':str(stdout),'stderr':str(stderr),'input_sha256':expected['stdin_sha256'],'audit_task':expected_task}
    if any(result.get(k)!=v for k,v in expected_result.items()) or set(result.get('output_sha256',{}))!={str(stdout),str(stderr)}:
        raise common.NeedsReview('Native TD receipt identity differs')
    for name,digest in result['output_sha256'].items():
        if common.sha256(common.project_path(project,name))!=digest:raise common.NeedsReview('Native TD output changed')
    native=[str(Path(cfg['workspace_root'])/'envs/analysis/bin/python'),'-B','-m','neflow.native','--request',str(reqpath)]
    if (type(audit.get('exit_code')) is not int or (not allow_failed and (audit['exit_code']!=0 or audit.get('timeout') is not False))
            or audit.get('task_id')!=expected_task or audit.get('command_argv')!=native):
        raise common.NeedsReview('Native audit does not confirm this appended TD calculation')
    return result


def _reuse(project,request,task):
    completed=validate_td(project,request,task)
    if completed is not None:return completed
    # Only adopted original native evidence; this context categorically blocks launch.
    try:
        with common.reusable_native_only():stages._run_gaussian(project,'property',task,request['cfg'])
    except (common.WorkflowError,RuntimeError,OSError,ValueError):
        cwd=common.project_path(project,task['workdir'])
        label=re.sub('[^A-Za-z0-9_-]','_','property_'+task['tag'])
        identity=hashlib.sha256((str(cwd)+'\0'+label).encode()).hexdigest()[:24]
        native=common.project_path(project,'audit/native/'+identity)
        if (native/'result.json').is_file():
            # Real failure/QC rejection may be retried explicitly, but a damaged
            # request, output or audit must not silently become a new TD job.
            _native_evidence(project,request,task,None,allow_failed=True)
        return None
    return validate_td(project,request,task)


def _check_final(project,request,state):
    path=common.project_path(project,request['output_dir'])/'result.json'
    if common.sha256(path)!=state.get('result_sha256'):raise common.NeedsReview('Appended final result changed')
    result=common.read_json(path)
    if not result.get('complete') or not result.get('deliverable_sha256'):
        raise common.NeedsReview('Incomplete appended result')
    for name,digest in result['deliverable_sha256'].items():
        if common.sha256(common.project_path(project,name))!=digest:raise common.NeedsReview('Appended deliverable changed')
    branches=result.get('functional_results',[])
    if len(branches)!=1 or branches[0].get('id')!=request['method']['id'] or branches[0].get('route')!=request['method']['route']:
        raise common.NeedsReview('Appended final functional differs')
    checks={result['native_curve']:result['native_curve_sha256']}
    for branch in branches:
        checks.update({branch['native_curve']:branch['native_curve_sha256'],branch['transitions']:branch['transitions_sha256']})
        checks.update(branch.get('native_receipt',{}).get('output_sha256',{}))
    checks.update(result.get('native_receipt',{}).get('output_sha256',{}))
    for name,digest in checks.items():
        if common.sha256(common.project_path(project,name))!=digest:raise common.NeedsReview('Appended native rendering data changed')
    return result


def advance(project,attempt,execute=False,*,backend=None,controller_token=None):
    project=Path(project).resolve()
    initial=status(project,attempt)
    if initial['status']=='CREATION_INCOMPLETE':
        request=common.read_json(_folder(project,attempt)/'request.json');route=request['method']['route']
        basis=re.search(r'/([^\s]+)',route).group(1);nstates=int(re.search(r'NStates\s*=\s*(\d+)',route,re.I).group(1))
        return create(project,request['method']['id'],basis=basis,nstates=nstates,execute=execute,backend=backend)
    if not execute:
        _,request,state,tasks=_read(project,attempt)
        science.validate_snapshot(project,request['parent_snapshot'])
        out=_summary(request,state);out['quantum_jobs_to_submit']=0
        if state['status']=='COMPLETE':return out
        if any(x.get('status') in engine.UNCERTAIN for x in [*state['batches'],*state['controllers']] if not x.get('consumed')):
            out['attention']='Submission outcome requires reconciliation before any new task';return out
        backend=backend or engine.NativeSlurm(project)
        if state['batches'] and _observed(state['batches'][-1],backend) not in engine.FAILED|{'COMPLETED','REJECTED'}:return out
        if any(not c.get('consumed') and _observed(c,backend) not in engine.FAILED|{'COMPLETED','REJECTED'} for c in state['controllers']):return out
        missing=[t['conformer_id'] for t in tasks if validate_td(project,request,t) is None]
        out.update(quantum_jobs_to_submit=len(missing),missing_conformer_ids=missing)
        return out
    with common.locked(project,'ecd_append'):
        folder,request,state,tasks=_read(project,attempt)
        science.validate_snapshot(project,request['parent_snapshot'])
        common.require_workspace(request['cfg'])
        if state['status']=='COMPLETE':_check_final(project,request,state);return _summary(request,state)
        backend=backend or engine.NativeSlurm(project)
        if controller_token:
            matches=[c for c in state['controllers'] if c['token']==controller_token]
            if len(matches)!=1:raise common.NeedsReview('Unregistered ECD callback')
            if matches[0].get('consumed'):return _summary(request,state)
            matches[0]['consumed']=True;_save(folder,state)
        for entry in [*state['batches'],*state['controllers']]:
            if not entry.get('consumed') and not _reconcile(project,folder,state,entry,backend):return _summary(request,state)
        if state['batches']:
            observed=_observed(state['batches'][-1],backend)
            if observed not in engine.FAILED|{'COMPLETED','REJECTED'}:
                state.update(status='RUNNING' if observed in engine.ACTIVE else 'NEEDS_ATTENTION',attention=None if observed in engine.ACTIVE else 'Scheduler state unknown; nothing resubmitted')
                _ensure_controller(project,folder,request,state,backend);_save(folder,state);return _summary(request,state)
        native=[];missing=[]
        for task in tasks:
            value=_reuse(project,request,task)
            if value is None:missing.append(task['index'])
            native.append(value)
        if not missing:
            try:
                state['status']='AGGREGATING';_save(folder,state)
                result=science.finish(project,request,tasks,native)
                state.update(status='COMPLETE',attention=None,result_sha256=common.sha256(Path(request['output_dir'])/'result.json'))
                _save(folder,state);return _summary(request,state)
            except Exception as exc:
                state.update(status='NEEDS_ATTENTION',attention='Result generation failed: '+str(exc));_save(folder,state);raise
        if controller_token:
            state.update(status='NEEDS_ATTENTION',attention='TDDFT tasks need recovery: '+', '.join(tasks[i]['conformer_id'] for i in missing),failed_indices=missing)
            _save(folder,state);return _summary(request,state)
        # A live callback must not race manual retry/aggregation decisions.
        for controller in state['controllers']:
            if not controller.get('consumed') and _observed(controller,backend) not in engine.FAILED|{'COMPLETED','REJECTED'}:
                state.update(status='RUNNING',attention='Existing callback is pending; no duplicate submission');_save(folder,state);return _summary(request,state)
        if state['batches']:
            retry=len(state['batches'])
            for i in missing:
                t=_task(project,request,tasks[i]['source_conformer'],i,folder/'retries'/('r'+str(retry))/tasks[i]['conformer_id'])
                path=Path(t['workdir'])/'task.json';stages._save_json(path,t)
                state['active_tasks'][str(i)]={'file':str(path),'sha256':common.sha256(path)}
                tasks[i]=t
        token='nef_add_'+uuid.uuid4().hex[:24]
        entry={'token':token,'indices':missing,'status':'PREPARED','dependencies':[]}
        state['batches'].append(entry);state.update(status='SUBMITTING',attention=None);_save(folder,state)
        submitted=_submit(project,folder,request,state,entry,backend)
        if submitted:
            state['status']='RUNNING';_ensure_controller(project,folder,request,state,backend);_save(folder,state)
        out=_summary(request,state);out.update(submitted_by_this_call=submitted,quantum_jobs_submitted=len(missing) if submitted else 0)
        return out


def _ensure_controller(project,folder,request,state,backend):
    batch=state['batches'][-1]
    if not batch.get('job_id'):return
    current=[c for c in state['controllers'] if c.get('batch_token')==batch['token'] and not c.get('consumed')]
    for c in current:
        if c.get('status') in {'SUBMITTING','SUBMISSION_UNKNOWN'}:return
        if _observed(c,backend) not in engine.FAILED|{'COMPLETED','REJECTED'}:return
    # Exactly one current afterany callback; a terminated callback can be replaced.
    c={'token':'nef_add_ctl_'+uuid.uuid4().hex[:20],'batch_token':batch['token'],
       'status':'PREPARED','dependencies':[batch['job_id']]}
    state['controllers'].append(c);_save(folder,state)
    _submit(project,folder,request,state,c,backend,controller=True)


def _worker_allowed(state,index):
    matches=[b for b in state['batches'] if index in b['indices']]
    if not matches:raise common.NeedsReview('Worker is not part of a submitted addition')
    batch=matches[-1];jid=os.environ.get('SLURM_ARRAY_JOB_ID')
    if jid and str(batch.get('job_id'))!=jid:
        if not (batch.get('status') in {'SUBMITTING','SUBMISSION_UNKNOWN'} and os.environ.get('SLURM_JOB_NAME')==batch['token']):
            raise common.NeedsReview('Stale array worker cannot overwrite a retry')


def worker(project,attempt,index):
    project=Path(project).resolve()
    if isinstance(index,bool) or not isinstance(index,int) or index<0:raise common.WorkflowError('Invalid task index')
    with common.locked(project,'ecd_add_'+attempt+'_'+str(index)):
        _,request,state,tasks=_read(project,attempt)
        if index>=len(tasks):raise common.WorkflowError('Task index out of range')
        _worker_allowed(state,index)
        science.validate_snapshot(project,request['parent_snapshot']);common.require_workspace(request['cfg'])
        task=tasks[index];stages._check_manifest(task['inputs'])
        completed=validate_td(project,request,task)
        if completed is None:stages._run_gaussian(project,'property',task,request['cfg'])
        validate_td(project,request,task)
        return {'status':'COMPLETE','attempt':attempt,'index':index,'conformer_id':task['conformer_id']}
