"""ECD coverage review and audited, versioned postprocessing continuation.

This module never submits Gaussian/xTB jobs. Review exports accepted quantum
data and reports nonblocking spectral-coverage advice. A rendering submission
has durable intent and reconciliation before any retry; original config and
successful output versions stay immutable.
"""
from copy import deepcopy
from datetime import datetime, timezone
from pathlib import Path
import hashlib
import html
import json
import math
import re
import shlex

from . import common, engine, post, profiles


def _digest(value):
    return hashlib.sha256(json.dumps(value,sort_keys=True,ensure_ascii=False,allow_nan=False).encode()).hexdigest()


def _bytes(path, data):
    from .publication import immutable_bytes
    try:immutable_bytes(path,data,label='ECD artifact')
    except ValueError as exc:raise common.NeedsReview(str(exc)) from exc


def coverage_summary(datasets, parameters):
    """Worst-case bound across every retained conformer and functional.

    Two FWHM is a disclosed NEFlow screening heuristic, not a Gaussian error
    and not a claim that a TD spectrum has converged.
    """
    _,width,bounds=post._ecd_parameters({'ecd':parameters})
    details=[]
    for dataset in datasets:
        for row in dataset['conformers']:
            coverage=post.td_coverage(row['states'],width,bounds)
            details.append(dict(functional_id=dataset['id'],conformer_id=row['id'],
                                state_count=len(row['states']),**coverage))
    if not details: raise common.NeedsReview('No accepted TD transitions for coverage review')
    worst=min(details,key=lambda row:row['highest_excitation_eV'])
    usable=worst['highest_excitation_eV']-post.ECD_COVERAGE_FWHM*width
    recommendation=None
    if usable>0:
        lower=max(bounds[0],float(math.ceil(1239.8419843320026/usable+1e-9)))
        if lower<bounds[1]: recommendation=[lower,bounds[1]]
    passed=all(x['passed'] for x in details)
    return {'passed':passed,'parameters':deepcopy(parameters),
            'worst':worst,'details':details,'recommended_range_nm':recommendation,
            'criterion':'NEFlow conservative two-FWHM high-energy margin; not proof of TD-state convergence',
            'policy':'advisory','requires_user_choice':False,
            'excited_state_convergence_verified':False,
            'warning':None if passed else 'The available excited states fall below the high-energy margin of twice the FWHM. The spectrum retains the requested range. Missing transitions may affect the short-wavelength end.'}


def export_computation(project,cfg,structure,opt,sp,thermal,validated,populations,provenance):
    """Export accepted energies, both gauges, atom mapping and optimized geometry.

    Called only after all same-conformer native scientific validations in
    post.aggregate. Does not label missing curves or reports fully complete.
    """
    project=Path(project);folder=common.project_path(project,'results/computation')
    folder.mkdir(parents=True,exist_ok=True);datasets=[];sources={}
    for rel in ('config.json','structure.json','stages/opt/retained.json','stages/sp/result.json',
                'stages/property/result.json','stages/thermo/result.json'):
        path=common.project_path(project,rel);sources[str(path)]=common.sha256(path)
    for identifier in opt:
        for name in (opt[identifier]['opt_log'],sp[identifier]['log'],thermal[identifier]['stdout']):
            path=common.project_path(project,name);sources[str(path)]=common.sha256(path)
            for extra in ('completed.json','input.gjf','settings.ini'):
                p=path.parent/extra
                if p.is_file():sources[str(p)]=common.sha256(p)
    for method,native in validated:
        count=re.search(r'NStates\s*=\s*(\d+)',method['route'],re.I)
        if not count:raise common.NeedsReview('Explicit TD NStates is required')
        conformers=[]
        for identifier,(log,parsed) in zip(opt,native):
            rows=post.parse_td(log.read_text(encoding='utf-8',errors='replace'),int(count.group(1)),
                               final_start_line=parsed['final_job_start_line'])
            conformers.append({'id':identifier,'states':rows,'log':str(log),'log_sha256':common.sha256(log)})
            for path in (log,log.parent/'completed.json',log.parent/'input.gjf'):
                sources[str(path)]=common.sha256(path)
        datasets.append({'id':method['id'],'label':method['label'],'route':method['route'],'conformers':conformers})
    coverage=coverage_summary(datasets,cfg['ecd'])
    # A 1.4.1 coverage pause already wrote an immutable computation checkpoint.
    # Revalidate it against the freshly accepted native data instead of rewriting
    # historical coverage text/metadata and failing on the resulting hash change.
    previous=folder/'completed.json'
    if previous.is_file():
        record=common.read_json(previous)
        expected={'schema_version':1,'computation_complete':True,'complete':False,
                  'workflow':'ecd','original_parameters':cfg['ecd'],'datasets':datasets,
                  'populations':populations,'provenance':provenance,'sources':sources,
                  'population_sum':math.fsum(p['population'] for p in populations)}
        if any(record.get(key)!=value for key,value in expected.items()):
            raise common.NeedsReview('Accepted ECD computation snapshot differs from revalidated native results')
        hashes=record.get('deliverable_sha256',{})
        targets=[common.project_path(project,name) for name in record.get('deliverables',[])]
        legacy_readme='README_\u8ba1\u7b97\u6570\u636e.txt'
        readme_name=legacy_readme if any(p.name==legacy_readme for p in targets) else 'README_calculation_data.txt'
        required={'optimized_conformers.xyz','transitions_both_gauges.json','populations.json',
                  'conformer_energies.json','atom_mapping.json',readme_name,'report.html'}
        if (len(targets)!=len(required) or {p.name for p in targets}!=required
                or any(p.parent!=folder for p in targets)
                or set(hashes)!={str(p) for p in targets}):
            raise common.NeedsReview('Accepted ECD computation deliverable manifest is incomplete')
        for path in targets:
            if not path.is_file() or common.sha256(path)!=hashes[str(path)]:
                raise common.NeedsReview('Accepted ECD computation artifact changed: '+str(path))
        return record
    atoms=sorted(structure['atoms'],key=lambda a:a['original_id'])
    from . import xyz_helpers as xyz
    frames=[]
    for identifier in opt:
        row=opt[identifier];coords=row.get('coordinates_A')
        if coords is None:
            parsed=post.gaussian_helpers.parse_gaussian(row['opt_log'],cclib_fallback=False)
            coords=parsed.get('coordinates_A') or parsed.get('final_coordinates_A') or parsed.get('coordinates')
        if coords is None or len(coords)!=len(atoms):raise common.NeedsReview('Accepted optimized coordinates are absent')
        frames.append(xyz.XYZFrame(tuple(a['element'] for a in atoms),coords,identifier))
    coords_path=folder/'optimized_conformers.xyz';_bytes(coords_path,xyz.format_xyz(frames).encode('utf-8'))
    data_path=folder/'transitions_both_gauges.json';post._write_same(data_path,{'datasets':datasets,'provenance':provenance})
    pop_path=folder/'populations.json';post._write_same(pop_path,populations)
    energies_path=folder/'conformer_energies.json'
    post._write_same(energies_path,[dict(p,E_opt_hartree=opt[p['id']].get('energy_hartree'),
        E_SP_hartree=thermal[p['id']].get('electronic_energy_hartree',sp[p['id']].get('energy_hartree')),
        G_thermal_hartree=thermal[p['id']].get('G_thermal_hartree_printed'),
        minimum_frequency_cm1=min(opt[p['id']]['frequencies_cm1']) if opt[p['id']].get('frequencies_cm1') else None,
        opt_log=opt[p['id']]['opt_log'],sp_log=sp[p['id']]['log'],thermo_stdout=thermal[p['id']]['stdout']) for p in populations])
    mapping_path=folder/'atom_mapping.json';post._write_same(mapping_path,structure)
    notice=('The calculation data are complete. This record was saved before rendering the spectrum and final report.\n'
            'See result.json in the parent directory or the versioned reports under results/ecd_renders for the final status. This page preserves the original checkpoint.\n'
            'This directory contains the conformer energies and weights, raw transitions in both gauges, optimized coordinates and original atom numbering.\n'
            'Excited-state coverage is advisory. Valid data are plotted over the requested wavelength range.\n'
            'The high-energy margin of twice the FWHM is a conservative advisory. Check excited-state convergence separately from Gaussian termination and spectrum rendering.\n'
            'The original settings and quantum chemistry results remain available. Spectrum rendering changes can reuse the existing geometries and single-point energies.\n')
    readme=folder/'README_calculation_data.txt';_bytes(readme,notice.encode('utf-8-sig'))
    page=folder/'report.html'
    rows=''.join('<tr><td>'+html.escape(str(p['id']))+'</td><td>'+str(p['G_total_hartree'])+'</td><td>'+format(100*p['population'],'.6f')+'</td></tr>' for p in populations)
    content=('<!doctype html><meta charset="utf-8"><title>NEFlow ECD accepted data</title>'
             '<style>body{font:16px system-ui;max-width:960px;margin:40px auto;padding:0 24px;line-height:1.7;color:#173047}'
             'table{border-collapse:collapse}td,th{padding:8px 20px;border-bottom:1px solid #dce5ec}pre{white-space:pre-wrap}</style>'
             '<h1>ECD calculation data are complete</h1><p><strong>This page records the checkpoint before spectrum and final report generation. See the current result manifest for the delivery status.</strong></p><pre>'+html.escape(notice)+'</pre>'
             '<h2>Original spectrum range and coverage check</h2><pre>'+html.escape(json.dumps(coverage,ensure_ascii=False,indent=2))+'</pre>'
             '<h2>Conformer energies and populations</h2><table><tr><th>Conformer</th><th>G / Hartree</th><th>Population (%)</th></tr>'+rows+'</table>'
             '<h2>Download data</h2><p><a href="transitions_both_gauges.json">All raw transitions (length and velocity gauges)</a> · '
             '<a href="optimized_conformers.xyz">Optimized coordinates</a> · <a href="atom_mapping.json">Atom numbering and connectivity</a> · '
             '<a href="populations.json">Conformer weights</a> · <a href="conformer_energies.json">Conformer electronic energies and thermal corrections</a></p>')
    _bytes(page,content.encode('utf-8'))
    paths=[coords_path,data_path,pop_path,energies_path,mapping_path,readme,page]
    record={'schema_version':1,'computation_complete':True,'complete':False,'workflow':'ecd',
            'spectral_delivery_status_at_export':'PENDING','original_parameters':deepcopy(cfg['ecd']),
            'datasets':datasets,'coverage':coverage,'populations':populations,
            'population_sum':math.fsum(p['population'] for p in populations),'provenance':provenance,
            'sources':sources,'deliverables':[str(p) for p in paths],
            'deliverable_sha256':{str(p):common.sha256(p) for p in paths}}
    post._write_same(folder/'completed.json',record)
    return record


def review(project):
    project,cfg,state=engine._load(project)
    if cfg['workflow']!='ecd':raise common.NeedsReview('ECD review requires an ECD project')
    if any(v.get('status')!='COMPLETE' for v in state['stages'].values()):
        raise common.NeedsReview('Finish or recover scientific stages before ECD spectrum review')
    computation=post.aggregate(project,computation_only=True)
    for name,expected in {**computation['sources'],**computation['deliverable_sha256']}.items():
        if common.sha256(common.project_path(project,name))!=expected:
            raise common.NeedsReview('Accepted ECD computation source changed: '+name)
    coverage=coverage_summary(computation['datasets'],cfg['ecd'])
    return {'status':'READY',
            'workflow_status':state['status'],'computation_complete':True,
            'manifest':str(project/'results/computation/completed.json'),
            'manifest_sha256':common.sha256(project/'results/computation/completed.json'),
            'coverage':coverage,'original_parameters':deepcopy(cfg['ecd']),
            'current_completed_rendering_parameters':deepcopy(state.get('result',{}).get('rendering_parameters')),
            'quantum_jobs_submitted':0,'postprocessing_jobs_submitted':0}


def supplementary_plan(project,nstates):
    """Describe a bounded explicit TD extension; never submit hidden work."""
    info=review(project);cfg=common.load_config(project)
    if isinstance(nstates,bool) or not isinstance(nstates,int) or not 1<=nstates<=200:
        raise common.WorkflowError('Supplementary state count must be an integer between1 and200')
    datasets=common.read_json(info['manifest'])['datasets'];jobs=[]
    for method in datasets:
        old=int(re.search(r'NStates\s*=\s*(\d+)',method['route'],re.I).group(1))
        if nstates<=old:raise common.WorkflowError('Supplementary TD count must exceed every existing state count')
        route=re.sub(r'(NStates\s*=\s*)\d+',lambda m:m.group(1)+str(nstates),method['route'],flags=re.I)
        for row in method['conformers']:
            jobs.append({'functional_id':method['id'],'conformer_id':row['id'],'route':route,
                         'reuse':'accepted optimized geometry; existing SP/Shermo weights unchanged'})
    return {'status':'PLAN_ONLY','reason':'Additional TD states need a separately confirmed resource and submission plan',
            'requested_nstates':nstates,'jobs':jobs,'job_count':len(jobs),
            'original_config_modified':False,'quantum_jobs_submitted':0,'requires_explicit_submission':True}


def _script(project,cfg,identifier):
    root=Path(cfg['workspace_root']);python=root/'envs/analysis/bin/python';q=shlex.quote
    scheduler=cfg.get('scheduler',{});resources=cfg['resources']
    part=engine._safe_option(scheduler.get('partition',resources['partition']),'partition')
    folder=common.project_path(project,'audit/ecd_renders/'+identifier);folder.mkdir(parents=True,exist_ok=True)
    lines=['#!/bin/bash','#SBATCH --partition='+part,'#SBATCH --nodes=1','#SBATCH --ntasks=1',
           '#SBATCH --cpus-per-task=1','#SBATCH --mem=2G','#SBATCH --time=01:00:00',
           '#SBATCH --output='+q(str(folder/'slurm-%j.out')),'#SBATCH --error='+q(str(folder/'slurm-%j.err'))]
    for key in ('account','qos'):
        value=scheduler.get(key,resources.get(key))
        if value:lines.append('#SBATCH --'+key+'='+engine._safe_option(value,key))
    lines+=['set -euo pipefail','source '+q(str(root/'env.sh')),'export NEFLOW_ROOT='+q(str(root)),
            'export PYTHONPATH='+q(str(common.CORE_ROOT.resolve())),'export PYTHONDONTWRITEBYTECODE=1',
            'export OMP_NUM_THREADS=1','export MKL_NUM_THREADS=1','export OPENBLAS_NUM_THREADS=1',
            'cd '+q(str(project))]
    action=[str(python),'-B','-m','neflow.cli','ecd-finish-worker','--project',str(project),'--attempt',identifier]
    lines.append('exec '+shlex.join([str(python),'-B',str(root/'_control/audited_run.py'),'--task',
                 cfg['audit_task'][:50]+'_ecd_'+identifier[:20],'--cwd',str(project),'--timeout','3500','--',*action]))
    script=folder/'finish.sbatch';_bytes(script,('\n'.join(lines)+'\n').encode('utf-8'));return script


def _validate_version(project,cfg,state,manifest,expected=None):
    manifest=common.project_path(project,manifest)
    if expected is not None and common.sha256(manifest)!=expected:
        raise common.NeedsReview('Retained ECD rendering manifest changed')
    result=common.read_json(manifest)
    candidate=deepcopy(state)
    candidate.update(status='COMPLETE',result=result,result_manifest_sha256=common.sha256(manifest))
    candidate.pop('attention',None)
    engine._validate_final_result(project,cfg,candidate,manifest_path=manifest)
    return result,candidate


def _commit_render(project,cfg,state,folder,receipt):
    """Finish a durable publication intent; no plotting/native invocation here."""
    prepared=common.read_json(folder/'prepared_commit.json')
    if prepared['request_sha256']!=receipt['request_sha256']:
        raise common.NeedsReview('ECD publication intent belongs to another rendering request')
    manifest=common.project_path(project,prepared['result_manifest'])
    result,candidate=_validate_version(project,cfg,state,manifest,prepared['result_manifest_sha256'])
    receipt.update(status='COMMITTING');common.atomic_json(folder/'submission.json',receipt)
    canonical=project/'results/result.json'
    # A newer, already valid COMPLETE result is preserved; this rendering is
    # still available as its own immutable version. Otherwise publication may
    # resume after either side of the manifest/state commit boundary.
    preserve_primary=state.get('status')=='COMPLETE'
    if not preserve_primary:
        current=common.sha256(canonical) if canonical.exists() else None
        expected=prepared['result_manifest_sha256'];previous=prepared['canonical_before_sha256']
        if current not in (previous,expected):
            raise common.NeedsReview('Canonical result changed during interrupted ECD publication')
        if canonical.exists() and current!=expected:
            _bytes(folder/('previous_result_'+current+'.json'),canonical.read_bytes())
        common.atomic_json(canonical,result)
        # Validate again against the actual canonical bytes before state commit.
        engine._validate_final_result(project,cfg,candidate)
        engine._save(project,candidate)
        state.clear();state.update(candidate)
    receipt.update(status='COMPLETE',result_manifest=str(manifest),result_manifest_sha256=common.sha256(manifest),
                   quantum_jobs_submitted=0,original_completed_result_preserved=bool(prepared['was_complete'] or preserve_primary))
    common.atomic_json(folder/'submission.json',receipt)
    common.event(project,{'type':'ecd_versioned_render_complete','attempt_id':receipt['id'],
                         'result_manifest':str(manifest),'quantum_jobs_submitted':0})
    return result


def request(project, fwhm=None, range_nm=None, *, execute=False, backend=None, retry=False):
    project=Path(project).resolve()
    with common.locked(project,'ecd_render_request'):
        info=review(project);cfg=common.load_config(project)
        params=deepcopy(cfg['ecd'])
        if fwhm is not None:params['fwhm_eV']=fwhm
        if range_nm is not None:params['range_nm']=list(range_nm)
        datasets=common.read_json(info['manifest'])['datasets']
        coverage=coverage_summary(datasets,params)
        intent={'schema_version':1,'config_sha256':common.sha256(project/'config.json'),
                'computation_sha256':info['manifest_sha256'],'parameters':params,
                'original_parameters':deepcopy(cfg['ecd']),'quantum_jobs_submitted':0}
        identifier='render_'+_digest(intent)[:20]
        folder=common.project_path(project,'audit/ecd_renders/'+identifier);folder.mkdir(parents=True,exist_ok=True)
        post._write_same(folder/'request.json',intent)
        journal=folder/'submission.json';backend=backend or engine.NativeSlurm(project)
        state=common.read_json(journal) if journal.exists() else {'status':'PLANNED','id':identifier,
            'request_sha256':common.sha256(folder/'request.json'),'postprocessing_jobs_submitted':0,'submissions':[]}
        if state['request_sha256']!=common.sha256(folder/'request.json'):raise common.NeedsReview('Rendering request changed')
        if state['status'] in ('SUBMITTING','SUBMISSION_UNKNOWN'):
            found=backend.reconcile(state['token'])
            if len(found)!=1:raise common.NeedsReview('Rendering submission outcome is uncertain; do not repeat submission')
            state.update(status='SUBMITTED',job_id=found[0]);state['submissions'][-1]['job_id']=found[0];common.atomic_json(journal,state)
        if state['status'] in ('SUBMITTED','RUNNING','COMMITTING'):
            observed=engine.query_submitted_job(backend,state)
            # Check the latest journal after querying Slurm.
            # A worker may have committed its journal while the scheduler query
            # was in flight. Never overwrite that newer COMPLETE receipt.
            latest=common.read_json(journal)
            if latest.get('job_id')!=state.get('job_id') or latest.get('status')!=state.get('status'):
                state=latest
            if state['status'] in ('SUBMITTED','RUNNING','COMMITTING'):
                terminal=observed.get('state') in engine.FAILED|{'COMPLETED'}
                if terminal:
                    state.update(status='FAILED',observed=observed,
                        error='Slurm job ended without a finalized rendering receipt; accepted outputs are retained',
                        recoverable_commit=(folder/'prepared_commit.json').is_file())
                    common.atomic_json(journal,state)
                else:
                    return dict(state,observed=observed,quantum_jobs_submitted=0)
        if state['status']=='COMPLETE':
            _validate_version(project,cfg,{},state['result_manifest'],state['result_manifest_sha256'])
            return dict(state,quantum_jobs_submitted=0)
        if state['status']=='FAILED' and not retry:return dict(state,quantum_jobs_submitted=0,retry_requires_explicit_choice=True)
        if len(state['submissions'])>=3:raise common.NeedsReview('Rendering retry limit3 reached; inspect the retained evidence')
        if state['status']=='FAILED' and retry:
            observed=engine.query_submitted_job(backend,state)
            # Retry only after the tracked job ended.
            if observed.get('state') not in engine.FAILED|{'COMPLETED'}:
                raise common.NeedsReview('Previous rendering job is still active or unknown; reconcile before retry')
            common.atomic_json(folder/('failed_attempt_'+str(len(state['submissions']))+'.json'),state)
        if not execute:return dict(state,parameters=params,coverage=coverage,quantum_jobs_submitted=0,additional_compute={'cores':1,'memory_GB':2,'walltime_hours':1})
        script=_script(project,cfg,identifier)
        state.update(status='SUBMITTING',token=engine._new_token(project,'ecdplot'),script=str(script),
                     script_sha256=common.sha256(script),postprocessing_jobs_submitted=len(state['submissions'])+1)
        state['submissions'].append({'token':state['token'],'time':datetime.now(timezone.utc).isoformat()})
        common.atomic_json(journal,state)
        try:job=backend.submit(script,state['token'],[])
        except engine.SubmissionRejected as exc:
            state.update(status='REJECTED',error=str(exc));common.atomic_json(journal,state);raise
        except Exception as exc:
            state.update(status='SUBMISSION_UNKNOWN',error=str(exc));common.atomic_json(journal,state);raise
        state.update(status='SUBMITTED',job_id=job);state['submissions'][-1]['job_id']=job;common.atomic_json(journal,state)
        return dict(state,parameters=params,coverage=coverage,quantum_jobs_submitted=0)


def worker(project,attempt_id):
    if not re.fullmatch(r'render_[a-f0-9]{20}',str(attempt_id)):raise common.WorkflowError('Invalid ECD rendering request identity')
    project=Path(project).resolve()
    with common.locked(project,'workflow'):
        project,cfg,state=engine._load(project)
        folder=common.project_path(project,'audit/ecd_renders/'+attempt_id)
        req=common.read_json(folder/'request.json');journal=folder/'submission.json'
        receipt=common.read_json(journal)
        if receipt['request_sha256']!=common.sha256(folder/'request.json') or req['config_sha256']!=common.sha256(project/'config.json'):
            raise common.NeedsReview('Frozen rendering request or original configuration changed')
        if receipt.get('script_sha256')!=common.sha256(folder/'finish.sbatch'):
            raise common.NeedsReview('Rendering job script changed after submission')
        if receipt['status']=='COMPLETE':
            result,_=_validate_version(project,cfg,state,receipt['result_manifest'],receipt['result_manifest_sha256'])
            return result
        if any(v.get('status')!='COMPLETE' for v in state['stages'].values()):raise common.NeedsReview('ECD scientific stages are not all complete')
        snapshot=post.aggregate(project,computation_only=True)
        if req['computation_sha256']!=common.sha256(project/'results/computation/completed.json'):
            raise common.NeedsReview('Accepted ECD computation changed after rendering selection')
        if (folder/'prepared_commit.json').is_file():
            try:return _commit_render(project,cfg,state,folder,receipt)
            except Exception as exc:
                receipt.update(status='FAILED',error=type(exc).__name__+': '+str(exc),quantum_jobs_submitted=0,
                               recoverable_commit=True)
                common.atomic_json(journal,receipt);raise
        version=attempt_id+'_v'+str(len(receipt.get('submissions',[])) or 1)
        destination=common.project_path(project,'results/ecd_renders/'+version)
        # A failed native attempt has immutable receipts and cannot be silently
        # invoked again in its old workdir. Use a fresh version, while reusing
        # each earlier successfully committed functional curve independently.
        caches={};methods=profiles.property_methods(cfg)
        original_raw=project/'stages/post'
        for method in methods:
            raw=original_raw if len(methods)==1 else original_raw/method['id']
            cache=raw/'rendered.json'
            if cache.is_file() and common.read_json(cache).get('request',{}).get('parameters')==req['parameters']:
                caches[method['id']]=str(raw)
        for n in range(1,len(receipt.get('submissions',[]))):
            previous=common.project_path(project,'stages/post/ecd_renders/'+attempt_id+'_v'+str(n))
            for method in methods:
                raw=previous if len(methods)==1 else previous/method['id']
                if (raw/'rendered.json').is_file():caches[method['id']]=str(raw)
        receipt.update(status='RUNNING');common.atomic_json(journal,receipt)
        try:
            result=post.aggregate(project,rendering_override=req['parameters'],attempt_id=version,
                                  output_dir=destination,rendering_caches=caches,
                                  reuse_original_native=req['parameters']==cfg['ecd'])
            manifest=destination/'result.json'
            # Validate the version before replacing any canonical bytes; then
            # persist enough intent to finish after either publication write.
            _validate_version(project,cfg,state,manifest)
            canonical=project/'results/result.json'
            post._write_same(folder/'prepared_commit.json',{'schema_version':1,
                'request_sha256':receipt['request_sha256'],'result_manifest':str(manifest),
                'result_manifest_sha256':common.sha256(manifest),'was_complete':state.get('status')=='COMPLETE',
                'canonical_before_sha256':common.sha256(canonical) if canonical.exists() else None})
            return _commit_render(project,cfg,state,folder,receipt)
        except Exception as exc:
            receipt.update(status='FAILED',error=type(exc).__name__+': '+str(exc),quantum_jobs_submitted=0)
            common.atomic_json(journal,receipt);raise
