"""Complete, explicit post-optimization duplicate review and continuation.

All geometry/energy evidence comes from checksum-bound accepted opt outputs.
No routine here executes a quantum program. Decisions are recorded before the
existing audited engine is allowed to continue the retained ensemble.
"""
from copy import deepcopy
from datetime import datetime, timezone
from pathlib import Path
import csv
import hashlib
import html
import io
import json
import math
import re

import numpy as np
from . import common, engine, gaussian_helpers, publication, stages, xyz_helpers as xyz


def _digest(value):
    return hashlib.sha256(json.dumps(value,sort_keys=True,ensure_ascii=False,
                                   allow_nan=False).encode('utf-8')).hexdigest()


def _now():
    return datetime.now(timezone.utc).isoformat()


def _context(project):
    """Recheck every opt result; a stale screen is never authority to merge."""
    from . import recovery
    project,cfg,state=engine._load(project)
    reference=stages._reference(project)
    tasks=stages._existing_tasks(project,'opt')
    if not tasks:raise common.NeedsReview('Prepare the optimization tasks before starting duplicate review.')
    manifest=project/'stages/opt/tasks.json';entry=state['stages']['opt']
    if entry.get('tasks_sha256') and entry['tasks_sha256']!=common.sha256(manifest):
        raise common.NeedsReview('The optimization task list changed. Previous duplicate review decisions no longer apply.')
    sources=stages._manifest([project/'config.json',project/'structure.json',manifest])
    rows=[]
    for task in tasks:
        receipt=stages._completed(project,task)
        if receipt is None or receipt.get('qc',{}).get('passed') is not True:
            raise common.NeedsReview('Some optimization results have yet to pass native quality checks: '+task['tag'])
        cwd=Path(task['workdir']);native=recovery._native_record(project,cwd)
        if native.get('kind')!='successful':
            raise common.NeedsReview('The optimization lacks valid native audit evidence for reuse: '+task['tag'])
        request=common.read_json(native['request'])
        if (request.get('argv')!=[str(Path(cfg['workspace_root'])/'bin/gaussian16')]
                or Path(request.get('stdin','')).resolve()!=(cwd/'input.gjf').resolve()
                or Path(request.get('stdout','')).resolve()!=(cwd/'gaussian.log').resolve()):
            raise common.NeedsReview('The native optimization invocation differs from the frozen Gaussian input: '+task['tag'])
        parsed=gaussian_helpers.parse_gaussian(cwd/'gaussian.log',cclib_fallback=False)
        qc=stages.gaussian_qc(parsed,reference,cfg,task,'opt')
        if not qc['passed']:
            raise common.NeedsReview('The optimization failed scientific checks: '+task['tag']+'. '+'. '.join(qc['issues']))
        label=task.get('conformer_id',task['tag'])
        if not re.fullmatch(r'[A-Za-z][A-Za-z0-9_-]*',label):raise common.NeedsReview('Invalid conformer ID')
        rows.append({'id':label,'energy_hartree':parsed['final_scf_energy_hartree'],
                     'symbols':parsed['elements'],'coordinates_A':parsed['final_coordinates_A'],
                     'frequencies_cm1':parsed['frequencies_cm1'],
                     'opt_log':str(cwd/'gaussian.log'),'opt_log_sha256':common.sha256(cwd/'gaussian.log')})
        sources.update(receipt['inputs']);sources.update(receipt['outputs'])
        sources[str(cwd/'completed.json')]=common.sha256(cwd/'completed.json')
        for key in ('request','result'):
            path=common.project_path(project,native[key]);sources[str(path)]=common.sha256(path)
        audit=Path(native['request']).with_name('audit_receipt.json');sources[str(audit)]=common.sha256(audit)
    if len({r['id'] for r in rows})!=len(rows):raise common.NeedsReview('Duplicate original conformer IDs')
    raw=stages.duplicate_review(rows,reference,cfg['selection'])
    binding={'schema_version':1,'config_sha256':common.sha256(project/'config.json'),
             'structure_sha256':common.sha256(project/'structure.json'),
             'tasks_sha256':common.sha256(manifest),'selection':deepcopy(cfg['selection']),
             'source_signature':raw['source_signature'],'sources':sources}
    return project,cfg,state,reference,rows,raw,binding,_digest(binding)


def validate_decision_binding(project,cfg,tasks,conformers,decisions):
    """Used by opt collection before accepting the new decision envelope."""
    if not decisions.get('binding_signature'):return  # historical manual format
    binding=decisions.get('binding',{})
    expected={'config_sha256':common.sha256(Path(project)/'config.json'),
              'structure_sha256':common.sha256(Path(project)/'structure.json'),
              'tasks_sha256':common.sha256(Path(project)/'stages/opt/tasks.json'),
              'selection':cfg['selection'],'source_signature':decisions['source_signature']}
    if _digest(binding)!=decisions['binding_signature'] or any(binding.get(k)!=v for k,v in expected.items()):
        raise common.NeedsReview('The configuration, atom mapping, or thresholds bound to the duplicate decisions changed.')
    stages._check_manifest(binding['sources'])
    for task in tasks:
        completion=Path(task['workdir'])/'completed.json'
        if binding['sources'].get(str(completion))!=common.sha256(completion):
            raise common.NeedsReview('The duplicate decisions do not cover the current optimization completion records.')
    if set(decisions.get('evidence',{}))!={'html','svg','xyz','csv','json'}:
        raise common.NeedsReview('The duplicate review evidence manifest is incomplete.')
    for key,name in decisions['evidence'].items():
        path=common.project_path(project,name)
        if common.sha256(path)!=decisions.get('evidence_sha256',{}).get(key):
            raise common.NeedsReview('A duplicate review evidence file changed: '+key)


def _groups(rows,raw):
    neighbors={r['id']:set() for r in rows}
    for pair in raw['all_pair_comparisons']:
        if pair['requires_review']:
            a,b=pair['conf_ids'];neighbors[a].add(b);neighbors[b].add(a)
    known={r['id']:r for r in rows};seen=set();groups=[]
    for key in sorted(neighbors):
        if key in seen or not neighbors[key]:continue
        stack=[key];members=set()
        while stack:
            current=stack.pop()
            if current in members:continue
            members.add(current);stack.extend(neighbors[current]-members)
        seen.update(members);ids=sorted(members)
        representative=min(ids,key=lambda i:(known[i]['energy_hartree'],i))
        pairs=[p for p in raw['all_pair_comparisons'] if set(p['conf_ids'])<=members]
        lookup={frozenset(p['conf_ids']):p for p in pairs}
        direct=all(lookup[frozenset((i,representative))]['merge_supported'] for i in ids if i!=representative)
        groups.append({'id':'G'+str(len(groups)+1),'conformer_ids':ids,'pairs':pairs,
                       'recommended_representative':representative,'merge_supported':direct,
                       'recommendation_reason':'Lowest accepted optimization electronic energy. Ties are resolved by the original conformer ID',
                       'identity_note':'A merge requires direct evidence from fixed atom mapping geometry and electronic energy. Distance invariants and frequency similarity are used for screening only'})
    return groups


def group_choices(info,group_id,action,representative=None,reason=''):
    group=next((g for g in info['groups'] if g['id']==group_id),None)
    if group is None:raise common.WorkflowError('The conformer group ID is absent from this review.')
    if action not in ('merge','retain_both'):raise common.WorkflowError('Choose Merge or confirm that the conformers are distinct and retain them.')
    representative=representative or group['recommended_representative']
    if representative not in group['conformer_ids']:raise common.WorkflowError('The representative is outside the selected group.')
    if action=='merge':
        lookup={frozenset(p['conf_ids']):p for p in group['pairs']}
        if any(not lookup[frozenset((i,representative))]['merge_supported']
               for i in group['conformer_ids'] if i!=representative):
            raise common.NeedsReview('A direct merge requires fixed atom mapping evidence between every member and its final representative.')
    ordered=[representative]+[i for i in sorted(group['conformer_ids']) if i!=representative]
    rank={v:i for i,v in enumerate(ordered)}
    choices=[]
    for pair in group['pairs']:
        if not pair['requires_review']:continue
        row={'conf_ids':pair['conf_ids'],'action':action,
             'reason':reason.strip() or ('The user confirmed the fixed atom mapping geometry, energy, and group evidence before merging' if action=='merge'
                                        else 'The user reviewed the evidence, confirmed distinct conformers, and retained both')}
        if action=='merge':row['representative']=min(pair['conf_ids'],key=lambda i:rank[i])
        choices.append(row)
    return choices


def _normalize(rows,raw,reference,cfg,choices,reviewer,allow_partial=False):
    if not isinstance(reviewer,str) or not reviewer.strip():raise common.WorkflowError('Record the decision source or reviewer.')
    if not isinstance(choices,list):raise common.WorkflowError('Duplicate decisions must be a list.')
    normalized=[]
    for item in choices:
        if not isinstance(item,dict):raise common.WorkflowError('Invalid duplicate conformer decision')
        ids=item.get('conf_ids',[])
        if len(ids)!=2 or not all(isinstance(i,str) for i in ids):raise common.WorkflowError('Two conformer IDs are required.')
        row={'conf_ids':sorted(ids),'action':item.get('action'),'reason':str(item.get('reason','')).strip(),
             'reviewed_by':reviewer.strip()}
        if row['action']=='merge':row['representative']=item.get('representative')
        if not row['reason']:raise common.WorkflowError('Record the reason for merging or retaining the conformers.')
        normalized.append(row)
    normalized.sort(key=lambda x:x['conf_ids'])
    checked=stages.duplicate_review(rows,reference,cfg['selection'],
                   {'source_signature':raw['source_signature'],'decisions':normalized})
    if not allow_partial and not checked['complete']:raise common.NeedsReview('Review the remaining groups or save a draft.')
    return normalized,checked


def _overlay(rows,groups,reference):
    known={r['id']:r for r in rows};panels=groups or [{'id':'All conformers','conformer_ids':list(known),
                                                  'recommended_representative':rows[0]['id']}]
    height=max(500,500*len(panels));parts=[f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1100 {height}">',
             '<style>text{font:13px sans-serif}line{stroke-width:1.6}circle{r:3}</style>']
    colors=['#2563eb','#dc2626','#059669','#9333ea','#c2410c']
    for n,group in enumerate(panels):
        base=known[group['recommended_representative']];center=np.array(base['coordinates_A'])
        projected=[]
        for identifier in group['conformer_ids']:
            row=known[identifier];coords=np.array(row['coordinates_A'])
            _,transform=xyz.kabsch_rmsd(coords,center,symbols=row['symbols'],return_transform=True)
            aligned=coords@np.array(transform['rotation'])+np.array(transform['translation'])
            projected.append((identifier,aligned))
        allcoords=np.concatenate([x[:,0:2] for _,x in projected]);low=allcoords.min(axis=0);span=np.maximum(allcoords.max(axis=0)-low,1)
        scale=min(940/span[0],370/span[1]);offset=500*n
        parts.append(f'<text x="25" y="{offset+25}" font-weight="bold">{html.escape(group["id"])} — XY projection after alignment with fixed atom mapping. Use the 3D coordinates to assess chirality.</text>')
        for j,(identifier,coords) in enumerate(projected):
            color=colors[j%len(colors)];points=[(65+(c[0]-low[0])*scale,offset+75+(span[1]-(c[1]-low[1]))*scale) for c in coords]
            parts.append(f'<text x="{25+j*160}" y="{offset+49}" fill="{color}">{html.escape(identifier)}</text>')
            for bond in reference.get('bonds',[]):
                a,b=points[bond['a']-1],points[bond['b']-1]
                parts.append(f'<line x1="{a[0]:.3f}" y1="{a[1]:.3f}" x2="{b[0]:.3f}" y2="{b[1]:.3f}" stroke="{color}" opacity=".5"/>')
            for atom,(x,y) in zip(reference['atoms'],points):
                label=html.escape(atom['element']+str(atom['original_id']))
                parts.append(f'<circle cx="{x:.3f}" cy="{y:.3f}" fill="{color}"><title>{html.escape(identifier)} {label}</title></circle>')
                if j==0:parts.append(f'<text x="{x+4:.3f}" y="{y-4:.3f}">{label}</text>')
    parts.append('</svg>');return ''.join(parts)


def _export(project,reference,rows,raw,binding,signature,groups):
    folder=common.project_path(project,'stages/opt/duplicate_evidence/'+signature[:24]);folder.mkdir(parents=True,exist_ok=True)
    data={'schema_version':1,'signature':signature,'binding':binding,'conformers':rows,
          'groups':groups,'review':raw,'native_opt_complete':True,'decision_status':'EVIDENCE_ONLY'}
    def write(name,value):
        path=folder/name;publication.immutable_bytes(path,value);return str(path)
    json_path=write('review.json',(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False)+'\n').encode('utf-8'))
    frames=[xyz.XYZFrame(tuple(r['symbols']),r['coordinates_A'],r['id']+'; original atom IDs; Energy '+str(r['energy_hartree'])) for r in rows]
    xyz_path=write('conformers.xyz',xyz.format_xyz(frames).encode('utf-8'))
    for row,frame in zip(rows,frames):write(row['id']+'.xyz',xyz.format_xyz([frame]).encode('utf-8'))
    fields=['conformer_a','conformer_b','energy_gap_kcal_mol','fixed_map_nonmethyl_rmsd_A','heavy_rmsd_A',
            'element_pair_sorted_heavy_distance_rmsd_A','max_frequency_difference_cm1','requires_review','merge_supported']
    stream=io.StringIO();writer=csv.DictWriter(stream,fieldnames=fields);writer.writeheader()
    for pair in raw['all_pair_comparisons']:
        writer.writerow({'conformer_a':pair['conf_ids'][0],'conformer_b':pair['conf_ids'][1],
                         **{key:pair[key] for key in fields[2:]}})
    csv_path=write('pairs.csv',stream.getvalue().encode('utf-8-sig'))
    svg_path=write('numbered_overlay.svg',_overlay(rows,groups,reference).encode('utf-8'))
    items=''.join('<tr><td class="identifier">'+html.escape(r['id'])+'</td><td class="number">'+format(r['energy_hartree'],'.12f')+'</td><td class="coordinate"><a href="'+html.escape(r['id'])+'.xyz">XYZ</a></td><td class="source-path">'+html.escape(r['opt_log'])+'</td></tr>' for r in rows)
    def number(value):
        return format(value,'.6g') if isinstance(value,(int,float)) and math.isfinite(value) else 'Not available'
    comparison=[]
    for group in groups:
        supported=group['merge_supported']
        recommendation=('The fixed-ID comparison supports a merge after confirmation in the wizard.' if supported
                        else 'Review pairs individually in the wizard or confirm distinct conformers and retain them. The evidence is insufficient for merging the entire group.')
        comparison.append('<section class="group"><h3>'+html.escape(group['id'])+' · '+str(len(group['conformer_ids']))+' conformers</h3><p class="recommendation">Recommended representative: <strong>'+html.escape(group['recommended_representative'])+'</strong>. '+html.escape(group['recommendation_reason'])+'. </p><p>'+recommendation+' All original files are retained. Use the wizard to act on the evidence.</p>')
        comparison.append('<table class="pair-table"><thead><tr><th>Conformer pair</th><th>Energy gap / kcal·mol⁻¹</th><th>Fixed atom mapping RMSD / Å</th><th>Heavy-atom RMSD / Å</th><th>Maximum frequency difference / cm⁻¹</th><th>Evidence</th></tr></thead><tbody>')
        for pair in group['pairs']:
            verdict=('Fixed-ID geometry and energy support review for merging' if pair['merge_supported'] else
                     'Screening evidence only' if pair['requires_review'] else 'The duplicate screen did not flag the pair')
            cells=[('Conformer pair',' / '.join(pair['conf_ids'])),('Energy gap / kcal·mol⁻¹',number(pair['energy_gap_kcal_mol'])),
                   ('Fixed atom mapping RMSD / Å',number(pair['fixed_map_nonmethyl_rmsd_A'])),('Heavy-atom RMSD / Å',number(pair['heavy_rmsd_A'])),
                   ('Maximum frequency difference / cm⁻¹',number(pair['max_frequency_difference_cm1'])),('Evidence',verdict)]
            comparison.append('<tr>'+''.join('<td data-label="'+html.escape(label,quote=True)+'">'+html.escape(value)+'</td>' for label,value in cells)+'</tr>')
        comparison.append('</tbody></table></section>')
    if not groups:comparison.append('<p>No suspected duplicate groups need confirmation.</p>')
    content='''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Post-optimization duplicate review evidence</title><style>
body{font:16px system-ui;max-width:1100px;margin:30px auto;padding:0 24px;color:#172b43;line-height:1.6}
h1,h2,h3{line-height:1.35}pre{white-space:pre-wrap;overflow-wrap:anywhere}table{border-collapse:collapse;width:100%;text-align:left}td,th{padding:10px 8px;border-bottom:1px solid #dce3eb;vertical-align:top}th{background:#f4f7fa}object{width:100%;min-height:500px}
.energy-table{table-layout:fixed}.energy-table col:nth-child(1){width:110px}.energy-table col:nth-child(2){width:200px}.energy-table col:nth-child(3){width:64px}.energy-table th:nth-child(-n+3),.identifier,.number,.coordinate{white-space:nowrap}.number{font-variant-numeric:tabular-nums}.source-path{overflow-wrap:anywhere;word-break:break-word}.group{margin:24px 0;padding:16px;border:1px solid #dce3eb;border-radius:8px}.group h3{margin-top:0}.recommendation{background:#f1f6fb;padding:10px;border-radius:4px}.pair-table{font-size:14px}.pair-table td:nth-child(-n+5){white-space:nowrap}.pair-table td:last-child{min-width:120px}details{margin:24px 0;border-top:1px solid #dce3eb;padding-top:12px}summary{cursor:pointer;font-weight:600}
@media(max-width:900px){.group{padding:12px}.pair-table thead{display:none}.pair-table tbody tr{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));margin-bottom:12px;border:1px solid #dce3eb}.pair-table td{display:block;min-width:0!important}.pair-table td:before{content:attr(data-label);display:block;font-weight:600;color:#41556b}.pair-table td:last-child{grid-column:1/-1}.pair-table td:nth-child(-n+5){white-space:normal;overflow-wrap:anywhere}}
</style><h1>Post-optimization duplicate review evidence</h1><p>All optimizations passed their native quality checks. This page shows evidence tied to those sources. Return to the NEFlow wizard to confirm a merge or retain distinct conformers.</p><p>Distance invariants are for screening. OH and nonequivalent CH2 hydrogens are included in the fixed atom mapping comparison. Excluded equivalent methyl hydrogens: '''+html.escape(str(raw['excluded_methyl_H_ids']))+'''. </p><p>The diagram is an XY projection after rigid alignment with fixed atom numbering. Zoom the SVG or download the XYZ to examine three-dimensional chirality in a molecular viewer.</p><p><a href="pairs.csv">All pairwise values</a> · <a href="review.json">Checksums and complete evidence</a> · <a href="conformers.xyz">All optimized conformers</a> · <a href="numbered_overlay.svg">Numbered overlay</a></p><object data="numbered_overlay.svg" type="image/svg+xml"></object><h2>Conformers and electronic energies</h2><table class="energy-table"><colgroup><col><col><col><col></colgroup><thead><tr><th>Conformer</th><th>Optimization energy / hartree</th><th>Coordinates</th><th>Original log path</th></tr></thead><tbody>'''+items+'</tbody></table><h2>Group comparisons and recommendations</h2>'+''.join(comparison)+'<details><summary>Raw evidence for each group</summary><p>Download the JSON and CSV above for full numeric precision and source checksums.</p><pre>'+html.escape(json.dumps(groups,ensure_ascii=False,indent=2))+'</pre></details>'
    html_path=write('review.html',content.encode('utf-8'))
    return {'html':html_path,'svg':svg_path,'xyz':xyz_path,'csv':csv_path,'json':json_path}


def _assert_downstream_unfrozen(project,state):
    for stage in ('sp','property','thermo'):
        entry=state['stages'][stage]
        if entry['status']!='PENDING' or (project/'stages'/stage/'tasks.json').exists():
            raise common.NeedsReview('Downstream tasks are frozen or submitted. Changing the conformer set requires a versioned reanalysis.')
    if (project/'results/result.json').exists():raise common.NeedsReview('Results have been published. The conformer set cannot be changed in place.')


def _review_locked(project):
    project,cfg,state,reference,rows,raw,binding,signature=_context(project)
    groups=_groups(rows,raw);evidence=_export(project,reference,rows,raw,binding,signature,groups)
    decision_path=project/'audit/duplicate_decisions.json';decisions=None;confirmed=None
    if decision_path.exists():
        decisions=common.read_json(decision_path)
        if decisions.get('binding_signature') and decisions['binding_signature']!=signature:
            raise common.NeedsReview('The saved duplicate decisions do not match the current sources.')
        confirmed=stages.duplicate_review(rows,reference,cfg['selection'],decisions)
    draft_path=project/'audit/duplicate_workflow'/signature[:24]/'draft.json'
    draft=common.read_json(draft_path) if draft_path.exists() else {'choices':[]}
    if draft_path.exists() and draft.get('signature')!=signature:raise common.NeedsReview('The draft has a different review signature.')
    try:_assert_downstream_unfrozen(project,state);frozen=False
    except common.NeedsReview:frozen=True
    status='DOWNSTREAM_FROZEN' if frozen else 'DECISIONS_CONFIRMED' if confirmed and confirmed['complete'] else 'DUPLICATE_REVIEW' if groups else 'NO_DUPLICATES'
    return {'status':status,'signature':signature,'source_signature':raw['source_signature'],
            'groups':groups,'conformers':rows,'all_pair_comparisons':raw['all_pair_comparisons'],
            'pending':(confirmed or raw)['pending'],'excluded_methyl_H_ids':raw['excluded_methyl_H_ids'],
            'evidence':evidence,'draft':draft,'decisions':decisions,
            'retained_ids':(confirmed or raw)['retained_ids'],'native_opt_complete':True,
            'submitted_by_this_call':False,'new_optimization_jobs':0,'binding':binding}


def review(project):
    with common.locked(Path(project),'workflow'):return _review_locked(project)


def save_draft(project,choices,signature,reviewer='user'):
    with common.locked(Path(project),'workflow'):
        info=_review_locked(project)
        if info['signature']!=signature:raise common.NeedsReview('The review sources changed. Inspect the evidence again.')
        project,cfg,state,reference,rows,raw,_,_=_context(project)
        _assert_downstream_unfrozen(project,state)
        normalized,_=_normalize(rows,raw,reference,cfg,choices,reviewer,allow_partial=True)
        path=project/'audit/duplicate_workflow'/signature[:24]/'draft.json'
        commit=path.with_name('commit.json')
        if commit.exists() and common.read_json(commit)['choice_signature']!=_digest(normalized):
            raise common.NeedsReview('A pending or confirmed decision exists. Continue with the existing decision.')
        value={'signature':signature,'choices':normalized,'reviewed_by':reviewer,'reviewer':reviewer,'updated':_now()}
        common.atomic_json(path,value)
        return {'status':'DRAFT_SAVED','path':str(path),'choices':normalized,'submitted_by_this_call':False}


def _plan(info,cfg,choices,reviewer):
    rows=info['conformers'];reference=stages._reference(Path(cfg['project_root']))
    raw=stages.duplicate_review(rows,reference,cfg['selection'])
    normalized,checked=_normalize(rows,raw,reference,cfg,choices,reviewer)
    return {'status':'DUPLICATE_DECISIONS_READY','signature':info['signature'],
            'retained_ids':checked['retained_ids'],'duplicates':checked['duplicates'],
            'choices':normalized,'additional_optimization_jobs':0,
            'downstream_conformer_count':len(checked['retained_ids']),
            'submitted_by_this_call':False}


def _check_idle(project,state,backend):
    entries=[state['stages']['opt'],*state.get('controllers',{}).values(),*state.get('recovery_requests',{}).values()]
    for row in entries:
        if row.get('status') in engine.UNCERTAIN:raise common.NeedsReview('Use Inspect and recover to reconcile the submission before continuing.')
    query=[r['job_id'] for r in entries if r.get('job_id') and not r.get('consumed')]
    observed=backend.query(sorted(set(query))) if query else {}
    for identifier in query:
        entry=observed.get(identifier,{'state':'UNKNOWN'})
        if engine._state(entry) not in engine.FAILED|{'COMPLETED'} or any(s in engine.ACTIVE for s in entry.get('queue_states',[])):
            raise common.NeedsReview('A related job is running, pending, or in an unknown state. Check again later: '+identifier)
    return observed


def confirm(project,choices,signature,reviewer='user',*,execute=False,backend=None):
    if execute:return apply_decisions(project,choices,signature,reviewer,continue_workflow=True,backend=backend)
    with common.locked(Path(project),'workflow'):
        info=_review_locked(project)
        if info['signature']!=signature:raise common.NeedsReview('The review sources changed. Inspect the evidence again.')
        cfg=common.load_config(project)
        plan=_plan(info,cfg,choices,reviewer)
        commit=Path(project)/'audit/duplicate_workflow'/signature[:24]/'commit.json'
        if commit.exists() and common.read_json(commit)['choice_signature']!=_digest(plan['choices']):
            raise common.NeedsReview('A pending or confirmed decision prevents changing the conformer set in place.')
        _,_,state=engine._load(project);_assert_downstream_unfrozen(Path(project),state)
        return plan


def apply_decisions(project,choices,signature,reviewer='user',*,continue_workflow=False,backend=None):
    project=Path(project).resolve();backend=backend or engine.NativeSlurm(project)
    with common.locked(project,'workflow'):
        info=_review_locked(project)
        if signature!=info['signature']:raise common.NeedsReview('The review sources changed. Inspect the evidence again.')
        cfg=common.load_config(project);plan=_plan(info,cfg,choices,reviewer)
        folder=project/'audit/duplicate_workflow'/signature[:24];commit_path=folder/'commit.json'
        choice_signature=_digest(plan['choices'])
        _,_,state=engine._load(project)
        before_jobs={str(row['job_id']) for row in [*state['stages'].values(),*state.get('controllers',{}).values()] if row.get('job_id')}
        existing=common.read_json(commit_path) if commit_path.exists() else None
        if existing and (existing['signature']!=signature or existing['choice_signature']!=choice_signature):
            raise common.NeedsReview('The decision is frozen. Inspect the existing decision record.')
        if existing and existing.get('phase')=='COMPLETE':
            decisions=common.read_json(project/'audit/duplicate_decisions.json')
            if decisions!=existing['decisions']:raise common.NeedsReview('The confirmed decision changed.')
            stages._validated_upstream(project,'opt')
            saved=dict(plan,status='DUPLICATE_DECISIONS_CONFIRMED',commit=str(commit_path))
        else:
            _assert_downstream_unfrozen(project,state)
            observed=_check_idle(project,state,backend)
            if existing is None:
                decisions={'schema_version':2,'source_signature':info['source_signature'],
                           'binding_signature':signature,'binding':info['binding'],
                           'decisions':[dict(row,decided_at=_now()) for row in plan['choices']],
                           'evidence':info['evidence'],
                           'evidence_sha256':{name:common.sha256(path) for name,path in info['evidence'].items()}}
                existing={'schema_version':1,'phase':'PREPARED','signature':signature,
                          'choice_signature':choice_signature,'decisions':decisions,'created':_now()}
                common.atomic_json(commit_path,existing)
            decisions=existing['decisions'];path=project/'audit/duplicate_decisions.json'
            if path.exists() and common.read_json(path)!=decisions:raise common.NeedsReview('The existing decision conflicts with the requested submission. Review the retained record.')
            if not path.exists():common.atomic_json(path,decisions)
            collection=stages.collect(project,'opt')
            if collection.get('complete') is not True:raise common.NeedsReview('The optimized conformer set is awaiting confirmation.')
            entry=state['stages']['opt'];entry.update(status='COMPLETE',collection=collection,completed=_now())
            entry.pop('error',None)
            for row in state.get('controllers',{}).values():
                if row.get('job_id') in observed:
                    row.update(consumed=True,observed=observed[row['job_id']],duplicate_review_reconciled=True)
            state.update(status='READY_TO_CONTINUE');state.pop('attention',None)
            state['duplicate_review']={'signature':signature,'decisions_sha256':common.sha256(path),
                                       'commit':str(commit_path),'retained_ids':plan['retained_ids']}
            engine._save(project,state)
            existing.update(phase='COMPLETE',completed=_now(),decisions_sha256=common.sha256(path),
                            retained_sha256=common.sha256(project/'stages/opt/retained.json'))
            common.atomic_json(commit_path,existing)
            common.event(project,{'event':'DUPLICATE_DECISIONS_CONFIRMED','signature':signature,
                                  'retained_ids':plan['retained_ids'],'duplicates':plan['duplicates'],'optimization_jobs':0})
            saved=dict(plan,status='DUPLICATE_DECISIONS_CONFIRMED',commit=str(commit_path))
    if continue_workflow:
        continuation=engine.advance(project,execute=True,backend=backend)
        controllers=continuation.get('controllers',{})
        active=[r.get('job_id') for r in controllers.values() if r.get('job_id') and not r.get('consumed')]
        after=common.read_json(project/'state.json')
        after_entries=[*after['stages'].values(),*after.get('controllers',{}).values()]
        new_jobs=sorted({str(row['job_id']) for row in after_entries if row.get('job_id')}-before_jobs)
        uncertain=any(row.get('status') in engine.UNCERTAIN for row in after_entries)
        return dict(saved,continuation=continuation,job_id=continuation.get('controller_job_id') or (active[-1] if active else None),
                    new_job_ids=new_jobs,submission_outcome='UNKNOWN' if uncertain else 'RECONCILED_OR_COMMITTED',
                    submitted_by_this_call=True if new_jobs else None if uncertain else False)
    return saved
