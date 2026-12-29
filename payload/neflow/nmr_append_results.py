"""Validate frozen NMR ensembles and publish independent shielding additions."""
from copy import deepcopy
import hashlib
from pathlib import Path
import math

from . import common, engine, post, profiles


def require_shielding_only(result):
    """Read both released reporting schemas, including the original reference flag.

    The legacy fingerprint identifies only the names of the reporting fields.
    No computed value or identifier from an experimental project is involved.
    The caller verifies completion state, result/artifact hashes and provenance.
    """
    ordinary = {'chemical_shifts_computed', 'workflow', 'quantity', 'unit',
                'reported_signal_count', 'raw_requested_nucleus_count'}
    flags = [key for key in result if key.endswith('_used')]
    if not ordinary.issubset(result) or len(flags) != 1:
        raise common.NeedsReview('Shielding result has incomplete or conflicting reporting fields')
    flag = flags[0]
    if flag != 'shielding_reference_used':
        names = '\n'.join(sorted(ordinary | {flag})).encode('utf-8')
        if hashlib.sha256(names).hexdigest() != 'dce392a8cb44f6ba3c9aa58fb47a3648de1d81ae83b9e06f76f4e489dfac376b':
            raise common.NeedsReview('Unrecognized shielding result schema')
    if result[flag] is not False or result['chemical_shifts_computed'] is not False:
        raise common.NeedsReview('Expected unreferenced shielding results')


def _check_hashes(project, hashes):
    for name, digest in hashes.items():
        path = common.project_path(project, name)
        if not path.is_file() or common.sha256(path) != digest:
            raise common.NeedsReview('NMR source changed: ' + str(path))


def validated_parent(project):
    """Read-only validation of original native logs, thermochemistry and weights."""
    project, cfg, state = engine._load(project)
    if cfg.get('workflow') != 'nmr' or state.get('status') != 'COMPLETE':
        raise common.NeedsReview('Append NMR requires an intact completed NMR project')
    result = state['result']; source = project / 'results/result.json'
    if common.read_json(source) != result or not result.get('complete'):
        raise common.NeedsReview('Published NMR result differs from its completion state')
    require_shielding_only(result)
    if not result.get('deliverable_sha256'):
        raise common.NeedsReview('Completed NMR deliverables have no checksums')
    hashes = {str(source): common.sha256(source), **result['deliverable_sha256']}
    _, opt, sp, provenance = post._thermo_sources(project)
    prop_path, _, properties = post._complete(project, 'stages/property/result.json')
    thermo_path, _, thermal = post._complete(project, 'stages/thermo/result.json')
    provenance.update(property_result_sha256=common.sha256(prop_path), thermo_result_sha256=common.sha256(thermo_path))
    if provenance != result.get('provenance'):
        raise common.NeedsReview('Completed NMR source provenance changed')
    ids = list(opt)
    if not ids or set(properties) != set(opt) or set(thermal) != set(opt):
        raise common.NeedsReview('Retained NMR conformer sets differ')
    structure = common.read_json(project / 'structure.json')
    symbols = [a['element'] for a in sorted(structure['atoms'], key=lambda a: a['original_id'])]
    matrix = []
    for identifier in ids:
        o = common.project_path(project, opt[identifier]['opt_log'])
        s = common.project_path(project, sp[identifier]['log'])
        th = thermal[identifier]; out = common.project_path(project, th['stdout'])
        expected = {k: provenance[k] for k in ('opt_retained_sha256','sp_result_sha256','config_sha256')}
        expected.update(opt_log_sha256=common.sha256(o), sp_log_sha256=common.sha256(s))
        if th.get('provenance') != expected or common.sha256(out) != th.get('output_sha256'):
            raise common.NeedsReview('Thermochemistry source changed')
        settings = out.parent / 'settings.ini'
        if not post._recorded_settings_match(settings, cfg, th):
            raise common.NeedsReview('Thermochemistry settings changed')
        parsed_opt = post._native_gaussian(project, o, symbols, cfg, 'opt_route')
        parsed_sp = post._native_gaussian(project, s, symbols, cfg, 'sp_route')
        # Derived records may not supply another geometry, energy or frequency
        # list merely because their file itself has a valid current checksum.
        if (opt[identifier].get('symbols') != parsed_opt['elements']
                or opt[identifier].get('coordinates_A') != parsed_opt['final_coordinates_A']
                or opt[identifier].get('frequencies_cm1') != parsed_opt['frequencies_cm1']
                or abs(post._number(opt[identifier]['energy_hartree'])-parsed_opt['final_scf_energy_hartree'])>1e-12
                or abs(post._number(sp[identifier]['energy_hartree'])-parsed_sp['final_scf_energy_hartree'])>1e-12):
            raise common.NeedsReview('Retained optimized geometry/energy/frequencies differ from native logs')
        native_thermal = post.parse_shermo(out.read_text(encoding='utf-8', errors='replace'), symbols,
            parsed_sp['final_scf_energy_hartree'], cfg['thermochemistry'], multiplicity=cfg['multiplicity'],
            expected_frequencies=parsed_opt['frequencies_cm1'], expected_version=th['native_version'])
        if abs(native_thermal['G_total_hartree'] - post._number(th['G_total_hartree'])) > 1e-12:
            raise common.NeedsReview('Thermochemistry value changed')
        log = common.project_path(project, properties[identifier]['log'])
        if common.sha256(log) != properties[identifier].get('log_sha256'):
            raise common.NeedsReview('Original NMR log changed')
        parsed = post._native_gaussian(project, log, symbols, cfg, 'property_route')
        if parsed.get('nmr_usable_as_completed_result') is not True:
            raise common.NeedsReview('Original NMR shielding block is incomplete: ' + identifier)
        matrix.append(parsed['nmr_isotropic_rows'])
        for path in (o,s,out,settings,log):
            hashes[str(path)] = common.sha256(path)
        for native_log in (o,s,log):
            completion = native_log.parent / 'completed.json'
            if completion.is_file():
                hashes[str(completion)] = common.sha256(completion)
                record = common.read_json(completion)
                hashes.update(record.get('inputs', {})); hashes.update(record.get('outputs', {}))
    # Pin accepted QC/dedup, manually imported source evidence and task manifests.
    for relative in ('config.json','structure.json','state.json','stages/opt/retained.json',
                     'stages/opt/result.json','stages/opt/duplicate_review.json','stages/sp/result.json',
                     'stages/property/result.json','stages/thermo/result.json',
                     'stages/opt/tasks.json','stages/sp/tasks.json','stages/property/tasks.json',
                     'audit/frozen_inputs.json','audit/recovery/active_tasks.json'):
        path = common.project_path(project,relative)
        if path.is_file():
            hashes[str(path)] = common.sha256(path)
            value = common.read_json(path)
            if isinstance(value,dict): hashes.update(value.get('sources',{}))
    _check_hashes(project,hashes)
    populations = deepcopy(result['populations'])
    relative, weights = post.boltzmann([thermal[cid]['G_total_hartree'] for cid in ids],cfg['thermochemistry']['T_K'])
    if ([row.get('id') for row in populations] != ids
            or any(abs(post._number(row['population'])-w)>1e-12
                   or abs(post._number(row['relative_G_kcal_mol'])-dg)>1e-9
                   or abs(post._number(row['G_total_hartree'])-post._number(thermal[cid]['G_total_hartree']))>1e-12
                   for row,cid,w,dg in zip(populations,ids,weights,relative))
            or abs(post._number(result.get('population_sum'))-1)>1e-12):
        raise common.NeedsReview('Published NMR populations differ from accepted Gibbs energies')
    post.weighted_shieldings(structure,matrix,weights)
    return {'cfg':cfg,'structure':structure,'opt':opt,'sp':sp,'thermal':thermal,
            'populations':populations,'conformer_ids':ids,'source_hashes':hashes,
            'source_result_sha256':common.sha256(source)}


def snapshot(parent):
    return {key:deepcopy(parent[key]) for key in
            ('source_hashes','source_result_sha256','conformer_ids','populations')}


def validate_snapshot(project,saved):
    _check_hashes(project,saved['source_hashes'])
    parent = validated_parent(project)
    if snapshot(parent) != saved:
        raise common.NeedsReview('Reused ensemble differs from the frozen NMR addition request')
    return parent


def _validated_shieldings(project,request,tasks,native):
    from . import nmr_append
    ids = request['conformer_ids']
    if [t.get('conformer_id') for t in tasks] != ids or len(native) != len(ids):
        raise common.NeedsReview('Appended shielding set does not cover every retained conformer')
    accepted=[]; hashes={}
    for identifier,task,value in zip(ids,tasks,native):
        checked=nmr_append.validate_shieldings(project,request,task)
        if checked is None or value is None or checked != value:
            raise common.NeedsReview('Unaccepted or changed shielding result: '+identifier)
        log,parsed=checked
        if task['route'] != request['method']['route']:
            raise common.NeedsReview('Appended NMR method route changed')
        accepted.append((log,parsed))
        receipt=log.parent/'completed.json'; hashes[str(receipt)]=common.sha256(receipt)
        data=common.read_json(receipt)
        for key in ('inputs','outputs'): hashes.update(data[key])
        hashes[str(log)]=common.sha256(log)
    _check_hashes(project,hashes)
    return accepted,hashes


def finish(project,request,tasks,native,*,job_id=None):
    project=Path(project).resolve()
    parent=validate_snapshot(project,request['parent_snapshot'])
    accepted,shielding_hashes=_validated_shieldings(project,request,tasks,native)
    cfg=deepcopy(request['cfg'])
    for key in ('opt_route','sp_route'):
        if cfg['methods'][key] != parent['cfg']['methods'][key]:
            raise common.NeedsReview('Appended request changed an upstream method')
    for key in ('workflow','thermochemistry','charge','multiplicity','solvent'):
        if cfg[key] != parent['cfg'][key]:
            raise common.NeedsReview('Appended request changed reused conditions')
    if profiles.nmr_method(cfg) != request['method']:
        raise common.NeedsReview('Appended NMR profile differs')
    result_dir=common.project_path(project,request['output_dir'])
    raw_dir=common.project_path(project,request['raw_dir'])
    ids=request['conformer_ids']; populations=deepcopy(parent['populations'])
    if ids != [row['id'] for row in populations]:
        raise common.NeedsReview('Appended shielding conformers differ from reused populations')
    weights=[row['population'] for row in populations]
    values=post.weighted_shieldings(parent['structure'],[parsed['nmr_isotropic_rows'] for _,parsed in accepted],weights)
    symbols=[a['element'] for a in sorted(parent['structure']['atoms'],key=lambda a:a['original_id'])]
    raw=dict(conformer_ids=ids,atom_ids=list(range(1,len(symbols)+1)),symbols=symbols,
             **{k:v for k,v in values.items() if k!='rows'})
    post._write_same(raw_dir/'raw_shieldings.json',raw)
    post._write_same(raw_dir/'populations.json',populations)
    post._write_same(result_dir/'raw_shieldings.json',raw)
    post._write_same(result_dir/'populations.json',populations)
    from . import reports
    target=result_dir/'weighted_shieldings.csv'
    reports._csv(target,values['rows'],['atom_ids','nucleus','weighted_sigma_ppm','equivalence','parent_atom_id'])
    reqpath=common.project_path(project,'nmr_additions/'+request['id']+'/request.json')
    if job_id is None and (reqpath.parent/'state.json').is_file():
        jobs=common.read_json(reqpath.parent/'state.json').get('batches',[])
        job_id=';'.join(str(row['job_id']) for row in jobs if row.get('job_id'))
    provenance={'parent_result_sha256':parent['source_result_sha256'],
                'append_request_sha256':common.sha256(reqpath),
                'reused_source_sha256':parent['source_hashes'],'shielding_source_sha256':shielding_hashes}
    result={'complete':True,'workflow':'nmr','output_dir':str(result_dir),'method':deepcopy(request['method']),
            'deliverables':[str(target),str(result_dir/'raw_shieldings.json'),str(result_dir/'populations.json')],
            'raw_requested_nucleus_count':values['raw_requested_nucleus_count'],
            'reported_signal_count':len(values['rows']),'unit':'ppm',
            'quantity':'Boltzmann-weighted isotropic shielding, with explicitly grouped equivalent methyl protons',
            'shielding_reference_used':False,'chemical_shifts_computed':False,'provenance':provenance,
            'populations':populations,'population_sum':math.fsum(weights),
            'nmr_append':{'attempt':request['id'],'functional_id':request['method']['id'],
                'functional_label':request['method']['label'],'method':deepcopy(request['method']),
                'request':str(reqpath),'reused_stages':['search','opt','sp','thermo'],'new_stage':'GIAO shielding',
                'job_id':job_id,'conformer_ids':ids,'original_result':str(project/'results/result.json'),
                'original_result_sha256':parent['source_result_sha256'],'reused_populations_exactly':True,
                'property_logs':[{'id':cid,'log':str(log),'log_sha256':common.sha256(log)}
                                 for cid,(log,_) in zip(ids,accepted)]}}
    result['deliverables'].extend(reports.generate(project,cfg,parent['structure'],result,parent['opt'],parent['sp'],
        parent['thermal'],raw_values=values,output_dir=result_dir))
    _check_hashes(project,parent['source_hashes']);_check_hashes(project,shielding_hashes)
    result['deliverables']=list(dict.fromkeys(result['deliverables']))
    result['deliverable_sha256']={name:common.sha256(name) for name in result['deliverables']}
    post._write_same(result_dir/'result.json',result)
    return result
