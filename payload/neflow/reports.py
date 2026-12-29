"""Human-readable, self-contained reports derived only from validated results."""
from __future__ import annotations

import csv
import html
import io
import json
import math
import os
from pathlib import Path

from . import common
from . import __version__
from .publication import immutable_bytes,immutable_text


def _ecd_curve(path):
    with Path(path).open(encoding='utf-8-sig',newline='') as stream:
        rows=[(float(r['wavelength_nm']),float(r['ecd_arb'])) for r in csv.DictReader(stream)]
    if len(rows)<2 or any(x<=0 or not math.isfinite(x) or not math.isfinite(y) for x,y in rows):
        raise ValueError('Invalid ECD plotting data')
    differences=[b[0]-a[0] for a,b in zip(rows,rows[1:])]
    if not (all(d>0 for d in differences) or all(d<0 for d in differences)):
        raise ValueError('ECD wavelengths are not monotonic')
    return rows


def ecd_comparison(curves, svg_path):
    """Plot native exported curves on common axes without shift/normalization."""
    data=[(str(label),_ecd_curve(path)) for label,path in curves]
    if not data:raise ValueError('No ECD curves to draw')
    xmin=min(x for _,rows in data for x,y in rows);xmax=max(x for _,rows in data for x,y in rows)
    ymin=min(0.,min(y for _,rows in data for x,y in rows));ymax=max(0.,max(y for _,rows in data for x,y in rows))
    if ymax==ymin:ymin-=1.;ymax+=1.
    pad=(ymax-ymin)*.08;ymin-=pad;ymax+=pad
    left,top,width,height=90.,60.,790.,410.
    xy=lambda x,y:(left+(x-xmin)/(xmax-xmin)*width,top+(ymax-y)/(ymax-ymin)*height)
    parts=['<svg xmlns="http://www.w3.org/2000/svg" width="960" height="620" viewBox="0 0 960 620" role="img">',
           '<title>Conformer-weighted ECD comparison</title><rect width="960" height="620" fill="white"/>',
           '<g font-family="Arial,sans-serif" fill="#172b3b" font-size="14">',
           '<text x="90" y="30" font-size="20">Conformer-weighted ECD</text>']
    for i in range(6):
        x=xmin+(xmax-xmin)*i/5;px,_=xy(x,0)
        parts += [f'<line x1="{px:.3f}" x2="{px:.3f}" y1="60" y2="470" stroke="#e1e7ec"/>',f'<text x="{px:.3f}" y="495" text-anchor="middle">{x:.1f}</text>']
        y=ymin+(ymax-ymin)*i/5;_,py=xy(0,y)
        parts += [f'<line x1="90" x2="880" y1="{py:.3f}" y2="{py:.3f}" stroke="#e1e7ec"/>',f'<text x="78" y="{py+5:.3f}" text-anchor="end">{y:.3g}</text>']
    _,zero=xy(xmin,0)
    parts += [f'<line x1="90" x2="880" y1="{zero:.3f}" y2="{zero:.3f}" stroke="#6b7c88"/>',
              '<path d="M90 60V470H880" fill="none" stroke="#172b3b"/>',
              '<text x="485" y="527" text-anchor="middle">Wavelength (nm)</text>',
              '<text transform="translate(22 265) rotate(-90)" text-anchor="middle">ECD (native Multiwfn output)</text>']
    colors=['#126e82','#c24536','#7a4ea1','#c78616','#2f8245']
    for i,(label,rows) in enumerate(data):
        color=colors[i%len(colors)]
        points=' '.join(f'{a:.3f},{b:.3f}' for a,b in (xy(x,y) for x,y in rows))
        parts.append(f'<polyline points="{points}" fill="none" stroke="{color}" stroke-width="2"/>')
        lx=90+(i%3)*280;ly=558+(i//3)*27
        parts += [f'<line x1="{lx}" x2="{lx+25}" y1="{ly}" y2="{ly}" stroke="{color}" stroke-width="3"/>',f'<text x="{lx+34}" y="{ly+5}">{_text(label)}</text>']
    parts += ['</g></svg>']
    target=Path(svg_path)
    if target.is_symlink():raise ValueError('ECD plot output cannot be a symlink')
    immutable_text(target,''.join(parts))
    return str(target)


def ecd_figure(csv_path, svg_path, label):
    return ecd_comparison([(label,csv_path)],svg_path)


def ecd_coverage_text(result):
    """Explain the active plotting bounds separately from TD convergence."""
    parameters = result.get('rendering_parameters') or result
    bounds = parameters.get('range_nm')
    text = ''
    if bounds:
        text += (f"Spectrum range: {bounds[0]:g}–{bounds[1]:g} nm. "
                 f"FWHM: {parameters['fwhm_eV']:g} eV. Gauge: {parameters['representation']}.\n")
    coverage = result.get('coverage')
    if coverage:
        text += 'The high-energy margin of twice the FWHM is advisory. The requested range is used with the available excited states.\n'
        if coverage.get('warning'):
            text += coverage['warning'] + '\n'
        else:
            text += 'The available transitions meet the high-energy margin check.\n'
        worst = coverage.get('worst')
        if worst:
            text += (f"Smallest margin: {worst['functional_id']}/{worst['conformer_id']}. "
                     f"Highest computed excitation energy: {worst['highest_excitation_eV']:.6g} eV. "
                     f"Short-wavelength boundary plus margin: {worst['required_highest_eV']:.6g} eV.\n")
        text += 'See coverage.details in the result metadata for state counts and margin checks for each functional and conformer.\n'
    text += ('The curve uses the accepted transitions and original conformer weights without wavelength shifts or intensity scaling. '
             'To check convergence at short wavelengths, compare spectra calculated with more excited states.\n')
    return text


def _text(value):
    return html.escape(str(value), quote=True)


def _method_text(methods):
    """Show actual routes, expanding method lists without repeating the primary."""
    branches=methods.get('property_methods')
    if branches is not None and (not isinstance(branches,list) or not branches):
        raise ValueError('Invalid report property method list')
    lines=[key+': '+value for key,value in methods.items()
           if key.endswith('_route') and isinstance(value,str)
           and not (key=='property_route' and branches)]
    for branch in branches or []:
        if not isinstance(branch,dict) or not isinstance(branch.get('route'),str):
            raise ValueError('Invalid report property method route')
        lines.append('property_route ('+str(branch.get('label') or branch.get('id') or 'ECD')+'): '+branch['route'])
    return '\n'.join(lines)


def _csv(path, rows, fields):
    out=io.StringIO(newline='')
    writer = csv.DictWriter(out, fieldnames=fields, extrasaction='ignore')
    writer.writeheader(); writer.writerows(rows)
    immutable_text(path,out.getvalue(),encoding='utf-8-sig')


def _table(rows, fields):
    return ('<div class="scroll"><table><thead><tr>' + ''.join('<th>'+_text(k)+'</th>' for k in fields) +
            '</tr></thead><tbody>' + ''.join('<tr>'+''.join('<td>'+_text(row.get(k,''))+'</td>' for k in fields)+'</tr>' for row in rows) +
            '</tbody></table></div>')


def _numbered_svg(project, structure):
    """Depict a copy; never change input or optimized 3D coordinates/indices."""
    from openbabel import openbabel as ob
    mol = ob.OBMol()
    originals = sorted((Path(project)/'inputs').glob('original.*')) if (Path(project)/'inputs').exists() else []
    if originals:
        source = originals[0]; conversion = ob.OBConversion()
        if not conversion.SetInFormat(source.suffix.lstrip('.')) or not conversion.ReadFile(mol, str(source)):
            raise ValueError('Cannot read original structure for numbered depiction')
    else:
        # Numerical regression fixtures can provide the already validated graph
        # without an original export. Production projects retain original.*.
        mol.BeginModify()
        for a in structure['atoms']:
            atom = mol.NewAtom(); atom.SetAtomicNum(ob.GetAtomicNum(a['element']))
            atom.SetVector(*a.get('coordinates_A', [0.,0.,0.]))
        for bond in structure['bonds']:
            mol.AddBond(bond['a'], bond['b'], bond.get('order', 1))
        mol.EndModify()
    expected = [a['element'] for a in sorted(structure['atoms'], key=lambda a:a['original_id'])]
    if [ob.GetSymbol(a.GetAtomicNum()) for a in ob.OBMolAtomIter(mol)] != expected:
        raise ValueError('Original structure does not match the frozen atom sequence')
    drawing = ob.OBMol(mol)
    operation = ob.OBOp.FindType('gen2D')
    if not operation or not operation.Do(drawing):
        raise ValueError('Open Babel gen2D is unavailable; numbered report not generated')
    if [ob.GetSymbol(a.GetAtomicNum()) for a in ob.OBMolAtomIter(drawing)] != expected:
        raise ValueError('Depiction changed atom ordering')
    graph=lambda molecule:{tuple(sorted((b.GetBeginAtomIdx(),b.GetEndAtomIdx()))) for b in ob.OBMolBondIter(molecule)}
    if graph(drawing)!=graph(mol):
        raise ValueError('Depiction changed original-index connectivity')
    writer = ob.OBConversion()
    if not writer.SetOutFormat('svg'):
        raise ValueError('Open Babel SVG output is unavailable')
    for option in ('i','j','X','d'):
        writer.AddOption(option, ob.OBConversion.OUTOPTIONS)
    writer.AddOption('P', ob.OBConversion.OUTOPTIONS, '1400')
    value = writer.WriteString(drawing)
    if '<svg' not in value:
        raise ValueError('Empty numbered structure depiction')
    # Inline embedding must not introduce an XML declaration/DOCTYPE.
    value = value[value.index('<svg'):]
    return value


def duplicate_records(project, folder, retained_ids):
    """Keep the ensemble decision beside every report, including new versions."""
    project=Path(project);folder=common.project_path(project,folder)
    source=project/'stages/opt/duplicate_review.json'
    if not source.is_file():return [],[],''
    report=common.read_json(source)
    if report.get('complete') is not True or set(report.get('retained_ids',[]))!=set(retained_ids):
        raise ValueError('Duplicate review is incomplete or differs from the reported ensemble')
    merges=report.get('duplicates',[])
    if any(row.get('duplicate') in retained_ids or row.get('representative') not in retained_ids for row in merges):
        raise ValueError('Invalid duplicate representative in report')
    rows=[]
    for item in report.get('applied_decisions',[]):
        pair=next((p for p in report.get('all_pair_comparisons',[]) if set(p['conf_ids'])==set(item['conf_ids'])),{})
        rows.append({'conformer_ids':';'.join(item['conf_ids']),'action':item['action'],
            'representative':item.get('representative',''),'reason':item.get('reason',''),
            'decision_origin':item.get('decision_origin','explicit_manual'),
            'energy_quantity':item.get('energy_quantity','optimized electronic energy / Hartree'),
            'reviewed_by':item.get('reviewed_by',''),'reviewed_at':item.get('reviewed_at',item.get('time','')),
            'fixed_map_nonmethyl_rmsd_A':pair.get('fixed_map_nonmethyl_rmsd_A',''),
            'energy_gap_kcal_mol':pair.get('energy_gap_kcal_mol',''),
            'max_frequency_difference_cm1':pair.get('max_frequency_difference_cm1','')})
    paths=[];hashes={}
    def copy(path,name):
        path=common.project_path(project,path)
        destination=common.project_path(project,folder/'duplicate_review'/name)
        immutable_bytes(destination,path.read_bytes());paths.append(str(destination));hashes[str(path)]=common.sha256(path)
    copy(source,'duplicate_review.json')
    decisions=project/'audit/duplicate_decisions.json'
    if decisions.is_file():copy(decisions,'duplicate_decisions.json')
    binding=report.get('binding_signature')
    if not binding and decisions.is_file():binding=common.read_json(decisions).get('binding_signature')
    if binding:
        import re
        if not re.fullmatch('[0-9a-f]{64}',binding):raise ValueError('Invalid duplicate evidence identity')
        evidence=project/'stages/opt/duplicate_evidence'/binding[:24]
        for name in ('review.json','review.html','numbered_overlay.svg','conformers.xyz','pairs.csv'):
            if (evidence/name).is_file():copy(evidence/name,'evidence/'+name)
    if rows:
        target=folder/'duplicate_handling.csv';_csv(target,rows,list(rows[0]));paths.append(str(target))
    provenance={'complete':True,'retained_ids':list(retained_ids),'merged':merges,
                'source_signature':report.get('source_signature'),'source_sha256':hashes,
                'sampling_count_used_as_degeneracy':False,
                'duplicate_policy':report.get('duplicate_policy','explicit_manual'),
                'original_conformer_count':report.get('original_conformer_count',len(retained_ids)+len(merges)),
                'representative_identifiers_renamed':False,
                'retained_screening_candidates':report.get('retained_screening_candidates',[])}
    target=folder/'duplicate_review/provenance.json'
    immutable_text(target,json.dumps(provenance,ensure_ascii=False,indent=2)+'\n');paths.append(str(target))
    text=f"Duplicate conformers after optimization: {len(retained_ids)} retained, {len(merges)} merged. The original optimization files are preserved.\n"
    if report.get('duplicate_policy')=='automatic_direct_fixed_map_lowest_opt_energy':
        text+='Automatic deduplication uses geometry under a fixed atom mapping and optimization electronic energies. It retains the original identifier of the lowest-energy conformer, using identifier order to break ties. Recorded manual decisions take precedence. Single-point energies, properties and Boltzmann weights retain the selected identifiers.\n'
    for row in merges:text+=str(row['duplicate'])+' → '+str(row['representative'])+'\n'
    warnings=report.get('retained_screening_candidates',[])
    if warnings:
        text+=f'{len(warnings)} candidate pairs remain separate because evidence of equivalence to a shared representative was insufficient or a prior decision applies. See the decision records.\n'
    text+='Where available, see duplicate_review/ and duplicate_handling.csv for evidence, atom mappings, decisions and source hashes. Repeated sampling adds no Boltzmann weight.\n'
    return paths,rows,text


def md_screen_records(project, folder):
    """Export small, validated frame-screen evidence; keep raw trajectories in place."""
    from . import md_frame_screen
    data=md_frame_screen.validated_report(project)
    if data is None:
        return [], [], '', None
    source=Path(project)/'stages/gfn0/md_frame_screen.json'
    target=Path(folder)/'md_frame_screen.json'
    immutable_bytes(target,source.read_bytes())
    paths=[str(target)]
    tracks=data.get('per_trajectory',[])
    if tracks:
        rows=[dict(row, rejected_frame_ranges=json.dumps(row.get('rejected_frame_ranges',[]),ensure_ascii=False)) for row in tracks]
        csv_path=Path(folder)/'md_trajectory_screen.csv'
        _csv(csv_path,rows,list(rows[0]));paths.append(str(csv_path))
    rejected=[]
    for row in data.get('invalid',[]):
        origin=row.get('origin',{})
        rejected.append({'source_ordinal':row['source_ordinal'],'start_id':origin.get('start_id',''),
            'frame':origin.get('frame',''),'origin':json.dumps(origin,ensure_ascii=False),
            'reasons':json.dumps(row.get('errors',[]),ensure_ascii=False)})
    if rejected:
        csv_path=Path(folder)/'quarantined_md_frames.csv'
        _csv(csv_path,rejected,list(rejected[0]));paths.append(str(csv_path))
    summary=(f"MD frame screening: {data['count']} sampled, {data['accepted_count']} accepted and {data['rejected_count']} quarantined.\n"
        'Original trajectories and quarantined geometries remain in stages/gfn0 and the MD directories. See md_frame_screen.json for individual frame sources and screening reasons.\n'
        'MD frame counts do not enter the Boltzmann degeneracy or weighting calculations.\n')
    if data.get('rejected_count'):
        summary+='Quarantining frames reduces effective sampling coverage. See md_trajectory_screen.csv for continuous invalid tail segments and counts by trajectory.\n'
    metadata={k:data[k] for k in ('count','accepted_count','rejected_count','per_trajectory') if k in data}
    metadata.update(source=str(source),source_sha256=common.sha256(source),raw_trajectories_preserved=True)
    return paths,tracks,summary,metadata


def generate(project, cfg, structure, result, opt, sp, thermal, raw_values=None, property_rows=None, *, output_dir=None):
    project = Path(project); folder = common.project_path(project, output_dir or project/'results'); folder.mkdir(parents=True, exist_ok=True)
    if result.get('complete') is not True:
        raise ValueError('Only validated complete calculations can receive a final report')
    ids = [p['id'] for p in result['populations']]
    if len(set(ids)) != len(ids) or set(ids) != set(opt) or set(ids) != set(sp) or set(ids) != set(thermal):
        raise ValueError('Report conformer identities differ')
    weights=[p['population'] for p in result['populations']]
    if (any(not math.isfinite(w) or not 0<=w<=1 for w in weights)
            or abs(math.fsum(weights)-1)>1e-12
            or not math.isfinite(result['population_sum'])
            or abs(result['population_sum']-math.fsum(weights))>1e-12):
        raise ValueError('Report populations are not normalized')
    atoms = sorted(structure['atoms'], key=lambda a:a['original_id'])
    if [a['original_id'] for a in atoms] != list(range(1,len(atoms)+1)):
        raise ValueError('Report atom IDs must retain source order')
    adjacency = {a['original_id']:[] for a in atoms}
    for bond in structure['bonds']:
        adjacency[bond['a']].append(bond['b']); adjacency[bond['b']].append(bond['a'])
    methyl = {i:group for group in structure.get('methyl_groups',[]) for i in group['hydrogen_atom_ids']}
    mapping = []
    for atom in atoms:
        i = atom['original_id']; neighbors = sorted(adjacency[i])
        oh = atom['element']=='H' and len(neighbors)==1 and atoms[neighbors[0]-1]['element']=='O'
        mapping.append({'atom_id':i,'label':atom['element']+str(i),'element':atom['element'],
                        'bonded_atom_ids':';'.join(map(str,neighbors)),
                        'methyl_group_members':';'.join(map(str,methyl[i]['hydrogen_atom_ids'])) if i in methyl else '',
                        'exchangeable_OH':oh})
    paths = []
    screen_paths,screen_tracks,screen_summary,screen_metadata=md_screen_records(project,folder)
    paths.extend(screen_paths)
    if screen_metadata is not None:result['sampling_screen']=screen_metadata
    duplicate_paths,duplicate_rows,duplicate_summary=duplicate_records(project,folder,ids)
    paths.extend(duplicate_paths)
    def save_csv(name, rows, fields):
        p=folder/name; _csv(p,rows,fields); paths.append(str(p)); return p
    save_csv('atom_mapping.csv',mapping,list(mapping[0]))
    conformers = []
    for p in result['populations']:
        i=p['id']; frequencies=opt[i].get('frequencies_cm1',[])
        conformers.append({'conformer_id':i,'E_opt_hartree':opt[i].get('energy_hartree',''),
            'E_SP_hartree':thermal[i].get('electronic_energy_hartree',sp[i].get('energy_hartree','')),
            'G_thermal_hartree':thermal[i].get('G_thermal_hartree_printed',''),
            'G_total_hartree':p['G_total_hartree'],'relative_G_kcal_mol':p['relative_G_kcal_mol'],
            'population':p['population'],'population_percent':100*p['population'],
            'minimum_frequency_cm1':min(frequencies) if frequencies else '',
            'frequency_count':len(frequencies),'opt_log':opt[i].get('opt_log',''),
            'opt_result_origin':opt[i].get('opt_result_origin','native'),
            'manual_import_id':opt[i].get('manual_import_id',''),
            'sp_log':sp[i].get('log',''),'thermo_stdout':thermal[i].get('stdout',''),
            'source_provenance':json.dumps(opt[i].get('candidate_provenance',opt[i].get('source_provenance',opt[i].get('origins',{}))),ensure_ascii=False)})
    save_csv('conformers.csv',conformers,list(conformers[0]))
    manual_rows=[]
    original_opt = project/'stages/opt/result.json'
    all_opt = common.read_json(original_opt).get('conformers',[]) if original_opt.is_file() else list(opt.values())
    for row in all_opt:
        if row.get('opt_result_origin') != 'external_manual':
            continue
        from . import manual_opt
        evidence=manual_opt.validate_accepted_log(project,row['opt_log'])
        if evidence is None or evidence['import_id'] != row.get('manual_import_id'):
            raise ValueError('Manual optimization provenance is missing or changed')
        manual_rows.append({'conformer_id':row['id'],'retained_after_opt_dedup':row['id'] in ids,
            'import_id':evidence['import_id'],'log':evidence['log'],
            'log_sha256':evidence['log_sha256'],'provenance':evidence['provenance']})
    manual_summary=''
    if manual_rows:
        target=folder/'manual_opt_imports.json'
        _write = json.dumps({'origin':'external_manual','imports':manual_rows,
            'original_failed_records_preserved':True,'native_receipts_fabricated':False},ensure_ascii=False,indent=2)+'\n'
        immutable_text(target,_write);paths.append(str(target))
        manual_summary=('Manually repaired optimization results: '+', '.join(r['conformer_id'] for r in manual_rows)+
            '. The GJF and log passed method, atom mapping, geometry, stereochemistry, normal termination and complete positive frequency checks before import. Original error records remain available. '+
            'All accepted optimizations were deduplicated together. The subsequent coordinates, frequencies, thermal corrections and weights use these accepted sources. See manual_opt_imports.json.\n')
    # Geometry files are small user-requested summaries; native trajectories,
    # checkpoints and full logs remain in their original stage directories.
    from . import xyz_helpers as xyz
    frames=[]
    for i in ids:
        c=opt[i]
        coords=c.get('coordinates_A')
        if coords is None and c.get('opt_log'):
            from . import gaussian_helpers
            parsed=gaussian_helpers.parse_gaussian(c['opt_log'],cclib_fallback=False)
            coords=parsed.get('coordinates_A') or parsed.get('final_coordinates_A') or parsed.get('coordinates')
        if coords is not None:
            frames.append(xyz.XYZFrame(tuple(a['element'] for a in atoms), coords, i))
    if len(frames)!=len(ids):
        raise ValueError('An optimized conformer has no complete retained geometry for the report')
    if frames:
        p=folder/'optimized_conformers.xyz';immutable_text(p,xyz.format_xyz(frames));paths.append(str(p))
    origins=[]
    state_path=project/'state.json';state=common.read_json(state_path) if state_path.exists() else {}
    for name, entry in state.get('stages',{}).items():
        if (result.get('ecd_append') or result.get('nmr_append')) and name == 'property':
            continue
        stage_result=project/'stages'/name/'result.json'
        d=common.read_json(stage_result) if stage_result.exists() else {}
        origins.append({'stage':name,'status':'REUSED' if (result.get('ecd_append') or result.get('nmr_append')) else entry.get('status',''),'job_id':entry.get('job_id',''),
                        'task_count':entry.get('task_count',''),'optimized_count':d.get('optimized_count',''),
                        'cluster_count':d.get('cluster_count',''),'sources':str(stage_result)})
    if result.get('ecd_append') or result.get('nmr_append'):
        appended = result.get('ecd_append') or result['nmr_append']
        origins.append({'stage':'property:'+appended['functional_id'],'status':'COMPLETE',
            'job_id':appended.get('job_id') or '', 'task_count':len(ids),
            'optimized_count':'','cluster_count':'','sources':appended['request']})
    save_csv('stage_summary.csv',origins,['stage','status','job_id','task_count','optimized_count','cluster_count','sources'])
    weighted=[]; per_conformer=[]
    if cfg['workflow']=='nmr':
        if raw_values is None:
            raw_values=common.read_json(project/'stages/post/raw_shieldings.json')
        matrix=raw_values['raw_per_conformer']
        if len(matrix)!=len(ids) or any(len(row)!=len(atoms) for row in matrix):
            raise ValueError('Report shielding matrix size differs')
        weights=[p['population'] for p in result['populations']]
        for atom in atoms:
            i=atom['original_id']; symbol=atom['element']
            if symbol not in ('C','H'):continue
            row={'atom_id':i,'label':symbol+str(i),'nucleus':'13C' if symbol=='C' else '1H'}
            row.update({conf+'_sigma_ppm':values[i-1] for conf,values in zip(ids,matrix)})
            row['weighted_sigma_ppm']=math.fsum(w*values[i-1] for w,values in zip(weights,matrix))
            per_conformer.append(row)
        save_csv('per_conformer_shieldings.csv',per_conformer,list(per_conformer[0]))
        weighted=raw_values.get('rows',[])
        if not weighted:
            with (folder/'weighted_shieldings.csv').open(encoding='utf-8-sig',newline='') as f:weighted=list(csv.DictReader(f))
    elif property_rows:
        transitions=[]
        for row in property_rows:
            extra={k:row[k] for k in ('functional_id','functional_label') if k in row}
            transitions.extend(dict(conformer_id=row['id'],**extra,**item) for item in row['states'])
        if transitions:save_csv('per_conformer_transitions.csv',transitions,list(transitions[0]))
    ecd_plots=[]
    if cfg['workflow']=='ecd':
        branches=result.get('functional_results') or [{'id':'default','label':cfg.get('methods',{}).get('property_route','ECD'),'curve_csv':str(folder/'weighted_ecd.csv')}]
        curves=[]
        for branch in branches:
            curve=common.project_path(project,branch['curve_csv'])
            if branch.get('curve_sha256') and common.sha256(curve)!=branch['curve_sha256']:
                raise ValueError('ECD curve checksum differs before plotting')
            method_id=str(branch.get('id','default'))
            if not method_id or any(c not in 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-' for c in method_id):
                raise ValueError('Unsafe ECD functional identifier')
            label=str(branch.get('label') or method_id)
            image=folder/('ecd_'+method_id+'.svg')
            paths.append(ecd_figure(curve,image,label));ecd_plots.append((label,image))
            curves.append((label,curve))
        if len(curves)>1:
            image=folder/'ecd_comparison.svg';paths.append(ecd_comparison(curves,image));ecd_plots.append(('Functional comparison',image))
    from . import si
    geometry={i:frame.coordinates for i,frame in zip(ids,frames)}
    paths.extend(si.generate(project,cfg,structure,result,opt,sp,thermal,coordinates=geometry,
                             weighted_rows=weighted,property_rows=property_rows,output_dir=folder))
    svg=_numbered_svg(project,structure)
    p=folder/'numbered_structure.svg';immutable_text(p,svg);paths.append(str(p))
    originals=sorted((project/'inputs').glob('original.*')) if (project/'inputs').exists() else []
    for source in originals[:1]:
        target=folder/('source_structure'+source.suffix)
        immutable_bytes(target,source.read_bytes())
        paths.append(str(target))
    search=cfg.get('search',{'mode':'md','md_starts':1})
    policy=cfg.get('selection',{})
    thermo=cfg['thermochemistry']
    methods=_method_text(cfg['methods'])
    summary=(f"NEFlow {__version__} results guide\n\nProject: {cfg.get('name',project.name)}\nWorkflow: {cfg['workflow'].upper()}\n"
        f"Original input SHA-256: {cfg.get('input_sha256',structure.get('source_sha256','not recorded'))}\n"
        f"Atoms: {len(atoms)} (original atom numbering). Stereocenters: {len(structure.get('stereocenters',[]))}\n"
        f"Solvent: {json.dumps(cfg.get('solvent',{}),ensure_ascii=False)}. Charge: {cfg.get('charge')}. Multiplicity: {cfg.get('multiplicity')}\n\n"
        f"Conformer search: {json.dumps(search,ensure_ascii=False)}\nMD settings: {json.dumps(cfg.get('sampling',{}),ensure_ascii=False)}\n"
        f"Screening thresholds: {json.dumps(policy,ensure_ascii=False)}\n\nComputational methods\n{methods}\n\n"
        f"Thermochemistry settings: {json.dumps(thermo,ensure_ascii=False)}\n"
        "The free energy is the high-level single-point electronic energy plus the Shermo thermal correction for the same conformer.\n"
        "Boltzmann weight: p_i=exp[-(G_i-G_min)/(RT)] / sum_j exp[-(G_j-G_min)/(RT)].\n"
        f"Retained conformers: {len(ids)}. Sum of weights: {result['population_sum']:.17g}. Repeated discovery of a conformer adds no degeneracy.\n\n"
        "Results files\n1. report.html: Open in a browser to view the methods, numbered structure, conformer table and results.\n"
        "2. conformers.csv: Electronic energies, thermal corrections, total and relative free energies, and Boltzmann weights for each conformer.\n"
        "3. atom_mapping.csv / numbered_structure.svg: Original atom identifiers, connectivity and a numbered 2D diagram.\n"
        "4. stage_summary.csv: Stage status, job identifiers and original record locations.\n"
        "5. result.json: Result metadata, sources and SHA-256 digests for deliverables.\n")
    if cfg['workflow']=='nmr':
        summary+=("6. weighted_shieldings.csv: Final conformer-weighted isotropic shielding constants (σ, ppm).\n"
            "7. per_conformer_shieldings.csv: Shielding constants for each original C/H atom in each conformer, with ungrouped weighted values.\n\n"
            "σ_weighted=sum_i(p_i*σ_i). The final table averages only identified equivalent methyl protons, retains both CH2 proton entries and labels OH protons separately.\n"
            "The results contain isotropic shielding constants (σ). A shielding reference, chemical shifts (δ), calibration fits and DP4+ analysis are outside this calculation.\n"
            "Interpret OH shielding separately because solvent effects, hydrogen bonding and exchange can influence it.\n")
    else:
        summary+=(f"ECD settings: {json.dumps(cfg.get('ecd',{}),ensure_ascii=False)}\n"
            "weighted_ecd.csv is the unshifted, unscaled, conformer-weighted curve computed by Multiwfn for the first selected functional. Individual functional curves are listed below. See per_conformer_transitions.csv for each conformer’s transitions.\n")
        summary += ecd_coverage_text(result)
        if result.get('functional_results'):
            summary+='Selected TDDFT functionals and their results:\n'+'\n'.join(str(b.get('label',b['id']))+': '+str(b['curve_csv']) for b in result['functional_results'])+'\nAll functionals use the same optimized geometries and conformer weights. Curves are reported by functional.\n'
    summary+='Supporting Information (Word): Methods, references, conformer energies and populations, and optimized coordinates. For NMR, it also contains a weighted shielding table. See the associated provenance JSON for inputs and the template hash.\n'
    if result.get('ecd_append'):
        appended = result['ecd_append']
        summary+=('\nAdditional ECD functional: '+appended['functional_label']+'.\n'
            'The conformer search, optimizations, frequencies, single-point energies, thermochemistry and weights come from the parent project. New TDDFT calculations cover all retained conformers.\n'
            'This directory contains spectra, transitions and supporting information for the additional functional. The original results directory remains available.\n'
            'Original results: '+appended['original_result']+'\nAdditional calculation record: '+appended['request']+'\n')
    if duplicate_summary:summary+='\n'+duplicate_summary
    if result.get('nmr_append'):
        appended = result['nmr_append']
        summary+=('\nAdditional NMR shielding calculation: '+appended['functional_label']+'.\n'
            'The validated geometries, frequencies, single-point energies, thermochemistry and weights come from the parent project. New GIAO calculations use the selected functional and basis set.\n'
            'This directory contains weighted shieldings, conformer data and supporting information for the additional method. The original results directory remains available.\n'
            'Original results: '+appended['original_result']+'\nAdditional calculation record: '+appended['request']+'\n')
    if manual_summary:summary+='\n'+manual_summary
    if screen_summary:summary+='\n'+screen_summary
    summary+=("\nQuality checks and limitations\nResult aggregation requires normal termination, validated geometry, atom mapping and stereochemistry, frequency and duplicate checks, and normalized conformer weights.\n"
        "Flexible rings and high-barrier conformations may require more sampling. Experimental validation requires experimental data.\n"
        "Complete logs, trajectories, checkpoint files and audit records remain in the HPC project directory.\n")
    p=folder/'README_results.txt';immutable_text(p,summary,encoding='utf-8-sig');paths.append(str(p))
    # All HTML data are escaped. No external scripts/fonts/network dependency.
    bars=''.join('<div class="barrow"><span>'+_text(p['id'])+'</span><div><i style="width:'+str(100*p['population'])+'%"></i></div><b>'+f"{100*p['population']:.5f}%"+'</b></div>' for p in result['populations'])
    result_table=_table(weighted,['atom_ids','nucleus','weighted_sigma_ppm','equivalence','parent_atom_id']) if weighted else ''
    if cfg['workflow']=='ecd':
        result_table=''.join('<h3>'+_text(label)+'</h3>'+image.read_text(encoding='utf-8') for label,image in ecd_plots if image.name=='ecd_comparison.svg')
        for branch in result.get('functional_results') or [{'id':'default','label':'ECD','curve_csv':str(folder/'weighted_ecd.csv')}]:
            source=common.project_path(project,branch['curve_csv'])
            with source.open(encoding='utf-8-sig',newline='') as f:curve=list(csv.DictReader(f))
            if not curve:raise ValueError('Empty ECD curve in report')
            link=Path(os.path.relpath(source,folder)).as_posix()
            image=folder/('ecd_'+str(branch.get('id','default'))+'.svg')
            result_table+='<h3>'+_text(branch.get('label',branch['id']))+'</h3>'+image.read_text(encoding='utf-8')+'<p><a href="'+_text(link)+'">Download the full curve as CSV</a></p><details><summary>Show curve data</summary>'+_table(curve,list(curve[0]))+'</details>'
    linked=list(dict.fromkeys(str(x) for x in [*result['deliverables'],*paths]))
    links=' · '.join('<a href="'+_text(Path(os.path.relpath(common.project_path(project,x),folder)).as_posix())+'">'+_text(Path(os.path.relpath(common.project_path(project,x),folder)).as_posix())+'</a>' for x in linked)
    page='''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>NEFlow calculation report</title><style>
    body{font-family:"Microsoft YaHei",system-ui,sans-serif;max-width:1180px;margin:32px auto;padding:0 24px;color:#173047;line-height:1.65;background:#f5f8fb}h1,h2{color:#17384d}section{background:white;border:1px solid #dae4ec;border-radius:12px;padding:22px;margin:20px 0}a{color:#126c91}pre{white-space:pre-wrap;overflow-wrap:anywhere;font:inherit}.scroll{overflow:auto}table{border-collapse:collapse;width:100%;font-size:13px}td,th{border-bottom:1px solid #dce5ec;padding:9px;text-align:left;white-space:nowrap}th{background:#edf4f8}svg{max-width:100%;height:auto}.barrow{display:flex;align-items:center;gap:10px;font-size:13px}.barrow span{width:90px}.barrow div{flex:1;background:#eef3f7}.barrow i{display:block;min-height:12px;background:#16899a}.barrow b{width:110px}.note{color:#52677b}@media print{body{background:white;margin:0}section{break-inside:avoid}a{color:inherit}}
    </style><body>'''
    page+='<h1>'+_text(cfg.get('name',project.name))+' · '+cfg['workflow'].upper()+' calculation report</h1><p class="note">NEFlow '+__version__+' · Original input atom numbering · Available offline and printable from the browser</p>'
    page+='<section><h2>Results and files</h2><p>'+links+'</p><p>Retained conformers: '+str(len(ids))+'. Sum of weights: '+format(result['population_sum'],'.17g')+'.</p>'
    if cfg['workflow']=='nmr':page+='<p><strong>Weighted shielding constants (σ, ppm) are reported without a shielding reference or conversion to chemical shifts.</strong></p>'
    else:page+='<pre class="note">'+_text(ecd_coverage_text(result))+'</pre>'
    page+='</section><section><h2>Structure and original atom numbering</h2>'+svg+'<p>The 2D diagram identifies atoms in the 3D calculation input. See atom_mapping.csv for numbering and connectivity for all hydrogen atoms.</p></section>'
    display_fields=['conformer_id','E_opt_hartree','E_SP_hartree','G_thermal_hartree','G_total_hartree','relative_G_kcal_mol','population_percent','minimum_frequency_cm1']
    page+='<section><h2>Conformer weights</h2>'+bars+'</section><section><h2>Conformer energies and quality checks</h2><p>Energies are in Hartree, relative free energies in kcal/mol, populations in percent and minimum frequencies in cm⁻¹. See conformers.csv for source records and log paths.</p>'+_table(conformers,display_fields)+'</section>'
    if duplicate_summary:
        page+='<section><h2>Duplicate conformers after optimization</h2><pre>'+_text(duplicate_summary)+'</pre>'
        if duplicate_rows:page+=_table(duplicate_rows,list(duplicate_rows[0]))
        page+='</section>'
    if manual_summary:
        page+='<section><h2>Manually repaired optimization results</h2><pre>'+_text(manual_summary)+'</pre></section>'
    if screen_summary:
        page+='<section><h2>MD frame screening</h2><pre>'+_text(screen_summary)+'</pre>'
        if screen_tracks:page+=_table(screen_tracks,list(screen_tracks[0]))
        page+='</section>'
    page+='<section><h2>Weighted results</h2>'+result_table+'</section><section><h2>Workflow and calculation settings</h2><pre>'+_text(summary)+'</pre></section>'
    page+='<section><h2>Atom mapping</h2>'+_table(mapping,list(mapping[0]))+'</section><section><h2>Stages and job records</h2>'+_table(origins,['stage','status','job_id','task_count','optimized_count','cluster_count','sources'])+'</section></body></html>'
    p=folder/'report.html';immutable_text(p,page);paths.append(str(p))
    return paths
