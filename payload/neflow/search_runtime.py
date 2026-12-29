"""Native gentor and bounded, validated MD starting geometries.

Candidate generation counts are never statistical populations. Ring pucker and
stable atropisomer enumeration are outside an acyclic torsion scan's scope.
"""
from pathlib import Path
from itertools import product
import math
import re

import numpy as np

from . import common, xyz_helpers as xyz


def options(config):
    search = config.get('search')
    if search is None:
        return {'mode': 'md', 'md_starts': 1, 'rotors': [], 'legacy': True}
    if not isinstance(search, dict) or search.get('mode') not in ('md', 'gentor', 'hybrid'):
        raise common.WorkflowError('Invalid search mode')
    out = dict(search)
    count = out.get('md_starts', 3)
    if isinstance(count, bool) or count not in (1, 3):
        raise common.WorkflowError('MD starting-geometry count must be 1 or 3')
    out['md_starts'] = count
    axes = out.get('rotors', [])
    if not isinstance(axes, list):
        raise common.WorkflowError('Search rotors must be a list')
    seen = set()
    combinations = 1
    for axis in axes:
        a, b, points = axis.get('a'), axis.get('b'), axis.get('points')
        if any(isinstance(v, bool) or not isinstance(v, int) for v in (a, b, points)) or a == b or min(a, b) < 1 or points not in (3, 6, 12):
            raise common.WorkflowError('Invalid torsion axis/point count')
        key = tuple(sorted((a, b)))
        if key in seen:
            raise common.WorkflowError('Repeated torsion axis')
        seen.add(key)
        combinations *= points
    if out['mode'] in ('gentor', 'hybrid'):
        if not axes:
            raise common.WorkflowError('gentor requires at least one selected acyclic torsion axis')
        if out.get('nominal_combinations', combinations) != combinations or out.get('confirmed_candidate_count', combinations) != combinations:
            raise common.WorkflowError('Confirmed gentor combination count differs from selected torsions')
        maximum = out.get('max_candidates', 100000)
        if isinstance(maximum, bool) or not isinstance(maximum, int) or maximum < 1 or combinations > maximum:
            raise common.NeedsReview('Planned gentor combinations exceed the frozen candidate limit; explicitly revise the plan')
    out['nominal_combinations'] = combinations
    cutoff = out.get('critskip', .75)
    if isinstance(cutoff, bool) or not isinstance(cutoff, (int, float)) or not .1 <= cutoff <= 1.5:
        raise common.WorkflowError('Invalid gentor close-contact criterion')
    out['critskip'] = float(cutoff)
    limit = out.get('start_candidate_limit', 24)
    if isinstance(limit, bool) or not isinstance(limit, int) or not 3 <= limit <= 240:
        raise common.WorkflowError('start_candidate_limit must be 3..240')
    out['start_candidate_limit'] = limit
    threshold = out.get('md_start_rmsd_A', .10)
    if isinstance(threshold, bool) or not isinstance(threshold, (float, int)) or not .01 <= threshold <= 2:
        raise common.WorkflowError('Invalid MD starting-geometry diversity threshold')
    out['md_start_rmsd_A'] = float(threshold)
    return out


def graph_and_fragment(reference, a, b):
    atoms = reference['atoms']
    if [x['original_id'] for x in atoms] != list(range(1, len(atoms) + 1)):
        raise common.WorkflowError('Original atom numbering must be contiguous')
    graph = {x['original_id']: set() for x in atoms}
    axis = None
    for bond in reference['bonds']:
        x, y = bond['a'], bond['b']
        graph[x].add(y); graph[y].add(x)
        if {x, y} == {a, b}:
            axis = bond
    if axis is None or axis.get('order') != 1 or axis.get('aromatic'):
        raise common.WorkflowError('A scanned axis must be an existing nonaromatic single bond')
    if atoms[a-1]['element'] == 'H' or atoms[b-1]['element'] == 'H':
        raise common.WorkflowError('Select the parent heavy-atom bond to orient OH/NH; do not rotate an X-H axis')
    seen, pending = {b}, [b]
    while pending:
        node = pending.pop()
        for nxt in graph[node]:
            if {node, nxt} == {a, b}:
                continue
            if nxt not in seen:
                seen.add(nxt); pending.append(nxt)
    if a in seen:
        raise common.WorkflowError('gentor cannot rotate an axis inside a ring')
    return graph, sorted(seen - {b})


def rotate(coordinates, a, b, fragment, degrees):
    result = np.asarray(coordinates, dtype=float).copy()
    axis = result[b-1] - result[a-1]
    norm = np.linalg.norm(axis)
    if norm < .5:
        raise common.NeedsReview('Invalid rotation-axis geometry')
    axis /= norm
    angle = math.radians(degrees)
    ids = np.asarray(fragment, dtype=int) - 1
    if len(ids):
        v = result[ids] - result[b-1]
        result[ids] = (v*math.cos(angle) + np.cross(axis, v)*math.sin(angle)
                       + np.outer(v @ axis, axis)*(1-math.cos(angle)) + result[b-1])
    return result


def gentor_text(search):
    return ''.join(f"{axis['a']}-{axis['b']}\ne{360//axis['points']}\n" for axis in search['rotors']) + f"\nreportfail=1\ncritskip={search['critskip']:.8g}\n"


def diversity_indices(reference):
    equivalent = {i for group in reference.get('methyl_groups', []) for i in group['hydrogen_atom_ids']}
    return [a['original_id']-1 for a in reference['atoms'] if a['original_id'] not in equivalent]


def prepare(project, stage, config):
    from . import stages as s
    project = Path(project); ref = s._reference(project); search = options(config)
    folder = project/'stages'/stage; cwd = folder/'run'
    start = project/'inputs/start.xyz'
    initial = xyz.read_xyz(start)
    if len(initial) != 1:
        raise common.WorkflowError('Search requires exactly one original starting structure')
    s._require_geometry(initial[0], ref, 'search source')
    for axis in search['rotors']:
        graph_and_fragment(ref, axis['a'], axis['b'])
    inputs = [start, project/'config.json', project/'structure.json']
    if stage == 'gentor':
        s._immutable(cwd/'mol.xyz', xyz.format_xyz(initial).encode())
        s._immutable(cwd/'gentor.ini', gentor_text(search).encode())
        inputs.extend([cwd/'mol.xyz', cwd/'gentor.ini'])
    elif stage == 'starts':
        supplied = search.get('md_start_files')
        candidates, origins = [], []
        if supplied:
            if not isinstance(supplied, list) or len(supplied) != search['md_starts']:
                raise common.WorkflowError('Provide exactly the requested number of frozen MD starting files')
            for i, name in enumerate(supplied, 1):
                p = common.project_path(project, name); frames = xyz.read_xyz(p)
                if len(frames) != 1:
                    raise common.WorkflowError('Each supplied MD start must contain one geometry')
                inputs.append(p); candidates.append(frames[0]); origins.append({'kind':'provided','file':str(p),'ordinal':i})
        else:
            candidates.append(initial[0]); origins.append({'kind':'original'})
            axes = search['rotors']
            limit = search['start_candidate_limit']
            # Linear-sized singles first, then bounded coupled pairs. This is
            # deliberately a starting-geometry pool, not a systematic search.
            specs = [(i, angle) for i in range(len(axes)) for angle in (120,240)]
            transformations = [[item] for item in specs]
            transformations += [[(i,120),(j,240)] for i in range(len(axes)) for j in range(i+1,len(axes))]
            for operations in transformations[:max(0,limit-1)]:
                coords = initial[0].coordinates.copy()
                for i, angle in operations:
                    axis = axes[i]; _, fragment = graph_and_fragment(ref, axis['a'], axis['b'])
                    coords = rotate(coords, axis['a'], axis['b'], fragment, angle)
                candidates.append(xyz.XYZFrame(tuple(initial[0].symbols), coords, 'MD starting candidate'))
                origins.append({'kind':'bounded_torsion_perturbation','operations':[{'axis':[axes[i]['a'],axes[i]['b']],'rotation_degrees':angle} for i,angle in operations]})
        valid, rejected, kept_origins = [], [], []
        for i,(frame, origin) in enumerate(zip(candidates,origins),1):
            qc=s._geometry(frame,ref)
            if not qc['valid']:
                rejected.append({'candidate_ordinal':i,'origin':origin,'errors':qc['errors']})
                continue
            valid.append(frame);kept_origins.append(dict(origin,candidate_ordinal=i))
        screen={'generated_count':len(candidates),'accepted_count':len(valid),'rejected':rejected,
                'origins':kept_origins,'purpose':'bounded start preparation, not conformer populations or exhaustive ring sampling'}
        s._save_json(cwd/'candidate_screen.json',screen)
        if any(row['origin']['kind'] != 'bounded_torsion_perturbation' for row in rejected):
            raise common.NeedsReview('An original or provided starting geometry failed validation. See starts/run/candidate_screen.json')
        if len(valid)<search['md_starts']:
            raise common.NeedsReview('Not enough valid candidate starting geometries; inspect starts/run/candidate_screen.json or provide starting structures')
        s._immutable(cwd/'candidates.xyz',xyz.format_xyz(valid).encode())
        inputs.extend([cwd/'candidate_screen.json',cwd/'candidates.xyz'])
    else:
        raise common.WorkflowError('Unknown search preparation stage')
    return [{'index':0,'tag':'run','workdir':str(cwd),'inputs':s._manifest(inputs)}]


def _native_geometry_proof(transcript, reference, axes):
    """gentor perceives bonds from XYZ: demand agreement with original graph."""
    section=re.search(r'Recognized bonds:\s*(.*?)\s*Rotation angle of torsion',transcript,re.S|re.I)
    if not section:
        raise common.NeedsReview('gentor did not report its perceived connectivity')
    observed={tuple(sorted(map(int,p))) for p in re.findall(r'(\d+)\s*-\s*(\d+)',section.group(1))}
    expected={tuple(sorted((b['a'],b['b']))) for b in reference['bonds']}
    if observed != expected:
        raise common.NeedsReview('gentor perceived connectivity differs from the original MOL; do not accept an ambiguous rotation/mapping')
    for axis in axes:
        a,b=axis['a'],axis['b'];_,fragment=graph_and_fragment(reference,a,b)
        pat=rf'Fragment involved in torsion\s+{a}\s*-\s*{b}\s*:[ \t]*\r?\n((?:[ \t]*\d+(?:[ \t]+\d+)*[ \t]*\r?\n)+)'
        m=re.search(pat,transcript,re.I)
        if m is None or sorted(map(int,m.group(1).split())) != fragment:
            raise common.NeedsReview('gentor rotated fragment differs from the original-index graph')
    return {'original_connectivity_agrees':True,'rotated_fragments_agree':True,'atom_mapping':'native original-index fragment validation plus fixed-map geometry/stereochemistry checks'}


def run_task(project, stage, task, config):
    from . import stages as s
    project=Path(project);cwd=Path(task['workdir']);ref=s._reference(project);search=options(config)
    root=Path(config['workspace_root']);timeout=int(config['resources']['walltime_hours']*3600-120)
    if stage=='gentor':
        native=common.run_native(project,stage,'run',[str(root/'bin/gentor')],cwd,
            stdin_bytes=b'\n',stdout_path=cwd/'gentor.stdout',timeout=timeout)
        transcript=(cwd/'gentor.stdout').read_text(errors='replace')
        attempted=re.findall(r'(\d+)\s+conformations were originally generated',transcript,re.I)
        total=re.findall(r'The total number of rotations:\s*(\d+)',transcript,re.I)
        count=search['nominal_combinations']
        if not attempted or not total or int(attempted[-1])!=count or int(total[-1])!=count:
            raise common.NeedsReview('gentor native combination count differs from the frozen plan')
        proof=_native_geometry_proof(transcript,ref,search['rotors'])
        # reportfail=1 in the frozen native input supplies one failed-combination
        # ID per close-contact rejection. A short but well-formed trajectory by
        # itself does not prove that any rejection actually happened.
        failed_ids=list(map(int,re.findall(r'^\s*Failed conf:\s*(\d+)\b',transcript,re.I|re.M)))
        failed_set=set(failed_ids)
        all_passed=bool(re.search(r'All conformations passed check',transcript,re.I))
        all_failed=bool(re.search(r'All conformations failed to pass check',transcript,re.I))
        trajectory=cwd/'traj.xyz'
        frames=xyz.read_xyz(trajectory) if trajectory.exists() else []
        issues=[]
        if len(failed_set)!=len(failed_ids) or any(i<1 or i>count for i in failed_ids):
            issues.append('native rejected-combination IDs are repeated or outside the planned range')
        if all_passed and (failed_ids or len(frames)!=count):
            issues.append('native all-passed report contradicts its rejection evidence or trajectory count')
        if all_failed and (len(failed_ids)!=count or frames):
            issues.append('native all-failed report lacks complete rejection evidence or has unexpected output')
        if len(frames)!=count-len(failed_ids):
            issues.append('trajectory count differs from planned combinations minus documented native rejections')
        if issues:
            s._save_json(cwd/'candidate_screen.json',{'passed':False,'planned_combinations':count,
                'native_output_count':len(frames),'native_rejected_combination_ids':failed_ids,
                'native_rejection_evidence':str(cwd/'gentor.stdout'),'issues':issues})
            raise common.NeedsReview('gentor output/rejection count accounting failed: '+'; '.join(issues))
        surviving_ids=[i for i in range(1,count+1) if i not in failed_set]
        accepted,rejected,origins=[],[],[]
        for i,frame in enumerate(frames,1):
            combination=surviving_ids[i-1]
            qc=s._geometry(frame,ref)
            if qc['valid']:
                accepted.append(frame);origins.append({'kind':'gentor','native_output_ordinal':i,
                    'combination_ordinal':combination,
                    'native_comment':frame.comment,'native_comment_indices':frame.comment_indices,
                    'raw_xyz':str(cwd/'traj.xyz')})
            else:
                rejected.append({'native_output_ordinal':i,'combination_ordinal':combination,'errors':qc['errors']})
        qc={'passed':bool(accepted),'planned_combinations':count,'native_output_count':len(frames),
            'native_close_contact_rejections':len(failed_ids),'native_rejected_combination_ids':failed_ids,
            'native_surviving_combination_ids':surviving_ids,'geometry_rejections':rejected,
            'accepted_count':len(accepted),'mapping':proof,'origins':origins,
            'native_rejection_evidence':str(cwd/'gentor.stdout'),
            'ring_coverage':'acyclic rotations only; no flexible-ring enumeration claim'}
        s._save_json(cwd/'candidate_screen.json',qc)
        if not accepted:
            raise common.NeedsReview('No gentor candidates passed original-mapping geometry checks')
        s._immutable(cwd/'accepted.xyz',xyz.format_xyz(accepted).encode())
        return s._finish(project,task,[cwd/'gentor.stdout',cwd/'traj.xyz',cwd/'candidate_screen.json',cwd/'accepted.xyz'],native=native,qc=qc,
            trajectory=str(cwd/'accepted.xyz'),candidate_provenance=origins)
    frames=xyz.read_xyz(cwd/'candidates.xyz');screen=common.read_json(cwd/'candidate_screen.json')
    candidate_origins=screen.get('origins',[])
    if len(candidate_origins)!=len(frames) or screen.get('accepted_count')!=len(frames):
        raise common.NeedsReview('Starting-candidate geometry/provenance count differs from the frozen plan')
    supplied=bool(search.get('md_start_files'))
    expected_kinds=({'provided'} if supplied else {'original','bounded_torsion_perturbation'})
    if (not frames or any(row.get('kind') not in expected_kinds for row in candidate_origins)
            or (not supplied and (candidate_origins[0]['kind']!='original'
                or sum(row['kind']=='original' for row in candidate_origins)!=1))):
        raise common.NeedsReview('Starting-candidate provenance is not a recognized original/provided/generated pool')
    report_path=cwd/'optimized_candidate_screen.json'
    rows=[{'optimized_candidate_ordinal':i,'origin':origin,'status':'PENDING'}
          for i,origin in enumerate(candidate_origins,1)]
    report={'schema_version':1,'policy':'reject documented invalid automatic torsion candidates only',
            'requested_count':search['md_starts'],'candidate_count':len(frames),
            'md_start_rmsd_A':search['md_start_rmsd_A'],
            'source_sha256':s._manifest([cwd/'candidate_screen.json',cwd/'candidates.xyz']),
            'candidates':rows,'screening_complete':False,'passed':False,'status':'SCREENING'}
    def save_screen(status, *, passed=False):
        report.update(status=status,passed=passed,
            processed_count=sum(row['status']!='PENDING' for row in rows),
            accepted_candidate_ordinals=[row['optimized_candidate_ordinal'] for row in rows if row['status']=='ACCEPTED'],
            rejected_candidate_ordinals=[row['optimized_candidate_ordinal'] for row in rows
                                         if row['status'] in {'REJECTED_GEOMETRY', 'REJECTED_PREOPT'}])
        common.atomic_json(report_path,report)
    save_screen('SCREENING')
    optimized,accepted_ordinals,receipts,outputs=[],[],[],[cwd/'candidate_screen.json',cwd/'candidates.xyz',report_path]
    rejectable_geometry_errors={'reference_bond_length','new_heavy_covalent_contact',
                                'nonbonded_close_contact','possible_proton_transfer','stereo_inversion','stereo_near_planar'}
    for i,frame in enumerate(frames,1):
        work=cwd/f'candidate_{i:03d}';row=rows[i-1]
        rejectable = not supplied and row['origin']['kind'] == 'bounded_torsion_perturbation'
        raw_files = [work/name for name in ('start.xyz', 'xtb.out', 'xtb.out.stderr',
                                           'xtbopt.log', 'xtbopt.xyz', 'NOT_CONVERGED')]
        try:
            s._immutable(work/'start.xyz',xyz.format_xyz([frame]).encode())
            native=common.run_native(project,stage,f'candidate_{i:03d}',
                [str(root/'bin/xtb'),str(work/'start.xyz'),'--gfn','0','--opt','--chrg',str(config['charge']),'--uhf',str(config['multiplicity']-1)],
                work,stdout_path=work/'xtb.out',timeout=timeout,allow_nonzero_exit=rejectable)
            evidence = [path for path in raw_files if path.is_file()]
            exit_code = native['exit_code']
            not_converged = (work/'NOT_CONVERGED').is_file()
            row.update(native=native, files_sha256=s._manifest(evidence),
                       native_exit_code=exit_code, not_converged_file=not_converged)
            reason = None
            if exit_code != 0:
                reason = f'GFN0-xTB exited with code {exit_code}'
            elif not_converged:
                reason = 'GFN0-xTB wrote a NOT_CONVERGED marker'
            elif 'GEOMETRY OPTIMIZATION CONVERGED' not in (work/'xtb.out').read_text(errors='replace').upper():
                reason = 'GFN0-xTB output lacks the geometry convergence marker'
            else:
                try:
                    result = xyz.read_xyz(work/'xtbopt.xyz')
                except (OSError, ValueError) as error:
                    reason = 'Cannot read GFN0-xTB optimized geometry: ' + str(error)
                else:
                    if len(result) != 1:
                        reason = 'GFN0-xTB optimized geometry must contain exactly one XYZ frame'
            if reason:
                row['reason'] = reason
                if not rejectable:
                    raise common.NeedsReview(reason)
                row['status'] = 'REJECTED_PREOPT'
                receipts.append(native);outputs.extend(evidence);save_screen('SCREENING')
                continue
            geometry=s._geometry(result[0],ref)
            row['geometry_qc'] = geometry
            # Never reinterpret a malformed result or a missing/reordered atom
            # as an ordinary rejected torsion. Only generated geometries may
            # be rejected, with the full unmodified QC evidence retained.
            if not geometry['valid']:
                errors=geometry.get('errors',[])
                if rejectable and errors and all(e.get('type') in rejectable_geometry_errors for e in errors):
                    row.update(status='REJECTED_GEOMETRY',reason='Generated torsion candidate failed unchanged geometry/stereochemistry checks')
                    receipts.append(native);outputs.extend(evidence);save_screen('SCREENING')
                    continue
                raise common.NeedsReview(f'Original/provided or malformed optimized MD start candidate {i} failed geometry checks; see '+str(report_path))
            row['status']='ACCEPTED'
            optimized.append(result[0]);accepted_ordinals.append(i)
            receipts.append(native);outputs.extend(evidence);save_screen('SCREENING')
        except (common.WorkflowError, OSError, ValueError) as error:
            row.update(status='BLOCKED',error=type(error).__name__+': '+str(error))
            evidence=[path for path in raw_files if path.is_file()]
            row.setdefault('files_sha256',s._manifest(evidence))
            save_screen('BLOCKED')
            raise
    report['screening_complete']=True
    if len(optimized)<search['md_starts']:
        save_screen('INSUFFICIENT_VALID_CANDIDATES')
        raise common.NeedsReview('Too few valid preoptimized MD starting candidates after screening. See '+str(report_path))
    indices=diversity_indices(ref);threshold=search['md_start_rmsd_A'];selected=[0];comparisons=[]
    for i in range(len(optimized)):
        for j in range(i):
            comparisons.append({'a':accepted_ordinals[j],'b':accepted_ordinals[i],
                                'rmsd_A':xyz.kabsch_rmsd(optimized[j].coordinates[indices],optimized[i].coordinates[indices])})
    while len(selected)<search['md_starts']:
        ranked=[(min(xyz.kabsch_rmsd(optimized[i].coordinates[indices],optimized[j].coordinates[indices]) for j in selected),i)
                for i in range(len(optimized)) if i not in selected]
        if not ranked or max(ranked)[0]<threshold:
            common.atomic_json(cwd/'diversity_failed.json',{'selected_candidates':[accepted_ordinals[i] for i in selected],'threshold_A':threshold,'all_pair_comparisons':comparisons})
            save_screen('INSUFFICIENT_DIVERSITY')
            raise common.NeedsReview('GFN0-preoptimized starting geometries collapsed to fewer distinct conformers than requested; supply different starts or revise the documented plan')
        selected.append(max(ranked)[1])
    origins=[]
    for number,i in enumerate(selected,1):
        original_ordinal=accepted_ordinals[i]
        target=cwd/f'start_{number:03d}.xyz';s._immutable(target,xyz.format_xyz([optimized[i]]).encode());outputs.append(target)
        origins.append({'id':f'start_{number:03d}','file':str(target),'origin':candidate_origins[original_ordinal-1],
            'optimized_candidate_ordinal':original_ordinal,'optimized_file':str(cwd/f'candidate_{original_ordinal:03d}'/'xtbopt.xyz')})
    report['selected_candidate_ordinals']=[accepted_ordinals[i] for i in selected]
    save_screen('PASSED',passed=True)
    qc={'passed':True,'requested_count':search['md_starts'],'selected_count':len(origins),
        'candidate_count':len(frames),'accepted_candidate_ordinals':accepted_ordinals,
        'rejected_candidate_ordinals':report['rejected_candidate_ordinals'],
        'candidate_screen':str(report_path),
        'diversity_rmsd_A':threshold,'diversity_atom_ids':[i+1 for i in indices],
        'equivalent_methyl_protons_excluded':True,'all_pair_comparisons':comparisons,
        'preoptimization':'GFN0-xTB, same as legacy --omd preoptimization; MD uses --md to avoid a second unverified collapse',
        'ring_coverage':'different acyclic starts do not establish different ring puckers'}
    s._save_json(cwd/'start_diversity.json',qc);outputs.append(cwd/'start_diversity.json')
    return s._finish(project,task,outputs,native=receipts,qc=qc,starts=origins)


def collect(project, stage, tasks, done, sources):
    from . import stages as s
    if len(tasks)!=1 or len(done)!=1:
        raise common.NeedsReview('Search generator must have one audited worker')
    result={'complete':True,'sources':sources,'qc':done[0]['qc']}
    if stage=='gentor':
        result.update(trajectory=done[0]['trajectory'],candidate_provenance=done[0]['candidate_provenance'])
    else:
        result['starts']=done[0]['starts']
    return result
