"""Transparent graph-based sampling suggestions, not a barrier predictor."""
from copy import deepcopy
import math

from . import common
from . import search_runtime


def _component(graph, seed, blocked):
    seen={seed}; todo=[seed]
    while todo:
        a=todo.pop()
        for b in graph[a]:
            if frozenset((a,b))==blocked or b in seen:continue
            seen.add(b);todo.append(b)
    return seen


def analyze(structure):
    atoms={a['original_id']:a for a in structure['atoms']}
    if sorted(atoms)!=list(range(1,len(atoms)+1)):
        raise common.WorkflowError('Conformer search planning requires consecutive original atom numbers')
    graph={i:set() for i in atoms}; bonds={}
    for bond in structure['bonds']:
        a,b=bond['a'],bond['b'];graph[a].add(b);graph[b].add(a)
        bonds[frozenset((a,b))]=bond
    heavy=lambda i:atoms[i]['element']!='H'
    hn=lambda i:[j for j in graph[i] if heavy(j)]
    aromatic_atoms={i for pair,b in bonds.items() if b.get('aromatic') for i in pair}
    methyl={g['parent_atom_id'] for g in structure.get('methyl_groups',[])}
    # Also identify methyl groups in graph-only fixtures / older structures.
    methyl.update(i for i in atoms if atoms[i]['element']=='C' and len(graph[i])==4
                  and sum(atoms[j]['element']=='H' for j in graph[i])==3)
    carbonyl=set()
    for pair,b in bonds.items():
        if b.get('order')==2:
            a,c=tuple(pair)
            if atoms[a]['element']=='C' and atoms[c]['element'] in ('O','S','N'):carbonyl.add(a)
            if atoms[c]['element']=='C' and atoms[a]['element'] in ('O','S','N'):carbonyl.add(c)
    ring_edges=[]; rotors=[]; excluded=[]; review=[]
    for bond in structure['bonds']:
        a,b=bond['a'],bond['b'];pair=frozenset((a,b))
        if not heavy(a) or not heavy(b):continue
        side=_component(graph,b,pair)
        cyclic=a in side
        if cyclic:
            ring_edges.append((a,b,bond));continue
        if bond.get('order')!=1 or bond.get('aromatic'):continue
        label=lambda x,y:atoms[x]['element']+str(x)+'–'+atoms[y]['element']+str(y)
        reason=None
        if a in methyl or b in methyl:
            reason='Equivalent methyl rotations are grouped under a single orientation'
        elif len(graph[a])==1 or len(graph[b])==1:
            reason='The terminal atom has no movable fragment'
        restricted=((a in carbonyl and atoms[b]['element'] in ('N','O','S')) or
                    (b in carbonyl and atoms[a]['element'] in ('N','O','S')))
        if restricted:reason='This conjugated axis has restricted rotation. Review the target orientation separately'
        if reason:
            excluded.append({'a':a,'b':b,'label':label(a,b),'reason':reason,'restricted':restricted});continue
        # Sterically substituted biaryl axes may identify different stable
        # atropisomers, whose allowed range cannot be inferred from one MOL.
        if a in aromatic_atoms and b in aromatic_atoms:
            def ortho_substituted(i,other):
                return sum(any(heavy(k) and k!=i and not bonds[frozenset((j,k))].get('aromatic') for k in graph[j])
                           for j in hn(i) if j!=other and j in aromatic_atoms)
            if ortho_substituted(a,b)>=2 and ortho_substituted(b,a)>=2:
                item={'a':a,'b':b,'label':label(a,b),'reason':'The linked aromatic rings have ortho substituents on both sides and may form stable atropisomers. Review the full rotation range before scanning'}
                review.append(item);excluded.append(dict(item,restricted=True));continue
        oh=None
        for i,j in ((a,b),(b,a)):
            if atoms[j]['element']=='O' and len(hn(j))==1 and any(atoms[h]['element']=='H' for h in graph[j]):
                oh=(i,j)
        if oh:a,b=oh
        else:
            sb=_component(graph,b,frozenset((a,b)));sa=set(graph)-sb
            if (sum(heavy(i) for i in sb),len(sb),b)>(sum(heavy(i) for i in sa),len(sa),a):a,b=b,a
        sb=_component(graph,b,frozenset((a,b)));sa=set(graph)-sb
        reasons=[]
        if min(sum(heavy(i) for i in sa),sum(heavy(i) for i in sb))>=4:
            reasons.append('Links two larger fragments and may affect the overall fold')
        if oh and any(atoms[j]['element'] in ('N','O','S') and j!=b for j in atoms):
            reasons.append('The OH orientation may change donor–acceptor contacts. Consider alternative hydrogen-bond orientations')
        if len(hn(a))+len(hn(b))>=5:
            reasons.append('Heavy atoms are crowded around the axis. Check orientations for steric interactions')
        if a in aromatic_atoms or b in aromatic_atoms:
            reasons.append('Links an aromatic fragment. Check relative orientation and torsional coupling')
        rotors.append({'a':a,'b':b,'label':label(a,b),'kind':'OH orientation' if oh else 'skeletal rotation axis',
            'priority':'finer scan recommended' if reasons else 'coarse scan','points':6 if reasons else 3,
            'reason':'. '.join(reasons) if reasons else 'Start with a coarse scan of this flexible exocyclic single bond',
            'fragment_atom_ids':sorted(sb-{b})})
    rotors.sort(key=lambda r:(min(r['a'],r['b']),max(r['a'],r['b'])))
    for index, rotor in enumerate(rotors, 1):
        rotor['axis_id'] = 'A' + str(index)
    if len(rotors)<=3:
        for r in rotors:r['points']=6;r['reason']+='. The default is six points because few axes were identified'
    # Nonaromatic ring edges identify a conservative review flag. They do not
    # establish the number, accessibility or actual diversity of ring puckers.
    flex_graph={}
    for a,b,bond in ring_edges:
        if not bond.get('aromatic'):
            flex_graph.setdefault(a,set()).add(b);flex_graph.setdefault(b,set()).add(a)
    flex_regions=[];seen=set()
    for i in sorted(flex_graph):
        if i in seen:continue
        part=_component(flex_graph,i,frozenset());seen.update(part)
        if len(part)>=4:flex_regions.append(sorted(part))
    total=math.prod(r['points'] for r in rotors)
    if not rotors:
        recommended='md';reasons=['No exocyclic axes are available for automatic gentor enumeration. Use single-start MD and check ring conformer coverage']
    elif len(rotors)<=7 and total<=100000 and not flex_regions:
        recommended='gentor';reasons=['Few scan axes and a manageable initial grid','No flexible ring regions were flagged for extra sampling']
    elif flex_regions and len(rotors)<=7 and total<=100000:
        recommended='hybrid';reasons=['Potential flexible ring regions were detected. Combine MD with targeted exocyclic scans','Check coverage of the ring conformers']
    else:
        recommended='md';reasons=['A large grid or many scan axes favor MD with three starting geometries','Hybrid search can sample selected axes in more detail']
    return {'schema_version':1,'classifier':'NEFlow 1.3 structural heuristics; not a validated barrier/population predictor',
        'rotors':rotors,'heavy_rotatable_count':sum(r['kind']=='skeletal rotation axis' for r in rotors),
        'OH_direction_count':sum(r['kind']=='OH orientation' for r in rotors),'scan_axis_count':len(rotors),
        'potential_flexible_ring_regions':flex_regions,'excluded_axes':excluded,'review_required':review,
        'nominal_combinations':total if rotors else 0,'recommended_mode':recommended,'recommendation_reasons':reasons}


def make_search(analysis, mode=None, *, rotors=None, md_starts=None):
    mode=mode or analysis['recommended_mode']
    axes=deepcopy(analysis['rotors'] if rotors is None else rotors)
    targeted=False
    if mode=='hybrid' and rotors is None and (len(axes)>7 or math.prod(r['points'] for r in axes)>100000):
        axes=sorted(axes,key=lambda r:(r['priority']!='finer scan recommended',min(r['a'],r['b'])))[:3]
        targeted=True
    count=math.prod(r['points'] for r in axes)
    return {'mode':mode,'rotors':axes,'md_starts':md_starts if md_starts is not None else (3 if axes else 1),
        'critskip':.75,'nominal_combinations':count,'confirmed_candidate_count':count,'max_candidates':100000,
        'md_start_rmsd_A':.10,'start_candidate_limit':24,
        'selection_note':'The targeted hybrid search scans up to three priority axes listed below' if targeted else 'Scan modes enumerate the listed axes using the displayed point counts. MD mode uses axes to generate starting geometries',
        'classification_status':'structural heuristic; verify sampling adequacy from computed conformers'}


def validate_search(search, structure, analysis=None):
    if not isinstance(search,dict):raise common.WorkflowError('Conformer search settings must be a JSON object')
    analysis=analysis or analyze(structure)
    if analysis['review_required']:
        raise common.NeedsReview('Review the target stereochemistry and rotation ranges for potential atropisomeric axes: '+
                                 ', '.join(x['label'] for x in analysis['review_required']))
    out=deepcopy(search)
    if not isinstance(out.get('rotors',[]),list) or any(not isinstance(axis,dict) for axis in out.get('rotors',[])):
        raise common.WorkflowError('Scan axes must be a list of JSON objects')
    search_runtime.options({'search':out})
    known={frozenset((r['a'],r['b'])):r for r in analysis['rotors']}
    for axis in out.get('rotors',[]):
        if not isinstance(axis,dict):raise common.WorkflowError('A scan axis must be a JSON object')
        key=frozenset((axis.get('a'),axis.get('b')))
        if key not in known:
            raise common.NeedsReview('The axis is absent from the list of available nonequivalent exocyclic rotations. Check original atom numbers and restricted axes')
        # Keep an explicit directed b-side fragment for runtime connectivity proof.
        search_runtime.graph_and_fragment(structure,axis['a'],axis['b'])
        axis.setdefault('reason',known[key]['reason'])
        expected_id=known[key].get('axis_id')
        if axis.get('axis_id',expected_id)!=expected_id:
            raise common.NeedsReview('The scan axis identifier and atom connectivity disagree')
        axis['axis_id']=expected_id
        axis.setdefault('label',known[key]['label'])
    search_runtime.options({'search':out})
    if out.get('mode') in ('md','hybrid') and out.get('md_starts',3)==3 and not out.get('rotors') and not out.get('md_start_files'):
        raise common.NeedsReview('Automatic generation of three distinct starting geometries requires available rotation axes. Select single-start MD or provide three validated XYZ starting geometries')
    if out.get('md_start_files'):
        if out.get('mode') not in ('md','hybrid') or out.get('md_starts',3)!=3:
            raise common.WorkflowError('Explicit XYZ files are for three-start MD. Single-start MD uses the original MOL structure')
        if not isinstance(out['md_start_files'],list) or len(out['md_start_files'])!=3:
            raise common.WorkflowError('Provide exactly three XYZ starting files')
    return out
