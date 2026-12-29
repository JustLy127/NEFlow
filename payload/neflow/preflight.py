"""Offline input/axis preview. Depiction copies never alter molecular inputs."""
from pathlib import Path
import hashlib
import html
import json
import math

from . import common


def _layout(structure):
    from openbabel import openbabel as ob
    mol=ob.OBMol();mol.BeginModify()
    for atom in structure['atoms']:
        item=mol.NewAtom();item.SetAtomicNum(ob.GetAtomicNum(atom['element']))
        item.SetVector(*atom.get('coordinates_A',[0.,0.,0.]))
    for bond in structure['bonds']:
        mol.AddBond(bond['a'],bond['b'],bond.get('order',1))
        if bond.get('aromatic'):
            native=mol.GetBond(bond['a'],bond['b'])
            if native:native.SetAromatic()
            mol.GetAtom(bond['a']).SetAromatic();mol.GetAtom(bond['b']).SetAromatic()
    mol.EndModify()
    drawing=ob.OBMol(mol);op=ob.OBOp.FindType('gen2D')
    if not op or not op.Do(drawing):raise common.WorkflowError('Open Babel could not generate the numbered 2D structure')
    expected=[a['element'] for a in structure['atoms']]
    if [ob.GetSymbol(a.GetAtomicNum()) for a in ob.OBMolAtomIter(drawing)]!=expected:
        raise common.NeedsReview('The 2D depiction changed the original atom order')
    before={tuple(sorted((b['a'],b['b']))) for b in structure['bonds']}
    after={tuple(sorted((b.GetBeginAtomIdx(),b.GetEndAtomIdx()))) for b in ob.OBMolBondIter(drawing)}
    if before!=after:raise common.NeedsReview('The 2D depiction changed the original connectivity')
    return [(a.GetX(),a.GetY()) for a in ob.OBMolAtomIter(drawing)]


def _svg(structure, positions):
    if len(positions)!=len(structure['atoms']) or not all(math.isfinite(x) for p in positions for x in p):
        raise common.NeedsReview('The numbered diagram has incomplete coordinates')
    xs=[p[0] for p in positions];ys=[p[1] for p in positions]
    scale=min(1250/max(max(xs)-min(xs),1),850/max(max(ys)-min(ys),1))
    points=[(75+(x-min(xs))*scale,75+(max(ys)-y)*scale) for x,y in positions]
    parts=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1400 1000" role="img" aria-label="Diagram of original atom numbering and scan axes">',
           '<style>.bond{stroke:#64748b;stroke-width:2}.atom text{font:14px Arial;fill:#172033;text-anchor:middle;dominant-baseline:central}.atom circle{fill:white;stroke:#cbd5e1}.bond.axis-active{stroke:#dc2626;stroke-width:8}.atom.endpoint circle{fill:#fee2e2;stroke:#dc2626;stroke-width:3}.atom.moving circle{fill:#dbeafe;stroke:#2563eb;stroke-width:2}</style>']
    for bond in structure['bonds']:
        a,b=bond['a'],bond['b'];x1,y1=points[a-1];x2,y2=points[b-1]
        parts.append(f'<g class="bond" data-a="{a}" data-b="{b}"><line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}"/>')
        order=bond.get('order',1)
        if order>1:
            norm=math.hypot(x2-x1,y2-y1) or 1;dx=-(y2-y1)/norm*5;dy=(x2-x1)/norm*5
            parts.append(f'<line x1="{x1+dx:.2f}" y1="{y1+dy:.2f}" x2="{x2+dx:.2f}" y2="{y2+dy:.2f}"/>')
        parts.append('</g>')
    for atom,(x,y) in zip(structure['atoms'],points):
        atom_id=atom['original_id'];label=html.escape(atom['element']+str(atom_id))
        parts.append(f'<g class="atom" id="atom-{atom_id}" transform="translate({x:.2f},{y:.2f})"><circle r="18"/><text>{label}</text></g>')
    parts.append('<text x="30" y="980" style="font:16px Arial;fill:#475569">The 2D diagram identifies atoms. Refer to the original 3D structure for stereochemistry. </text>')
    parts.append('</svg>');return ''.join(parts)


def generate(root, structure, analysis, source=None):
    """Return absolute paths to immutable preview assets, before job submission."""
    baseline=json.dumps({'structure':structure,'analysis':analysis},sort_keys=True,ensure_ascii=False).encode('utf-8')
    identity=hashlib.sha256(baseline+('\n'+(Path(source).name if source else 'Input structure')).encode('utf-8')).hexdigest()
    folder=common.project_path(Path(root).resolve(),'previews/'+identity[:24])
    if folder.is_symlink():raise common.NeedsReview('The preview directory cannot be a symbolic link')
    folder.mkdir(parents=True,exist_ok=True)
    payload={'schema_version':1,'source_sha256':structure.get('source_sha256'),
             'input_snapshot_sha256':hashlib.sha256(baseline).hexdigest(),'preview_identity':identity,'axes':analysis['rotors'],
             'original_atom_labels':{str(a['original_id']):a['element']+str(a['original_id']) for a in structure['atoms']},
             'depiction_only':True,'preview_changes_parameters':False}
    svg=_svg(structure,_layout(structure))
    safe_json=json.dumps(payload,ensure_ascii=False).replace('<','\\u003c').replace('>','\\u003e').replace('&','\\u0026')
    rows=''.join('<tr tabindex="0" data-axis="'+html.escape(r['axis_id'],quote=True)+'"><td>'+html.escape(r['axis_id'])+'</td><td>'+html.escape(r['label'])+'</td><td>'+html.escape(r['kind'])+'</td><td>'+str(r['points'])+'</td><td>'+html.escape(', '.join(payload['original_atom_labels'][str(i)] for i in r['fragment_atom_ids']))+'</td></tr>' for r in analysis['rotors'])
    title=html.escape(Path(source).name if source else 'Input structure')
    page='''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>NEFlow atom numbering and scan axis preview</title><style>body{font:16px Arial,"Microsoft YaHei",sans-serif;margin:24px;color:#172033}main{max-width:1500px;margin:auto}svg{width:100%;max-height:75vh;border:1px solid #dbe2ea}table{border-collapse:collapse;width:100%}td,th{padding:10px;text-align:left;border:1px solid #dbe2ea}th{background:#eef3fa}tr[data-axis]{cursor:pointer}tr.selected{background:#fee2e2}button{padding:8px 16px;margin:12px 0}#selected{padding:12px 0}</style><main><h1>'''+title+''' atom numbering and scan axes</h1><p>Axis labels identify the available rotations. Atom labels show the element and atom number in the original structure. Select a row to highlight the axis endpoints in red and the rotating fragment in blue. The endpoints are fixed while the other atoms in the fragment on the b side rotate.</p><p>This preview helps identify atoms and axes. Set and confirm the scan in the terminal. The table shows suggested points for all identified axes.</p>'''+svg+'''<button id="clear">Clear highlight</button><div id="selected" aria-live="polite">No axis selected</div><table><thead><tr><th>Axis</th><th>Endpoints a–b</th><th>Type</th><th>Suggested points</th><th>Atoms in rotating fragment</th></tr></thead><tbody>'''+rows+'''</tbody></table></main><script type="application/json" id="axis-data">'''+safe_json+'''</script><script>const data=JSON.parse(document.getElementById('axis-data').textContent);function clear(){document.querySelectorAll('.axis-active,.endpoint,.moving,.selected').forEach(x=>x.classList.remove('axis-active','endpoint','moving','selected'));document.getElementById('selected').textContent='No axis selected'}function show(id){clear();const axis=data.axes.find(a=>a.axis_id===id);if(!axis)return;document.querySelectorAll('.bond').forEach(x=>{if((+x.dataset.a===axis.a&&+x.dataset.b===axis.b)||(+x.dataset.a===axis.b&&+x.dataset.b===axis.a))x.classList.add('axis-active')});axis.fragment_atom_ids.forEach(i=>document.getElementById('atom-'+i)?.classList.add('moving'));[axis.a,axis.b].forEach(i=>document.getElementById('atom-'+i)?.classList.add('endpoint'));document.querySelector('[data-axis="'+id+'"]').classList.add('selected');document.getElementById('selected').textContent=id+' '+axis.label+' · Rotating fragment: '+axis.fragment_atom_ids.map(i=>data.original_atom_labels[i]).join(', ')}document.querySelectorAll('[data-axis]').forEach(x=>{x.addEventListener('click',()=>show(x.dataset.axis));x.addEventListener('keydown',e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();show(x.dataset.axis)}})});document.getElementById('clear').addEventListener('click',clear);</script></html>'''
    page=page.replace('This preview helps identify atoms and axes. ','The 2D diagram identifies atoms. Refer to the original 3D structure for stereochemistry. This preview helps identify atoms and axes. ')
    for name,text in [('numbered_axes.svg',svg),('preview.html',page),('axis_mapping.json',json.dumps(payload,ensure_ascii=False,indent=2)+'\n')]:
        target=folder/name
        if target.is_symlink():raise common.NeedsReview('Preview files cannot be symbolic links')
        data=text.encode('utf-8')
        if target.exists() and target.read_bytes()!=data:raise common.NeedsReview('The existing preview changed and has been retained for review')
        if not target.exists():target.write_bytes(data)
    if json.dumps({'structure':structure,'analysis':analysis},sort_keys=True,ensure_ascii=False).encode('utf-8')!=baseline:
        raise common.NeedsReview('Generating the preview changed the input record')
    return {key:str(folder/name) for key,name in [('html','preview.html'),('svg','numbered_axes.svg'),('mapping','axis_mapping.json')]}
