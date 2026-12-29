"""Guided terminal plans; draft navigation never submits work."""
from argparse import Namespace
from copy import deepcopy
import getpass
import hashlib
import math
import os
from pathlib import Path
import re
import unicodedata
from . import common, profiles, search_planner
from . import __version__

SOLVENTS={'1':('Chloroform','Chloroform','chcl3'),'2':('Methanol','Methanol','methanol'),
         '3':('DMSO','DMSO','dmso'),'4':('Water','Water','water'),'5':('Acetonitrile','Acetonitrile','acetonitrile')}

class Back(Exception):pass
class SaveDuplicateDraft(Exception):pass
class Navigate(Exception):
    def __init__(self,target):self.target=target

def _ask(prompt,default=None,*,read,write):
    value=read(prompt+(f' [{default}]' if default is not None else '')+' (b to go back): ').strip()
    if value.lower()=='b':raise Back()
    return value if value else (str(default) if default is not None else '')

def _choice(prompt,choices,default=None,*,read,write):
    while True:
        value=_ask(prompt,default,read=read,write=write)
        if value in choices:return value
        write('Enter one of the listed options.')

def _number(prompt,default=None,integer=False,positive=False,*,read,write):
    while True:
        raw=_ask(prompt,default,read=read,write=write)
        try:
            value=int(raw) if integer else float(raw)
            if not math.isfinite(value) or (positive and value<=0):raise ValueError()
            return value
        except ValueError:write('Enter a '+('positive ' if positive else '')+('whole number.' if integer else 'number.'))

def _walk(steps,draft,*,write):
    index=0
    while index<len(steps):
        key,enabled,action=steps[index]
        if not enabled():index+=1;continue
        try:action();index+=1
        except Back:
            previous=index-1
            while previous>=0 and not steps[previous][1]():previous-=1
            if previous<0:raise
            index=previous
        except Navigate as nav:index=next(i for i,s in enumerate(steps) if s[0]==nav.target)
        except ValueError as exc:write('Update the setting: '+str(exc))
    return draft

def upload_files(root):
    folders=[Path(root)/'inbox']
    if os.environ.get('NEFLOW_UPLOAD_DIR'):folders.insert(0,Path(os.environ['NEFLOW_UPLOAD_DIR']).expanduser())
    if Path.cwd() not in folders:folders.append(Path.cwd())
    paths=[];seen=set()
    for folder in folders:
        if folder.is_symlink() or not folder.is_dir():continue
        for p in sorted(folder.iterdir(),key=lambda x:x.name.lower()):
            if p.suffix.lower() not in ('.mol','.mol2','.sdf') or p.is_symlink() or not p.is_file():continue
            resolved=p.resolve()
            metadata=import_metadata(root,resolved)
            identity=(metadata['original_name'],metadata['sha256'])
            if resolved not in seen and identity not in seen:
                seen.update((resolved,identity));paths.append(resolved)
    return paths

def _registry(root):
    path=Path(root)/'inbox/.neflow_imports.json'
    if path.is_symlink():raise common.NeedsReview('The import registry cannot be a symbolic link.')
    value=common.read_json(path) if path.exists() else {'schema_version':1,'entries':{}}
    if value.get('schema_version')!=1 or not isinstance(value.get('entries'),dict):raise common.NeedsReview('The import registry has an unexpected format and needs review.')
    for name,entry in value['entries'].items():
        if (not isinstance(name,str) or '/' in name or '\\' in name or name in ('.','..')
                or Path(name).suffix.lower() not in ('.mol','.mol2','.sdf')
                or not isinstance(entry,dict) or not isinstance(entry.get('original_name'),str)
                or '/' in entry['original_name'] or '\\' in entry['original_name']
                or not isinstance(entry.get('sha256'),str) or not re.fullmatch('[0-9a-f]{64}',entry['sha256'])):
            raise common.NeedsReview('The import registry contains an invalid path or checksum and needs review.')
    return path,value

def import_metadata(root,path):
    if Path(path).is_symlink():raise common.WorkflowError('A structure file cannot be a symbolic link.')
    root=Path(root).resolve();path=Path(path).resolve();_,registry=_registry(root)
    try:name=path.relative_to(root/'inbox').as_posix()
    except ValueError:name=None
    value=registry['entries'].get(name) if name is not None else None
    if value:
        if path.is_symlink() or not path.is_file() or common.sha256(path)!=value['sha256']:raise common.NeedsReview('The registered upload failed verification. The file is retained for review.')
        return dict(value,internal_path=str(path))
    return {'original_name':path.name,'sha256':common.sha256(path),'internal_path':str(path)}

def _safe_stem(name):
    stem=''.join(c if c.isalnum() or c in '._-' else '_' for c in unicodedata.normalize('NFKC',name)).strip('._-') or 'molecule'
    while len(stem.encode('utf-8'))>120:stem=stem[:-1]
    if stem.split('.')[0].upper() in {'CON','PRN','AUX','NUL',*('COM'+str(i) for i in range(1,10)),*('LPT'+str(i) for i in range(1,10))}:stem='molecule_'+stem
    return stem

def import_structure(root,source):
    source=Path(source).expanduser()
    if source.is_symlink() or not source.is_file():raise common.WorkflowError('Upload the structure as a regular file.')
    if source.suffix.lower() not in ('.mol','.mol2','.sdf'):raise common.WorkflowError('Select a MOL, MOL2, or single-structure SDF file.')
    root=Path(root).resolve();folder=common.project_path(root,'inbox')
    if folder.is_symlink():raise common.WorkflowError('The inbox cannot be a symbolic link.')
    folder.mkdir(parents=True,exist_ok=True)
    with common.locked(root,'imports'):
        path,registry=_registry(root);source=source.resolve()
        try:relative=source.relative_to(folder).as_posix()
        except ValueError:relative=None
        if relative in registry['entries']:import_metadata(root,source);return source
        data=source.read_bytes();digest=hashlib.sha256(data).hexdigest()
        for name,entry in registry['entries'].items():
            if entry['sha256']==digest and entry['original_name']==source.name:
                target=folder/name
                if target.is_symlink() or not target.is_file() or target.read_bytes()!=data:raise common.NeedsReview('The uploaded copy failed verification. The file is retained for review.')
                return target
        target=folder/(_safe_stem(source.stem)+'__'+digest[:16]+source.suffix.lower())
        if target.is_symlink():raise common.WorkflowError('Refusing to overwrite a symbolic link.')
        if target.exists() and target.read_bytes()!=data:raise common.NeedsReview('The file contents changed or its abbreviated hash collided with another file. The file is retained for review.')
        if not target.exists():
            with target.open('xb') as stream:stream.write(data)
        if common.sha256(source)!=digest:raise common.NeedsReview('The structure file changed while it was being read.')
        registry['entries'][target.name]={'original_name':source.name,'sha256':digest,'internal_name':target.name,'original_path_at_import':str(source)}
        common.atomic_json(path,registry)
        return target

def _input_file(root,*,read,write):
    paths=upload_files(root);write('\nSelect an uploaded structure or paste its full path:')
    for i,p in enumerate(paths,1):write(f"  {i}. {import_metadata(root,p)['original_name']}  [{p}]")
    while True:
        answer=_ask('Structure file','1' if len(paths)==1 else None,read=read,write=write)
        source=paths[int(answer)-1] if answer.isdigit() and 1<=int(answer)<=len(paths) else Path(answer).expanduser()
        try:
            target=import_structure(root,source)
            return target,Path(import_metadata(root,target)['original_name'])
        except (OSError,common.WorkflowError) as exc:write(str(exc))

def _analysis_text(a,*,write,details=False):
    write('\nStructure analysis:')
    write(f"  Rotatable backbone bonds: {a['heavy_rotatable_count']}, OH directions: {a['OH_direction_count']}, available scan axes: {a['scan_axis_count']}, flexible ring regions: {len(a['potential_flexible_ring_regions'])}")
    names={'gentor':'Systematic gentor scan','md':'Multiple-start MD' if a['rotors'] else 'Single-start MD','hybrid':'Combined gentor and MD search'}
    write('  Recommended starting approach: '+names[a['recommended_mode']]+'. '+a['recommendation_reasons'][0])
    if details:
        for r in a['rotors']:write(f"  {r['axis_id']} {r['label']}: {r['reason']}")
        for r in a['excluded_axes']:write(f"  Excluded from automated scanning: {r['label']}: {r['reason']}")
        if a['potential_flexible_ring_regions']:write('  Scanning bonds outside rings does not enumerate ring flips. Check ring sampling in the MD results.')

def _axis_table(analysis,axes,preview,*,write):
    selected={r.get('axis_id'):r for r in axes}
    write('\nScan axes (A labels identify axes. C/O labels use original atom numbers):')
    write('  Axis   Bond          Type       Points  Status')
    for r in analysis['rotors']:
        active=selected.get(r['axis_id'])
        write(f"  {r['axis_id']:<6} {r['label']:<13} {r['kind']:<10} {(active or r)['points']:<4} {'selected' if active else 'inactive'}")
    if preview:
        write('  Select an axis in the HTML preview to highlight it and the moving fragment. The terminal settings are edited separately.')
        write('  HTML preview: '+preview['html']);write('  SVG atom numbering: '+preview['svg'])

def _scan_axes(analysis,axes,preview,*,read,write,draft=None):
    d=draft if draft is not None else {}
    d.setdefault('axes',deepcopy(axes))
    def select():
        _axis_table(analysis,d['axes'],preview,write=write)
        raw=_ask('Scan axes (all, named axes such as A1,A3, or 0 to clear)',','.join(r['axis_id'] for r in d['axes']) or '0',read=read,write=write)
        d['quick']=raw in ('all3','all6')
        if d['quick']:d['axes']=[dict(r,points=int(raw[-1])) for r in analysis['rotors']];return
        ids={r['axis_id'] for r in analysis['rotors']} if raw=='all' else ({'A'+x.strip().lstrip('Aa') for x in raw.split(',')} if raw!='0' else set())
        known={r['axis_id']:r for r in analysis['rotors']}
        if not ids.issubset(known):raise ValueError('Select axis IDs from the list.')
        old={r['axis_id']:r for r in d['axes']}
        d['axes']=[deepcopy(old.get(r['axis_id'],r)) for r in analysis['rotors'] if r['axis_id'] in ids]
    def points():
        raw=_ask('Points per axis (keep, 3/6/12 for all, or assignments such as A1=6,A3=0)','keep',read=read,write=write)
        if raw=='keep':return
        if raw in ('3','6','12','all3','all6'):
            count=int(raw[-1]) if raw.startswith('all') else int(raw);d['axes']=[dict(r,points=count) for r in d['axes']];return
        changes={};known={r['axis_id']:r for r in analysis['rotors']}
        for token in raw.split(','):
            label,value=token.split('=');label='A'+label.strip().lstrip('Aa');value=int(value)
            if label not in known or value not in (0,3,6,12):raise ValueError('The number of points must be 0, 3, 6, or 12.')
            changes[label]=value
        old={r['axis_id']:r for r in d['axes']}
        for key,value in changes.items():
            if value:old[key]=dict(old.get(key,known[key]),points=value)
            else:old.pop(key,None)
        d['axes']=[old[r['axis_id']] for r in analysis['rotors'] if r['axis_id'] in old]
    _walk([('axes',lambda:True,select),('points',lambda:not d.get('quick'),points)],d,write=write)
    return d['axes']

def _custom(analysis,*,read,write,previous=None,preview=None,draft=None):
    d=draft if draft is not None else {}
    if not d:d.update(deepcopy(previous or {}))
    d.setdefault('mode','gentor' if analysis['rotors'] else 'md');d.setdefault('rotors',deepcopy(analysis['rotors']))
    def mode():
        options={'1':'gentor','2':'md','3':'hybrid'}
        d['mode']=options[_choice('Search mode (1 gentor, 2 MD, 3 combined)',tuple(options),next(k for k,v in options.items() if v==d['mode']),read=read,write=write)]
    def axes():d['rotors']=_scan_axes(analysis,d['rotors'],preview,read=read,write=write,draft=d.setdefault('scan_draft',{}))
    def starts():d['md_starts']=int(_choice('Number of MD starts (1 or 3)',('1','3'),str(d.get('md_starts',3 if d['rotors'] else 1)),read=read,write=write))
    def source():d['source_choice']=_choice('Starting structures (1 generate and check automatically, 2 supply three XYZ files)',('1','2'),d.get('source_choice','2' if d.get('md_start_files') else '1'),read=read,write=write)
    def start_file(index):
        values=d.setdefault('start_files_draft',list(d.get('md_start_files',['','',''])))
        raw=_ask(f'Full path to XYZ starting structure {index+1}',values[index] or None,read=read,write=write);p=Path(raw).expanduser()
        if not p.is_file() or p.is_symlink() or p.suffix.lower()!='.xyz':raise ValueError('Select a regular XYZ file for the starting structure.')
        values[index]=str(p.resolve())
    def maximum():d['max_candidates']=_number('Maximum number of candidate combinations',d.get('max_candidates',100000),integer=True,positive=True,read=read,write=write)
    md=lambda:d['mode'] in ('md','hybrid');scan=lambda:d['mode'] in ('gentor','hybrid')
    explicit=lambda:md() and d.get('md_starts')==3 and d.get('source_choice')=='2'
    steps=[('mode',lambda:True,mode),('axes',scan,axes),('starts',md,starts),('source',lambda:md() and d.get('md_starts')==3,source)]
    steps.extend((f'file{i}',explicit,lambda i=i:start_file(i)) for i in range(3))
    steps.append(('maximum',lambda:scan() and math.prod(r['points'] for r in d['rotors'])>100000,maximum))
    _walk(steps,d,write=write)
    search=search_planner.make_search(analysis,d['mode'],rotors=d['rotors'],md_starts=d.get('md_starts'))
    if explicit():search['md_start_files']=d['start_files_draft']
    if scan() and 'max_candidates' in d:search['max_candidates']=d['max_candidates']
    return search

def choose_search(analysis,structure,*,read,write,previous=None,preview=None,draft=None):
    draft=draft if draft is not None else {}
    _analysis_text(analysis,write=write)
    if analysis['review_required']:raise common.NeedsReview('Stable atropisomers may be present. Specify the target stereochemistry and allowed torsions before proceeding.')
    modes={'1':'gentor','2':'md','3':'hybrid'};recommended=next(k for k,v in modes.items() if v==analysis['recommended_mode'])
    default=draft.get('selection',next((k for k,v in modes.items() if previous and v==previous.get('mode')),recommended))
    while True:
        write('\nConformer search:')
        for key,title in [('1','Systematic gentor scan'),('2','MD (typically one trajectory from each of three distinct starting structures)'),('3','Combined gentor and MD search')]:write(f'  {key}. {title}'+(' [recommended]' if key==recommended else ''))
        write('  4. Custom search settings\n  d. Full structure analysis\n  b. Go back')
        answer=_choice('Choose a conformer search',('1','2','3','4','d'),default,read=read,write=write)
        if answer=='d':_analysis_text(analysis,write=write,details=True);continue
        draft['selection']=answer;default=answer
        try:
            if answer=='4':search=_custom(analysis,read=read,write=write,previous=previous,preview=preview,draft=draft.setdefault('custom',{}))
            else:
                search=deepcopy(previous) if previous and previous.get('mode')==modes[answer] else search_planner.make_search(analysis,modes[answer])
                if search['mode'] in ('gentor','hybrid'):
                    _axis_table(analysis,search['rotors'],preview,write=write)
                    if _choice('Scan settings (1 use current settings, 2 edit axes and angles)',('1','2'),'1',read=read,write=write)=='2':
                        search['rotors']=_scan_axes(analysis,search['rotors'],preview,read=read,write=write,draft=draft.setdefault('scan_'+answer,{}))
                        count=math.prod(r['points'] for r in search['rotors']);search.update(nominal_combinations=count,confirmed_candidate_count=count)
            search=search_planner.validate_search(search,structure,analysis)
            if search['mode']=='hybrid':write('  '+search['selection_note'])
            if search['mode'] in ('gentor','hybrid'):
                write('  Selected scan settings: '+', '.join(f"{r['axis_id']} {r['points']} points" for r in search['rotors']))
                write(f"  Nominal gentor combinations: {search['nominal_combinations']:,} (before clash filtering)")
            if search['mode'] in ('md','hybrid'):
                write(f"  MD: {search['md_starts']} starting structures, one trajectory each.")
                if search['md_starts']==3 and not search.get('md_start_files'):write('  NEFlow checks automatically generated starts for structural diversity after pre-optimization. It stops with a message if too few suitable starts remain.')
            return search
        except Back:continue
        except (common.WorkflowError,ValueError) as exc:write('Revise the search plan: '+str(exc))

def _solvent(kind,*,read,write,previous=None,draft=None):
    d=draft if draft is not None else {}
    d.setdefault('selection',next((k for k,v in SOLVENTS.items() if previous and v[1:]==tuple(previous)), '6' if previous else ('1' if kind=='nmr' else None)))
    if previous:
        d.setdefault('gaussian',previous[0]);d.setdefault('xtb',previous[1])
    def select():
        write('\nSolvent (1 Chloroform, 2 Methanol, 3 DMSO, 4 Water, 5 Acetonitrile, 6 Other)');d['selection']=_choice('Solvent',tuple(SOLVENTS)+('6',),d['selection'],read=read,write=write)
    def identifier(label,key):
        value=_ask(label,d.get(key),read=read,write=write)
        if not re.fullmatch('[A-Za-z][A-Za-z0-9_-]*',value):raise ValueError('Enter the solvent identifier recognized by the program.')
        d[key]=value
    def gaussian():identifier('Gaussian solvent identifier','gaussian')
    def xtb():identifier('xTB solvent identifier','xtb')
    _walk([('select',lambda:True,select),('gaussian',lambda:d['selection']=='6',gaussian),('xtb',lambda:d['selection']=='6',xtb)],d,write=write)
    return SOLVENTS[d['selection']][1:] if d['selection'] in SOLVENTS else (d['gaussian'],d['xtb'])

def _functional_selection(previous=None,*,read,write):
    options=profiles.ecd_functional_options();write('\nECD functional (choose one or more):')
    for item in options:write(f"  {item['id']}. {item['label']}")
    while True:
        raw=_ask('Choose functionals (e.g., 1 or 1,2,3)',','.join(map(str,previous or [1])),read=read,write=write)
        try:
            values=list(dict.fromkeys(int(v.strip()) for v in raw.split(',')))
            if not values or not set(values).issubset({item['id'] for item in options}):raise ValueError()
            return values
        except ValueError:write('Enter listed option numbers separated by commas.')

def _nmr_functional_selection(previous=None,*,read,write):
    options=profiles.nmr_functional_options();write('\nNMR shielding functional:')
    for item in options:write(f"  {item['id']}. {item['label']}")
    default=next((str(x['id']) for x in options if x['key']==previous),'1')
    pick=_choice('Choose an NMR functional',[str(x['id']) for x in options],default,read=read,write=write)
    return next(x['key'] for x in options if str(x['id'])==pick)


def _basis_selection(kind,previous=None,*,read,write):
    options=profiles.nmr_basis_options() if kind=='nmr' else profiles.ecd_basis_options()
    write('\n'+('NMR shielding' if kind=='nmr' else 'ECD TDDFT')+' basis set:')
    for item in options:write(f"  {item['id']}. {item['label']}")
    default=previous or (profiles.NMR_DEFAULT_BASIS if kind=='nmr' else profiles.ECD_DEFAULT_BASIS)
    default=next((str(x['id']) for x in options if x['key']==default),default)
    while True:
        raw=_ask('Choose a basis set number'+(' or enter another Gaussian built-in basis set' if kind=='ecd' else ''),default,read=read,write=write)
        for item in options:
            if raw==str(item['id']) or re.sub(r'\s+','',raw).casefold()==item['key'].casefold():return item['key']
        if kind=='ecd' and not raw.isdigit():
            try:return profiles.gaussian_basis(raw)
            except common.WorkflowError as exc:write(str(exc));continue
        write('Enter a listed basis set number.')


def _configuration(root,kind,d):
    spectral=d.get('spectral',{})
    ecd={'representation':spectral['representation'],'fwhm_eV':spectral['fwhm'],'range_nm':[spectral['low'],spectral['high']]} if kind=='ecd' else None
    cfg=profiles.configuration(kind,*d['solvent'],d['charge'],d['multiplicity'],ecd)
    if kind=='ecd':profiles.select_ecd_functionals(cfg,d['td_functionals'],basis=d.get('td_basis',profiles.ECD_DEFAULT_BASIS))
    else:profiles.select_nmr_method(cfg,d.get('nmr_functional',profiles.NMR_DEFAULT_FUNCTIONAL),d.get('nmr_basis',profiles.NMR_DEFAULT_BASIS))
    from . import cli
    site=common.load_site(root)
    cli.apply_site_configuration(cfg,site)
    cfg['sampling'].update(d.get('sampling',{}))
    if d.get('search'):cfg['search']=d['search']
    if d.get('resource_mode',site.get('resource_mode','auto'))=='auto':
        from . import resource_planner
        resource_planner.apply_auto_resources(cfg,d['structure'],site=site)
    else:
        from . import resource_planner
        resource_planner.validate_job_limits(cfg,site.get('resource_limits'))
    return cfg

def _new(root,kind,*,read,write):
    from . import cli,engine,preflight
    d={'spectral':{},'sampling':{}}
    def input_file():
        source,display=_input_file(root,read=read,write=write)
        if d.get('source')!=source:d.pop('structure',None);d.pop('search',None);d.pop('search_draft',None)
        d.update(source=source,display=display)
    def name():
        base=re.sub('[^A-Za-z0-9_.-]','_',d['display'].stem).strip('_.-') or 'molecule'
        if not base[0].isalnum():base='molecule_'+base
        base+='_'+kind;default=base;number=2
        while (root/'projects'/default).exists():default=base+f'_{number:02d}';number+=1
        value=_ask('Project folder name (letters, numbers, and underscores)',d.get('name',default),read=read,write=write)
        if not re.fullmatch('[A-Za-z0-9][A-Za-z0-9_.-]*',value) or (root/'projects'/value).exists():raise ValueError('The name is invalid or the project already exists.')
        d['name']=value
    def solvent():d['solvent']=_solvent(kind,read=read,write=write,previous=d.get('solvent'),draft=d.setdefault('solvent_draft',{}))
    def charge():d['charge']=_number('Total charge',d.get('charge',0),integer=True,read=read,write=write)
    def spin():
        d['multiplicity']=_number('Spin multiplicity (validated for singlets)',d.get('multiplicity',1),integer=True,positive=True,read=read,write=write)
        if d['multiplicity']!=1:raise ValueError('This release supports singlets. Enter 1.')
        d['structure']=cli.structure_from_file(d['source'],d['charge'],d['multiplicity']);d['analysis']=search_planner.analyze(d['structure'])
    def rep():
        old='1' if d['spectral'].get('representation')=='length' else '2'
        d['spectral']['representation']='length' if _choice('ECD rotatory strength (1 length gauge, 2 velocity gauge)',('1','2'),old,read=read,write=write)=='1' else 'velocity'
    def width():d['spectral']['fwhm']=_number('Line width FWHM (eV)',d['spectral'].get('fwhm',.66667),positive=True,read=read,write=write)
    def low():d['spectral']['low']=_number('Lower wavelength bound (nm)',d['spectral'].get('low',200),positive=True,read=read,write=write)
    def high():
        value=_number('Upper wavelength bound (nm)',d['spectral'].get('high',400),positive=True,read=read,write=write)
        if value<=d['spectral']['low']:raise ValueError('The upper wavelength bound must exceed the lower bound.')
        d['spectral']['high']=value
    def functionals():d['td_functionals']=_functional_selection(d.get('td_functionals'),read=read,write=write)
    def td_basis():d['td_basis']=_basis_selection('ecd',d.get('td_basis'),read=read,write=write)
    def nmr_functional():d['nmr_functional']=_nmr_functional_selection(d.get('nmr_functional'),read=read,write=write)
    def nmr_basis():d['nmr_basis']=_basis_selection('nmr',d.get('nmr_basis'),read=read,write=write)
    def search():
        write(f"\nRead {len(d['structure']['atoms'])} atoms and identified {len(d['structure']['stereocenters'])} stereocenters. Original atom numbering is preserved.")
        d['preview']=preflight.generate(root,d['structure'],d['analysis'],d['display'])
        d['search']=choose_search(d['analysis'],d['structure'],read=read,write=write,previous=d.get('search'),preview=d['preview'],draft=d.setdefault('search_draft',{}))
    md=lambda:d.get('search',{}).get('mode') in ('md','hybrid')
    def sampling_choice():d['sampling_choice']=_choice('MD parameters (1 keep current settings, 2 change duration and temperature)',('1','2'),d.get('sampling_choice','1'),read=read,write=write)
    def time():d['sampling']['time_ps']=_number('Duration of each MD trajectory (ps)',d['sampling'].get('time_ps',100),positive=True,read=read,write=write)
    def temperature():d['sampling']['temperature_K']=_number('MD temperature (K)',d['sampling'].get('temperature_K',400),positive=True,read=read,write=write)
    def confirm():
        try:cfg=_configuration(root,kind,d)
        except common.NeedsReview as exc:
            if d.get('resource_mode',common.load_site(root).get('resource_mode','auto'))=='site':
                raise common.NeedsReview('The fixed resource settings also exceed a configured limit. Check the site settings and reopen the plan: '+str(exc))
            write('Review the automatically proposed resources: '+str(exc))
            if _choice('1 Return to search settings, 2 Use the fixed installation resources',('1','2'),'1',read=read,write=write)=='2':
                d['resource_mode']='site';raise Navigate('confirm')
            raise Navigate('search')
        search=d['search'];project=root/'projects'/d['name']
        write('\nCalculation summary');write(f"  Calculation: {kind.upper()} | Structure: {d['display'].name} | Project: {project}")
        write(f"  Solvent: {d['solvent'][0]} | Total charge: {d['charge']} | Multiplicity: {d['multiplicity']}");write('  Search: '+search['mode'])
        if search['mode'] in ('gentor','hybrid'):write(f"  Nominal gentor combinations: {search['nominal_combinations']:,}")
        if md():
            ps=d['sampling'].get('time_ps',100);temp=d['sampling'].get('temperature_K',400)
            write(f"  MD: {search['md_starts']} starting structures, {ps:g} ps, {temp:g} K per trajectory, {ps*search['md_starts']:g} ps")
        for key in ('opt_route','sp_route'):write('  '+key+': '+cfg['methods'][key])
        if kind=='ecd':
            for method in cfg['methods']['property_methods']:write('  TDDFT: '+method['route'])
            write(f"  Gauge: {d['spectral']['representation']} | FWHM: {d['spectral']['fwhm']:g} eV | Wavelength: {d['spectral']['low']:g}–{d['spectral']['high']:g} nm")
            write(f"  Selected {len(d['td_functionals'])} functionals. Each adds a TDDFT job per conformer and uses the same optimized structures and weights.")
        else:write('  NMR: '+cfg['methods']['property_route'])
        write('  Selection thresholds: '+str(cfg['selection']));r=cfg['resources']
        from . import resource_planner
        write(f"  Partition: {r['partition']} | Resources per job at each stage:")
        for row in resource_planner.summary_rows(cfg):
            displayed={'opt','sp','property','thermo','controller'}
            if search['mode'] in ('md','hybrid'):displayed.add('md')
            if search['mode'] in ('gentor','hybrid'):displayed.add('gentor')
            if row['stage'] not in displayed:continue
            extra=f" | Gaussian memory: {row['gaussian_mem_GB']} GB" if 'gaussian_mem_GB' in row else ''
            write(f"    {row['label']}: {row['cores']} cores, Slurm memory: {row['slurm_mem_GB']} GB"+extra)
        write('  Starting structure pre-optimization and GFN0/GFN2 use the xTB resource settings. Slurm schedules independent jobs.')
        if cfg.get('resource_plan'):write('  These are initial resource estimates. The computing center reviews requests against its partition limits.')
        write('  Outputs: weighted NMR shieldings, HTML report, supporting information (Word), conformer data, and an atom-numbered structure.' if kind=='nmr' else '  Outputs: weighted ECD spectra by functional, comparison plot, HTML report, supporting information (Word), conformer data, and an atom-numbered structure.')
        answer=_choice('1 Save plan, 2 Save and submit, 3 Return to search settings, 4 Configure resources',('1','2','3','4'),'1',read=read,write=write)
        if answer=='3':raise Navigate('search')
        if answer=='4':
            mode=_choice('Resources (1 set automatically by atom count, 2 use the fixed installation settings)',('1','2'),'1',read=read,write=write)
            d['resource_mode']='auto' if mode=='1' else 'site';raise Navigate('confirm')
        d['decision']=answer
    ecd=lambda:kind=='ecd'
    steps=[('input',lambda:True,input_file),('name',lambda:True,name),('solvent',lambda:True,solvent),('charge',lambda:True,charge),('spin',lambda:True,spin),('representation',ecd,rep),('width',ecd,width),('low',ecd,low),('high',ecd,high),('functionals',ecd,functionals),('td_basis',ecd,td_basis),('nmr_functional',lambda:kind=='nmr',nmr_functional),('nmr_basis',lambda:kind=='nmr',nmr_basis),('search',lambda:True,search),('sampling',md,sampling_choice),('time',lambda:md() and d.get('sampling_choice')=='2',time),('temperature',lambda:md() and d.get('sampling_choice')=='2',temperature),('confirm',lambda:True,confirm)]
    _walk(steps,d,write=write)
    spectral=d['spectral'];project=root/'projects'/d['name']
    args=Namespace(kind=kind,input=str(d['source']),project=str(project),name=d['name'],solvent=d['solvent'][0],xtb_solvent=d['solvent'][1],charge=d['charge'],multiplicity=d['multiplicity'],fwhm=spectral.get('fwhm'),range_nm=[spectral['low'],spectral['high']] if kind=='ecd' else None,representation=spectral.get('representation'),td_functionals=d.get('td_functionals'),td_basis=d.get('td_basis'),nmr_functional=d.get('nmr_functional'),nmr_basis=d.get('nmr_basis'),search=d['search'],search_config=None,search_mode=None,md_starts=None,sampling_overrides=d['sampling'] if md() else {})
    args.resource_mode=d.get('resource_mode')
    cli.initialize(args);write('Plan saved: '+str(project))
    if d['decision']=='2':_compact(engine.advance(project,execute=True),project,write=write);write('Slurm advances the workflow through job dependencies. You can close the terminal.')
    else:write("Plan saved without submission. Select 'Continue an existing project' to start it later.")

def _compact(state,project,*,write):
    duplicate_pending=_duplicate_waiting(project,state)
    write('Project status: '+('Waiting for duplicate conformer review' if duplicate_pending else str(state.get('status','Unknown'))))
    for name,entry in state.get('stages',{}).items():
        label='Post-optimization: suspected duplicates awaiting review' if name=='opt' and duplicate_pending else name+': '+entry.get('status','Unknown')
        write('  '+label+((' | Job '+str(entry['job_id'])) if entry.get('job_id') else ''))
    if duplicate_pending:write("Open 'Continue an existing project' and select duplicate conformer review to work with the saved optimization results.")
    if state.get('attention'):write('Action required: '+str(state['attention']))
    if (Path(project)/'results/report.html').exists():write('Results report: '+str(Path(project)/'results/report.html'))
    if (Path(project)/'ecd_additions').is_dir():
        from . import ecd_append
        try:
            for row in ecd_append.status(project).get('attempts',[]):
                method=row.get('method') or {}
                write('  Additional ECD calculation '+str(method.get('label',row['attempt']))+': '+str(row['status'])+' | '+str(row.get('output_dir','pending')))
        except common.WorkflowError as exc:write('Check the additional ECD calculation records: '+str(exc))

    if (Path(project)/'nmr_additions').is_dir():
        from . import nmr_append
        try:
            for row in nmr_append.status(project).get('attempts',[]):
                write('  Additional NMR calculation '+str(row.get('method',{}).get('label',row['attempt']))+': '+str(row['status'])+' | '+str(row.get('output_dir','pending')))
        except common.WorkflowError as exc:write('Check the additional NMR calculation records: '+str(exc))

def _replot(project,*,read,write):
    from . import replot
    datasets=replot.available_datasets(project);d={}
    if not datasets:raise common.WorkflowError('No complete ECD dataset is available for replotting.')
    def functional():
        for i,item in enumerate(datasets,1):write(f"  {i}. {item['label']}")
        pick=int(_choice('Choose the functional to replot',[str(i) for i in range(1,len(datasets)+1)],str(d.get('index',1)),read=read,write=write))
        changed=d.get('index')!=pick;d['index']=pick;d['functional']=datasets[pick-1]['id']
        if changed:d['parameters']=replot.current_parameters(project,d['functional'])
    def width():d['parameters']['fwhm_eV']=_number('Line width FWHM (eV)',d['parameters']['fwhm_eV'],positive=True,read=read,write=write)
    def low():d['low']=_number('Lower wavelength bound (nm)',d['parameters']['range_nm'][0],positive=True,read=read,write=write)
    def high():
        value=_number('Upper wavelength bound (nm)',d['parameters']['range_nm'][1],positive=True,read=read,write=write)
        if value<=d['low']:raise ValueError('The upper wavelength bound must exceed the lower bound.')
        d['parameters']['range_nm']=[d['low'],value]
    def confirm():d['decision']=_choice('1 Generate a new plot, 2 Return to results',('1','2'),'2',read=read,write=write)
    _walk([('functional',lambda:True,functional),('width',lambda:True,width),('low',lambda:True,low),('high',lambda:True,high),('confirm',lambda:True,confirm)],d,write=write)
    if d['decision']=='1':write('New plot saved alongside the original: '+str(replot.replot(project,functional=d['functional'],fwhm=d['parameters']['fwhm_eV'],range_nm=d['parameters']['range_nm'])))

def _append_summary(info,*,write,kind='ecd'):
    label='NMR shielding' if kind=='nmr' else 'TDDFT'
    write('Additional calculation status: '+str(info.get('status','Unknown')))
    method=info.get('method') or {}
    if method:write('  '+label+': '+str(method.get('label',method.get('id','')))+' | '+str(method.get('route','')))
    if info.get('conformer_ids'):write('  Retained conformers: '+', '.join(info['conformer_ids']))
    resource=info.get('resources') or {}
    if resource:
        write('  Per '+label+' job: '+str(resource['cores'])+' cores, Slurm memory '+str(resource['slurm_mem_GB'])+' GB, Gaussian memory '+str(resource['gaussian_mem_GB'])+' GB. ')
        write('  Additional calculations inherit the original property-stage resource settings. Check whether those settings suit the new method.')
    if 'quantum_jobs_to_submit' in info:write('  Pending '+label+' jobs: '+str(info['quantum_jobs_to_submit']))
    elif 'quantum_jobs_submitted' in info:write('  Submitted '+label+' jobs: '+str(info['quantum_jobs_submitted']))
    if info.get('job_id'):write('  Job: '+str(info['job_id']))
    if info.get('output_dir'):write('  Separate results directory: '+str(info['output_dir']))
    if info.get('attention'):write('  Action required: '+str(info['attention']))


def _ecd_append_new(project,*,read,write):
    from . import ecd_append
    cfg=common.read_json(project/'config.json')
    write('\nAdditional ECD calculation. NEFlow reuses the validated optimized geometries, single-point energies, frequencies, and conformer weights.')
    write('Methods used in the original project: '+', '.join(m['label'] for m in profiles.property_methods(cfg)))
    if (project/'ecd_additions').is_dir():
        for row in ecd_append.status(project).get('attempts',[]):
            method=row.get('method') or {}
            write('Additional method already configured: '+str(method.get('label',row['attempt']))+' | '+str(row['status']))
    write('The new functional runs TDDFT on all retained conformers and writes a separate set of results alongside the original results.')
    options=profiles.ecd_functional_options();d={}
    def functional():
        for row in options:write(f"  {row['id']}. {row['label']}")
        selected=_choice('Choose an additional functional',[str(x['id']) for x in options],d.get('functional'),read=read,write=write)
        d['functional']=selected
    def settings():
        d['settings']=_choice('1 Use 6-311G(d,p) and the original excited-state count, 2 Choose basis set and state count',('1','2'),d.get('settings','1'),read=read,write=write)
    def basis():
        d['basis']=_basis_selection('ecd',d.get('basis'),read=read,write=write)
    def nstates():
        match=re.search(r'NStates\s*=\s*(\d+)',profiles.property_methods(cfg)[0]['route'],re.I)
        d['nstates']=_number('Number of excited states',d.get('nstates',int(match.group(1)) if match else 30),integer=True,positive=True,read=read,write=write)
    def confirm():
        kwargs={'basis':d.get('basis') if d['settings']=='2' else profiles.ECD_DEFAULT_BASIS,
                'nstates':d.get('nstates') if d['settings']=='2' else None}
        d['kwargs']=kwargs
        info=ecd_append.plan(project,d['functional'],**kwargs);d['plan']=info
        _append_summary(info,write=write)
        write('  The calculation uses the original solvent, charge, multiplicity, conformer weights, and plot settings.')
        if info['status'] in ('ORIGINAL_REUSED','COMPLETE'):
            write('Complete results are already available for these settings.');d['decision']='0';return
        d['decision']=_choice('1 Confirm and start or continue the jobs above, 0 Go back',('1','0'),'0',read=read,write=write)
    _walk([('functional',lambda:True,functional),('settings',lambda:True,settings),
           ('basis',lambda:d.get('settings')=='2',basis),('nstates',lambda:d.get('settings')=='2',nstates),
           ('confirm',lambda:True,confirm)],d,write=write)
    if d['decision']=='1':
        result=ecd_append.create(project,d['functional'],execute=True,**d['kwargs'])
        _append_summary(result,write=write)
        write("Use 'View or continue additional ECD calculations' to check progress. The separate results directory contains spectra, a report, conformer tables, and supporting information on completion.")


def _ecd_append_replot(project,attempt,*,read,write):
    from . import ecd_append_results
    d={'parameters':ecd_append_results.current_parameters(project,attempt)}
    write('Replot this additional ECD method using its accepted transitions and the original conformer weights. The earlier plot is kept.')
    def width():d['parameters']['fwhm_eV']=_number('Line width FWHM (eV)',d['parameters']['fwhm_eV'],positive=True,read=read,write=write)
    def low():d['low']=_number('Lower wavelength bound (nm)',d['parameters']['range_nm'][0],positive=True,read=read,write=write)
    def high():
        value=_number('Upper wavelength bound (nm)',d['parameters']['range_nm'][1],positive=True,read=read,write=write)
        if value<=d['low']:raise ValueError('The upper wavelength bound must exceed the lower bound.')
        d['parameters']['range_nm']=[d['low'],value]
    def confirm():
        write(f"  FWHM: {d['parameters']['fwhm_eV']} eV | Wavelength range: {d['parameters']['range_nm'][0]}–{d['parameters']['range_nm'][1]} nm. ")
        d['decision']=_choice('1 Generate a new plot and report using existing TDDFT results, 0 Go back',('1','0'),'0',read=read,write=write)
    _walk([('width',lambda:True,width),('low',lambda:True,low),('high',lambda:True,high),('confirm',lambda:True,confirm)],d,write=write)
    if d['decision']=='1':
        result=ecd_append_results.replot(project,attempt,fwhm=d['parameters']['fwhm_eV'],range_nm=d['parameters']['range_nm'])
        write('New plot and report: '+str(result['output_dir']))


def _ecd_appends(project,*,read,write):
    from . import ecd_append
    while True:
        rows=ecd_append.status(project).get('attempts',[])
        if not rows:write('No additional ECD calculations are available.');return
        for n,row in enumerate(rows,1):
            label=(row.get('method') or {}).get('label',row['attempt'])
            write(f"  {n}. {label}: {row['status']} | Results {row.get('output_dir','pending')}")
        pick=_choice('Choose an additional calculation (0 to go back)',[str(i) for i in range(1,len(rows)+1)]+['0'],'0',read=read,write=write)
        if pick=='0':return
        row=ecd_append.status(project,rows[int(pick)-1]['attempt'])
        if row['status']=='COMPLETE':
            _append_summary(row,write=write)
            directory=common.project_path(project,row['output_dir'])
            for path in sorted(directory.iterdir()):write('  '+str(path))
            if _choice('1 Adjust line width or wavelength range and replot, 0 Return to calculation list',('1','0'),'0',read=read,write=write)=='1':
                try:_ecd_append_replot(project,row['attempt'],read=read,write=write)
                except Back:pass
            continue
        preview=ecd_append.advance(project,row['attempt'],execute=False)
        _append_summary(preview,write=write)
        if _choice('1 Check and continue, 0 Return to calculation list',('1','0'),'0',read=read,write=write)=='1':
            _append_summary(ecd_append.advance(project,row['attempt'],execute=True),write=write)


def _nmr_append_new(project,*,read,write):
    from . import nmr_append
    cfg=common.read_json(project/'config.json');d={}
    write('\nAdditional NMR calculation. NEFlow reuses validated optimized geometries, single-point energies, and thermochemical weights and calculates GIAO shieldings for the new method.')
    write('Original method: '+profiles.nmr_method(cfg)['label'])
    def functional():d['functional']=_nmr_functional_selection(d.get('functional'),read=read,write=write)
    def basis():d['basis']=_basis_selection('nmr',d.get('basis'),read=read,write=write)
    def confirm():
        info=nmr_append.plan(project,d['functional'],basis=d['basis'])
        _append_summary(info,write=write,kind='nmr')
        write('The new method writes weighted shieldings, a report, and supporting information to a separate results directory alongside the original.')
        if info['status'] in ('ORIGINAL_REUSED','COMPLETE'):
            write('Complete results are already available for these settings.');d['decision']='0';return
        d['decision']=_choice('1 Confirm and start or continue the jobs above, 0 Go back',('1','0'),'0',read=read,write=write)
    _walk([('functional',lambda:True,functional),('basis',lambda:True,basis),('confirm',lambda:True,confirm)],d,write=write)
    if d['decision']=='1':
        _append_summary(nmr_append.create(project,d['functional'],basis=d['basis'],execute=True),write=write,kind='nmr')
        write("Use 'View or continue additional NMR calculations' to check progress and find the separate results.")


def _nmr_appends(project,*,read,write):
    from . import nmr_append
    while True:
        rows=nmr_append.status(project).get('attempts',[])
        if not rows:write('No additional NMR calculations are available.');return
        for i,row in enumerate(rows,1):
            write(f"  {i}. {row.get('method',{}).get('label',row['attempt'])}: {row['status']} | {row.get('output_dir','pending')}")
        pick=_choice('Choose an additional calculation (0 to go back)',[str(i) for i in range(1,len(rows)+1)]+['0'],'0',read=read,write=write)
        if pick=='0':return
        row=nmr_append.status(project,rows[int(pick)-1]['attempt'])
        if row['status']=='COMPLETE':
            _append_summary(row,write=write,kind='nmr')
            directory=common.project_path(project,row['output_dir'])
            for path in sorted(directory.iterdir()):write('  '+str(path))
            continue
        _append_summary(nmr_append.advance(project,row['attempt'],execute=False),write=write,kind='nmr')
        if _choice('1 Check and continue, 0 Return to calculation list',('1','0'),'0',read=read,write=write)=='1':
            _append_summary(nmr_append.advance(project,row['attempt'],execute=True),write=write,kind='nmr')


def _existing(root,action,*,read,write):
    from . import engine
    directory=root/'projects';projects=sorted([p for p in directory.iterdir() if p.is_dir() and not p.is_symlink() and (p/'config.json').is_file()]) if directory.exists() else []
    if not projects:
        write('This installation has no saved projects.')
        write('The wizard lists projects saved under this installation.')
        return
    while True:
        for i,p in enumerate(projects,1):write(f'  {i}. {p.name}')
        selection=_choice('Choose a project',[str(i) for i in range(1,len(projects)+1)],'1' if len(projects)==1 else None,read=read,write=write);project=projects[int(selection)-1]
        while True:
            try:
                state=engine.status(project);_compact(state,project,write=write)
                if action in ('resume','results') and _duplicate_waiting(project,state):
                    if _choice('1 View and return, 2 Review duplicate conformers after optimization',('1','2'),'1',read=read,write=write)=='2':
                        _duplicates(project,read=read,write=write)
                        continue
                    break
                if action=='results':
                    folder=project/'results';files=sorted(folder.iterdir()) if folder.exists() else []
                    if files:
                        for p in files:write('  '+str(p))
                    else:write('NEFlow writes results to the results directory when the calculation finishes.')
                    cfg=common.read_json(project/'config.json')
                    if cfg.get('workflow')=='ecd':
                        choices=('1','2','3','4') if state.get('status')=='COMPLETE' else ('1','2')
                        prompt='1 Return to project list, 2 Generate or replot ECD spectra'+(', 3 Add a new ECD functional, 4 View or continue additional ECD calculations' if '3' in choices else '')
                        decision=_choice(prompt,choices,'1',read=read,write=write)
                        if decision=='2':
                            try:_ecd_continue(project,read=read,write=write)
                            except Back:pass
                            continue
                        if decision in ('3','4'):
                            try:(_ecd_append_new if decision=='3' else _ecd_appends)(project,read=read,write=write)
                            except Back:pass
                            continue
                    elif cfg.get('workflow')=='nmr' and state.get('status')=='COMPLETE':
                        decision=_choice('1 Return to project list, 2 Add an NMR functional or basis set, 3 View or continue additional NMR calculations',('1','2','3'),'1',read=read,write=write)
                        if decision!='1':
                            try:(_nmr_append_new if decision=='2' else _nmr_appends)(project,read=read,write=write)
                            except Back:pass
                            continue
                    else:_ask('Press Enter to return to the project list','',read=read,write=write)
                elif action=='resume' and state.get('status')!='COMPLETE':
                    if state.get('status')=='NEEDS_ATTENTION':
                        cfg=common.read_json(project/'config.json')
                        choices=('1','2','3') if cfg.get('workflow')=='ecd' else ('1','2')
                        prompt='1 View and return, 2 Check and recover'+(', 3 Generate or replot ECD spectra' if '3' in choices else '')
                        if _opt_repair_available(project,state):
                            choices=choices+('4',);prompt+=', 4 Review optimization failures or import manual repairs'
                        decision=_choice(prompt,choices,'1',read=read,write=write)
                        if decision=='2':_recover(project,read=read,write=write)
                        elif decision=='3':_ecd_continue(project,read=read,write=write)
                        elif decision=='4':
                            _manual_opt(project,read=read,write=write)
                            continue
                    elif _choice('1 View and return, 2 Start or continue the saved plan',('1','2'),'1',read=read,write=write)=='2':_compact(engine.advance(project,execute=True),project,write=write)
                elif action=='resume' and state.get('status')=='COMPLETE' and common.read_json(project/'config.json').get('workflow')=='ecd':
                    decision=_choice('1 Return to project list, 2 Add a new ECD functional, 3 View or continue additional ECD calculations, 4 Replot spectra',('1','2','3','4'),'1',read=read,write=write)
                    if decision!='1':
                        try:({'2':_ecd_append_new,'3':_ecd_appends,'4':_replot}[decision])(project,read=read,write=write)
                        except Back:pass
                        continue
                elif action=='resume' and state.get('status')=='COMPLETE' and common.read_json(project/'config.json').get('workflow')=='nmr':
                    decision=_choice('1 Return to project list, 2 Add an NMR functional or basis set, 3 View or continue additional NMR calculations',('1','2','3'),'1',read=read,write=write)
                    if decision!='1':
                        try:(_nmr_append_new if decision=='2' else _nmr_appends)(project,read=read,write=write)
                        except Back:pass
                        continue
                else:_ask('Press Enter to return to the project list','',read=read,write=write)
                break
            except Back:break

def _recover(project,*,read,write):
    if _duplicate_waiting(project):
        write('Review suspected duplicate conformers after optimization. Existing optimization results are available.')
        if _choice('1 Go back, 2 Review duplicate conformers',('1','2'),'1',read=read,write=write)=='2':
            _duplicates(project,read=read,write=write)
        return
    from . import recovery
    info=recovery.plan(project)
    write('\nRecovery check: '+info['status'])
    for row in info.get('actions',[]):
        write('  '+str(row.get('stage','Workflow'))+' '+str(row.get('tag',row.get('index','')))+': '+str(row['action']))
    write(f"  Tasks to retry: {info.get('additional_task_jobs',0)} | Quantum chemistry jobs: {info.get('additional_quantum_jobs',0)}. Successful results are used as-is.")
    if not info.get('safe'):
        for reason in info.get('blockers',[]):write('  Action required: '+reason)
        if _opt_repair_available(project):
            write("Under 'Continue an existing project', select 'Review optimization failures or import manual repairs' and provide the repaired GJF and complete LOG files.")
        return
    if info['status']=='COMPLETE':write('The project is complete.');return
    write('A separate controller job coordinates recovery. A task with an unsupported checkpoint retries from its original input. MD retries retain their full duration.')
    if _choice('1 Go back, 2 Confirm the recovery plan above',('1','2'),'1',read=read,write=write)=='2':
        result=recovery.recover(project,execute=True)
        write('Recovery status: '+str(result.get('status'))+' | Job: '+str(result.get('job_id','Pending submission')))
        if result.get('status')=='SUBMISSION_RECONCILED':write('The recorded job was reconciled. Check the recovery plan again before confirming the next operation.')


def _opt_repair_available(project,state=None):
    """Display hint only; backend guards verify state and scheduler again."""
    project=Path(project)
    if state is None:
        path=project/'state.json'
        if not path.is_file():return False
        state=common.read_json(path)
    opt=state.get('stages',{}).get('opt',{})
    return (state.get('status')=='NEEDS_ATTENTION' and
            opt.get('status') in ('FAILED','NEEDS_REVIEW','NEEDS_ATTENTION') and
            (project/'stages/opt/tasks.json').is_file())


def _manual_opt(project,*,read,write):
    """Import is explicit, versioned and separate from the resume action."""
    from . import opt_repair
    project=Path(project)
    info=opt_repair.inspect(project)
    write('\nOptimization failure details: '+str(project/'stages/opt/OPT_STATUS.txt'))
    for row in info.get('conformers',info.get('tasks',[])):
        write('  '+str(row.get('tag',row.get('id','')))+': '+str(row.get('status','')))
        if row.get('reason'):write('    '+str(row['reason']))
        if row.get('nonpositive_frequencies_cm1'):
            write('    Nonpositive frequencies (cm⁻¹): '+', '.join(str(x) for x in row['nonpositive_frequencies_cm1']))
        for reason in row.get('issues',[]):write('    '+str(reason))
    write('Provide the Gaussian GJF used for the corrected calculation and the complete LOG. They must document a converged optimization and a frequency calculation at the same geometry.')
    write('Match the project functional, basis set, solvent, dispersion, charge, and multiplicity. Give explicit Cartesian coordinates in the original atom order. A CHK file is optional.')
    write('Imported results use the original conformer ID. The project keeps the original failure records and any conformers still awaiting repair.')
    tasks=common.read_json(project/'stages/opt/tasks.json')
    tags=[t['tag'] for t in tasks]
    while True:
        pick=_choice('1 Select a conformer and verify repair files, 0 Go back',('0','1'),'0',read=read,write=write)
        if pick=='0':return
        d={}
        def conformer():
            for i,tag in enumerate(tags,1):write(f'  {i}. {tag}')
            number=_choice('Choose the original conformer to repair',[str(i) for i in range(1,len(tags)+1)],None,read=read,write=write)
            d['tag']=tags[int(number)-1]
        def mode():d['mode']=_choice('1 Use one complete optimization and frequency LOG, 2 Supply separate optimization and frequency calculations',('1','2'),'1',read=read,write=write)
        def file_path(key,name):
            folder=project/'stages/opt/manual_import'/d['tag']
            default_name={'gjf':'repaired.gjf','log':'repaired.log','freq_gjf':'frequency.gjf','freq_log':'frequency.log'}[key]
            value=_ask(name+' full path',folder/default_name,read=read,write=write)
            # Shell quotes pasted around a path are presentation, never code.
            if len(value)>1 and value[0]==value[-1] and value[0] in ('\"',"'"):value=value[1:-1]
            path=Path(value).expanduser()
            if not path.is_absolute():raise ValueError('Enter the full path on the computing cluster.')
            if path.is_symlink() or not path.is_file():raise ValueError('File missing or not a regular file: '+str(path))
            d[key]=str(path)
        try:
            _walk([('tag',lambda:True,conformer),('mode',lambda:True,mode),
                ('gjf',lambda:True,lambda:file_path('gjf','Optimization GJF')),
                ('log',lambda:True,lambda:file_path('log','Optimization or complete LOG')),
                ('freq_gjf',lambda:d.get('mode')=='2',lambda:file_path('freq_gjf','Frequency GJF')),
                ('freq_log',lambda:d.get('mode')=='2',lambda:file_path('freq_log','Frequency LOG'))],d,write=write)
            kwargs={'freq_gjf':d.get('freq_gjf') if d['mode']=='2' else None,
                    'freq_log':d.get('freq_log') if d['mode']=='2' else None}
            preview=opt_repair.import_result(project,d['tag'],d['gjf'],d['log'],execute=False,**kwargs)
            if preview.get('safe') is False:
                for reason in preview.get('blockers',preview.get('issues',[])):write('  Import blocked: '+str(reason))
                continue
            write('Files verified for '+d['tag']+'. Confirm to save a separate manual repair record. The import does not submit jobs.')
            if _choice('1 Confirm import, 0 Go back',('0','1'),'0',read=read,write=write)!='1':continue
            result=opt_repair.import_result(project,d['tag'],d['gjf'],d['log'],execute=True,**kwargs)
            write('Import status: '+str(result.get('status'))+'. The original inputs, logs, and checkpoints remain available.')
            if result.get('status') not in ('IMPORTED','ALREADY_IMPORTED'):continue
            choice=_choice('1 Import another conformer, 2 Check the updated recovery plan, 0 Go back',('0','1','2'),'0',read=read,write=write)
            if choice=='0':return
            if choice=='2':_recover(project,read=read,write=write);return
        except Back:
            continue
        except (common.WorkflowError,ValueError,OSError) as exc:
            write('Import failed: '+str(exc))
            write('Follow the instructions above before verifying the files again. Existing results remain available.')


def _duplicate_waiting(project,state=None):
    """A cheap display hint only; the backend revalidates all source evidence."""
    project=Path(project)
    config_path=project/'config.json'
    if config_path.is_file() and common.read_json(config_path).get('selection',{}).get('duplicate_policy') != 'manual':
        # Default automatic handling is performed by normal collect/recovery;
        # stale pre-1.4.3 pending files must not force the manual-only submenu.
        return False
    if state is None:
        path=project/'state.json'
        if not path.is_file():return False
        state=common.read_json(path)
    opt=state.get('stages',{}).get('opt',{})
    if opt.get('status')=='COMPLETE':return False
    attention=state.get('attention') or {}
    if attention.get('code') in ('POST_OPT_DUPLICATES','OPT_DUPLICATE_REVIEW'):
        return True
    # Older projects have no typed reason code. A stale pending-pair file
    # cannot turn a later geometry/frequency/hash failure into a review prompt.
    if attention.get('code') or attention.get('stage') not in (None,'opt'):return False
    reason=str(attention.get('reason') or opt.get('error') or '').casefold()
    legacy_duplicate_reason='optimized conformer duplicate evidence requires documented decisions' in reason
    path=project/'stages/opt/duplicate_review.json'
    return (legacy_duplicate_reason and opt.get('status') in ('NEEDS_REVIEW','AWAITING_DUPLICATE_REVIEW')
            and path.is_file() and bool(common.read_json(path).get('pending')))


def _metric(value,digits=6):
    try:
        number=float(value)
        return f'{number:.{digits}f}' if math.isfinite(number) else 'unavailable'
    except (TypeError,ValueError):return 'unavailable'


def _duplicate_group_text(info,group,*,write):
    write('\n'+str(group['id'])+': '+', '.join(group['conformer_ids']))
    conformers={row['id']:row for row in info.get('conformers',[])}
    for identifier in group['conformer_ids']:
        row=conformers.get(identifier,{})
        write('  '+identifier+' | Optimization energy '+_metric(row.get('energy_hartree'),9)+' Hartree')
    for pair in group.get('pairs',[]):
        write('  '+ ' / '.join(pair['conf_ids'])+': ΔE '+_metric(pair.get('energy_gap_kcal_mol'))+' kcal/mol | Fixed-index RMSD '+
              _metric(pair.get('fixed_map_nonmethyl_rmsd_A'))+' Å | Heavy-atom RMSD '+_metric(pair.get('heavy_rmsd_A'))+
              ' Å | Maximum frequency difference '+_metric(pair.get('max_frequency_difference_cm1'),4)+' cm⁻¹')
    write('  Recommended representative: '+str(group.get('recommended_representative','unavailable'))+' (ranked by verified optimization energy).')
    if not group.get('merge_supported'):
        write('  Review individual pairs, keep all conformers after verifying they are distinct, or save a draft to return later. The current evidence is insufficient to merge the whole group.')


def _duplicate_pair_choice(info,pair,*,read,write):
    d={};ids=pair['conf_ids']
    write('\nReview pair: '+' / '.join(ids))
    def action():
        options=('0','1','2') if pair.get('merge_supported') else ('0','2')
        label='0 Save draft and go back, '+('1 Confirm duplicate and merge, ' if '1' in options else '')+'2 Confirm distinct and keep both'
        d['action']=_choice(label,options,'0',read=read,write=write)
        if d['action']=='0':raise SaveDuplicateDraft()
    def representative():
        known={r['id']:r['energy_hartree'] for r in info['conformers']}
        recommended=min(ids,key=lambda x:(known[x],x))
        for i,name in enumerate(ids,1):write(f'  {i}. {name}')
        selected=_choice('Choose the representative conformer to keep',('1','2'),str(ids.index(recommended)+1),read=read,write=write)
        d['representative']=ids[int(selected)-1]
    def reason():
        default=('Confirmed duplicate after reviewing geometry at fixed atom indices, energies, and frequencies. Retain '+d['representative']) if d['action']=='1' else None
        while True:
            value=_ask('Reason for this pair decision',default,read=read,write=write)
            if value and '\r' not in value and '\n' not in value:d['reason']=value;return
            write('Enter the reason for the decision.')
    _walk([('action',lambda:True,action),('representative',lambda:d.get('action')=='1',representative),
           ('reason',lambda:True,reason)],d,write=write)
    row={'conf_ids':list(ids),'action':'merge' if d['action']=='1' else 'retain_both','reason':d['reason']}
    if d['action']=='1':row['representative']=d['representative']
    return row


def _duplicate_group_choice(info,group,*,read,write,existing=None,on_partial=None):
    from . import duplicate_workflow
    d={}
    def action():
        choices=('0','1','2','3') if group.get('merge_supported') else ('0','2','3')
        label='0 Save draft and go back, '+('1 Merge into one conformer, ' if '1' in choices else '')+'2 Confirm distinct and keep all, 3 Review pairs individually'
        d['action']=_choice(label,choices,'0',read=read,write=write)
        if d['action']=='0':raise SaveDuplicateDraft()
    def representative():
        identifiers=group['conformer_ids']
        for i,name in enumerate(identifiers,1):write(f'  {i}. {name}')
        suggestion=group.get('recommended_representative')
        default=str(identifiers.index(suggestion)+1) if suggestion in identifiers else '1'
        choice=_choice('Choose the representative conformer to keep',[str(i) for i in range(1,len(identifiers)+1)],default,read=read,write=write)
        d['representative']=identifiers[int(choice)-1]
    def reason():
        default=('Confirmed duplicates after reviewing geometry at fixed atom indices, energies, and frequencies. Retain '+d['representative']) if d['action']=='1' else None
        while True:
            value=_ask('Reason for this decision (saved with the record)',default,read=read,write=write)
            if value and '\n' not in value and '\r' not in value:d['reason']=value;return
            write('Enter the reason for the decision.')
    def pairs():
        index=0;values=deepcopy(existing or [])
        candidates=[p for p in group['pairs'] if p.get('requires_review',True)]
        while index<len(candidates):
            pair=candidates[index]
            try:
                row=_duplicate_pair_choice(info,pair,read=read,write=write)
                values=[r for r in values if set(r['conf_ids'])!=set(row['conf_ids'])]+[row]
                if on_partial:on_partial(values)
                index+=1
            except Back:
                if index==0:raise
                index-=1
        d['pair_choices']=values
    _walk([('action',lambda:True,action),('representative',lambda:d.get('action')=='1',representative),
           ('pairs',lambda:d.get('action')=='3',pairs),('reason',lambda:d.get('action') in ('1','2'),reason)],d,write=write)
    if d['action']=='3':return d['pair_choices']
    return duplicate_workflow.group_choices(info,group['id'],
        'merge' if d['action']=='1' else 'retain_both',representative=d.get('representative'),reason=d['reason'])


def _duplicates(project,*,read,write):
    """Complete the opt-review branch with explicit choices and continuation."""
    from . import duplicate_workflow
    info=duplicate_workflow.review(project)
    groups=info.get('groups',[])
    write('\nPost-optimization duplicate conformer review. The original optimization results passed verification.')
    write('A merge changes the conformers used in later stages. The project keeps the original structures, logs, and checkpoints.')
    for kind in ('html','svg'):
        path=info.get('evidence',{}).get(kind)
        if path:write('  '+('Evidence page (coordinates, original log paths, and numerical data)' if kind=='html' else 'Atom numbering and superposition plot')+': '+str(path))
    excluded=info.get('excluded_methyl_H_ids',[])
    if excluded:write('  Equivalent methyl hydrogens excluded from fixed-index RMSD: '+', '.join(map(str,excluded)))
    write('  Distance invariants are a screening measure. When reviewing duplicates, check OH orientation, nonequivalent CH₂ hydrogens, and stereochemistry.')
    if info.get('status') in ('DOWNSTREAM_FROZEN','DECISIONS_CONFIRMED'):
        write("The conformer set is confirmed. Use 'Continue an existing project' to check or resume later stages.");return
    if not groups:
        write('No suspected duplicate groups await review.');return
    choices=deepcopy(info.get('draft',{}).get('choices') or (info.get('decisions') or {}).get('decisions',[]))
    reviewer=info.get('draft',{}).get('reviewed_by') or info.get('draft',{}).get('reviewer') or getpass.getuser()
    while True:
        write(f'\nFound {len(groups)} suspected duplicate groups and {len(choices)} saved pair decisions.')
        pick=_choice('1 Review or edit each group, 2 Preview and confirm saved decisions, 0 Save draft and go back',('0','1','2'),'0',read=read,write=write)
        if pick=='0':
            duplicate_workflow.save_draft(project,choices,info['signature'],reviewer=reviewer)
            write('Draft decisions saved without job submission.');return
        if pick=='1':
            reviewer=_ask('Name for the review record',reviewer,read=read,write=write)
            if not reviewer:raise common.WorkflowError('Enter a name for the review record.')
            index=0
            while index<len(groups):
                group=groups[index];_duplicate_group_text(info,group,write=write)
                ids=set(group['conformer_ids'])
                def save_partial(updated):
                    nonlocal choices
                    candidate=[row for row in choices if not set(row.get('conf_ids',[])).issubset(ids)]+updated
                    duplicate_workflow.save_draft(project,candidate,info['signature'],reviewer=reviewer)
                    choices=candidate
                try:
                    existing=[row for row in choices if set(row.get('conf_ids',[])).issubset(ids)]
                    updated=_duplicate_group_choice(info,group,read=read,write=write,existing=existing,on_partial=save_partial)
                    candidate=[row for row in choices if not set(row.get('conf_ids',[])).issubset(ids)]+updated
                    duplicate_workflow.save_draft(project,candidate,info['signature'],reviewer=reviewer)
                    choices=candidate;index+=1
                except Back:
                    duplicate_workflow.save_draft(project,choices,info['signature'],reviewer=reviewer)
                    if index==0:break
                    index-=1
                except SaveDuplicateDraft:
                    duplicate_workflow.save_draft(project,choices,info['signature'],reviewer=reviewer)
                    break
                except (common.WorkflowError,ValueError) as exc:
                    write('Group decision could not be saved: '+str(exc))
            continue
        try:preview=duplicate_workflow.confirm(project,choices,info['signature'],reviewer=reviewer,execute=False)
        except (common.WorkflowError,ValueError) as exc:
            write('Conformer set could not be confirmed: '+str(exc));write('Review each group or save the draft and go back.');continue
        retained=preview.get('retained_ids',[])
        write('\nConfirmed conformer set: '+', '.join(retained))
        write(f'  Retaining {len(retained)} conformers. Single-point and property calculations use this confirmed set. Additional optimization jobs: 0.')
        decision=_choice('0 Return to review, 1 Save decision and continue later, 2 Save decision and continue now',('0','1','2'),'0',read=read,write=write)
        if decision=='0':continue
        if decision=='1':
            result=duplicate_workflow.apply_decisions(project,choices,info['signature'],reviewer=reviewer,continue_workflow=False)
            write("Decision saved. Use 'Continue an existing project' when you are ready to proceed with the existing optimization results.")
        else:
            result=duplicate_workflow.confirm(project,choices,info['signature'],reviewer=reviewer,execute=True)
            continuation=result.get('continuation') or result
            write('Decision saved. Next status: '+str(continuation.get('status','handed off to the workflow controller')))
            if continuation.get('job_id'):write('  Controller job: '+str(continuation['job_id']))
            for row in continuation.get('controllers',{}).values():
                if row.get('job_id') and not row.get('consumed'):write('  Controller job: '+str(row['job_id']))
        return result


def _ecd_continue(project,*,read,write):
    from . import ecd_recovery
    info=ecd_recovery.review(project);coverage=info['coverage'];params=coverage['parameters']
    write('\nECD plotting. Calculation data have passed verification. The original configuration is saved.')
    write(f"  Original range: {params['range_nm'][0]:g}–{params['range_nm'][1]:g} nm | FWHM {params['fwhm_eV']:g} eV. ")
    if not coverage['passed']:
        worst=coverage['worst']
        write('  Coverage advisory. Available excited states fall short of the conservative high-energy margin of twice the FWHM. Plotting over the original range is available.')
        write(f"  Least coverage: {worst['functional_id']}/{worst['conformer_id']} | Highest excitation energy: {worst['highest_excitation_eV']:g} eV. ")
    write('  Plotting uses the existing transitions and conformer weights. Check excited-state convergence separately.')
    while True:
        pick=_choice('1 Plot over the original range, 2 Customize range and FWHM, 3 Preview additional excited-state calculations, 0 Go back',('0','1','2','3'),'1',read=read,write=write)
        if pick=='0':return
        if pick=='3':
            nstates=_number('Planned total number of excited states',50,integer=True,positive=True,read=read,write=write)
            plan=ecd_recovery.supplementary_plan(project,nstates)
            write(f"  Planned: {plan['job_count']} TDDFT jobs with {nstates} states each. This option displays the plan without submitting jobs.")
            for job in plan['jobs']:write('  '+job['functional_id']+'/'+job['conformer_id']+': '+job['route'])
            continue
        width=params['fwhm_eV'];bounds=list(params['range_nm'])
        if pick=='2':
            width=_number('Line width FWHM (eV)',width,positive=True,read=read,write=write)
            low=_number('Lower wavelength bound (nm)',bounds[0],positive=True,read=read,write=write)
            high=_number('Upper wavelength bound (nm)',params['range_nm'][1],positive=True,read=read,write=write)
            if high<=low:write('The upper wavelength bound must exceed the lower bound.');continue
            bounds=[low,high]
        ecd_recovery.request(project,fwhm=width,range_nm=bounds,execute=False)
        write(f'  New plot range: {bounds[0]:g}–{bounds[1]:g} nm | FWHM {width:g} eV. Post-processing uses 1 core and 2 GB, with no new quantum chemistry jobs.')
        if _choice('1 Return and edit, 2 Submit post-processing',('1','2'),'1',read=read,write=write)!='2':continue
        result=ecd_recovery.request(project,fwhm=width,range_nm=bounds,execute=True)
        if result.get('retry_requires_explicit_choice'):
            write('An identical post-processing request failed previously. The original log is available.')
            if _choice('1 Go back, 2 Retry this post-processing job',('1','2'),'1',read=read,write=write)=='2':
                result=ecd_recovery.request(project,fwhm=width,range_nm=bounds,execute=True,retry=True)
        write('Post-processing status: '+str(result.get('status'))+' | Job: '+str(result.get('job_id','Pending submission')))
        return


def run(input_fn=None,output_fn=None):
    read=input_fn or input;write=output_fn or print;root=common.active_root()
    try:
        from .banner import startup_banner
        write(startup_banner())
        write('NEFlow '+__version__+' | NMR / ECD setup wizard');write('Upload your structure to '+str(root/'inbox')+' or paste the file path into the wizard.')
        while True:
            write('\n1 New NMR project\n2 New ECD project\n3 Continue an existing project\n4 View status\n5 View results\n0 Exit');answer=read('Choose an option: ').strip()
            if answer=='0':return 0
            if answer not in ('1','2','3','4','5'):write('Enter one of the listed options.');continue
            try:
                if answer in ('1','2'):_new(root,'nmr' if answer=='1' else 'ecd',read=read,write=write)
                else:_existing(root,{'3':'resume','4':'status','5':'results'}[answer],read=read,write=write)
            except Back:pass
            except (common.WorkflowError,ValueError,KeyError,OSError,RuntimeError) as exc:write('Action required: '+str(exc));write('Return to the menu to review the saved calculation records.')
    except (EOFError,KeyboardInterrupt):write('\nWizard closed. Submitted jobs continue under Slurm and saved projects remain available.');return 0
