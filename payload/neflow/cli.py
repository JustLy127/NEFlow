"""User entry point. Init/plan/status never submit calculations."""
import faulthandler
try:
    faulthandler.enable(all_threads=True)
except (OSError, RuntimeError):
    pass  # Embedded/test stdout may not expose a file descriptor.
import argparse
import getpass
from pathlib import Path
import hashlib
import json
import math
import re
import shutil
import sys
from . import common, profiles
from . import __version__

RESOURCE_KEYS = {'gaussian_cores', 'gaussian_mem_GB', 'slurm_mem_GB', 'walltime_hours',
                 'xtb_cores', 'xtb_mem_GB', 'chunks', 'thermo_cores', 'thermo_mem_GB',
                 'thermo_walltime_hours'}

def apply_site_configuration(config, site):
    """Freeze this site's scheduling/resources without altering scientific routes."""
    values = site.get('resources', {})
    if set(values) - RESOURCE_KEYS:
        raise common.WorkflowError('Unknown resource setting: ' + ', '.join(sorted(set(values) - RESOURCE_KEYS)))
    resources = dict(config['resources'], **values)
    for key, value in resources.items():
        if isinstance(value, bool) or not isinstance(value, int) or not 0 < value < 100000:
            raise common.WorkflowError('Resource must be a positive integer: ' + key)
    if resources['gaussian_mem_GB'] > resources['slurm_mem_GB']:
        raise common.WorkflowError('Gaussian memory cannot exceed requested Slurm memory')
    scheduler = dict(site['scheduler'])
    if scheduler.get('type') != 'slurm':
        raise common.WorkflowError('NEFlow supports Slurm only')
    resources.update(partition=scheduler['partition'], account=scheduler.get('account'), qos=scheduler.get('qos'))
    config.update(resources=resources, scheduler=scheduler, scratch_root=site['scratch_root'])
    return config

def source_stereo_metadata(text):
    """Do not silently discard enhanced stereochemistry unsupported by Babel."""
    if re.search(r'MDLV30/STE(?:REL|RAC)',text):
        raise common.NeedsReview('Relative/racemic enhanced stereochemistry needs an explicit stereoisomer decision')
    absolute=[]
    # Join V3000 continuation lines before reading the STEABS atom list.
    joined=re.sub(r'-\s*\nM  V30\s*',' ',text)
    for count,values in re.findall(r'MDLV30/STEABS\s+ATOMS=\((\d+)\s+([\d\s]+)\)',joined):
        ids=[int(v) for v in values.split()]
        if len(ids)!=int(count): raise common.NeedsReview('Malformed absolute stereochemistry collection')
        absolute.extend(ids)
    return {'has_v3000_collection':'BEGIN COLLECTION' in text,'absolute_stereo_atom_ids':sorted(set(absolute)),
            'handling':'3D fixed-neighbor signed-volume tracking; declared absolute centers cross-checked; relative/racemic groups require review'}

def structure_from_file(path, charge, multiplicity):
    import numpy as np
    from openbabel import openbabel as ob, pybel
    from .xyz_helpers import validate_coordinates, signed_tetrahedral_volume
    extension=path.suffix.lower().lstrip('.')
    if extension not in ('mol','mol2','sdf'): raise common.WorkflowError('Use one 3D MOL, MOL2 or SDF structure')
    enhanced=source_stereo_metadata(path.read_text(encoding='utf-8-sig',errors='replace'))
    molecules=list(pybel.readfile(extension,str(path)))
    if len(molecules)!=1: raise common.NeedsReview('Input must contain exactly one molecule')
    mol=molecules[0]; native=mol.OBMol
    if native.NumAtoms()<3 or len(native.Separate())!=1:
        raise common.NeedsReview('One connected molecule with at least three atoms is required')
    if native.GetDimension()!=3: raise common.NeedsReview('Explicit 3D structure is required')
    if any(a.OBAtom.GetImplicitHCount() for a in mol.atoms):
        raise common.NeedsReview('Input has implicit H atoms. Export explicit hydrogens in Chem3D so original atom labels remain unambiguous')
    if any(a.OBAtom.GetIsotope() for a in mol.atoms):
        raise common.NeedsReview('Explicit isotope labels require a reviewed mass/nucleus profile')
    if int(mol.charge)!=charge: raise common.NeedsReview('Requested charge differs from structure formal charge')
    atoms=[{'original_id':a.idx,'element':ob.GetSymbol(a.atomicnum),'atomic_number':a.atomicnum,
            'coordinates_A':list(a.coords)} for a in mol.atoms]
    if any(a['element'] not in ('H','C','N','O','F','P','S','Cl','Si') for a in atoms):
        raise common.NeedsReview('This validated Pople-basis organic profile needs element/basis review before submission')
    if (sum(a['atomic_number'] for a in atoms)-charge)%2 != (multiplicity-1)%2:
        raise common.NeedsReview('Electron count and spin multiplicity disagree')
    coords=np.asarray([a['coordinates_A'] for a in atoms])
    neighbors={a.idx:sorted(n.GetIdx() for n in ob.OBAtomAtomIter(a.OBAtom)) for a in mol.atoms}
    facade=ob.OBStereoFacade(native)
    stereo=[]
    for a in mol.atoms:
        ids=neighbors[a.idx]
        if facade.HasTetrahedralStereo(a.OBAtom.GetId()):
            if len(ids)!=4: raise common.NeedsReview('Stereocenter requires four explicit atom neighbors')
            volume=signed_tetrahedral_volume(coords,ids)
            if abs(volume)<.1: raise common.NeedsReview('Near-planar stereocenter in source')
            stereo.append({'center_original_id':a.idx,'ordered_neighbors':ids,
                           'sign':1 if volume>0 else -1,'signed_volume_A3':volume})
    if not set(enhanced['absolute_stereo_atom_ids']).issubset({s['center_original_id'] for s in stereo}):
        raise common.NeedsReview('Declared absolute stereocenters do not match the 3D perceived centers')
    bonds=[{'a':b.GetBeginAtomIdx(),'b':b.GetEndAtomIdx(),'order':b.GetBondOrder(),
            'aromatic':b.IsAromatic(),'distance_A':float(np.linalg.norm(coords[b.GetBeginAtomIdx()-1]-coords[b.GetEndAtomIdx()-1]))}
           for b in ob.OBMolBondIter(native)]
    methyl=[]
    for a in atoms:
        ids=neighbors[a['original_id']]
        hydrogens=[i for i in ids if atoms[i-1]['element']=='H']
        if a['element']=='C' and len(ids)==4 and len(hydrogens)==3:
            methyl.append({'parent_atom_id':a['original_id'],'hydrogen_atom_ids':hydrogens})
    value={'atoms':atoms,'bonds':bonds,'stereocenters':stereo,'charge':charge,'multiplicity':multiplicity,
           'formula':mol.formula,'methyl_groups':methyl,'atom_mapping':'unchanged source atom order; XYZ does not independently encode same-element IDs',
           'stereochemistry_source':'source 3D coordinates and Open Babel perceived tetrahedral centers; fixed-neighbor signed volume',
           'enhanced_stereochemistry':enhanced,
           'conversion':{'software':'Open Babel Python API','version':ob.OBReleaseVersion(),'add_hydrogens':False,
                         'coordinate_optimization':False,'atom_reordering':False},
           'source_sha256':common.sha256(path)}
    report=validate_coordinates(coords,value,symbols=[a['element'] for a in atoms])
    if not report['valid']: raise common.NeedsReview('Invalid input geometry: '+str(report['errors']))
    return value

def initialize(args):
    project=Path(args.project).absolute()
    root=common.active_root()
    site=common.load_site(root)
    try: project.resolve().relative_to(root/'projects')
    except ValueError: raise common.WorkflowError('New project must be inside '+str(root/'projects'))
    relative=project.resolve().relative_to(root/'projects')
    if not relative.parts or any(not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*',part) for part in relative.parts):
        raise common.WorkflowError('Use a project folder with ASCII letters, numbers, underscore, dash or dot')
    if args.name and any(c in args.name for c in '\r\n'):
        raise common.WorkflowError('Project display name must be one line')
    if project.exists(): raise common.WorkflowError('Project already exists; use status/resume')
    source=Path(args.input).resolve()
    source.relative_to(root)
    if not source.is_file() or source.is_symlink(): raise common.WorkflowError('Input must be a regular uploaded file')
    ecd=None
    if args.kind=='ecd':
        if args.fwhm is None or args.range_nm is None or args.representation is None:
            raise common.WorkflowError('ECD requires --fwhm, --range-nm MIN MAX and --representation')
        ecd={'fwhm_eV':args.fwhm,'range_nm':args.range_nm,'representation':args.representation}
    cfg=profiles.configuration(args.kind,args.solvent,args.xtb_solvent,args.charge,args.multiplicity,ecd)
    selected_functionals=getattr(args,'td_functionals',None)
    if selected_functionals is not None:
        if args.kind!='ecd':
            raise common.WorkflowError('--td-functionals applies to ECD only')
        profiles.select_ecd_functionals(cfg,selected_functionals,basis=getattr(args,'td_basis',None) or profiles.ECD_DEFAULT_BASIS)
    elif args.kind=='ecd' and getattr(args,'td_basis',None):
        profiles.select_ecd_functionals(cfg,[1],basis=args.td_basis)
    if args.kind=='nmr':
        if getattr(args,'td_basis',None):raise common.WorkflowError('--td-basis applies to ECD only')
        profiles.select_nmr_method(cfg,getattr(args,'nmr_functional',None) or profiles.NMR_DEFAULT_FUNCTIONAL,
            getattr(args,'nmr_basis',None) or profiles.NMR_DEFAULT_BASIS)
    elif getattr(args,'nmr_functional',None) or getattr(args,'nmr_basis',None):
        raise common.WorkflowError('NMR method options apply to NMR only')
    apply_site_configuration(cfg,site)
    structure=structure_from_file(source,args.charge,args.multiplicity)
    search=getattr(args,'search',None)
    search_file=getattr(args,'search_config',None)
    mode=getattr(args,'search_mode',None)
    analysis=None; supplied=[]
    if search is not None and search_file:
        raise common.WorkflowError('Use one search configuration source')
    if search_file:search=common.read_json(search_file)
    if search is not None or mode is not None:
        from . import search_planner
        analysis=search_planner.analyze(structure)
        if search is None:search=search_planner.make_search(analysis,mode)
        elif mode and search.get('mode')!=mode:raise common.WorkflowError('Search mode conflicts with search-config')
        if getattr(args,'md_starts',None) is not None:search=dict(search,md_starts=args.md_starts)
        search=search_planner.validate_search(search,structure,analysis)
        # Copy explicit starting structures into the frozen project. A saved
        # configuration never depends on an external editable start file.
        if search.get('md_start_files'):
            from . import xyz_helpers as xyz
            for name in search['md_start_files']:
                p=Path(name).expanduser()
                if p.is_symlink() or not p.is_file():raise common.WorkflowError('MD starting file must be a regular XYZ file')
                frames=xyz.read_xyz(p)
                if len(frames)!=1:raise common.WorkflowError('Each MD starting file must contain one geometry')
                check=xyz.validate_coordinates(frames[0].coordinates,structure,symbols=frames[0].symbols)
                if not check['valid']:raise common.NeedsReview('MD starting geometry mapping/stereochemistry failed: '+str(p))
                supplied.append(p.read_bytes())
            search['md_start_files']=[f'inputs/md_start_{i:03d}.xyz' for i in range(1,len(supplied)+1)]
        cfg['search']=search
    elif getattr(args,'md_starts',None) is not None:
        raise common.WorkflowError('--md-starts requires --search-mode or --search-config')
    overrides=getattr(args,'sampling_overrides',None) or {}
    for key,value in overrides.items():
        if key not in ('temperature_K','time_ps','step_fs','dump_fs') or isinstance(value,bool) or not isinstance(value,(int,float)) or not math.isfinite(value) or value<=0:
            raise common.WorkflowError('Invalid explicit MD sampling setting: '+key)
    cfg['sampling'].update(overrides)
    if (getattr(args, 'resource_mode', None) or site.get('resource_mode', 'auto')) == 'auto':
        from . import resource_planner
        resource_planner.apply_auto_resources(cfg, structure, site=site)
    else:
        from . import resource_planner
        resource_planner.validate_job_limits(cfg, site.get('resource_limits'))
    token='neflow_'+hashlib.sha256(str(project).encode()).hexdigest()[:24]
    cfg.update(name=args.name or project.name,workspace_root=str(root),project_root=str(project.resolve()),
               audit_task=token,input_sha256=common.sha256(source),profile_version=__version__,
               site_sha256=common.sha256(root/'site.json'))
    from .wizard import import_metadata
    cfg['input_provenance']=import_metadata(root,source)
    for name in ('inputs','jobs','audit','results','stages'): (project/name).mkdir(parents=True,exist_ok=True)
    original=project/'inputs'/('original'+source.suffix.lower()); shutil.copyfile(source,original)
    if common.sha256(original)!=structure['source_sha256'] or cfg['input_sha256']!=structure['source_sha256']:
        raise common.NeedsReview('Input changed during preparation; incomplete snapshot preserved, do not run')
    text=str(len(structure['atoms']))+'\nOriginal source atom order; no optimization\n'
    text+=''.join(a['element']+' '+' '.join(f'{x:.10f}' for x in a['coordinates_A'])+'\n' for a in structure['atoms'])
    (project/'inputs/start.xyz').write_text(text,encoding='ascii')
    common.atomic_json(project/'structure.json',structure);common.atomic_json(project/'config.json',cfg)
    frozen=[project/'config.json',project/'structure.json',original,project/'inputs/start.xyz']
    if analysis is not None:
        common.atomic_json(project/'search_analysis.json',analysis);frozen.append(project/'search_analysis.json')
    for i,data in enumerate(supplied,1):
        p=project/'inputs'/f'md_start_{i:03d}.xyz';p.write_bytes(data);frozen.append(p)
    common.atomic_json(project/'audit/frozen_inputs.json',{str(p.relative_to(project)):common.sha256(p) for p in frozen})
    common.event(project,{'event':'INITIALIZED','source_sha256':cfg['input_sha256'],'software_version':__version__,'jobs_submitted':0})
    return {'project':str(project),'status':'PREPARED','jobs_submitted':0,'atoms':len(structure['atoms']),
            'stereocenters':[s['center_original_id'] for s in structure['stereocenters']],
            'methods':cfg['methods'],'search':cfg.get('search'),'resource_plan':cfg.get('resource_plan'),
            'next':'Review config.json and structure.json; explicitly run after review'}

def replay_shieldings(path):
    """Read-only numerical replay. Does not invoke native software."""
    from .post import boltzmann,weighted_shieldings
    data=common.read_json(path)
    matrix=data['shielding_matrix']; rows=data['conformers']
    ids=[r['conf_id'] for r in rows]
    if ids!=matrix['conformer_ids']: raise common.NeedsReview('Conformer order differs')
    temperature=data['thermochemistry_settings'].get('temperature_K',data['thermochemistry_settings'].get('T_K',298.15))
    _,weights=boltzmann([r['G_total_hartree'] for r in rows],temperature)
    weight_error=max(abs(p-r['population']) for p,r in zip(weights,rows))
    bond_pairs={tuple(sorted((r['atom_id'],i))) for r in data['atom_results'] for i in r['bonded_atom_ids']}
    structure={'atoms':[{'original_id':i,'element':s} for i,s in zip(matrix['atom_ids'],matrix['elements'])],
               'bonds':[{'a':a,'b':b} for a,b in sorted(bond_pairs)],
               'methyl_groups':[{'parent_atom_id':int(re.match(r'C(\d+)',g['group_id']).group(1)),
                                 'hydrogen_atom_ids':g['hydrogen_atom_ids']} for g in data['methyl_groups']]}
    values=weighted_shieldings(structure,matrix['isotropic_ppm'],weights)
    # Compare the weighted per-atom values before grouping equivalent methyl protons.
    raw=values['raw_per_atom']
    expected={r['atom_id']:r['weighted_sigma_ppm'] for r in data['atom_results']}
    observed={r['atom_id']:r['weighted_sigma_ppm'] for r in raw}
    sigma_error=max(abs(observed[i]-sigma) for i,sigma in expected.items())
    if weight_error>1e-10 or sigma_error>1e-9: raise common.NeedsReview('Frozen numerical replay failed')
    return {'complete':True,'read_only':True,'source_sha256':common.sha256(path),'conformers':ids,
            'max_weight_error':weight_error,'max_raw_sigma_error_ppm':sigma_error,
            'grouped_signals':values['rows'],
            'native_quantum_jobs_submitted':0}

def main(argv=None):
    argv=list(sys.argv[1:] if argv is None else argv)
    if not argv:
        if not sys.stdin.isatty():
            print('The interactive wizard requires a terminal. For batch operation, specify a command such as init, plan or run. Use --help for details.',file=sys.stderr);return 2
        argv=['wizard']
    parser=argparse.ArgumentParser(description='NEFlow '+__version__+' audited NMR/ECD workflow')
    parser.add_argument('--version',action='version',version='NEFlow '+__version__)
    sub=parser.add_subparsers(dest='action',required=True)
    p=sub.add_parser('init');p.add_argument('--kind',choices=('nmr','ecd'),required=True)
    p.add_argument('--input',required=True);p.add_argument('--project',required=True);p.add_argument('--name')
    p.add_argument('--solvent',required=True);p.add_argument('--xtb-solvent',required=True)
    p.add_argument('--charge',type=int,required=True);p.add_argument('--multiplicity',type=int,default=1)
    p.add_argument('--representation',choices=('length','velocity'));p.add_argument('--fwhm',type=float)
    p.add_argument('--range-nm',type=float,nargs=2)
    p.add_argument('--td-functionals',type=int,nargs='+',choices=range(1,6),
                   help='ECD TDDFT choices: 1 wB97XD, 2 CAM-B3LYP, 3 PBE0, 4 B3LYP-D3BJ, 5 M06-2X')
    p.add_argument('--nmr-functional',help='NMR GIAO functional: mPW1PW91 (default) or B3LYP')
    p.add_argument('--nmr-basis',help='NMR GIAO basis: one of six DP4+ table choices; default 6-31+G(d,p)')
    p.add_argument('--td-basis',help='ECD TDDFT basis; default 6-311G(d,p)')
    p.add_argument('--search-mode',choices=('md','gentor','hybrid'))
    p.add_argument('--search-config',help='JSON file containing the complete search object')
    p.add_argument('--md-starts',type=int,choices=(1,3))
    p.add_argument('--resource-mode', choices=('auto', 'site'), default=None,
                   help='auto: atom-count stage profiles; site: explicitly use configured fixed resources')
    sub.add_parser('wizard',help='Create or resume projects and view results interactively. HOME and PROJECT settings are optional')
    for action in ('plan','run','resume','status','advance'):
        p=sub.add_parser(action);p.add_argument('--project',required=True)
        if action=='advance':p.add_argument('--execute',action='store_true')
    p=sub.add_parser('worker');p.add_argument('--project',required=True);p.add_argument('--stage',required=True);p.add_argument('--index',type=int,required=True)
    p=sub.add_parser('replay-shieldings');p.add_argument('--json',required=True)
    p=sub.add_parser('replot',help='Replot retained ECD transitions without quantum calculations')
    p.add_argument('--project',required=True);p.add_argument('--functional')
    p.add_argument('--fwhm',type=float);p.add_argument('--range-nm',type=float,nargs=2)
    p=sub.add_parser('ecd-append',help='Preview or append one new TDDFT functional to a completed ECD project')
    p.add_argument('--project',required=True);p.add_argument('--functional',required=True)
    p.add_argument('--nstates',type=int);p.add_argument('--basis')
    p.add_argument('--execute',action='store_true',help='Confirm new TDDFT tasks; default only previews')
    p=sub.add_parser('ecd-append-status',help='List appended ECD calculations and their independent results')
    p.add_argument('--project',required=True);p.add_argument('--attempt')
    p=sub.add_parser('ecd-append-replot',help='Replot a completed ECD addition without new quantum calculations')
    p.add_argument('--project',required=True);p.add_argument('--attempt',required=True)
    p.add_argument('--fwhm',type=float);p.add_argument('--range-nm',type=float,nargs=2)
    p=sub.add_parser('ecd-append-advance',help='Reconcile or continue an existing appended ECD calculation')
    p.add_argument('--project',required=True);p.add_argument('--attempt',required=True)
    p.add_argument('--execute',action='store_true')
    p.add_argument('--controller-token',help=argparse.SUPPRESS)
    p=sub.add_parser('ecd-append-worker',help=argparse.SUPPRESS)
    p.add_argument('--project',required=True);p.add_argument('--attempt',required=True);p.add_argument('--index',type=int,required=True)
    p=sub.add_parser('nmr-append',help='Preview or append a GIAO functional/basis combination to completed NMR')
    p.add_argument('--project',required=True);p.add_argument('--functional',default='mPW1PW91')
    p.add_argument('--basis');p.add_argument('--execute',action='store_true')
    p=sub.add_parser('nmr-append-status',help='List appended NMR calculations and independent results')
    p.add_argument('--project',required=True);p.add_argument('--attempt')
    p=sub.add_parser('nmr-append-advance',help='Reconcile or continue an appended NMR calculation')
    p.add_argument('--project',required=True);p.add_argument('--attempt',required=True)
    p.add_argument('--execute',action='store_true');p.add_argument('--controller-token',help=argparse.SUPPRESS)
    p=sub.add_parser('nmr-append-worker',help=argparse.SUPPRESS)
    p.add_argument('--project',required=True);p.add_argument('--attempt',required=True);p.add_argument('--index',type=int,required=True)
    for action in ('recovery-plan', 'recover'):
        p=sub.add_parser(action);p.add_argument('--project',required=True)
        if action=='recover':p.add_argument('--execute',action='store_true')
    p=sub.add_parser('opt-repair-status',help='Explain opt failures and manual repair file requirements; submits no work')
    p.add_argument('--project',required=True)
    p=sub.add_parser('opt-import',help='Validate repaired Gaussian opt/frequency inputs and logs; commit only with --execute')
    p.add_argument('--project',required=True);p.add_argument('--conformer',required=True)
    p.add_argument('--gjf',required=True);p.add_argument('--log',required=True)
    p.add_argument('--freq-gjf');p.add_argument('--freq-log')
    p.add_argument('--execute',action='store_true',help='Save a validated external result without submitting calculations')
    p=sub.add_parser('recovery-worker');p.add_argument('--project',required=True);p.add_argument('--request-id',required=True)
    p=sub.add_parser('ecd-review');p.add_argument('--project',required=True)
    p=sub.add_parser('ecd-finish');p.add_argument('--project',required=True)
    p.add_argument('--fwhm',type=float);p.add_argument('--range-nm',type=float,nargs=2);p.add_argument('--execute',action='store_true');p.add_argument('--retry',action='store_true')
    p=sub.add_parser('ecd-finish-worker');p.add_argument('--project',required=True);p.add_argument('--attempt',required=True)
    p=sub.add_parser('ecd-supplement-plan');p.add_argument('--project',required=True);p.add_argument('--nstates',type=int,required=True)
    p=sub.add_parser('duplicate-review',help='Review validated post-opt duplicate evidence; submits no calculation')
    p.add_argument('--project',required=True)
    p=sub.add_parser('duplicate-decide',help='Validate explicit duplicate decisions; normal use is through the wizard')
    p.add_argument('--project',required=True);p.add_argument('--decisions',required=True,help='JSON with signature and choices from the current evidence')
    p.add_argument('--signature');p.add_argument('--reviewer',default=None)
    mode=p.add_mutually_exclusive_group()
    mode.add_argument('--save-draft',action='store_true',help='Save partial choices without committing the conformer ensemble')
    mode.add_argument('--save-only',action='store_true',help='Commit the confirmed ensemble without submitting downstream work')
    mode.add_argument('--execute',action='store_true',help='Commit the confirmed ensemble and continue eligible downstream work')
    args=parser.parse_args(argv)
    try:
        if args.action=='wizard':
            from . import wizard
            return wizard.run()
        if args.action=='init': result=initialize(args)
        elif args.action=='replay-shieldings': result=replay_shieldings(args.json)
        else:
            from . import engine,stages,post
            project=Path(args.project).resolve()
            common.require_workspace(common.load_config(project))
            if args.action.startswith('ecd-append'):
                from . import ecd_append
                if args.action=='ecd-append':
                    result=ecd_append.create(project,args.functional,nstates=args.nstates,basis=args.basis,execute=args.execute)
                elif args.action=='ecd-append-status':result=ecd_append.status(project,args.attempt)
                elif args.action=='ecd-append-replot':
                    from . import ecd_append_results
                    result=ecd_append_results.replot(project,args.attempt,fwhm=args.fwhm,range_nm=args.range_nm)
                elif args.action=='ecd-append-advance':
                    result=ecd_append.advance(project,args.attempt,execute=args.execute,controller_token=args.controller_token)
                else:result=ecd_append.worker(project,args.attempt,args.index)
            elif args.action.startswith('nmr-append'):
                from . import nmr_append
                if args.action=='nmr-append':
                    result=nmr_append.create(project,args.functional,basis=args.basis,execute=args.execute)
                elif args.action=='nmr-append-status':result=nmr_append.status(project,args.attempt)
                elif args.action=='nmr-append-advance':
                    result=nmr_append.advance(project,args.attempt,execute=args.execute,controller_token=args.controller_token)
                else:result=nmr_append.worker(project,args.attempt,args.index)
            elif args.action in ('opt-repair-status','opt-import'):
                from . import opt_repair
                if args.action=='opt-repair-status':result=opt_repair.inspect(project)
                else:result=opt_repair.import_result(project,args.conformer,args.gjf,args.log,
                    freq_gjf=args.freq_gjf,freq_log=args.freq_log,execute=args.execute)
            elif args.action in ('duplicate-review','duplicate-decide'):
                from . import duplicate_workflow
                if args.action=='duplicate-review':result=duplicate_workflow.review(project)
                else:
                    decision_data=common.read_json(Path(args.decisions).expanduser())
                    if not isinstance(decision_data,dict):raise common.WorkflowError('Duplicate decision JSON must contain signature and choices')
                    signature=args.signature or decision_data.get('signature')
                    if not signature:raise common.WorkflowError('Duplicate decision evidence signature is required')
                    choices=decision_data.get('choices')
                    if not isinstance(choices,list):raise common.WorkflowError('Duplicate decision choices must be a list')
                    reviewer=args.reviewer or getpass.getuser()
                    if args.save_draft:result=duplicate_workflow.save_draft(project,choices,signature,reviewer=reviewer)
                    elif args.save_only:result=duplicate_workflow.apply_decisions(project,choices,signature,reviewer=reviewer,continue_workflow=False)
                    else:result=duplicate_workflow.confirm(project,choices,signature,reviewer=reviewer,execute=args.execute)
            elif args.action in ('recovery-plan','recover','recovery-worker'):
                from . import recovery
                if args.action=='recovery-plan':result=recovery.plan(project)
                elif args.action=='recover':result=recovery.recover(project,execute=args.execute)
                else:result=recovery.worker(project,args.request_id)
            elif args.action in ('ecd-review','ecd-finish','ecd-finish-worker','ecd-supplement-plan'):
                from . import ecd_recovery
                if args.action=='ecd-review':result=ecd_recovery.review(project)
                elif args.action=='ecd-finish':result=ecd_recovery.request(project,fwhm=args.fwhm,range_nm=args.range_nm,execute=args.execute,retry=args.retry)
                elif args.action=='ecd-finish-worker':result=ecd_recovery.worker(project,args.attempt)
                else:result=ecd_recovery.supplementary_plan(project,args.nstates)
            elif args.action=='replot':
                from . import replot
                result=replot.replot(project,functional=args.functional,fwhm=args.fwhm,range_nm=args.range_nm)
            elif args.action=='worker':
                adapter=post if args.stage=='thermo' else stages
                result=adapter.run_task(project,args.stage,args.index)
                tasks=common.read_json(project/'stages'/args.stage/'tasks.json')
                from . import recovery
                task=recovery.active_task(project,args.stage,tasks[args.index])
                cwd=common.project_path(project,task['workdir'])
                common.atomic_json(cwd/'worker.completed.json',{'complete':True,'stage':args.stage,'index':args.index,
                                   'config_sha256':common.sha256(project/'config.json')})
            elif args.action=='status': result=engine.status(project)
            elif args.action=='plan': result=engine.plan(project)
            else: result=engine.advance(project,execute=args.action in ('run','resume') or args.execute)
        print(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False));return 0
    except (common.WorkflowError,RuntimeError,ValueError,KeyError,OSError) as exc:
        print(json.dumps({'status':'NEEDS_ATTENTION','error':str(exc)},ensure_ascii=False),file=sys.stderr)
        return 2

if __name__=='__main__': raise SystemExit(main())
