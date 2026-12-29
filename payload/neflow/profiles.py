"""Explicit profiles copied from the user's established methods."""
import re
from .common import WorkflowError

NMR_DEFAULT_FUNCTIONAL = 'mPW1PW91'
NMR_DEFAULT_BASIS = '6-31+G(d,p)'
ECD_DEFAULT_BASIS = '6-311G(d,p)'


def nmr_functional_options():
    return [{'id': 1, 'key': 'mPW1PW91', 'slug': 'mpw1pw91', 'label': 'mPW1PW91'},
            {'id': 2, 'key': 'B3LYP', 'slug': 'b3lyp', 'label': 'B3LYP'}]


def nmr_basis_options():
    return [{'id': i, 'key': basis, 'label': basis, 'slug': slug}
            for i, (basis, slug) in enumerate([
                ('6-31G(d)', '6_31g_d'), ('6-31G(d,p)', '6_31g_dp'),
                ('6-31+G(d,p)', '6_31plusg_dp'), ('6-311G(d)', '6_311g_d'),
                ('6-311G(d,p)', '6_311g_dp'), ('6-311+G(d,p)', '6_311plusg_dp')], 1)]


def ecd_basis_options():
    return [{'id': 1, 'key': ECD_DEFAULT_BASIS, 'label': ECD_DEFAULT_BASIS},
            {'id': 2, 'key': '6-31+G(d,p)', 'label': '6-31+G(d,p)'}]


def _option(options, value, label):
    if isinstance(value, bool):
        raise WorkflowError('Invalid ' + label)
    token = re.sub(r'\s+', '', str(value)).casefold()
    matches = [x for x in options if token in
               {str(x['id']), x['key'].casefold(), x.get('slug', '').casefold()}]
    if len(matches) != 1:
        raise WorkflowError('Unsupported ' + label + ': ' + str(value))
    return matches[0]


def gaussian_basis(value):
    """Only self-contained native basis names; whitespace within a name is benign."""
    if not isinstance(value, str):
        raise WorkflowError('Use a self-contained Gaussian built-in basis name')
    value = re.sub(r'\s+', '', value)
    if (not re.fullmatch(r'[A-Za-z0-9+*,()_-]+', value)
            or value.casefold() in {'gen', 'genecp', 'chkbasis'}):
        raise WorkflowError('Use a self-contained Gaussian built-in basis name')
    return value


def select_nmr_method(cfg, functional=NMR_DEFAULT_FUNCTIONAL, basis=NMR_DEFAULT_BASIS):
    if cfg.get('workflow') != 'nmr':
        raise WorkflowError('NMR method selection is only available for NMR')
    f = _option(nmr_functional_options(), functional, 'NMR functional')
    b = _option(nmr_basis_options(), basis, 'NMR basis')
    route = (f"#p {f['key']}/{b['key']} NMR=GIAO "
             f"SCRF=(IEFPCM,Solvent={cfg['solvent']['gaussian']})")
    cfg['methods']['property_route'] = route
    cfg['methods']['nmr_property_method'] = {
        'id': f['slug'] + '_' + b['slug'], 'label': f['label'] + '/' + b['key'],
        'functional': f['key'], 'basis': b['key'], 'route': route}
    return cfg


def nmr_method(cfg):
    """Read exact frozen settings, including legacy single-route NMR projects."""
    if cfg.get('workflow') != 'nmr':
        raise WorkflowError('NMR method requested for another workflow')
    route = cfg['methods']['property_route']
    match = re.search(r'^\s*#[pnt]?\s+([^/\s]+)/([^\s]+)', route, re.I)
    if not match:
        raise WorkflowError('Cannot identify the frozen NMR property method')
    f = _option(nmr_functional_options(), match.group(1), 'NMR functional')
    b = _option(nmr_basis_options(), match.group(2), 'NMR basis')
    row = {'id': f['slug'] + '_' + b['slug'], 'label': f['label'] + '/' + b['key'],
           'functional': f['key'], 'basis': b['key'], 'route': route}
    saved = cfg['methods'].get('nmr_property_method')
    if saved is not None and saved != row:
        raise WorkflowError('NMR method metadata and property route differ')
    return row


def ecd_functional_options():
    """Menu labels are independent of Gaussian's native route tokens."""
    return [
        {'id': 1, 'key': 'wB97XD', 'slug': 'wb97xd', 'label': 'ωB97X-D', 'gaussian_keyword': 'wB97XD', 'empirical_dispersion': None},
        {'id': 2, 'key': 'CAM-B3LYP', 'slug': 'cam_b3lyp', 'label': 'CAM-B3LYP', 'gaussian_keyword': 'CAM-B3LYP', 'empirical_dispersion': None},
        {'id': 3, 'key': 'PBE0', 'slug': 'pbe0', 'label': 'PBE0', 'gaussian_keyword': 'PBE1PBE', 'empirical_dispersion': None},
        {'id': 4, 'key': 'B3LYP-D3BJ', 'slug': 'b3lyp_d3bj', 'label': 'B3LYP-D3BJ', 'gaussian_keyword': 'B3LYP', 'empirical_dispersion': 'GD3BJ'},
        {'id': 5, 'key': 'M06-2X', 'slug': 'm06_2x', 'label': 'M06-2X', 'gaussian_keyword': 'M062X', 'empirical_dispersion': None},
    ]


def select_ecd_functionals(cfg, ids, basis=ECD_DEFAULT_BASIS, nstates=30):
    """Freeze explicitly selected TD methods, preserving geometry and energies."""
    if cfg.get('workflow') != 'ecd':
        raise WorkflowError('TD functional selection is only available for ECD')
    if isinstance(ids, str):
        ids = ids.split(',')
    if not isinstance(ids, (list, tuple)) or not ids:
        raise WorkflowError('Select at least one ECD functional')
    basis = gaussian_basis(basis)
    if isinstance(nstates, bool) or not isinstance(nstates, int) or not 1 <= nstates <= 1000:
        raise WorkflowError('TD excited-state count must be an integer from 1 to 1000')
    choices = ecd_functional_options(); selected = []
    solvent = cfg['solvent']['gaussian']
    for value in ids:
        if isinstance(value, bool):
            raise WorkflowError('Invalid ECD functional selection')
        matches = [x for x in choices if str(value).strip().casefold() in
                   {str(x['id']), x['key'].casefold(), x['slug'], x['label'].casefold()}]
        if len(matches) != 1:
            raise WorkflowError('Unsupported ECD functional: ' + str(value))
        x = matches[0]
        if any(row['id'] == x['slug'] for row in selected):
            continue
        route = f"#p {x['gaussian_keyword']}/{basis} TD=(NStates={nstates},Singlets)"
        if x['empirical_dispersion']:
            route += ' EmpiricalDispersion=' + x['empirical_dispersion']
        route += f' SCRF=(IEFPCM,Solvent={solvent})'
        selected.append({'id': x['slug'], 'label': x['label'], 'route': route,
                         'gaussian_keyword': x['gaussian_keyword'],
                         'empirical_dispersion': x['empirical_dispersion']})
    cfg['methods']['property_methods'] = selected
    cfg['methods']['property_route'] = selected[0]['route']
    return cfg


def property_methods(cfg):
    """Return configured TD branches; old frozen single-route projects still work."""
    route = cfg['methods']['property_route']
    rows = cfg['methods'].get('property_methods')
    if rows is None:
        match = re.search(r'^\s*#[pnt]?\s+([A-Za-z0-9-]+)/', route, re.I)
        keyword = match.group(1) if match else 'legacy'
        dispersion = re.search(r'\b(?:EmpiricalDispersion|EM)\s*=\s*(\w+)', route, re.I)
        actual_dispersion = dispersion.group(1).casefold() if dispersion else None
        choice = next((x for x in ecd_functional_options()
                       if x['gaussian_keyword'].casefold() == keyword.casefold()
                       and (x['empirical_dispersion'].casefold() if x['empirical_dispersion'] else None) == actual_dispersion), None)
        return [{'id': choice['slug'] if choice else 'legacy',
                 'label': choice['label'] if choice else keyword, 'route': route}]
    if not isinstance(rows, list) or not rows or not isinstance(rows[0], dict) or rows[0].get('route') != route:
        raise WorkflowError('ECD method list and primary property route differ')
    seen = set()
    for row in rows:
        if (not isinstance(row, dict) or not re.fullmatch(r'[a-z][a-z0-9_]*', str(row.get('id', '')))
                or row['id'] in seen or not isinstance(row.get('label'), str)
                or not isinstance(row.get('route'), str) or not row['route'].startswith('#')):
            raise WorkflowError('Invalid or duplicate ECD property method')
        seen.add(row['id'])
    return [dict(row) for row in rows]

def configuration(kind, solvent, xtb_solvent, charge=0, multiplicity=1, ecd=None):
    if kind not in ('nmr','ecd'): raise WorkflowError('Unknown workflow')
    if multiplicity != 1: raise WorkflowError('v1 validates closed-shell singlets only; open-shell methods need a separate reviewed profile')
    if not re.fullmatch(r'[A-Za-z][A-Za-z0-9_-]*',solvent): raise WorkflowError('Use a Gaussian solvent identifier')
    if not re.fullmatch(r'[A-Za-z][A-Za-z0-9_-]*',xtb_solvent): raise WorkflowError('Use an xTB solvent identifier')
    pcm=f'SCRF=(IEFPCM,Solvent={solvent})'
    if kind=='nmr':
        methods={'opt_route':'#p B3LYP/6-31G(d) Opt Freq',
                 'sp_route':f'#p M062X/Def2TZVP SCRF=(SMD,Solvent={solvent})',
                 'property_route':f'#p mPW1PW91/6-31+G(d,p) NMR=GIAO {pcm}'}
        scales=(.9806,.9989,1.0015)
    else:
        if not ecd: raise WorkflowError('ECD requires explicit representation, FWHM and wavelength range')
        from .post import _ecd_parameters
        _ecd_parameters({'ecd':ecd})
        methods={'opt_route':f'#p B3LYP/6-311G(d,p) Opt Freq EmpiricalDispersion=GD3BJ {pcm}',
                 'sp_route':f'#p wB97XD/def2TZVP {pcm}',
                 'property_route':f'#p wB97XD/{ECD_DEFAULT_BASIS} TD=(NStates=30,Singlets) {pcm}'}
        scales=(.9888,1.0062,1.0104)
    return {'schema_version':1,'workflow':kind,'charge':int(charge),'multiplicity':int(multiplicity),
            'solvent':{'gaussian':solvent,'xtb':xtb_solvent},'methods':methods,
            'resources':{'gaussian_cores':16,'gaussian_mem_GB':24,
                         'slurm_mem_GB':32,'walltime_hours':24,'xtb_cores':4,'xtb_mem_GB':8,'chunks':8},
            'sampling':{'temperature_K':400,'time_ps':100.,'step_fs':1.,'dump_fs':50.,'hmass':1,'shake':1},
            'selection':{'window_kcal':3.,'isostat_energy_kcal':.5,'isostat_geometry_A':.5,
                         'dft_rmsd_A':.05,'duplicate_energy_kcal':.01,'duplicate_policy':'automatic'},
            'thermochemistry':dict(zip(('sclZPE','sclheat','sclS'),scales),T_K=298.15,P_atm=1.,sclCV=1.,ilowfreq=2),
            'ecd':ecd if kind=='ecd' else None}
