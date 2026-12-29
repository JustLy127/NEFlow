"""Frozen, per-stage starting budgets for new projects.

These are the user's accepted atom-count tiers, not performance benchmarks or
proof that a partition accepts a request. Gaussian's internal memory leaves
explicit thread/runtime headroom within the selected Slurm total; no extra
multiple of that total is requested. Old projects without stage_profiles retain
their frozen flat resource settings.
"""
from copy import deepcopy
import math
import re

from . import common


PLAN_VERSION = 'atom-count-2026-11-03-v1'
STAGES = ('starts', 'md', 'gfn0', 'gfn2', 'opt', 'sp', 'property',
          'gentor', 'thermo', 'controller', 'reporting', 'collection')
GAUSSIAN_STAGES = {'opt', 'sp', 'property'}
XTB_STAGES = {'starts', 'md', 'gfn0', 'gfn2'}
STAGE_LABELS = {
    'starts': 'MD starting geometry optimization', 'md': 'MD sampling', 'gfn0': 'GFN0 batch optimization',
    'gfn2': 'GFN2 batch optimization', 'opt': 'DFT optimization and frequencies', 'sp': 'High-level single-point energies',
    'property': 'NMR shielding / ECD TDDFT', 'gentor': 'gentor scan',
    'thermo': 'Shermo thermochemistry', 'controller': 'Collection and workflow control',
    'reporting': 'Postprocessing and reporting', 'collection': 'Conformer deduplication and collection',
}
# (largest total atom count, Gaussian cores, NMR opt, ECD opt, SP, NMR
# shielding, ECD 30-state TDDFT, xTB cores, xTB memory); memory is GB/job.
BANDS = (
    (30, 8, 8, 12, 12, 12, 16, 2, 4),
    (60, 16, 12, 16, 16, 16, 24, 2, 4),
    (100, 24, 16, 24, 24, 24, 32, 4, 8),
    (200, 32, 24, 32, 32, 32, 48, 4, 8),
)
_ALIASES = {'post': 'reporting', 'reports': 'reporting', 'report': 'reporting',
            'aggregate': 'reporting', 'render': 'reporting', 'isostat': 'collection'}
_LIMIT_KEYS = {'max_cores_per_job', 'max_mem_GB_per_job', 'max_walltime_hours'}


def _integer(value, label):
    if isinstance(value, bool) or not isinstance(value, int) or not 0 < value < 100000:
        raise common.WorkflowError(label + ' must be a positive integer below 100000')
    return value


def _stage_name(stage):
    name = _ALIASES.get(stage, stage)
    if name not in STAGES:
        raise common.WorkflowError('Unknown resource stage: ' + str(stage))
    return name


def _atoms(structure):
    if isinstance(structure, dict):
        atoms = structure.get('atoms')
        if not isinstance(atoms, list) or not atoms:
            raise common.WorkflowError('Resource planning needs original explicit atoms')
        count = len(atoms)
        elements = [a.get('element') if isinstance(a, dict) else None for a in atoms]
        if any(not isinstance(e, str) or not e for e in elements):
            raise common.WorkflowError('Resource planning needs an element for every atom')
        return _integer(count, 'Total atom count'), elements
    return _integer(structure, 'Total atom count'), None


def _memory(cores, total):
    """Disclosed starting headroom, not a hardware-calibrated minimum."""
    reserve = max(2, math.ceil(cores / 4), math.ceil(total * .15))
    if total - reserve < 1:
        raise common.WorkflowError('No positive Gaussian memory remains after headroom')
    return total - reserve


def _row(cores, total, hours, *, gaussian=False):
    value = {'cores': _integer(cores, 'Cores'),
             'slurm_mem_GB': _integer(total, 'Slurm memory'),
             'walltime_hours': _integer(hours, 'Walltime')}
    if gaussian:
        value['gaussian_mem_GB'] = _memory(cores, total)
    return value


def estimated_candidates(config):
    """Upper planning pool before optimization/deduplication, not observed frames."""
    search = config.get('search') or {}
    mode = search.get('mode', 'md')
    if mode not in {'md', 'gentor', 'hybrid'}:
        raise common.WorkflowError('Unsupported search mode for resource planning')
    md = 0
    if mode in {'md', 'hybrid'}:
        sampling = config.get('sampling', {})
        time, dump = sampling.get('time_ps', 100.), sampling.get('dump_fs', 50.)
        for number in (time, dump):
            if (isinstance(number, bool) or not isinstance(number, (int, float))
                    or not math.isfinite(number) or number <= 0):
                raise common.WorkflowError('Invalid MD timing for resource planning')
        starts = _integer(search.get('md_starts', 1), 'MD start count')
        md = math.ceil(time * 1000 / dump) * starts
    scan = 0
    if mode in {'gentor', 'hybrid'}:
        scan = search.get('confirmed_candidate_count', search.get('nominal_combinations'))
        if isinstance(scan, bool) or not isinstance(scan, int) or scan < 0:
            raise common.WorkflowError('A finite gentor candidate count is required')
    return md + scan


def _method_review(config):
    kind = config.get('workflow')
    methods = config.get('methods', {})
    from . import profiles
    expected = {'opt': {'6-31g(d)' if kind == 'nmr' else '6-311g(d,p)'},
                'sp': {'def2tzvp'}, 'property': {
                    x['key'].casefold() for x in
                    (profiles.nmr_basis_options() if kind=='nmr' else profiles.ecd_basis_options())}}
    allowed = {'opt': {'b3lyp'},
               'sp': {'m062x'} if kind == 'nmr' else {'wb97xd'},
               'property': {'mpw1pw91','b3lyp'} if kind == 'nmr' else
                           {'wb97xd', 'cam-b3lyp', 'pbe1pbe', 'b3lyp', 'm062x'}}
    issues = []
    for stage in GAUSSIAN_STAGES:
        route = methods.get(stage + '_route', '')
        routes = [route]
        if stage == 'property' and methods.get('property_methods'):
            rows = methods['property_methods']
            if not isinstance(rows, list) or any(not isinstance(r, dict) for r in rows):
                raise common.WorkflowError('Malformed property methods for resource planning')
            routes = [r.get('route', '') for r in rows]
        for route in routes:
            match = re.search(r'^\s*#[pnt]?\s+([\w-]+)/([^\s]+)', str(route), re.I)
            if (not match or match.group(1).casefold() not in allowed[stage]
                    or match.group(2).casefold() not in expected[stage]):
                issues.append(stage + ': nonstandard functional/basis needs a resource assessment')
            if stage == 'property' and kind == 'ecd':
                states = re.findall(r'\bNStates\s*=\s*(\d+)', str(route), re.I)
                if states != ['30']:
                    issues.append('property: ECD budget is approved for 30 TD states; assess changed state count')
    return sorted(set(issues))


def _validated_limits(limits):
    if limits is None:
        return {}
    if not isinstance(limits, dict):
        raise common.WorkflowError('Resource limits must be a JSON object')
    if set(limits) - (_LIMIT_KEYS | {'per_stage', 'verified', 'source'}):
        raise common.WorkflowError('Unknown resource limit setting')
    value = deepcopy(limits)
    if 'verified' in value and not isinstance(value['verified'], bool):
        raise common.WorkflowError('Resource-limit verified must be boolean')
    if ('source' in value and (not isinstance(value['source'], str)
                              or any(c in value['source'] for c in '\x00\n\r'))):
        raise common.WorkflowError('Resource-limit source must be single-line text')
    for key in _LIMIT_KEYS:
        if key in value:
            _integer(value[key], key)
    overrides = value.get('per_stage', {})
    if not isinstance(overrides, dict):
        raise common.WorkflowError('Per-stage resource limits must be a JSON object')
    normalized = {}
    for name, row in overrides.items():
        stage = _stage_name(name)
        if stage in normalized or not isinstance(row, dict) or set(row) - _LIMIT_KEYS:
            raise common.WorkflowError('Invalid or duplicated per-stage resource limits')
        normalized[stage] = {key: _integer(number, key) for key, number in row.items()}
    if overrides:
        value['per_stage'] = normalized
    return value


def _limit_issues(rows, limits):
    issues = []
    for stage, row in rows.items():
        bounds = {key: limits[key] for key in _LIMIT_KEYS if key in limits}
        # A stage ceiling may tighten a global center/job ceiling, never lift
        # it. Keep both physical and stage-specific restrictions effective.
        for key, value in limits.get('per_stage', {}).get(stage, {}).items():
            bounds[key] = min(bounds.get(key, value), value)
        for limit, field in (('max_cores_per_job', 'cores'),
                             ('max_mem_GB_per_job', 'slurm_mem_GB'),
                             ('max_walltime_hours', 'walltime_hours')):
            if limit in bounds and row[field] > bounds[limit]:
                issues.append(f'{stage}: {field}={row[field]} exceeds {limit}={bounds[limit]}')
    return issues


def plan_resources(config, structure_or_atom_count, *, candidate_count=None, limits=None):
    """Return a reviewable, pure plan. Does not submit, inspect CPUs, or write files."""
    count, elements = _atoms(structure_or_atom_count)
    if config.get('workflow') not in {'nmr', 'ecd'}:
        raise common.WorkflowError('Resource planning requires NMR or ECD')
    resources = config.get('resources', {})
    hours = _integer(resources.get('walltime_hours', 24), 'Walltime')
    thermo_hours = _integer(resources.get('thermo_walltime_hours', 1), 'Thermochemistry walltime')
    limits = _validated_limits(limits)
    pool = estimated_candidates(config) if candidate_count is None else candidate_count
    if isinstance(pool, bool) or not isinstance(pool, int) or pool < 0:
        raise common.WorkflowError('Candidate count must be a nonnegative integer')
    issues = _method_review(config)
    if elements is not None and set(elements) - {'H', 'C', 'N', 'O', 'F', 'P', 'S', 'Cl', 'Si'}:
        issues.append('Element composition needs an independent basis/resource assessment')
    if config.get('multiplicity', 1) != 1:
        issues.append('Resource tiers currently cover closed-shell singlets only')
    rows = {}
    band = next((b for b in BANDS if count <= b[0]), None)
    if band is None:
        issues.append('More than 200 total atoms: Gaussian cores would be 32; memory and pool budgets need assessment')
    else:
        upper, cores, nopt, eopt, sp, nprop, eprop, xtb_cores, xtb_mem = band
        kind = config['workflow']
        for stage, memory in (('opt', nopt if kind == 'nmr' else eopt), ('sp', sp),
                              ('property', nprop if kind == 'nmr' else eprop)):
            rows[stage] = _row(cores, memory, hours, gaussian=True)
        for stage in ('starts', 'md', 'gfn0', 'gfn2'):
            rows[stage] = _row(xtb_cores, xtb_mem, hours)
        for stage in ('gentor', 'controller', 'reporting', 'collection'):
            rows[stage] = _row(1, 2, 1 if stage in {'controller', 'reporting'} else hours)
        rows['thermo'] = _row(1, 2, thermo_hours)
    if pool > 10000:
        issues.append('More than 10000 candidates/frames: serial collection/report memory needs assessment')
    issues.extend(_limit_issues(rows, limits))
    has_bounds = bool(set(limits) & _LIMIT_KEYS or any(limits.get('per_stage', {}).values()))
    metadata = {
        'version': PLAN_VERSION, 'selection': 'user-approved atom-count table',
        'atom_count': count, 'atom_count_definition': 'all original explicit atoms, including hydrogens',
        'band_max_atoms': band[0] if band else None,
        'gaussian_cores_for_atom_band': band[1] if band else 32,
        'candidate_count_estimate': pool,
        'candidate_count_definition': 'planned pre-deduplication MD plus gentor pool; not an observed count',
        'ordinary_pool_max_frames': 10000, 'ordinary_pool_max_atoms': 200,
        'gaussian_headroom_policy': 'reserve max(2 GB, ceil(cores / 4) GB, ceil(0.15 * Slurm GB)); %Mem is the remainder',
        'calibration': 'unbenchmarked starting budgets; actual peak usage and center acceptance are not guaranteed',
        'limits': limits,
        'platform_limits_status': 'supplied bounds checked' if has_bounds else 'not supplied; partition/account limits not verified',
        'scientific_methods_changed': False, 'concurrency_throttle_added': False,
    }
    return {'stage_profiles': rows, 'metadata': metadata,
            'review_required': bool(issues), 'review_reasons': issues}


def apply_auto_resources(config, structure_or_atom_count, *, site=None, candidate_count=None):
    """Freeze this plan in a *new* config, never replace another frozen plan."""
    site = site or {}
    plan = plan_resources(config, structure_or_atom_count, candidate_count=candidate_count,
                          limits=site.get('resource_limits'))
    if plan['review_required']:
        raise common.NeedsReview('Resource plan needs review: ' + '; '.join(plan['review_reasons']))
    old = config.get('resources', {}).get('stage_profiles')
    if old is not None:
        if old == plan['stage_profiles'] and config.get('resource_plan') == plan['metadata']:
            return config
        raise common.NeedsReview('Do not replace an existing frozen per-stage resource plan')
    config['resources']['stage_profiles'] = deepcopy(plan['stage_profiles'])
    config['resource_plan'] = deepcopy(plan['metadata'])
    return config


def _validate_profile(stage, row):
    expected = {'cores', 'slurm_mem_GB', 'walltime_hours'}
    if stage in GAUSSIAN_STAGES:
        expected.add('gaussian_mem_GB')
    if not isinstance(row, dict) or set(row) != expected:
        raise common.WorkflowError('Malformed frozen resource profile for ' + stage)
    value = {key: _integer(number, stage + ' ' + key) for key, number in row.items()}
    if stage in GAUSSIAN_STAGES and value['gaussian_mem_GB'] >= value['slurm_mem_GB']:
        raise common.WorkflowError('Gaussian memory must leave Slurm thread/runtime headroom')
    return value


def stage_resources(config, stage):
    """Resolve normalized job resources; legacy projects keep their old values."""
    stage = _stage_name(stage)
    base = config['resources']
    profiles = base.get('stage_profiles')
    if profiles is not None:
        if not isinstance(profiles, dict) or stage not in profiles:
            raise common.WorkflowError('Frozen resource plan is missing stage ' + stage)
        return dict(_validate_profile(stage, profiles[stage]), source='frozen_stage_profile')
    hours = base.get('walltime_hours', 24)
    if stage == 'controller':
        row = {'cores': 1, 'slurm_mem_GB': 2, 'walltime_hours': 1}
    elif stage == 'thermo':
        row = {'cores': base.get('thermo_cores', 1), 'slurm_mem_GB': base.get('thermo_mem_GB', 2),
               'walltime_hours': base.get('thermo_walltime_hours', 1)}
    elif stage in GAUSSIAN_STAGES:
        row = {'cores': base['gaussian_cores'], 'slurm_mem_GB': base['slurm_mem_GB'],
               'walltime_hours': hours}
        # Scheduler-only callers need CPU/Slurm budgets, not Gaussian input
        # memory. Do not invent %Mem for legacy configs that never supplied it;
        # an actual input writer must still require that field explicitly.
        if 'gaussian_mem_GB' in base:
            row['gaussian_mem_GB'] = base['gaussian_mem_GB']
    elif stage == 'gentor':
        row = {'cores': 1, 'slurm_mem_GB': base['xtb_mem_GB'], 'walltime_hours': hours}
    elif stage in {'reporting', 'collection'}:
        row = {'cores': 1, 'slurm_mem_GB': 2, 'walltime_hours': 1}
    else:
        row = {'cores': base['xtb_cores'], 'slurm_mem_GB': base['xtb_mem_GB'], 'walltime_hours': hours}
    # Older accepted projects may have %Mem equal to --mem. Preserve their
    # historical semantics; the stricter headroom rule applies to new profiles.
    for key, value in row.items():
        _integer(value, stage + ' ' + key)
    if 'gaussian_mem_GB' in row and row['gaussian_mem_GB'] > row['slurm_mem_GB']:
        raise common.WorkflowError('Legacy Gaussian memory exceeds Slurm memory')
    return dict(row, source='legacy_flat_resources')


def summary_rows(config):
    """Human-facing rows; actual route/task type remains available in config."""
    rows = []
    for stage in ('starts', 'md', 'gfn0', 'gfn2', 'opt', 'sp', 'property',
                  'gentor', 'thermo', 'controller', 'reporting'):
        row = stage_resources(config, stage)
        label = STAGE_LABELS[stage]
        if stage == 'property':
            label = 'NMR shielding' if config.get('workflow') == 'nmr' else 'ECD TDDFT'
        rows.append(dict(stage=stage, label=label, **row))
    return rows


def validate_job_limits(config, limits=None):
    """Check a confirmed auto or site profile against known ceilings.

    Explicit manual/site selection can address a resource-sizing review, but
    cannot authorize a job above a supplied center/account/user ceiling.
    Absent numeric limits are not treated as evidence of unlimited capacity.
    """
    bounds = _validated_limits(limits)
    rows = {stage: stage_resources(config, stage) for stage in STAGES}
    issues = _limit_issues(rows, bounds)
    if issues:
        raise common.NeedsReview('Job resources exceed supplied limits: ' + '; '.join(issues))
    return rows


def check_runtime_pool(config, *, atom_count, candidate_count):
    """Guard unexpectedly large *actual* pools before serial collection work."""
    if 'stage_profiles' not in config.get('resources', {}):
        return  # Existing frozen projects retain their selected budgets.
    if isinstance(candidate_count, bool) or not isinstance(candidate_count, int) or candidate_count < 0:
        raise common.WorkflowError('Observed candidate count must be nonnegative')
    _integer(atom_count, 'Observed atom count')
    if atom_count > 200 or candidate_count > 10000:
        raise common.NeedsReview('Observed pool exceeds automatic resource scope; assess serial-job memory before collection')
