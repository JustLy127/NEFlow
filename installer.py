#!/usr/bin/env python3
"""User-space source installation of NEFlow. Never submits a calculation."""
from __future__ import annotations

import argparse
from contextlib import contextmanager
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import platform
import re
import runpy
import shlex
import shutil
import signal
import subprocess
import sys
import tempfile
import uuid

VERSION = '1.5.2'
DEFAULT_RESOURCES = {'gaussian_cores': 16, 'gaussian_mem_GB': 24,
    'slurm_mem_GB': 32, 'walltime_hours': 24, 'xtb_cores': 4,
    'xtb_mem_GB': 8, 'chunks': 8}
NATIVE_PROGRAMS = ('xtb', 'molclus', 'isostat', 'gentor', 'Shermo', 'Multiwfn')
SHERMO_BUNDLE = 'vendor/shermo-2.6.2-linux-x86_64'
SHERMO_FILES = ('Shermo', 'LICENSE.txt')
XTB_PARAMETERS = ('param_gfn0-xtb.txt', 'param_gfn2-xtb.txt')
RUNTIME_ENV = {'PGI_FASTMATH_CPU', 'GAUSS_EXEDIR', 'G16BASIS', 'GAUSS_ARCHDIR',
    'GAUSS_BSDDIR', 'GAUSS_LEXEDIR', 'LD_LIBRARY_PATH'}


class InstallError(RuntimeError):
    pass


def progress(message):
    if sys.stdout.isatty():
        print(message, flush=True)


def read_json(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(',', ':'),
                      ensure_ascii=False, allow_nan=False).encode('utf-8')


def atomic_json(path, value):
    path = Path(path)
    if path.is_symlink():
        raise InstallError('Refusing symlink JSON output: ' + str(path))
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name('.' + path.name + '.' + uuid.uuid4().hex)
    with tmp.open('xb') as stream:
        stream.write(canonical(value) + b'\n'); stream.flush(); os.fsync(stream.fileno())
    os.replace(tmp, path)


def inside(base, path):
    base = Path(base).absolute()
    path = Path(path).absolute()
    try:
        path.resolve().relative_to(base.resolve())
    except ValueError:
        raise InstallError('Path escapes installation: ' + str(path))
    return path


def no_symlink_ancestors(path):
    for ancestor in [Path(path), *Path(path).parents]:
        if ancestor.is_symlink():
            raise InstallError('Symlink installation path refused: ' + str(ancestor))


def relative_name(value):
    value = str(value)
    path = PurePosixPath(value)
    if ('\\' in value or path.is_absolute() or '..' in path.parts
            or not path.parts or value.startswith('/') or '\x00' in value):
        raise InstallError('Unsafe archive/package member: ' + value)
    return path


def verify_package(package):
    package = Path(package).resolve()
    manifest = read_json(package / 'checksums.json')
    if not isinstance(manifest, dict) or not manifest:
        raise InstallError('Package checksum manifest is missing or empty')
    for name, expected in manifest.items():
        rel = relative_name(name)
        path = package.joinpath(*rel.parts)
        no_symlink_ancestors(path)
        if not re.fullmatch(r'[0-9a-f]{64}', str(expected)):
            raise InstallError('Malformed checksum: ' + name)
        if not path.is_file() or digest(path) != expected:
            raise InstallError('Package checksum failed: ' + name)
    required = {'installer.py', 'dependency_inputs.py', 'install.sh', 'start.sh', 'package.json',
                'native-reference.json', 'requirements.txt',
                'payload/neflow/__init__.py',
                'payload/neflow/resources/shermo_settings.ini',
                'payload/neflow/resources/shermo_2_6_2_settings.ini',
                'payload/neflow/resources/si_reference.docx',
                'payload/_control/audited_run.py',
                'payload/_control/slurm_array_directive.py'}
    required.update('payload/neflow/' + name + '.py' for name in
                    ('cli', 'common', 'native', 'engine', 'profiles', 'stages', 'post', 'gaussian_helpers', 'xyz_helpers',
                     'wizard', 'search_planner', 'search_runtime', 'reports', 'preflight', 'replot', 'si', 'bibliography',
                     'banner', 'resource_planner', 'recovery', 'ecd_recovery', 'publication', 'duplicate_workflow', 'audit_reconcile', 'manual_opt', 'opt_repair', 'ecd_append', 'ecd_append_results', 'nmr_append', 'nmr_append_results'))
    required.update('payload/templates/' + kind + '/' + step + '/settings.ini'
                    for kind in ('NMR', 'ECD') for step in ('step2', 'step3'))
    required.update(SHERMO_BUNDLE + '/' + name for name in SHERMO_FILES)
    if not required.issubset(manifest):
        raise InstallError('Incomplete installer package: ' + ', '.join(sorted(required - set(manifest))))
    for path in (package / 'payload').rglob('*'):
        if path.is_symlink() or (path.is_file() and path.relative_to(package).as_posix() not in manifest):
            raise InstallError('Unmanifested or linked payload file: ' + str(path))
    meta = read_json(package / 'package.json')
    pins = meta.get('pinned_versions', {})
    declared = set()
    for line in (package / 'requirements.txt').read_text(encoding='ascii').splitlines():
        match = re.fullmatch(r'(\S+==\S+)\s+--hash=sha256:[a-f0-9]{64}', line)
        if not match or match[1] in declared:
            raise InstallError('Invalid or repeated hash-pinned Python requirement')
        declared.add(match[1])
    if declared != {key + '==' + str(pins.get(key)) for key in ('numpy', 'openbabel-wheel')}:
        raise InstallError('Python dependency pins and requirements.txt differ')
    if meta.get('version') != VERSION:
        raise InstallError('Package and installer versions differ')
    return manifest, meta, digest(package / 'checksums.json')


def check_platform(meta):
    if platform.system() != 'Linux' or platform.machine().lower() not in ('x86_64', 'amd64'):
        raise InstallError('The NEFlow 1.5.2 reference installation requires Linux x86_64')
    family, version = platform.libc_ver()
    minimum = str(meta.get('min_glibc', '2.17'))
    numbers = lambda text: tuple(int(x) for x in text.split('.'))
    if family != 'glibc' or not version or numbers(version) < numbers(minimum):
        raise InstallError('This package requires glibc >= ' + minimum + '; detected ' + family + ' ' + version)


def validate_native(value):
    required = set(NATIVE_PROGRAMS) | {'xtb_parameters', 'multiwfn_settings'}
    if not isinstance(value, dict) or not (required - {'Shermo'}) <= value.keys():
        raise InstallError('Set native paths as shown in site.example.json')
    if set(value) - required - {'xtb_library_dir'}:
        raise InstallError('Unexpected native configuration key')
    result = {}
    for key in sorted(required | {'xtb_library_dir'}):
        raw = value.get(key)
        if key == 'Shermo' and raw is None:
            continue
        if key == 'xtb_library_dir' and raw is None:
            result[key] = None
            continue
        if not isinstance(raw, str) or any(c in raw for c in ('\0', '\r', '\n')) or not Path(raw).is_absolute():
            raise InstallError('Supply an absolute path for native.' + key)
        path = Path(raw)
        if key in ('xtb_parameters', 'xtb_library_dir'):
            if not path.is_dir():
                raise InstallError('Directory missing for native.' + key + ': ' + raw)
        elif not path.is_file():
            raise InstallError('File missing for native.' + key + ': ' + raw)
        if key in NATIVE_PROGRAMS and not os.access(path, os.X_OK):
            raise InstallError('Executable permission missing for native.' + key + ': ' + raw)
        result[key] = str(path)
    for name in XTB_PARAMETERS:
        if not (Path(result['xtb_parameters']) / name).is_file():
            raise InstallError('Missing xTB parameter file: ' + name)
    return result


def external_inventory(site, reference, allow_site_builds, bundled_shermo=None):
    native = site['native']
    paths = {key: Path(native[key]) for key in (*NATIVE_PROGRAMS, 'multiwfn_settings') if key in native}
    if bundled_shermo is not None:
        paths['Shermo'] = bundled_shermo
    paths.update({name: Path(native['xtb_parameters']) / name for name in XTB_PARAMETERS})
    if set(paths) != set(reference):
        raise InstallError('The native reference manifest and required files differ')
    inventory, different = {}, []
    for key, path in paths.items():
        actual = digest(path)
        matches = actual == reference[key]
        inventory[key] = {'path': str(path), 'sha256': actual, 'reference_match': matches}
        if key == 'Shermo' and bundled_shermo is not None and not matches:
            raise InstallError('Bundled Shermo differs from the reference executable')
        if not matches:
            different.append(key)
    if different and not allow_site_builds:
        raise InstallError('Reference fingerprints differ for ' + ', '.join(sorted(different)) +
            '. Verify upstream version/build and settings. Use --allow-site-builds only for explicitly accepted local variants.')
    for key in ('executable', 'profile', 'module_init'):
        path = site['gaussian'].get(key)
        if path:
            inventory['gaussian_' + key] = {'path': path, 'sha256': digest(path)}
    return inventory


def verify_external(inventory):
    for key, item in inventory.items():
        path = Path(item['path'])
        if not path.is_file() or digest(path) != item['sha256']:
            raise InstallError('Configured dependency changed since installation: ' + key + ' (' + str(path) + ')')


def validate_resource_limits(value):
    """Optional user/center supplied ceilings; no capacity is inferred here.

    This validator uses only the standard library so it can run before the
    offline Python environment is unpacked. Keep its fields in step with the
    installed resource_planner._validated_limits validator.
    """
    if value is None:
        return {}
    maxima = {'max_cores_per_job', 'max_mem_GB_per_job', 'max_walltime_hours'}
    allowed = maxima | {'per_stage', 'verified', 'source'}
    if not isinstance(value, dict) or set(value) - allowed:
        raise InstallError('Invalid or unknown resource limit configuration field')
    aliases = {'post': 'reporting', 'reports': 'reporting', 'report': 'reporting',
               'aggregate': 'reporting', 'render': 'reporting', 'isostat': 'collection'}
    stages = {'starts', 'md', 'gfn0', 'gfn2', 'opt', 'sp', 'property',
              'gentor', 'thermo', 'controller', 'reporting', 'collection'}
    def positive(number, name):
        if isinstance(number, bool) or not isinstance(number, int) or not 0 < number < 100000:
            raise InstallError('Resource limit must be a positive integer below 100000: ' + name)
        return number
    out = {key: positive(value[key], key) for key in maxima if key in value}
    if 'verified' in value:
        if not isinstance(value['verified'], bool):
            raise InstallError('Resource limits verified must be boolean')
        out['verified'] = value['verified']
    if 'source' in value:
        if not isinstance(value['source'], str) or any(c in value['source'] for c in '\x00\n\r'):
            raise InstallError('Resource limits source must be single-line text')
        out['source'] = value['source']
    if 'per_stage' in value:
        if not isinstance(value['per_stage'], dict):
            raise InstallError('Per-stage resource limits must be a JSON object')
        rows = {}
        for name, row in value['per_stage'].items():
            stage = aliases.get(name, name)
            if stage not in stages or stage in rows or not isinstance(row, dict) or set(row) - maxima:
                raise InstallError('Invalid or duplicated per-stage resource limit')
            rows[stage] = {key: positive(number, stage + ' ' + key) for key, number in row.items()}
        out['per_stage'] = rows
    return out


def validate_site(value, prefix=None):
    value = dict(value)
    configured = value.get('workspace_root')
    if prefix is not None and configured and Path(configured).absolute() != Path(prefix).absolute():
        raise InstallError('--prefix differs from config workspace_root')
    root = Path(prefix or configured or '').expanduser().absolute()
    if not prefix and not configured:
        raise InstallError('Set workspace_root or --prefix')
    if not re.fullmatch(r'/[A-Za-z0-9_./-]+', str(root)) or '..' in root.parts:
        raise InstallError('Use an absolute installation path containing ASCII letters, digits, slash, dot, underscore or dash')
    if root == Path('/'):
        raise InstallError('The filesystem root cannot be the installation directory')
    no_symlink_ancestors(root)
    scheduler = dict(value.get('scheduler', {}))
    if scheduler.get('type', 'slurm').lower() != 'slurm':
        raise InstallError('This NEFlow release supports Slurm only; PBS requires a separate scheduler adapter')
    scheduler['type'] = 'slurm'
    for key in ('partition', 'account', 'qos'):
        text = scheduler.get(key)
        if key == 'partition' and not text:
            raise InstallError('A Slurm partition must be supplied')
        if text is not None and (not isinstance(text, str) or not re.fullmatch(r'[A-Za-z0-9_.-]+', text)):
            raise InstallError('Invalid Slurm ' + key)
        scheduler[key] = text or None
    gaussian = dict(value.get('gaussian', {}))
    exe = gaussian.get('executable')
    if not isinstance(exe, str) or not Path(exe).is_absolute():
        raise InstallError('Supply the absolute Gaussian executable path')
    if not Path(exe).is_file() or not os.access(exe, os.X_OK):
        raise InstallError('Gaussian executable is missing or not executable: ' + str(exe))
    for key in ('profile', 'module_init'):
        path = gaussian.get(key)
        if path and (not Path(path).is_absolute() or not Path(path).is_file()):
            raise InstallError('Gaussian ' + key + ' must be an existing absolute file path')
        gaussian[key] = path or None
    module = gaussian.get('module')
    if module:
        if not isinstance(module, str) or not re.fullmatch(r'[A-Za-z0-9_./:+@=-]+(?: [A-Za-z0-9_./:+@=-]+)*', module):
            raise InstallError('Invalid Gaussian module identifier')
    gaussian['module'] = module or None
    if not gaussian['profile'] and not gaussian['module']:
        profile_candidate = Path(exe).parent / 'bsd/g16.profile'
        if profile_candidate.is_file():
            gaussian['profile'] = str(profile_candidate)
            if not gaussian.get('g16root'):
                gaussian['g16root'] = str(Path(exe).parent.parent)
    g16root = gaussian.get('g16root')
    if g16root and (not Path(g16root).is_absolute() or not Path(g16root).is_dir()):
        raise InstallError('g16root must be an existing absolute directory')
    gaussian['g16root'] = g16root or None
    environment = gaussian.get('environment', {})
    if not isinstance(environment, dict) or not set(environment).issubset(RUNTIME_ENV):
        raise InstallError('Unsupported Gaussian runtime environment override')
    if any(not isinstance(v, str) or '\x00' in v or '\n' in v or '\r' in v for v in environment.values()):
        raise InstallError('Gaussian runtime environment values must be single-line strings')
    gaussian['environment'] = environment
    policy = gaussian.get('fastmath_policy', 'inherit')
    if policy not in ('inherit', 'sandybridge', 'unset'):
        raise InstallError('Gaussian fastmath_policy must be inherit, sandybridge or unset')
    if policy != 'inherit' and 'PGI_FASTMATH_CPU' in environment:
        raise InstallError('Use fastmath_policy or environment.PGI_FASTMATH_CPU, not both')
    gaussian['fastmath_policy'] = policy
    if not isinstance(value.get('resources', {}), dict):
        raise InstallError('Resources must be a JSON object')
    resources = dict(DEFAULT_RESOURCES, **value.get('resources', {}))
    if set(resources) != set(DEFAULT_RESOURCES):
        raise InstallError('Unknown resource configuration field')
    for key, number in resources.items():
        if isinstance(number, bool) or not isinstance(number, int) or not 1 <= number <= 100000:
            raise InstallError('Resource must be a positive integer: ' + key)
    if resources['gaussian_mem_GB'] > resources['slurm_mem_GB']:
        raise InstallError('Gaussian memory cannot exceed requested Slurm memory')
    resource_mode = value.get('resource_mode', 'auto')
    if resource_mode not in ('auto', 'site'):
        raise InstallError('resource_mode must be auto or site')
    resource_limits = validate_resource_limits(value.get('resource_limits'))
    scratch = Path(value.get('scratch_root') or root / 'scratch').expanduser().absolute()
    if not re.fullmatch(r'/[A-Za-z0-9_./-]+', str(scratch)) or '..' in scratch.parts:
        raise InstallError('Use an absolute ASCII scratch path without spaces or ..')
    no_symlink_ancestors(scratch)
    result = {'workspace_root': str(root), 'scheduler': scheduler, 'gaussian': gaussian,
              'native': validate_native(value.get('native')),
              'resources': resources, 'scratch_root': str(scratch), 'resource_mode': resource_mode}
    if resource_limits:
        result['resource_limits'] = resource_limits
    return result


@contextmanager
def install_lock(prefix):
    import fcntl
    prefix = Path(prefix); prefix.parent.mkdir(parents=True, exist_ok=True)
    token = hashlib.sha256(str(prefix).encode()).hexdigest()[:20]
    lockpath = prefix.parent / ('.neflow-install-' + token + '.lock')
    if lockpath.is_symlink():
        raise InstallError('Installation lock is a symlink')
    with lockpath.open('a+b') as stream:
        try:
            fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise InstallError('Another installer is working on this prefix')
        try:
            yield
        finally:
            fcntl.flock(stream, fcntl.LOCK_UN)


def immutable(path, data, executable=False):
    path = Path(path)
    no_symlink_ancestors(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    data = data.encode('utf-8') if isinstance(data, str) else data
    if path.exists():
        if not path.is_file() or path.read_bytes() != data:
            raise InstallError('Existing installed file differs; preserved: ' + str(path))
    else:
        with path.open('xb') as out:
            out.write(data)
        if executable:
            path.chmod(0o755)


def install_event(root, event):
    root = Path(root); path = root / 'audit/install.jsonl'
    no_symlink_ancestors(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    value = dict(time=datetime.now(timezone.utc).isoformat(), **event)
    with path.open('a', encoding='utf-8') as out:
        out.write(json.dumps(value, ensure_ascii=False, allow_nan=False) + '\n'); out.flush(); os.fsync(out.fileno())


def run_check(root, name, argv, *, stdin=None, timeout=90, environment=None, allowed_codes=(0,)):
    root = Path(root); folder = root / 'reports/install_checks'; folder.mkdir(parents=True, exist_ok=True)
    no_symlink_ancestors(folder)
    stamp = name + '_' + uuid.uuid4().hex[:10]
    inherited_environment = environment is None
    environment = dict(os.environ if inherited_environment else environment)
    environment.pop('PYTHONHOME', None); environment.pop('PYTHONUSERBASE', None)
    if inherited_environment:
        environment.pop('PYTHONPATH', None)
    output = folder / (stamp + '.stdout'); error = folder / (stamp + '.stderr')
    install_event(root, {'event': 'COMMAND_START', 'name': name, 'argv': list(map(str, argv)),
                         'stdin_sha256': hashlib.sha256(stdin).hexdigest() if stdin else None})
    try:
        with output.open('xb') as out, error.open('xb') as err:
            proc = subprocess.Popen(list(map(str, argv)), stdin=subprocess.PIPE if stdin else subprocess.DEVNULL,
                                    stdout=out, stderr=err, env=environment, cwd=root, start_new_session=True)
            try:
                proc.communicate(input=stdin, timeout=timeout)
            except subprocess.TimeoutExpired:
                try: os.killpg(proc.pid, signal.SIGTERM)
                except ProcessLookupError: pass
                try: proc.wait(timeout=8)
                except subprocess.TimeoutExpired: pass
                try: os.killpg(proc.pid, signal.SIGKILL)
                except ProcessLookupError: pass
                proc.wait(timeout=8)
                raise
        result = {'name': name, 'exit_code': proc.returncode, 'stdout': str(output), 'stderr': str(error)}
    except Exception as exc:
        install_event(root, {'event': 'COMMAND_EXCEPTION', 'name': name, 'error': type(exc).__name__ + ': ' + str(exc)})
        raise InstallError('Installation check did not finish: ' + name) from exc
    result['stdout_sha256'] = digest(output); result['stderr_sha256'] = digest(error)
    install_event(root, dict(event='COMMAND_END', **result))
    if proc.returncode not in allowed_codes:
        tail = error.read_text(encoding='utf-8', errors='replace')[-2500:]
        raise InstallError('Installation check failed: ' + name + '; see ' + str(error) + '\n' + tail)
    return result


def write_workspace(root, site):
    value = {'neflow_workspace': True, 'workspace_root': str(root), 'site': site,
        'remote_audited_runner': str(root / '_control/audited_run.py'),
        'raw_results_stay_remote': True,
        'scheduling_preferences': {'dispatch_mode': 'slurm_scheduler',
            'array_concurrency_limit': None, 'local_running_job_cap': None,
            'submit_all_eligible_independent_tasks': True,
            'array_directive_generator': str(root / '_control/slurm_array_directive.py')},
        'gaussian_input_preferences': {'omit_explicit_keywords': ['SCF=XQC', 'Int=UltraFine'],
            'equivalent_explicit_aliases_allowed': False, 'change_Gaussian_program_defaults': False},
        'nmr_delivery_preferences': {'default_output': 'Boltzmann-weighted isotropic shielding values',
            'default_nuclei': ['1H', '13C'], 'units': 'ppm',
            'standalone_shielding_reference_calculation_by_default': False, 'chemical_shift_conversion_by_default': False,
            'DP4_plus_analysis_by_default': False, 'aggregation_requires_shielding_reference_outputs': False,
            'additional_detailed_report_by_default': True,
            'report_formats': ['HTML', 'TXT', 'CSV', 'SVG'],
            'per_conformer_energies_populations_and_shieldings': True},
        'workflow_automation': {'name': 'NEFlow', 'version': VERSION,
            'entry': str(root / 'bin/neflow'), 'installation': str(root / 'software/neflow' / VERSION),
            'scientific_jobs_submitted_during_setup': 0, 'new_molecule_end_to_end_benchmark_completed': False}}
    immutable(root / 'site.json', canonical(site) + b'\n')
    immutable(root / 'workspace.json', canonical(value) + b'\n')
    instructions = ('# NEFlow NMR/ECD workspace\n\n'
        'Keep new projects, software additions, logs and results inside this workspace: ' + str(root) + '\n'
        'Read workspace.json and site.json before operating. Use bin/neflow and _control/audited_run.py; '
        'preserve command hashes, submission intent/receipts and raw results. Reconcile uncertain submissions before retrying.\n'
        'Installation does not authorize a new molecule calculation or a recurring monitor.\n'
        'Future Gaussian inputs omit SCF=XQC and Int=UltraFine without aliases or changes to program defaults.\n'
        'Submit independent jobs without artificial array throttles; preserve platform quotas and scientific dependencies.\n'
        'Default NMR delivery is conformer-weighted isotropic 1H/13C shielding in ppm with original atom IDs. '
        'No standalone shielding reference, chemical-shift conversion, regression or DP4+ by default. '
        'Equivalent methyl H groups are explicit; non-equivalent CH2 H remain separate.\n'
        'Generate the user-requested readable report, original-index depiction, conformer energy/population '
        'tables and per-conformer property tables with traceable source records.\n'
        'ECD retains its own scientific profile and requires explicit representation, FWHM and wavelength range.\n'
        'Failures, stereochemistry/mapping changes, imaginary frequencies and ambiguous duplicate conformers require review. Insufficient TD energy coverage is advisory and must not block the requested ECD plotting interval. '
        'Do not shorten sampling, discard failed conformers or silently change methods.\n')
    immutable(root / 'AGENTS.md', instructions)


def generate_wrappers(root, site, meta):
    q = shlex.quote; root = Path(root)
    core = root / 'software/neflow' / VERSION
    native = site['native']
    python = root / 'envs/analysis/bin/python'
    env = ('# Source this file; generated for this installation.\n'
        'unset PYTHONHOME PYTHONUSERBASE\n'
        'export NEFLOW_ROOT=' + q(str(root)) + '\n'
        'export NEFLOW_INBOX="$NEFLOW_ROOT/inbox"\n'
        'export NMR_ECD_ROOT="$NEFLOW_ROOT"\n'
        'export PYTHONPATH=' + q(str(core)) + '\n'
        'export PYTHONDONTWRITEBYTECODE=1\nexport PYTHONNOUSERSITE=1\n'
        'export PATH="$NEFLOW_ROOT/bin:$NEFLOW_ROOT/envs/analysis/bin:$PATH"\n'
        'export MPLBACKEND=Agg\n')
    immutable(root / 'env.sh', env)
    start = '#!/bin/bash\nset -euo pipefail\nsource ' + q(str(root / 'env.sh')) + '\n'
    cli = (start + 'task="neflow_cli_$(date -u +%Y%m%dT%H%M%S)_$$"\n'
        'neflow_audit_mode=(--timeout 3500)\n'
        'if [ "$#" -eq 0 ] || [ "${1:-}" = "wizard" ]; then\n'
        '  neflow_audit_mode=(--interactive --timeout 86400)\n'
        'fi\n'
        'exec ' + q(str(python)) + ' ' + q(str(root / '_control/audited_run.py'))
        + ' --task "$task" --cwd ' + q(str(root)) + ' "${neflow_audit_mode[@]}" -- '
        + q(str(python)) + ' -B -m neflow.cli "$@"\n')
    immutable(root / 'bin/neflow', cli, True)
    launcher = ('#!/bin/bash\nset -euo pipefail\n'
        'if [ "$#" -eq 0 ]; then set -- wizard; fi\n'
        'exec ' + q(str(root / 'bin/neflow')) + ' "$@"\n')
    immutable(root / 'start.sh', launcher, True)
    for name in ('molclus', 'isostat', 'gentor', 'Shermo'):
        immutable(root / 'bin' / name, start + 'exec ' + q(native[name]) + ' "$@"\n', True)
    xtb = start + 'export XTBPATH=' + q(native['xtb_parameters']) + '\n'
    if native['xtb_library_dir']:
        xtb += 'export LD_LIBRARY_PATH=' + q(native['xtb_library_dir']) + '${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}\n'
    xtb += 'exec ' + q(native['xtb']) + ' "$@"\n'
    immutable(root / 'bin/xtb', xtb, True)
    multi = (start + 'export Multiwfnpath=' + q(str(Path(native['Multiwfn']).parent)) + '\n'
        'export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}\nexport OMP_STACKSIZE=${OMP_STACKSIZE:-200M}\n'
        'ulimit -s unlimited\nif [ "$#" -gt 0 ]; then\n  exec '
        + q(native['Multiwfn']) + ' "$@" -nt "$OMP_NUM_THREADS" -set ' + q(native['multiwfn_settings']) + '\n'
        'else\n  exec ' + q(native['Multiwfn']) + '\nfi\n')
    immutable(root / 'bin/Multiwfn', multi, True)
    immutable(root / 'bin/obabel', start + 'exec ' + q(str(root / 'envs/analysis/bin/obabel')) + ' "$@"\n', True)
    gaussian = site['gaussian']
    lines = ['# Source-only Gaussian runtime environment; no Gaussian calculation is run here.', 'set +u',
             'neflow_pgi_inherited_set=${PGI_FASTMATH_CPU+x}',
             'neflow_pgi_inherited_value=${PGI_FASTMATH_CPU-}']
    if gaussian['module_init']:
        lines.append('source ' + q(gaussian['module_init']))
    if gaussian['module']:
        lines += ['type module >/dev/null 2>&1 || { echo "module command unavailable; configure module_init" >&2; return 2; }',
                  'module load ' + ' '.join(q(v) for v in gaussian['module'].split())]
    if gaussian['g16root']:
        lines.append('export g16root=' + q(gaussian['g16root']))
    if gaussian['profile']:
        # Some vendor profiles return a nonzero machine probe status after
        # successfully assigning variables. Validate the resulting setup.
        lines += ['set +e', 'source ' + q(gaussian['profile']),
                  'neflow_profile_status=$?', 'set -e',
                  'if [ "$neflow_profile_status" -ne 0 ]; then echo "Gaussian profile returned $neflow_profile_status; checking resulting paths" >&2; fi']
    lines += ['neflow_pgi_after_profile_set=${PGI_FASTMATH_CPU+x}',
              'neflow_pgi_after_profile_value=${PGI_FASTMATH_CPU-}']
    for key, value in sorted(gaussian['environment'].items()):
        lines.append('export ' + key + '=' + q(value))
    policy = gaussian.get('fastmath_policy', 'inherit')
    if policy == 'sandybridge':
        lines.append('export PGI_FASTMATH_CPU=sandybridge')
    elif policy == 'unset':
        lines.append('unset PGI_FASTMATH_CPU')
    lines += [
        'neflow_check_gaussian_path_list() {',
        '  local neflow_value="$1" neflow_label="$2" neflow_directory',
        '  local -a neflow_directories=()',
        '  case "$neflow_value" in ""|:*|*:|*::* ) echo "$neflow_label contains an empty directory entry" >&2; return 2;; esac',
        '  IFS=: read -r -a neflow_directories <<< "$neflow_value"',
        '  for neflow_directory in "${neflow_directories[@]}"; do',
        '    if [ ! -d "$neflow_directory" ]; then echo "$neflow_label contains a missing directory: $neflow_directory" >&2; return 2; fi',
        '  done',
        '}',
        'test -x ' + q(gaussian['executable']),
        'if [ -n "${GAUSS_EXEDIR:-}" ]; then neflow_check_gaussian_path_list "$GAUSS_EXEDIR" GAUSS_EXEDIR; fi',
        'if [ -n "${G16BASIS:-}" ]; then neflow_check_gaussian_path_list "$G16BASIS" G16BASIS; fi',
        'set -u']
    with Path(gaussian['executable']).open('rb') as stream:
        direct_gaussian_binary = stream.read(4) == b'\x7fELF'
    if direct_gaussian_binary:
        lines += ['test -n "${GAUSS_EXEDIR:-}" || { echo "Gaussian executable search path is unset; configure its profile/module" >&2; return 2; }',
                  'test -n "${G16BASIS:-}" || { echo "Gaussian basis search path is unset; configure its profile/module" >&2; return 2; }']
    immutable(root / 'bin/gaussian_env.sh', '\n'.join(lines) + '\n')
    gaussian_run = (start + 'source ' + q(str(root / 'bin/gaussian_env.sh')) + '\n'
        'export GAUSS_SCRDIR=${NMR_ECD_SCRATCH:-' + q(site['scratch_root']) + '/manual_${SLURM_JOB_ID:-none}_$$}\n'
        'case "$GAUSS_SCRDIR/" in ' + q(site['scratch_root'] + '/') + '*) ;; *) echo "Gaussian scratch is outside configured scratch_root" >&2; exit 2;; esac\n'
        'mkdir -p "$GAUSS_SCRDIR"\nexec ' + q(gaussian['executable']) + ' "$@"\n')
    immutable(root / 'bin/gaussian16', gaussian_run, True)


def snapshot(root):
    result = {}
    root = Path(root)
    for name in ('software', 'envs', 'templates', '_control', 'bin'):
        base = root / name
        for path in sorted(base.rglob('*')):
            if path.is_symlink():
                inside(root, path)
                result[path.relative_to(root).as_posix()] = {'kind': 'symlink', 'target': os.readlink(path)}
            elif path.is_file():
                result[path.relative_to(root).as_posix()] = {'kind': 'file', 'sha256': digest(path), 'mode': path.stat().st_mode & 0o777}
    for name in ('site.json', 'workspace.json', 'env.sh', 'AGENTS.md', 'start.sh', 'reports/python_wheels.json'):
        path = root / name
        result[name] = {'kind': 'file', 'sha256': digest(path), 'mode': path.stat().st_mode & 0o777}
    return result


def component_snapshot(base):
    base = Path(base)
    result = {}
    for path in sorted(base.rglob('*')):
        if path.is_symlink():
            inside(base, path)
            result[path.relative_to(base).as_posix()] = {'kind': 'symlink', 'target': os.readlink(path)}
        elif path.is_file():
            result[path.relative_to(base).as_posix()] = {'kind': 'file', 'sha256': digest(path), 'mode': path.stat().st_mode & 0o777}
    return result


def prepare_upload_locations(package, root):
    """Create user-facing upload folders without modifying uploaded structures."""
    text = ('Upload your 3D MOL file exported from Chem3D to this directory.\n'
        'Include explicit hydrogen atoms and defined stereochemistry when exporting.\n'
        'Return to the extracted NEFlow directory, run bash start.sh, and select the file in the wizard.\n'
        'The wizard creates the project, copies the original input, and records its checksum.\n'
        'The installer leaves the files in this directory intact.\n')
    for path in (Path(package) / 'inbox', Path(root) / 'inbox'):
        no_symlink_ancestors(path)
        path.mkdir(parents=True, exist_ok=True)
        notice = path / 'README_upload.txt'
        if not notice.exists():
            immutable(notice, text)


def register_launcher(package, root):
    """Remember the most recently installed prefix; this is data, never shell code."""
    package, root = Path(package), Path(root)
    marker = package / '.neflow-prefix'
    no_symlink_ancestors(marker)
    if marker.exists():
        old = marker.read_text(encoding='utf-8').strip()
        if (not old or '\n' in old or '\r' in old or not Path(old).is_absolute()
                or not re.fullmatch(r'/[A-Za-z0-9_./-]+', old)):
            raise InstallError('Existing launcher prefix record is malformed; preserved: ' + str(marker))
        if old == str(root):
            return marker
    temporary = marker.with_name('.neflow-prefix.' + uuid.uuid4().hex)
    with temporary.open('xb') as stream:
        stream.write((str(root) + '\n').encode('utf-8')); stream.flush(); os.fsync(stream.fileno())
    os.replace(temporary, marker)
    return marker


def verify_installed(root, manifest):
    no_symlink_ancestors(root)
    for name, value in manifest.items():
        path = Path(root).joinpath(*relative_name(name).parts)
        inside(root, path)
        if value['kind'] == 'symlink':
            if not path.is_symlink() or os.readlink(path) != value['target']:
                raise InstallError('Installed link changed: ' + name)
        elif path.is_symlink() or not path.is_file() or digest(path) != value['sha256'] or path.stat().st_mode & 0o777 != value['mode']:
            raise InstallError('Installed file changed: ' + name)


def validate_slurm_partition(root, site, environment):
    """Read only the configured partition; never submit a queue probe job."""
    partition = site['scheduler']['partition']
    result = run_check(root, 'slurm_partition',
        ['sinfo', '--noheader', '--partition', partition, '--format=%P'],
        timeout=30, environment=environment)
    observed = [line.strip() for line in Path(result['stdout']).read_text(
        encoding='utf-8', errors='replace').splitlines()]
    if not any(line in (partition, partition + '*') for line in observed):
        raise InstallError('Configured Slurm partition was not returned by sinfo: '
            + partition + '; inspect ' + result['stdout'])
    return result


def probe_gaussian_environment(root, site, environment):
    """Inspect one configured shell; never start Gaussian or infer CPU support."""
    root = Path(root)
    code = ("import json,os,sys; a=sys.argv[1:]; "
        "state=lambda flag,value:{'is_set':flag=='x','value':value if flag=='x' else None}; "
        "print('NEFLOW_GAUSSIAN_ENV_JSON='+json.dumps({"
        "'inherited':state(a[0],a[1]),'after_profile':state(a[2],a[3]),"
        "'effective':state(a[4],a[5])},sort_keys=True))")
    source = ('set -e; source ' + shlex.quote(str(root / 'env.sh')) + '; source '
        + shlex.quote(str(root / 'bin/gaussian_env.sh')) + '; exec '
        + shlex.quote(str(root / 'envs/analysis/bin/python')) + ' -I -B -c ' + shlex.quote(code)
        + ' "$neflow_pgi_inherited_set" "$neflow_pgi_inherited_value"'
        + ' "$neflow_pgi_after_profile_set" "$neflow_pgi_after_profile_value"'
        + ' "${PGI_FASTMATH_CPU+x}" "${PGI_FASTMATH_CPU-}"')
    receipt = run_check(root, 'gaussian_environment', ['/bin/bash', '-c', source], environment=environment)
    marker = 'NEFLOW_GAUSSIAN_ENV_JSON='
    rows = [line[len(marker):] for line in Path(receipt['stdout']).read_text(
        encoding='utf-8', errors='replace').splitlines() if line.startswith(marker)]
    if len(rows) != 1:
        raise InstallError('Gaussian environment probe did not return a unique structured result')
    details = json.loads(rows[0])
    for name in ('inherited', 'after_profile', 'effective'):
        item = details.get(name)
        if (not isinstance(item, dict) or not isinstance(item.get('is_set'), bool)
                or (item['is_set'] and not isinstance(item.get('value'), str))
                or (not item['is_set'] and item.get('value') is not None)):
            raise InstallError('Malformed Gaussian environment probe: ' + name)
    gaussian = site['gaussian']; policy = gaussian.get('fastmath_policy', 'inherit')
    effective = details['effective']
    if policy == 'sandybridge':
        expected = {'is_set': True, 'value': 'sandybridge'}
    elif policy == 'unset':
        expected = {'is_set': False, 'value': None}
    elif 'PGI_FASTMATH_CPU' in gaussian['environment']:
        expected = {'is_set': True, 'value': gaussian['environment']['PGI_FASTMATH_CPU']}
    else:
        expected = details['after_profile']
    if effective != expected:
        raise InstallError('Gaussian effective PGI_FASTMATH_CPU disagrees with the selected policy')
    details.update(policy=policy, policy_passed=True,
        environment_override=gaussian['environment'].get('PGI_FASTMATH_CPU'),
        scope='installation shell only; compute-node environment may differ',
        sandybridge_requirement_tested=False, Gaussian_calculation_tested=False)
    receipt['details'] = details
    return receipt


def preflight(root, site, meta):
    root = Path(root)
    python = root / 'envs/analysis/bin/python'
    if not python.is_file() or not os.access(python, os.X_OK):
        raise InstallError('Installed Python interpreter is missing')
    environment = os.environ.copy(); environment.update(NEFLOW_ROOT=str(root), PYTHONPATH=str(root / 'software/neflow' / VERSION),
        PYTHONDONTWRITEBYTECODE='1', PYTHONNOUSERSITE='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    checks = []
    imports = ("import sys,json,numpy; from importlib.metadata import version; from openbabel import openbabel; "
               "assert sys.version_info[:2] == (3,12) and numpy.__version__ == '2.2.6' "
               "and version('openbabel-wheel') == '3.1.1.23'; "
               "print(json.dumps({'python':sys.version,'numpy':numpy.__version__,'openbabel_wheel':version('openbabel-wheel'),"
               "'openbabel':openbabel.OBReleaseVersion()}))")
    checks.append(run_check(root, 'python_imports', [python, '-B', '-c', imports], environment=environment))
    for command in ('sbatch', 'squeue', 'sacct', 'sinfo'):
        if shutil.which(command) is None:
            raise InstallError('Slurm command unavailable in installation environment: ' + command)
    checks.append(validate_slurm_partition(root, site, environment))
    native = site['native']
    for name in NATIVE_PROGRAMS:
        executable = Path(native[name])
        if not executable.is_file() or not os.access(executable, os.X_OK):
            raise InstallError('Native executable is missing: ' + str(executable))
        with executable.open('rb') as stream:
            elf_header = stream.read(4)
        if elf_header != b'\x7fELF':
            raise InstallError('Native package does not contain a Linux ELF executable: ' + name)
        probe_env = environment.copy()
        probe_env['LC_ALL'] = 'C'
        if name == 'xtb' and native['xtb_library_dir']:
            probe_env['LD_LIBRARY_PATH'] = os.pathsep.join(filter(None, [native['xtb_library_dir'], probe_env.get('LD_LIBRARY_PATH')]))
        check = run_check(root, 'ldd_' + name, ['ldd', executable], environment=probe_env, allowed_codes=(0, 1))
        diagnostics = Path(check['stdout']).read_text(errors='replace') + Path(check['stderr']).read_text(errors='replace')
        if check['exit_code'] and not re.search(r'(?:not a dynamic executable|statically linked)', diagnostics, re.I):
            raise InstallError('Unable to inspect native runtime libraries for ' + name)
        if 'not found' in diagnostics:
            raise InstallError('Missing shared library for ' + name + '; inspect ' + check['stdout'])
        checks.append(check)
    version = run_check(root, 'xtb_version', [root / 'bin/xtb', '--version'], environment=environment)
    xtb_output = Path(version['stdout']).read_text(errors='replace') + Path(version['stderr']).read_text(errors='replace')
    if not re.search(r'\b6\.7\.1\b', xtb_output):
        raise InstallError('xTB 6.7.1 required; see ' + version['stdout'])
    checks.append(version)
    # Shermo prints its version before opening its input and has no version flag.
    # On Linux this path cannot name an input file, so no calculation can start.
    shermo = run_check(root, 'shermo_version', [root / 'bin/Shermo', '/dev/null/version-probe'],
                       environment=environment)
    shermo_output = Path(shermo['stdout']).read_text(errors='replace')
    expected_version = meta['pinned_versions']['Shermo']
    reported = re.findall(r'^\s*Version\s+(\S+)', shermo_output, re.M)
    if reported != [expected_version]:
        raise InstallError(f'Shermo {expected_version} required. See ' + shermo['stdout'])
    checks.append(shermo)
    obabel = run_check(root, 'obabel_version', [root / 'bin/obabel', '-V'], environment=environment)
    ob_output = Path(obabel['stdout']).read_text(errors='replace') + Path(obabel['stderr']).read_text(errors='replace')
    if 'Open Babel 3.1.' not in ob_output:
        raise InstallError('Open Babel command did not report the expected 3.1 series')
    checks.append(obabel)
    checks.append(probe_gaussian_environment(root, site, environment))
    checks.append(run_check(root, 'neflow_help', [root / 'bin/neflow', '--help'], environment=environment))
    if 'NEFlow ' + VERSION not in Path(checks[-1]['stdout']).read_text(errors='replace'):
        raise InstallError('Installed entry did not report the expected NEFlow version')
    return checks


def install_bundled_shermo(package, directory, manifest):
    """Publish the binary and upstream notice together under the installation lock."""
    no_symlink_ancestors(directory)
    directory.parent.mkdir(parents=True, exist_ok=True)
    if not directory.exists():
        with tempfile.TemporaryDirectory(dir=directory.parent) as staging:
            ready = Path(staging) / 'ready'
            ready.mkdir()
            for name in SHERMO_FILES:
                destination = ready / name
                member = SHERMO_BUNDLE + '/' + name
                shutil.copyfile(package / member, destination)
                if digest(destination) != manifest[member]:
                    raise InstallError('Bundled Shermo file changed during installation: ' + name)
                destination.chmod(0o755 if name == 'Shermo' else 0o644)
            ready.rename(directory)
    for name in SHERMO_FILES:
        path = directory / name
        if path.is_symlink() or not path.is_file() or digest(path) != manifest[SHERMO_BUNDLE + '/' + name]:
            raise InstallError('Installed Shermo file is missing or changed: ' + str(path))
    if not os.access(directory / 'Shermo', os.X_OK):
        raise InstallError('Installed Shermo lost executable permission: ' + str(directory / 'Shermo'))


def install(package, site, wheelhouse=None, allow_site_builds=False):
    package = Path(package).resolve()
    manifest, meta, package_hash = verify_package(package)
    check_platform(meta)
    if sys.version_info[:2] != (3, 12) or platform.python_implementation() != 'CPython':
        raise InstallError('Installation requires CPython 3.12.x; the reference patch release is 3.12.9')
    site = validate_site(site)
    use_bundle = 'Shermo' not in site['native']
    inventory = external_inventory(site, read_json(package / 'native-reference.json')['files'], allow_site_builds,
                                   bundled_shermo=(package / SHERMO_BUNDLE / 'Shermo') if use_bundle else None)
    differences = [name for name, row in inventory.items() if row.get('reference_match') is False]
    if differences:
        progress('Accepted site-specific fingerprints for: ' + ', '.join(sorted(differences)))
    else:
        progress('Reference checks passed for all six native executables, both GFN parameters and Multiwfn settings.')
    if wheelhouse is not None:
        wheelhouse = Path(wheelhouse).expanduser().resolve(strict=True)
        if not wheelhouse.is_dir():
            raise InstallError('--wheelhouse must point to a local directory containing Linux x86-64 wheels')
    root = Path(site['workspace_root'])
    for component in ('payload', 'vendor', '.git'):
        try:
            root.relative_to(package / component)
        except ValueError:
            continue
        raise InstallError('Installation prefix must not be inside package ' + component)
    if use_bundle:
        shermo_dir = root / 'software' / 'shermo' / meta['pinned_versions']['Shermo']
        site['native']['Shermo'] = str(shermo_dir / 'Shermo')
        inventory['Shermo'].update(path=site['native']['Shermo'], source='bundled')
    config_hash = hashlib.sha256(canonical(site)).hexdigest()
    with install_lock(root):
        state_path = root / '.neflow_install_state.json'
        no_symlink_ancestors(state_path)
        if root.exists() and not state_path.exists() and any(root.iterdir()):
            raise InstallError('Target is not empty and is not a matching NEFlow installation; choose a new prefix')
        root.mkdir(parents=True, exist_ok=True)
        if state_path.exists():
            state = read_json(state_path)
            if state.get('package_sha256') != package_hash or state.get('site_sha256') != config_hash:
                raise InstallError('Existing partial/complete installation belongs to a different package or site configuration')
            if state.get('phase') == 'COMPLETE':
                if digest(root / 'reports/installed_manifest.json') != state.get('installed_manifest_sha256'):
                    raise InstallError('Installed file manifest was modified')
                if digest(root / 'reports/INSTALLATION.json') != state.get('installation_report_sha256'):
                    raise InstallError('Installation report was modified')
                verify_installed(root, read_json(root / 'reports/installed_manifest.json'))
                result = read_json(root / 'reports/INSTALLATION.json')
                verify_external(result['external_dependencies'])
                prepare_upload_locations(package, root)
                register_launcher(package, root)
                return dict(result, repeated_installation_verified=True)
        else:
            state = {'schema_version': 1, 'version': VERSION, 'phase': 'STARTED',
                     'package_sha256': package_hash, 'site_sha256': config_hash}
            atomic_json(state_path, state)
        for name in ('audit', 'reports', 'projects', 'tasks', 'software', 'envs', 'bin', 'inbox'):
            (root / name).mkdir(exist_ok=True)
        install_event(root, {'event': 'INSTALL_START', 'package_sha256': package_hash, 'site_sha256': config_hash})
        try:
            if use_bundle:
                install_bundled_shermo(package, shermo_dir, manifest)
            runtime = root / 'envs/analysis'
            if not state.get('runtime_configured'):
                progress('Creating the local Python environment and installing the pinned wheels...')
                run_check(root, 'create_venv', [sys.executable, '-I', '-B', '-m', 'venv', '--copies', runtime], timeout=300)
                python = runtime / 'bin/python'
                command = [python, '-I', '-B', '-m', 'pip', '--isolated', '--disable-pip-version-check', 'install',
                           '--no-input', '--no-compile', '--no-cache-dir', '--only-binary=:all:', '--no-deps', '--require-hashes',
                           '--report', str(root / 'reports/python_wheels.json')]
                if wheelhouse is not None:
                    command.extend(['--no-index', '--find-links', str(wheelhouse)])
                command.extend(['-r', str(package / 'requirements.txt')])
                run_check(root, 'pinned_wheels', command, timeout=900)
                state['wheel_report_sha256'] = digest(root / 'reports/python_wheels.json')
                state['runtime_configured'] = True
                state['runtime_manifest'] = component_snapshot(runtime)
                atomic_json(state_path, state)
            else:
                if digest(root / 'reports/python_wheels.json') != state['wheel_report_sha256']:
                    raise InstallError('Installed wheel provenance record changed')
                verify_installed(runtime, state['runtime_manifest'])
            for name in sorted(manifest):
                if not name.startswith('payload/'):
                    continue
                rel = relative_name(name).parts[1:]
                if rel[0] == 'neflow':
                    target = root / 'software/neflow' / VERSION
                elif rel[0] in ('_control', 'templates'):
                    target = root
                else:
                    raise InstallError('Unknown payload component: ' + rel[0])
                target = target.joinpath(*rel)
                source = package.joinpath(*relative_name(name).parts)
                immutable(target, source.read_bytes(), executable=(rel[0] == '_control'))
            write_workspace(root, site)
            generate_wrappers(root, site, meta)
            progress('Checking the runtime, Slurm partition, and Gaussian environment variables...')
            checks = preflight(root, site, meta)
            prepare_upload_locations(package, root)
            launcher_record = package / '.neflow-prefix'
            installed = snapshot(root)
            atomic_json(root / 'reports/installed_manifest.json', installed)
            report = {'installed': True, 'version': VERSION, 'workspace_root': str(root),
                'entry': str(root / 'bin/neflow'), 'package_sha256': package_hash,
                'interactive_entry': str(package / 'start.sh'), 'installed_interactive_entry': str(root / 'start.sh'),
                'launcher_prefix_record': str(launcher_record),
                'upload_directories': [str(package / 'inbox'), str(root / 'inbox')],
                'external_dependencies': inventory, 'reference_versions': meta['pinned_versions'],
                'bootstrap_interpreter': {'executable': sys.executable, 'version': platform.python_version()},
                'site_sha256': config_hash, 'checks': checks, 'environment_checks_passed': True,
                'gaussian_configuration': next((c['details'] for c in checks
                    if c.get('name') == 'gaussian_environment' and 'details' in c), None),
                'scientific_jobs_submitted': 0, 'slurm_jobs_submitted': 0,
                'Gaussian_calculation_tested': False, 'compute_node_end_to_end_tested': False,
                'readiness': 'ENVIRONMENT_CONFIGURED; compute-node and scientific end-to-end validation still required',
                'edition': meta['edition'], 'language': meta['language'],
                'created_UTC': datetime.now(timezone.utc).isoformat()}
            atomic_json(root / 'reports/INSTALLATION.json', report)
            state.update(phase='COMPLETE', installed_manifest_sha256=digest(root / 'reports/installed_manifest.json'),
                         installation_report_sha256=digest(root / 'reports/INSTALLATION.json'))
            atomic_json(state_path, state)
            install_event(root, {'event': 'INSTALL_COMPLETE', 'scientific_jobs_submitted': 0, 'slurm_jobs_submitted': 0})
            # A failed installation must not displace the previous working launcher.
            register_launcher(package, root)
            return report
        except Exception as exc:
            state.update(phase='NEEDS_ATTENTION', error=type(exc).__name__ + ': ' + str(exc))
            atomic_json(state_path, state)
            install_event(root, {'event': 'INSTALL_FAILED', 'error': state['error']})
            raise


def prompt_site(package, prefix):
    if not sys.stdin.isatty():
        raise InstallError('Run bash install.sh in a terminal, or pass --config site.local.json for unattended setup.')

    def ask(label, default=None, required=False):
        while True:
            hint = ' [' + str(default) + ']' if default is not None else ''
            answer = input(label + hint + ': ').strip() or default
            if answer or not required:
                return answer
            print('Please enter a value.')

    print('NEFlow 1.5.2 setup. Use shared paths accessible from the compute nodes.')
    target = prefix or ask('Installation directory', str(package / 'NEFlow-installed'))
    partition = ask('Slurm partition', required=True)
    executable = ask('Absolute path to the licensed Gaussian 16 executable (g16)',
                     shutil.which('g16'), required=True)
    scheduler = {'type': 'slurm', 'partition': partition}
    gaussian = {'executable': executable}
    while True:
        advanced = ask('Configure optional Slurm account/QOS or Gaussian profile/module settings? (y/n)', 'n').lower()
        if advanced in ('yes', 'y', 'no', 'n'):
            break
        print('Choose y or n.')
    if advanced in ('y', 'yes'):
        scheduler['account'] = ask('Slurm account (optional)')
        scheduler['qos'] = ask('Slurm QOS (optional)')
        gaussian['profile'] = ask('Absolute Gaussian profile script path (optional)')
        gaussian['module'] = ask('Gaussian module name (optional)')
        if gaussian['module']:
            gaussian['module_init'] = ask('Absolute module initialization script path (optional)')
        gaussian['g16root'] = ask('Gaussian g16root directory (optional)')
        gaussian['fastmath_policy'] = ask('PGI_FASTMATH_CPU policy (inherit, sandybridge, unset)', 'inherit')
    return {'workspace_root': target, 'scheduler': scheduler, 'gaussian': gaussian}


def local_wheelhouse(inputs, explicit):
    # An explicit or partially filled offline directory should give a local
    # diagnostic; never silently install from the network in that case.
    if explicit is not None:
        folder = Path(explicit).expanduser().resolve()
        if not folder.is_dir():
            raise InstallError('Wheel directory does not exist: ' + str(folder))
    else:
        folders = [d for d in (inputs, inputs / 'wheels') if any(d.glob('*.whl'))]
        if len(folders) > 1:
            raise InstallError('Wheels were found in both ' + str(inputs) + ' and its wheels/ subdirectory. '
                               'Keep both required wheels together, or select one directory with --wheelhouse.')
        if not folders and not (inputs / 'wheels').is_dir():
            return None
        folder = folders[0] if folders else inputs / 'wheels'
    expected = ('numpy-2.2.6-cp312-cp312-manylinux_2_17_x86_64.manylinux2014_x86_64.whl',
                'openbabel_wheel-3.1.1.23-cp312-cp312-manylinux2014_x86_64.manylinux_2_17_x86_64.whl')
    missing = [name for name in expected if not (folder / name).is_file()]
    if missing:
        raise InstallError('Missing Linux wheels in ' + str(folder) + ': ' + ', '.join(missing) +
                           '. See THIRD_PARTY.md for download links.')
    return folder


def main(argv=None):
    parser = argparse.ArgumentParser(description='Install NEFlow 1.5.2 from source on Linux x86_64 / Slurm')
    parser.add_argument('--prefix', help='new installation directory')
    parser.add_argument('--config', help='site JSON for noninteractive installation')
    parser.add_argument('--dependencies', help='shared directory containing user-supplied software (default: dependencies/ beside install.sh)')
    parser.add_argument('--wheelhouse', help='local directory of pre-downloaded wheels for offline installation')
    parser.add_argument('--allow-site-builds', action='store_true', help='accept verified local variants of reference native binaries/settings and record their hashes')
    parser.add_argument('--package-dir', default=str(Path(__file__).resolve().parent), help=argparse.SUPPRESS)
    parser.add_argument('--check-only', action='store_true', help='verify an already completed installation')
    args = parser.parse_args(argv)
    try:
        if args.check_only:
            if not args.prefix:
                raise InstallError('--check-only requires --prefix')
            root = Path(args.prefix).absolute()
            state = read_json(root / '.neflow_install_state.json')
            if state.get('phase') != 'COMPLETE':
                raise InstallError('Installation is not complete')
            if digest(root / 'reports/installed_manifest.json') != state.get('installed_manifest_sha256'):
                raise InstallError('Installed file manifest was modified')
            if digest(root / 'reports/INSTALLATION.json') != state.get('installation_report_sha256'):
                raise InstallError('Installation report was modified')
            verify_installed(root, read_json(root / 'reports/installed_manifest.json'))
            result = dict(read_json(root / 'reports/INSTALLATION.json'), installed_files_verified=True)
            verify_external(result['external_dependencies'])
        else:
            package = Path(args.package_dir).resolve()
            inputs = Path(args.dependencies).expanduser().resolve() if args.dependencies else package / 'dependencies'
            if not args.config and not sys.stdin.isatty():
                raise InstallError('Run bash install.sh in a terminal, or pass --config site.local.json for unattended setup.')
            verify_package(package)
            check_platform(read_json(package / 'package.json'))
            if args.dependencies and not inputs.is_dir():
                raise InstallError('Dependency directory does not exist: ' + str(inputs))
            wheelhouse = local_wheelhouse(inputs, args.wheelhouse)
            site = read_json(args.config) if args.config else {}
            if not isinstance(site, dict):
                raise InstallError('The site configuration must be a JSON object.')
            native = site.get('native')
            if native is None:
                progress('Looking for local scientific software in ' + str(inputs) + ' ...')
                # -I intentionally excludes the checkout from the Python import path.
                helper = runpy.run_path(str(package / 'dependency_inputs.py'))
                try:
                    native = helper['resolve_inputs'](inputs)
                except helper['DependencyInputError'] as exc:
                    raise InstallError(str(exc)) from exc
            if not args.config:
                site = prompt_site(package, args.prefix)
            site['native'] = native
            site = validate_site(site, args.prefix)
            if Path(site['workspace_root']).is_relative_to(inputs):
                raise InstallError('Choose an installation directory outside the dependency drop-in folder.')
            progress('Python wheels: ' + (str(wheelhouse) + ' (offline)' if wheelhouse else 'configured package index'))
            result = install(package, site, wheelhouse, args.allow_site_builds)
        if args.config or not sys.stdin.isatty():
            print(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False))
        print('\nNEFlow setup is complete. Launcher: ' + result['entry'])
        if result['external_dependencies']['Shermo'].get('source') == 'bundled':
            print('Shermo 2.6.2: T. Lu and Q. Chen, Comput. Theor. Chem. 1200, 113249 (2021). DOI: 10.1016/j.comptc.2021.113249')
        print('Upload the MOL file to inbox/ under the extracted bundle, then run bash start.sh.')
        print('The launcher configures the environment and project directories automatically.')
        details = result.get('gaussian_configuration')
        if details:
            effective = details['effective']
            print('Gaussian PGI_FASTMATH_CPU: ' + (repr(effective['value']) if effective['is_set'] else 'not set')
                + '. Policy: ' + details['policy'] + '. The environment was checked. Whether sandybridge is needed must be verified on a compute node.')
        print('Keep reports/INSTALLATION.json and verify the setup on a compute node before production use. The installer submitted no jobs.')
        return 0
    except EOFError:
        print('Setup input ended before all questions were answered.', file=sys.stderr)
        return 2
    except (InstallError, OSError, ValueError, KeyError, subprocess.SubprocessError) as exc:
        print('Installation incomplete: ' + str(exc), file=sys.stderr)
        return 2


if __name__ == '__main__':
    raise SystemExit(main())
