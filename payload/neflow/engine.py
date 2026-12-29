"""Persistent, conservative Slurm orchestration for NEFlow.

Scheduling completion never substitutes for scientific collection/QC.  Unknown
submission outcomes are reconciled by a unique job name and are never blindly
resubmitted.  This module does not decide scientific methods or discard data.
"""
from __future__ import annotations

from copy import deepcopy
from datetime import datetime, timedelta, timezone
from pathlib import Path
import getpass
import hashlib
import importlib.util
import json
import os
import re
import shlex
import uuid

from . import common
from .resource_planner import stage_resources


STAGES = ('md', 'gfn0', 'gfn2', 'opt', 'sp', 'property', 'thermo')
DEPS = {'md': (), 'gfn0': ('md',), 'gfn2': ('gfn0',), 'opt': ('gfn2',),
        'sp': ('opt',), 'property': ('opt',), 'thermo': ('opt', 'sp')}
ALL_STAGES = ('starts', 'gentor', *STAGES)
FAILED = {'FAILED', 'CANCELLED', 'TIMEOUT', 'NODE_FAIL', 'OUT_OF_MEMORY',
          'BOOT_FAIL', 'PREEMPTED', 'DEADLINE', 'REVOKED'}
ACTIVE = {'PENDING', 'RUNNING', 'CONFIGURING', 'COMPLETING', 'RESIZING',
          'REQUEUED', 'REQUEUE_FED', 'REQUEUE_HOLD', 'SUSPENDED', 'STAGE_OUT'}
UNCERTAIN = {'SUBMITTING', 'SUBMISSION_UNKNOWN'}


def _now():
    return datetime.now(timezone.utc).isoformat()


def workflow_graph(config):
    """Freeze only the scientific branches actually selected by the user."""
    from .search_runtime import options
    search = options(config)
    deps = {}
    if search['mode'] in ('md', 'hybrid'):
        if search['md_starts'] == 3:
            deps['starts'] = ()
        deps['md'] = ('starts',) if search['md_starts'] == 3 else ()
        deps['gfn0'] = ('md',)
    if search['mode'] in ('gentor', 'hybrid'):
        deps['gentor'] = ()
    deps['gfn2'] = tuple(s for s in ('gfn0', 'gentor') if s in deps)
    deps.update(opt=('gfn2',), sp=('opt',), property=('opt',), thermo=('opt', 'sp'))
    names = tuple(s for s in ALL_STAGES if s in deps)
    return names, deps


def _load(project):
    project = Path(project).resolve()
    config = common.load_config(project)
    path = common.project_path(project, 'state.json')
    state = common.read_json(path) if path.exists() else {}
    if state.get('schema_version', 1) != 1:
        raise common.WorkflowError('Unsupported workflow state schema')
    digest = common.sha256(project / 'config.json')
    if state.get('config_sha256', digest) != digest:
        raise common.WorkflowError('Frozen configuration hash changed; reconcile before proceeding')
    state.setdefault('schema_version', 1)
    state.setdefault('created', _now())
    state.setdefault('config_sha256', digest)
    state.setdefault('status', 'PREPARED')
    state.setdefault('controllers', {})
    state.setdefault('stages', {})
    names, deps = workflow_graph(config)
    if set(state['stages']) - set(names):
        raise common.NeedsReview('Saved stages do not match the frozen search mode; do not change a running project plan')
    for name in names:
        state['stages'].setdefault(name, {'status': 'PENDING'})
    # Submitted scripts are part of the immutable receipt, just like task and
    # scientific input manifests. In particular, a modified script must never
    # be reused while resolving an uncertain scheduler response.
    for entry in [*state['stages'].values(), *state['controllers'].values(), *state.get('recovery_requests', {}).values()]:
        if entry.get('script_sha256'):
            script = common.project_path(project, entry['script'])
            if not script.is_file() or common.sha256(script) != entry['script_sha256']:
                raise common.NeedsReview('Frozen submission script is missing or changed: ' + str(script))
    if state['status'] == 'COMPLETE':
        _validate_final_result(project, config, state)
    return project, config, state


def _validate_final_result(project, config, state, *, manifest_path=None):
    """A former COMPLETE flag is valid only while its retained files agree."""
    result = state.get('result')
    manifest = common.project_path(project, manifest_path or 'results/result.json')
    expected = state.get('result_manifest_sha256')
    if (not isinstance(result, dict) or result.get('complete') is not True
            or result.get('workflow') != config['workflow'] or not expected
            or not manifest.is_file() or common.sha256(manifest) != expected
            or common.read_json(manifest) != result):
        raise common.NeedsReview('Completed result manifest is missing or changed; inspect retained evidence')
    outputs, hashes = result.get('deliverables'), result.get('deliverable_sha256')
    if (not isinstance(outputs, list) or not outputs or not all(isinstance(p, str) for p in outputs)
            or len(set(outputs)) != len(outputs) or not isinstance(hashes, dict)
            or set(outputs) != set(hashes)):
        raise common.NeedsReview('Completed result deliverable hash manifest is incomplete')
    checks = dict(hashes)
    if config['workflow'] == 'ecd':
        curve, digest = result.get('native_curve'), result.get('native_curve_sha256')
        if not isinstance(curve, str) or not isinstance(digest, str):
            raise common.NeedsReview('Completed ECD native curve hash is missing')
        checks[curve] = digest
        branches=result.get('functional_results')
        from .profiles import property_methods
        expected_methods=property_methods(config)
        if len(expected_methods)>1 and branches is None:
            raise common.NeedsReview('Completed ECD result is missing requested functional datasets')
        if branches is not None:
            if (not isinstance(branches,list) or not branches
                    or any(not isinstance(item,dict) for item in branches)):
                raise common.NeedsReview('Completed ECD functional results are malformed')
            ids=[item.get('id') for item in branches]
            expected_ids=[item['id'] for item in expected_methods]
            if (not all(isinstance(identifier,str) for identifier in ids)
                    or len(set(ids))!=len(ids) or ids!=expected_ids):
                raise common.NeedsReview('Completed ECD functional results do not match requested methods')
            native_paths=[]
            for item,method in zip(branches,expected_methods):
                if item.get('route')!=method['route']:
                    raise common.NeedsReview('Completed ECD functional route differs from requested method')
                curve,digest=item.get('native_curve'),item.get('native_curve_sha256')
                if not isinstance(curve,str) or not isinstance(digest,str):
                    raise common.NeedsReview('Completed ECD functional curve hash is missing')
                native_paths.append(str(common.project_path(project,curve)))
                checks[curve]=digest
            if len(set(native_paths))!=len(native_paths):
                raise common.NeedsReview('Completed ECD functional curves share an output path')
    for name, digest in checks.items():
        path = common.project_path(project, name)
        if (not isinstance(digest, str) or not re.fullmatch(r'[0-9a-f]{64}', digest)
                or not path.is_file() or common.sha256(path) != digest):
            raise common.NeedsReview('Completed result file is missing or changed: ' + str(path))


def _save(project, state):
    state['updated'] = _now()
    common.atomic_json(common.project_path(project, 'state.json'), state)
    if (state.get('attention') or {}).get('stage') == 'opt':
        from . import opt_repair
        try:
            opt_repair.inspect(project)
        except Exception as exc:
            # Diagnostics must not conceal the original calculation failure.
            common.atomic_json(common.project_path(project, 'audit/opt_status_error.json'),
                               {'error':type(exc).__name__+': '+str(exc), 'time':_now()})


def _record(project, event_name, **values):
    common.event(project, dict(event=event_name, time=_now(), **values))


def _is_failure(value):
    return _state(value) in FAILED


def _state(value):
    if isinstance(value, dict):
        value = value.get('state', 'UNKNOWN')
    words = str(value or 'UNKNOWN').strip().upper().split()
    return words[0].rstrip('+') if words else 'UNKNOWN'


def _jobid(value):
    value = str(value).strip()
    if not re.fullmatch(r'[0-9]+', value):
        raise common.WorkflowError('Invalid Slurm job ID: ' + repr(value))
    return value


def _base_jobid(value):
    base = str(value).split('_', 1)[0].split('.', 1)[0]
    return base if base.isdigit() else None


def _result_text(receipt, key):
    value = receipt.get(key, '')
    # run_control returns text; this also supports explicit Path receipts used by
    # adapters. Never guess that arbitrary stdout text is a filesystem path.
    return value.read_text(encoding='utf-8', errors='replace') if isinstance(value, Path) else str(value)


def _tracked_submission_members(project, job, entry):
    """Use the recorded submission script to identify an independent job."""
    if entry.get('job_id') != job:
        return set()
    script = common.project_path(project, entry['script'])
    content = script.read_bytes()
    if hashlib.sha256(content).hexdigest() != entry['script_sha256']:
        return set()
    directives = re.findall(r'^#SBATCH[ \t]+--array\b[^\r\n]*', content.decode('utf-8'), re.M)
    if 'indices' not in entry:
        return {job} if not directives else set()
    indices = entry['indices']
    if (not isinstance(indices, list) or not indices
            or any(type(i) is not int or i < 0 for i in indices)
            or len(indices) != len(set(indices))):
        return set()
    directive = '#SBATCH --array=0-' + str(len(indices) - 1)
    return {job + '_' + str(i) for i in range(len(indices))} if directives == [directive] else set()


def _fallback_terminal_accounting_complete(project, job, ids, values, tracked_entry=None):
    """Prove all frozen array members ended before accepting fallback terminal state."""
    try:
        if len(ids) != len(values) or not ids or len(ids) != len(set(ids)):
            return False
        if any(_state(v) not in FAILED | {'COMPLETED'} for v in values):
            return False
        if tracked_entry is not None:
            expected = _tracked_submission_members(project, job, tracked_entry)
            return bool(expected) and expected.issubset(ids) and not set(ids) - expected - {job}
        state = common.read_json(common.project_path(project, 'state.json'))
        matches = [(name, entry) for name, entry in state['stages'].items()
                   if entry.get('job_id') == job]
        if len(matches) == 1:
            name, entry = matches[0]
            tasks = _tasks(project, name, entry)
            indices = entry.get('retry_indices', list(range(len(tasks))))
            if (not isinstance(indices, list) or not indices or len(indices) != len(set(indices))
                    or any(type(i) is not int or i < 0 or i >= len(tasks) for i in indices)):
                return False
            expected = {job + '_' + str(i) for i in range(len(indices))}
            return expected.issubset(ids) and not set(ids) - expected - {job}
        if matches:
            return False
        entries = [*state.get('controllers', {}).values(), *state.get('recovery_requests', {}).values()]
        matches = [entry for entry in entries if entry.get('job_id') == job]
        return len(matches) == 1 and ids == [job]
    except Exception:
        return False


class SubmissionRejected(common.WorkflowError):
    """The scheduler explicitly rejected a request; no retry is automatic."""


class NativeSlurm:
    """All Slurm interaction goes through the workspace's audited control API."""
    offline = False

    def __init__(self, project):
        self.project = Path(project).resolve()
        self.user = getpass.getuser()
        self.since = (datetime.now(timezone.utc) - timedelta(days=30)).date().isoformat()

    def _call(self, tag, argv, timeout=60):
        receipt = common.run_control(self.project, tag, argv, timeout=timeout)
        return int(receipt.get('exit_code', 0)), _result_text(receipt, 'stdout'), _result_text(receipt, 'stderr')

    def submit(self, script, token, dependencies):
        argv = ['sbatch', '--parsable', '--job-name=' + token, '--comment=' + token]
        if dependencies:
            argv.append('--dependency=afterany:' + ':'.join(_jobid(i) for i in dependencies))
        argv.append(str(script))
        code, out, err = self._call('submit_' + token, argv)
        if code:
            raise SubmissionRejected('sbatch rejected submission: ' + err[-1800:])
        match = re.fullmatch(r'\s*([0-9]+)(?:;[A-Za-z0-9_.-]+)?\s*', out)
        if not match:
            raise common.WorkflowError('sbatch response was ambiguous; reconcile unique job token ' + token)
        return _jobid(match.group(1))

    def reconcile(self, token):
        found = set()
        failures = []
        requests = [
            ('queue', ['squeue', '--noheader', '--user=' + self.user, '--name=' + token,
                       '--format=%i|%j|%T']),
            ('accounting', ['sacct', '--noheader', '--parsable2', '--allocations',
                            '--user=' + self.user, '--name=' + token,
                            '--starttime=' + self.since, '--format=JobID,JobName%128,State,ExitCode']),
        ]
        for label, argv in requests:
            try:
                code, out, err = self._call('reconcile_' + label + '_' + token, argv)
                if code:
                    failures.append(label + ': ' + err[-800:])
                    continue
                for line in out.splitlines():
                    fields = [s.strip() for s in line.split('|')]
                    if len(fields) >= 2 and fields[1] == token:
                        job = _base_jobid(fields[0])
                        if job:
                            found.add(job)
            except Exception as exc:
                failures.append(label + ': ' + str(exc))
        if not found and len(failures) == len(requests):
            raise common.WorkflowError('Cannot reconcile submission: ' + '; '.join(failures))
        return sorted(found)

    def query(self, jobids, *, tracked_entry=None):
        ids = sorted({_jobid(i) for i in jobids})
        if not ids:
            return {}
        records = {job: [] for job in ids}
        record_ids = {job: [] for job in ids}
        queued = {job: [] for job in ids}
        errors = []
        fallback_used = False
        requests = [
            ('queue', ['squeue', '--noheader', '--array', '--jobs=' + ','.join(ids),
                       '--format=%F|%T|%i|%R']),
            ('accounting', ['sacct', '--noheader', '--parsable2', '--jobs=' + ','.join(ids),
                            '--format=JobID,State,ExitCode']),
        ]
        for label, argv in requests:
            try:
                code, out, err = self._call('query_' + label + '_' + hashlib.sha256(','.join(ids).encode()).hexdigest()[:12], argv)
                if (label == 'queue' and code and
                        re.fullmatch(r'\s*slurm_load_jobs error:\s*Invalid job id specified\s*', err, re.I)):
                    # Some centers return a nonzero exit when a requested ID
                    # already left the queue. Query the full current user's
                    # queue, not an empty queue or only the problematic ID.
                    if not re.fullmatch(r'[A-Za-z0-9_.-]+', self.user):
                        raise common.WorkflowError('Cannot safely query queue for this username')
                    code, out, err = self._call('query_full_user_queue_compat',
                        ['squeue', '--noheader', '--array', '--user=' + self.user,
                         '--format=%F|%T|%i|%R'])
                    if not code:
                        for line in out.splitlines():
                            fields = [s.strip() for s in line.split('|')]
                            if len(fields) != 4 or not _base_jobid(fields[0]) or not fields[1]:
                                raise common.WorkflowError('Malformed full-user queue data')
                        fallback_used = True
                if code:
                    errors.append(label + ': ' + err[-800:])
                    continue
                for line in out.splitlines():
                    fields = [s.strip() for s in line.split('|')]
                    if len(fields) < 2:
                        continue
                    if label == 'queue':
                        base = _base_jobid(fields[0])
                        if base not in queued and len(fields) > 2:
                            base = _base_jobid(fields[2])
                        if base in queued:
                            queued[base].append(_state(fields[1]))
                    elif '.' not in fields[0]:  # batch/extern are not additional jobs
                        base = _base_jobid(fields[0])
                        if base in records:
                            state = _state(fields[1])
                            if len(fields) > 2 and fields[2] and fields[2] != '0:0' and state == 'COMPLETED':
                                state = 'FAILED'
                            records[base].append(state)
                            record_ids[base].append(fields[0])
            except Exception as exc:
                errors.append(label + ': ' + str(exc))
        result = {}
        for job in ids:
            values = records[job] + queued[job]
            bad = sorted(set(values) & FAILED)
            active = sorted(set(queued[job]) & ACTIVE) or sorted(set(values) & ACTIVE)
            # An array can simultaneously contain failed and still-running
            # members. Never expose an aggregate failure while any member is
            # active: some callers use the aggregate state to plan retries.
            if active:
                state = 'PENDING' if set(active) == {'PENDING'} else 'RUNNING'
            elif queued[job] or errors or any(v not in FAILED | {'COMPLETED'} for v in records[job]):
                # Any non-active entry still present in the queue, a failed
                # query, or an unrecognised accounting state is ambiguous.
                state = 'UNKNOWN'
            elif bad:
                state = bad[0]
            elif values and all(v == 'COMPLETED' for v in values):
                state = 'COMPLETED'
            else:
                state = 'UNKNOWN'
            job_errors = list(errors)
            if (fallback_used and state in FAILED | {'COMPLETED'}
                    and not _fallback_terminal_accounting_complete(self.project, job, record_ids[job], records[job], tracked_entry)):
                state = 'UNKNOWN'
                job_errors.append('accounting: terminal job members cannot be verified against frozen tasks')
            result[job] = {'state': state, 'accounting_states': records[job],
                           'accounting_job_ids': record_ids[job],
                           'queue_states': queued[job], 'query_errors': job_errors}
        return result


def query_submitted_job(backend, entry):
    """Query a job from an addition or rendering journal."""
    job = _jobid(entry['job_id'])
    if isinstance(backend, NativeSlurm):
        observed = backend.query([job], tracked_entry=entry)
    else:
        observed = backend.query([job])
    return observed.get(job, {'state': 'UNKNOWN'})


def plan(project):
    """Read-only plan. Does not prepare inputs, submit, or query Slurm."""
    project, config, state = _load(project)
    names, deps = workflow_graph(config)
    ready = [s for s in names if state['stages'][s]['status'] in {'PENDING', 'PREPARED'}
             and all(state['stages'][d]['status'] == 'COMPLETE' for d in deps[s])]
    result = {'project': str(project), 'workflow': config['workflow'],
            'config_sha256': state['config_sha256'], 'status': state['status'],
            'stages': state['stages'], 'ready_stages': ready,
            'dag': {s: list(deps[s]) for s in names},
            'next_action': 'aggregate' if all(state['stages'][s]['status'] == 'COMPLETE' for s in names) else 'advance',
            'submitted_by_this_call': False}
    if 'attention' in state:
        result['attention'] = deepcopy(state['attention'])
    if state['status'] == 'COMPLETE':
        result.update(deliverables=state['result']['deliverables'], result_integrity='verified')
        result['next_action'] = 'none'
    return result


def status(project):
    return plan(project)


def _directive(count, config, offline=False):
    if isinstance(count, bool) or not isinstance(count, int) or count < 1:
        raise common.WorkflowError('Cannot submit an empty or malformed task array')
    helper = Path(config['workspace_root']) / '_control/slurm_array_directive.py'
    if helper.is_file():
        spec = importlib.util.spec_from_file_location('neflow_workspace_array_policy', helper)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        value = module.array_directive(count)
    elif offline:
        value = '#SBATCH --array=0-' + str(count - 1)
    else:
        raise common.WorkflowError('Required workspace array policy helper is missing: ' + str(helper))
    if value != '#SBATCH --array=0-' + str(count - 1):
        raise common.WorkflowError('Workspace array directive violates the no-throttle policy')
    return value


def _safe_option(value, name):
    value = str(value)
    if not re.fullmatch(r'[A-Za-z0-9_.-]+', value):
        raise common.WorkflowError('Invalid Slurm ' + name)
    return value


def _positive(value, name):
    try:
        number = float(value)
    except (TypeError, ValueError):
        raise common.WorkflowError('Invalid positive resource: ' + name)
    if not 0 < number < 100000:
        raise common.WorkflowError('Invalid positive resource: ' + name)
    return format(number, 'g')


def _write_script(project, config, stage, count=None, offline=False, controller_token=None,
                  retry_id=None, task_indices=None, controller_action=None):
    controller = stage == 'controller'
    resources = config['resources']
    resource = stage_resources(config, stage)
    scheduler = config.get('scheduler', {'type': 'slurm'})
    if scheduler.get('type') != 'slurm':
        raise common.WorkflowError('NEFlow supports Slurm only; configure a supported scheduler before submitting')
    cores = _positive(resource['cores'], 'cores')
    memory = _positive(resource['slurm_mem_GB'], 'memory')
    hours = _positive(resource['walltime_hours'], 'walltime')
    suffix = controller_token if controller else stage + ('_retry_' + _safe_option(retry_id, 'retry id') if retry_id else '')
    hours_number = float(hours)
    if not hours_number.is_integer() or not float(cores).is_integer():
        raise common.WorkflowError('Core count and walltime_hours must be integers')
    part = _safe_option(resources['partition'], 'partition')
    if scheduler.get('partition', part) != part:
        raise common.WorkflowError('Frozen scheduler and resource partitions disagree')
    script = common.project_path(project, 'jobs/' + suffix + '.sbatch')
    logdir = common.project_path(project, 'audit/slurm')
    logdir.mkdir(parents=True, exist_ok=True)
    script.parent.mkdir(parents=True, exist_ok=True)
    root = Path(config['workspace_root'])
    python = root / 'envs/analysis/bin/python'
    core = Path(common.CORE_ROOT).resolve()
    q = shlex.quote
    audit_prefix = _safe_option(config['audit_task'], 'audit task')
    lines = ['#!/bin/bash', '#SBATCH --partition=' + part, '#SBATCH --nodes=1',
             '#SBATCH --ntasks=1', '#SBATCH --cpus-per-task=' + cores,
             '#SBATCH --mem=' + memory + 'G',
             '#SBATCH --time=' + str(int(hours_number)) + ':00:00',
             '#SBATCH --output=' + q(str(logdir / (suffix + '-%A_%a.out'))),
             '#SBATCH --error=' + q(str(logdir / (suffix + '-%A_%a.err')))]
    for key in ('account', 'qos'):
        value = scheduler.get(key, resources.get(key))
        if value is not None:
            lines.append('#SBATCH --' + key + '=' + _safe_option(value, key))
    if not controller:
        lines.append(_directive(count, config, offline))
    lines += ['set -euo pipefail', 'source ' + q(str(root / 'env.sh')),
              'export NEFLOW_ROOT=' + q(str(root)),
              'export PYTHONPATH=' + q(str(core)), 'export PYTHONDONTWRITEBYTECODE=1',
              'export PYTHONFAULTHANDLER=1',
              'export OMP_NUM_THREADS=' + cores, 'export MKL_NUM_THREADS=1',
              'export OPENBLAS_NUM_THREADS=1', 'export OMP_STACKSIZE=500M',
              'ulimit -s unlimited', 'cd ' + q(str(project))]
    if controller:
        task = audit_prefix + '_controller_' + controller_token[-16:]
        action = [str(python), '-B', '-m', 'neflow.cli', *(controller_action or ['advance', '--project', str(project), '--execute'])]
        lines.append('exec ' + q(str(python)) + ' -B ' + q(str(root / '_control/audited_run.py')) + ' --task ' + q(task)
                     + ' --cwd "$PWD" --timeout 3500 -- ' + shlex.join(action))
    else:
        scratch = Path(config.get('scratch_root', str(project / 'scratch'))).expanduser()
        if not scratch.is_absolute():
            raise common.WorkflowError('Scratch root must be absolute')
        for component in (scratch, *scratch.parents):
            if component.is_symlink():
                raise common.WorkflowError('Scratch root must not traverse a symlink')
        identity = hashlib.sha256(str(Path(project).resolve()).encode()).hexdigest()[:16]
        scratch_prefix = scratch / ('neflow_' + identity) / (stage + '_')
        lines += ['idx=${SLURM_ARRAY_TASK_ID:?Slurm array index is required}',
                  '[[ "$idx" =~ ^[0-9]+$ ]]',
                  'export NMR_ECD_SCRATCH=' + q(str(scratch_prefix)) + '"${SLURM_ARRAY_JOB_ID}_${idx}"',
                  'mkdir -p "$NMR_ECD_SCRATCH"']
        if task_indices is not None:
            if (len(task_indices) != count or len(set(task_indices)) != count
                    or any(not isinstance(i, int) or isinstance(i, bool) or i < 0 for i in task_indices)):
                raise common.WorkflowError('Invalid retry task-index mapping')
            lines += ['task_ids=(' + ' '.join(map(str, task_indices)) + ')', 'idx=${task_ids[$idx]}']
        prefix = 'exec ' + q(str(python)) + ' -B ' + q(str(root / '_control/audited_run.py')) + ' --task '
        task = q(audit_prefix + '_' + stage + '_') + '"${idx}"'
        command = shlex.join([str(python), '-B', '-m', 'neflow.cli', 'worker', '--project', str(project), '--stage', stage])
        lines.append(prefix + task + ' --cwd "$PWD" --timeout ' + str(int(hours_number * 3600) - 120)
                     + ' -- ' + command + ' --index "$idx"')
    text = '\n'.join(lines) + '\n'
    if script.exists():
        if script.read_text(encoding='utf-8') != text:
            raise common.WorkflowError('Prepared job script changed; refusing overwrite: ' + str(script))
    else:
        with script.open('x', encoding='utf-8', newline='\n') as out:
            out.write(text)
    return script


def _new_token(project, kind):
    short = hashlib.sha256(str(project).encode()).hexdigest()[:8]
    return 'nef_' + short + '_' + kind + '_' + uuid.uuid4().hex[:16]


def _submit(project, state, entry, backend, script, dependencies, kind):
    """Persist intent before interacting with sbatch. An uncertain call is sticky."""
    token = entry.setdefault('token', _new_token(project, kind))
    entry.update(status='SUBMITTING', script=str(script), script_sha256=common.sha256(script),
                 dependencies=list(dependencies), submission_started=_now())
    _save(project, state)
    _record(project, 'submission_intent', kind=kind, token=token, script=str(script), dependencies=dependencies)
    try:
        job = _jobid(backend.submit(script, token, dependencies))
    except SubmissionRejected as exc:
        entry.update(status='FAILED', submission_error=str(exc))
        state.update(status='NEEDS_ATTENTION', attention={'kind': kind, 'reason': str(exc)})
        _save(project, state)
        return False
    except Exception as exc:
        entry.update(status='SUBMISSION_UNKNOWN', submission_error=str(exc))
        state.update(status='NEEDS_ATTENTION', attention={'kind': kind,
                     'reason': 'Submission outcome unknown; reconcile token before any further submit', 'token': token})
        _save(project, state)
        return False
    entry.update(status='SUBMITTED', job_id=job, submitted=_now())
    _save(project, state)
    _record(project, 'submitted', kind=kind, token=token, job_id=job)
    return True


def _reconcile(project, state, entry, backend, kind):
    if entry.get('status') not in UNCERTAIN:
        return True
    token = entry.get('token')
    if not token:
        raise common.WorkflowError('Submission intent has no unique reconciliation token')
    try:
        matches = sorted({_jobid(i) for i in backend.reconcile(token)})
    except Exception as exc:
        matches = []
        entry['reconciliation_error'] = str(exc)
    if len(matches) == 1:
        entry.update(status='SUBMITTED', job_id=matches[0], reconciled=_now())
        _record(project, 'submission_reconciled', kind=kind, token=token, job_id=matches[0])
        _save(project, state)
        return True
    state.update(status='NEEDS_ATTENTION', attention={'kind': kind, 'token': token,
                 'reason': 'Submission reconciliation is not unique; no resubmission performed', 'matches': matches})
    _save(project, state)
    return False


def _tasks(project, name, entry):
    path = common.project_path(project, 'stages/' + name + '/tasks.json')
    if not path.is_file() or common.sha256(path) != entry.get('tasks_sha256'):
        raise common.WorkflowError('Frozen task manifest is missing or changed for ' + name)
    tasks = common.read_json(path)
    if not isinstance(tasks, list) or [t.get('index') for t in tasks] != list(range(len(tasks))) or len(tasks) != entry['task_count']:
        raise common.WorkflowError('Task manifest index/count mismatch for ' + name)
    return tasks


def _all_worker_receipts(project, name, entry, config_sha):
    """Only for transient scheduler absence; collect still validates native data."""
    try:
        tasks = _tasks(project, name, entry)
        for task in tasks:
            from .recovery import active_task
            task = active_task(project, name, task)
            folder = common.project_path(project, task['workdir'])
            path = folder / 'worker.completed.json'
            if not path.is_file():
                return False
            receipt = common.read_json(path)
            if receipt.get('complete') is not True or receipt.get('stage') != name or receipt.get('index') != task['index'] or receipt.get('config_sha256') != config_sha:
                return False
        return bool(tasks)
    except Exception:
        return False


def _reuse_native_stage(project, config, state, name, entry, adapter):
    """One bounded reparse of successful native results after worker failure.

    Requires complete, terminal array accounting before touching results. An
    audited native failure, changed input, unknown queue or QC failure still
    blocks. The original failed Slurm receipt is retained, never overwritten.
    """
    if name not in {'opt', 'sp', 'property', 'thermo'}:
        return False
    observed = entry.get('observed', {})
    if (observed.get('query_errors') != [] or observed.get('queue_states') != []
            or not observed.get('accounting_job_ids')):
        return False
    tasks = _tasks(project, name, entry)
    indices = entry.get('retry_indices', list(range(len(tasks))))
    if (not isinstance(indices, list) or not indices or len(indices) != len(set(indices))
            or any(type(i) is not int or i < 0 or i >= len(tasks) for i in indices)):
        raise common.NeedsReview('Malformed recovery task indices')
    expected_ids = {entry['job_id'] + '_' + str(i) for i in range(len(indices))}
    ids = observed.get('accounting_job_ids', [])
    values = observed.get('accounting_states', [])
    if (len(ids) != len(values) or len(ids) != len(set(ids))
            or not expected_ids.issubset(ids)
            or set(ids) - expected_ids - {entry['job_id']}
            or any(_state(v) not in FAILED | {'COMPLETED'} for v in values)):
        return False
    from . import recovery
    missing, proofs = [], []
    for original in tasks:
        task = recovery.active_task(project, name, original)
        recovery._check_inputs(task)
        if recovery._completed(project, name, task):
            continue
        proof = recovery._native_record(project, common.project_path(project, task['workdir']))
        if proof.get('kind') != 'successful':
            return False
        proofs.append(dict(index=task['index'], tag=task['tag'], **proof))
        missing.append(task)
    previous = entry.get('native_recovery')
    if previous and missing:
        raise common.NeedsReview('Automatic native-result reuse was already attempted; inspect worker diagnostics and use the built-in recovery menu. No quantum job was resubmitted.')
    if not previous:
        entry['native_recovery'] = {'attempt': 1, 'status': 'RUNNING', 'started': _now(),
            'original_job_id': entry['job_id'], 'original_observed': deepcopy(observed),
            'reparsed_task_indices': [t['index'] for t in missing], 'proofs': proofs,
            'additional_quantum_jobs': 0}
        _save(project, state)  # crash here or during QC cannot create a retry loop
        _record(project, 'native_result_reuse_started', stage=name,
                task_indices=[t['index'] for t in missing], additional_quantum_jobs=0)
    with common.reusable_native_only():
        for task in missing:
            # Repeat through the standard worker path: parse, atom mapping,
            # stereochemistry, method and frequency/property QC all still apply.
            adapter.run_task(project, name, task['index'])
            if not recovery._completed(project, name, task):
                raise common.NeedsReview('Reused native result lacks a validated completion record')
            common.atomic_json(common.project_path(project, task['workdir'])/'worker.completed.json',
                {'complete': True, 'stage': name, 'index': task['index'],
                 'config_sha256': state['config_sha256'], 'reused_native_result': True})
    entry['native_recovery'].update(status='COMPLETE', completed=_now())
    _save(project, state)
    _record(project, 'native_result_reuse_complete', stage=name, additional_quantum_jobs=0)
    return True


def _controllers(project, config, state, backend, dependencies, reason):
    dependencies = sorted({_jobid(i) for i in dependencies})
    key = hashlib.sha256(json.dumps(dependencies).encode()).hexdigest()[:20]
    if not dependencies:
        key = 'initial'
    entry = state['controllers'].get(key)
    if entry:
        if not _reconcile(project, state, entry, backend, 'controller'):
            return False
        if entry.get('status') == 'FAILED':
            # A rejected controller has no job_id. It must not be mistaken for
            # a queued callback on the next explicit resume.
            state.update(status='NEEDS_ATTENTION', attention={'kind': 'controller',
                         'reason': entry.get('submission_error', 'Controller submission failed; inspect its audit'),
                         'token': entry.get('token')})
            _save(project, state)
            return False
        if not entry.get('consumed'):
            return True
        # One callback per dependency set. A manual resume may execute collection
        # again in a new controller, but an automatic callback must never loop.
        if dependencies:
            state.update(status='NEEDS_ATTENTION', attention={
                'kind': 'controller', 'job_ids': dependencies,
                'reason': ('The completion callback already ran, but its upstream work is not yet verifiable. '
                           'No live callback remains for this dependency set; inspect scheduler/worker receipts '
                           'and explicitly resume once they are available. No task was resubmitted.')})
            _save(project, state)
            return False
        key = 'resume_' + uuid.uuid4().hex[:12]
    token = _new_token(project, 'control')
    entry = {'token': token, 'reason': reason, 'consumed': False}
    state['controllers'][key] = entry
    script = _write_script(project, config, 'controller', offline=bool(getattr(backend, 'offline', False)), controller_token=token)
    return _submit(project, state, entry, backend, script, dependencies, 'controller')


def _modules(stages_module, post_module):
    if stages_module is None:
        from . import stages as stages_module
    if post_module is None:
        from . import post as post_module
    return stages_module, post_module


def advance(project, execute=False, *, backend=None, stages_module=None, post_module=None):
    """Advance a project after explicit run/resume authorization.

    On a login node the native backend queues a controller only. Actual scientific
    preparation/collection/aggregation occurs in its compute-node allocation.
    Tests inject an offline backend and deterministic scientific adapters.
    """
    if not execute:
        return plan(project)
    with common.locked(Path(project), name='workflow'):
        project, config, state = _load(project)
        names, deps = workflow_graph(config)
        if state['status'] == 'COMPLETE':
            return dict(status='COMPLETE', project=str(project), submitted_by_this_call=False)
        backend = backend or NativeSlurm(project)
        offline = bool(getattr(backend, 'offline', False))
        # Do not issue any new request while an earlier sbatch result is unknown.
        for name, entry in [*state['stages'].items(), *[('controller', e) for e in state['controllers'].values()]]:
            if not _reconcile(project, state, entry, backend, name):
                return dict(status=state['status'], attention=state['attention'])
        state.pop('attention', None)
        state['status'] = 'RUNNING'
        current_controller = os.environ.get('SLURM_JOB_ID')
        for entry in state['controllers'].values():
            if current_controller and entry.get('job_id') == current_controller:
                entry['consumed'] = True
                entry['started'] = _now()
        if not offline and not current_controller:
            # Reuse an outstanding controller rather than scheduling another on
            # every manual status/resume. Unknown scheduler state remains unknown.
            active = [e for e in state['controllers'].values() if e.get('job_id') and not e.get('consumed')]
            if active:
                observed = backend.query([e['job_id'] for e in active])
                for entry in active:
                    entry['observed'] = observed.get(entry['job_id'], {'state': 'UNKNOWN'})
                    if _is_failure(entry['observed']):
                        state.update(status='NEEDS_ATTENTION', attention={'kind': 'controller', 'job_id': entry['job_id'],
                                     'reason': 'Controller failed; inspect its audit before resuming'})
                        _save(project, state)
                        return dict(status=state['status'], attention=state['attention'])
                    if _state(entry['observed']) != 'COMPLETED':
                        state['status'] = 'WAITING_SCHEDULER'
                        _save(project, state)
                        return dict(status=state['status'], controller_job_id=entry['job_id'])
                    entry['consumed'] = True
            _controllers(project, config, state, backend, [], 'explicit_run_or_resume')
            _save(project, state)
            return dict(status=state['status'], project=str(project), controllers=state['controllers'])
        stages_module, post_module = _modules(stages_module, post_module)
        jobids = [e['job_id'] for e in state['stages'].values()
                  if e.get('status') in {'SUBMITTED', 'FAILED'} and e.get('job_id')]
        observed = backend.query(jobids) if jobids else {}
        for entry in state['stages'].values():
            if entry.get('status') in {'SUBMITTED', 'FAILED'} and entry.get('job_id'):
                entry['observed'] = observed.get(entry['job_id'], {'state': 'UNKNOWN'})
        _save(project, state)
        for name in names:
            entry = state['stages'][name]
            adapter = post_module if name == 'thermo' else stages_module
            failed_job = (entry['status'] in {'SUBMITTED', 'FAILED'}
                          and _state(entry.get('observed')) in FAILED)
            if failed_job:
                try:
                    reused = _reuse_native_stage(project, config, state, name, entry, adapter)
                except Exception as exc:
                    reused = False
                    entry['error'] = 'Native-result reuse requires review: ' + str(exc)
                if reused:
                    # NEEDS_REVIEW enters the normal collection path below.
                    entry['status'] = 'NEEDS_REVIEW'
            if entry['status'] not in {'SUBMITTED', 'NEEDS_REVIEW'}:
                if entry['status'] == 'FAILED':
                    state.update(status='NEEDS_ATTENTION', attention={'stage': name, 'reason': entry.get('error', entry.get('submission_error', 'Failed stage'))})
                    _save(project, state)
                    return dict(status=state['status'], attention=state['attention'])
                continue
            if entry['status'] == 'SUBMITTED':
                entry['observed'] = observed.get(entry['job_id'], {'state': 'UNKNOWN'})
                native_state = _state(entry['observed'])
                if native_state in FAILED:
                    entry.update(status='FAILED', error=entry.get('error') or 'Slurm stage job failed: ' + native_state)
                    state.update(status='NEEDS_ATTENTION', attention={'stage': name, 'job_id': entry['job_id'], 'reason': entry['error']})
                    _save(project, state)
                    return dict(status=state['status'], attention=state['attention'])
                receipts_complete = _all_worker_receipts(project, name, entry, state['config_sha256'])
                if native_state != 'COMPLETED' and not (native_state == 'UNKNOWN' and receipts_complete):
                    continue
            try:
                _tasks(project, name, entry)
                result = adapter.collect(project, name)
                if result.get('complete') is not True:
                    raise common.WorkflowError('Scientific collection did not return complete:true for ' + name)
            except common.NeedsReview as exc:
                entry.update(status='NEEDS_REVIEW', error=str(exc))
                state.update(status='NEEDS_ATTENTION', attention={'stage': name, 'reason': str(exc)})
                if name=='opt' and getattr(exc,'duplicate_review_pending',False):
                    review_path=project/'stages/opt/duplicate_review.json'
                    if review_path.is_file() and common.read_json(review_path).get('pending'):
                        state['attention'].update(code='POST_OPT_DUPLICATES',
                            action='duplicate-review',native_opt_complete=True,
                            message='Optimization completed successfully. In the wizard, inspect the evidence and confirm whether to merge or retain the conformers.')
                _save(project, state)
                return dict(status=state['status'], attention=state['attention'])
            except Exception as exc:
                entry.update(status='FAILED', error=type(exc).__name__ + ': ' + str(exc))
                state.update(status='NEEDS_ATTENTION', attention={'stage': name, 'reason': entry['error']})
                _save(project, state)
                return dict(status=state['status'], attention=state['attention'])
            entry.update(status='COMPLETE', completed=_now(), collection=result)
            entry.pop('error', None)
            _save(project, state)
            _record(project, 'stage_validated', stage=name, job_id=entry.get('job_id'))
            if name == 'opt':
                from . import opt_repair
                opt_repair.inspect(project)
        # Independent branches are submitted in the same advance call. Thermo
        # becomes eligible after opt + SP without waiting for the property array.
        for name in names:
            entry = state['stages'][name]
            if entry['status'] not in {'PENDING', 'PREPARED'} or not all(state['stages'][d]['status'] == 'COMPLETE' for d in deps[name]):
                continue
            adapter = post_module if name == 'thermo' else stages_module
            try:
                if entry['status'] == 'PENDING':
                    tasks = adapter.prepare(project, name)
                    if not isinstance(tasks, list) or not tasks or [t.get('index') for t in tasks] != list(range(len(tasks))):
                        raise common.WorkflowError('Invalid prepared task manifest for ' + name)
                    manifest = common.project_path(project, 'stages/' + name + '/tasks.json')
                    if common.read_json(manifest) != tasks:
                        raise common.WorkflowError('Returned tasks differ from frozen manifest for ' + name)
                    entry.update(status='PREPARED', task_count=len(tasks), tasks_sha256=common.sha256(manifest))
                    _save(project, state)
                tasks = _tasks(project, name, entry)
                retry_indices = entry.get('retry_indices')
                script = _write_script(project, config, name,
                    len(retry_indices) if retry_indices is not None else len(tasks), offline=offline,
                    retry_id=entry.get('recovery_request_id') if retry_indices is not None else None,
                    task_indices=retry_indices)
            except Exception as exc:
                entry.update(status='FAILED', error=type(exc).__name__ + ': ' + str(exc))
                state.update(status='NEEDS_ATTENTION', attention={'stage': name, 'reason': entry['error']})
                _save(project, state)
                return dict(status=state['status'], attention=state['attention'])
            if not _submit(project, state, entry, backend, script, [], name):
                return dict(status=state['status'], attention=state['attention'])
        if all(state['stages'][s]['status'] == 'COMPLETE' for s in names):
            try:
                result = post_module.aggregate(project)
                if result.get('complete') is not True:
                    raise common.WorkflowError('Final aggregation did not return complete:true')
                result_hash = common.sha256(common.project_path(project, 'results/result.json'))
                candidate = dict(state, status='COMPLETE', result=result, result_manifest_sha256=result_hash)
                _validate_final_result(project, config, candidate)
                state.update(status='COMPLETE', completed=_now(), result=result, result_manifest_sha256=result_hash)
                _record(project, 'workflow_complete', result=result)
            except Exception as exc:
                state.update(status='NEEDS_ATTENTION', attention={'stage': 'aggregate', 'reason': type(exc).__name__ + ': ' + str(exc)})
            _save(project, state)
            return dict(status=state['status'], project=str(project), result=state.get('result'), attention=state.get('attention'))
        waiting = sorted({e['job_id'] for e in state['stages'].values() if e.get('status') == 'SUBMITTED'})
        for job in waiting:
            if not _controllers(project, config, state, backend, [job], 'afterany_stage_frontier'):
                break
        _save(project, state)
        return dict(status=state['status'], project=str(project), stages=state['stages'], controllers=state['controllers'])
