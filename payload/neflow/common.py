"""Path containment, durable state and audited native execution."""
from contextlib import contextmanager
from contextvars import ContextVar
from datetime import datetime, timezone
from pathlib import Path
import base64
import csv
import hashlib
import json
import os
import re
import socket
import subprocess
import sys
import uuid

CORE_ROOT = Path(__file__).resolve().parents[1]
_REUSABLE_NATIVE_ONLY = ContextVar('neflow_reusable_native_only', default=False)

@contextmanager
def reusable_native_only():
    """Reparse retained results without any path capable of native launch."""
    token = _REUSABLE_NATIVE_ONLY.set(True)
    try:
        yield
    finally:
        _REUSABLE_NATIVE_ONLY.reset(token)

class WorkflowError(RuntimeError): pass
class NeedsReview(WorkflowError): pass

def discover_workspace():
    """Find this deployment; source checkouts never inherit another site's path."""
    configured = os.environ.get('NEFLOW_ROOT')
    if configured:
        path = Path(configured).expanduser()
        if not path.is_absolute():
            raise WorkflowError('NEFLOW_ROOT must be an absolute installation path')
        return path.resolve()
    for candidate in CORE_ROOT.parents:
        marker = candidate / 'workspace.json'
        if not marker.is_file():
            continue
        try:
            data = json.loads(marker.read_text(encoding='utf-8-sig'))
        except (OSError, ValueError):
            continue
        if Path(data.get('workspace_root', '')).resolve() == candidate.resolve():
            return candidate.resolve()
    return None

ROOT = discover_workspace()

def active_root():
    if ROOT is None:
        raise WorkflowError('No NEFlow deployment is selected; use the installed bin/neflow entry or source env.sh')
    return Path(ROOT).resolve()

def require_workspace(config):
    """Execution is confined to the selected installed workspace."""
    root = active_root()
    if Path(config['workspace_root']).resolve() != root:
        raise WorkflowError('Project workspace differs from the active NEFlow installation')
    marker = root / 'workspace.json'
    if marker.exists():
        workspace = read_json(marker)
        if Path(workspace.get('workspace_root', '')).resolve() != root:
            raise WorkflowError('Installation workspace marker does not match its location')
    return root

def load_site(root=None):
    """Read and validate only deployment settings; scientific methods stay separate."""
    root = Path(root).resolve() if root is not None else active_root()
    marker = root / 'workspace.json'
    if not marker.is_file():
        raise WorkflowError('NEFlow installation is incomplete: workspace.json is absent')
    workspace = read_json(marker)
    if Path(workspace.get('workspace_root', '')).resolve() != root:
        raise WorkflowError('Installation workspace marker does not match its location')
    site_path = root / 'site.json'
    site = read_json(site_path) if site_path.is_file() else workspace.get('site')
    if not isinstance(site, dict) or Path(site.get('workspace_root', '')).resolve() != root:
        raise WorkflowError('Site configuration is absent or belongs to another installation')
    if workspace.get('site') is not None and workspace['site'] != site:
        raise NeedsReview('site.json differs from the registered installation settings')
    scheduler = site.get('scheduler', {})
    if scheduler.get('type') != 'slurm':
        raise WorkflowError('NEFlow supports Slurm only; this scheduler needs a separate adapter')
    for key in ('partition', 'account', 'qos'):
        value = scheduler.get(key)
        if key == 'partition' and not value:
            raise WorkflowError('A Slurm partition must be configured during installation')
        if value is not None and not re.fullmatch(r'[A-Za-z0-9_.-]+', str(value)):
            raise WorkflowError('Invalid Slurm site setting: ' + key)
    scratch = Path(site.get('scratch_root', str(root / 'scratch'))).expanduser()
    if not scratch.is_absolute():
        raise WorkflowError('scratch_root must be absolute')
    if not isinstance(site.get('resources', {}), dict):
        raise WorkflowError('Site resources must be a JSON object')
    return dict(site, scratch_root=str(scratch.resolve()))

def read_json(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))

def sha256(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''): h.update(block)
    return h.hexdigest()

def atomic_json(path, value):
    path = Path(path)
    if path.is_symlink(): raise WorkflowError('Symlink output refused: ' + str(path))
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name('.' + path.name + '.' + uuid.uuid4().hex)
    data = (json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + '\n').encode('utf-8')
    with temporary.open('xb') as f:
        f.write(data); f.flush(); os.fsync(f.fileno())
    os.replace(temporary, path)

def project_path(project, path):
    base = Path(project).absolute()
    if base.is_symlink(): raise WorkflowError('Symlink project refused')
    candidate = Path(path) if Path(path).is_absolute() else base / path
    try: candidate.absolute().relative_to(base)
    except ValueError: raise WorkflowError('Path is outside project: ' + str(path))
    # Resolve .. and forbid even in-project symlinks: scientific records are local.
    try: candidate.resolve().relative_to(base.resolve())
    except ValueError: raise WorkflowError('Resolved path escapes project: ' + str(path))
    for part in [candidate, *candidate.parents]:
        if part.is_symlink(): raise WorkflowError('Symlink path refused: ' + str(part))
        if part == base: break
    return candidate.resolve()

def load_config(project):
    project = Path(project).resolve()
    cfg = read_json(project / 'config.json')
    if cfg.get('schema_version') != 1 or cfg.get('workflow') not in ('nmr', 'ecd'):
        raise WorkflowError('Unsupported project configuration')
    if Path(cfg['project_root']).resolve() != project:
        raise WorkflowError('Project was moved; frozen absolute paths require review')
    workspace = Path(cfg['workspace_root']).resolve()
    try: project.relative_to(workspace / 'projects')
    except ValueError: raise WorkflowError('Project must be inside workspace/projects')
    if cfg.get('site_sha256'):
        site_path = workspace / 'site.json'
        if not site_path.is_file() or sha256(site_path) != cfg['site_sha256']:
            raise NeedsReview('Deployment settings changed after this project was initialized')
    manifest = project / 'audit/frozen_inputs.json'
    if not manifest.is_file(): raise WorkflowError('Frozen input manifest is absent')
    for name, digest in read_json(manifest).items():
        path = project_path(project, name)
        if not path.is_file() or sha256(path) != digest:
            raise NeedsReview('Frozen input checksum changed: ' + name)
    methods=cfg.get('methods', {})
    routes=[]
    for name,value in methods.items():
        if name=='property_methods':
            if cfg['workflow']!='ecd':
                raise WorkflowError('Multiple property methods apply to ECD only')
            from .profiles import property_methods
            routes.extend(item['route'] for item in property_methods(cfg))
        elif name.endswith('_route'):
            if not isinstance(value,str):
                raise WorkflowError('Gaussian route must be text: '+name)
            routes.append(value)
    for route in routes:
        if re.search(r'(?i)\b(?:scf|int|integral)\s*=', route):
            raise WorkflowError('Explicit SCF/grid overrides are outside this validated profile')
    return cfg

@contextmanager
def locked(project, name='workflow'):
    if not re.fullmatch(r'[A-Za-z0-9_-]+', name): raise WorkflowError('Invalid lock name')
    path = project_path(project, 'audit/locks/' + name + '.lock')
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('a+b') as stream:
        if os.name == 'nt':
            import msvcrt
            stream.seek(0); stream.write(b'0'); stream.flush(); stream.seek(0)
            msvcrt.locking(stream.fileno(), msvcrt.LK_LOCK, 1)
        else:
            import fcntl
            fcntl.flock(stream, fcntl.LOCK_EX)
        try: yield
        finally:
            if os.name == 'nt':
                stream.seek(0); msvcrt.locking(stream.fileno(), msvcrt.LK_UNLCK, 1)
            else: fcntl.flock(stream, fcntl.LOCK_UN)

def event(project, value):
    value = dict(time=datetime.now(timezone.utc).isoformat(), **value) if 'time' not in value else value
    with locked(project, 'events'):
        with project_path(project, 'events.jsonl').open('a', encoding='utf-8') as out:
            out.write(json.dumps(value, ensure_ascii=False, allow_nan=False) + '\n')
            out.flush(); os.fsync(out.fileno())

def dump_csv(path, rows, fieldnames):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', encoding='utf-8-sig', newline='') as out:
        writer = csv.DictWriter(out, fieldnames=fieldnames)
        writer.writeheader(); writer.writerows(rows)

def _audited(project, task, argv, cwd, timeout):
    cfg = load_config(project); root = require_workspace(cfg)
    command = [str(root/'envs/analysis/bin/python'), '-B', str(root/'_control/audited_run.py'), '--task', task,
               '--cwd', str(cwd), '--timeout', str(min(int(timeout), 86400)), '--', *map(str, argv)]
    env = os.environ.copy(); env['NEFLOW_ROOT'] = str(root)
    env['PYTHONPATH'] = str(CORE_ROOT); env['PYTHONDONTWRITEBYTECODE'] = '1'
    env['PYTHONFAULTHANDLER'] = '1'
    proc = subprocess.run(command, capture_output=True, timeout=int(timeout)+40, env=env)
    text = proc.stdout.decode('utf-8', 'replace')
    records = [json.loads(l.split('=', 1)[1]) for l in text.splitlines() if l.startswith('CUTC_AUDIT_JSON=')]
    if len(records) != 1:
        raise NeedsReview('Audited response missing or ambiguous; reconcile before rerunning ' + task)
    receipt = records[0]
    if receipt.get('timeout'): raise NeedsReview('Native timeout; evidence preserved for ' + task)
    return receipt

def run_control(project, tag, argv, timeout=60):
    cfg = load_config(project)
    # Queries get unique audit tasks; submissions use a stable unique engine token.
    stable = bool(argv and Path(argv[0]).name == 'sbatch')
    suffix = hashlib.sha256(tag.encode()).hexdigest()[:24] if stable else uuid.uuid4().hex[:24]
    task = cfg['audit_task'][:65] + '_ctl_' + suffix
    receipt = _audited(project, task, argv, Path(project), timeout)
    result = dict(receipt)
    for key in ('stdout', 'stderr'):
        path = Path(receipt[key + '_path'])
        path.resolve().relative_to(active_root())
        result[key] = path.read_text(encoding='utf-8', errors='replace')
    return result

def run_native(project, stage, tag, argv, cwd, *, stdin_path=None, stdin_bytes=None,
               stdout_path=None, timeout=600, allow_nonzero_exit=False):
    cfg = load_config(project); cwd = project_path(project, cwd)
    if stdin_path is not None and stdin_bytes is not None: raise WorkflowError('Ambiguous native stdin')
    label = re.sub('[^A-Za-z0-9_-]', '_', stage + '_' + tag)
    identity = hashlib.sha256((str(cwd) + '\0' + label).encode()).hexdigest()[:24]
    folder = project_path(project, 'audit/native/' + identity)
    result_path = folder / 'result.json'
    request_path = folder / 'request.json'
    if _REUSABLE_NATIVE_ONLY.get() and not result_path.is_file():
        raise NeedsReview('Retained native result disappeared; reparse cannot launch a calculation')
    if (result_path.exists() or (folder/'started.json').exists()) and not request_path.is_file():
        raise NeedsReview('Retained native attempt is missing its request')
    folder.mkdir(parents=True, exist_ok=True)
    stdout = project_path(project, stdout_path or cwd / (tag + '.stdout'))
    stderr = stdout.with_name('gaussian.stderr' if stdout.name == 'gaussian.log' else stdout.name + '.stderr')
    if stdin_bytes is not None:
        path = folder / 'stdin.bin'
        if path.exists() and path.read_bytes() != stdin_bytes: raise NeedsReview('Native stdin changed')
        if not path.exists() and request_path.exists():
            raise NeedsReview('Retained native request is missing its input')
        if not path.exists(): path.write_bytes(stdin_bytes)
        stdin_path = path
    stdin = project_path(project, stdin_path) if stdin_path is not None else None
    request = {'schema_version':1,'project':str(Path(project).resolve()),'cwd':str(cwd),
               'argv':list(map(str,argv)),'stdin':str(stdin) if stdin else None,
               'stdin_sha256':sha256(stdin) if stdin else None,
               'stdout':str(stdout),'stderr':str(stderr),'timeout':int(timeout),
               'result':str(folder/'result.json'),'audit_task':cfg['audit_task'][:65]+'_native_'+identity}
    if request_path.exists() and _native_evidence_json(request_path) != request: raise NeedsReview('Native execution request changed')
    if not request_path.exists(): atomic_json(request_path, request)
    with locked(project, 'native_' + identity):
        def phase(name):
            # Diagnostic only: never treated as completion or permission to retry.
            atomic_json(folder/'worker_phase.json', {'phase':name, 'time':datetime.now(timezone.utc).isoformat(),
                        'request_sha256':sha256(request_path), 'pid':os.getpid(),
                        'host':socket.gethostname(), 'python_version':sys.version.split()[0],
                        'slurm_job_id':os.environ.get('SLURM_JOB_ID')})
        native = [str(Path(cfg['workspace_root'])/'envs/analysis/bin/python'), '-B', '-m',
                  'neflow.native', '--request', str(request_path)]
        if not result_path.exists():
            if _REUSABLE_NATIVE_ONLY.get():
                raise NeedsReview('Retained native result disappeared; reparse cannot launch a calculation')
            # A START without a completion is never rerun automatically.
            if (folder/'started.json').exists(): raise NeedsReview('Incomplete native attempt retained; explicit repair required')
            phase('BEFORE_AUDITED_NATIVE_CALL')
            audit = _audited(project, request['audit_task'], native, cwd, timeout)
            phase('AUDIT_RETURNED_BEFORE_RECEIPT_COPY')
            atomic_json(folder/'audit_receipt.json', audit)
            phase('AUDIT_RECEIPT_SAVED')
            if not result_path.exists(): raise NeedsReview('Native result receipt absent; logs retained')
        audit_path=folder/'audit_receipt.json'
        if not audit_path.is_file():
            from . import audit_reconcile
            try:
                audit_reconcile.restore(project, request_path, native_lock_held=True)
                phase('ORIGINAL_AUDIT_RECEIPT_RESTORED')
            except (NeedsReview, OSError, ValueError, KeyError) as exc:
                raise NeedsReview('Native output has no confirmed audit receipt; original audit reconciliation failed: '+str(exc)) from exc
        audit = _native_evidence_json(audit_path)
        result = _native_evidence_json(result_path)
        exit_code = result.get('exit_code')
        allowed_failure = allow_nonzero_exit and type(exit_code) is int and exit_code not in (0, 127)
        if (type(audit.get('exit_code')) is not int or audit['exit_code'] not in ((0, 1) if allowed_failure else (0,))
                or audit.get('timeout') is not False or audit.get('error')
                or audit.get('task_id')!=request['audit_task'] or audit.get('command_argv')!=native):
            raise NeedsReview('Native audit receipt does not confirm this request')
        if result.get('request_sha256') != sha256(request_path): raise NeedsReview('Native request checksum mismatch')
        if any(result.get(k) != v for k,v in {'argv':request['argv'], 'stdout':str(stdout), 'stderr':str(stderr),
                'input_sha256':request['stdin_sha256'], 'audit_task':request['audit_task']}.items()):
            raise NeedsReview('Native result identity differs from the retained request')
        hashes = result.get('output_sha256')
        if not isinstance(hashes, dict) or set(hashes) != {str(stdout), str(stderr)}:
            raise NeedsReview('Incomplete native output manifest')
        if stdin and (not stdin.is_file() or sha256(stdin)!=request['stdin_sha256']):
            raise NeedsReview('Native stdin was modified')
        for path, digest in hashes.items():
            output = project_path(project, path)
            if not output.is_file() or sha256(output) != digest:
                raise NeedsReview('Native output missing or changed: ' + path)
        if (type(exit_code) is not int or (exit_code != 0 and not allowed_failure)
                or result.get('timeout') is not False or result.get('failure')):
            raise NeedsReview('Native program failed; see ' + str(result_path))
        phase('NATIVE_RESULT_VALIDATED_BEFORE_SCIENTIFIC_PARSE')
        return result


def _native_evidence_json(path):
    try:
        value = read_json(path)
    except (OSError, ValueError) as exc:
        raise NeedsReview('Cannot read native evidence: ' + str(path)) from exc
    if not isinstance(value, dict):
        raise NeedsReview('Invalid native evidence: ' + str(path))
    return value
