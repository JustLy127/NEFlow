"""Recover a missing receipt copy from its original, immutable audit events.

Inspection is read-only. Restoration never executes a native program and never
manufactures a successful event. Caller orchestration proves scheduler terminal
state; the native lock protects the exact request during publication.
"""
from __future__ import annotations
from pathlib import Path
from contextlib import nullcontext
import hashlib
import json
import os
import re
from . import common


def _require(condition, message):
    if not condition:
        raise common.NeedsReview('Original audit reconciliation: ' + message)


def _json(data):
    def pairs(values):
        out = {}
        for key, value in values:
            _require(key not in out, 'duplicate JSON key: ' + key)
            out[key] = value
        return out
    try:
        return json.loads(data, object_pairs_hook=pairs)
    except (ValueError, UnicodeError) as exc:
        raise common.NeedsReview('Original audit reconciliation: malformed JSON') from exc


def _scoped(root, path):
    path = Path(path)
    _require(path.is_absolute() and '..' not in path.parts, 'nonabsolute or traversing evidence path')
    _require(path.is_relative_to(root), 'evidence path outside installation')
    for part in (path, *path.parents):
        _require(not part.is_symlink(), 'symlink evidence refused')
        if part == root:
            break
    _require(path.is_file(), 'missing evidence: ' + str(path))
    return path


def _events(root, path):
    path = _scoped(root, path)
    data = path.read_bytes()
    lines = data.splitlines(keepends=True)
    _require(all(line.endswith(b'\n') for line in lines), 'incomplete audit stream')
    rows = [_json(line) for line in lines]
    _require(all(isinstance(row, dict) for row in rows), 'invalid audit event')
    return rows, {'path': str(path), 'bytes': len(data),
                  'sha256': hashlib.sha256(data).hexdigest()}


def inspect(project, request_path):
    """Return verified original END and evidence; do not write or query Slurm."""
    project = Path(project).resolve()
    cfg = common.load_config(project)
    root = common.require_workspace(cfg).resolve()
    request_path = common.project_path(project, request_path)
    _require(request_path.name == 'request.json' and request_path.parent.parent == project/'audit/native'
             and re.fullmatch('[a-f0-9]{24}', request_path.parent.name), 'unexpected native request location')
    bindings = {}
    def bind(path, expected=None):
        path = _scoped(root, path)
        _require(expected is None or (isinstance(expected, str) and re.fullmatch('[a-f0-9]{64}', expected)),
                 'invalid evidence checksum: ' + str(path))
        digest = common.sha256(path)
        _require(expected is None or digest == expected, 'evidence checksum changed: ' + str(path))
        bindings[str(path)] = digest
        return path
    bind(project/'config.json')
    bind(project/'audit/frozen_inputs.json')
    req = _json(bind(request_path).read_bytes())
    folder = request_path.parent
    cwd = common.project_path(project, req.get('cwd', ''))
    expected_task = cfg['audit_task'][:65] + '_native_' + folder.name
    _require(req.get('schema_version') == 1 and req.get('project') == str(project)
             and req.get('audit_task') == expected_task and req.get('result') == str(folder/'result.json'),
             'native request identity differs')
    _require(type(req.get('timeout')) is int and req['timeout'] >= 1
             and isinstance(req.get('argv'), list) and req['argv']
             and all(isinstance(a, str) for a in req['argv']), 'invalid native command or timeout')
    if req.get('stdin'):
        bind(common.project_path(project, req['stdin']), req.get('stdin_sha256'))
        _require(isinstance(req.get('stdin_sha256'), str), 'missing native input checksum')
    else:
        _require(req.get('stdin_sha256') is None, 'unexpected input checksum without input')
    started = _json(bind(folder/'started.json').read_bytes())
    _require(started == {'request_sha256': bindings[str(request_path)], 'argv': req['argv']},
             'native START binding differs')
    result = _json(bind(folder/'result.json').read_bytes())
    _require(type(result.get('exit_code')) is int and result['exit_code'] == 0
             and result.get('timeout') is False and not result.get('failure'), 'native result was not successful')
    for key, value in {'request_sha256': bindings[str(request_path)], 'argv': req['argv'],
                       'audit_task': expected_task, 'stdout': req.get('stdout'), 'stderr': req.get('stderr'),
                       'input_sha256': req.get('stdin_sha256')}.items():
        _require(result.get(key) == value, 'native result binding differs: ' + key)
    _require(isinstance(result.get('output_sha256'), dict)
             and req['stdout'] != req['stderr']
             and set(result['output_sha256']) == {req['stdout'], req['stderr']}, 'incomplete output manifest')
    for path, digest in result['output_sha256'].items():
        _require(isinstance(digest, str) and re.fullmatch('[a-f0-9]{64}', digest), 'missing native output checksum')
        bind(common.project_path(project, path), digest)
    command = [str(root/'envs/analysis/bin/python'), '-B', '-m', 'neflow.native', '--request', str(request_path)]
    local, local_snapshot = _events(root, root/'tasks'/expected_task/'commands.jsonl')
    _require(len(local) == 2 and [v.get('phase') for v in local] == ['START', 'END'],
             'missing or ambiguous original native attempt')
    start, end = local
    event_id = end.get('event_id')
    _require(isinstance(event_id, str) and re.fullmatch('[a-f0-9]{32}', event_id)
             and start.get('event_id') == event_id, 'original event identity differs')
    for event in local:
        _require(event.get('task_id') == expected_task and event.get('workspace_root') == str(root)
                 and event.get('cwd') == str(cwd) and event.get('command_argv') == command
                 and event.get('interactive_terminal') is False, 'original invocation binding differs')
    _require(start.get('timeout_seconds') == min(req['timeout'], 86400), 'audit timeout binding differs')
    _require(all(start.get(k) == end.get(k) for k in ('host', 'time_zone', 'invocation_argv')),
             'audit START/END invocation differs')
    _require(type(end.get('exit_code')) is int and end['exit_code'] == 0 and end.get('timeout') is False
             and not end.get('error') and end.get('stderr_merged_into_stdout') is False,
             'original audit END did not confirm success')
    global_events, global_snapshot = _events(root, root/'audit/commands.jsonl')
    matched = [v for v in global_events if v.get('event_id') == event_id or v.get('task_id') == expected_task]
    _require(matched == local, 'global and task original audits disagree or repeat')
    for label in ('stdout', 'stderr'):
        path = root/'tasks'/expected_task/'logs'/(event_id+'.'+label)
        _require(end.get(label+'_path') == str(path) and isinstance(end.get(label+'_sha256'), str),
                 'original audit stream path/checksum differs')
        bind(path, end[label+'_sha256'])
        _require(type(end.get(label+'_bytes')) is int and path.stat().st_size == end[label+'_bytes'],
                 'original audit stream size differs')
    target = folder/'audit_receipt.json'
    if target.exists():
        _require(_json(bind(target).read_bytes()) == end, 'existing receipt conflicts with original END')
    return {'receipt': end, 'bindings': bindings, 'request': str(request_path),
            'receipt_missing': not target.exists(), 'target': str(target),
            'source_audits': [local_snapshot, global_snapshot],
            'method': 'verified_original_audit_END', 'schema_version': 1}


def restore(project, request_path, *, native_lock_held=False):
    """Restore the exact original event after rechecking its evidence under lock."""
    request_path = common.project_path(project, request_path)
    lock = nullcontext() if native_lock_held else common.locked(project, 'native_'+request_path.parent.name)
    with lock:
        proof = inspect(project, request_path)
        target = Path(proof['target'])
        if target.exists():
            return proof['receipt']
        for path, digest in proof['bindings'].items():
            _require(common.sha256(path) == digest, 'evidence changed before restoration')
        for snapshot in proof['source_audits']:
            with Path(snapshot['path']).open('rb') as stream:
                prefix = stream.read(snapshot['bytes'])
            _require(len(prefix) == snapshot['bytes'] and hashlib.sha256(prefix).hexdigest() == snapshot['sha256'],
                     'original audit prefix changed before restoration')
        # Provenance is durable before the copy; interruption is idempotent and
        # no successful calculation or QC is inferred from this record alone.
        provenance = dict(proof, status='VERIFIED_ORIGINAL_END_FOR_RECEIPT_RESTORATION')
        provenance_path = target.with_name('receipt_reconciliation.json')
        if provenance_path.exists():
            old = _json(_scoped(common.require_workspace(common.load_config(project)).resolve(), provenance_path).read_bytes())
            _require(all(old.get(key) == provenance[key] for key in ('receipt', 'bindings', 'request', 'method', 'status')),
                     'earlier reconciliation evidence conflicts; original preserved')
        else:
            common.atomic_json(provenance_path, provenance)
        common.atomic_json(target, proof['receipt'])
        if os.name == 'posix':
            descriptor = os.open(str(target.parent), os.O_RDONLY)
            try:
                os.fsync(descriptor)
            finally:
                os.close(descriptor)
        return proof['receipt']
