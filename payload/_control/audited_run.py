#!/usr/bin/env python3
"""Self-contained, relocated NEFlow command audit and submission receipts.

Audit files and command working directories stay under the directory containing
``_control``. Commands are argv arrays, not shell expressions. The runner never records the
process environment or stdin. Full native output stays in per-event files;
stdout contains one CUTC_AUDIT_JSON END record and a bounded readable preview.
"""
from __future__ import annotations

import argparse
import base64
from contextlib import contextmanager
from datetime import datetime, timedelta, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import signal
import socket
import subprocess
import sys
import time
import uuid

ROOT = Path(__file__).resolve().parents[1]
MAX_PREVIEW = 16000


def now():
    return datetime.now(timezone(timedelta(hours=8))).isoformat()


def scoped(path):
    """Resolve workspace paths and reject symlinks even when links stay inside."""
    root = ROOT.absolute()
    path = Path(path).absolute()
    try:
        path.resolve().relative_to(root.resolve())
        path.relative_to(root)
    except ValueError:
        raise ValueError('Path is outside the active NEFlow workspace: ' + str(path))
    for part in [path, *path.parents]:
        if part.is_symlink():
            raise ValueError('Symlink audit path refused: ' + str(part))
        if part == root:
            break
    return path.resolve()


@contextmanager
def locked(path):
    path = scoped(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('a+b') as stream:
        if os.name == 'nt':
            import msvcrt
            stream.seek(0); stream.write(b'0'); stream.flush(); stream.seek(0)
            msvcrt.locking(stream.fileno(), msvcrt.LK_LOCK, 1)
        else:
            import fcntl
            fcntl.flock(stream.fileno(), fcntl.LOCK_EX)
        try:
            yield
        finally:
            if os.name == 'nt':
                stream.seek(0); msvcrt.locking(stream.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                fcntl.flock(stream.fileno(), fcntl.LOCK_UN)


def fsync_directory(path):
    if os.name != 'posix':
        return
    fd = os.open(str(path), os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def atomic_json(path, value, exclusive=False):
    path = scoped(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if exclusive and path.exists():
        raise FileExistsError(str(path))
    temporary = path.with_name('.' + path.name + '.' + uuid.uuid4().hex)
    with temporary.open('x', encoding='utf-8', newline='\n') as out:
        json.dump(value, out, ensure_ascii=False, allow_nan=False, indent=2)
        out.write('\n'); out.flush(); os.fsync(out.fileno())
    os.replace(temporary, path)
    fsync_directory(path.parent)


def append(path, value):
    path = scoped(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with locked(path.with_name(path.name + '.lock')):
        with path.open('a', encoding='utf-8', newline='\n') as out:
            out.write(json.dumps(value, ensure_ascii=False, allow_nan=False) + '\n')
            out.flush(); os.fsync(out.fileno())


def file_hash(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def workspace_check():
    configured = os.environ.get('NEFLOW_ROOT')
    if configured and Path(configured).resolve() != ROOT.resolve():
        raise ValueError('NEFLOW_ROOT does not match this installed audit runner')
    path = scoped(ROOT / 'workspace.json')
    if path.is_file():
        data = json.loads(path.read_text(encoding='utf-8-sig'))
        if Path(data['workspace_root']).resolve() != ROOT.resolve():
            raise ValueError('Workspace registry belongs to another installation')


def terminate_group(proc):
    """Bounded termination also removes descendants after a wrapper exits."""
    if os.name == 'posix':
        try:
            os.killpg(proc.pid, signal.SIGTERM)
        except ProcessLookupError:
            pass
    else:
        proc.terminate()
    try:
        proc.wait(timeout=8)
    except subprocess.TimeoutExpired:
        pass
    if os.name == 'posix':
        try:
            os.killpg(proc.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
    elif proc.poll() is None:
        proc.kill()
    return proc.wait(timeout=8)


def preview(path, stream):
    # Suppress a child's apparent audit marker in the preview only. The complete
    # log file remains byte-for-byte native output and has its own checksum.
    with path.open(encoding='utf-8', errors='replace') as source:
        text = source.read(MAX_PREVIEW)
    text = re.sub(r'(?m)^CUTC_AUDIT_JSON=', 'CUTC_CHILD_AUDIT_JSON=', text)
    if text:
        print(text, file=stream, end='' if text.endswith('\n') else '\n')


def interactive_command(command, cwd, output, error, timeout):
    """Live POSIX terminal with a bounded child session and output transcript.

    Input is forwarded to the child terminal, never independently logged.
    Terminal echo, if enabled by the child, is naturally part of its output.
    The PTY combines stdout/stderr; its transcript is stored as stdout.
    """
    if os.name != 'posix' or not sys.stdin.isatty() or not sys.stdout.isatty():
        raise ValueError('Interactive mode requires a Linux terminal; use explicit CLI arguments for batch work')
    import errno
    import fcntl
    import pty
    import select
    import termios
    import tty
    master, slave = pty.openpty()
    terminal = sys.stdin.fileno()
    old = termios.tcgetattr(terminal)
    proc = None
    timed_out = False
    def child_terminal():
        os.setsid()
        fcntl.ioctl(0, termios.TIOCSCTTY, 0)
    try:
        size = fcntl.ioctl(terminal, termios.TIOCGWINSZ, b'\0' * 8)
        fcntl.ioctl(slave, termios.TIOCSWINSZ, size)
        with output.open('xb') as transcript, error.open('xb') as errors:
            proc = subprocess.Popen(command, cwd=cwd, stdin=slave, stdout=slave,
                                    stderr=slave, preexec_fn=child_terminal)
            os.close(slave); slave = None
            tty.setraw(terminal)
            deadline = time.monotonic() + timeout
            open_output = True
            while open_output:
                if time.monotonic() >= deadline and proc.poll() is None:
                    timed_out = True
                    terminate_group(proc)
                ready, _, _ = select.select([master, terminal] if proc.poll() is None else [master], [], [], .1)
                if terminal in ready:
                    data = os.read(terminal, 4096)
                    if data:
                        os.write(master, data)
                if master in ready:
                    try:
                        data = os.read(master, 65536)
                    except OSError as exc:
                        if exc.errno != errno.EIO:
                            raise
                        data = b''
                    if not data:
                        open_output = False
                    else:
                        transcript.write(data); transcript.flush()
                        sys.stdout.buffer.write(data); sys.stdout.buffer.flush()
                elif proc.poll() is not None:
                    # Some programs retain the slave in a descendant. Do not
                    # wait for it indefinitely after the owned command exits.
                    open_output = False
            code = proc.wait(timeout=8)
            transcript.flush(); errors.flush()
            os.fsync(transcript.fileno()); os.fsync(errors.fileno())
        return code, timed_out
    finally:
        termios.tcsetattr(terminal, termios.TCSADRAIN, old)
        os.close(master)
        if slave is not None:
            os.close(slave)
        if proc is not None and proc.poll() is None:
            terminate_group(proc)


def run(args):
    if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]{0,100}', args.task):
        raise ValueError('Invalid audit task identifier')
    if not 1 <= args.timeout <= 86400:
        raise ValueError('Timeout must be 1..86400 seconds')
    workspace_check()
    task = scoped(ROOT / 'tasks' / args.task)
    task.mkdir(parents=True, exist_ok=True)
    logs = scoped(task / 'logs'); logs.mkdir(exist_ok=True)
    scoped(ROOT / 'audit').mkdir(exist_ok=True)
    cwd = scoped(Path(args.cwd) if args.cwd else task)
    if not cwd.is_dir():
        raise ValueError('Command working directory does not exist: ' + str(cwd))
    event_id = uuid.uuid4().hex
    base = {'event_id': event_id, 'task_id': args.task,
            'host': socket.gethostname(), 'time_zone': 'Asia/Shanghai',
            'workspace_root': str(ROOT), 'cwd': str(cwd),
            'invocation_argv': list(sys.argv)}

    def record(value):
        item = dict(base, time=now(), **value)
        append(ROOT / 'audit/commands.jsonl', item)
        append(task / 'commands.jsonl', item)
        return item

    command = args.command[1:] if args.command and args.command[0] == '--' else args.command
    if args.note_b64 is not None:
        if command:
            raise ValueError('A receipt cannot execute a command')
        if len(args.note_b64) > 350000:
            raise ValueError('Receipt payload is too large')
        payload = json.loads(base64.b64decode(args.note_b64, validate=True).decode('utf-8'))
        value = record({'phase': 'RECEIPT', 'payload': payload, 'exit_code': 0})
        print('CUTC_AUDIT_JSON=' + json.dumps(value, ensure_ascii=False))
        return 0
    if not command:
        raise ValueError('A command is required')
    is_submission = Path(command[0]).name == 'sbatch' and '--test-only' not in command
    interactive = bool(getattr(args, 'interactive', False))
    if interactive and is_submission:
        raise ValueError('Slurm submission cannot use interactive audit mode')
    # This lock covers intent creation, command execution and the durable
    # submission receipt. A second process cannot pass the first intent.
    lock_name = task / ('submission.lock' if is_submission else 'command_' + event_id + '.lock')
    with locked(lock_name):
        record({'phase': 'START', 'command_argv': command, 'timeout_seconds': args.timeout,
                'interactive_terminal': interactive})
        receipt = scoped(task / 'submission_state.json')
        output = scoped(logs / (event_id + '.stdout'))
        error = scoped(logs / (event_id + '.stderr'))

        def blocked(message, **extra):
            # Control adapters can inspect every normal END through the same
            # complete-output interface, including a rejected duplicate attempt.
            with output.open('xb') as out, error.open('xb') as err:
                err.write((message + '\n').encode('utf-8'))
                out.flush(); err.flush(); os.fsync(out.fileno()); os.fsync(err.fileno())
            value = record({'phase': 'END', 'command_argv': command, 'exit_code': 2,
                            'timeout': False, 'error': message,
                            'stdout_path': str(output), 'stderr_path': str(error),
                            'stdout_sha256': file_hash(output), 'stderr_sha256': file_hash(error),
                            'stdout_bytes': output.stat().st_size, 'stderr_bytes': error.stat().st_size,
                            **extra})
            print('CUTC_AUDIT_JSON=' + json.dumps(value, ensure_ascii=False), flush=True)
            preview(error, sys.stderr)
            return 2

        if is_submission and receipt.exists():
            previous = json.loads(receipt.read_text(encoding='utf-8-sig'))
            return blocked('Submission already recorded; reconcile before retrying',
                           blocked_by_previous_submission=True, submission=previous)
        if is_submission and '--parsable' not in command:
            return blocked('sbatch --parsable is required; command not executed')
        if is_submission:
            atomic_json(receipt, {'state': 'SUBMITTING', 'time': now(), 'argv': command}, exclusive=True)
        started = time.monotonic(); code = None; timed_out = False; failure = None
        try:
            if interactive:
                code, timed_out = interactive_command(command, cwd, output, error, args.timeout)
            else:
                with output.open('xb') as stdout, error.open('xb') as stderr:
                    proc = subprocess.Popen(command, cwd=cwd, stdout=stdout, stderr=stderr,
                                            start_new_session=(os.name == 'posix'))
                    try:
                        code = proc.wait(timeout=args.timeout)
                    except subprocess.TimeoutExpired:
                        timed_out = True
                        code = terminate_group(proc)
                    stdout.flush(); stderr.flush()
                    os.fsync(stdout.fileno()); os.fsync(stderr.fileno())
        except Exception as exc:
            failure = type(exc).__name__ + ': ' + str(exc)
            if isinstance(exc, FileNotFoundError):
                code = 127
        result = {'phase': 'END', 'command_argv': command, 'exit_code': code,
                  'timeout': timed_out, 'elapsed_seconds': time.monotonic() - started,
                  'stdout_path': str(output), 'stderr_path': str(error),
                  'interactive_terminal': interactive, 'stderr_merged_into_stdout': interactive}
        for label, path in [('stdout', output), ('stderr', error)]:
            if path.exists():
                result[label + '_sha256'] = file_hash(path)
                result[label + '_bytes'] = path.stat().st_size
        if failure:
            result['error'] = failure
        if is_submission:
            text = output.read_text(encoding='utf-8', errors='replace') if output.exists() else ''
            err = error.read_text(encoding='utf-8', errors='replace') if error.exists() else ''
            identifiers = re.findall(r'^\s*(\d+)(?:;[^\s]+)?\s*$', text, re.M)
            confirmed = code == 0 and not timed_out and not failure and len(identifiers) == 1
            state = {'state': 'SUBMITTED' if confirmed else 'NEEDS_RECONCILIATION',
                     'job_id': identifiers[0] if confirmed else None, 'time': now(),
                     'argv': command, 'exit_code': code, 'timeout': timed_out,
                     'stdout': text, 'stderr': err}
            atomic_json(receipt, state)
            result['submission'] = state
        value = record(result)
        if interactive:
            print('\nAudit log saved to ' + str(task / 'commands.jsonl'), flush=True)
        else:
            print('CUTC_AUDIT_JSON=' + json.dumps(value, ensure_ascii=False), flush=True)
        if not interactive:
            if output.exists(): preview(output, sys.stdout)
            if error.exists(): preview(error, sys.stderr)
        return 0 if code == 0 and not timed_out and not failure else 1


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--task', required=True)
    parser.add_argument('--cwd')
    parser.add_argument('--timeout', type=int, default=300)
    parser.add_argument('--note-b64')
    parser.add_argument('--interactive', action='store_true')
    parser.add_argument('command', nargs=argparse.REMAINDER)
    return run(parser.parse_args(argv))


if __name__ == '__main__':
    try:
        raise SystemExit(main())
    except (ValueError, OSError) as exc:
        print(type(exc).__name__ + ': ' + str(exc), file=sys.stderr)
        raise SystemExit(2)
