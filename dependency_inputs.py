"""Discover the supported offline Linux distributions in a user's dependencies directory."""
from __future__ import annotations

from contextlib import ExitStack, contextmanager
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import shutil
import stat
import subprocess
import tarfile
import tempfile
import zipfile


class DependencyInputError(RuntimeError):
    pass


PROGRAMS = {
    'xtb': 'xtb/bin/xtb', 'molclus': 'molclus/molclus', 'isostat': 'molclus/isostat',
    'gentor': 'molclus/gentor/gentor',
    'Multiwfn': 'multiwfn/Multiwfn_noGUI',
}
PARAMETERS = ('param_gfn0-xtb.txt', 'param_gfn2-xtb.txt')
EXTRA_PARAMETERS = ('.param_gfnff.xtb', 'param_gfn1-xtb.txt', 'param_gfn1-si-xtb.txt',
                    'param_ipea-xtb.txt')
NAMES = set(PROGRAMS) | {'Multiwfn_noGUI', 'settings.ini', *PARAMETERS, *EXTRA_PARAMETERS}
ARCHIVES = ('.tar', '.tar.gz', '.tgz', '.tar.xz', '.txz', '.tar.bz2', '.zip', '.7z', '.rar')
SKIP_DIRS = {'example', 'examples', 'sample', 'samples', 'test', 'tests', 'demo', 'demos',
             '__macosx', 'windows', 'win64', 'macos', 'darwin'}
CACHE = '.neflow-native'
MAX_FILE = 512 * 1024 * 1024


def interesting(name):
    # Archive names are used solely for selection. All destinations are constants below.
    p = PurePosixPath(name)
    return (p.name in NAMES and not p.is_absolute() and '..' not in p.parts
            and not any(ord(c) < 32 or c in '\\:*?[]' for c in name)
            and not any(part.startswith('.') or part.lower() in SKIP_DIRS for part in p.parts[:-1]))


@contextmanager
def seven_stream(tool, archive, name):
    command = [tool, 'x', '-so', '-bd', '-ssc', '-y', '--', str(archive), name]
    proc = subprocess.Popen(command, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                            stderr=subprocess.DEVNULL)
    try:
        with proc.stdout as output:
            yield output
        if proc.wait() != 0:
            raise DependencyInputError(f'Could not read {name} in {archive.name}. Unpack it locally instead.')
    finally:
        if proc.poll() is None:
            proc.kill()
            proc.wait()


def seven_entries(archive):
    tool = shutil.which('7zz') or shutil.which('7z')
    if not tool:
        raise DependencyInputError(f'{archive.name} requires 7zz or 7z. Unpack it locally, place '
                                   'the extracted program directory here, and move the archive out.')
    run = subprocess.run([tool, 'l', '-slt', '--', str(archive)],
                         stdin=subprocess.DEVNULL, capture_output=True, timeout=120)
    if run.returncode:
        raise DependencyInputError(f'Cannot list {archive.name}. Unpack it with the upstream archive tool.')
    for block in run.stdout.decode('utf-8', 'replace').replace('\r\n', '\n').split('\n\n'):
        fields = dict(line.split(' = ', 1) for line in block.splitlines() if ' = ' in line)
        name = fields.get('Path', '')
        normalized = name.replace('\\', '/')
        attributes = fields.get('Attributes', '').split()
        if (interesting(normalized) and not name.startswith(('-', '@')) and '\ufffd' not in name
                and fields.get('Folder') != '+' and fields.get('Size', '').isdigit()
                and not fields.get('Symbolic Link') and not fields.get('Hard Link')
                and not any(a.startswith(('l', 'd', 'D')) for a in attributes)):
            yield normalized, int(fields['Size']), lambda n=name: seven_stream(tool, archive, n)


def archive_entries(path, stack):
    suffix = path.suffix.lower()
    if suffix in ('.7z', '.rar'):
        yield from seven_entries(path)
    elif suffix == '.zip':
        z = stack.enter_context(zipfile.ZipFile(path))
        for item in z.infolist():
            kind = stat.S_IFMT(item.external_attr >> 16)
            if interesting(item.filename) and not item.is_dir() and kind in (0, stat.S_IFREG):
                yield item.filename, item.file_size, lambda i=item: z.open(i)
    else:
        t = stack.enter_context(tarfile.open(path, 'r:*'))
        for item in t:
            if item.isfile() and interesting(item.name):
                yield item.name, item.size, lambda i=item: t.extractfile(i)


def entries(root, stack):
    for folder, dirs, names in os.walk(root):
        parent = Path(folder)
        dirs[:] = sorted(d for d in dirs if not d.startswith('.') and d.lower() not in SKIP_DIRS
                         and not (parent / d).is_symlink())
        for name in sorted(names):
            path = parent / name
            if path.is_symlink() or not path.is_file():
                continue
            relative = path.relative_to(root).as_posix()
            if parent == root and name.lower().endswith(ARCHIVES):
                for inner, size, reader in archive_entries(path, stack):
                    yield path, PurePosixPath(inner), size, reader
            elif interesting(relative):
                yield root, PurePosixPath(relative), path.stat().st_size, lambda p=path: p.open('rb')


def select_files(root, candidates):
    selected = {}
    missing = []

    def choose(dest, matches, label, required=True):
        if len(matches) > 1:
            names = ', '.join(f'{source.name}/{name}' for source, name, _, _ in matches[:4])
            raise DependencyInputError(f'Multiple candidates for {label}: {names}. Keep one distribution '
                                       'per program (its archive or its extracted directory).')
        if matches:
            selected[dest] = matches[0]
            return matches[0]
        if required:
            missing.append(label)

    for key, dest in PROGRAMS.items():
        names = {'Multiwfn_noGUI', 'Multiwfn'} if key == 'Multiwfn' else {key}
        choose(dest, [row for row in candidates if row[1].name in names], key)
    multi = selected.get(PROGRAMS['Multiwfn'])
    if multi:
        choose('multiwfn/settings.ini', [row for row in candidates if row[:2] ==
               (multi[0], multi[1].with_name('settings.ini'))], 'settings.ini beside Multiwfn')
    first = choose('xtb/share/xtb/' + PARAMETERS[0],
                   [row for row in candidates if row[1].name == PARAMETERS[0]], PARAMETERS[0])
    if first:
        for filename in (*PARAMETERS[1:], *EXTRA_PARAMETERS):
            choose('xtb/share/xtb/' + filename, [row for row in candidates if row[:2] ==
                   (first[0], first[1].with_name(filename))], filename, filename in PARAMETERS)
    if missing:
        raise DependencyInputError(f'Missing in {root}: ' + ', '.join(missing) +
                                   '. See dependencies/README.md for the reference Linux downloads and layout.')
    return selected


def file_hash(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def copy_member(item, output, executable):
    source, member, size, reader = item
    if not 0 < size <= MAX_FILE:
        raise DependencyInputError(f'Invalid file size for {source.name}/{member}')
    h = hashlib.sha256()
    written = 0
    output.parent.mkdir(parents=True, exist_ok=True)
    with reader() as src, output.open('xb') as dst:
        while block := src.read(1024 * 1024):
            written += len(block)
            if written > size:
                raise DependencyInputError(f'Unexpected extra bytes in {source.name}/{member}')
            h.update(block)
            dst.write(block)
    if written != size:
        raise DependencyInputError(f'Incomplete file in {source.name}/{member}')
    output.chmod(0o755 if executable else 0o644)
    return h.hexdigest()


def existing_cache(target, checksums):
    if target.is_symlink() or not target.is_dir():
        return False
    files = set()
    for path in target.rglob('*'):
        if path.is_symlink():
            return False
        if path.is_file():
            name = path.relative_to(target).as_posix()
            if name not in checksums or file_hash(path) != checksums[name]:
                return False
            if name in PROGRAMS.values() and not os.access(path, os.X_OK):
                return False
            files.add(name)
        elif not path.is_dir():
            return False
    return files == checksums.keys()


def resolve_inputs(input_dir):
    """Return installed native path settings. Cache paths must be visible on compute nodes."""
    root = Path(input_dir).expanduser().resolve()
    if not root.is_dir():
        raise DependencyInputError(f'Dependency directory not found: {root}. See dependencies/README.md.')
    cache = root / CACHE
    if cache.is_symlink():
        raise DependencyInputError('Dependency cache must be a local directory: ' + str(cache))
    try:
        with ExitStack() as stack:
            candidates = list(entries(root, stack))
            files = select_files(root, candidates)
            cache.mkdir(mode=0o700, exist_ok=True)
            with tempfile.TemporaryDirectory(dir=cache) as tmp:
                staged = Path(tmp) / 'ready'
                # Preserve archive order to avoid repeated decompression for tar.xz.
                selected = {id(item): dest for dest, item in files.items()}
                hashes = {}
                for row in candidates:
                    dest = selected.get(id(row))
                    if dest:
                        hashes[dest] = copy_member(row, staged / dest, dest in PROGRAMS.values())
                key = hashlib.sha256(json.dumps(hashes, sort_keys=True).encode('ascii')).hexdigest()
                target = cache / key
                # Never replace a cached tree. Concurrent installers may publish identical bytes.
                if not target.exists() and not target.is_symlink():
                    try:
                        staged.rename(target)
                    except OSError:
                        if not target.exists():
                            raise
                if staged.exists() and not existing_cache(target, hashes):
                    raise DependencyInputError('Cached dependency files were changed: ' + str(target) +
                                               '. Use a fresh dependencies directory.')
    except (OSError, tarfile.TarError, zipfile.BadZipFile, EOFError, UnicodeError,
            subprocess.SubprocessError) as exc:
        raise DependencyInputError(f'Unable to read dependencies in {root}: {exc}') from exc
    result = {key: str(target / dest) for key, dest in PROGRAMS.items()}
    result.update(xtb_parameters=str(target / 'xtb/share/xtb'), xtb_library_dir=None,
                  multiwfn_settings=str(target / 'multiwfn/settings.ini'))
    return result
