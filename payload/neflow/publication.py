"""Publish complete report artifacts atomically within a validated result path.

Callers hold the workflow/render lock and validate project containment before
calling this helper. A different already published file is evidence, not an
output to truncate. Publication temporary files are never final deliverables.
"""
import os
from pathlib import Path
import uuid


def immutable_bytes(path,data,*,label='Report'):
    path=Path(path)
    if not isinstance(data,bytes):raise TypeError('Artifact publication requires bytes')
    for part in (path,*path.parents):
        if part.is_symlink():raise ValueError(label+' output may not traverse a symlink')
    def existing():
        if not path.exists():return False
        if path.read_bytes()!=data:
            raise ValueError('Existing '+label+' differs; retain it and use a new result version')
        return True
    if existing():return
    path.parent.mkdir(parents=True,exist_ok=True)
    temporary=path.with_name('.'+path.name+'.'+uuid.uuid4().hex+'.pending')
    try:
        with temporary.open('xb') as stream:
            count=stream.write(data)
            if count!=len(data):raise OSError('Incomplete artifact write')
            stream.flush();os.fsync(stream.fileno())
        # Publication occurs under the caller's workflow lock. Recheck after
        # writing so a newly retained different output is not replaced.
        if existing():return
        os.replace(temporary,path)
        if os.name!='nt':
            descriptor=os.open(path.parent,os.O_RDONLY|getattr(os,'O_DIRECTORY',0))
            try:os.fsync(descriptor)
            finally:os.close(descriptor)
    finally:
        if temporary.exists():temporary.unlink()


def immutable_text(path,value,*,encoding='utf-8',label='Report'):
    immutable_bytes(path,str(value).encode(encoding),label=label)
