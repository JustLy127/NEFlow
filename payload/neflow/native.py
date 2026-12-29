"""Small audited native launcher; direct file streams preserve complete logs."""
import argparse
from pathlib import Path
import subprocess
import time
import os
import signal
from . import common

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--request',required=True)
    args=parser.parse_args(); request_path=Path(args.request); req=common.read_json(request_path)
    project=Path(req['project']); cfg=common.load_config(project)
    common.require_workspace(cfg)
    common.project_path(project, request_path)
    cwd=common.project_path(project, req['cwd']); result=common.project_path(project,req['result'])
    started=result.with_name('started.json')
    if started.exists() or result.exists(): raise common.NeedsReview('Native attempt already exists')
    if req['stdin'] and common.sha256(common.project_path(project,req['stdin']))!=req['stdin_sha256']:
        raise common.NeedsReview('Native stdin checksum mismatch')
    common.atomic_json(started,{'request_sha256':common.sha256(request_path),'argv':req['argv']})
    output=common.project_path(project,req['stdout']); error=common.project_path(project,req['stderr'])
    begun=time.monotonic(); timeout=False; code=None; failure=None
    try:
        with output.open('xb') as out,error.open('xb') as err:
            source=open(req['stdin'],'rb') if req['stdin'] else open(os.devnull,'rb')
            try:
                proc=subprocess.Popen(req['argv'],cwd=cwd,stdin=source,stdout=out,stderr=err,start_new_session=True)
                try: code=proc.wait(timeout=max(1,req['timeout']-25))
                except subprocess.TimeoutExpired:
                    timeout=True;os.killpg(proc.pid,signal.SIGTERM)
                    try: code=proc.wait(timeout=10)
                    except subprocess.TimeoutExpired: os.killpg(proc.pid,signal.SIGKILL);code=proc.wait()
                    # A wrapper may exit before a descendant that ignores TERM.
                    try: os.killpg(proc.pid,signal.SIGKILL)
                    except ProcessLookupError: pass
            finally: source.close()
    except Exception as exc: failure=type(exc).__name__+': '+str(exc)
    receipt={'exit_code':code,'timeout':timeout,'failure':failure,'argv':req['argv'],
             'stdout':str(output),'stderr':str(error),'input_sha256':req['stdin_sha256'],
             'output_sha256':{str(p):common.sha256(p) for p in (output,error) if p.exists()},
             'request_sha256':common.sha256(request_path),'audit_task':req['audit_task'],
             'elapsed_seconds':time.monotonic()-begun}
    common.atomic_json(result,receipt)
    return 0 if code==0 and not timeout and not failure else 1

if __name__=='__main__': raise SystemExit(main())
