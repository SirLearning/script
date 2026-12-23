#!/usr/bin/env python3
"""Synthetic controller used only by the interruption regression test."""
import os
import signal
from pathlib import Path
import sys
from contextlib import nullcontext
from unittest.mock import patch
import cp45_export
from cp45_export import run_guarded

mode=sys.argv[1]; out=Path(sys.argv[2]); marker=out/'child.pid'
child_code='import os,pathlib,time; pathlib.Path('+repr(str(marker))+').write_text(str(os.getpid())); time.sleep(60)'
if mode=='stubborn_descendant':
    grandchild=out/'grandchild.pid'
    child_code=('import os,pathlib,signal,time\n'
                'p=os.fork()\n'
                'if p==0:\n'
                ' signal.signal(signal.SIGTERM,signal.SIG_IGN)\n'
                f' pathlib.Path({str(grandchild)!r}).write_text(str(os.getpid()))\n'
                ' time.sleep(60)\n'
                'else:\n'
                f' while not pathlib.Path({str(grandchild)!r}).exists(): time.sleep(.01)\n'
                f' pathlib.Path({str(marker)!r}).write_text(str(os.getpid()))\n'
                ' time.sleep(60)\n')
def monitor():
    if marker.exists() and mode=='monitor_exception': raise RuntimeError('synthetic monitor error')
    return not (marker.exists() and mode=='storage_stop')
try:
    original=cp45_export.subprocess.Popen
    def interrupt_spawn(*args,**kwargs):
        os.kill(os.getpid(),signal.SIGTERM)
        return original(*args,**kwargs)
    context=patch('cp45_export.subprocess.Popen',interrupt_spawn) if mode=='spawn_race' else nullcontext()
    with context, (out/'child.stdout').open('x') as log:
        pid,code,reason=run_guarded([sys.executable,'-c',child_code],log,out,sorted(os.sched_getaffinity(0))[:2],monitor)
    if code==0 and reason is None: (out/'complete.json').write_text('{}')
    print(pid,code,reason,flush=True)
    sys.exit(2 if reason else 0)
except Exception as e:
    print(type(e).__name__,str(e),flush=True)
    sys.exit(3)
