#!/usr/bin/env python3
"""Exercise only owned synthetic children; retain all run-local artifacts."""
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import time
import unittest
from ril_freeze import RUN

ROOT=RUN/'inputs/cp45_guard_tests_r66b'
WORKER=Path(__file__).with_name('cp45_guard_test_worker.py')


class InterruptTest(unittest.TestCase):
    def test_owned_child_cleanup(self):
        if Path.cwd().resolve()!=RUN.resolve(): raise RuntimeError('Wrong cwd')
        ROOT.mkdir(parents=True, exist_ok=True)
        run_root=Path(tempfile.mkdtemp(prefix='interrupt_', dir=ROOT))
        for mode in ('sigterm','sigint','monitor_exception','storage_stop','spawn_race','stubborn_descendant'):
            with self.subTest(mode=mode):
                out=run_root/mode; out.mkdir()
                with (out/'worker.stdout').open('x') as log:
                    worker=subprocess.Popen([sys.executable,'-B',str(WORKER),mode,str(out)],cwd=RUN,stdout=log,stderr=subprocess.STDOUT)
                    if mode!='spawn_race':
                        for _ in range(200):
                            if (out/'child.pid').exists(): break
                            if worker.poll() is not None: break
                            time.sleep(.025)
                        self.assertTrue((out/'child.pid').exists(),f'{mode}: child never started')
                        child=int((out/'child.pid').read_text())
                        if mode in ('sigterm','sigint','stubborn_descendant'):
                            os.kill(worker.pid,signal.SIGINT if mode=='sigint' else signal.SIGTERM)
                    self.assertNotEqual(worker.wait(timeout=20),0)
                if mode=='spawn_race': child=int((out/'worker.stdout').read_text().split()[0])
                self.assertFalse((out/'complete.json').exists())
                with self.assertRaises(ProcessLookupError): os.kill(child,0)
                if mode=='stubborn_descendant':
                    descendant=int((out/'grandchild.pid').read_text())
                    for _ in range(100):
                        statpath=Path(f'/proc/{descendant}/stat')
                        if not statpath.exists() or statpath.read_text().split()[2]=='Z': break
                        time.sleep(.025)
                    else: self.fail('Owned descendant still running')


if __name__=='__main__': unittest.main()
