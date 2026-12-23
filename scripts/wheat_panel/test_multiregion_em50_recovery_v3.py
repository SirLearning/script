#!/usr/bin/env python3
"""Synthetic recovery checks for cwd, concurrency and immutable reuse."""
import json
import pathlib
import tempfile
import unittest
from multiregion_lr24_em50_recovery_v3 import RUN,check_cwd,check_conflicts,verify_status
from inventory import sha256

class RecoveryTest(unittest.TestCase):
    def test_cwd_and_concurrent_controller(self):
        check_cwd(str(RUN))
        with self.assertRaises(ValueError):check_cwd('/data/home/tusr1/git/script')
        check_conflicts([(1,['python','unrelated.py','run'])],2)
        with self.assertRaises(RuntimeError):check_conflicts([(1,['python','multiregion_lr24_em50_driver.py','run'])],2)

    def test_unstable_reuse_preserved_and_hash_drift_rejected(self):
        root=pathlib.Path(tempfile.mkdtemp(prefix='synthetic_recovery_'));prefix=root/'job'; files={}
        for suffix,key in (('.stdout','stdout_sha256'),('.chunkcounts.out','matrix_sha256'),('.EMprobs.out','EM_sha256')):
            p=pathlib.Path(str(prefix)+suffix);p.write_text('synthetic');files[key]=sha256(p)
        argv=['fake','-o',str(prefix)];row={'validated':True,'exit':0,'space_stop':None,'recipient':'fake','tag':'high','argv':argv,'last_step_stable':False,**files}
        status=root/'job.status.json';status.write_text(json.dumps(row));h=sha256(status)
        observed=verify_status(status,h,{'recipient':'fake','tag':'high','argv':argv})
        self.assertFalse(observed['last_step_stable'])
        pathlib.Path(str(prefix)+'.EMprobs.out').write_text('drift')
        with self.assertRaises(ValueError):verify_status(status,h)

if __name__=='__main__':unittest.main()
