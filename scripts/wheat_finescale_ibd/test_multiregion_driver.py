#!/usr/bin/env python3
"""Exercise affinity and space-stop races using harmless local child processes."""
import os
from pathlib import Path
import tempfile
import unittest

from drive_multiregion_remaining_ibd import monitored


class DriverTest(unittest.TestCase):
    def setUp(self):
        self.tmp=Path(tempfile.mkdtemp(prefix='multiregion_driver_test_'))
        self.cpus=sorted(os.sched_getaffinity(0))[:2]
        if len(self.cpus)!=2: self.skipTest('Need two permitted CPUs')

    def test_normal_completion_and_affinity(self):
        r=monitored(['/bin/sleep','.1'],self.tmp/'normal.log',self.tmp,os.environ.copy(),self.cpus,
                    check_space=lambda:{'stop':False},poll_seconds=.05)
        self.assertEqual(r['exit_code'],0)
        self.assertIsNone(r['stop_reason'])
        self.assertEqual(r['observed_child_affinity'],self.cpus)
        self.assertEqual(r['observed_child_address_limit'],(8*1024**3,8*1024**3))

    def test_space_trigger_stops_running_child(self):
        r=monitored(['/bin/sleep','2'],self.tmp/'stop.log',self.tmp,os.environ.copy(),self.cpus,
                    check_space=lambda:{'stop':True},poll_seconds=.05)
        self.assertEqual(r['stop_reason'],'space_guard_during_stage')
        self.assertNotEqual(r['exit_code'],0)

    def test_space_trigger_after_zero_exit_is_still_failure(self):
        calls=iter([{'stop':False},{'stop':True}])
        r=monitored(['/bin/sleep','.01'],self.tmp/'after.log',self.tmp,os.environ.copy(),self.cpus,
                    check_space=lambda:next(calls),poll_seconds=.05)
        self.assertEqual(r['exit_code'],0)
        self.assertEqual(r['stop_reason'],'space_guard_after_stage')


if __name__=='__main__': unittest.main()
