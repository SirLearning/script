#!/usr/bin/env python3
"""Synthetic completeness and convergence gate checks."""
import unittest
from multiregion_lr24_em50_collect import group_gate

class CompletionTest(unittest.TestCase):
    def test_missing_unstable_and_ratio_fail(self):
        rows=[{'tag':x,'verified':True,'stable':True,'Ne':100.,'mu':.01} for x in ('low','high','default')]
        self.assertTrue(group_gate(rows)['pass'])
        self.assertFalse(group_gate(rows[:2])['pass'])
        unstable=[dict(x) for x in rows];unstable[0]['stable']=False
        self.assertFalse(group_gate(unstable)['pass'])
        changed=[dict(x) for x in rows];changed[1]['Ne']=201.
        self.assertFalse(group_gate(changed)['pass'])
        duplicate=[dict(x) for x in rows];duplicate[1]['tag']='low'
        self.assertFalse(group_gate(duplicate)['pass'])

if __name__=='__main__':unittest.main()
