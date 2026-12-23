#!/usr/bin/env python3
"""Small deterministic tests for donor-only selection and frozen design."""
import copy
import unittest
from multiregion_basis import classify
from multiregion_pilot_freeze import ROSTER, make_plan, read

class PilotTest(unittest.TestCase):
    def test_donor_only_polymorphism_and_missing(self):
        self.assertEqual(classify(['0/0','1/1']), 'retained')
        self.assertEqual(classify(['0/0','0/0']), 'donor_monomorphic')
        self.assertEqual(classify(['0/0','./.']), 'donor_missing')
        self.assertEqual(classify(['0/0','0/1']), 'donor_het')
        with self.assertRaises(ValueError): classify(['0/0','1|1'])
    def test_frozen_roles_and_matched_studies(self):
        rows=read(ROSTER); plan=make_plan(rows); meta=plan['reference_metadata']
        self.assertEqual([len(plan['bases'][x]) for x in ('lr24','cl12','joint12_12','study6_6')],[24,12,24,12])
        self.assertEqual(len(plan['blind_holdout_ids']),71)
        self.assertTrue(all(set(meta[x])=={'role','area','study'} for x in meta))
        matched=plan['bases']['study6_6']
        self.assertEqual(sum(meta[x]['role']=='LR_donor' for x in matched),6)
        for x in matched:
            self.assertTrue(any(meta[x]['area']==meta[y]['area'] and meta[x]['study']==meta[y]['study'] and meta[x]['role']!=meta[y]['role'] for y in matched))
        bad=copy.deepcopy(rows); bad[0]['component_05']=bad[1]['component_05']
        with self.assertRaises(ValueError): make_plan(bad)

if __name__=='__main__': unittest.main()
