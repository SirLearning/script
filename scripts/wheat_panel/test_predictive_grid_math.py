#!/usr/bin/env python3
"""Synthetic numerical, complete-grid and leaveout checks."""
import unittest
import numpy as np
from cp_likelihood_toy import DONORS,OBS,MISSING,POSITIONS,exhaustive
from predictive_grid_math import CELLS,forward_grid,local_refinements,oob_forward_grid,pooled,winner

class GridMathTest(unittest.TestCase):
    def test_forward_against_independent_toy(self):
        for rates in ((1e-5,1e-5,1e-5,0.),(0.,1e-5,1e-5,0.)):
            values,calls=forward_grid(list(DONORS),[OBS],POSITIONS,rates,((100.,.01),))
            self.assertAlmostEqual(float(values[0,0]),exhaustive(OBS,rates[:3]),places=10)
            self.assertEqual(int(calls[0]),4)
        with self.assertRaises(ValueError):forward_grid(list(DONORS),[MISSING],POSITIONS,(1e-5,1e-5,1e-5,0.),((100.,.01),))
    def test_complete_winner_and_leaveouts(self):
        wins=[f'w{i}' for i in range(5)];people=[f'r{i}' for i in range(5)];target=(1000.,.001)
        data={(w,r,c):(1. if c==target else 0.) for w in wins for r in people for c in CELLS}
        result=pooled(data,wins,people);self.assertTrue(result['accepted']);self.assertEqual(result['leave_chromosome_same'],5);self.assertEqual(result['leave_recipient_same'],5)
        peaks,fine=local_refinements(result['surface']);self.assertEqual(peaks,[target]);self.assertEqual(len(fine),25)
        bad=dict(data);del bad[next(iter(bad))]
        with self.assertRaises(ValueError):pooled(bad,wins,people)
    def test_neartie_boundary_and_small_cohort(self):
        surface={x:0. for x in CELLS};surface[(1000.,.001)]=.001
        self.assertEqual(winner(surface)['reason'],'near_tie')
        surface[(10.,.0001)]=1.
        self.assertEqual(winner(surface)['reason'],'edge')
        wins=[f'w{i}' for i in range(5)];people=[f'r{i}' for i in range(4)];scores={(w,r,c):surface[c] for w in wins for r in people for c in CELLS}
        self.assertFalse(pooled(scores,wins,people)['eligible'])
    def test_oob_uses_exactly_23_other_haplotypes(self):
        donors=list(DONORS)*6;rates=(1e-5,1e-5,1e-5,0.)
        values,calls=oob_forward_grid(donors,POSITIONS,rates,((100.,.01),))
        expected,_=forward_grid(donors[1:],[donors[0]],POSITIONS,rates,((100.,.01),))
        self.assertAlmostEqual(values[0,0],expected[0,0],places=12);self.assertEqual(len(calls),24)
        with self.assertRaises(ValueError):oob_forward_grid(donors[:-1],POSITIONS,rates)

if __name__=='__main__':unittest.main()
