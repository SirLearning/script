#!/usr/bin/env python3
"""Independent small HMM likelihood identities."""
import unittest
from cp_likelihood_toy import OBS,MISSING,exhaustive,normal_forward

class LikelihoodTest(unittest.TestCase):
    def test_enumeration_forward_and_missing(self):
        for rates in ((1e-5,1e-5,1e-5),(0.,1e-5,1e-5)):
            self.assertAlmostEqual(exhaustive(OBS,rates),normal_forward(OBS,rates),places=12)
            self.assertAlmostEqual(exhaustive(MISSING,rates),0.,places=12)
            self.assertAlmostEqual(normal_forward(MISSING,rates),0.,places=12)

if __name__=='__main__':unittest.main()
