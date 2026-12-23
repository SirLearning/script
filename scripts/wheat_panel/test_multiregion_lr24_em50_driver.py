#!/usr/bin/env python3
"""Synthetic tests for driver identity and post-exit storage race guards."""
import unittest
from multiregion_lr24_em50_driver import accepted_exit,validate_members

class DriverTest(unittest.TestCase):
    def test_zero_exit_does_not_override_space_stop(self):
        self.assertTrue(accepted_exit(0,None,True))
        self.assertFalse(accepted_exit(0,'quota exceeded',True))
        self.assertFalse(accepted_exit(0,None,False))
        self.assertFalse(accepted_exit(2,None,True))
    def test_disjoint_unique_members(self):
        donors=[f'd{i}' for i in range(24)];recipients=[f'r{i}' for i in range(6)]
        validate_members(donors,recipients,['h0'])
        with self.assertRaises(ValueError):validate_members(donors,recipients[:-1]+[donors[0]],['h0'])
        with self.assertRaises(ValueError):validate_members(donors,recipients[:-1]+[recipients[0]],['h0'])
        with self.assertRaises(ValueError):validate_members(donors,recipients,[recipients[0]])

if __name__=='__main__':unittest.main()
