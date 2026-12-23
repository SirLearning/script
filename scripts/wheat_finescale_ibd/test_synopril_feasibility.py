#!/usr/bin/env python3
import unittest
from synopril_existing_feasibility import interpolate
from synopril_pilot_blocks import split


class MapTest(unittest.TestCase):
    def test_bracketing_and_split(self):
        a=[(10,1.0),(20,2.0)]
        self.assertEqual(interpolate(10,a),1.0)
        self.assertEqual(interpolate(15,a),1.5)
        with self.assertRaises(ValueError): interpolate(9,a)
        self.assertEqual([len(x) for x in split([(1,0),(2,1),(3,0),(2000004,1)])],[2,1,1])


if __name__=='__main__': unittest.main()
