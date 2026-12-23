#!/usr/bin/env python3
import unittest
from summarize_ril_pilot import observed_runs


class RunsTest(unittest.TestCase):
    def test_missing_large_gap_and_switch_break_runs(self):
        rows=[(1,'A','A'),(2,'B','B'),(3,'-','A'),(4,'A','B'),(5,'B','A'),(7_000_000,'A','B')]
        result=observed_runs(rows)
        self.assertEqual(result['same'],(2,1))
        self.assertEqual(result['opposite'],(2,1))


if __name__=='__main__': unittest.main()
