#!/usr/bin/env python3
import unittest
from synopril_dense_mask_preflight import summarize


class DenseTest(unittest.TestCase):
    def test_sparse_and_large_step_gates(self):
        span, gap, step, fraction, reasons = summarize([10, 20], [(10,0.0),(20,3.0)])
        self.assertEqual((span,gap,step,fraction),(3.0,10,3.0,1.0))
        self.assertEqual(set(reasons),{'lt100_complete','step_gt2cM','dominant_step'})


if __name__=='__main__': unittest.main()
