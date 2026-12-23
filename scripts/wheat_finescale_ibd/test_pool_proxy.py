#!/usr/bin/env python3
"""Check proxy guards and equal-SG exposure on small synthetic vectors."""
import unittest
import csv
import hashlib
import json
from pathlib import Path
import numpy as np
from fit_pool_proxy import features, fit_vector


class PoolProxyTest(unittest.TestCase):
    def test_identifiability_and_zero_abstention(self):
        refs = {'e': np.array([1., 0.]), 'a': np.array([0., 1.])}
        labels = {'e': 'Europe', 'a': 'East Asia'}
        result = fit_vector(np.array([.25, .75]), refs, labels)
        self.assertEqual(result['status'], 'fit')
        self.assertAlmostEqual(result['east_asia_fraction'], .75)
        self.assertEqual(fit_vector(np.zeros(2), refs, labels)['status'], 'zero_vector')
        self.assertEqual(fit_vector(np.ones(2), {'e': np.ones(2), 'a': np.ones(2)}, labels)['status'], 'reference_rank_or_condition')

    def test_equal_sg_and_pooled_bp_have_distinct_denominators(self):
        windows = ['chr1A', 'chr2A', 'chr1B', 'chr1D']
        spans = {'chr1A': 100, 'chr2A': 100, 'chr1B': 100, 'chr1D': 200}
        data = {c: {('t', 'd'): value} for c, value in zip(windows, (100, 0, 0, 0))}
        self.assertAlmostEqual(features('t', windows, ['d'], data, spans, 'equal_sg')[0], 1 / 6)
        self.assertAlmostEqual(features('t', windows, ['d'], data, spans, 'pooled_bp')[0], 1 / 5)


class ActualOutputTest(unittest.TestCase):
    def test_locked_unlabeled_fit_and_scoring(self):
        out = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/ibd/projection85_multichrom_v1/pool_proxy_v1')
        complete = json.loads((out / 'fit.complete.json').read_text())
        self.assertEqual(hashlib.sha256((out / 'fits_unlabeled.json').read_bytes()).hexdigest(), complete['unlabeled_fit_sha256'])
        fit = json.loads((out / 'fits_unlabeled.json').read_text())
        self.assertEqual(len(fit['fits']), 69)
        self.assertTrue(all('area' not in x and 'study' not in x for x in fit['fits']))
        with (out / 'scored_targets.tsv').open(newline='') as f:
            rows = list(csv.DictReader(f, delimiter='\t'))
        self.assertEqual(len(rows), 69)
        self.assertEqual(sum(r['scored'] == 'False' for r in rows), complete['abstentions'])
        self.assertTrue(all(not r['prediction'] and not r['east_asia_fraction'] for r in rows if r['scored'] == 'False'))
        summary = json.loads((out / 'score_summary.json').read_text())
        eligible = [r for r in rows if r['represented'] == 'True']
        self.assertEqual(len(eligible), summary['represented_targets'])
        self.assertEqual(sum(r['scored'] == 'True' for r in eligible), summary['represented_scored'])
        self.assertEqual(sum(r['correct'] == 'True' for r in eligible), summary['represented_correct'])
        audit = json.loads((out / 'audit.json').read_text())
        self.assertGreater(audit['sensitivity_common_support_rows_checked'], 2000)
        self.assertEqual(audit['represented_correct_all_targets_including_abstentions'], summary['represented_correct'])


if __name__ == '__main__':
    unittest.main()
