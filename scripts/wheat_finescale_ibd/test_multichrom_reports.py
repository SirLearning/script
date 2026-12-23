#!/usr/bin/env python3
"""Check emitted multichromosome report invariants against source evidence."""
import csv
import collections
import gzip
import json
from pathlib import Path
import unittest

RUN = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom')
REPORT = RUN / 'ibd/reports_v2'


class ReportTest(unittest.TestCase):
    def test_window_inventory_and_raw_counts(self):
        with (REPORT / 'windows.tsv').open(newline='') as f:
            windows = list(csv.DictReader(f, delimiter='\t'))
        with (RUN / 'painting/multichrom_inventory_v2.tsv').open(newline='') as f:
            independent = {r['chromosome']: r for r in csv.DictReader(f, delimiter='\t')}
        self.assertEqual(len(windows), 21)
        self.assertEqual({w['chromosome'] for w in windows}, set(independent))
        for w in windows:
            chrom = w['chromosome']
            self.assertEqual(w['retained_markers'], independent[chrom]['retained'])
            self.assertEqual(w['effective_spacing_gate'], independent[chrom]['retained_marker_spacing_le_2mb_and_2cm'])
            with (RUN / 'ibd' / f'{chrom}_ibdseq.ibd').open() as f:
                self.assertEqual(sum(1 for _ in f), int(w['ibdseq_raw_lines']))
            with gzip.open(RUN / 'ibd' / f'{chrom}_hapibd.ibd.gz', 'rt') as f:
                self.assertEqual(sum(1 for _ in f), int(w['hapibd_raw_homolog_lines']))
        self.assertEqual(next(w for w in windows if w['chromosome'] == 'chr7B')['effective_spacing_gate'], 'False')

    def test_pairwise_and_matrix_invariants(self):
        with (REPORT / 'matrices.json').open() as f:
            matrices = json.load(f)
        with (REPORT / 'pairwise_cp.tsv').open(newline='') as f:
            rows = list(csv.DictReader(f, delimiter='\t'))
        self.assertEqual(len(rows), 21 * 496)
        self.assertEqual(len({(r['chromosome'], r['sample1'], r['sample2']) for r in rows}), len(rows))
        for r in rows:
            m = matrices[r['chromosome']]
            i, j = m['samples'].index(r['sample1']), m['samples'].index(r['sample2'])
            for method in ('ibdseq', 'hapibd'):
                self.assertEqual(m[method + '_bp'][i][j], int(r[method + '_bp']))
                self.assertEqual(m[method + '_bp'][j][i], int(r[method + '_bp']))
            overlap, combined = int(r['intersection_bp']), int(r['union_bp'])
            self.assertLessEqual(overlap, min(int(r['ibdseq_bp']), int(r['hapibd_bp'])))
            self.assertEqual(combined, int(r['ibdseq_bp']) + int(r['hapibd_bp']) - overlap)
            self.assertEqual(r['interval_jaccard'] == 'NA', combined == 0)

    def test_colocalization_from_independent_segment_rows(self):
        with (REPORT / 'segments.tsv').open(newline='') as f:
            segments = list(csv.DictReader(f, delimiter='\t'))
        spans = collections.defaultdict(list)
        for s in segments:
            spans[(s['chromosome'], s['sample1'], s['sample2'], s['method'])].append((int(s['start_bp']), int(s['end_bp'])))
        with (REPORT / 'pairwise.tsv').open(newline='') as f:
            pairs = list(csv.DictReader(f, delimiter='\t'))
        for r in pairs:
            key = (r['chromosome'], r['sample1'], r['sample2'])
            a, b = spans[key + ('ibdseq',)], spans[key + ('hapibd',)]
            overlap = sum(max(0, min(y, v) - max(x, u) + 1) for x, y in a for u, v in b)
            self.assertEqual(overlap, int(r['intersection_bp']))
            self.assertEqual(sum(y - x + 1 for x, y in a), int(r['ibdseq_bp']))
            self.assertEqual(sum(y - x + 1 for x, y in b), int(r['hapibd_bp']))
        gated = [r for r in pairs if r['effective_spacing_gate'] == 'True']
        with (REPORT / 'colocalization.tsv').open(newline='') as f:
            summaries = list(csv.DictReader(f, delimiter='\t'))
        pooled = next(r for r in summaries if r['level'] == 'pooled' and r['group'] == 'ALL')
        self.assertEqual(int(pooled['pair_window_exposure']), len(gated))
        self.assertEqual(int(pooled['intersection_bp']), sum(int(r['intersection_bp']) for r in gated))
        self.assertEqual(int(pooled['union_bp']), sum(int(r['union_bp']) for r in gated))
        self.assertEqual(int(pooled['overlap_positive_pair_windows']), sum(int(r['intersection_bp']) > 0 for r in gated))

    def test_split_coordinates_and_gate(self):
        for suffix, gate in (('pass', 'True'), ('excluded', 'False')):
            with (REPORT / f'overlap_spacing_{suffix}.tsv').open(newline='') as f:
                rows = list(csv.DictReader(f, delimiter='\t'))
            self.assertTrue(rows)
            self.assertTrue(all(r['effective_spacing_gate'] == gate for r in rows))
            self.assertTrue(all(int(r['overlap_bp']) == int(r['end_bp']) - int(r['start_bp']) + 1 for r in rows))
            if suffix == 'excluded':
                self.assertEqual({r['chromosome'] for r in rows}, {'chr7B'})
            else:
                self.assertNotIn('chr7B', {r['chromosome'] for r in rows})


if __name__ == '__main__':
    unittest.main()
