#!/usr/bin/env python3
"""Independently check the 85-line multiwindow audit and pooled exposure."""
import collections
import csv
import gzip
import hashlib
import json
from pathlib import Path
import unittest

RUN = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom')
ROOT = RUN / 'ibd/projection85_multichrom_v1'


class MultiwindowTest(unittest.TestCase):
    def test_window_and_pair_exposure(self):
        freeze = json.loads((ROOT / 'freeze.json').read_text())
        self.assertEqual(len(freeze['windows']), 19)
        observed = collections.defaultdict(lambda: [0, 0, 0, 0])
        for chrom in ['chr1A'] + sorted(freeze['windows']):
            root = RUN / 'ibd/benchmark85' if chrom == 'chr1A' else ROOT / chrom
            if chrom != 'chr1A':
                state = json.loads((root / 'window.complete.json').read_text())
                self.assertEqual(state['status'], 'caller_and_audit_complete')
                self.assertEqual(state['basis_sha256'], hashlib.sha256((root / 'training_basis_v2.markers.tsv').read_bytes()).hexdigest())
            with (root / 'pair_candidates.tsv').open(newline='') as f:
                pairs = list(csv.DictReader(f, delimiter='\t'))
            self.assertEqual(len(pairs), 616)
            self.assertEqual(len({(r['target'], r['donor']) for r in pairs}), 616)
            for r in pairs:
                for sg in (chrom[-1], 'ABD'):
                    key = (r['target'], r['donor'], sg)
                    observed[key][0] += 1
                    if r['eligible_joint50_disjoint_component'] == 'True':
                        observed[key][1] += 1
                        observed[key][2] += int(r['joint_called'])
                        observed[key][3] += int(r['candidate_union_bp'])
        with (ROOT / 'summary_v1/pair_by_sg.tsv').open(newline='') as f:
            summary = list(csv.DictReader(f, delimiter='\t'))
        self.assertEqual(len(summary), 616 * 4)
        for r in summary:
            x = observed[(r['target'], r['donor'], r['subgenome'])]
            self.assertEqual(x[:3], [int(r['audited_windows']), int(r['eligible_windows']), int(r['eligible_joint_called'])])
            self.assertEqual(r['candidate_bp_sum'], str(x[3]) if x[1] else 'NA_no_eligible_window')
        with (ROOT / 'summary_v1/windows.tsv').open(newline='') as f:
            windows = {r['chromosome']: r for r in csv.DictReader(f, delimiter='\t')}
        self.assertEqual(len(windows), 21)
        self.assertEqual(windows['chr7B']['status'], 'prior_marker_spacing_failed_excluded')

    def test_1b_selected_genotypes_unchanged(self):
        root = ROOT / 'chr1B'
        with (root / 'training_basis_v2.markers.tsv').open(newline='') as f:
            keys = {(r['chrom'], r['pos'], r['id'], r['ref'], r['alt']) for r in csv.DictReader(f, delimiter='\t')}
        count = 0
        with gzip.open(root / 'raw.vcf.gz', 'rt') as raw, gzip.open(root / 'basis_unphased.vcf.gz', 'rt') as selected:
            for line in raw:
                if line.startswith('#'):
                    self.assertEqual(line, selected.readline())
                elif tuple(line.rstrip('\n').split('\t')[:5]) in keys:
                    self.assertEqual(line, selected.readline())
                    count += 1
            self.assertEqual(selected.read(), '')
        self.assertEqual(count, len(keys))


if __name__ == '__main__':
    unittest.main()
