#!/usr/bin/env python3
"""Independently audit the selected 85-line input and benchmark denominators."""
import csv
import gzip
import json
from pathlib import Path
import unittest

RUN = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom')
SOURCE = RUN / 'painting/projection_bench_1A'
OUT = RUN / 'ibd/benchmark85'


class BenchmarkTest(unittest.TestCase):
    def test_original_records_and_one_pair_denominator(self):
        with (SOURCE / 'training_basis_v2.markers.tsv').open(newline='') as f:
            keys = {(r['chrom'], r['pos'], r['id'], r['ref'], r['alt']) for r in csv.DictReader(f, delimiter='\t')}
        with (OUT / 'pair_callability.tsv').open(newline='') as f:
            pair = next(csv.DictReader(f, delimiter='\t'))
        called = homo = count = 0
        with gzip.open(SOURCE / 'raw.vcf.gz', 'rt') as original, gzip.open(OUT / 'basis_unphased.vcf.gz', 'rt') as selected:
            for line in original:
                if line.startswith('#'):
                    self.assertEqual(line, selected.readline())
                    if line.startswith('#CHROM\t'):
                        ids = line.rstrip('\n').split('\t')[9:]
                        a, b = ids.index(pair['target']), ids.index(pair['donor'])
                    continue
                fields = line.rstrip('\n').split('\t')
                if tuple(fields[:5]) not in keys:
                    continue
                self.assertEqual(line, selected.readline())
                gt_index = fields[8].split(':').index('GT')
                x, y = (fields[9 + i].split(':')[gt_index] for i in (a, b))
                called += '.' not in x and '.' not in y
                homo += x in ('0/0', '1/1', '0|0', '1|1') and y in ('0/0', '1/1', '0|0', '1|1')
                count += 1
            self.assertEqual(selected.read(), '')
        self.assertEqual(count, 38227)
        self.assertEqual(called, int(pair['joint_called']))
        self.assertEqual(homo, int(pair['joint_homozygous']))

    def test_target_summary_denominators(self):
        with (OUT / 'benchmark_summary.json').open() as f:
            summary = json.load(f)
        with (OUT / 'target_summary.tsv').open(newline='') as f:
            targets = list(csv.DictReader(f, delimiter='\t'))
        self.assertEqual(len(targets), 77)
        self.assertEqual(summary['targets_no_eligible_donor'], sum(r['zero_candidate_vector'] == 'NA_no_eligible_donor' for r in targets))
        self.assertEqual(summary['targets_zero_eligible_candidate_vector'], sum(r['zero_candidate_vector'] == 'True' for r in targets))


if __name__ == '__main__':
    unittest.main()
