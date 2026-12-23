#!/usr/bin/env python3
"""Check candidate exposure and overlap against independent pilot outputs."""
import collections
import csv
from pathlib import Path
import unittest

RUN=Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom')
OUT=RUN/'ibd/region_sharing_v1'


def read(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))


class RegionSharingTest(unittest.TestCase):
    def test_source_and_exposure(self):
        original={(r['chromosome'],r['sample1'],r['sample2']):r for r in read(RUN/'ibd/reports_v2/pairwise.tsv') if r['effective_spacing_gate']=='True'}
        rows=read(OUT/'pair_window.tsv')
        self.assertEqual(len(original),20*496)
        self.assertEqual(len(rows),20*496*3*2)
        grouped=collections.defaultdict(dict)
        for r in rows:
            key=(r['chromosome'],r['sample1'],r['sample2'])
            self.assertIn(key,original)
            self.assertNotEqual(r['chromosome'],'chr7B')
            field={'ibdseq':'ibdseq_bp','hapibd':'hapibd_bp','exact_overlap':'intersection_bp'}[r['method']]
            n,d=int(r['candidate_bp']),int(r['exposure_bp'])
            self.assertLessEqual(n,d)
            self.assertLessEqual(int(r['candidate_markers']),int(r['exposure_markers']))
            if r['map_variant']=='base':
                self.assertEqual(n,int(original[key][field]))
                self.assertEqual(int(r['exposure_markers']),int(original[key]['callable_selected_markers']))
            grouped[(key,r['method'])][r['map_variant']]=(n,d)
        for variants in grouped.values():
            self.assertLessEqual(variants['mask_gt_1cm'][0],variants['base'][0])
            self.assertLessEqual(variants['mask_gt_1cm'][1],variants['base'][1])

    def test_consensus_denominators(self):
        rows=read(OUT/'consensus_pair_window.tsv')
        self.assertEqual(len(rows),20*496*2)
        for r in rows:
            a,b=int(r['intersection_bp']),int(r['union_bp'])
            self.assertLessEqual(a,b)
            if b:
                self.assertAlmostEqual(float(r['jaccard']),a/b)
            else:
                self.assertEqual(r['jaccard'],'NA')
        loco=read(OUT/'leave_window_out.tsv')
        self.assertEqual({r['omitted_window'] for r in loco}&{'chr2A','chr7D'},{'chr2A','chr7D'})


if __name__=='__main__':
    unittest.main()
