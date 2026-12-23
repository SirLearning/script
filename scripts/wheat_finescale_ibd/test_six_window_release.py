#!/usr/bin/env python3
"""Independently check six-window denominators and cross-caller geometry."""
import collections
import csv
import json
from pathlib import Path
import unittest

RUN=Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/52run_finescale_ibd_multiregion')
OUT=RUN/'ibd/six_window_release_v1'


def read(path):
    with path.open(newline='') as f: return list(csv.DictReader(f,delimiter='\t'))


class ReleaseTest(unittest.TestCase):
    def test_pair_denominators_and_sg(self):
        rows=read(OUT/'window_pairs.tsv')
        self.assertEqual(len(rows),6*8256)
        self.assertEqual(len({(r['chromosome'],r['sample1'],r['sample2']) for r in rows}),len(rows))
        lookup={(r['chromosome'],r['sample1'],r['sample2']):r for r in rows}
        for c in ('chr1A','chr1B','chr1D','chr3A','chr3B','chr3D'):
            source=read(RUN/'ibd'/f'{c}_official_v1/results_v1/pairwise.tsv')
            pairs=[r for r in source if r['cohort']=='all129' and r['method']=='uw']
            self.assertEqual(len(pairs),8256)
            for r in pairs:
                x=lookup[(c,r['sample1'],r['sample2'])]
                self.assertEqual(x['joint_called'],r['joint_called'])
                self.assertEqual(x['candidate_bp_raw'],r['candidate_bp'])
                self.assertEqual(x['eligible']=='True',int(r['joint_called'])*2>=int(r['sites']))
        scopes=read(OUT/'pair_scope.tsv')
        self.assertEqual(len(scopes),8256*4)
        by_pair=collections.defaultdict(list)
        for x in rows: by_pair[(x['sample1'],x['sample2'])].append(x)
        for r in scopes:
            selected=[x for x in by_pair[(r['sample1'],r['sample2'])] if r['scope']=='ABD' or x['chromosome'].endswith(r['scope'])]
            self.assertEqual(int(r['eligible_windows']),sum(x['eligible']=='True' for x in selected))
            self.assertEqual(r['status']=='assessed',all(x['eligible']=='True' for x in selected))

    def test_same24_geometry_and_cp_missing(self):
        geometry=read(OUT/'same24_geometry.tsv')
        self.assertEqual(len(geometry),6*276*2)
        for r in geometry:
            a,b,c,d=map(int,(r['left_bp'],r['right_bp'],r['intersection_bp'],r['union_bp']))
            self.assertLessEqual(c,min(a,b))
            self.assertEqual(d,a+b-c)
            if d: self.assertAlmostEqual(float(r['jaccard']),c/d)
            else: self.assertEqual(r['jaccard'],'NA')
        cp=read(OUT/'cp_support.tsv')
        self.assertEqual(len(cp),6*105)
        self.assertEqual(sum(r['status']=='cp_absent' for r in cp if r['chromosome']=='chr3D'),1)
        self.assertTrue(all(r['spearman_donor_profile']=='NA' for r in cp if r['status']!='matched'))
        self.assertEqual(sum(r['benchmark_71']=='True' for r in cp),6*71)

    def test_leiden_edges_against_independent_network_summary(self):
        summaries=read(OUT/'leiden_summary_v2.tsv')
        loco=read(OUT/'leiden_loco_v2.tsv')
        independent=read(OUT/'network_sensitivity.tsv')
        self.assertEqual(len(summaries),18)
        self.assertEqual(len(loco),36)
        for r in summaries:
            x=next(x for x in independent if x['omitted_window']=='none' and float(x['threshold'])==float(r['threshold']))
            self.assertEqual(r['edges'],x['edges'])
            self.assertEqual(r['unassessed_pairs'],x['unassessed_pairs'])
        for r in loco:
            x=next(x for x in independent if x['omitted_window']==r['omitted_window'] and float(x['threshold'])==.05)
            self.assertEqual(r['edges'],x['edges'])
            self.assertGreater(int(r['common_nonisolates']),0)


if __name__=='__main__': unittest.main()
