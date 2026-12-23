#!/usr/bin/env python3
"""Check pair and control outputs against independently emitted segment tables."""
import collections
import csv
from pathlib import Path
import unittest

ROOT=Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/52run_finescale_ibd_multiregion/ibd/chr1A_official_v1')


def read(p):
    with p.open(newline='') as f: return list(csv.DictReader(f,delimiter='\t'))


def inside(spans,lo,hi):
    return sum(max(0,min(b,hi)-max(a,lo)+1) for a,b in spans)


class ResultTest(unittest.TestCase):
    def test_pair_denominators_and_lengths(self):
        pairs=read(ROOT/'results_v1/pairwise.tsv')
        gt={(x['sample1'],x['sample2']):x for x in read(ROOT/'pair_callability.tsv')}
        segments=collections.defaultdict(list)
        for x in read(ROOT/'results_v1/segments.tsv'):
            segments[(x['cohort'],x['method'],x['sample1'],x['sample2'])].append((int(x['start_bp']),int(x['end_bp'])))
        self.assertEqual(len(gt),8256)
        self.assertEqual(len(pairs),8256+6*276)
        for r in pairs:
            x=gt[(r['sample1'],r['sample2'])]
            self.assertEqual(r['joint_called'],x['joint_called'])
            self.assertEqual(r['joint_homozygous'],x['joint_homozygous'])
            spans=segments[(r['cohort'],r['method'],r['sample1'],r['sample2'])]
            self.assertEqual(int(r['candidate_bp']),sum(b-a+1 for a,b in spans))
            self.assertEqual(int(r['candidate_intervals']),len(spans))

    def test_control_intervals_and_changes(self):
        rows=read(ROOT/'results_v1/controls_geometry.tsv')
        counts={(x['target_cm'],x['source'],x['recipient']):x for x in read(ROOT/'control_changes.tsv')}
        segments=collections.defaultdict(list)
        for x in read(ROOT/'results_v1/segments.tsv'):
            segments[(x['cohort'],x['method'],x['sample1'],x['sample2'])].append((int(x['start_bp']),int(x['end_bp'])))
        self.assertEqual(len(rows),72)
        for r in rows:
            label=str(int(float(r['target_cm'])))
            change=counts[(label,r['source'],r['recipient'])]
            self.assertEqual(r['changed_gt'],change['altered_gt'])
            self.assertEqual(r['selected_sites_in_interval'],change['sites_in_interval'])
            if r['method'] in ('uw','hap'):
                a,b=sorted((r['source'],r['recipient']))
                original=segments[('donor24',r['method'],a,b)]
                treated=segments[('donor24_copy'+label,r['method'],a,b)]
                lo,hi=int(r['start_bp']),int(r['end_bp'])
                self.assertEqual(int(r['baseline_inside_bp']),inside(original,lo,hi))
                self.assertEqual(int(r['control_inside_bp']),inside(treated,lo,hi))
                self.assertEqual(int(r['control_outside_bp']),sum(y-x+1 for x,y in treated)-inside(treated,lo,hi))


if __name__=='__main__': unittest.main()
