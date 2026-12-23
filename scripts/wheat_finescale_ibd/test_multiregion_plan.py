#!/usr/bin/env python3
"""Independently check frozen multiregion map-window bounds and gates."""
import csv
import hashlib
import json
from pathlib import Path
import unittest

RUN=Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/52run_finescale_ibd_multiregion')
PREV=RUN.parent/'51run_finescale_ibd_multichrom'
ANCHORS=RUN.parent/'44run_finescale_ibd_pilot/official_sources/csre_qc_v2'


class PlanTest(unittest.TestCase):
    def test_frozen_source_and_gates(self):
        plan=json.loads((RUN/'maps/window_plan_v1.json').read_text())
        prior=json.loads((PREV/'map_window_plan_v2.json').read_text())
        old={r['chromosome']:r['window'] for r in prior['windows'] if r['status']=='selected'}
        self.assertEqual(len(plan['windows']),6)
        self.assertEqual({r['chromosome'] for r in plan['windows']},{f'chr{i}{s}' for i in (1,3) for s in 'ABD'})
        for entry in plan['windows']:
            c,w=entry['chromosome'],entry['window']
            source=ANCHORS/f'{c}.anchors.tsv'
            self.assertEqual(hashlib.sha256(source.read_bytes()).hexdigest(),plan['source_anchor_sha256'][c])
            with source.open(newline='') as f:
                rows=[r for r in csv.DictReader(f,delimiter='\t') if w['start_bp']<=int(r['bp'])<=w['end_bp']]
            points=[(int(r['bp']),float(r['relative_cm'])) for r in rows]
            self.assertEqual(len(rows),w['anchors'])
            self.assertEqual(len({r['block'] for r in rows}),1)
            self.assertEqual((points[0][0],points[-1][0]),(w['start_bp'],w['end_bp']))
            self.assertLessEqual(w['span_bp'],16000000)
            self.assertGreaterEqual(len(rows),20)
            self.assertGreaterEqual(points[-1][1]-points[0][1],2)
            gaps=[b[0]-a[0] for a,b in zip(points,points[1:])]
            steps=[b[1]-a[1] for a,b in zip(points,points[1:])]
            self.assertTrue(all(0<x<=2000000 for x in gaps))
            self.assertTrue(all(0<=x<=2 for x in steps))
            self.assertLessEqual(max(steps)/(points[-1][1]-points[0][1]),.5)
            self.assertAlmostEqual(max(steps),w['max_step_cm'])
            if c.startswith('chr3'):
                self.assertTrue(w['end_bp']<old[c]['start_bp'] or w['start_bp']>old[c]['end_bp'])
            else:
                self.assertEqual(w,old[c])


if __name__=='__main__':
    unittest.main()
