#!/usr/bin/env python3
"""Synthetic-only tests of six-window scoring primitives."""
import csv
import hashlib
import json
import pathlib
import sys
import tempfile
import unittest
import multiregion_six_score as scorer
from multiregion_six_score import REGIONS,bootstrap_macro,predict,unique

class SixScoreTest(unittest.TestCase):
    def test_predictions_and_abstention(self):
        self.assertEqual(predict('[1, 0, 0, 0, 0, 0]'),'Europe')
        self.assertEqual(predict('[0.5, 0.5, 0, 0, 0, 0]'),'')
        self.assertEqual(predict(''),'')
        with self.assertRaises(ValueError):predict('[1, -1, 0, 0, 0, 0]')
    def test_duplicate_rejected(self):
        with self.assertRaises(ValueError):unique([{'sample':'fake'},{'sample':'fake'}],'test')
    def test_bootstrap_minimum_and_single_study(self):
        rows=[{'component_05':f'fake_{i}','study':'s1','area':REGIONS[i%6],'correct':'true'} for i in range(24)]
        self.assertIsNone(bootstrap_macro(rows)['low'])
        for i,r in enumerate(rows):r['study']='s1' if i%2 else 's2'
        x=bootstrap_macro(rows);self.assertEqual(x['low'],1.0);self.assertGreaterEqual(x['finite_draws'],200)
        self.assertIsNone(bootstrap_macro(rows[:19])['low'])
    def test_synthetic_71_cases_and_incomplete_support(self):
        root=pathlib.Path(tempfile.mkdtemp(prefix='synthetic_six_'));ids=[f'fake_{i}' for i in range(71)]
        meta={f'train_{i}':{'role':'LR_surrogate','area':region,'study':'synthetic'} for i,region in enumerate(REGIONS)}
        freeze={'blind_holdout_ids':ids,'reference_metadata':meta}
        roster=[];blind=[];inventory=[];support=[]
        for i,iid in enumerate(ids):
            roster.append({'sample':iid,'component_05':iid,'role':'component_holdout','type':'LR','area':REGIONS[i%6],'study':'s1' if i%2 else 's2','prior_1A_projected':'false','component_prior_1A_projected':'false','prior_128':'false','prior_train32':'false','prior_regional69':'false','component_prior_128':'false','component_prior_train32':'false','component_prior_regional69':'false'})
            blind.append({'sample':iid,'complete_support':'false' if i==0 else 'true',**{m:('' if i==0 else '[1,0,0,0,0,0]') for m in scorer.MODELS}})
            inventory.append({'sample':iid,'A':'C1','B':'C1','D':'C1'})
            support.extend({'sample':iid,'window':w} for w in ('chr1A','chr3A','chr1B','chr3B','chr1D','chr3D'))
        inventory.extend({'sample':x,'A':'C1','B':'C1','D':'C1'} for x in meta)
        def tsv(name,rows):
            path=root/name
            with path.open('x',newline='') as f:
                w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
            return path
        paths={'freeze':root/'freeze.json','roster':tsv('roster.tsv',roster),'blind':tsv('blind.tsv',blind),'inventory':tsv('inventory.tsv',inventory),'support':tsv('support.tsv',support)}
        paths['freeze'].write_text(json.dumps(freeze));digest=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();lock=root/'six_window_score_lock.json'
        lock.write_text(json.dumps({**{k:str(v) for k,v in paths.items()},'input_sha256':{str(v):digest(v) for v in paths.values()}}))
        oldroot,oldspace,oldargs=scorer.PAINT,scorer.space,sys.argv
        try:
            scorer.PAINT=root;scorer.space=lambda reserve:None;sys.argv=['synthetic','--lock-sha256',digest(lock)];scorer.main()
        finally:scorer.PAINT=oldroot;scorer.space=oldspace;sys.argv=oldargs
        with (root/'six_window_score_cases.tsv').open() as f:out=list(csv.DictReader(f,delimiter='\t'))
        self.assertEqual(len(out),71*len(scorer.MODELS))
        self.assertTrue(all(r['status']=='incomplete_support' and not r['prediction'] for r in out if r['sample']==ids[0]))

if __name__=='__main__':unittest.main()
