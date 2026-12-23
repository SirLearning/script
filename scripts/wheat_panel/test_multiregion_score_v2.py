#!/usr/bin/env python3
"""Synthetic tests only; these inputs are not real sample labels."""
import copy
import csv
import hashlib
import json
import pathlib
import sys
import tempfile
import unittest
import multiregion_score_locked_v2 as scorer
from multiregion_score_locked_v2 import unique_rows, validate_cases

class ScoreTest(unittest.TestCase):
    def fixture(self):
        ids=[f'fake_{i}' for i in range(71)]
        roster={i:{'sample':i} for i in ids}
        blind={i:{'sample':i,'status':'scored'} for i in ids}
        sensitivity={i:{'sample':i,'status':'complete','valid_loo':'22'} for i in ids}
        calls={i:{'sample':i,'fraction':'0.9','eligible_ge_0.5':'true'} for i in ids}
        return ids,roster,blind,sensitivity,calls

    def test_full_synthetic_and_low_call_retained(self):
        ids,roster,blind,sens,calls=self.fixture()
        calls[ids[0]]={'sample':ids[0],'fraction':'0.49','eligible_ge_0.5':'false'}
        sens[ids[0]]={'sample':ids[0],'status':'missing_or_low_callability','valid_loo':'0'}
        del blind[ids[0]]
        validate_cases(ids,roster,blind,sens,calls)
        self.assertEqual(len(ids),71)

    def test_reject_duplicate_id(self):
        with self.assertRaises(ValueError): unique_rows([{'sample':'x'},{'sample':'x'}],'test')

    def test_missing_or_invalid_loo_rejected(self):
        ids,roster,blind,sens,calls=self.fixture()
        bad=copy.deepcopy(sens);del bad[ids[0]]
        with self.assertRaises(ValueError): validate_cases(ids,roster,blind,bad,calls)
        bad=copy.deepcopy(sens);bad[ids[0]]['valid_loo']='21'
        with self.assertRaises(ValueError): validate_cases(ids,roster,blind,bad,calls)

    def test_reject_low_call_status_mismatch(self):
        ids,roster,blind,sens,calls=self.fixture()
        calls[ids[0]]['fraction']='0.1'
        with self.assertRaises(ValueError): validate_cases(ids,roster,blind,sens,calls)

    def test_end_to_end_71_synthetic_labels(self):
        root=pathlib.Path(tempfile.mkdtemp(prefix='synthetic_score_'))
        ids,roster,blind,sens,calls=self.fixture()
        low=ids[0]; calls[low]={'sample':low,'fraction':'0.49','eligible_ge_0.5':'false'}
        sens[low]={'sample':low,'status':'missing_or_low_callability','valid_loo':'0'}
        del blind[low]
        for r in roster.values():
            r.update(component_05=r['sample'],role='component_holdout',type='LR',area='Europe',study='synthetic',prior_1A_projected='false',component_prior_1A_projected='false',prior_128='false',prior_train32='false',prior_regional69='false')
        for r in blind.values(): r.update({k:('1' if k=='Europe' else '0') for k in scorer.REGIONS})
        for r in calls.values(): r['basis']='lr24'
        def table(name,rows):
            path=root/name
            with path.open('x',newline='') as f:
                w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
            return path
        paths={'roster':table('roster.tsv',list(roster.values())),'blind':table('blind.tsv',list(blind.values())),'sensitivity_path':table('sens.tsv',list(sens.values())),'callability':table('calls.tsv',list(calls.values())),'freeze':root/'freeze.json'}
        paths['freeze'].write_text(json.dumps({'blind_holdout_ids':ids,'reference_metadata':{f'train_{k}':{'role':'LR_surrogate','area':k,'study':'synthetic'} for k in scorer.REGIONS}}))
        digest=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
        lock=root/'chr1A_score_lock_v2.json'
        lock.write_text(json.dumps({**{k:str(v) for k,v in paths.items()},'input_sha256':{str(p):digest(p) for p in paths.values()},'sensitivity_description':'synthetic'}))
        old_root,old_space,old_argv=scorer.PAINT,scorer.space,sys.argv
        try:
            scorer.PAINT=root;scorer.space=lambda reserve:None;sys.argv=['synthetic','--lock-sha256',digest(lock)]
            scorer.main()
        finally:
            scorer.PAINT=old_root;scorer.space=old_space;sys.argv=old_argv
        with (root/'chr1A_score_v2_cases.tsv').open() as f: output=list(csv.DictReader(f,delimiter='\t'))
        self.assertEqual(len(output),71)
        self.assertEqual(sum(x['status']=='low_callability' for x in output),1)
        self.assertEqual(next(x for x in output if x['sample']==low)['loo_valid'],'0')

if __name__=='__main__': unittest.main()
