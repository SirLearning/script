#!/usr/bin/env python3
"""Freeze four non-selected 16-RIL feasibility batches; do not inspect genotypes."""
import hashlib
import json
from pathlib import Path
from ril_freeze import RUN
from ril_pilot_prepare import sha, FROZEN, TRANSFER

PLAN='fabcac213246002c9907395f70b1bf38ce2a0d8fccf778b3ac2a510eff33847c'
BLOCKS='aa5e4d991921ee688caff38c3140e94186d91ec860165e253b86c9cb40ac4ea8'


def partition(groups):
    dev,tune,final=groups['development'],groups['tune'],set(groups['final'])
    if len(dev)!=32 or len(tune)!=32 or len(set(dev+tune))!=64 or final & set(dev+tune): raise ValueError('Invalid partitions')
    batches=[]
    for n in range(4):
        a=dev[8*n:8*n+8]; b=tune[8*n:8*n+8]
        pairs=[[b[i],b[i+1]] for i in range(0,8,2)]
        if pairs!=groups['tune_pairs'][4*n:4*n+4]: raise ValueError('Pair order mismatch')
        batches.append({'batch':n+1,'development':a,'tune':b,'tune_pairs':pairs})
    return batches


def main():
    if Path.cwd().resolve()!=RUN.resolve(): raise ValueError('Wrong cwd')
    checks=[(RUN/'ril/freeze.json',FROZEN),(RUN/'ril/transfer_protocol.json',TRANSFER),(RUN/'ril/hap_sensitivity_plan_v1.json',PLAN),(RUN/'ril/synopril_source_blocks_v1.tsv',BLOCKS)]
    if any(sha(p)!=h for p,h in checks): raise ValueError('Pinned input changed')
    parent=json.loads((RUN/'ril/freeze.json').read_text())
    doc={'status':'frozen_for_review_no_genotypes_read','parent_freeze_sha256':FROZEN,'map_plan_sha256':PLAN,'source_blocks_sha256':BLOCKS,'batches':partition(parent['groups']),'chromosomes':['1A','1B','1D','3B'],'masks_bp':[250000,500000],
         'rule':'Four consecutive batches from frozen shuffled development and tune lists, 8+8 each and four fixed within-tune pairs. Report all batches; no outcome-based panel selection.',
         'scope':'One final prespecified smaller-panel feasibility check. No other batch sizes or variants after a no-go without a new review; never read final RIL genotypes or chr6.',
         'gates':'Unchanged hap sensitivity source, marker, spacing, span, step and scoring gates; require complete homozygous input among all 16 in each batch. >=100 sites and >=2 cM actual span. No imputation or smoothing.',
         'outcomes':'All 219 source blocks per batch and scheme retained including source failures; count sites and report endpoints, span, gaps and reasons. Only independently reviewed eligible blocks can proceed to caller; no empty/unscorable=negative.'}
    p=RUN/'ril/ril16_feasibility_freeze_v1.json'
    with p.open('x') as s: json.dump(doc,s,indent=2); s.write('\n')
    print(hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)


if __name__=='__main__': main()
