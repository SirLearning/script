#!/usr/bin/env python3
"""Add explicit pairwise and all-model common-coverage accuracy denominators."""
import csv
from pathlib import Path
from inventory import sha256
from multiregion_basis import PAINT
from multiregion_lr24_cp import space

def main():
    source=PAINT/'six_window_comparison.tsv';out=PAINT/'six_window_comparison_accuracy.tsv'
    if out.exists() or out.is_symlink():raise FileExistsError('Fresh output required')
    with source.open(newline='') as f:rows=list(csv.DictReader(f,delimiter='\t'))
    for r in rows:
        n=int(r['common_with_proxy']);a=int(r['common_all_models'])
        r['common_proxy_accuracy']=int(r['common_proxy_correct'])/n if n else ''
        r['common_baseline_accuracy']=int(r['common_baseline_correct'])/n if n else ''
        r['all_common_model_accuracy']=int(r['all_common_model_correct'])/a if a else ''
    space(32*1024**2)
    with out.open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
    print('rows',len(rows),'source_sha256',sha256(source),'output_sha256',sha256(out))

if __name__=='__main__':main()
