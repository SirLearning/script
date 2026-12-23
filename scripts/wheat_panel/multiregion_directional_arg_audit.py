#!/usr/bin/env python3
"""Audit previous fixed directional -f arguments against actual matrix rows."""
import csv
import json
import re
import shlex
from pathlib import Path
from inventory import sha256
from multiregion_basis import PAINT
from multiregion_lr24_cp import space

BASE=PAINT.parent.parent

def atoi(s):
    m=re.match(r'^\s*([+-]?\d+)',s)
    return int(m.group(1)) if m else 0

def main():
    root=BASE/'51run_finescale_ibd_multichrom/painting'
    statuses=[root/'projection_batch_128/batch_cp_run.status.json', *sorted((root/'projection_full_v3').glob('batch_*/batch_cp_run.status.json')), PAINT/'chr1A_lr24_fixed.status.json']
    entries=[]
    for p in statuses:
        data=json.loads(p.read_text()); entries.append((str(p),data.get('command',data.get('argv'))))
    bench=root/'projection_bench_1A/benchmark_cp.stdout'; txt=bench.read_text()
    m=re.search(r'Command being timed: "([^\n]+)"',txt)
    if not m: raise ValueError('Missing benchmark command')
    entries.append((str(bench),shlex.split(m.group(1))))
    old=BASE/'44run_finescale_ibd_pilot/panel/cp_train32'
    for sg in 'ABD':
        path=old/f'lr_to_cl_chr1{sg}.stdout'; lines=path.read_text().splitlines()
        end=lines.index('Assigning parameters from command line')
        entries.append((str(path),lines[1:end]))
    rows=[]
    for source,argv in entries:
        if not argv or '-f' not in argv or '-o' not in argv: raise ValueError('Missing -f or output '+source)
        i=argv.index('-f'); raw=argv[i+2:i+4]; config=Path(argv[i+1]);prefix=Path(argv[argv.index('-o')+1]); matrix=Path(str(prefix)+'.chunkcounts.out')
        if len(raw)!=2 or not config.is_file() or not matrix.is_file(): raise ValueError('Missing artifacts '+source)
        labels=[x.split() for x in config.read_text().splitlines()]; donors=[x[0] for x in labels if len(x)==2 and x[1]=='D'];recipients=[x[0] for x in labels if len(x)==2 and x[1]=='R']
        with matrix.open() as f:
            header=f.readline().split();data=[line.split() for line in f]
        observed=[x[0] for x in data]
        if header!=['Recipient']+donors or len(observed)!=len(set(observed)) or set(observed)!=set(recipients): raise ValueError('Matrix/recipient mismatch '+source)
        rows.append({'source':source,'f_next_1':raw[0],'f_next_2':raw[1],'parsed_start':atoi(raw[0]),'parsed_end':atoi(raw[1]),'donors':len(donors),'expected_recipients':len(recipients),'actual_recipients':len(observed),'matrix_sha256':sha256(matrix),'config_sha256':sha256(config),'full_recipient_set_matches':'true'})
    out=PAINT/'directional_fixed_arg_audit.tsv';summary=PAINT/'directional_fixed_arg_audit.json'
    if any(x.exists() or x.is_symlink() for x in (out,summary)): raise FileExistsError('Fresh audit output required')
    space(32*1024**2)
    with out.open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
    with summary.open('x') as f:
        json.dump({'audited_runs':len(rows),'implicit_zero_zero':sum(x['parsed_start']==x['parsed_end']==0 for x in rows),'all_exact_recipient_sets':all(x['full_recipient_set_matches']=='true' for x in rows),'audit_sha256':sha256(out),'limits':'Full output rows match planned recipient IDs; implicit atoi(0,0) depends on specific prior argument order. This does not prove numerical equivalence to corrected syntax; fixed replay is planned.'},f,indent=2);f.write('\n')
    print(json.dumps({'audited':len(rows),'implicit_zero_zero':sum(x['parsed_start']==x['parsed_end']==0 for x in rows)}))

if __name__=='__main__':main()
