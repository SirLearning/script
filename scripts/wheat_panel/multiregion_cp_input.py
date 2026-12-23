#!/usr/bin/env python3
"""Prepare blind haploid CP inputs, without executing ChromoPainter."""
import argparse
import bisect
import csv
import gzip
import json
from pathlib import Path
from inventory import sha256, table
from multiregion_basis import PAINT, PLAN, PLAN_HASH, MAP, MAP_HASH, VCF, space

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--basis',required=True,choices=('lr24','cl12','joint12_12','study6_6'))
    p.add_argument('--vcf-sha256',required=True)
    a=p.parse_args(); b=a.basis
    summary_path=PAINT/'chr1A_basis.summary.json'; summary=json.loads(summary_path.read_text()); freeze=json.loads(PLAN.read_text())
    for path,expected in ((PLAN,PLAN_HASH),(MAP,MAP_HASH),(VCF,a.vcf_sha256)):
        if sha256(path)!=expected: raise ValueError('Changed input: '+str(path))
    for path,expected in summary['input_sha256'].items():
        if sha256(Path(path))!=expected: raise ValueError('Changed basis input: '+path)
    if not summary['bases'][b]['pass']: raise ValueError('Basis did not pass site/map gates')
    markers=PAINT/f'chr1A_{b}.markers.tsv'; callpath=PAINT/'chr1A_basis.callability_blind.tsv'
    if sha256(markers)!=summary['bases'][b]['marker_sha256'] or sha256(callpath)!=summary['callability_sha256']: raise ValueError('Basis output hash mismatch')
    rows=table(markers); keys=[(r['chrom'],r['pos'],r['id'],r['ref'],r['alt']) for r in rows]
    if len(keys)!=summary['bases'][b]['counts']['retained'] or len(keys)!=len(set(keys)): raise ValueError('Duplicate or missing basis rows')
    calls={r['sample']:r for r in table(callpath) if r['basis']==b}
    ids=freeze['all_ids_ordered']; donors=freeze['bases'][b]
    if set(calls)!=set(ids) or any(calls[x]['eligible_ge_0.5']!='true' for x in donors): raise ValueError('Invalid callability inventory or donor')
    recipients=[x for x in ids if x not in donors and calls[x]['eligible_ge_0.5']=='true']
    names=donors+recipients; seq={x:bytearray() for x in names}; wanted=set(keys); seen=[]; header=None
    with gzip.open(VCF,'rt') as f:
        for line in f:
            if line.startswith('#CHROM'):
                if header is not None: raise ValueError('Repeated header')
                header=line.rstrip('\n').split('\t')[9:]
                if len(header)!=129 or len(set(header))!=129 or set(header)!=set(ids): raise ValueError('Sample inventory changed')
                ix={x:i+9 for i,x in enumerate(header)}
            elif not line.startswith('#'):
                r=line.rstrip('\n').split('\t'); key=tuple(r[:5])
                if key not in wanted: continue
                if header is None or len(r)!=138 or r[8]!='GT': raise ValueError('Malformed basis row')
                seen.append(key)
                for iid in names:
                    gt=r[ix[iid]]
                    if gt not in ('0/0','1/1','0/1','1/0','./.'): raise ValueError('Invalid genotype')
                    seq[iid].append(ord(gt[0]) if gt in ('0/0','1/1') else ord('9'))
    if seen!=keys or any(57 in seq[i] for i in donors): raise ValueError('Basis order/complete donor mismatch')
    raw=[r.split() for r in MAP.read_text().splitlines() if r.strip()]
    if any(len(x)!=4 or x[0]!='chr1A' for x in raw): raise ValueError('Invalid map chromosome')
    pos=[int(x[3]) for x in raw]; cms=[float(x[2]) for x in raw]; sites=[int(k[1]) for k in keys]
    cm=[]
    for bp in sites:
        i=min(bisect.bisect_right(pos,bp)-1,len(pos)-2)
        if i<0 or bp>pos[-1]: raise ValueError('Unbracketed site')
        cm.append(cms[i]+(cms[i+1]-cms[i])*(bp-pos[i])/(pos[i+1]-pos[i]))
    paths={ext:PAINT/f'chr1A_{b}.{ext}' for ext in ('phase','ids','donors','rec','blind_manifest.tsv','cp_input.json')}
    if any(x.exists() or x.is_symlink() for x in paths.values()): raise FileExistsError('Fresh output prefix required')
    space()
    with paths['phase'].open('x') as f:
        f.write(f'{len(names)}\n{len(sites)}\nP '+' '.join(map(str,sites))+'\n')
        for iid in names: f.write(seq[iid].decode('ascii')+'\n')
    space()
    with paths['ids'].open('x') as f:
        for iid in names: f.write(f'{iid}\t{iid}\t1\n')
    with paths['donors'].open('x') as f:
        for iid in names: f.write(f'{iid}\t{"D" if iid in donors else "R"}\n')
    rates=[]
    with paths['rec'].open('x') as f:
        f.write('start.pos recom.rate.perbp\n')
        for i,bp in enumerate(sites):
            rate=(cm[i+1]-cm[i])/(100*(sites[i+1]-bp)) if i+1<len(sites) else 0
            rates.append(rate); f.write(f'{bp}\t{rate:.12g}\n')
    with paths['blind_manifest.tsv'].open('x',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n'); w.writerow(['sample','donor','eligible','homozygous_fraction'])
        for iid in ids: w.writerow([iid,str(iid in donors).lower(),calls[iid]['eligible_ge_0.5'],calls[iid]['fraction']])
    added=sum(max(0,1e-15-r)*(sites[i+1]-sites[i])*100 for i,r in enumerate(rates[:-1]))
    with paths['cp_input.json'].open('x') as f:
        json.dump({'basis':b,'donors':len(donors),'recipients':len(recipients),'abstentions':len(ids)-len(names),'sites':len(sites),'zero_or_floored_rate_intervals':sum(x<=1e-15 for x in rates[:-1]),'floor_added_cm':added,'input_sha256':{str(x):sha256(x) for x in (PLAN,MAP,VCF,summary_path,markers,callpath)},'output_sha256':{str(x):sha256(x) for key,x in paths.items() if key!='cp_input.json'},'limitations':'Only preparation; CP has not been run. Missing and heterozygous recipients are 9; donor-only site basis; case labels withheld.'},f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'basis':b,'donors':len(donors),'eligible_recipients':len(recipients),'sites':len(sites),'abstentions':len(ids)-len(names)}))

if __name__=='__main__': main()
