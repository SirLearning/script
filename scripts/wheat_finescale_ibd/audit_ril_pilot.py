#!/usr/bin/env python3
"""Re-read the original source to audit frozen pilot rows and genotypes."""
import csv
import gzip
import io
import json
from pathlib import Path
import zipfile
from ril_freeze import RUN, ARCHIVE, block_role
from ril_pilot_prepare import sha, FROZEN, TRANSFER, CHROMS


def main():
    if Path.cwd().resolve() != RUN.resolve(): raise RuntimeError('Wrong cwd')
    root=RUN/'ril/pilot_v1'; prep=json.loads((root/'prepare.json').read_text())
    if sha(RUN/'ril/freeze.json') != FROZEN or sha(RUN/'ril/transfer_protocol.json') != TRANSFER: raise ValueError('Changed manifest')
    plan=json.loads((RUN/'ril/freeze.json').read_text()); samples=plan['groups']['development']+plan['groups']['tune']; observed={}; counts={}
    for item in prep['rows']:
        chrom=item['chromosome']; width=item['block_bp']; prefix=root/f'chr{chrom}_{width//1000000}Mb'
        if item['duplicate_rows_excluded'] != 0: raise ValueError('Requires explicit duplicate-source audit')
        vcf=Path(str(prefix)+'.vcf.gz'); held=Path(str(prefix)+'.withheld.tsv.gz')
        if sha(vcf)!=item['input_sha256'] or sha(held)!=item['withheld_sha256']: raise ValueError('Prepared file changed')
        records={}
        with gzip.open(vcf,'rt') as f:
            for line in f:
                if line.startswith('##'): continue
                row=line.rstrip('\n').split('\t')
                if line.startswith('#CHROM'):
                    if row[9:] != samples: raise ValueError('Incorrect VCF samples')
                else:
                    if len(row)!=73 or row[0]!=f'chr{chrom}' or row[3:5]!=['A','C']: raise ValueError('Invalid VCF')
                    key=(int(row[1]),row[2]);
                    if key in records: raise ValueError('Duplicate marker')
                    records[key]=('input',row[9:])
        with gzip.open(held,'rt') as f:
            reader=csv.reader(f,delimiter='\t'); header=next(reader)
            if header != ['chrom','bp','id']+plan['groups']['tune']: raise ValueError('Incorrect heldout samples')
            for row in reader:
                if len(row)!=35 or row[0]!=chrom: raise ValueError('Invalid heldout record')
                key=(int(row[1]),row[2]);
                if key in records: raise ValueError('Overlap or duplicate')
                records[key]=('withheld',row[3:])
        observed[(chrom,width)]=records; counts[(chrom,width)]=0
    with zipfile.ZipFile(ARCHIVE) as z, z.open('csre_genotyping.txt') as raw:
        reader=csv.reader(io.TextIOWrapper(raw,encoding='utf-8',newline=''),delimiter='\t'); header=next(reader); indices=[header.index(s) for s in samples]
        for row in reader:
            if row[1] not in CHROMS: continue
            chrom=row[1]; bp=int(row[4]); key=(bp,row[3]); states=[row[i] for i in indices]
            for width in (2000000,5000000):
                role=block_role(bp,width)
                if role=='input' and not {'A','B'} <= set(states[:32]): continue
                record=observed[(chrom,width)].pop(key,None)
                expected=[{'A':'0/0','B':'1/1','-':'./.'}[x] for x in states] if role=='input' else states[32:]
                if record != (role,expected): raise ValueError(f'Source mismatch {chrom}:{bp} {width}')
                counts[(chrom,width)]+=1
    if any(observed.values()): raise ValueError('Output markers not present in source')
    with (root/'audit.json').open('x') as f:
        json.dump({'status':'passed','comparisons':{f'{c}_{w}':n for (c,w),n in counts.items()},'final_samples_and_chr6':'not extracted or evaluated','limitations':'Source re-read by author, not independent experiment'},f,indent=2); f.write('\n')
    print('audit passed',counts,flush=True)


if __name__=='__main__': main()
