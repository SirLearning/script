#!/usr/bin/env python3
"""Re-export a small fixed sample/site subset from PGEN and compare hardcalls."""
import csv
import gzip
import json
from pathlib import Path
import subprocess

from extract_multiregion_first import PLINK, PREV, RUN, SOURCE, sha, source_stats

ROOT=RUN/'ibd/chr1A_official_v1'


def main():
    spot=ROOT/'pgen_spotcheck'
    if spot.exists() or spot.is_symlink(): raise FileExistsError('Fresh spot-check directory required')
    plan=PREV/'painting/projection_full_v3/plan.json'
    if sha(plan)!='dc9f60cd1254372a553991594bc995a823792440e4cf88545fca21b43ec4ae56':
        raise ValueError('Prior PGEN provenance plan changed')
    prior=json.loads(plan.read_text()); source_stats(prior)
    with (RUN/'painting/chr1A_lr24.markers.tsv').open(newline='') as f:
        markers=list(csv.DictReader(f,delimiter='\t'))
    with (RUN/'design_v2/roster.tsv').open(newline='') as f:
        roster=list(csv.DictReader(f,delimiter='\t'))
    donors=sorted(r['sample'] for r in roster if r['role']=='LR_donor')
    others=sorted(r['sample'] for r in roster if r['role']!='LR_donor')
    samples=donors[:3]+others[:3]
    selected=[markers[i*(len(markers)-1)//15] for i in range(16)]
    if len(set(samples))!=6 or len({r['id'] for r in selected})!=16:
        raise ValueError('Nonunique spot-check sample/marker')
    spot.mkdir()
    with (spot/'samples.keep').open('x') as f:
        f.write('#IID\n'); f.writelines(s+'\n' for s in samples)
    with (spot/'markers.txt').open('x') as f:
        f.writelines(r['id']+'\n' for r in selected)
    command=[PLINK,'--pfile',str(SOURCE),'--allow-extra-chr','--keep',str(spot/'samples.keep'),
             '--extract',str(spot/'markers.txt'),'--export','vcf','bgz','--threads','2','--memory','6000','--out',str(spot/'direct')]
    with (spot/'direct.stdout').open('x') as f:
        result=subprocess.run(['/usr/bin/time','-v']+command,cwd=RUN,stdout=f,stderr=subprocess.STDOUT)
    if result.returncode: raise RuntimeError(f'PLINK exit {result.returncode}; partial outputs retained')
    source_stats(prior)
    expected={}
    wanted={r['id'] for r in selected}
    with gzip.open(ROOT/'all129.vcf.gz','rt') as f:
        for line in f:
            if line.startswith('#CHROM\t'):
                header=line.rstrip('\n').split('\t')[9:]; idx={x:i for i,x in enumerate(header)}
            elif not line.startswith('#'):
                r=line.rstrip('\n').split('\t')
                if r[2] in wanted: expected[r[2]]=(tuple(r[:5]),{s:r[9+idx[s]] for s in samples})
    observed={}
    with gzip.open(spot/'direct.vcf.gz','rt') as f:
        for line in f:
            if line.startswith('#CHROM\t'):
                header=line.rstrip('\n').split('\t')[9:]; idx={x:i for i,x in enumerate(header)}
                if set(header)!=set(samples): raise ValueError('Spot-check samples differ')
            elif not line.startswith('#'):
                r=line.rstrip('\n').split('\t'); observed[r[2]]=(tuple(r[:5]),{s:r[9+idx[s]] for s in samples})
    if set(expected)!=wanted or observed!=expected: raise ValueError('Spot-check alleles or GT mismatch')
    with (spot/'complete.json').open('x') as f:
        json.dump({'samples':samples,'marker_ids':sorted(wanted),'sites':16,'gt_comparisons':96,'command':command,
                   'status':'passed','limits':'Separate direct PGEN export uses the same PLINK software; not an independent implementation.'},f,indent=2)
        f.write('\n')
    print('Verified 16 markers x 6 samples = 96 direct PGEN hardcalls',flush=True)


if __name__=='__main__': main()
