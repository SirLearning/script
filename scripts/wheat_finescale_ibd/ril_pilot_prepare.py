#!/usr/bin/env python3
"""Prepare frozen RIL caller and withheld sets without reading final genotypes."""
import collections
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import zipfile

from ril_freeze import RUN, ARCHIVE, ARCHIVE_SHA, block_role

FROZEN = 'f85d7137cb3f600e1c24b55a9d28c8181444aefa1d980213c8db162b603bd3c1'
TRANSFER = 'e10aba9e759bb85bcda6549a28fe0aac713793414be088efdc3c293477334521'
CHROMS = ('1A', '1B', '1D', '3B')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def select_rows(rows):
    counts = collections.Counter((r[0], r[1]) for r in rows)
    names = collections.Counter(r[2] for r in rows)
    return sorted((r for r in rows if counts[(r[0], r[1])] == 1 and names[r[2]] == 1), key=lambda r: r[1])


def main():
    if Path.cwd().resolve() != RUN.resolve(): raise RuntimeError('Wrong run cwd')
    if shutil.disk_usage(RUN).free < 2**40: raise RuntimeError('Free space floor')
    freeze, transfer = RUN/'ril/freeze.json', RUN/'ril/transfer_protocol.json'
    if sha(freeze) != FROZEN or sha(transfer) != TRANSFER or sha(ARCHIVE) != ARCHIVE_SHA: raise ValueError('Pinned source changed')
    plan = json.loads(freeze.read_text()); groups = plan['groups']; allowed = groups['development'] + groups['tune']
    if len(set(allowed)) != 64 or set(allowed) & set(groups['final']): raise ValueError('Invalid sample partitions')
    out = RUN/'ril/pilot_v1'; os.mkdir(out)
    by_chr = {c: [] for c in CHROMS}
    with zipfile.ZipFile(ARCHIVE) as archive, archive.open('csre_genotyping.txt') as raw:
        import io
        reader = csv.reader(io.TextIOWrapper(raw, encoding='utf-8', newline=''), delimiter='\t')
        header = next(reader)
        if header[:5] != ['population', 'chr', 'region', 'SNP', 'posSNP'] or len(header) != 411 or len(set(header[5:])) != 406: raise ValueError('Header mismatch')
        indices = [header.index(i) for i in allowed]
        for row in reader:
            if len(row) != 411: raise ValueError('Malformed row')
            if row[1] not in by_chr: continue
            if row[0] != 'CsRe' or not row[4].isdigit() or int(row[4]) < 1 or not row[3]: raise ValueError('Invalid marker')
            states = tuple(row[i] for i in indices)
            if set(states) - {'A', 'B', '-'}: raise ValueError('Invalid parental state')
            by_chr[row[1]].append((row[1], int(row[4]), row[3], states))
    ledger = []
    for chrom in CHROMS:
        rows = select_rows(by_chr[chrom]); rejected = len(by_chr[chrom]) - len(rows)
        for width in (2_000_000, 5_000_000):
            inp = [r for r in rows if block_role(r[1],width) == 'input' and {'A','B'} <= set(r[3][:32])]
            held = [r for r in rows if block_role(r[1],width) == 'withheld']
            prefix = out/f'chr{chrom}_{width//1_000_000}Mb'
            with gzip.open(str(prefix)+'.vcf.gz','xt') as v:
                v.write('##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Abstract parental state, not nucleotide alleles">\n')
                v.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(allowed)+'\n')
                for _, bp, marker, states in inp:
                    g = {'A':'0/0','B':'1/1','-':'./.'}
                    v.write('\t'.join([f'chr{chrom}',str(bp),marker,'A','C','.','PASS','.','GT']+[g[s] for s in states])+'\n')
            with gzip.open(str(prefix)+'.withheld.tsv.gz','wt') as f:
                f.write('chrom\tbp\tid\t'+'\t'.join(groups['tune'])+'\n')
                for _,bp,marker,states in held:
                    f.write('\t'.join([chrom,str(bp),marker,*states[32:]])+'\n')
            ledger.append({'chromosome':chrom,'block_bp':width,'source_rows':len(by_chr[chrom]),'duplicate_rows_excluded':rejected,'input_sites':len(inp),'withheld_sites':len(held),'input_sha256':sha(Path(str(prefix)+'.vcf.gz')),'withheld_sha256':sha(Path(str(prefix)+'.withheld.tsv.gz'))})
    with (out/'prepare.json').open('x') as f:
        json.dump({'source_sha256':ARCHIVE_SHA,'freeze_sha256':FROZEN,'transfer_sha256':TRANSFER,'pilot_samples':64,'tune_samples':32,'rows':ledger,'status':'prepared; caller and independent input audit pending'},f,indent=2); f.write('\n')
    print(json.dumps(ledger),flush=True)


if __name__ == '__main__': main()
