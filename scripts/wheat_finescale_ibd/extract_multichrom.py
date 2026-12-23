#!/usr/bin/env python3
"""Extract one frozen 32-sample window, without call-rate or MAF filters."""
import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess

RUN = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom')
PREVIOUS = RUN.parent / '44run_finescale_ibd_pilot'
SOURCE = Path('/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v4_filtered')
PLINK = '/data/home/tusr1/miniconda3/envs/popstruct/bin/plink2'
PYTHON = '/data/home/tusr1/miniconda3/envs/stats/bin/python'
SLICER = Path(__file__).with_name('slice_planned_map.py')
PLAN_HASH = 'b590e1512033290b8715d29057b3f2e9688c307b3d5d18415f5d3744af4b997d'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('chromosome')
    args = parser.parse_args()
    chrom = args.chromosome
    plan_path = RUN / 'map_window_plan_v2.json'
    if hashlib.sha256(plan_path.read_bytes()).hexdigest() != PLAN_HASH:
        raise ValueError('Frozen plan hash mismatch')
    plan = json.loads(plan_path.read_text())
    rows = [r for r in plan['windows'] if r['chromosome'] == chrom and r['status'] == 'selected']
    if len(rows) != 1 or chrom == 'chr1A':
        raise ValueError('Expected a unique selected, not already extracted chromosome')
    w = rows[0]['window']
    prefix = RUN / 'genotypes' / (chrom + '_raw')
    export = RUN / 'genotypes' / (chrom + '_raw_vcf')
    map_path = RUN / 'maps' / (chrom + '.map')
    evidence = RUN / 'genotypes' / (chrom + '_extraction.json')
    paths = [map_path, Path(str(map_path) + '.json'), evidence]
    paths += [Path(str(prefix) + s) for s in ('.log', '.pgen', '.pvar', '.psam', '.stdout')]
    paths += [Path(str(export) + s) for s in ('.log', '.vcf.gz', '.stdout')]
    if any(p.exists() or p.is_symlink() for p in paths):
        raise FileExistsError('Output or partial output exists; preserve it and investigate')
    size = sum(os.stat(Path(root) / name, follow_symlinks=False).st_size
               for root, _, files in os.walk(RUN) for name in files)
    free = shutil.disk_usage(RUN).free
    if free < 1024**4 or size > 10 * 1024**3:
        raise RuntimeError(f'Disk guard: run bytes={size}, free bytes={free}')
    keep = PREVIOUS / 'panel/cp_train32/train32.keep'
    if hashlib.sha256(keep.read_bytes()).hexdigest() != '86da35f548f850881f0378d4c17c2e7f3b2feb18f33b5237bd828faf1d575e5f':
        raise ValueError('Frozen sample keep hash mismatch')
    with keep.open() as f:
        samples = [line.split()[-1] for line in f if line.strip() and not line.startswith('#')]
    if len(samples) != 32 or len(set(samples)) != 32:
        raise ValueError('Expected 32 distinct keep IDs')
    anchors = PREVIOUS / 'official_sources/csre_qc_v2' / (chrom + '.anchors.tsv')
    commands = [
        [PYTHON, '-B', str(SLICER), str(plan_path), str(anchors), chrom, str(map_path)],
        ['nice', '-n', '15', PLINK, '--pfile', str(SOURCE / (chrom + '.plink2')), '--allow-extra-chr', '--chr', chrom,
         '--from-bp', str(w['start_bp']), '--to-bp', str(w['end_bp']), '--keep', str(keep), '--snps-only', 'just-acgt',
         '--max-alleles', '2', '--make-pgen', '--threads', '2', '--memory', '8000', '--out', str(prefix)],
        ['nice', '-n', '15', PLINK, '--pfile', str(prefix), '--allow-extra-chr', '--export', 'vcf', 'bgz',
         '--threads', '2', '--memory', '8000', '--out', str(export)],
    ]
    subprocess.run(commands[0], check=True, cwd=RUN)
    for cmd, out in zip(commands[1:], [Path(str(prefix) + '.stdout'), Path(str(export) + '.stdout')]):
        if shutil.disk_usage(RUN).free < 1024**4:
            raise RuntimeError('Free space below 1 TiB')
        with out.open('x') as f:
            subprocess.run(cmd, check=True, cwd=RUN, stdout=f, stderr=subprocess.STDOUT)
    count = 0
    header = None
    with gzip.open(str(export) + '.vcf.gz', 'rt') as f:
        for line in f:
            if line.startswith('#CHROM\t'):
                if header is not None:
                    raise ValueError('Repeated VCF header')
                header = line.rstrip('\n').split('\t')[9:]
            elif not line.startswith('#'):
                count += 1
    if header is None or len(header) != 32 or set(header) != set(samples) or len(set(header)) != 32 or not count:
        raise ValueError('VCF sample/header or marker check failed')
    with evidence.open('x') as f:
        json.dump({'chromosome': chrom, 'plan_sha256': PLAN_HASH, 'keep_sha256': hashlib.sha256(keep.read_bytes()).hexdigest(),
                   'anchor_sha256': hashlib.sha256(anchors.read_bytes()).hexdigest(), 'sample_count': len(header),
                   'vcf_records': count, 'commands': commands, 'status': 'extraction complete; support gate pending'}, f, indent=2)
        f.write('\n')
    print(chrom, count, 'records; 32 samples; support gate pending', flush=True)


if __name__ == '__main__':
    main()
