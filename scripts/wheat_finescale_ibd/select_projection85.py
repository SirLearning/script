#!/usr/bin/env python3
"""Preserve original GTs at the frozen 85-line training-only marker basis."""
import collections
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re

RUN = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom')
SOURCE = RUN / 'painting/projection_bench_1A'
OUT = RUN / 'ibd/benchmark85'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, default=SOURCE)
    parser.add_argument('--out', type=Path, default=OUT)
    parser.add_argument('--samples', type=Path, default=SOURCE / 'samples.tsv')
    args = parser.parse_args()
    vcf = args.source / 'raw.vcf.gz'
    marker_path = args.source / 'training_basis_v2.markers.tsv'
    sample_path = args.samples
    summary = json.loads((args.source / 'training_basis_v2.summary.json').read_text())
    for path, bucket in ((vcf, 'input_sha256'), (sample_path, 'input_sha256'), (marker_path, 'outputs_sha256')):
        if sha(path) != summary[bucket].get(str(path)):
            raise ValueError(f'Frozen hash mismatch: {path}')
    if summary['training_site_gate_pass'] is not True or summary['spacing_le_2mb_2cm'] is not True:
        raise ValueError('Training basis gate failed')
    with sample_path.open(newline='') as f:
        samples = list(csv.DictReader(f, delimiter='\t'))
    by_id = {r['sample']: r for r in samples}
    donors = [r for r in samples if r['role'] == 'backbone']
    targets = [r for r in samples if r['role'] in ('surrogate', 'holdout')]
    if len(samples) != 85 or len(by_id) != 85 or len(donors) != 8 or len(targets) != 77:
        raise ValueError('Unexpected frozen panel')
    with marker_path.open(newline='') as f:
        markers = list(csv.DictReader(f, delimiter='\t'))
    keys = [(r['chrom'], r['pos'], r['id'], r['ref'], r['alt']) for r in markers]
    if len(keys) != summary['counts']['retained'] or len(keys) < 100 or len(set(keys)) != len(keys) or len({(x[0], x[1]) for x in keys}) != len(keys):
        raise ValueError('Unexpected or ambiguous marker basis')
    selected = set(keys)
    files = [args.out / x for x in ('basis_unphased.vcf.gz', 'pair_callability.tsv', 'selection.complete.json')]
    if any(x.exists() or x.is_symlink() for x in files):
        raise FileExistsError('Output exists')
    observed, header = [], None
    counts = collections.defaultdict(lambda: [0, 0])
    with gzip.open(vcf, 'rt') as inp, files[0].open('xb') as raw:
        with gzip.GzipFile(fileobj=raw, mode='wb', mtime=0) as out:
            for line in inp:
                if line.startswith('#CHROM\t'):
                    if header is not None:
                        raise ValueError('Repeated VCF header')
                    header = line.rstrip('\n').split('\t')[9:]
                    if len(header) != 85 or len(set(header)) != 85 or set(header) != set(by_id):
                        raise ValueError('VCF sample mismatch')
                    indices = {name: i for i, name in enumerate(header)}
                if line.startswith('#'):
                    out.write(line.encode())
                    continue
                fields = line.rstrip('\n').split('\t')
                if header is None or len(fields) != 94:
                    raise ValueError('Invalid VCF record width/header')
                key = tuple(fields[:5])
                if key not in selected:
                    continue
                gt_index = fields[8].split(':').index('GT')
                calls = [cell.split(':')[gt_index] for cell in fields[9:]]
                if any(not re.fullmatch(r'[01.][/|][01.]', gt) for gt in calls):
                    raise ValueError(f'Invalid diploid biallelic GT at {key}')
                for t in targets:
                    a = calls[indices[t['sample']]]
                    for d in donors:
                        b = calls[indices[d['sample']]]
                        c = counts[(t['sample'], d['sample'])]
                        c[0] += '.' not in a and '.' not in b
                        c[1] += a in ('0/0', '1/1', '0|0', '1|1') and b in ('0/0', '1/1', '0|0', '1|1')
                observed.append(key)
                out.write(line.encode())
    if header is None or observed != keys:
        raise ValueError('Marker identity, allele orientation or order mismatch')
    with files[1].open('x', newline='') as f:
        fields = ['target', 'role', 'target_area', 'donor', 'donor_area', 'same_component', 'sites', 'joint_called', 'joint_homozygous']
        writer = csv.DictWriter(f, fieldnames=fields, delimiter='\t')
        writer.writeheader()
        for t in targets:
            for d in donors:
                called, homo = counts[(t['sample'], d['sample'])]
                writer.writerow({'target': t['sample'], 'role': t['role'], 'target_area': t['area'], 'donor': d['sample'],
                                 'donor_area': d['area'], 'same_component': t['component'] == d['component'],
                                 'sites': len(keys), 'joint_called': called, 'joint_homozygous': homo})
    with files[2].open('x') as f:
        json.dump({'samples': 85, 'backbone': 8, 'surrogates': 8, 'previously_evaluated_holdouts': 69,
                   'sites': len(keys), 'raw_sha256': sha(vcf), 'basis_sha256': sha(marker_path),
                   'sample_sha256': sha(sample_path), 'gt_policy': 'original GT fields retained unchanged',
                   'status': 'selection and pair callability complete'}, f, indent=2)
        f.write('\n')
    print(f'85 samples, {len(keys)} SNPs; 616 target-donor callability pairs', flush=True)


if __name__ == '__main__':
    main()
