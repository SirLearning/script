"""Sample chr036 carrier sites and audit same-source scan3 GT/AD evidence."""

import argparse
import csv
import gzip
import json
import random
import subprocess
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--carriers', type=Path, required=True)
    parser.add_argument('--vcf', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--seed', type=int, default=20261219)
    parser.add_argument('--per-class', type=int, default=100)
    args = parser.parse_args()
    final_root = Path('/data/home/tusr1/01projects/vmap4/04runScreens/final/VCF').resolve()
    if args.vcf.resolve().parent != final_root or args.output.resolve().is_relative_to(final_root):
        raise ValueError('VCF must be in the final tree and outputs must be outside it')
    rng = random.Random(args.seed)
    classes = ('mac1_het', 'mac2_one_hom', 'mac2_two_het')
    reservoir = {name: [] for name in classes}
    counts = {name: 0 for name in classes}
    seen = {}
    with gzip.open(args.carriers, 'rt') as f:
        for row in csv.DictReader(f, delimiter='\t'):
            key = (row['chrom'], row['pos'], row['a2'], row['a1'])
            if row['id'] in seen:
                if seen[row['id']] != key:
                    raise ValueError('Variant ID maps to multiple allele keys')
                continue
            seen[row['id']] = key
            category = row['class']
            counts[category] += 1
            bucket = reservoir[category]
            if len(bucket) < args.per_class:
                bucket.append(row)
            else:
                index = rng.randrange(counts[category])
                if index < args.per_class:
                    bucket[index] = row
    selected = {row['id'] for bucket in reservoir.values() for row in bucket}
    chosen = []
    with gzip.open(args.carriers, 'rt') as f:
        for row in csv.DictReader(f, delimiter='\t'):
            if row['id'] in selected:
                chosen.append(row)
    chosen.sort(key=lambda r: (int(r['pos']), r['sample']))
    if any(counts[k] < args.per_class for k in classes):
        raise ValueError('Insufficient sites for fixed-size sampling')
    regions, sample_file = args.output / 'regions.tsv', args.output / 'samples.txt'
    with regions.open('x') as out:
        seen_regions = set()
        for row in chosen:
            key = (row['chrom'], row['pos'])
            if key not in seen_regions:
                out.write(f"{row['chrom']}\t{row['pos']}\t{row['pos']}\n")
                seen_regions.add(key)
    names = subprocess.run(['/data/home/tusr1/miniconda3/envs/stats/bin/bcftools', 'query', '-l', str(args.vcf)],
                           text=True, capture_output=True, check=True).stdout.splitlines()
    available = sorted({row['sample'] for row in chosen} & set(names))
    with sample_file.open('x') as out:
        out.write('\n'.join(available) + '\n')
    command = ['/data/home/tusr1/miniconda3/envs/stats/bin/bcftools', 'query', '-R', str(regions),
               '-S', str(sample_file), '-f', '%CHROM\t%POS\t%REF\t%ALT[\t%SAMPLE=%GT:%AD:%GL]\n', str(args.vcf)]
    result = subprocess.run(command, text=True, capture_output=True, check=True)
    records = {}
    for line in result.stdout.splitlines():
        parts = line.split('\t')
        key = (parts[0], parts[1], parts[2], parts[3])
        if key in records:
            raise ValueError('Duplicate VCF allele key')
        records[key] = dict(item.split('=', 1) for item in parts[4:])
    with (args.output / 'sampled_format.tsv').open('x', newline='') as out:
        fields = ['class', 'chrom', 'pos', 'id', 'sample', 'ref', 'alt', 'minor', 'sampling_probability',
                  'status', 'gt', 'expected_gt', 'gt_agrees', 'ad', 'gl', 'ad_total', 'minor_reads', 'minor_fraction']
        writer = csv.DictWriter(out, fieldnames=fields, delimiter='\t')
        writer.writeheader()
        for row in chosen:
            key = (row['chrom'], row['pos'], row['a2'], row['a1'])
            value = records.get(key, {}).get(row['sample'])
            result_row = {'class': row['class'], 'chrom': row['chrom'], 'pos': row['pos'], 'id': row['id'],
                          'sample': row['sample'], 'ref': row['a2'], 'alt': row['a1'], 'minor': row['minor_allele'],
                          'sampling_probability': args.per_class / counts[row['class']],
                          'status': 'matched' if value else 'missing_record_or_sample'}
            if value:
                gt, ad, gl = value.split(':')
                expected_gt = ('0/0' if row['minor_allele'] == row['a2'] else '1/1') if row['class'] == 'mac2_one_hom' else '0/1'
                observed = sorted(gt.replace('|', '/').split('/'))
                result_row.update(gt=gt, expected_gt=expected_gt,
                                  gt_agrees=observed == sorted(expected_gt.split('/')), ad=ad, gl=gl)
                try:
                    depth = [int(x) for x in ad.split(',')]
                    if len(depth) == 2 and sum(depth) > 0:
                        minor = depth[0] if row['minor_allele'] == row['a2'] else depth[1]
                        result_row.update(ad_total=sum(depth), minor_reads=minor, minor_fraction=minor / sum(depth))
                except ValueError:
                    pass
            writer.writerow(result_row)
    with (args.output / 'sampling.json').open('x') as out:
        json.dump({'seed': args.seed, 'per_class': args.per_class, 'frame_site_counts': counts,
                   'two_het_carrier_selection': 'both carriers',
                   'evidence': 'same-source scan3; not independent validation'}, out, indent=2)
        out.write('\n')


if __name__ == '__main__':
    main()
