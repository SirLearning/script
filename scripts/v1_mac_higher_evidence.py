"""Decode sampled higher-MAC BED sites and query same-source GT/AD/GL."""

import argparse
import csv
import subprocess
from pathlib import Path

import numpy as np


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--frame', type=Path, required=True)
    parser.add_argument('--bed-prefix', type=Path, required=True)
    parser.add_argument('--vcf', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    final_root = Path('/data/home/tusr1/01projects/vmap4/04runScreens/final/VCF').resolve()
    if args.vcf.resolve().parent != final_root or args.output.resolve().is_relative_to(final_root):
        raise ValueError('VCF must be in the final tree and outputs must be outside it')
    with args.frame.open() as f:
        frame = {r['id']: r for r in csv.DictReader(f, delimiter='\t')}
    prefix = str(args.bed_prefix)
    bim = [line.split() for line in open(prefix + '.bim')]
    samples = [line.split()[1] for line in open(prefix + '.fam')]
    if len(frame) != len(bim) or set(frame) != {r[1] for r in bim}:
        raise ValueError('Sampled IDs do not match BED')
    width = (len(samples) + 3) // 4
    with open(prefix + '.bed', 'rb') as f:
        if f.read(3) != b'\x6c\x1b\x01':
            raise ValueError('Not variant-major BED')
        raw = np.frombuffer(f.read(), dtype=np.uint8)
    if len(raw) != len(bim) * width:
        raise ValueError('BED length mismatch')
    packed = raw.reshape(len(bim), width)
    calls = np.stack([(packed >> shift) & 3 for shift in (0, 2, 4, 6)], axis=2)
    calls = calls.reshape(len(bim), -1)[:, :len(samples)]
    carriers = []
    for i, variant in enumerate(bim):
        row = frame[variant[1]]
        if (variant[0], variant[3], variant[5], variant[4]) != (row['chrom'], row['pos'], row['ref'], row['alt']):
            raise ValueError('BED allele key differs from sampling frame')
        het = calls[i] == 2
        hom = calls[i] == (3 if row['minor'] == row['ref'] else 0)
        if int(het.sum()) != int(row['h']) or int(hom.sum()) != int(row['r']):
            raise ValueError('BED genotype counts differ from sampling frame')
        for index in np.flatnonzero(het | hom):
            carriers.append((row, samples[index], '0/1' if het[index] else
                             ('0/0' if row['minor'] == row['ref'] else '1/1')))
    regions = args.output / 'higher_regions.tsv'
    with regions.open('x') as f:
        for row in sorted(frame.values(), key=lambda r: int(r['pos'])):
            f.write(f"{row['chrom']}\t{row['pos']}\t{row['pos']}\n")
    available = set(subprocess.run(['/data/home/tusr1/miniconda3/envs/stats/bin/bcftools', 'query', '-l',
                                    str(args.vcf)], text=True, capture_output=True, check=True).stdout.splitlines())
    wanted = sorted({sample for _, sample, _ in carriers} & available)
    sample_file = args.output / 'higher_samples.txt'
    with sample_file.open('x') as f:
        f.write('\n'.join(wanted) + '\n')
    command = ['/data/home/tusr1/miniconda3/envs/stats/bin/bcftools', 'query', '-R', str(regions),
               '-S', str(sample_file), '-f', '%CHROM\t%POS\t%REF\t%ALT[\t%SAMPLE=%GT:%AD:%GL]\n', str(args.vcf)]
    result = subprocess.run(command, text=True, capture_output=True, check=True)
    records = {}
    for line in result.stdout.splitlines():
        parts = line.split('\t')
        key = tuple(parts[:4])
        if key in records:
            raise ValueError('Duplicate VCF allele key')
        records[key] = dict(item.split('=', 1) for item in parts[4:])
    with (args.output / 'higher_format.tsv').open('x', newline='') as f:
        fields = ['stratum', 'id', 'chrom', 'pos', 'sample', 'ref', 'alt', 'minor', 'mac', 'h', 'r', 'c',
                  'probability', 'status', 'gt', 'expected_gt', 'gt_agrees', 'ad', 'gl',
                  'ad_total', 'minor_reads', 'minor_fraction']
        writer = csv.DictWriter(f, fieldnames=fields, delimiter='\t')
        writer.writeheader()
        for row, sample, expected_gt in carriers:
            value = records.get((row['chrom'], row['pos'], row['ref'], row['alt']), {}).get(sample)
            out = {k: row[k] for k in ('stratum', 'id', 'chrom', 'pos', 'ref', 'alt', 'minor', 'mac', 'h', 'r', 'c', 'probability')}
            out.update(sample=sample, expected_gt=expected_gt, status='matched' if value else 'missing_record_or_sample')
            if value:
                gt, ad, gl = value.split(':')
                out.update(gt=gt, ad=ad, gl=gl,
                           gt_agrees=sorted(gt.replace('|', '/').split('/')) == sorted(expected_gt.split('/')))
                try:
                    depths = [int(v) for v in ad.split(',')]
                    if len(depths) == 2 and sum(depths) > 0:
                        minor = depths[0] if row['minor'] == row['ref'] else depths[1]
                        out.update(ad_total=sum(depths), minor_reads=minor, minor_fraction=minor / sum(depths))
                except ValueError:
                    pass
            writer.writerow(out)


if __name__ == '__main__':
    main()
