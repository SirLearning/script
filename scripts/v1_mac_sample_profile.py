"""Locate one sample's burden across validated per-arm sample tables."""

import argparse
import csv
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--run', type=Path, required=True)
    parser.add_argument('--sample', required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    with (args.run / 'summary/manifest.tsv').open() as f:
        manifest = list(csv.DictReader(f, delimiter='\t'))
    metrics = ('mac1_het', 'mac2_one_hom_oriented', 'mac2_two_het_including_ties')
    with args.output.open('x', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['chrom', 'subgenome', 'sample', *metrics,
                         'arm_mac1_total', 'arm_mac2_one_hom_total'])
        for row in manifest:
            chrom = row['chrom']
            if row['source'] == 'empty_input':
                continue
            source = ('sample_corrected_validation' if chrom in ('chr000', 'chr036') else
                      'sample_corrected_chr043_retry' if chrom == 'chr043' else 'sample_corrected_full')
            with (args.run / source / (chrom + '.samples.tsv')).open() as table:
                data = list(csv.DictReader(table, delimiter='\t'))
            sample = [r for r in data if r['sample'] == args.sample]
            if len(sample) != 1:
                raise ValueError(f'{chrom}: sample missing or duplicated')
            writer.writerow([chrom, row['subgenome'], args.sample, *(sample[0][m] for m in metrics),
                             sum(int(r['mac1_het']) for r in data),
                             sum(int(r['mac2_one_hom_oriented']) for r in data)])


if __name__ == '__main__':
    main()
