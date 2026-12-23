"""Compare cohort pilot variant keys with the original PVAR interval."""

import argparse
import csv
import hashlib
from itertools import zip_longest
from pathlib import Path


def keys(path, limit):
    with path.open() as f:
        for line in f:
            if line.startswith('#'):
                continue
            columns = line.rstrip('\n').split('\t')
            if int(columns[1]) > limit:
                break
            yield tuple(columns[:5])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--pilot', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--sensitivity', type=Path)
    args = parser.parse_args()
    with args.output.open('x', newline='') as out:
        writer = csv.writer(out, delimiter='\t')
        writer.writerow(['chrom', 'sites', 'sha256', 'identical_to_source'])
        for number in (1, 3, 5):
            chrom = f'chr{number:03}'
            files = [args.input / (chrom + '.plink2.pvar'),
                     args.pilot / (chrom + '.native.gcount'),
                     args.pilot / (chrom + '.common_aestivum.gcount')]
            if args.sensitivity:
                files += [args.sensitivity / f'{chrom}.{label}.gcount'
                          for label in ('canonical_one', 'landrace_equal', 'improved_equal')]
            digest = hashlib.sha256()
            count = 0
            for triplet in zip_longest(*(keys(path, 1000000) for path in files)):
                if triplet[0] is None or any(key != triplet[0] for key in triplet[1:]):
                    raise ValueError(f'{chrom}: variant key mismatch at {count + 1}')
                digest.update(('\t'.join(triplet[0]) + '\n').encode())
                count += 1
            writer.writerow([chrom, count, digest.hexdigest(), 'yes'])


if __name__ == '__main__':
    main()
