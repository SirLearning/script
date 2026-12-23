"""Stream a second GT recount of MAC4 genotype composition and call rates."""

import argparse
import csv
import json
import sys
from collections import Counter, defaultdict

import numpy as np
import pandas as pd


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--samples', type=int, required=True)
    parser.add_argument('--expected', type=int, required=True)
    parser.add_argument('--summary', required=True)
    parser.add_argument('--windows', required=True)
    args = parser.parse_args()
    required = {'#CHROM', 'POS', 'ID', 'REF', 'ALT', 'HOM_REF_CT', 'HET_REF_ALT_CTS',
                'HOM_ALT1_CT', 'HAP_REF_CT', 'HAP_ALT_CTS', 'MISSING_CT'}
    header = sys.stdin.readline().rstrip('\n').split('\t')
    if args.samples <= 0 or len(set(header)) != len(header) or not required.issubset(header):
        raise ValueError('Invalid sample count or genotype-count header')
    totals = Counter()
    windows = defaultdict(Counter)
    chromosome = None
    n_total = 0
    for frame in pd.read_csv(sys.stdin, sep='\t', names=header, chunksize=500000,
                             dtype={'#CHROM': str, 'ID': str, 'REF': str, 'ALT': str},
                             keep_default_na=False):
        n_total += len(frame)
        chroms = frame['#CHROM'].unique()
        if len(chroms) != 1 or not chroms[0] or (chromosome is not None and chromosome != chroms[0]):
            raise ValueError('Unexpected chromosome')
        chromosome = chroms[0]
        pos = frame['POS'].to_numpy(dtype=np.int64)
        if (pos <= 0).any() or not frame['REF'].isin(list('ACGT')).all() or not frame['ALT'].isin(list('ACGT')).all():
            raise ValueError('Invalid position or SNP alleles')
        ref, het, alt, hapref, hapalt, missing = [frame[k].to_numpy(dtype=np.int64) for k in
            ('HOM_REF_CT', 'HET_REF_ALT_CTS', 'HOM_ALT1_CT', 'HAP_REF_CT', 'HAP_ALT_CTS', 'MISSING_CT')]
        if any((a < 0).any() for a in (ref, het, alt, hapref, hapalt, missing)):
            raise ValueError('Negative genotype count')
        if hapref.any() or hapalt.any() or ((ref + het + alt + missing) != args.samples).any():
            raise ValueError('Haploid calls or inconsistent genotype totals')
        ac, rc = 2 * alt + het, 2 * ref + het
        mac4 = np.minimum(ac, rc) == 4
        tied = ac == rc
        minor_hom = np.where(ac < rc, alt, ref)
        metrics = {'mac4_total': mac4}
        for tie, tie_label in ((False, 'oriented'), (True, 'tie')):
            for h, r in ((0, 2), (2, 1), (4, 0)):
                base = mac4 & (tied == tie) & (het == h) & (minor_hom == r)
                name = f'{tie_label}_h{h}r{r}'
                metrics[name] = base
                for rate in (80, 90, 95, 98):
                    metrics[f'{name}_call{rate}'] = base & (missing * 100 <= args.samples * (100 - rate))
        unique, group = np.unique((pos - 1) // 1000000, return_inverse=True)
        for name, values in metrics.items():
            totals[name] += int(values.sum())
            grouped = np.bincount(group, weights=values, minlength=len(unique)).astype(np.int64)
            for key, count in zip(unique, grouped):
                if count:
                    windows[int(key)][name] += int(count)
    if n_total != args.expected:
        raise ValueError(f'Expected {args.expected} sites, got {n_total}')
    names = sorted(totals)
    if totals['mac4_total'] != sum(totals[f'{tie}_h{h}r{r}'] for tie in ('oriented', 'tie')
                                  for h, r in ((0, 2), (2, 1), (4, 0))):
        raise ValueError('MAC4 composition does not partition total')
    totals['sites'] = n_total
    with open(args.summary, 'x') as out:
        json.dump(totals, out, sort_keys=True, indent=2)
        out.write('\n')
    with open(args.windows, 'x', newline='') as out:
        writer = csv.writer(out, delimiter='\t')
        writer.writerow(['chrom', 'start_0', 'end_0', *names])
        for key, counts in sorted(windows.items()):
            writer.writerow([chromosome, key * 1000000, (key + 1) * 1000000,
                             *(counts[name] for name in names)])


if __name__ == '__main__':
    main()
