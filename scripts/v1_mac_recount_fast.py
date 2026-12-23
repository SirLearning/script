"""Chunked equivalent of v1_mac_recount for large PLINK genotype reports."""

import argparse
import csv
import json
import sys
from collections import Counter, defaultdict

import numpy as np
import pandas as pd

from v1_mac_recount import metric_names


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--samples', type=int, required=True)
    parser.add_argument('--expected', type=int, required=True)
    parser.add_argument('--summary', required=True)
    parser.add_argument('--windows', required=True)
    args = parser.parse_args()
    if args.samples <= 0:
        raise ValueError('Sample count must be positive')
    required = ['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'HOM_REF_CT',
                'HET_REF_ALT_CTS', 'HOM_ALT1_CT', 'HAP_REF_CT',
                'HAP_ALT_CTS', 'MISSING_CT']
    header = sys.stdin.readline().rstrip('\n').split('\t')
    if len(set(header)) != len(header) or not set(required).issubset(header):
        raise ValueError('Missing or duplicate genotype-count columns')
    totals = Counter()
    windows = defaultdict(Counter)
    chromosome = None
    for frame in pd.read_csv(sys.stdin, sep='\t', names=header, chunksize=500000,
                             dtype={'#CHROM': str, 'ID': str, 'REF': str, 'ALT': str},
                             keep_default_na=False):
        n = len(frame)
        chroms = frame['#CHROM'].unique()
        if len(chroms) != 1 or not chroms[0] or (chromosome is not None and chroms[0] != chromosome):
            raise ValueError('Expected a single nonempty chromosome')
        chromosome = chroms[0]
        pos = frame['POS'].to_numpy(dtype=np.int64)
        if (pos <= 0).any() or not frame['REF'].isin(list('ACGT')).all() or not frame['ALT'].isin(list('ACGT')).all():
            raise ValueError('Invalid position or non-biallelic SNP')
        ref, het, alt, hapref, hapalt, missing = [frame[k].to_numpy(dtype=np.int64)
            for k in ('HOM_REF_CT', 'HET_REF_ALT_CTS', 'HOM_ALT1_CT', 'HAP_REF_CT', 'HAP_ALT_CTS', 'MISSING_CT')]
        if any((x < 0).any() for x in (ref, het, alt, hapref, hapalt, missing)):
            raise ValueError('Negative genotype count')
        called = ref + het + alt
        if hapref.any() or hapalt.any() or ((called + missing) != args.samples).any():
            raise ValueError('Haploid calls or inconsistent genotype total')
        valid = called > 0
        ac, an = het + 2 * alt, 2 * called
        mac = np.minimum(ac, an - ac)
        tie = valid & (ac * 2 == an)
        hom = np.where(ac * 2 < an, alt, ref)
        carriers = het + hom
        known = valid & ~tie
        metrics = {'sites': np.ones(n, dtype=bool), 'all_missing': ~valid,
                   'minor_ties': tie, 'carrier_estimable': known,
                   'c1_het': known & (carriers == 1) & (het == 1),
                   'c1_hom': known & (carriers == 1) & (hom == 1),
                   'mac2_one_hom': valid & (mac == 2) & (hom == 1) & (het == 0),
                   'mac2_two_het': valid & (mac == 2) & (hom == 0) & (het == 2)}
        for k in range(10):
            metrics[f'mac_{k}'] = valid & (mac == k)
        metrics['mac_10_plus'] = valid & (mac >= 10)
        for k in (1, 2, 3, 5, 10):
            metrics[f'mac_ge_{k}'] = valid & (mac >= k)
        for k in (2, 3, 5):
            metrics[f'carriers_ge_{k}'] = known & (carriers >= k)
        for num, den in ((1, 1000), (1, 100), (5, 100)):
            metrics[f'maf_ge_{num}_{den}'] = valid & (mac * den >= num * an)
        for t in (80, 90, 95, 98):
            passed = valid & (called * 100 >= args.samples * t)
            metrics[f'call_ge_{t}_sites'] = passed
            for k in (1, 2, 3, 5, 10):
                metrics[f'call_ge_{t}_mac_ge_{k}'] = passed & (mac >= k)
        unique, group = np.unique((pos - 1) // 1000000, return_inverse=True)
        for name, values in metrics.items():
            total = int(values.sum())
            if total:
                totals[name] += total
            by_window = np.bincount(group, weights=values, minlength=len(unique)).astype(np.int64)
            for key, count in zip(unique, by_window):
                if count:
                    windows[chromosome, int(key)][name] += int(count)
    if totals['sites'] != args.expected:
        raise ValueError(f"Expected {args.expected} sites, got {totals['sites']}")
    columns = metric_names()
    for key in columns:
        totals[key] += 0
    with open(args.summary, 'x', encoding='utf-8') as out:
        json.dump(totals, out, sort_keys=True, indent=2)
        out.write('\n')
    with open(args.windows, 'x', encoding='utf-8', newline='') as out:
        writer = csv.writer(out, delimiter='\t')
        writer.writerow(['chrom', 'start_0', 'end_0', *columns])
        for (chrom, window), counts in sorted(windows.items()):
            writer.writerow([chrom, window * 1000000, (window + 1) * 1000000,
                             *(counts[key] for key in columns)])


if __name__ == '__main__':
    main()
