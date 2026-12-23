"""Summarize PLINK 2 diploid genotype counts without trusting source INFO."""

import argparse
import csv
import json
import sys
from collections import Counter, defaultdict


def metric_names():
    names = ['sites', 'all_missing', 'minor_ties', 'carrier_estimable', 'c1_het',
             'c1_hom', 'mac2_one_hom', 'mac2_two_het', 'mac_10_plus']
    names += [f'mac_{k}' for k in range(10)]
    names += [f'mac_ge_{k}' for k in (1, 2, 3, 5, 10)]
    names += [f'carriers_ge_{k}' for k in (2, 3, 5)]
    names += [f'maf_ge_{a}_{b}' for a, b in ((1, 1000), (1, 100), (5, 100))]
    names += [f'call_ge_{t}_sites' for t in (80, 90, 95, 98)]
    names += [f'call_ge_{t}_mac_ge_{k}' for t in (80, 90, 95, 98) for k in (1, 2, 3, 5, 10)]
    return sorted(names)


def summarize(rows, n_samples):
    """Return count summaries, rejecting unexpected genotype representations."""
    if n_samples <= 0:
        raise ValueError('Sample count must be positive')
    totals = Counter()
    windows = defaultdict(Counter)
    for row in rows:
        if row['REF'] not in 'ACGT' or row['ALT'] not in 'ACGT' or len(row['REF']) != 1 or len(row['ALT']) != 1:
            raise ValueError('Expected biallelic single-nucleotide records')
        if int(row['POS']) <= 0:
            raise ValueError('Position must be positive')
        ref, het, alt, hapref, hapalt, missing = (
            int(row[name]) for name in ('HOM_REF_CT', 'HET_REF_ALT_CTS',
                                       'HOM_ALT1_CT', 'HAP_REF_CT',
                                       'HAP_ALT_CTS', 'MISSING_CT'))
        if min(ref, het, alt, hapref, hapalt, missing) < 0:
            raise ValueError('Negative genotype count')
        if hapref or hapalt or ref + het + alt + missing != n_samples:
            raise ValueError('Haploid calls or inconsistent genotype total')
        called = ref + het + alt
        counts = [totals, windows[(row['#CHROM'], (int(row['POS']) - 1) // 1000000)]]
        for acc in counts:
            acc['sites'] += 1
            if not called:
                acc['all_missing'] += 1
                continue
            ac, an = het + 2 * alt, 2 * called
            mac = min(ac, an - ac)
            tie = ac * 2 == an
            minor_hom = alt if ac * 2 < an else ref
            carriers = het + minor_hom
            acc[f'mac_{mac}' if mac < 10 else 'mac_10_plus'] += 1
            if tie:
                acc['minor_ties'] += 1
            else:
                acc['carrier_estimable'] += 1
                acc['c1_het'] += carriers == 1 and het == 1
                acc['c1_hom'] += carriers == 1 and minor_hom == 1
            for threshold in (1, 2, 3, 5, 10):
                acc[f'mac_ge_{threshold}'] += mac >= threshold
            for threshold in (2, 3, 5):
                acc[f'carriers_ge_{threshold}'] += not tie and carriers >= threshold
            for num, den in ((1, 1000), (1, 100), (5, 100)):
                acc[f'maf_ge_{num}_{den}'] += mac * den >= num * an
            if mac == 2:
                acc['mac2_one_hom'] += minor_hom == 1 and het == 0
                acc['mac2_two_het'] += minor_hom == 0 and het == 2
            for threshold in (80, 90, 95, 98):
                if called * 100 >= n_samples * threshold:
                    acc[f'call_ge_{threshold}_sites'] += 1
                    for k in (1, 2, 3, 5, 10):
                        acc[f'call_ge_{threshold}_mac_ge_{k}'] += mac >= k
    return totals, windows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--samples', type=int, required=True)
    parser.add_argument('--expected', type=int, required=True)
    parser.add_argument('--summary', required=True)
    parser.add_argument('--windows', required=True)
    args = parser.parse_args()
    reader = csv.DictReader(sys.stdin, delimiter='\t')
    required = {'#CHROM', 'POS', 'ID', 'REF', 'ALT', 'HOM_REF_CT',
                'HET_REF_ALT_CTS', 'HOM_ALT1_CT', 'HAP_REF_CT',
                'HAP_ALT_CTS', 'MISSING_CT'}
    if reader.fieldnames is None or not required.issubset(reader.fieldnames):
        raise ValueError('Missing required genotype-count columns')
    totals, windows = summarize(reader, args.samples)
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
