"""Summarize sampled same-source FORMAT evidence with explicit denominators."""

import argparse
import csv
import statistics
from collections import defaultdict
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--group-column', choices=('class', 'stratum'), required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    grouped = defaultdict(list)
    with args.input.open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            grouped[row[args.group_column]].append(row)
    with args.output.open('x', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['group', 'sites', 'carrier_observations', 'matched', 'gt_agree',
                         'valid_nonzero_ad', 'minor_reads_le1', 'median_ad_total', 'median_minor_fraction',
                         'het_observations', 'het_valid_ad', 'het_minor_le1', 'hom_observations',
                         'hom_valid_ad', 'hom_minor_le1', 'sites_all_carriers_valid',
                         'sites_all_minor_le1', 'sites_any_minor_ge2'])
        for group, rows in sorted(grouped.items()):
            valid = [r for r in rows if r['minor_reads'] != '']
            depths = [int(r['ad_total']) for r in valid]
            fractions = [float(r['minor_fraction']) for r in valid]
            het = [r for r in rows if r['expected_gt'] == '0/1']
            hom = [r for r in rows if r['expected_gt'] in ('0/0', '1/1')]
            by_site = defaultdict(list)
            for row in rows:
                by_site[row['id']].append(row)
            valid_sites = [v for v in by_site.values() if all(r['status'] == 'matched' and
                           r['gt_agrees'] == 'True' and r['minor_reads'] != '' for r in v)]
            writer.writerow([group, len({r['id'] for r in rows}), len(rows),
                             sum(r['status'] == 'matched' for r in rows),
                             sum(r['gt_agrees'] == 'True' for r in rows), len(valid),
                             sum(int(r['minor_reads']) <= 1 for r in valid),
                             statistics.median(depths) if depths else '',
                             statistics.median(fractions) if fractions else '',
                             len(het), sum(r['minor_reads'] != '' for r in het),
                             sum(r['minor_reads'] != '' and int(r['minor_reads']) <= 1 for r in het),
                             len(hom), sum(r['minor_reads'] != '' for r in hom),
                             sum(r['minor_reads'] != '' and int(r['minor_reads']) <= 1 for r in hom),
                             len(valid_sites), sum(all(int(r['minor_reads']) <= 1 for r in v) for v in valid_sites),
                             sum(any(int(r['minor_reads']) >= 2 for r in v) for v in valid_sites)])


if __name__ == '__main__':
    main()
