"""Describe fixed-sample evidence with and without a sample's selected sites."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--low', type=Path, required=True)
    parser.add_argument('--high', type=Path, required=True)
    parser.add_argument('--sample', required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    data = defaultdict(lambda: defaultdict(list))
    for path, group_col in ((args.low, 'class'), (args.high, 'stratum')):
        with path.open() as f:
            for row in csv.DictReader(f, delimiter='\t'):
                data[row[group_col]][row['id']].append(row)
    with args.output.open('x', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['stratum', 'sampled_sites', 'sites_with_sample', 'valid_sites',
                         'all_minor_le1_sites', 'without_sample_sites',
                         'without_sample_all_minor_le1_sites', 'interpretation'])
        for group, sites in sorted(data.items()):
            valid = [rows for rows in sites.values() if all(r['status'] == 'matched' and
                     r['gt_agrees'] == 'True' and r['minor_reads'] != '' for r in rows)]
            remaining = [rows for rows in valid if all(r['sample'] != args.sample for r in rows)]
            def all_low(rs):
                return all(int(r['minor_reads']) <= 1 for r in rs)
            writer.writerow([group, len(sites), sum(any(r['sample'] == args.sample for r in rs) for rs in sites.values()),
                             len(valid), sum(all_low(rs) for rs in valid), len(remaining),
                             sum(all_low(rs) for rs in remaining), 'fixed original classifications; no genotype recount'])


if __name__ == '__main__':
    main()
