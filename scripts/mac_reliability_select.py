"""Select a fixed number of sites per arm and MAC bin for FORMAT audit."""

import argparse
import csv
import random
from collections import defaultdict
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--frame', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--per-bin', type=int, default=15)
    parser.add_argument('--seed', type=int, default=20261222)
    args = parser.parse_args()
    bins = {'1', '2', '3', '4', '5-9', '10-19', '20-49', '50+'}
    groups = defaultdict(list)
    with args.frame.open() as f:
        reader = csv.DictReader(f, delimiter='\t')
        fields = reader.fieldnames
        for row in reader:
            if row['mac_bin'] in bins and row['tie'] == '0' and row['carrier']:
                groups[(row['arm'], row['mac_bin'])].append(row)
    if not groups or args.per_bin < 1:
        raise ValueError('No eligible sites or invalid sample size')
    rng = random.Random(args.seed)
    with args.output.open('x', newline='') as f:
        columns = [*fields, 'bin_frame_sites', 'bin_selected', 'within_bin_probability', 'site_weight']
        writer = csv.DictWriter(f, fieldnames=columns, delimiter='\t')
        writer.writeheader()
        for key in sorted(groups):
            population = sorted(groups[key], key=lambda r: (int(r['pos']), r['id']))
            n = min(args.per_bin, len(population))
            for row in rng.sample(population, n):
                probability = n / len(population)
                row.update(bin_frame_sites=len(population), bin_selected=n,
                           within_bin_probability=probability,
                           site_weight=1 / (float(row['site_probability']) * probability))
                writer.writerow(row)


if __name__ == '__main__':
    main()
