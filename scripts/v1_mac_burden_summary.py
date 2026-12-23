"""Describe per-sample burdens without inferring callable-base rates."""

import argparse
import csv
import math
from pathlib import Path

import numpy as np
import pandas as pd


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    frame = pd.read_csv(args.input, sep='\t')
    metrics = ('mac1_het', 'c1_het_oriented', 'mac2_one_hom_oriented', 'mac2_two_het_including_ties')
    with args.output.open('x', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['subgenome', 'metric', 'samples', 'nonzero_samples', 'p10', 'median',
                         'p90', 'p99', 'max', 'top1pct_samples', 'top1pct_share'])
        for group, data in frame.groupby('subgenome', sort=True):
            for metric in metrics:
                values = data[metric].to_numpy(dtype=np.int64)
                k = max(1, math.ceil(len(values) * 0.01))
                share = float(np.sort(values)[-k:].sum() / values.sum()) if values.sum() else ''
                p10, median, p90, p99 = np.quantile(values, [0.10, 0.5, 0.9, 0.99])
                writer.writerow([group, metric, len(values), int((values > 0).sum()),
                                 p10, median, p90, p99, int(values.max()), k, share])


if __name__ == '__main__':
    main()
