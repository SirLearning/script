"""Compare SNP counts in fixed windows; these are not callable-base densities."""

import argparse
import csv
import math
from pathlib import Path

import numpy as np
import pandas as pd


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--windows', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    data = pd.read_csv(args.windows, sep='\t', dtype={'chrom': str})
    metrics = []
    for sg in ('A', 'B', 'D', 'Others', 'all'):
        frame = data if sg == 'all' else data[data['subgenome'] == sg]
        frame = frame[frame['mac_ge_1'] > 0].copy()
        if frame.empty:
            continue
        n = len(frame)
        k = max(1, math.ceil(n * 0.01))
        def top(column):
            ranked = frame.sort_values([column, 'chrom', 'start_0'], ascending=[False, True, True])
            return set(zip(ranked.head(k)['chrom'], ranked.head(k)['start_0']))
        baseline = top('mac_ge_1')
        for threshold in (2, 3, 5, 10):
            target = f'mac_ge_{threshold}'
            ratio = frame[target] / frame['mac_ge_1']
            rho = frame[['mac_ge_1', target]].corr(method='spearman').iloc[0, 1]
            metrics.append([sg, n, threshold, k, len(baseline & top(target)),
                            float(rho), float(np.median(ratio)),
                            int((frame[target] == 0).sum())])
    with args.output.open('x', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['subgenome', 'windows_with_mac1', 'min_mac', 'top_1pct_n',
                         'top_overlap_n', 'spearman_counts', 'median_retained_fraction',
                         'windows_zero_after_filter'])
        writer.writerows(metrics)


if __name__ == '__main__':
    main()
