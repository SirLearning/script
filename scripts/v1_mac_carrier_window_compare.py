"""Contrast C>=2 and MAC>=3 window counts with explicit tie denominators."""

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
    data['poly'] = data['sites'] - data['all_missing'] - data['mac_0']
    data['oriented_poly'] = data['poly'] - data['minor_ties']
    if (data['oriented_poly'] < 0).any() or (data['carriers_ge_2'] > data['oriented_poly']).any():
        raise ValueError('Invalid carrier denominator')
    result = []
    for sg in ('A', 'B', 'D', 'Others', 'all'):
        frame = data if sg == 'all' else data[data['subgenome'] == sg]
        frame = frame[(frame['poly'] > 0) & (frame['oriented_poly'] > 0)].copy()
        n = len(frame)
        if not n:
            continue
        k = max(1, math.ceil(n * 0.01))
        def top(column):
            ranked = frame.sort_values([column, 'chrom', 'start_0'], ascending=[False, True, True])
            return set(zip(ranked.head(k)['chrom'], ranked.head(k)['start_0']))
        rho = frame[['carriers_ge_2', 'mac_ge_3']].corr(method='spearman').iloc[0, 1]
        result.append([sg, n, int(frame['poly'].sum()), int(frame['oriented_poly'].sum()),
                       int(frame['minor_ties'].sum()), int(frame['carriers_ge_2'].sum()),
                       int(frame['mac_ge_3'].sum()), float(rho), k,
                       len(top('carriers_ge_2') & top('mac_ge_3')),
                       float(np.median(frame['carriers_ge_2'] / frame['oriented_poly'])),
                       float(np.median(frame['mac_ge_3'] / frame['poly']))])
    with args.output.open('x', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['subgenome', 'windows', 'poly_all', 'poly_non_tie', 'minor_ties',
                         'c_ge_2_non_tie', 'mac_ge_3_including_ties', 'spearman_counts',
                         'top_1pct_n', 'top_overlap_n', 'median_c2_over_non_tie_poly',
                         'median_mac3_over_all_poly'])
        writer.writerows(result)


if __name__ == '__main__':
    main()
