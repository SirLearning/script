"""Annotate sampled numeric-arm positions with existing ParaMask segments."""

import argparse
import csv
from pathlib import Path

import numpy as np
import pandas as pd


def annotate(positions, starts, ends, labels):
    if len(starts) == 0 or np.any(starts < 1) or np.any(ends < starts):
        raise ValueError('Invalid 1-based closed segments')
    if np.any(starts[1:] <= ends[:-1]) or not np.isin(labels, [0, 1]).all():
        raise ValueError('Overlapping or invalid ParaMask segments')
    idx = np.searchsorted(starts, positions, side='right') - 1
    valid = idx >= 0
    safe = np.maximum(idx, 0)
    valid &= positions <= ends[safe]
    result = np.full(len(positions), 'unclassified', dtype=object)
    result[valid & (labels[safe] == 0)] = 'single_region'
    result[valid & (labels[safe] == 1)] = 'multi_region'
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--frame', type=Path, required=True)
    parser.add_argument('--paramask', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    frame = pd.read_csv(args.frame, sep='\t', dtype={'chrom': str, 'id': str})
    output = []
    for arm, group in frame.groupby('arm', sort=True):
        candidates = [args.paramask / run / arm / (arm + '_EMresults.finalClass.bed')
                      for run in ('02run_full41', '04run_last4')]
        existing = [p for p in candidates if p.exists()]
        if len(existing) != 1:
            raise ValueError(f'{arm}: expected one ParaMask source')
        segments = pd.read_csv(existing[0], sep='\t')
        if not (segments.iloc[:, 0].astype(str) == str(int(arm[3:]))).all():
            raise ValueError(f'{arm}: ParaMask chromosome mismatch')
        values = annotate(group['pos'].to_numpy(dtype=np.int64),
                          segments.iloc[:, 1].to_numpy(dtype=np.int64),
                          segments.iloc[:, 2].to_numpy(dtype=np.int64),
                          segments.iloc[:, 3].to_numpy(dtype=np.int64))
        output.extend(zip(group['id'], values, [str(existing[0])] * len(group)))
    with args.output.open('x', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['id', 'paramask_region', 'source'])
        writer.writerows(output)


if __name__ == '__main__':
    main()
