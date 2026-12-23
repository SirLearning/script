#!/usr/bin/env python3
"""Inspect candidate support and numerical rank, without fitting a regional model."""
import csv
import json
from pathlib import Path

import numpy as np

RUN = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom')
ROOT = RUN / 'ibd/projection85_multichrom_v1'


def main():
    output = ROOT / 'summary_v1/rank_sensitivity.json'
    if output.exists() or output.is_symlink():
        raise FileExistsError('Output exists')
    windows = ['chr1A'] + sorted(json.loads((ROOT / 'freeze.json').read_text())['windows'])
    data = {}
    for chrom in windows:
        root = RUN / 'ibd/benchmark85' if chrom == 'chr1A' else ROOT / chrom
        with (root / 'pair_candidates.tsv').open(newline='') as f:
            pairs = list(csv.DictReader(f, delimiter='\t'))
        if len(pairs) != 616:
            raise ValueError('Unexpected pair inventory')
        data[chrom] = {(r['target'], r['donor']): r for r in pairs}
    exemplar = next(iter(data.values()))
    donors = sorted({key[1] for key in exemplar})
    surrogates = sorted({r['target'] for r in exemplar.values() if r['role'] == 'surrogate'})
    targets = sorted({r['target'] for r in exemplar.values() if r['role'] == 'holdout'})
    if len(donors) != 8 or len(surrogates) != 8 or len(targets) != 69:
        raise ValueError('Unexpected fixed roster')
    results = []
    for sg in ('B', 'ABD'):
        selected = [c for c in windows if sg == 'ABD' or c.endswith(sg)]
        for omitted in ['none'] + selected:
            subset = [c for c in selected if c != omitted]
            rows = []
            eligible_targets = []
            for target in surrogates:
                if all(data[c][(target, d)]['eligible_joint50_disjoint_component'] == 'True' for c in subset for d in donors):
                    eligible_targets.append(target)
                    rows.append([sum(int(data[c][(target, d)]['candidate_union_bp']) for c in subset) / 1e6 for d in donors])
            matrix = np.array(rows, dtype=float).reshape((-1, len(donors)))
            nonzero = matrix[np.any(matrix > 0, axis=1)]
            singular = np.linalg.svd(nonzero, compute_uv=False) if len(nonzero) else np.array([])
            results.append({'subgenome': sg, 'omitted_window': omitted, 'windows': len(subset),
                            'surrogates_complete_exposure': len(eligible_targets), 'surrogates_nonzero': len(nonzero),
                            'candidate_bp_rank': int(np.linalg.matrix_rank(nonzero)) if len(nonzero) else 0,
                            'singular_values_mb': singular.tolist()})
    with output.open('x') as f:
        json.dump({'results': results,
                   'limitations': 'Surrogates contributed to training-site selection; 69 targets previously evaluated. Rank is numeric diagnostic of candidate support only, not independent regional validation or a fitted NNLS.'}, f, indent=2)
        f.write('\n')
    print(json.dumps([r for r in results if r['omitted_window'] == 'none']))


if __name__ == '__main__':
    main()
