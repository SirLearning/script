#!/usr/bin/env python3
"""Match candidate-sharing matrices to exploratory ChromoPainter chunk counts."""
import csv
import math
from pathlib import Path

from scipy.stats import spearmanr

RUN = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom')


def main():
    root = RUN / 'ibd/reports_v2'
    outputs = [root / 'pairwise_cp.tsv', root / 'cp_comparison.tsv']
    if any(x.exists() or x.is_symlink() for x in outputs):
        raise FileExistsError('Output exists')
    with (root / 'pairwise.tsv').open(newline='') as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    comparisons = []
    for chrom in (f'chr{i}{s}' for i in range(1, 8) for s in 'ABD'):
        lines = (RUN / 'painting' / f'{chrom}_linked.chunkcounts.out').read_text().splitlines()
        header = lines[0].split()
        ids = header[1:]
        if header[0] != 'Recipient' or len(ids) != 32 or len(set(ids)) != 32 or len(lines) != 33:
            raise ValueError(f'Invalid CP header: {chrom}')
        matrix = {}
        for line in lines[1:]:
            cells = line.split()
            if len(cells) != 33 or cells[0] in matrix or cells[0] not in ids:
                raise ValueError(f'Invalid CP row: {chrom}')
            values = [float(x) for x in cells[1:]]
            if any(not math.isfinite(x) or x < 0 for x in values) or values[ids.index(cells[0])] != 0:
                raise ValueError(f'Invalid CP value: {chrom}')
            matrix[cells[0]] = dict(zip(ids, values))
        subset = [r for r in rows if r['chromosome'] == chrom]
        if len(subset) != 496 or set(matrix) != set(ids):
            raise ValueError(f'Invalid matched pair set: {chrom}')
        for r in subset:
            a, b = r['sample1'], r['sample2']
            r['cp_symmetric_chunkcounts'] = (matrix[a][b] + matrix[b][a]) / 2
        for method in ('ibdseq', 'hapibd'):
            x = [int(r[method + '_bp']) for r in subset]
            y = [r['cp_symmetric_chunkcounts'] for r in subset]
            correlation = spearmanr(x, y).statistic if len(set(x)) > 1 and len(set(y)) > 1 else float('nan')
            comparisons.append({'chromosome': chrom, 'method': method, 'pairs': len(subset),
                                'candidate_positive_pairs': sum(v > 0 for v in x),
                                'spearman_candidate_bp_vs_cp': correlation if math.isfinite(correlation) else 'NA',
                                'effective_spacing_gate': subset[0]['effective_spacing_gate']})
    for output, data in zip(outputs, (rows, comparisons)):
        with output.open('x', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=list(data[0]), delimiter='\t')
            writer.writeheader()
            writer.writerows(data)
    print(f'{len(rows)} matched pairs; {len(comparisons)} descriptive comparisons')


if __name__ == '__main__':
    main()
