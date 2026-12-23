#!/usr/bin/env python3
"""Aggregate separate passing windows by sample pair, without bridging windows."""
import collections
import csv
from pathlib import Path

ROOT = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/ibd/reports_v2')


def write(path, rows):
    with path.open('x', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)


def main():
    paths = [ROOT / x for x in ('aggregate_pairs.tsv', 'aggregate_by_subgenome.tsv', 'donor_zero.tsv')]
    if any(p.exists() or p.is_symlink() for p in paths):
        raise FileExistsError('Output exists')
    with (ROOT / 'pairwise.tsv').open(newline='') as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    chroms = {r['chromosome'] for r in rows if r['effective_spacing_gate'] == 'True'}
    if len(chroms) != 20 or 'chr7B' in chroms or len(rows) != 21 * 496:
        raise ValueError('Unexpected window gate inventory')
    groups = collections.defaultdict(list)
    for r in rows:
        if r['chromosome'] in chroms:
            groups[(r['sample1'], r['sample2'], r['group'])].append(r)
    if len(groups) != 496 or any(len(x) != 20 for x in groups.values()):
        raise ValueError('Incomplete pair exposure')
    aggregate = []
    for (a, b, group), entries in sorted(groups.items()):
        for sg in ('A', 'B', 'D', 'ABD'):
            subset = [r for r in entries if sg == 'ABD' or r['chromosome'][-1] == sg]
            aggregate.append({'sample1': a, 'sample2': b, 'group': group, 'subgenome': sg, 'windows': len(subset),
                              'ibdseq_bp_sum': sum(int(r['ibdseq_bp']) for r in subset),
                              'hapibd_bp_sum': sum(int(r['hapibd_bp']) for r in subset),
                              'ibdseq_windows_positive': sum(int(r['ibdseq_bp']) > 0 for r in subset),
                              'hapibd_windows_positive': sum(int(r['hapibd_bp']) > 0 for r in subset)})
    summaries = []
    for sg in ('A', 'B', 'D', 'ABD'):
        for group in ('CL-CL', 'CL-LR', 'LR-LR', 'ALL'):
            subset = [r for r in aggregate if r['subgenome'] == sg and (group == 'ALL' or r['group'] == group)]
            a = {tuple((r['sample1'], r['sample2'])) for r in subset if r['ibdseq_bp_sum'] > 0}
            b = {tuple((r['sample1'], r['sample2'])) for r in subset if r['hapibd_bp_sum'] > 0}
            summaries.append({'subgenome': sg, 'group': group, 'pairs': len(subset), 'windows_per_pair': subset[0]['windows'],
                              'ibdseq_pairs_any': len(a), 'hapibd_pairs_any': len(b), 'shared_pairs_any': len(a & b),
                              'pair_set_jaccard': len(a & b) / len(a | b) if a | b else 'NA',
                              'ibdseq_bp_sum_across_windows': sum(r['ibdseq_bp_sum'] for r in subset),
                              'hapibd_bp_sum_across_windows': sum(r['hapibd_bp_sum'] for r in subset)})
    zero = []
    for sg in ('A', 'B', 'D', 'ABD'):
        subset = [r for r in aggregate if r['subgenome'] == sg]
        ids = sorted({r['sample1'] for r in subset} | {r['sample2'] for r in subset})
        lr = {r['sample1'] for r in subset if r['group'] == 'LR-LR'} | {r['sample2'] for r in subset if r['group'] == 'LR-LR'}
        if len(ids) != 32 or len(lr) != 16:
            raise ValueError('Unexpected donor panel')
        for method in ('ibdseq', 'hapibd'):
            zeros = 0
            for target in ids:
                eligible = lr - {target}
                values = [r[method + '_bp_sum'] for r in subset if target in (r['sample1'], r['sample2']) and
                          (set((r['sample1'], r['sample2'])) - {target}).pop() in eligible]
                if len(values) != len(eligible):
                    raise ValueError('Incomplete donor vector')
                zeros += not any(values)
            zero.append({'subgenome': sg, 'method': method, 'targets': len(ids), 'lr_donors': len(lr),
                         'self_donor_excluded': True, 'targets_with_all_zero_lr_donor_vector': zeros})
    for path, data in zip(paths, (aggregate, summaries, zero)):
        write(path, data)
    print(f'{len(chroms)} passing windows; {len(aggregate)} pair/subgenome rows; {len(summaries)} group summaries')


if __name__ == '__main__':
    main()
