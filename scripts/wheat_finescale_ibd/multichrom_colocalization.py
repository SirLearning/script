#!/usr/bin/env python3
"""Summarize actual same-pair, same-window overlap of candidate unions."""
import csv
from pathlib import Path

ROOT = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/ibd/reports_v2')


def main():
    output = ROOT / 'colocalization.tsv'
    if output.exists() or output.is_symlink():
        raise FileExistsError('Output exists')
    with (ROOT / 'pairwise.tsv').open(newline='') as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    if len(rows) != 21 * 496 or len({(r['chromosome'], r['sample1'], r['sample2']) for r in rows}) != len(rows):
        raise ValueError('Invalid 21-window pair inventory')
    chromosomes = sorted({r['chromosome'] for r in rows})
    eligible = {r['chromosome'] for r in rows if r['effective_spacing_gate'] == 'True'}
    if len(chromosomes) != 21 or len(eligible) != 20 or 'chr7B' in eligible:
        raise ValueError('Unexpected effective marker-spacing gates')
    summaries = []
    levels = [('chromosome', chrom, {chrom}) for chrom in chromosomes]
    levels += [('subgenome', sg, {c for c in eligible if c.endswith(sg)}) for sg in 'ABD']
    levels += [('pooled', 'ABD', eligible)]
    for level, name, members in levels:
        for group in ('ALL', 'CL-CL', 'CL-LR', 'LR-LR'):
            subset = [r for r in rows if r['chromosome'] in members and (group == 'ALL' or r['group'] == group)]
            expected = len(members) * (496 if group == 'ALL' else 256 if group == 'CL-LR' else 120)
            if len(subset) != expected:
                raise ValueError('Missing pair-window exposure')
            numerator = sum(int(r['intersection_bp']) for r in subset)
            denominator = sum(int(r['union_bp']) for r in subset)
            summaries.append({'level': level, 'name': name, 'group': group, 'windows': len(members),
                              'pair_window_exposure': len(subset),
                              'ibdseq_positive_pair_windows': sum(int(r['ibdseq_bp']) > 0 for r in subset),
                              'hapibd_positive_pair_windows': sum(int(r['hapibd_bp']) > 0 for r in subset),
                              'both_positive_pair_windows': sum(int(r['ibdseq_bp']) > 0 and int(r['hapibd_bp']) > 0 for r in subset),
                              'overlap_positive_pair_windows': sum(int(r['intersection_bp']) > 0 for r in subset),
                              'intersection_bp': numerator, 'union_bp': denominator,
                              'bp_jaccard': numerator / denominator if denominator else 'NA',
                              'effective_gate': 'False_diagnostic' if name == 'chr7B' else 'True',
                              'context': 'introgression_caveat' if name in ('chr2A', 'chr7D') else ''})
    with output.open('x', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(summaries[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(summaries)
    print(f'{len(rows)} pair-window inputs; {len(summaries)} colocalization rows')


if __name__ == '__main__':
    main()
