#!/usr/bin/env python3
"""Separate gated candidate unions and explicit same-window overlaps."""
import collections
import csv
from pathlib import Path

ROOT = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/ibd/reports_v2')


def main():
    names = ('segments_spacing_pass.tsv', 'segments_spacing_excluded.tsv',
             'overlap_spacing_pass.tsv', 'overlap_spacing_excluded.tsv')
    outputs = [ROOT / x for x in names]
    if any(p.exists() or p.is_symlink() for p in outputs):
        raise FileExistsError('Output exists')
    with (ROOT / 'segments.tsv').open(newline='') as f:
        segments = list(csv.DictReader(f, delimiter='\t'))
    with (ROOT / 'pairwise.tsv').open(newline='') as f:
        pairs = list(csv.DictReader(f, delimiter='\t'))
    by = collections.defaultdict(list)
    for s in segments:
        by[(s['chromosome'], s['sample1'], s['sample2'], s['method'])].append((int(s['start_bp']), int(s['end_bp'])))
    overlaps = []
    for p in pairs:
        key = (p['chromosome'], p['sample1'], p['sample2'])
        total = 0
        for a, b in by[key + ('ibdseq',)]:
            for c, d in by[key + ('hapibd',)]:
                start, end = max(a, c), min(b, d)
                if start <= end:
                    total += end - start + 1
                    overlaps.append({'chromosome': key[0], 'sample1': key[1], 'sample2': key[2], 'group': p['group'],
                                     'start_bp': start, 'end_bp': end, 'overlap_bp': end - start + 1,
                                     'effective_spacing_gate': p['effective_spacing_gate']})
        if total != int(p['intersection_bp']):
            raise ValueError(f'Pair-window intersection mismatch: {key}')
    tables = [[s for s in segments if s['effective_spacing_gate'] == value] for value in ('True', 'False')]
    tables += [[s for s in overlaps if s['effective_spacing_gate'] == value] for value in ('True', 'False')]
    fields = [list(segments[0]), list(segments[0]), list(overlaps[0]), list(overlaps[0])]
    for output, rows, columns in zip(outputs, tables, fields):
        with output.open('x', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=columns, delimiter='\t')
            writer.writeheader()
            writer.writerows(rows)
    print('candidate pass/excluded:', len(tables[0]), len(tables[1]),
          '; overlap pass/excluded:', len(tables[2]), len(tables[3]))


if __name__ == '__main__':
    main()
