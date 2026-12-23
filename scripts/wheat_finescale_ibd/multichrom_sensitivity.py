#!/usr/bin/env python3
"""Post-hoc leave-one-window-out and candidate marker-resolution diagnostics."""
import bisect
import csv
from pathlib import Path
import statistics

from pairwise_report import cm_at

RUN = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom')
ROOT = RUN / 'ibd/reports_v2'


def write(path, rows):
    with path.open('x', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t')
        w.writeheader()
        w.writerows(rows)


def main():
    outputs = [ROOT / x for x in ('leave_one_window_out.tsv', 'segment_resolution.tsv', 'segment_resolution_summary.tsv')]
    if any(x.exists() or x.is_symlink() for x in outputs):
        raise FileExistsError('Output exists')
    with (ROOT / 'pairwise.tsv').open(newline='') as f:
        pairs = list(csv.DictReader(f, delimiter='\t'))
    gated = [r for r in pairs if r['effective_spacing_gate'] == 'True']
    if len(gated) != 20 * 496:
        raise ValueError('Unexpected gating')
    lco = []
    for omit in ('none', 'chr2A', 'chr3D', 'chr5B'):
        subset = [r for r in gated if r['chromosome'] != omit]
        a = {(r['sample1'], r['sample2']) for r in subset if int(r['ibdseq_bp']) > 0}
        b = {(r['sample1'], r['sample2']) for r in subset if int(r['hapibd_bp']) > 0}
        lco.append({'omit': omit, 'passing_windows': len({r['chromosome'] for r in subset}),
                    'ibdseq_pairs_any': len(a), 'hapibd_pairs_any': len(b), 'shared_pairs_any': len(a & b),
                    'pair_jaccard': len(a & b) / len(a | b) if a | b else 'NA',
                    'ibdseq_bp_sum': sum(int(r['ibdseq_bp']) for r in subset),
                    'hapibd_bp_sum': sum(int(r['hapibd_bp']) for r in subset)})
    with (ROOT / 'segments.tsv').open(newline='') as f:
        segments = list(csv.DictReader(f, delimiter='\t'))
    cache = {}
    detail = []
    for s in segments:
        chrom = s['chromosome']
        if chrom not in cache:
            name = 'chr1A_mask_v2' if chrom == 'chr1A' else chrom
            with (RUN / 'painting' / f'{name}.markers.tsv').open(newline='') as f:
                positions = sorted(int(x['pos']) for x in csv.DictReader(f, delimiter='\t'))
            points = [(int(x[3]), float(x[2])) for x in (l.split() for l in (RUN / 'maps' / f'{chrom}.map').read_text().splitlines())]
            cache[chrom] = positions, points
        positions, points = cache[chrom]
        a, b = int(s['start_bp']), int(s['end_bp'])
        n = bisect.bisect_right(positions, b) - bisect.bisect_left(positions, a)
        bounds = [a] + [p for p, _ in points if a < p < b] + [b]
        cm_steps = [cm_at(y, points) - cm_at(x, points) for x, y in zip(bounds, bounds[1:])]
        span = cm_at(b, points) - cm_at(a, points)
        detail.append(dict(s, selected_markers=n, span_cm=span,
                           largest_local_map_step_fraction=max(cm_steps) / span if span > 0 else 'NA'))
    summary = []
    for chrom in sorted(cache):
        for method in ('ibdseq', 'hapibd'):
            subset = [r for r in detail if r['chromosome'] == chrom and r['method'] == method]
            counts = [r['selected_markers'] for r in subset]
            shares = [r['largest_local_map_step_fraction'] for r in subset if r['largest_local_map_step_fraction'] != 'NA']
            summary.append({'chromosome': chrom, 'method': method, 'segments': len(subset),
                            'min_selected_markers': min(counts) if counts else 'NA',
                            'median_selected_markers': statistics.median(counts) if counts else 'NA',
                            'max_selected_markers': max(counts) if counts else 'NA',
                            'max_step_fraction': max(shares) if shares else 'NA'})
    for output, data in zip(outputs, (lco, detail, summary)):
        write(output, data)
    print(f'{len(lco)} sensitivity scenarios; {len(detail)} union segment resolution records')


if __name__ == '__main__':
    main()
