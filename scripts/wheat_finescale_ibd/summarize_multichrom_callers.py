#!/usr/bin/env python3
"""Report per-window candidate-pair unions without biological interpretation."""
import collections
import csv
import gzip
import itertools
import json
import math
from pathlib import Path
import re

from pairwise_report import cm_at, union

RUN = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom')
OLD = RUN.parent / '44run_finescale_ibd_pilot'


def length(spans):
    return sum(b - a + 1 for a, b in spans)


def intersection(a, b):
    return sum(max(0, min(y, v) - max(x, u) + 1) for x, y in a for u, v in b)


def main():
    out = RUN / 'ibd' / 'reports_v2'
    out.mkdir()
    with (OLD / 'panel/cp_train32/train32.tsv').open(newline='') as f:
        panel = list(csv.DictReader(f, delimiter='\t'))
    labels = {r['sample']: r['type'] for r in panel}
    if len(panel) != 32 or len(labels) != 32 or set(labels.values()) != {'LR', 'CL'}:
        raise ValueError('Unexpected fixed panel')
    ids = sorted(labels)
    chromosomes = [f'chr{i}{s}' for i in range(1, 8) for s in 'ABD']
    pair_rows, segment_rows, summaries, matrices = [], [], [], {}
    for chrom in chromosomes:
        name = 'chr1A_mask_v2' if chrom == 'chr1A' else chrom
        qc = json.loads((RUN / 'painting' / f'{name}.report.json').read_text())
        with (RUN / 'painting' / f'{name}.markers.tsv').open(newline='') as f:
            marker_rows = list(csv.DictReader(f, delimiter='\t'))
        positions = {int(x['pos']) for x in marker_rows}
        if qc['passed'] is not True or len(positions) != qc['counts']['retained'] or len(marker_rows) != len(positions):
            raise ValueError(f'Marker evidence mismatch: {chrom}')
        points = [(int(r[3]), float(r[2])) for r in (line.split() for line in (RUN / 'maps' / f'{chrom}.map').read_text().splitlines())]
        if len(points) < 2 or any(not math.isfinite(y) for _, y in points) or any(b[0] <= a[0] or b[1] < a[1] for a, b in zip(points, points[1:])):
            raise ValueError(f'Invalid map: {chrom}')
        effective = (len(positions) >= 100 and qc['retained_span_cm'] >= 2 and
                     qc['max_retained_marker_gap_bp'] <= 2000000 and qc['max_retained_marker_step_cm'] <= 2)
        candidates, line_counts, ld_markers = {}, {}, None
        for method, filename in [('ibdseq', f'{chrom}_ibdseq.ibd'), ('hapibd', f'{chrom}_hapibd.ibd.gz')]:
            log = (RUN / 'ibd' / f'{chrom}_{method}.stdout').read_text()
            if 'End Time' not in log:
                raise ValueError(f'Caller log incomplete: {chrom} {method}')
            logged_samples = re.search(r'^\s*samples\s*:\s*(\d+)', log, re.M)
            logged_markers = re.search(r'^\s*markers\s*:\s*(\d+)', log, re.M)
            if not logged_samples or int(logged_samples.group(1)) != 32 or not logged_markers or int(logged_markers.group(1)) != len(positions):
                raise ValueError(f'Caller denominator mismatch: {chrom} {method}')
            if method == 'ibdseq':
                match = re.search(r'^\s*LD-thinned\s*:\s*(\d+)', log, re.M)
                if not match:
                    raise ValueError(f'LD marker count missing: {chrom}')
                ld_markers = int(match.group(1))
            path = RUN / 'ibd' / filename
            opener = gzip.open if method == 'hapibd' else open
            groups, copies = collections.defaultdict(list), collections.defaultdict(set)
            n_lines = 0
            with opener(path, 'rt') as f:
                for line in f:
                    n_lines += 1
                    fields = line.split()
                    if len(fields) != 8 or fields[4] != chrom or fields[0] not in labels or fields[2] not in labels or fields[0] == fields[2]:
                        raise ValueError(f'Invalid candidate: {chrom} {method}')
                    pair = tuple(sorted((fields[0], fields[2])))
                    a, b = int(fields[5]), int(fields[6])
                    if a not in positions or b not in positions or a > b:
                        raise ValueError(f'Candidate endpoints outside selected markers: {chrom} {method}')
                    score = float(fields[7])
                    if not math.isfinite(score) or score < 0:
                        raise ValueError(f'Invalid LOD/cM: {chrom} {method}')
                    if method == 'hapibd':
                        if fields[1] not in ('1', '2') or fields[3] not in ('1', '2'):
                            raise ValueError('Invalid homolog labels')
                        if abs(score - (cm_at(b, points) - cm_at(a, points))) > .0011:
                            raise ValueError(f'Hap-IBD cM does not match map: {chrom}')
                        homologs = (fields[1], fields[3]) if fields[0] == pair[0] else (fields[3], fields[1])
                        copies[(pair, a, b)].add(homologs)
                    elif fields[1] != '0' or fields[3] != '0':
                        raise ValueError('Unexpected IBDseq homolog labels')
                    groups[pair].append((a, b))
            if method == 'hapibd' and (any(len(x) != 4 for x in copies.values()) or n_lines != 4 * len(copies)):
                raise ValueError(f'Unexpected homozygous homolog multiplicity: {chrom}')
            line_counts[method] = n_lines
            candidates[method] = {pair: union(spans) for pair, spans in groups.items()}
        n_a = len(candidates['ibdseq'])
        n_b = len(candidates['hapibd'])
        common = set(candidates['ibdseq']) & set(candidates['hapibd'])
        total = set(candidates['ibdseq']) | set(candidates['hapibd'])
        matrices[chrom] = {'samples': ids, 'ibdseq_bp': [[0] * 32 for _ in ids], 'hapibd_bp': [[0] * 32 for _ in ids]}
        for pair in itertools.combinations(ids, 2):
            a = candidates['ibdseq'].get(pair, [])
            b = candidates['hapibd'].get(pair, [])
            group = '-'.join(sorted((labels[pair[0]], labels[pair[1]])))
            overlap = intersection(a, b)
            denominator = length(a) + length(b) - overlap
            i, j = ids.index(pair[0]), ids.index(pair[1])
            for method, spans in [('ibdseq', a), ('hapibd', b)]:
                matrices[chrom][method + '_bp'][i][j] = matrices[chrom][method + '_bp'][j][i] = length(spans)
            pair_rows.append({'chromosome': chrom, 'sample1': pair[0], 'sample2': pair[1], 'group': group,
                              'callable_selected_markers': len(positions), 'ibdseq_bp': length(a), 'hapibd_bp': length(b),
                              'intersection_bp': overlap, 'union_bp': denominator,
                              'interval_jaccard': overlap / denominator if denominator else 'NA',
                              'effective_spacing_gate': effective})
            for method, spans in [('ibdseq', a), ('hapibd', b)]:
                for first, last in spans:
                    segment_rows.append({'chromosome': chrom, 'method': method, 'sample1': pair[0], 'sample2': pair[1],
                                         'start_bp': first, 'end_bp': last, 'effective_spacing_gate': effective})
        summaries.append({'chromosome': chrom, 'retained_markers': len(positions), 'retained_span_cm': qc['retained_span_cm'],
                          'max_retained_gap_bp': qc['max_retained_marker_gap_bp'], 'max_retained_step_cm': qc['max_retained_marker_step_cm'],
                          'effective_spacing_gate': effective, 'context': 'introgression caveat' if chrom in ('chr2A', 'chr7D') else '',
                          'ibdseq_ld_retained_markers': ld_markers, 'ibdseq_raw_lines': line_counts['ibdseq'], 'hapibd_raw_homolog_lines': line_counts['hapibd'],
                          'all_pairs': 496, 'ibdseq_pairs': n_a, 'hapibd_pairs': n_b, 'shared_pairs': len(common),
                          'pair_set_jaccard': len(common) / len(total) if total else 'NA'})
    for filename, rows in [('windows.tsv', summaries), ('pairwise.tsv', pair_rows), ('segments.tsv', segment_rows)]:
        if not rows:
            raise ValueError(f'Empty table: {filename}')
        with (out / filename).open('x', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t')
            w.writeheader()
            w.writerows(rows)
    with (out / 'matrices.json').open('x') as f:
        json.dump(matrices, f)
        f.write('\n')
    with (out / 'README.txt').open('x') as f:
        f.write('Engineering candidates only. All 32 samples are fully called at selected sites. Zero bp means no reported candidate, not proof of absence; NA Jaccard means empty union. Hap-IBD homolog copies are unioned by individual pair; HBD files are not included. Effective spacing gate uses >=100 markers, retained span >=2 cM, max gap <=2 Mb and max step <=2 cM. Failed windows are reported separately and never pooled here. chr2A and chr7D have an introgression caveat.\n')
    print(f'{len(summaries)} windows; {len(pair_rows)} pair rows; {len(segment_rows)} candidate unions')


if __name__ == '__main__':
    main()
