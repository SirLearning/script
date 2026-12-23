#!/usr/bin/env python3
"""Audit all frozen 85-line windows and aggregate callable donor exposure."""
import collections
import csv
import json
from pathlib import Path

RUN = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom')
BASE = RUN / 'ibd/benchmark85'
DEST = RUN / 'ibd/projection85_multichrom_v1'


def write(path, rows):
    with path.open('x', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)


def main():
    output = DEST / 'summary_v1'
    output.mkdir()
    freeze = json.loads((DEST / 'freeze.json').read_text())
    if len(freeze['windows']) != 19:
        raise ValueError('Invalid frozen window inventory')
    window_rows, by_pair = [], collections.defaultdict(list)
    for chrom in [f'chr{i}{s}' for i in range(1, 8) for s in 'ABD']:
        if chrom == 'chr7B':
            window_rows.append({'chromosome': chrom, 'status': 'prior_marker_spacing_failed_excluded', 'markers': 'NA', 'ld_markers': 'NA', 'candidate_lines': 'NA'})
            continue
        root = BASE if chrom == 'chr1A' else DEST / chrom
        if chrom == 'chr1A':
            state = 'caller_and_audit_complete_existing_baseline'
        else:
            complete = root / 'window.complete.json'
            if not complete.is_file():
                window_rows.append({'chromosome': chrom, 'status': 'missing_or_incomplete', 'markers': 'NA', 'ld_markers': 'NA', 'candidate_lines': 'NA'})
                continue
            state = json.loads(complete.read_text())['status']
            if state == 'training_marker_gate_failed_no_caller':
                qc = json.loads((root / 'training_basis_v2.summary.json').read_text())
                window_rows.append({'chromosome': chrom, 'status': state, 'markers': qc['counts']['retained'], 'ld_markers': 'NA', 'candidate_lines': 'NA'})
                continue
            if state != 'caller_and_audit_complete':
                raise ValueError(f'Unknown status: {chrom}')
        result = json.loads((root / 'benchmark_summary.json').read_text())
        with (root / 'pair_candidates.tsv').open(newline='') as f:
            pairs = list(csv.DictReader(f, delimiter='\t'))
        if len(pairs) != 616 or len({(r['target'], r['donor']) for r in pairs}) != 616 or result['target_donor_pairs'] != 616:
            raise ValueError(f'Incomplete pair exposure: {chrom}')
        window_rows.append({'chromosome': chrom, 'status': state, 'markers': result['sites'],
                            'ld_markers': result['ld_retained_sites'], 'candidate_lines': result['all_raw_ibdseq_segment_lines']})
        for r in pairs:
            by_pair[(r['target'], r['donor'])].append((chrom, r))
    if len(by_pair) != 616:
        raise ValueError('Missing fixed target/donor cohort')
    pair_rows = []
    for (target, donor), entries in sorted(by_pair.items()):
        for sg in ('A', 'B', 'D', 'ABD'):
            subset = [(c, r) for c, r in entries if sg == 'ABD' or c.endswith(sg)]
            eligible = [(c, r) for c, r in subset if r['eligible_joint50_disjoint_component'] == 'True']
            r = entries[0][1]
            pair_rows.append({'target': target, 'role': r['role'], 'target_area': r['target_area'], 'donor': donor,
                              'donor_area': r['donor_area'], 'subgenome': sg, 'audited_windows': len(subset),
                              'eligible_windows': len(eligible), 'eligible_sites': sum(int(x['sites']) for _, x in eligible),
                              'eligible_joint_called': sum(int(x['joint_called']) for _, x in eligible),
                              'candidate_positive_windows': sum(int(x['candidate_union_bp']) > 0 for _, x in eligible),
                              'candidate_bp_sum': sum(int(x['candidate_union_bp']) for _, x in eligible) if eligible else 'NA_no_eligible_window'})
    target_rows = []
    for target in sorted({r['target'] for r in pair_rows}):
        for sg in ('A', 'B', 'D', 'ABD'):
            subset = [r for r in pair_rows if r['target'] == target and r['subgenome'] == sg]
            eligible = [r for r in subset if r['eligible_windows'] > 0]
            positive = sum(r['candidate_bp_sum'] > 0 for r in eligible)
            target_rows.append({'target': target, 'role': subset[0]['role'], 'area': subset[0]['target_area'], 'subgenome': sg,
                                'donors_with_any_eligible_window': len(eligible), 'donors_with_candidate': positive,
                                'zero_candidate_vector': str(positive == 0) if eligible else 'NA_no_eligible_donor'})
    counts = collections.defaultdict(list)
    for r in target_rows:
        counts[(r['role'], r['area'], r['subgenome'])].append(r)
    group_rows = [{'role': role, 'area': area, 'subgenome': sg, 'targets': len(rows),
                   'zero_candidate_vectors': sum(r['zero_candidate_vector'] == 'True' for r in rows),
                   'no_eligible_donor': sum(r['zero_candidate_vector'] == 'NA_no_eligible_donor' for r in rows)}
                  for (role, area, sg), rows in sorted(counts.items())]
    for name, rows in [('windows.tsv', window_rows), ('pair_by_sg.tsv', pair_rows),
                       ('target_by_sg.tsv', target_rows), ('role_region_by_sg.tsv', group_rows)]:
        write(output / name, rows)
    print(f'{len(window_rows)} window statuses; {len(pair_rows)} pair/SG rows; {len(target_rows)} target/SG rows')


if __name__ == '__main__':
    main()
