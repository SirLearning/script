#!/usr/bin/env python3
"""Independently audit frozen support, reference folds and scored coverage."""
import ast
import collections
import csv
import hashlib
import json
from pathlib import Path

RUN = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom')
ROOT = RUN / 'ibd/projection85_multichrom_v1'
OUT = ROOT / 'pool_proxy_v1'


def main():
    outputs = [OUT / x for x in ('reference_loo_summary.tsv', 'coverage_confusion.tsv', 'audit.json')]
    if any(p.exists() or p.is_symlink() for p in outputs):
        raise FileExistsError('Output exists')
    pre = json.loads((OUT / 'preregistration.json').read_text())
    fit = json.loads((OUT / 'fits_unlabeled.json').read_text())
    with (OUT / 'sensitivity_unlabeled.tsv').open(newline='') as f:
        sensitivity = list(csv.DictReader(f, delimiter='\t'))
    with (OUT / 'reference_loo_unlabeled.tsv').open(newline='') as f:
        loo = list(csv.DictReader(f, delimiter='\t'))
    with (OUT / 'scored_targets.tsv').open(newline='') as f:
        scored = list(csv.DictReader(f, delimiter='\t'))
    donors, refs = pre['donor_ids'], [r['sample'] for r in pre['reference_ids_and_labels']]
    inputs = {}
    for chrom in pre['windows']:
        root = RUN / 'ibd/benchmark85' if chrom == 'chr1A' else ROOT / chrom
        with (root / 'pair_candidates.tsv').open(newline='') as f:
            rows = list(csv.DictReader(f, delimiter='\t'))
        data = {(r['target'], r['donor']): r for r in rows}
        if len(rows) != 616 or len(data) != 616:
            raise ValueError('Nonunique source pair')
        inputs[chrom] = data
    fit_by = {r['target']: r for r in fit['fits']}
    checked = 0
    for row in sensitivity:
        target, kind, omitted = row['target'], row['scenario'], row['omitted']
        active = [r for r in refs if kind != 'leave_reference' or r != omitted]
        base = fit_by[target]['primary']['windows']
        allowed = pre['windows']
        if kind == 'leave_window':
            allowed = [c for c in allowed if c != omitted]
        elif kind in ('density_low', 'density_high', 'pooled_bp'):
            allowed = base
            if kind != 'pooled_bp':
                median = fit['median_training_markers_per_bp']
                allowed = [c for c in allowed if (pre['window_preflight'][c]['training_markers'] / pre['window_preflight'][c]['observed_span_bp'] < median) == (kind == 'density_low')]
        expected = [c for c in pre['windows'] if c in allowed and all(inputs[c][(s, d)]['eligible_joint50_disjoint_component'] == 'True' for s in [target] + active for d in donors)]
        if ast.literal_eval(row['windows']) != expected:
            raise ValueError(f'Incorrect common support: {target} {kind} {omitted}')
        checked += 1
    reference_rows = []
    for target in pre['target_ids_only']:
        subset = [r for r in loo if r['target'] == target]
        valid = [r for r in subset if r['status'] == 'fit']
        correct = sum(('East Asia' if float(r['east_asia_fraction']) >= .5 else 'Europe') == r['reference_area'] for r in valid)
        reference_rows.append({'target': target, 'folds_attempted': len(subset), 'folds_scored': len(valid), 'folds_correct': correct,
                               'loo_training_majority_baseline_correct': 0 if len(valid) else 'NA',
                               'limits': 'reference rows reused across targets; site selection includes surrogates'})
    confusion = []
    for area in sorted({r['area'] for r in scored}):
        group = [r for r in scored if r['area'] == area]
        valid = [r for r in group if r['scored'] == 'True']
        confusion.append({'area': area, 'targets': len(group), 'scored': len(valid), 'abstained': len(group)-len(valid),
                          'predicted_europe': sum(r['prediction'] == 'Europe' for r in valid),
                          'predicted_east_asia': sum(r['prediction'] == 'East Asia' for r in valid),
                          'correct': sum(r['correct'] == 'True' for r in valid) if area in ('Europe', 'East Asia') else 'NA_out_of_reference'})
    for path, rows in zip(outputs[:2], (reference_rows, confusion)):
        with path.open('x', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t')
            w.writeheader()
            w.writerows(rows)
    represented = [r for r in scored if r['area'] in ('Europe', 'East Asia')]
    result = {'sensitivity_common_support_rows_checked': checked, 'represented_targets': len(represented),
              'represented_scored': sum(r['scored'] == 'True' for r in represented),
              'represented_correct_all_targets_including_abstentions': sum(r['correct'] == 'True' for r in represented),
              'out_of_reference_targets': sum(r['area'] not in ('Europe', 'East Asia') for r in scored),
              'out_of_reference_scored': sum(r['area'] not in ('Europe', 'East Asia') and r['scored'] == 'True' for r in scored),
              'limits': 'Fixed post-exploration diagnostic; not independent OOD or prediction validation; abstention counts overlap.'}
    with outputs[2].open('x') as f:
        json.dump(result, f, indent=2)
        f.write('\n')
    print(json.dumps(result), flush=True)


if __name__ == '__main__':
    main()
