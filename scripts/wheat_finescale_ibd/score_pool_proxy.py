#!/usr/bin/env python3
"""Score locked unlabeled proxy output on previously evaluated geographic labels."""
import collections
import csv
import hashlib
import json
import math
from pathlib import Path

RUN = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom')
OUT = RUN / 'ibd/projection85_multichrom_v1/pool_proxy_v1'
SOURCE = RUN / 'painting/projection_bench_1A'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def wilson(k, n):
    if not n:
        return None
    z = 1.959963984540054
    p = k / n
    denominator = 1 + z*z/n
    center = (p + z*z/(2*n))/denominator
    half = z*math.sqrt(p*(1-p)/n + z*z/(4*n*n))/denominator
    return [center-half, center+half]


def main():
    outputs = [OUT / x for x in ('scored_targets.tsv', 'cp_match.tsv', 'score_summary.json', 'score.complete.json')]
    if any(p.exists() or p.is_symlink() for p in outputs):
        raise FileExistsError('Output exists')
    complete = json.loads((OUT / 'fit.complete.json').read_text())
    for filename, key in (('fits_unlabeled.json', 'unlabeled_fit_sha256'), ('reference_loo_unlabeled.tsv', 'reference_loo_sha256'), ('sensitivity_unlabeled.tsv', 'sensitivity_sha256'), ('preregistration.json', 'prereg_sha256')):
        if sha(OUT / filename) != complete[key]:
            raise ValueError(f'Locked fit changed: {filename}')
    pre = json.loads((OUT / 'preregistration.json').read_text())
    fit = json.loads((OUT / 'fits_unlabeled.json').read_text())
    if len(fit['fits']) != 69 or {x['target'] for x in fit['fits']} != set(pre['target_ids_only']):
        raise ValueError('Target inventory mismatch')
    sample_path = SOURCE / 'samples.tsv'
    if sha(sample_path) != pre['inputs_sha256'][str(sample_path)]:
        raise ValueError('Label source changed')
    with sample_path.open(newline='') as f:
        roster = {r['sample']: r for r in csv.DictReader(f, delimiter='\t')}
    reference_counts = collections.Counter(r['area'] for r in pre['reference_ids_and_labels'])
    majority = sorted(reference_counts, key=lambda x: (-reference_counts[x], x != 'Europe', x))[0]
    rows = []
    for item in fit['fits']:
        truth = roster[item['target']]['area']
        represented = truth in ('Europe', 'East Asia')
        scored = not item['abstain'] and item['primary']['status'] == 'fit'
        fraction = item['primary'].get('east_asia_fraction') if scored else None
        predicted = ('East Asia' if fraction >= .5 else 'Europe') if scored else ''
        rows.append({'sample': item['target'], 'area': truth, 'study': roster[item['target']]['study'],
                     'represented': represented, 'scored': scored, 'prediction': predicted,
                     'east_asia_fraction': fraction if fraction is not None else '',
                     'correct': str(predicted == truth) if scored and represented else '',
                     'majority_baseline': majority, 'baseline_correct': str(majority == truth) if represented else '',
                     'abstain_reasons': ';'.join(item['abstain_reasons'])})
    represented = [r for r in rows if r['represented']]
    scored = [r for r in represented if r['scored']]
    correct = sum(r['correct'] == 'True' for r in scored)
    baseline = sum(r['baseline_correct'] == 'True' for r in scored)
    cp_path = SOURCE / 'benchmark_fit.predictions.tsv'
    with cp_path.open(newline='') as f:
        cp = {r['sample']: {'status': r['status'], 'east_asia_proxy': r['east_asia_proxy'], 'callability': r['callability']}
              for r in csv.DictReader(f, delimiter='\t')}
    matched = []
    for r in rows:
        other = cp.get(r['sample'])
        if other is None:
            continue
        both = r['scored'] and other['status'] == 'scored' and other['east_asia_proxy'] != ''
        cp_class = ('East Asia' if float(other['east_asia_proxy']) >= .5 else 'Europe') if both else ''
        matched.append({'sample': r['sample'], 'ibd_scored': r['scored'], 'cp_status': other['status'],
                        'cp_callability': other['callability'], 'both_scored': both,
                        'ibd_east_asia_fraction': r['east_asia_fraction'] if both else '',
                        'cp_east_asia_proxy': other['east_asia_proxy'] if both else '',
                        'same_threshold_class': str(cp_class == r['prediction']) if both else ''})
    for path, data in zip(outputs[:2], (rows, matched)):
        with path.open('x', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=list(data[0]), delimiter='\t')
            writer.writeheader()
            writer.writerows(data)
    summary = {'targets': len(rows), 'scored_all': sum(r['scored'] for r in rows), 'abstained_all': sum(not r['scored'] for r in rows),
               'represented_targets': len(represented), 'represented_scored': len(scored), 'represented_correct': correct,
               'represented_conditional_accuracy': correct/len(scored) if scored else None,
               'nominal_wilson_95_assuming_independent_targets': wilson(correct, len(scored)),
               'majority_reference_baseline': majority, 'majority_tie_rule': 'Europe on exact tie, matching the earlier baseline',
               'baseline_correct_same_scored_subset': baseline,
               'abstention_reasons': dict(collections.Counter(reason for item in fit['fits'] for reason in item['abstain_reasons'])),
               'cp_matched_ids': len(matched), 'cp_both_scored': sum(r['both_scored'] for r in matched),
               'cp_same_threshold_class': sum(r['same_threshold_class'] == 'True' for r in matched),
               'cp_source_sha256': sha(cp_path),
               'limits': 'Post-exploration, previously evaluated targets; geographic labels are proxies; correlated individuals and study confounding invalidate independence assumptions. CP 1A and IBD 20-window features differ. No validation or ancestry claim.'}
    with outputs[2].open('x') as f:
        json.dump(summary, f, indent=2, allow_nan=False)
        f.write('\n')
    with outputs[3].open('x') as f:
        json.dump({'unlabeled_fit_sha256': complete['unlabeled_fit_sha256'], 'score_summary_sha256': sha(outputs[2]),
                   'scored_targets_sha256': sha(outputs[0]), 'cp_match_sha256': sha(outputs[1])}, f, indent=2)
        f.write('\n')
    print(json.dumps(summary), flush=True)


if __name__ == '__main__':
    main()
