#!/usr/bin/env python3
"""Freeze a descriptive 20-window IBD proxy design; do not fit or score."""
import collections
import csv
import hashlib
import json
from pathlib import Path

RUN = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom')
BASE = RUN / 'ibd/benchmark85'
PILOT = RUN / 'ibd/projection85_multichrom_v1'
SOURCE = RUN / 'painting/projection_bench_1A'
OUT = PILOT / 'pool_proxy_v1'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    if OUT.exists() or OUT.is_symlink():
        raise FileExistsError('Use a fresh preregistration directory')
    with (SOURCE / 'samples.tsv').open(newline='') as f:
        roster = list(csv.DictReader(f, delimiter='\t'))
    if len(roster) != 85 or len({r['sample'] for r in roster}) != 85:
        raise ValueError('Unexpected roster')
    donors = [r for r in roster if r['role'] == 'backbone']
    refs = [r for r in roster if r['role'] == 'surrogate']
    targets = [r['sample'] for r in roster if r['role'] == 'holdout']
    if len(donors) != 8 or len(refs) != 8 or len(targets) != 69:
        raise ValueError('Unexpected fixed role counts')
    if collections.Counter(r['area'] for r in refs) != {'East Asia': 4, 'Europe': 4}:
        raise ValueError('Unexpected surrogate reference labels')
    freeze_path = PILOT / 'freeze.json'
    manifest = json.loads(freeze_path.read_text())
    windows = ['chr1A'] + sorted(manifest['windows'])
    if len(windows) != 20 or 'chr7B' in windows:
        raise ValueError('Unexpected window set')
    inputs = {str(x): sha(x) for x in (SOURCE / 'samples.tsv', freeze_path)}
    exposures = {}
    for chrom in windows:
        root = BASE if chrom == 'chr1A' else PILOT / chrom
        pair_path = root / 'pair_candidates.tsv'
        summary_path = SOURCE / 'training_basis_v2.summary.json' if chrom == 'chr1A' else root / 'training_basis_v2.summary.json'
        complete_path = root / ('benchmark_summary.json' if chrom == 'chr1A' else 'window.complete.json')
        for path in (pair_path, summary_path, complete_path):
            inputs[str(path)] = sha(path)
        basis = json.loads(summary_path.read_text())
        if basis['training_site_gate_pass'] is not True or basis['spacing_le_2mb_2cm'] is not True:
            raise ValueError(f'Basis gate failed: {chrom}')
        span = basis['last_bp'] - basis['first_bp'] + 1
        if span <= 0:
            raise ValueError('Invalid observed marker span')
        with pair_path.open(newline='') as f:
            rows = list(csv.DictReader(f, delimiter='\t'))
        lookup = {(r['target'], r['donor']): r for r in rows}
        if len(rows) != 616 or len(lookup) != 616:
            raise ValueError(f'Invalid pair inventory: {chrom}')
        all_ref_pairs = [(r['sample'], d['sample']) for r in refs for d in donors]
        for pair in all_ref_pairs:
            if pair not in lookup:
                raise ValueError(f'Missing reference pair: {chrom} {pair}')
        for row in rows:
            if int(row['candidate_union_bp']) > span or not 0 <= int(row['joint_called']) <= int(row['sites']):
                raise ValueError(f'Invalid candidate coverage/callability: {chrom}')
        exposures[chrom] = {'observed_span_bp': span, 'training_markers': basis['counts']['retained'],
                            'reference_pair_eligibility_complete': all(lookup[p]['eligible_joint50_disjoint_component'] == 'True' for p in all_ref_pairs),
                            'target_all_8_donors_eligible': sum(all(lookup[(target, d['sample'])]['eligible_joint50_disjoint_component'] == 'True' for d in donors) for target in targets)}
    result = {
        'stage': 'preregistered_only_no_fit', 'inputs_sha256': inputs, 'windows': windows,
        'excluded': {'chr7B': 'prespecified retained-marker spacing failure'},
        'donor_ids': [r['sample'] for r in donors],
        'reference_ids_and_labels': [{'sample': r['sample'], 'area': r['area']} for r in refs],
        'target_ids_only': targets, 'window_preflight': exposures,
        'design': {
            'purpose': 'descriptive proxy engineering diagnostic only; no biological ancestry or independent validation claim',
            'eligibility': 'Per recipient, retain only windows eligible for all eight target-donor pairs AND all 64 surrogate-donor reference pairs. Eligibility is >=50% jointly called selected SNPs and different recorded component; unknown relatives remain possible. No missing exposure is converted to zero.',
            'minimum_support': 'Require at least two common windows in each of A, B and D (six total), each with positive observed physical marker span; otherwise abstain. A measured zero candidate vector also abstains.',
            'feature': 'For each donor and window, divide union candidate bp by first-to-last selected-marker span bp. This denominator is an observed marker span, not callable genome length. Average windows within each SG, then average the three SG equally.',
            'training': 'For each target common-window set, compute one eight-donor mean profile from four Europe and one from four East Asia surrogates. Fit two nonnegative coefficients to the target profile; normalize their sum only if positive. No target region labels enter reference construction, tuning or fitting.',
            'identifiability': 'Abstain if two-column reference matrix rank <2, reference separation is zero, or singular-value condition number >100. These thresholds do not establish validity.',
            'reference_cross_validation': 'Eight leave-one-surrogate-out fits use reference means that exclude the held-out surrogate. Their labels train/score this internal diagnostic only; their genotypes influenced site selection, so these are not independent folds. Report predictions, zeros, rank, abstentions and always-majority train-only baseline; no retuning.',
            'residual_ood': 'On each target common-window set use the empirical 90th percentile of finite leave-one-surrogate-out residual norms as a descriptive training-only out-of-reference threshold; abstain if unavailable or target residual exceeds it. Eight references are too few to calibrate an error rate.',
            'sensitivity': 'Compare equal-SG/window weighting with pooled-bp weighting using the same common windows; compare upper/lower median training-marker-density window subsets (cutoff frozen from 20 training bases), requiring at least one per SG for a sensitivity estimate. Refit after dropping each common window and after removing each reference one at a time. Abstain from a point estimate if any required refit is unavailable or the East Asia fraction range across either leave-one set exceeds 0.25. Report all results, including failures.',
            'cp_comparison': 'Match IDs and windows only where compatible CP output exists; report input/missingness and directional-feature mismatch. IBD union bp and CP chunk copying are not equivalent; no biological comparison or missing-as-zero.',
            'scoring': 'Only after all fits, masks, thresholds and abstentions are frozen may previously evaluated target labels be joined for descriptive counts and a train-only majority baseline. Report study/region confounding, sample counts and uncertainties; no independence or generalization claim.',
            'explicit_limitations': 'The 69 recipients were evaluated previously, surrogates participated in marker selection, original variants were ascertained on all samples, IBDseq LD filtering is cohort dependent, and region labels are geographic proxies. No known-IBD truth, independent phase validation or true ancestry exists here.'
        }
    }
    OUT.mkdir()
    with (OUT / 'preregistration.json').open('x') as f:
        json.dump(result, f, indent=2)
        f.write('\n')
    print('Preregistered only:', len(windows), 'windows, 8 donors, 8 reference surrogates, 69 target IDs; no fit', flush=True)


if __name__ == '__main__':
    main()
