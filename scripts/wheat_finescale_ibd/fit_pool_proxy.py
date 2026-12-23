#!/usr/bin/env python3
"""Fit the frozen post-exploration IBD proxy without target geographic labels."""
import collections
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import nnls

RUN = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom')
BASE = RUN / 'ibd/benchmark85'
PILOT = RUN / 'ibd/projection85_multichrom_v1'
OUT = PILOT / 'pool_proxy_v1'
PREREG_HASH = '63b0942391f77bacb65310c8a03632c4bb148b53a1e81893bf23b8fed95585dc'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fit_vector(target, refs, labels):
    if not np.any(target):
        return {'status': 'zero_vector'}
    areas = ('Europe', 'East Asia')
    columns = []
    for area in areas:
        group = [refs[x] for x in refs if labels[x] == area]
        if not group:
            return {'status': 'missing_reference_group'}
        columns.append(np.mean(group, axis=0))
    matrix = np.column_stack(columns)
    singular = np.linalg.svd(matrix, compute_uv=False)
    rank = int(np.linalg.matrix_rank(matrix))
    condition = float(singular[0] / singular[-1]) if singular[-1] > 0 else float('inf')
    separation = float(np.linalg.norm(columns[0] - columns[1]))
    if rank < 2 or not math.isfinite(condition) or condition > 100 or separation == 0:
        return {'status': 'reference_rank_or_condition', 'rank': rank,
                'condition': condition if math.isfinite(condition) else None, 'separation': separation}
    weights, residual = nnls(matrix, target)
    if weights.sum() <= 0:
        return {'status': 'zero_coefficients', 'rank': rank, 'condition': condition, 'separation': separation}
    return {'status': 'fit', 'east_asia_fraction': float(weights[1] / weights.sum()),
            'residual': float(residual), 'rank': rank, 'condition': condition, 'separation': separation}


def features(sample, windows, donors, data, spans, mode):
    if mode == 'pooled_bp':
        return np.array([sum(data[c][(sample, d)] for c in windows) / sum(spans[c] for c in windows) for d in donors])
    values = []
    for donor in donors:
        sg_means = [np.mean([data[c][(sample, donor)] / spans[c] for c in windows if c.endswith(sg)]) for sg in 'ABD']
        values.append(float(np.mean(sg_means)))
    return np.array(values)


def main():
    prereg_path = OUT / 'preregistration.json'
    if sha(prereg_path) != PREREG_HASH:
        raise ValueError('Preregistration hash changed')
    pre = json.loads(prereg_path.read_text())
    for path, digest in pre['inputs_sha256'].items():
        if sha(Path(path)) != digest:
            raise ValueError(f'Frozen input changed: {path}')
    outputs = [OUT / x for x in ('fits_unlabeled.json', 'reference_loo_unlabeled.tsv', 'sensitivity_unlabeled.tsv', 'fit.complete.json')]
    if any(p.exists() or p.is_symlink() for p in outputs):
        raise FileExistsError('Output exists')
    donors, targets, windows = pre['donor_ids'], pre['target_ids_only'], pre['windows']
    labels = {r['sample']: r['area'] for r in pre['reference_ids_and_labels']}
    refs = list(labels)
    if len(donors) != 8 or len(refs) != 8 or len(targets) != 69 or len(windows) != 20:
        raise ValueError('Unexpected preregistered panel')
    spans = {c: pre['window_preflight'][c]['observed_span_bp'] for c in windows}
    marker_counts = {c: pre['window_preflight'][c]['training_markers'] for c in windows}
    density = {c: marker_counts[c] / spans[c] for c in windows}
    median = float(np.median(list(density.values())))
    data, eligible = {}, {}
    for chrom in windows:
        root = BASE if chrom == 'chr1A' else PILOT / chrom
        with (root / 'pair_candidates.tsv').open(newline='') as f:
            rows = list(csv.DictReader(f, delimiter='\t'))
        lookup = {(r['target'], r['donor']): r for r in rows}
        expected = {(s, d) for s in refs + targets for d in donors}
        if len(rows) != 616 or len(lookup) != 616 or set(lookup) != expected:
            raise ValueError(f'Invalid unique pair inventory: {chrom}')
        data[chrom], eligible[chrom] = {}, {}
        for pair, r in lookup.items():
            bp, called, sites, homo = (int(r[x]) for x in ('candidate_union_bp', 'joint_called', 'sites', 'joint_homozygous'))
            if not (0 <= bp <= spans[chrom] and 0 <= homo <= called <= sites and sites == marker_counts[chrom]):
                raise ValueError(f'Invalid count: {chrom} {pair}')
            expected_eligible = called * 2 >= sites and r['same_component'] == 'False'
            if r['eligible_joint50_disjoint_component'] != str(expected_eligible):
                raise ValueError(f'Eligibility mismatch: {chrom} {pair}')
            data[chrom][pair], eligible[chrom][pair] = bp, expected_eligible

    def support(target, active_refs, allowed):
        return [c for c in windows if c in allowed and
                all(eligible[c][(x, d)] for x in [target] + active_refs for d in donors)]

    def calculate(target, active_refs, allowed, mode='equal_sg', minimum=2):
        chosen = support(target, active_refs, allowed)
        sg_counts = {sg: sum(c.endswith(sg) for c in chosen) for sg in 'ABD'}
        if any(n < minimum for n in sg_counts.values()):
            return {'status': 'insufficient_windows', 'windows': chosen, 'sg_counts': sg_counts}
        x = features(target, chosen, donors, data, spans, mode)
        ref_features = {r: features(r, chosen, donors, data, spans, mode) for r in active_refs}
        result = fit_vector(x, ref_features, labels)
        result.update({'windows': chosen, 'sg_counts': sg_counts})
        return result

    fits, loo_rows, sensitivity_rows = [], [], []
    for target in targets:
        primary = calculate(target, refs, windows)
        base_windows = primary['windows']
        training_residuals = []
        if primary['status'] == 'fit':
            for held in refs:
                others = [r for r in refs if r != held]
                loo = calculate(held, others, base_windows)
                loo_rows.append({'target': target, 'held_reference': held, 'reference_area': labels[held], **loo})
                if loo['status'] == 'fit':
                    training_residuals.append(loo['residual'])
            cutoff = float(np.quantile(training_residuals, .9)) if training_residuals else None
            primary['training_loo_finite'] = len(training_residuals)
            primary['training_loo_residual_p90'] = cutoff
        else:
            cutoff = None
        reasons = []
        if primary['status'] != 'fit':
            reasons.append(primary['status'])
        elif cutoff is None:
            reasons.append('training_residual_unavailable')
        elif primary['residual'] > cutoff:
            reasons.append('residual_ood')
        scenarios = [('pooled_bp', None, refs, base_windows, 'pooled_bp', 2)]
        scenarios += [('density_low', None, refs, [c for c in base_windows if density[c] < median], 'equal_sg', 1),
                      ('density_high', None, refs, [c for c in base_windows if density[c] >= median], 'equal_sg', 1)]
        scenarios += [('leave_window', c, refs, [x for x in windows if x != c], 'equal_sg', 2) for c in base_windows]
        scenarios += [('leave_reference', r, [x for x in refs if x != r], windows, 'equal_sg', 2) for r in refs]
        stability = {'leave_window': [], 'leave_reference': []}
        for kind, omitted, active_refs, allowed, mode, minimum in scenarios:
            result = calculate(target, active_refs, allowed, mode, minimum)
            sensitivity_rows.append({'target': target, 'scenario': kind, 'omitted': omitted or '', **result})
            if kind in stability:
                if result['status'] == 'fit':
                    stability[kind].append(result['east_asia_fraction'])
                else:
                    reasons.append(kind + '_unavailable')
        for kind, vals in stability.items():
            if vals and max(vals) - min(vals) > .25:
                reasons.append(kind + '_unstable')
        fits.append({'target': target, 'primary': primary, 'abstain': bool(reasons), 'abstain_reasons': sorted(set(reasons))})
    with outputs[0].open('x') as f:
        json.dump({'prereg_sha256': PREREG_HASH, 'median_training_markers_per_bp': median, 'fits': fits,
                   'warning': 'Frozen post-exploration diagnostic, not prospective OOD assessment, independent validation or ancestry.'}, f, indent=2, allow_nan=False)
        f.write('\n')
    for path, rows in zip(outputs[1:3], (loo_rows, sensitivity_rows)):
        fields = sorted({key for row in rows for key in row})
        with path.open('x', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=fields, delimiter='\t')
            writer.writeheader()
            writer.writerows(rows)
    with outputs[3].open('x') as f:
        json.dump({'prereg_sha256': PREREG_HASH, 'unlabeled_fit_sha256': sha(outputs[0]),
                   'reference_loo_sha256': sha(outputs[1]), 'sensitivity_sha256': sha(outputs[2]),
                   'targets': len(fits), 'abstentions': sum(x['abstain'] for x in fits)}, f, indent=2)
        f.write('\n')
    print('Targets:', len(fits), 'abstentions:', sum(x['abstain'] for x in fits), flush=True)


if __name__ == '__main__':
    main()
