#!/usr/bin/env python3
"""Describe 85-line target/donor support without fitting a regional model."""
import collections
import csv
import json
from pathlib import Path

import numpy as np

ROOT = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/ibd/benchmark85')


def main():
    paths = [ROOT / x for x in ('role_region_support.tsv', 'donor_support.tsv', 'rank_diagnostics.json')]
    if any(p.exists() or p.is_symlink() for p in paths):
        raise FileExistsError('Output exists')
    with (ROOT / 'pair_candidates.tsv').open(newline='') as f:
        pairs = list(csv.DictReader(f, delimiter='\t'))
    with (ROOT / 'target_summary.tsv').open(newline='') as f:
        targets = list(csv.DictReader(f, delimiter='\t'))
    donors = sorted({r['donor'] for r in pairs})
    if len(pairs) != 616 or len({(r['target'], r['donor']) for r in pairs}) != 616 or len(donors) != 8:
        raise ValueError('Invalid pair inventory')
    area = {r['donor']: r['donor_area'] for r in pairs}
    groups = collections.defaultdict(list)
    for t in targets:
        groups[(t['role'], t['area'])].append(t)
    role_rows = [{'role': role, 'area': region, 'targets': len(rows),
                  'zero_candidate_vector': sum(x['zero_candidate_vector'] == 'True' for x in rows),
                  'no_eligible_donor': sum(x['zero_candidate_vector'] == 'NA_no_eligible_donor' for x in rows)}
                 for (role, region), rows in sorted(groups.items())]
    donor_rows = []
    for donor in donors:
        subset = [r for r in pairs if r['donor'] == donor and r['role'] == 'holdout']
        eligible = [r for r in subset if r['eligible_joint50_disjoint_component'] == 'True']
        donor_rows.append({'donor': donor, 'area': area[donor], 'holdout_targets': len(subset),
                           'eligible_holdouts': len(eligible),
                           'positive_holdouts': sum(int(r['candidate_union_bp']) > 0 for r in eligible)})
    holdouts = sorted(t['target'] for t in targets if t['role'] == 'holdout')
    lookup = {(r['target'], r['donor']): r for r in pairs}
    complete = [target for target in holdouts if all(lookup[(target, d)]['eligible_joint50_disjoint_component'] == 'True' for d in donors)]
    values = np.array([[int(lookup[(target, d)]['candidate_union_bp']) / 1e6 for d in donors] for target in complete])
    positive = values[np.any(values > 0, axis=1)] if len(complete) else values
    singular = np.linalg.svd(positive, compute_uv=False) if len(positive) else np.array([])
    diagnostics = {'previously_evaluated_holdouts': len(holdouts), 'surrogates': sum(t['role'] == 'surrogate' for t in targets),
                   'holdouts_with_eight_eligible_donors': len(complete), 'nonzero_complete_holdouts': len(positive),
                   'raw_eligible_holdout_by_donor_matrix_rank': int(np.linalg.matrix_rank(positive)) if len(positive) else 0,
                   'nonzero_matrix_singular_values_megabases': singular.tolist(),
                   'donor_area_counts': dict(collections.Counter(area.values())),
                   'interpretation': 'Matrix rank describes candidate-bp numerical structure only, not regional identifiability, calibration, ancestry, or validation. No NNLS fitted.'}
    for path, data in zip(paths[:2], (role_rows, donor_rows)):
        with path.open('x', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(data[0]), delimiter='\t')
            w.writeheader()
            w.writerows(data)
    with paths[2].open('x') as f:
        json.dump(diagnostics, f, indent=2)
        f.write('\n')
    print(json.dumps(diagnostics))


if __name__ == '__main__':
    main()
