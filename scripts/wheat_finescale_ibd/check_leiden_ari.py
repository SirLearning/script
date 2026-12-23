#!/usr/bin/env python3
"""Check R igraph ARIs against sklearn on the same non-isolated IDs."""
import csv
import json
from pathlib import Path

from sklearn.metrics import adjusted_rand_score

ROOT = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/52run_finescale_ibd_multiregion/ibd/six_window_release_v1')


def read(name):
    with (ROOT / name).open(newline='') as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def main():
    ref = read('leiden_membership_v2.tsv')
    loco = read('leiden_loco_membership_recheck.tsv')
    expected = read('leiden_loco_v2.tsv')
    errors = []
    max_difference = 0.0
    if len(expected) != 36 or len(loco) != 36 * 129:
        raise ValueError('Unexpected partition count')
    for row in expected:
        res, seed, omitted = row['resolution'], row['seed'], row['omitted_window']
        a = {r['sample']: r['community'] for r in ref if float(r['threshold']) == .05 and float(r['resolution']) == float(res) and r['seed'] == seed and r['community'] != 'NA'}
        b = {r['sample']: r['community'] for r in loco if float(r['resolution']) == float(res) and r['seed'] == seed and r['omitted_window'] == omitted and r['community'] != 'NA'}
        shared = sorted(a.keys() & b.keys())
        if len(shared) != int(row['common_nonisolates']) or len(shared) < 2:
            errors.append(f'{omitted}/{res}/{seed}: shared ID count')
            continue
        ari = adjusted_rand_score([a[i] for i in shared], [b[i] for i in shared])
        difference = abs(ari - float(row['adjusted_rand']))
        max_difference = max(max_difference, difference)
        if difference > 1e-12:
            errors.append(f'{omitted}/{res}/{seed}: {difference}')
    result = {'partitions': len(expected), 'max_absolute_difference': max_difference, 'errors': errors,
              'scope': 'Same reconstructed igraph partitions; sklearn independently evaluates ARI only. Not independent clustering.'}
    with (ROOT / 'leiden_ari_recheck.json').open('x') as stream:
        json.dump(result, stream, indent=2)
        stream.write('\n')
    print(json.dumps(result))
    if errors:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
