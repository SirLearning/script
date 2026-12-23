"""Build the documented deterministic common-wheat sensitivity cohorts."""

import argparse
import csv
import random
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--annotation', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--seed', type=int, default=20261219)
    args = parser.parse_args()
    with args.annotation.open() as f:
        records = list(csv.DictReader(f, delimiter='\t'))
    panels = []
    for number in (1, 3, 5):
        with (args.input / f'chr{number:03}.plink2.psam').open() as f:
            panels.append({r['#IID'] for r in csv.DictReader(f, delimiter='\t')})
    intersection = set.intersection(*panels)
    selected = [r for r in records if r['sample'] in intersection and
                r['ploidy_classified'] == 'AABBDD' and r['species'] == 'aestivum']
    groups = {}
    for row in sorted(selected, key=lambda r: r['sample']):
        groups.setdefault(row['canonical_group_key'] or 'sample:' + row['sample'], row['sample'])
    landrace = sorted(r['sample'] for r in selected if r['biological_status'] == 'Traditional cultivar/landrace')
    improved = sorted(r['sample'] for r in selected if r['biological_status'] == 'Advanced or improved cultivar')
    n = min(len(landrace), len(improved))
    rng = random.Random(args.seed)
    sets = {'common_aestivum': sorted(r['sample'] for r in selected),
            'canonical_one': sorted(groups.values()),
            'landrace_equal': sorted(rng.sample(landrace, n)),
            'improved_equal': sorted(rng.sample(improved, n))}
    for name, ids in sets.items():
        if len(ids) != len(set(ids)):
            raise ValueError(f'{name}: duplicate sample IDs')
        with (args.output / (name + '.keep')).open('x') as out:
            out.write('#IID\n' + '\n'.join(ids) + '\n')


if __name__ == '__main__':
    main()
