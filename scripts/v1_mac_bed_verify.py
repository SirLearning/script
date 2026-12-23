"""Independently decode selected BED genotypes and verify correction vectors."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--dir', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    root = args.dir
    groups = {name: set((root / filename).read_text().splitlines()) for name, filename in
              (('ref', 'minor_ref_v2.ids'), ('tie1', 'tie1.ids'), ('tie2', 'tie2.ids'))}
    variants = [line.split() for line in (root / 'verification.bim').open()]
    samples = [line.split()[1] for line in (root / 'verification.fam').open()]
    mapping = {row[1]: row for row in variants}
    if len(mapping) != len(variants) or set(mapping) != set.union(*groups.values()):
        raise ValueError('BED variant IDs differ from selected IDs')
    found = set()
    with (root / 'mac2.gcount').open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            if row['ID'] in mapping:
                bim = mapping[row['ID']]
                if row['REF'] != bim[5] or row['ALT'] != bim[4]:
                    raise ValueError('BED allele direction mismatch')
                found.add(row['ID'])
    if found != set(mapping):
        raise ValueError('Selected allele keys missing from source')
    width = (len(samples) + 3) // 4
    with (root / 'verification.bed').open('rb') as f:
        if f.read(3) != b'\x6c\x1b\x01':
            raise ValueError('Not variant-major BED')
        raw = np.frombuffer(f.read(), dtype=np.uint8)
    if len(raw) != len(variants) * width:
        raise ValueError('BED length mismatch')
    packed = raw.reshape(len(variants), width)
    calls = np.stack([(packed >> shift) & 3 for shift in (0, 2, 4, 6)], axis=2)
    calls = calls.reshape(len(variants), -1)[:, :len(samples)]
    vectors = {name: np.zeros(len(samples), dtype=np.int64) for name in groups}
    for i, row in enumerate(variants):
        group = next(name for name, members in groups.items() if row[1] in members)
        a, h, r = calls[i] == 0, calls[i] == 2, calls[i] == 3
        if group == 'ref':
            if r.sum() != 1 or h.any() or a.sum() <= 1:
                raise ValueError('Invalid minor REF genotype')
            vectors[group] += r
        elif group == 'tie1':
            if h.sum() != 1 or r.any() or a.any():
                raise ValueError('Invalid MAC1 tie genotype')
            vectors[group] += h
        else:
            if h.any() or r.sum() != 1 or a.sum() != 1:
                raise ValueError('Invalid MAC2 tie genotype')
            vectors[group] += a
    for name, filename, column in [('ref', 'ref_correction.scount', 'HOM_REF_CT'),
                                   ('tie1', 'tie1_samples.scount', 'HET_CT'),
                                   ('tie2', 'tie2_samples.scount', 'HOM_ALT_CT')]:
        rows = table(root / filename)
        if [r['#IID'] for r in rows] != samples or not np.array_equal(
                vectors[name], np.array([int(r[column]) for r in rows])):
            raise ValueError(f'{name}: per-sample BED verification failed')
    with args.output.open('x') as out:
        json.dump({'samples': len(samples), 'sites': len(variants),
                   'counts': {k: int(v.sum()) for k, v in vectors.items()},
                   'alleles_and_sample_vectors_match': True}, out, indent=2)
        out.write('\n')


if __name__ == '__main__':
    main()
