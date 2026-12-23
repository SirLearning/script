"""Decode uniformly sampled PGEN-derived BED sites and one random carrier."""

import argparse
import csv
import random
from pathlib import Path

import numpy as np


def mac_bin(mac):
    if mac in (0, 1, 2, 3, 4):
        return str(mac)
    if mac < 10:
        return '5-9'
    if mac < 20:
        return '10-19'
    if mac < 50:
        return '20-49'
    return '50+'


def decode(prefix, sg, split, probability, seed):
    variants = [line.split() for line in Path(str(prefix) + '.bim').open()]
    samples = [line.split()[1] for line in Path(str(prefix) + '.fam').open()]
    width = (len(samples) + 3) // 4
    bed = Path(str(prefix) + '.bed')
    with bed.open('rb') as f:
        if f.read(3) != b'\x6c\x1b\x01':
            raise ValueError('Expected variant-major PLINK BED')
    if bed.stat().st_size != 3 + len(variants) * width:
        raise ValueError('BED size mismatch')
    raw = np.memmap(bed, dtype=np.uint8, mode='r', offset=3, shape=(len(variants), width))
    rng = random.Random(seed)
    for start in range(0, len(variants), 512):
        packed = np.asarray(raw[start:start + 512])
        calls = np.stack([(packed >> shift) & 3 for shift in (0, 2, 4, 6)], axis=2)
        calls = calls.reshape(len(packed), -1)[:, :len(samples)]
        for idx, gt in enumerate(calls):
            variant = variants[start + idx]
            hom_alt = int((gt == 0).sum())
            het = int((gt == 2).sum())
            hom_ref = int((gt == 3).sum())
            missing = int((gt == 1).sum())
            an = 2 * (hom_alt + het + hom_ref)
            ac = 2 * hom_alt + het
            mac = min(ac, an - ac) if an else None
            tie = an > 0 and 2 * ac == an
            minor_is_alt = 2 * ac < an
            r = hom_alt if minor_is_alt else hom_ref
            c = het + r if an and not tie else None
            if c is not None and mac != het + 2 * r:
                raise ValueError('MAC/H/R mismatch')
            carrier = ''
            carrier_gt = ''
            carrier2 = ''
            carrier2_gt = ''
            if c:
                minor_hom_code = 0 if minor_is_alt else 3
                indices = np.flatnonzero((gt == 2) | (gt == minor_hom_code))
                if len(indices) != c:
                    raise ValueError('Carrier count mismatch')
                selected = int(indices[rng.randrange(c)])
                carrier = samples[selected]
                carrier_gt = '0/1' if gt[selected] == 2 else ('1/1' if minor_is_alt else '0/0')
                if c >= 2:
                    remaining = indices[indices != selected]
                    selected2 = int(remaining[rng.randrange(c - 1)])
                    carrier2 = samples[selected2]
                    carrier2_gt = '0/1' if gt[selected2] == 2 else ('1/1' if minor_is_alt else '0/0')
            yield [prefix.name, sg, split, variant[0], variant[3], variant[1], variant[5], variant[4],
                   an, ac, mac if mac is not None else '', mac_bin(mac) if mac is not None else 'all_missing', het, r if not tie and an else '',
                   c if c is not None else '', missing, len(samples), int(tie), probability,
                   carrier, carrier_gt, 1 / c if c else '', carrier2, carrier2_gt,
                   1 / (c - 1) if c and c >= 2 else '']


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--run', type=Path, action='append', required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--seed', type=int, default=20261221)
    args = parser.parse_args()
    entries = []
    for run in args.run:
        with (run / 'extract_status.tsv').open() as f:
            entries.extend((run, row) for row in csv.DictReader(f, delimiter='\t'))
    if not entries or len({row['chrom'] for _, row in entries}) != len(entries):
        raise ValueError('Empty or duplicated sampled arms')
    expected = {1, 3, 5, 7, 9, 11, 14, 16, 18, 20, 22, 24,
                25, 27, 29, 31, 33, 35, 37, 39, 41}
    if {int(row['chrom'][3:]) for _, row in entries} != expected:
        raise ValueError('Expected the locked 21-arm sampling design')
    for _, row in entries:
        number = int(row['chrom'][3:])
        sg = ('A', 'A', 'B', 'B', 'D', 'D')[(number - 1) % 6]
        group = (number - 1) // 6 + 1
        expected_split = 'discovery' if group in (1, 3, 5) else 'heldout'
        if row['subgenome'] != sg or row['split'] != expected_split or int(row['selected']) != 5000:
            raise ValueError(f"{row['chrom']}: arm design mismatch")
    with args.output.open('x', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['arm', 'subgenome', 'split', 'chrom', 'pos', 'id', 'ref', 'alt',
                         'an', 'ac', 'mac', 'mac_bin', 'h', 'r', 'c', 'missing', 'samples',
                         'tie', 'site_probability', 'carrier', 'carrier_gt', 'carrier_probability',
                         'carrier2', 'carrier2_gt', 'carrier2_probability_conditional'])
        for run, entry in sorted(entries, key=lambda item: item[1]['chrom']):
            seed = args.seed + int(entry['chrom'][3:])
            split = 'exploratory' if entry['chrom'] in ('chr031', 'chr033', 'chr035') else entry['split']
            writer.writerows(decode(run / entry['chrom'], entry['subgenome'], split,
                                    float(entry['probability']), seed))


if __name__ == '__main__':
    main()
