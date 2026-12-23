"""Reservoir-sample MAC 3–9 sites by minor-genotype composition."""

import argparse
import csv
import json
import random
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--gcount', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--seed', type=int, default=20261219)
    parser.add_argument('--per-class', type=int, default=100)
    args = parser.parse_args()
    strata = ('mac3', 'mac4_h0r2', 'mac4_h2r1', 'mac4_h4r0', 'mac5to9')
    reservoirs = {name: [] for name in strata}
    counts = {name: 0 for name in strata}
    rng = random.Random(args.seed)
    total = 0
    with args.gcount.open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            total += 1
            ref, het, alt = (int(row[key]) for key in ('HOM_REF_CT', 'HET_REF_ALT_CTS', 'HOM_ALT1_CT'))
            a, b = 2 * ref + het, 2 * alt + het
            if a == b:
                continue
            mac = min(a, b)
            r = ref if a < b else alt
            if mac == 3:
                label = 'mac3'
            elif mac == 4:
                label = f'mac4_h{het}r{r}'
            elif 5 <= mac <= 9:
                label = 'mac5to9'
            else:
                continue
            if label not in reservoirs:
                raise ValueError('Unexpected diploid MAC composition')
            counts[label] += 1
            record = {'id': row['ID'], 'chrom': row['#CHROM'], 'pos': row['POS'],
                      'ref': row['REF'], 'alt': row['ALT'], 'minor': row['REF'] if a < b else row['ALT'],
                      'mac': mac, 'h': het, 'r': r, 'c': het + r, 'stratum': label}
            bucket = reservoirs[label]
            if len(bucket) < args.per_class:
                bucket.append(record)
            else:
                index = rng.randrange(counts[label])
                if index < args.per_class:
                    bucket[index] = record
    if total != 2136732:
        raise ValueError('Sampling frame size differs from chr036 input')
    selected = sorted((r for bucket in reservoirs.values() for r in bucket), key=lambda r: int(r['pos']))
    if len({r['id'] for r in selected}) != len(selected):
        raise ValueError('Duplicate sampled variant ID')
    with (args.output / 'selected.ids').open('x') as out:
        out.writelines(r['id'] + '\n' for r in selected)
    fields = ['id', 'chrom', 'pos', 'ref', 'alt', 'minor', 'mac', 'h', 'r', 'c', 'stratum', 'probability']
    with (args.output / 'frame_sample.tsv').open('x', newline='') as out:
        writer = csv.DictWriter(out, fieldnames=fields, delimiter='\t')
        writer.writeheader()
        for row in selected:
            row['probability'] = min(args.per_class, counts[row['stratum']]) / counts[row['stratum']]
            writer.writerow(row)
    with (args.output / 'frame.json').open('x') as out:
        json.dump({'seed': args.seed, 'per_class': args.per_class, 'sites': total,
                   'frame_counts': counts, 'sampling': 'within-stratum uniform reservoir'}, out, indent=2)
        out.write('\n')


if __name__ == '__main__':
    main()
