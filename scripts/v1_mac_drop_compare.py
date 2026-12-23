"""Compare a fixed site set before and after a true sample-removal recount."""

import argparse
import csv
import hashlib
import itertools
import json
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--old-gcount', type=Path, required=True)
    parser.add_argument('--new-gcount', type=Path, required=True)
    parser.add_argument('--old-summary', type=Path, required=True)
    parser.add_argument('--new-summary', type=Path, required=True)
    parser.add_argument('--sample-burden', type=Path, required=True)
    parser.add_argument('--sample', required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    digest = hashlib.sha256()
    keys = ('#CHROM', 'POS', 'ID', 'REF', 'ALT')
    n = 0
    with args.old_gcount.open() as a, args.new_gcount.open() as b:
        for old, new in itertools.zip_longest(csv.DictReader(a, delimiter='\t'), csv.DictReader(b, delimiter='\t')):
            if old is None or new is None or any(old[k] != new[k] for k in keys):
                raise ValueError('Ordered variant keys differ')
            digest.update(('\t'.join(old[k] for k in keys) + '\n').encode())
            n += 1
    with args.sample_burden.open() as f:
        selected = [r for r in csv.DictReader(f, delimiter='\t') if r['sample'] == args.sample]
    if len(selected) != 1:
        raise ValueError('Sample missing or duplicated')
    old, new = json.loads(args.old_summary.read_text()), json.loads(args.new_summary.read_text())
    if old['sites'] != n or new['sites'] != n:
        raise ValueError('Site total mismatch')
    names = ('sites', 'all_missing', 'mac_0', 'mac_1', 'mac_2', 'c1_het', 'c1_hom',
             'carriers_ge_2', 'mac_ge_5', 'minor_ties')
    with args.output.open('x', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['metric', 'before', 'after_real_recount', 'difference', 'fixed_original_minus_sample'])
        for name in names:
            before, after = old.get(name, 0), new.get(name, 0)
            fixed = ''
            if name == 'mac_1':
                fixed = before - int(selected[0]['mac1_het'])
            elif name == 'c1_hom':
                fixed = before - int(selected[0]['mac2_one_hom'])
            writer.writerow([name, before, after, after - before, fixed])
    with Path(str(args.output) + '.audit.json').open('x') as f:
        json.dump({'ordered_site_keys': n, 'sha256': digest.hexdigest(), 'sample_removed': args.sample,
                   'note': 'fixed original minus sample is not a post-exclusion recount'}, f, indent=2)
        f.write('\n')


if __name__ == '__main__':
    main()
