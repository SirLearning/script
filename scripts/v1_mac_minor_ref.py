"""Identify strict minor-REF MAC2 homozygous carrier sites from GT counts."""

import argparse
import json
import sys
from contextlib import ExitStack
from pathlib import Path

import pandas as pd


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--gcount', type=Path, required=True)
    parser.add_argument('--ids', type=Path, required=True)
    parser.add_argument('--tie1', type=Path, required=True)
    parser.add_argument('--tie2', type=Path, required=True)
    parser.add_argument('--expected', type=int, required=True)
    parser.add_argument('--summary', type=Path, required=True)
    parser.add_argument('--samples', type=int, required=True)
    args = parser.parse_args()
    selected = set()
    ties = tie1_count = alt_minor = total = call98 = 0
    tie_mac = [0] * 5
    with ExitStack() as stack:
        out = stack.enter_context(args.ids.open('x'))
        tie1_out = stack.enter_context(args.tie1.open('x'))
        tie2_out = stack.enter_context(args.tie2.open('x'))
        source = sys.stdin if str(args.gcount) == '-' else args.gcount
        for frame in pd.read_csv(source, sep='\t', chunksize=500000,
                                 dtype={'ID': str}, keep_default_na=False,
                                 usecols=['ID', 'HOM_REF_CT', 'HET_REF_ALT_CTS', 'HOM_ALT1_CT',
                                          'HAP_REF_CT', 'HAP_ALT_CTS', 'MISSING_CT']):
            total += len(frame)
            ref, het, alt = (frame[k] for k in ('HOM_REF_CT', 'HET_REF_ALT_CTS', 'HOM_ALT1_CT'))
            missing = frame['MISSING_CT']
            if (frame['HAP_REF_CT'] != 0).any() or (frame['HAP_ALT_CTS'] != 0).any() or ((ref + het + alt + missing) != args.samples).any():
                raise ValueError('Invalid ploidy or genotype totals')
            call98 += int((missing * 100 <= args.samples * 2).sum())
            a1, a2 = 2 * ref + het, 2 * alt + het
            for k in range(1, 5):
                tie_mac[k] += int(((a1 == k) & (a2 == k)).sum())
            is_ref = (ref == 1) & (het == 0) & (alt > 1)
            is_alt = (alt == 1) & (het == 0) & (ref > 1)
            is_tie1 = (ref == 0) & (het == 1) & (alt == 0)
            is_tie2 = (ref == 1) & (het == 0) & (alt == 1)
            ties += int(is_tie2.sum())
            tie1_count += int(is_tie1.sum())
            alt_minor += int(is_alt.sum())
            for variant_id in frame.loc[is_ref, 'ID']:
                if not variant_id or any(c.isspace() for c in variant_id):
                    raise ValueError('Invalid selected ID')
                if variant_id in selected:
                    raise ValueError(f'Duplicate selected ID: {variant_id}')
                selected.add(variant_id)
                out.write(f'{variant_id}\n')
            for variant_id in frame.loc[is_tie1, 'ID']:
                if not variant_id or any(c.isspace() for c in variant_id):
                    raise ValueError('Invalid selected ID')
                if variant_id in selected:
                    raise ValueError(f'Duplicate selected ID: {variant_id}')
                selected.add(variant_id)
                tie1_out.write(f'{variant_id}\n')
            for variant_id in frame.loc[is_tie2, 'ID']:
                if not variant_id or any(c.isspace() for c in variant_id):
                    raise ValueError('Invalid selected ID')
                if variant_id in selected:
                    raise ValueError(f'Duplicate selected ID: {variant_id}')
                selected.add(variant_id)
                tie2_out.write(f'{variant_id}\n')
    if total != args.expected:
        raise ValueError(f'Expected {args.expected} rows, got {total}')
    summary = {'sites': total, 'minor_ref': len(selected) - ties - tie1_count,
               'minor_alt': alt_minor, 'tie1': tie1_count, 'tie2': ties,
               'call_ge_98_sites': call98, 'tie_mac_1_4': tie_mac[1:]}
    with args.summary.open('x') as out:
        json.dump(summary, out, sort_keys=True)
    print(summary)


if __name__ == '__main__':
    main()
