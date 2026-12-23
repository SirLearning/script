"""Conditional random-pair and any-pair support in post-hoc call80 candidates."""

import argparse
from pathlib import Path

import pandas as pd

from mac_reliability_analyze import block_ci, load_format, weighted_ratio


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--run', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    q = pd.read_csv(a.run / 'format_sites.tsv', sep='\t', dtype={'id': str})
    q = q.merge(load_format(a.run / 'format_all', sorted(q.arm.unique())), on='id', validate='one_to_one')
    q['weight'] = q.site_weight
    for field in ('fixed1_minor_reads', 'fixed2_minor_reads'):
        q[field] = pd.to_numeric(q[field], errors='coerce')
    rows = []
    for split in ('discovery', 'heldout', 'exploratory'):
        for sg in ('all', 'A', 'B', 'D'):
            g = q[q.split == split]
            if sg != 'all':
                g = g[g.subgenome == sg]
            g = g.reset_index(drop=True)
            call = g.missing * 5 <= g.samples
            for name, keep in [('mac5', call & (g.mac >= 5)), ('mac10', call & (g.mac >= 10)),
                               ('r2', call & (g.r >= 2) & (g.tie == 0))]:
                for category in ('fixed_pair', 'any_pair'):
                    if category == 'fixed_pair':
                        known = (g.c >= 2) & (g.fixed1_status == 'valid') & (g.fixed2_status == 'valid')
                        support = (g.fixed1_minor_reads >= 2) & (g.fixed2_minor_reads >= 2)
                    else:
                        known = (g.c >= 2) & g.two_carriers_ge2.isin(['yes', 'no'])
                        support = g.two_carriers_ge2 == 'yes'
                    lo, hi = block_ci(g, support, known & keep, 'weight', 20261223, 1000)
                    rows.append((split, sg, name, category, int((known & keep).sum()),
                                 int((support & known & keep).sum()),
                                 weighted_ratio(g.weight, support, known & keep), lo, hi))
    pd.DataFrame(rows, columns=['split', 'subgenome', 'rule_call80', 'category', 'known_retained_n',
        'supported_retained_n', 'fraction_supported', 'block_ci_low', 'block_ci_high']).to_csv(
        a.output, sep='\t', index=False, mode='x')


if __name__ == '__main__':
    main()
