"""Additional fixed-pair and genotype-stratified proxy analyses."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from mac_reliability_analyze import block_ci, load_format, load_mq, rules, weighted_ratio


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--run', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    q = pd.read_csv(args.run / 'format_sites.tsv', sep='\t', dtype={'id': str})
    arms = sorted(q.arm.unique())
    q = q.merge(load_format(args.run / 'format_all', arms), on='id', validate='one_to_one')
    q = q.merge(load_mq(args.run / 'mq_frame_v2', arms)[['id', 'mq', 'status']], on='id', validate='one_to_one')
    q['weight'] = q.site_weight
    q['fixed1_minor_reads'] = pd.to_numeric(q.fixed1_minor_reads, errors='coerce')
    q['fixed2_minor_reads'] = pd.to_numeric(q.fixed2_minor_reads, errors='coerce')
    rows, post = [], []
    for split in ('discovery', 'heldout', 'exploratory'):
        for sg in ('all', 'A', 'B', 'D'):
            g = q[q.split == split]
            if sg != 'all':
                g = g[g.subgenome == sg]
            g = g.reset_index(drop=True)
            valid1 = g.fixed1_status == 'valid'
            eligible = (g.c >= 2) & valid1 & (g.fixed2_status == 'valid')
            allsites = valid1
            for rule, keep in rules(g).items():
                for category in ('fixed2_ge2', 'fixed2_ge3', 'any2_ge2', 'any2_ge3'):
                    threshold = int(category[-1])
                    if category.startswith('fixed'):
                        known = eligible
                        support = (g.fixed1_minor_reads >= threshold) & (g.fixed2_minor_reads >= threshold)
                    else:
                        field = g[f'two_carriers_ge{threshold}']
                        known = (g.c >= 2) & field.isin(['yes', 'no'])
                        support = field == 'yes'
                    loss = weighted_ratio(g.weight, ~keep, known & support)
                    lo, hi = block_ci(g, ~keep, known & support, 'weight', 20261223, 100)
                    retained = weighted_ratio(g.weight, support, known & keep)
                    rlo, rhi = block_ci(g, support, known & keep, 'weight', 20261223, 100)
                    overall = weighted_ratio(g.weight, support, allsites)
                    rows.append((split, sg, rule, category, len(g), int(known.sum()), int((known & keep).sum()),
                                 int((known & support).sum()), loss, lo, hi, retained, rlo, rhi, overall))
                for genotype, gt in [('het', '0/1'), ('hom_minor', '1/1')]:
                    # Decoder records GT relative to BED A1, so either homozygote may carry minor.
                    subset = valid1 & ((g.carrier_gt == gt) if genotype == 'het' else g.carrier_gt.isin(['0/0', '1/1']))
                    low = g.fixed1_minor_reads <= 1
                    lo, hi = block_ci(g, low, subset & keep, 'weight', 20261223, 100)
                    rows.append((split, sg, rule, f'{genotype}_low1', len(g), int(subset.sum()),
                                 int((subset & keep).sum()), int((subset & low).sum()),
                                 weighted_ratio(g.weight, ~keep, subset & low), np.nan, np.nan,
                                 weighted_ratio(g.weight, low, subset & keep), lo, hi, np.nan))
            known_mq = g.status.isin(['numeric', 'numeric_duplicate_identical'])
            mq = pd.to_numeric(g.mq, errors='coerce')
            for threshold in (2, 3, 5):
                base = (g.mac >= threshold) & known_mq & valid1
                passing = base & (mq >= 30)
                low = g.fixed1_minor_reads <= 1
                supported = g.fixed1_minor_reads >= 2
                post.append((split, sg, threshold, int(base.sum()), int(passing.sum()),
                             weighted_ratio(g.weight, passing, base),
                             weighted_ratio(g.weight, low, base), weighted_ratio(g.weight, low, passing),
                             weighted_ratio(g.weight, ~passing, base & supported)))
    pd.DataFrame(rows, columns=['split', 'subgenome', 'rule', 'category', 'sampled', 'known_n',
        'known_retained_n', 'supported_n', 'removed_supported_fraction', 'removed_ci_low', 'removed_ci_high',
        'support_fraction_retained', 'support_ci_low', 'support_ci_high', 'support_fraction_all_sites']).to_csv(
        args.output / 'pair_and_gt_rules.tsv', sep='\t', index=False, mode='x')
    pd.DataFrame(post, columns=['split', 'subgenome', 'mac', 'known_base_n', 'known_passing_n',
        'pass_among_known_base', 'fixed1_low1_base', 'fixed1_low1_passing', 'supported_ge2_removed']).to_csv(
        args.output / 'posthoc_mq_rules.tsv', sep='\t', index=False, mode='x')


if __name__ == '__main__':
    main()
