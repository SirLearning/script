"""Post-hoc common call-rate policy comparisons; not independent validation."""

import argparse
from pathlib import Path

import pandas as pd

from mac_reliability_analyze import load_format, load_mq, weighted_ratio


def policies(d):
    call = d.missing * 5 <= d.samples
    result = {f'call80_mac{k}': call & (d.mac >= k) for k in (4, 5, 6, 8, 10, 15, 20)}
    result.update({f'call80_r{k}': call & (d.r >= k) & (d.tie == 0) for k in (1, 2)})
    return result


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--run', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    frame = pd.read_csv(a.run / 'site_frame_final_v2.tsv', sep='\t', dtype={'id': str})
    arms = sorted(frame.arm.unique())
    para = pd.read_csv(a.run / 'paramask_annotations.tsv', sep='\t', dtype={'id': str})
    mq = load_mq(a.run / 'mq_frame_v2', arms)
    frame = frame.merge(para[['id', 'paramask_region']], on='id', validate='one_to_one')
    frame = frame.merge(mq[['id', 'mq', 'status']], on='id', validate='one_to_one')
    frame['weight'] = 1 / frame.site_probability
    q = pd.read_csv(a.run / 'format_sites.tsv', sep='\t', dtype={'id': str})
    q = q.merge(load_format(a.run / 'format_all', arms), on='id', validate='one_to_one')
    q['weight'] = q.site_weight
    q.fixed1_minor_reads = pd.to_numeric(q.fixed1_minor_reads, errors='coerce')
    rows = []
    for split in ('discovery', 'heldout', 'exploratory'):
        for sg in ('all', 'A', 'B', 'D'):
            f, s = frame[frame.split == split], q[q.split == split]
            if sg != 'all':
                f, s = f[f.subgenome == sg], s[s.subgenome == sg]
            f, s = f.reset_index(drop=True), s.reset_index(drop=True)
            for name, keep in policies(f).items():
                qkeep = policies(s)[name]
                known = f.status.isin(['numeric', 'numeric_duplicate_identical'])
                low = pd.to_numeric(f.mq, errors='coerce') < 30
                classified = f.paramask_region.isin(['single_region', 'multi_region'])
                multi = f.paramask_region == 'multi_region'
                valid = s.fixed1_status == 'valid'
                carrier_support = s.fixed1_minor_reads >= 2
                pair_known = (s.c >= 2) & s.two_carriers_ge2.isin(['yes', 'no'])
                pair_support = s.two_carriers_ge2 == 'yes'
                rows.append((split, sg, name, len(f), int(keep.sum()),
                    weighted_ratio(f.weight, keep, pd.Series(True, index=f.index)),
                    int((known & keep).sum()), int((~known & keep).sum()),
                    weighted_ratio(f.weight, low, known & keep),
                    int((classified & keep).sum()), weighted_ratio(f.weight, multi, classified & keep),
                    int((valid & qkeep).sum()), weighted_ratio(s.weight, carrier_support, valid & qkeep),
                    int((pair_known & qkeep).sum()), weighted_ratio(s.weight, pair_support, pair_known & qkeep),
                    weighted_ratio(s.weight, ~qkeep, valid & carrier_support),
                    weighted_ratio(s.weight, ~qkeep, pair_known & pair_support)))
    pd.DataFrame(rows, columns=['split', 'subgenome', 'rule', 'frame_n', 'frame_retained_n',
        'fraction_all_input_retained', 'mq_known_retained_n', 'mq_unknown_retained_n', 'low_mq_fraction_known',
        'paramask_classified_retained_n', 'multi_fraction_classified', 'valid_fixed1_retained_n',
        'fixed1_ge2_fraction_valid', 'two_carrier_known_retained_n', 'any2_ge2_fraction_known',
        'lost_fraction_fixed1_ge2', 'lost_fraction_any2_ge2']).to_csv(a.output, sep='\t', index=False, mode='x')


if __name__ == '__main__':
    main()
