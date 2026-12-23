"""Compare locked MAC policies against weighted, explicitly non-truth proxies."""

import argparse
import csv
from pathlib import Path

import numpy as np
import pandas as pd

THRESHOLDS = (1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 20, 30, 40, 50)


def rules(frame):
    mac = pd.to_numeric(frame['mac'], errors='coerce')
    r = pd.to_numeric(frame['r'], errors='coerce')
    called80 = frame['missing'] * 5 <= frame['samples']
    orient = frame['tie'] == 0
    result = {f'mac_ge_{k}': mac >= k for k in THRESHOLDS}
    result['mac5_call80'] = (mac >= 5) & called80
    result['mac5_or_mac4_h0r2_call80'] = ((mac >= 5) | ((mac == 4) & (frame['h'] == 0) &
                                                          (r == 2) & called80 & orient))
    result['mac3_r2_call80'] = (mac >= 3) & (r >= 2) & called80 & orient
    result['mac2_r2_call80'] = (mac >= 2) & (r >= 2) & called80 & orient
    return result


def weighted_ratio(weight, numerator, denominator):
    den = float(weight[denominator].sum())
    return float(weight[numerator & denominator].sum() / den) if den else np.nan


def weighted_quantile(values, weights, quantile):
    if len(values) == 0:
        return np.nan
    order = np.argsort(values)
    values, weights = values[order], weights[order]
    index = np.searchsorted(np.cumsum(weights), quantile * weights.sum(), side='left')
    return float(values[min(index, len(values) - 1)])


def block_ci(frame, numerator, denominator, weight_column, seed, repetitions=200):
    tmp = frame[['arm', 'pos', weight_column]].copy()
    tmp['block'] = (tmp['pos'].astype(np.int64) - 1) // 10000000
    tmp['num'] = tmp[weight_column].to_numpy() * (numerator & denominator).to_numpy()
    tmp['den'] = tmp[weight_column].to_numpy() * denominator.to_numpy()
    blocks = tmp.groupby(['arm', 'block'], sort=True)[['num', 'den']].sum()
    rng = np.random.default_rng(seed)
    totals = np.zeros((repetitions, 2), dtype=float)
    for _, subset in blocks.groupby(level=0, sort=True):
        values = subset.to_numpy(dtype=float)
        idx = rng.integers(0, len(values), size=(repetitions, len(values)))
        totals += values[idx].sum(axis=1)
    valid = totals[:, 1] > 0
    if valid.sum() < repetitions // 2:
        return np.nan, np.nan
    return tuple(np.quantile(totals[valid, 0] / totals[valid, 1], [0.025, 0.975]))


def load_mq(root, arms):
    status = pd.read_csv(root / 'status.tsv', sep='\t', dtype={'arm': str})
    if len(status) != len(arms) or set(status['arm']) != set(arms):
        raise ValueError('Incomplete MQ status')
    tables = [pd.read_csv(root / arm / 'mq.tsv', sep='\t', dtype={'id': str}) for arm in arms]
    data = pd.concat(tables, ignore_index=True)
    if data['id'].duplicated().any():
        raise ValueError('Duplicate MQ IDs')
    return data


def load_format(root, arms):
    status = pd.read_csv(root / 'status.tsv', sep='\t', dtype={'arm': str})
    if len(status) != len(arms) or set(status['arm']) != set(arms):
        raise ValueError('Incomplete FORMAT status')
    tables = [pd.read_csv(root / arm / 'sites.tsv', sep='\t', dtype={'id': str}) for arm in arms]
    data = pd.concat(tables, ignore_index=True)
    if data['id'].duplicated().any():
        raise ValueError('Duplicate FORMAT IDs')
    return data


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--run', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--bootstrap', type=int, default=200)
    parser.add_argument('--seed', type=int, default=20261223)
    args = parser.parse_args()
    if args.bootstrap < 20:
        raise ValueError('At least 20 bootstrap replicates required')
    frame = pd.read_csv(args.run / 'site_frame_final_v2.tsv', sep='\t', dtype={'id': str})
    selected = pd.read_csv(args.run / 'format_sites.tsv', sep='\t', dtype={'id': str})
    para = pd.read_csv(args.run / 'paramask_annotations.tsv', sep='\t', dtype={'id': str})
    if len(frame) != 105000 or frame['id'].duplicated().any() or len(selected) != 2520 or selected['id'].duplicated().any():
        raise ValueError('Invalid sampled frame')
    arms = sorted(frame['arm'].unique())
    mq = load_mq(args.run / 'mq_frame_v2', arms)
    fmt = load_format(args.run / 'format_all', arms)
    frame = frame.merge(para[['id', 'paramask_region']], on='id', validate='one_to_one')
    frame = frame.merge(mq[['id', 'mq', 'status']], on='id', validate='one_to_one')
    if len(frame) != 105000:
        raise ValueError('Incomplete reference proxy join')
    frame['weight'] = 1 / frame['site_probability']
    subset = selected.merge(fmt, on='id', validate='one_to_one')
    subset = subset.merge(frame[['id', 'paramask_region', 'mq', 'status']], on='id', validate='one_to_one')
    if len(subset) != 2520:
        raise ValueError('Incomplete FORMAT join')
    subset['weight'] = subset['site_weight']
    subset['fixed1_minor_reads'] = pd.to_numeric(subset['fixed1_minor_reads'], errors='coerce')
    subset['fixed2_minor_reads'] = pd.to_numeric(subset['fixed2_minor_reads'], errors='coerce')
    frame_rows = []
    evidence_rows = []
    strata_rows = []
    mq_rows = []
    for split in ('discovery', 'heldout', 'exploratory'):
        for sg in ('all', 'A', 'B', 'D'):
            f = frame[frame['split'] == split]
            q = subset[subset['split'] == split]
            if sg != 'all':
                f, q = f[f['subgenome'] == sg], q[q['subgenome'] == sg]
            f, q = f.reset_index(drop=True), q.reset_index(drop=True)
            ones_f = pd.Series(True, index=f.index)
            weight_f = f['weight']
            flags_f = rules(f)
            flags_q = rules(q)
            if not flags_f['mac3_r2_call80'].equals(flags_f['mac2_r2_call80']):
                raise ValueError('Expected equivalent R>=2 rules')
            numeric_all = f['status'].isin(['numeric', 'numeric_duplicate_identical'])
            mq_values = pd.to_numeric(f.loc[numeric_all, 'mq'], errors='raise').to_numpy()
            mq_weights = f.loc[numeric_all, 'weight'].to_numpy()
            mq_rows.append([split, sg, len(f), int(numeric_all.sum()),
                int((f['status'] == 'dot').sum()), int((f['status'] == 'no_record').sum()),
                int((f['status'] == 'duplicate_conflict').sum()), int((mq_values == 255).sum()),
                *(weighted_quantile(mq_values, mq_weights, x) for x in (0.1, 0.5, 0.9))])
            for name, keep in flags_f.items():
                ratio = weighted_ratio(weight_f, keep, ones_f)
                lo, hi = block_ci(f, keep, ones_f, 'weight', args.seed, args.bootstrap)
                known = f['status'].isin(['numeric', 'numeric_duplicate_identical'])
                multi = f['paramask_region'] == 'multi_region'
                classified = f['paramask_region'].isin(['multi_region', 'single_region'])
                low_mq = known & (pd.to_numeric(f['mq'], errors='coerce') < 30)
                frame_rows.append([split, sg, name, len(f), int(keep.sum()), float(weight_f.sum()),
                    ratio, lo, hi, weighted_ratio(weight_f, low_mq, known & keep),
                    weighted_ratio(weight_f, multi, classified & keep), int((~known & keep).sum()),
                    weighted_ratio(weight_f, ~keep, low_mq), weighted_ratio(weight_f, ~keep, multi & classified)])
                qkeep = flags_q[name]
                valid = q['fixed1_status'] == 'valid'
                low = valid & (q['fixed1_minor_reads'] <= 1)
                supported = valid & (q['fixed1_minor_reads'] >= 2)
                supported3 = valid & (q['fixed1_minor_reads'] >= 3)
                valid2 = valid & (q['fixed2_status'] == 'valid') & (pd.to_numeric(q['c'], errors='coerce') >= 2)
                both2 = valid2 & (q['fixed1_minor_reads'] >= 2) & (q['fixed2_minor_reads'] >= 2)
                both3 = valid2 & (q['fixed1_minor_reads'] >= 3) & (q['fixed2_minor_reads'] >= 3)
                any2known = (pd.to_numeric(q['c'], errors='coerce') >= 2) & q['two_carriers_ge2'].isin(['yes', 'no'])
                any2 = q['two_carriers_ge2'] == 'yes'
                low_removed = weighted_ratio(q['weight'], ~qkeep, low)
                hi_removed = weighted_ratio(q['weight'], ~qkeep, supported)
                ci_lo, ci_hi = block_ci(q, ~qkeep, low, 'weight', args.seed, args.bootstrap)
                evidence_rows.append([split, sg, name, len(q), int(valid.sum()),
                    int((valid & qkeep).sum()), weighted_ratio(q['weight'], low, valid & qkeep),
                    low_removed, ci_lo, ci_hi, hi_removed,
                    weighted_ratio(q['weight'], supported, valid & qkeep),
                    weighted_ratio(q['weight'], ~qkeep, supported3), int((valid2 & qkeep).sum()),
                    weighted_ratio(q['weight'], both2, valid2 & qkeep),
                    weighted_ratio(q['weight'], both3, valid2 & qkeep),
                    weighted_ratio(q['weight'], any2, any2known & qkeep)])
            for name, group in q.groupby('mac_bin', sort=True):
                valid1 = group['fixed1_status'] == 'valid'
                two_eligible = pd.to_numeric(group['c'], errors='coerce') >= 2
                valid2 = two_eligible & valid1 & (group['fixed2_status'] == 'valid')
                both2 = valid2 & (group['fixed1_minor_reads'] >= 2) & (group['fixed2_minor_reads'] >= 2)
                both3 = valid2 & (group['fixed1_minor_reads'] >= 3) & (group['fixed2_minor_reads'] >= 3)
                any2known = two_eligible & group['two_carriers_ge2'].isin(['yes', 'no'])
                any2 = group['two_carriers_ge2'] == 'yes'
                numeric = group['status'].isin(['numeric', 'numeric_duplicate_identical'])
                mq_values = pd.to_numeric(group.loc[numeric, 'mq'], errors='coerce')
                strata_rows.append([split, sg, name, len(group), int(group['vcf_match'].sum()),
                    int(valid1.sum()), int(two_eligible.sum()), int(valid2.sum()),
                    weighted_ratio(group['weight'], group['fixed1_minor_reads'] <= 1, valid1),
                    weighted_ratio(group['weight'], group['fixed1_minor_reads'] >= 2, valid1),
                    weighted_ratio(group['weight'], both2, valid2), weighted_ratio(group['weight'], both3, valid2),
                    int((two_eligible & (group['two_carriers_ge2'] == 'unknown')).sum()),
                    weighted_ratio(group['weight'], any2, any2known), int(numeric.sum()),
                    float(mq_values.median()) if len(mq_values) else np.nan,
                    int((group['all_carrier_ad_complete'] == 1).sum())])
    outputs = [('frame_rules.tsv', ['split', 'subgenome', 'rule', 'sampled_sites', 'sampled_kept',
               'estimated_input_sites', 'retained_fraction', 'retained_ci_low', 'retained_ci_high',
               'low_mq_lt30_among_known_retained', 'paramask_multi_among_classified_retained', 'retained_unknown_mq_n',
               'removed_fraction_of_low_mq_known', 'removed_fraction_of_paramask_multi'], frame_rows),
               ('format_rules.tsv', ['split', 'subgenome', 'rule', 'sampled_sites', 'valid_fixed1_n',
               'valid_fixed1_retained_n', 'low_ad_le1_among_retained', 'removed_fraction_of_low_ad',
               'removed_low_ci_low', 'removed_low_ci_high', 'removed_fraction_of_supported_ad_ge2',
               'supported_ad_ge2_among_retained', 'removed_fraction_of_supported_ad_ge3',
               'valid_fixed_two_retained_n', 'fixed_two_both_ge2_retained', 'fixed_two_both_ge3_retained',
               'any_two_ge2_known_retained_opportunity_biased'], evidence_rows),
               ('format_strata.tsv', ['split', 'subgenome', 'mac_bin', 'sampled_sites', 'vcf_key_matched',
               'valid_fixed1', 'two_carrier_eligible', 'valid_fixed_two', 'fixed1_low_ad_le1',
               'fixed1_ad_ge2', 'fixed_two_both_ge2', 'fixed_two_both_ge3', 'any_two_unknown_n',
               'any_two_ge2_among_known', 'numeric_mq_n', 'median_mq_unweighted', 'all_carrier_ad_complete_n'], strata_rows),
               ('mq_status.tsv', ['split', 'subgenome', 'sampled_sites', 'numeric_n', 'dot_n', 'no_record_n',
                'duplicate_conflict_n', 'value_255_n', 'weighted_p10', 'weighted_median', 'weighted_p90'], mq_rows)]
    for filename, header, data in outputs:
        with (args.output / filename).open('x', newline='') as f:
            writer = csv.writer(f, delimiter='\t')
            writer.writerow(header)
            writer.writerows(data)


if __name__ == '__main__':
    main()
