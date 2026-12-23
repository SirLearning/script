"""Post-hoc incremental losses conditional on the same call >= 80% baseline."""

import argparse
from pathlib import Path

import pandas as pd

from mac_reliability_analyze import load_format, weighted_ratio
from mac_reliability_posthoc import policies


def candidates(d):
    x = policies(d)
    call = d.missing * 5 <= d.samples
    x['call80_mac5_r1'] = call & (d.mac >= 5) & (d.r >= 1) & (d.tie == 0)
    x['call80_mac5_r2'] = call & (d.mac >= 5) & (d.r >= 2) & (d.tie == 0)
    x['call80_mac5_or_mac4_h0r2'] = call & ((d.mac >= 5) | ((d.mac == 4) & (d.h == 0) & (d.r == 2) & (d.tie == 0)))
    return x


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--run', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    frame = pd.read_csv(a.run / 'site_frame_final_v2.tsv', sep='\t', dtype={'id': str})
    frame['weight'] = 1 / frame.site_probability
    q = pd.read_csv(a.run / 'format_sites.tsv', sep='\t', dtype={'id': str})
    q = q.merge(load_format(a.run / 'format_all', sorted(frame.arm.unique())), on='id', validate='one_to_one')
    q['weight'] = q.site_weight
    q.fixed1_minor_reads = pd.to_numeric(q.fixed1_minor_reads, errors='coerce')
    rows = []
    for split in ('discovery', 'heldout', 'exploratory'):
        for sg in ('all', 'A', 'B', 'D'):
            f, s = frame[frame.split == split], q[q.split == split]
            if sg != 'all':
                f, s = f[f.subgenome == sg], s[s.subgenome == sg]
            f, s = f.reset_index(drop=True), s.reset_index(drop=True)
            call_f = f.missing * 5 <= f.samples
            call_s = s.missing * 5 <= s.samples
            for name, keep in candidates(f).items():
                qkeep = candidates(s)[name]
                fixed = (s.fixed1_status == 'valid') & (s.fixed1_minor_reads >= 2) & call_s
                any2 = (s.c >= 2) & (s.two_carriers_ge2 == 'yes') & call_s
                two = (s.c >= 2) & (s.fixed1_status == 'valid') & (s.fixed2_status == 'valid') & call_s
                r1 = pd.to_numeric(s.fixed1_minor_reads, errors='coerce')
                r2 = pd.to_numeric(s.fixed2_minor_reads, errors='coerce')
                fixedtwo = two & (r1 >= 2) & (r2 >= 2)
                rows.append((split, sg, name, int(call_f.sum()), int(keep.sum()),
                    weighted_ratio(f.weight, keep, call_f), int(fixed.sum()),
                    weighted_ratio(s.weight, ~qkeep, fixed), int(any2.sum()),
                    weighted_ratio(s.weight, ~qkeep, any2), int(fixedtwo.sum()),
                    weighted_ratio(s.weight, ~qkeep, fixedtwo)))
    pd.DataFrame(rows, columns=['split', 'subgenome', 'rule', 'call80_frame_n', 'retained_frame_n',
        'retained_fraction_within_call80', 'fixed1_supported_call80_n', 'fixed1_supported_incremental_loss',
        'any2_supported_call80_n', 'any2_supported_incremental_loss',
        'fixed2_supported_call80_n', 'fixed2_supported_incremental_loss']).to_csv(a.output, sep='\t', index=False, mode='x')


if __name__ == '__main__':
    main()
