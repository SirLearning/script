"""Describe burden concentration by annotated cohort; do not infer causation."""

import argparse
import csv
from pathlib import Path

import pandas as pd


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--burdens', type=Path, required=True)
    parser.add_argument('--annotation-dir', type=Path, required=True)
    parser.add_argument('--d-annotation', type=Path, required=True)
    parser.add_argument('--wap', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    burdens = pd.read_csv(args.burdens, sep='\t')
    wap = pd.read_csv(args.wap, sep='\t', usecols=['sample', 'genome_mean', 'dup_group_size'])
    if wap['sample'].duplicated().any():
        raise ValueError('Duplicate WAP sample IDs')
    groups = []
    top = []
    for sg in ('A', 'B', 'D', 'Others'):
        source = args.d_annotation if sg == 'D' else args.annotation_dir / (sg + '.tsv')
        annotation = pd.read_csv(source, sep='\t', keep_default_na=False)
        frame = burdens[burdens['subgenome'] == sg].merge(annotation, on='sample', validate='one_to_one')
        if len(frame) != len(burdens[burdens['subgenome'] == sg]):
            raise ValueError(f'{sg}: unmatched sample annotations')
        frame = frame.merge(wap, on='sample', how='left', validate='one_to_one')
        frame['cohort'] = 'other_or_unknown'
        frame.loc[(frame['ploidy_classified'] == 'AABBDD') & (frame['species'] == 'aestivum'), 'cohort'] = 'AABBDD_aestivum'
        for label, data in frame.groupby('cohort', sort=True):
            groups.append({'subgenome': sg, 'cohort': label, 'samples': len(data),
                           'mac1_sum': int(data['mac1_het'].sum()), 'mac1_median': float(data['mac1_het'].median()),
                           'c1_hom_sum': int(data['mac2_one_hom_oriented'].sum()),
                           'c1_hom_median': float(data['mac2_one_hom_oriented'].median())})
        ordered = frame.sort_values(['mac2_one_hom_oriented', 'sample'], ascending=[False, True]).head(10)
        top.append(ordered[['subgenome', 'sample', 'cohort', 'ploidy_classified', 'species', 'population',
                            'biological_status', 'canonical_group_key', 'bam_count', 'genome_mean',
                            'dup_group_size', 'mac1_het', 'mac2_one_hom_oriented']])
    with (args.output / 'burden_by_cohort.tsv').open('x', newline='') as out:
        writer = csv.DictWriter(out, fieldnames=list(groups[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(groups)
    pd.concat(top).to_csv(args.output / 'burden_top_samples.tsv', sep='\t', index=False, mode='x')


if __name__ == '__main__':
    main()
