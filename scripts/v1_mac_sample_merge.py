"""Validate and merge corrected sample burdens and low-MAC tie classes."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--run', type=Path, required=True)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    manifest = rows(args.run / 'summary/manifest.tsv')
    full = rows(args.run / 'sample_corrected_full/status.tsv')
    pilot = rows(args.run / 'sample_corrected_validation/status.tsv')
    retry = rows(args.run / 'sample_corrected_chr043_retry/status.tsv')
    expected_chroms = {r['chrom'] for r in manifest if r['source'] != 'empty_input'}
    pilot_chroms = {'chr000', 'chr036'}
    if (len(full) != 42 or len(pilot) != 2 or
        {r['chrom'] for r in full} != expected_chroms - pilot_chroms or
        {r['chrom'] for r in pilot} != pilot_chroms or len(retry) != 1 or retry[0]['chrom'] != 'chr043'):
        raise ValueError('Incomplete or duplicated corrected status records')
    if next(r for r in full if r['chrom'] == 'chr043')['samples'] != 'ERROR':
        raise ValueError('Expected recorded chr043 failure in first batch')
    statuses = {r['chrom']: r for r in full + pilot + retry}
    metrics = ('mac1_het', 'mac1_tie', 'c1_het_oriented', 'mac2_one_hom_oriented',
               'mac2_two_het_including_ties', 'mac2_tie_alt')
    samples = defaultdict(Counter)
    group_ties = defaultdict(lambda: [0, 0, 0, 0])
    checks = []
    for row in manifest:
        chrom, sg = row['chrom'], row['subgenome']
        if row['source'] == 'empty_input':
            continue
        if chrom not in statuses or statuses[chrom]['samples'] == 'ERROR':
            raise ValueError(f'{chrom}: corrected shard not successful')
        source = ('sample_corrected_validation' if chrom in ('chr000', 'chr036') else
                  'sample_corrected_chr043_retry' if chrom == 'chr043' else 'sample_corrected_full')
        prefix = args.run / source / chrom
        selection = json.loads(Path(str(prefix) + '.selection.json').read_text())
        expected = json.loads((args.run / row['source'] / (chrom + '.json')).read_text())
        input_row = rows(args.input / 'variant' / (chrom + '.counts.tsv'))[0]
        if input_row['sub_genome'] != sg or int(input_row['n_snp_keep80']) != expected['sites']:
            raise ValueError(f'{chrom}: input manifest mismatch')
        psam = [r['#IID'] for r in rows(args.input / (chrom + '.plink2.psam'))]
        with (args.input / 'sample' / (sg + '.keep')).open() as f:
            keep = [line.strip().split()[0] for line in f if not line.startswith('#')]
        if len(psam) != len(set(psam)) or len(keep) != len(set(keep)) or set(psam) != set(keep):
            raise ValueError(f'{chrom}: PSAM/keep mismatch')
        if any(int(statuses[chrom][key]) != selection[name] for key, name in
               [('minor_ref_mac2_hom', 'minor_ref'), ('mac1_tie', 'tie1'), ('mac2_tie', 'tie2')]):
            raise ValueError(f'{chrom}: status/selector mismatch')
        ties = selection['tie_mac_1_4']
        if len(ties) != 4 or any(x < 0 for x in ties) or sum(ties) > expected.get('minor_ties', 0):
            raise ValueError(f'{chrom}: invalid tie counts')
        if selection['sites'] != expected['sites'] or selection['call_ge_98_sites'] != expected.get('call_ge_98_sites', 0):
            raise ValueError(f'{chrom}: second GT recount mismatch')
        table = rows(Path(str(prefix) + '.samples.tsv'))
        if len(table) != int(statuses[chrom]['samples']) or len({r['sample'] for r in table}) != len(table):
            raise ValueError(f'{chrom}: bad sample table')
        if [r['sample'] for r in table] != psam:
            raise ValueError(f'{chrom}: sample order mismatch')
        sums = Counter()
        for sample in table:
            values = {name: int(sample[name]) for name in metrics}
            if any(value < 0 for value in values.values()):
                raise ValueError(f'{chrom}: negative sample burden')
            if values['c1_het_oriented'] != values['mac1_het'] - values['mac1_tie']:
                raise ValueError(f'{chrom}: singleton tie mismatch')
            sums.update(values)
            samples[(sg, sample['sample'])].update(values)
            samples[(sg, sample['sample'])]['arms_observed'] += 1
        for name, target in [('mac1_het', expected.get('mac_1', 0)),
                             ('mac1_tie', selection['tie1']),
                             ('mac2_tie_alt', selection['tie2']),
                             ('c1_het_oriented', expected.get('c1_het', 0)),
                             ('mac2_one_hom_oriented', expected.get('c1_hom', 0)),
                             ('mac2_two_het_including_ties', 2 * expected.get('mac2_two_het', 0))]:
            if sums[name] != target:
                raise ValueError(f'{chrom}: {name} sum mismatch')
        for group in (sg, 'all'):
            group_ties[group] = [a + b for a, b in zip(group_ties[group], selection['tie_mac_1_4'])]
        checks.append([chrom, sg, source, len(table), selection['call_ge_98_sites'], *selection['tie_mac_1_4']])
    sizes = {'A': 5470, 'B': 5470, 'D': 5270, 'Others': 5704}
    for sg, size in sizes.items():
        values = [v for (group, _), v in samples.items() if group == sg]
        arms = 2 if sg == 'Others' else 14
        if len(values) != size or any(v['arms_observed'] != arms for v in values):
            raise ValueError(f'{sg}: incomplete sample or chromosome coverage')
    with (args.output / 'sample_burdens.tsv').open('x', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['subgenome', 'sample', 'arms_observed', *metrics])
        for (sg, sample), values in sorted(samples.items()):
            writer.writerow([sg, sample, values['arms_observed'], *(values[name] for name in metrics)])
    with (args.output / 'tie_audit.tsv').open('x', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['chrom', 'subgenome', 'source', 'samples', 'call_ge_98_sites',
                         'tie_mac1', 'tie_mac2', 'tie_mac3', 'tie_mac4'])
        writer.writerows(checks)
    with (args.output / 'tie_by_subgenome.tsv').open('x', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['subgenome', 'tie_mac1', 'tie_mac2', 'tie_mac3', 'tie_mac4'])
        for sg in ('A', 'B', 'D', 'Others', 'all'):
            writer.writerow([sg, *group_ties[sg]])


if __name__ == '__main__':
    main()
