"""Validate and merge completed v1 MAC recount shards without accepting failures."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

from v1_mac_recount import metric_names


def read_tsv(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--run', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    names = metric_names()
    statuses = {}
    for folder in ('full', 'large_pilot', 'full_retry'):
        rows = read_tsv(args.run / folder / 'status.tsv')
        if len({row['chrom'] for row in rows}) != len(rows):
            raise ValueError(f'{folder}: duplicate shard statuses')
        statuses[folder] = {row['chrom']: row for row in rows}
    groups = defaultdict(Counter)
    windows10 = defaultdict(Counter)
    manifest = []
    for i in range(44):
        chrom = f'chr{i:03}'
        source = 'full' if i in (0, 2) else 'large_pilot' if i == 13 else 'full_retry'
        status = statuses[source].get(chrom)
        if not status or status['plink_exit'] != '0' or status['summarizer_exit'] != '0':
            raise ValueError(f'{chrom}: missing or unsuccessful shard')
        row = read_tsv(args.input / 'variant' / (chrom + '.counts.tsv'))[0]
        sg = row['sub_genome']
        prefix = args.run / source / chrom
        with Path(str(prefix) + '.json').open() as f:
            raw = json.load(f)
        if set(raw) - set(names):
            raise ValueError(f'{chrom}: unknown metrics')
        counts = Counter({name: int(raw.get(name, 0)) for name in names})
        if counts['sites'] != int(row['n_snp_keep80']):
            raise ValueError(f'{chrom}: site count mismatch')
        if counts['sites'] != counts['all_missing'] + sum(counts[f'mac_{k}'] for k in range(10)) + counts['mac_10_plus']:
            raise ValueError(f'{chrom}: MAC classes do not partition sites')
        if counts['mac_2'] != counts['mac2_one_hom'] + counts['mac2_two_het']:
            raise ValueError(f'{chrom}: MAC2 composition mismatch')
        if not 0 <= counts['mac_1'] - counts['c1_het'] <= counts['minor_ties']:
            raise ValueError(f'{chrom}: MAC1 composition mismatch')
        if not 0 <= counts['mac2_one_hom'] - counts['c1_hom'] <= counts['minor_ties']:
            raise ValueError(f'{chrom}: MAC2 carrier composition mismatch')
        if not counts['sites'] >= counts['mac_ge_1'] >= counts['mac_ge_2'] >= counts['mac_ge_3'] >= counts['mac_ge_5'] >= counts['mac_ge_10']:
            raise ValueError(f'{chrom}: threshold counts are not monotonic')
        shard_windows = read_tsv(Path(str(prefix) + '.windows.tsv'))
        check = Counter()
        seen_windows = set()
        for window in shard_windows:
            if window['chrom'] != str(i):
                raise ValueError(f'{chrom}: window chromosome mismatch')
            start = int(window['start_0'])
            if start < 0 or start % 1000000 or int(window['end_0']) != start + 1000000:
                raise ValueError(f'{chrom}: invalid window')
            if start in seen_windows or set(window) - set(names) - {'chrom', 'start_0', 'end_0'}:
                raise ValueError(f'{chrom}: duplicate window or unknown metric')
            seen_windows.add(start)
            values = Counter({name: int(window.get(name, 0)) for name in names})
            check.update(values)
            windows10[(chrom, sg, start // 10000000 * 10000000)].update(values)
        if any(check[name] != counts[name] for name in names):
            raise ValueError(f'{chrom}: window sums do not match totals')
        groups[sg].update(counts)
        groups['all'].update(counts)
        manifest.append([chrom, sg, source, counts['sites'], status['plink_exit'], status['summarizer_exit']])
    empty = read_tsv(args.input / 'variant' / 'chr044.counts.tsv')[0]
    if int(empty['n_snp_keep80']) != 0:
        raise ValueError('chr044 is unexpectedly nonempty')
    if groups['all']['sites'] != 2309360213:
        raise ValueError('Total does not match the independently inventoried site count')
    with (args.output / 'manifest.tsv').open('x', newline='') as f:
        w = csv.writer(f, delimiter='\t')
        w.writerow(['chrom', 'subgenome', 'source', 'sites', 'plink_exit', 'summarizer_exit'])
        w.writerows(manifest)
        w.writerow(['chr044', empty['sub_genome'], 'empty_input', 0, 'NA', 'NA'])
    with (args.output / 'subgenome.tsv').open('x', newline='') as f:
        w = csv.writer(f, delimiter='\t')
        w.writerow(['subgenome', *names])
        for sg in ('A', 'B', 'D', 'Others', 'all'):
            w.writerow([sg, *(groups[sg][n] for n in names)])
    with (args.output / 'windows_10mb.tsv').open('x', newline='') as f:
        w = csv.writer(f, delimiter='\t')
        w.writerow(['chrom', 'subgenome', 'start_0', 'end_0', *names])
        for (chrom, sg, start), values in sorted(windows10.items()):
            w.writerow([chrom, sg, start, start + 10000000, *(values[n] for n in names)])


if __name__ == '__main__':
    main()
