"""Validate full MAC4 composition scans against independent GT summaries."""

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
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    manifest = rows(args.run / 'summary/manifest.tsv')
    statuses = rows(args.run / 'mac4_full/status.tsv')
    expected = {r['chrom'] for r in manifest if r['source'] != 'empty_input'}
    if (len(manifest) != 45 or {r['chrom'] for r in manifest} != {f'chr{i:03}' for i in range(45)} or
        [(r['chrom'], r['sites']) for r in manifest if r['source'] == 'empty_input'] != [('chr044', '0')]):
        raise ValueError('Invalid 45-arm input manifest')
    if len(statuses) != 44 or {r['chrom'] for r in statuses} != expected:
        raise ValueError('Incomplete or duplicate MAC4 status records')
    if any(r['plink_exit'] != '0' or r['summarizer_exit'] != '0' for r in statuses):
        raise ValueError('Failed MAC4 shard')
    aggregate = defaultdict(Counter)
    evidence = []
    for row in manifest:
        chrom, sg = row['chrom'], row['subgenome']
        if row['source'] == 'empty_input':
            continue
        original = json.loads((args.run / row['source'] / (chrom + '.json')).read_text())
        new = json.loads((args.run / 'mac4_full' / (chrom + '.json')).read_text())
        corrected_dir = ('sample_corrected_validation' if chrom in ('chr000', 'chr036') else
                         'sample_corrected_chr043_retry' if chrom == 'chr043' else 'sample_corrected_full')
        selection = json.loads((args.run / corrected_dir / (chrom + '.selection.json')).read_text())
        if new['sites'] != original['sites'] or new['mac4_total'] != original.get('mac_4', 0):
            raise ValueError(f'{chrom}: MAC4 total mismatch')
        if any(not isinstance(value, int) or value < 0 for value in new.values()):
            raise ValueError(f'{chrom}: invalid negative or noninteger metric')
        for tie in ('oriented', 'tie'):
            for h, r in ((0, 2), (2, 1), (4, 0)):
                name = f'{tie}_h{h}r{r}'
                series = [new[name], *(new[f'{name}_call{rate}'] for rate in (80, 90, 95, 98))]
                if any(a < b for a, b in zip(series, series[1:])):
                    raise ValueError(f'{chrom}: nonmonotonic call-rate counts')
        if sum(new[f'tie_h{h}r{r}'] for h, r in ((0, 2), (2, 1), (4, 0))) != selection['tie_mac_1_4'][3]:
            raise ValueError(f'{chrom}: MAC4 tie count mismatch')
        if any(new[f'tie_h{h}r{r}_call80'] for h, r in ((0, 2), (2, 1), (4, 0))):
            raise ValueError(f'{chrom}: unexpected high-call MAC4 tie')
        old_windows = {r['start_0']: int(r.get('mac_4', 0)) for r in
                       rows(args.run / row['source'] / (chrom + '.windows.tsv'))}
        new_windows = rows(args.run / 'mac4_full' / (chrom + '.windows.tsv'))
        seen = set()
        window_sums = Counter()
        for window in new_windows:
            start = window['start_0']
            start_int = int(start)
            if (window['chrom'] != str(int(chrom[3:])) or start_int < 0 or start_int % 1000000 or
                int(window['end_0']) != start_int + 1000000 or start in seen or
                int(window['mac4_total']) != old_windows.get(start, 0)):
                raise ValueError(f'{chrom}: MAC4 window mismatch')
            seen.add(start)
            window_sums.update({key: int(value) for key, value in window.items()
                                if key not in ('chrom', 'start_0', 'end_0')})
        if any(count and start not in seen for start, count in old_windows.items()):
            raise ValueError(f'{chrom}: missing nonzero MAC4 window')
        if any(window_sums[key] != value for key, value in new.items() if key != 'sites'):
            raise ValueError(f'{chrom}: window metrics differ from shard summary')
        for group in (sg, 'all'):
            aggregate[group].update(new)
            aggregate[group]['baseline_mac5'] += original.get('mac_ge_5', 0)
            aggregate[group]['baseline_mac5_call80'] += original.get('call_ge_80_mac_ge_5', 0)
            aggregate[group]['input_call80'] += original.get('call_ge_80_sites', 0)
        evidence.append([chrom, sg, new['sites'], new['mac4_total'], selection['tie_mac_1_4'][3],
                         new['oriented_h0r2_call80']])
    names = sorted({key for values in aggregate.values() for key in values})
    with (args.output / 'mac4_by_subgenome.tsv').open('x', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['subgenome', *names, 'candidate_retained', 'candidate_call80_retained'])
        for sg in ('A', 'B', 'D', 'Others', 'all'):
            v = aggregate[sg]
            add = v['oriented_h0r2_call80']
            writer.writerow([sg, *(v[name] for name in names), v['baseline_mac5'] + add,
                             v['baseline_mac5_call80'] + add])
    with (args.output / 'mac4_manifest.tsv').open('x', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['chrom', 'subgenome', 'sites', 'mac4', 'mac4_ties', 'h0r2_call80'])
        writer.writerows(evidence)


if __name__ == '__main__':
    main()
