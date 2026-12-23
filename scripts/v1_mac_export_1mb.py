"""Export validated per-shard 1 Mb windows with a fixed metric schema."""

import argparse
import csv
from pathlib import Path

from v1_mac_recount import metric_names


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--manifest', type=Path, required=True)
    parser.add_argument('--run', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    with args.manifest.open() as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    with args.output.open('x', newline='') as out:
        names = metric_names()
        writer = csv.writer(out, delimiter='\t')
        writer.writerow(['chrom', 'subgenome', 'start_0', 'end_0', *names])
        for row in rows:
            if row['source'] == 'empty_input':
                continue
            if row['plink_exit'] != '0' or row['summarizer_exit'] != '0':
                raise ValueError('Manifest contains a failed shard')
            path = args.run / row['source'] / (row['chrom'] + '.windows.tsv')
            total = 0
            with path.open() as f:
                for window in csv.DictReader(f, delimiter='\t'):
                    total += int(window['sites'])
                    writer.writerow([row['chrom'], row['subgenome'], window['start_0'],
                                     window['end_0'], *(window.get(name, 0) for name in names)])
            if total != int(row['sites']):
                raise ValueError(f"{row['chrom']}: window total mismatch")


if __name__ == '__main__':
    main()
