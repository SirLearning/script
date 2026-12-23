"""Plot MAC retention using the shared project plotting utility."""

import argparse
from pathlib import Path

import pandas as pd
from infra.utils.graph import plot_multi_line_series


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    frame = pd.read_csv(args.input, sep='\t').set_index('subgenome')
    thresholds = [1, 2, 3, 5, 10]
    data = pd.DataFrame({'min_mac': thresholds})
    for sg in ('A', 'B', 'D', 'Others'):
        data[sg] = [100 * frame.loc[sg, f'mac_ge_{k}'] / frame.loc[sg, 'sites'] for k in thresholds]
    specs = [{'y_col': sg, 'label': sg, 'color': color, 'marker': 'o'} for sg, color in
             [('A', '#1b9e77'), ('B', '#d95f02'), ('D', '#7570b3'), ('Others', '#666666')]]
    plot_multi_line_series(data, 'min_mac', specs, 'MAC threshold retention by subgenome',
                           str(args.output), x_label='Minimum MAC (inclusive)',
                           y_label='Retained SNP records (%)', xticks=thresholds, ylim=(0, 100))


if __name__ == '__main__':
    main()
