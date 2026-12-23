"""Create a separate keep list with exactly one sample removed."""

import argparse
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--sample', required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    with args.input.open() as f:
        ids = [line.strip() for line in f if line.strip() and not line.startswith('#')]
    if len(set(ids)) != len(ids) or ids.count(args.sample) != 1:
        raise ValueError('Expected unique IDs and exactly one selected sample')
    with args.output.open('x') as out:
        out.write('#IID\n')
        out.writelines(sample + '\n' for sample in ids if sample != args.sample)


if __name__ == '__main__':
    main()
