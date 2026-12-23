"""Extract carrier details for three fixed 1 Mb native-panel pilot regions."""

import argparse
import subprocess
import sys
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    plink = '/data/home/tusr1/miniconda3/envs/stats/bin/plink2'
    script = Path(__file__).with_name('v1_mac_carriers.py')
    with (args.output / 'status.tsv').open('x', buffering=1) as status:
        status.write('chrom\tsubgenome\tplink_exit\tdecoder_exit\n')
        for number, sg in ((1, 'A'), (3, 'B'), (5, 'D')):
            chrom = f'chr{number:03}'
            prefix = args.output / (chrom + '.low')
            command = [plink, '--pfile', str(args.input / (chrom + '.plink2')),
                       '--keep', str(args.input / 'sample' / (sg + '.keep')),
                       '--chr-set', '44', '--chr', str(number), '--from-bp', '1', '--to-bp', '1000000',
                       '--mac', '1', '--max-mac', '2', '--make-bed', '--threads', '2',
                       '--memory', '16384', '--out', str(prefix)]
            result = subprocess.run(command, stdout=subprocess.DEVNULL)
            if result.returncode:
                status.write(f'{chrom}\t{sg}\t{result.returncode}\tNA\n')
                raise RuntimeError('PLINK extraction failed')
            result = subprocess.run([sys.executable, str(script), '--prefix', str(prefix),
                                     '--out', str(args.output / chrom)])
            status.write(f'{chrom}\t{sg}\t0\t{result.returncode}\n')
            if result.returncode:
                raise RuntimeError('Carrier decoder failed')


if __name__ == '__main__':
    main()
