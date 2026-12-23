"""Recount a fixed 1 Mb interval under native and common wheat cohorts."""

import argparse
import os
import subprocess
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', required=True, type=Path)
    parser.add_argument('--common-keep', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--extra', action='append', default=[], metavar='LABEL=KEEP')
    parser.add_argument('--only-extra', action='store_true')
    args = parser.parse_args()
    plink = '/data/home/tusr1/miniconda3/envs/stats/bin/plink2'
    python = '/data/home/tusr1/miniconda3/envs/stats/bin/python'
    reducer = Path(__file__).with_name('v1_mac_recount_fast.py')
    common = [line for line in args.common_keep.open() if not line.startswith('#')]
    extra = []
    for item in args.extra:
        label, path = item.split('=', 1)
        if not label.isidentifier():
            raise ValueError('Invalid cohort label')
        keep = Path(path)
        n = sum(1 for line in keep.open() if not line.startswith('#'))
        extra.append((label, keep, n))
    with (args.output / 'status.tsv').open('x', buffering=1) as status:
        status.write('chrom\tcohort\tsamples\tsites\tplink_exit\treducer_exit\n')
        for number, sg, native_n in ((1, 'A', 5470), (3, 'B', 5470), (5, 'D', 5270)):
            cohorts = [] if args.only_extra else [('native', args.input / 'sample' / (sg + '.keep'), native_n),
                                                   ('common_aestivum', args.common_keep, len(common))]
            for label, keep, n in cohorts + extra:
                chrom = f'chr{number:03}'
                prefix = args.output / (chrom + '.' + label)
                command = [plink, '--pfile', str(args.input / (chrom + '.plink2')),
                           '--keep', str(keep), '--chr-set', '44', '--chr', str(number),
                           '--from-bp', '1', '--to-bp', '1000000',
                           '--geno-counts', 'cols=chrom,pos,ref,alt,homref,refalt,homalt1,hapref,hapalt,missing',
                           '--memory', '16384', '--threads', '2', '--out', str(prefix)]
                result = subprocess.run(command, stdout=subprocess.DEVNULL)
                if result.returncode:
                    status.write(f'{chrom}\t{label}\t{n}\t0\t{result.returncode}\tNA\n')
                    raise RuntimeError('PLINK cohort pilot failed')
                path = Path(str(prefix) + '.gcount')
                with path.open('rb') as f:
                    sites = sum(1 for _ in f) - 1
                with path.open('rb') as f:
                    result = subprocess.run([python, str(reducer), '--samples', str(n),
                        '--expected', str(sites), '--summary', str(prefix) + '.json',
                        '--windows', str(prefix) + '.windows.tsv'], stdin=f,
                        env=dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1'))
                status.write(f'{chrom}\t{label}\t{n}\t{sites}\t0\t{result.returncode}\n')
                if result.returncode:
                    raise RuntimeError('Cohort reducer failed')
                print(chrom, label, n, sites, flush=True)


if __name__ == '__main__':
    main()
