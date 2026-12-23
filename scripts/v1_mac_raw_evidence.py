"""Record a few source-FORMAT examples; these are not independent validation."""

import argparse
import csv
import subprocess
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--vcf', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    targets = {559: ('D_0596', 'T', 'C'), 587: ('SAMEA10944417', 'C', 'T'),
               618: ('JZ450', 'G', 'T')}
    samples = ','.join(v[0] for v in targets.values())
    final_root = Path('/data/home/tusr1/01projects/vmap4/04runScreens/final/VCF').resolve()
    if args.vcf.resolve().parent != final_root or args.output.resolve().is_relative_to(final_root):
        raise ValueError('VCF must be in the final tree and output must be outside it')
    rows = []
    for name, path in [('final_vcf', args.vcf)]:
        command = ['/data/home/tusr1/miniconda3/envs/stats/bin/bcftools', 'query',
                   '-s', samples, '-f', '%CHROM\t%POS\t%REF\t%ALT[\t%SAMPLE=%GT:%AD:%GL]\n']
        command += ['-r', '36:559-618']
        command.append(str(path))
        process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
        found = set()
        try:
            for line in process.stdout:
                parts = line.rstrip('\n').split('\t')
                position = int(parts[1])
                if position in targets:
                    sample, ref, alt = targets[position]
                    if parts[0] != '36' or parts[2:4] != [ref, alt]:
                        raise ValueError('Candidate allele mismatch')
                    values = dict(item.split('=', 1) for item in parts[4:])
                    gt, ad, gl = values[sample].split(':')
                    rows.append([name, str(path), parts[0], position, ref, alt, sample, gt, ad, gl])
                    found.add(position)
                if len(found) == len(targets):
                    break
        finally:
            if process.poll() is None:
                process.terminate()
            process.stdout.close()
            process.wait(timeout=10)
        if found != set(targets):
            raise ValueError(f'{name}: missing candidate records')
    with args.output.open('x', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['source', 'vcf', 'chrom', 'pos', 'ref', 'alt', 'sample', 'gt', 'ad', 'gl'])
        writer.writerows(rows)


if __name__ == '__main__':
    main()
