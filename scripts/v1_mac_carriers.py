"""Extract MAC 1/2 carrier counts from a PLINK variant-major BED pilot."""

import argparse
import gzip
from pathlib import Path

import numpy as np


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--prefix', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    samples = [line.split()[1] for line in Path(str(args.prefix) + '.fam').open()]
    variants = [line.split() for line in Path(str(args.prefix) + '.bim').open()]
    if not samples or len(set(samples)) != len(samples):
        raise ValueError('Empty or duplicate sample identifiers')
    width = (len(samples) + 3) // 4
    bed_path = Path(str(args.prefix) + '.bed')
    with bed_path.open('rb') as stream:
        if stream.read(3) != b'\x6c\x1b\x01':
            raise ValueError('Expected variant-major PLINK BED')
    if bed_path.stat().st_size != 3 + width * len(variants):
        raise ValueError('BED size does not match BIM and FAM')
    data = np.memmap(bed_path, mode='r', dtype=np.uint8, offset=3,
                     shape=(len(variants), width))
    burden = np.zeros((len(samples), 3), dtype=np.int64)
    site_counts = np.zeros(3, dtype=np.int64)
    with gzip.open(str(args.out) + '.carriers.tsv.gz', 'xt') as carriers:
        carriers.write('chrom\tpos\tid\ta1\ta2\tminor_allele\tan\tmac\th\tr\tc\tmissing\tclass\tsample\tminor_dosage\n')
        for start in range(0, len(variants), 1024):
            packed = np.asarray(data[start:start + 1024])
            calls = np.stack([(packed >> shift) & 3 for shift in (0, 2, 4, 6)], axis=2)
            calls = calls.reshape(len(packed), -1)[:, :len(samples)]
            het = calls == 2
            a1 = 2 * (calls == 0).sum(axis=1) + het.sum(axis=1)
            a2 = 2 * (calls == 3).sum(axis=1) + het.sum(axis=1)
            mac = np.minimum(a1, a2)
            if not np.isin(mac, [1, 2]).all() or (a1 == a2).any():
                raise ValueError('Unexpected MAC or minor-allele tie in BED')
            minor1 = a1 < a2
            hom = np.where(minor1[:, None], calls == 0, calls == 3)
            h = het.sum(axis=1)
            r = hom.sum(axis=1)
            missing = (calls == 1).sum(axis=1)
            an = a1 + a2
            one = mac == 1
            one_hom = (mac == 2) & (hom.sum(axis=1) == 1)
            two_het = (mac == 2) & (het.sum(axis=1) == 2)
            if not np.all(one | one_hom | two_het):
                raise ValueError('Inconsistent MAC 1/2 genotype composition')
            for col, (mask, matrix, label) in enumerate(((one, het, 'mac1_het'),
                                                         (one_hom, hom, 'mac2_one_hom'),
                                                         (two_het, het, 'mac2_two_het'))):
                site_counts[col] += int(mask.sum())
                selected = matrix & mask[:, None]
                burden[:, col] += selected.sum(axis=0)
                for variant_index, sample_index in zip(*np.nonzero(selected)):
                    variant = variants[start + variant_index]
                    allele = variant[4] if minor1[variant_index] else variant[5]
                    i = variant_index
                    dosage = 2 if label == 'mac2_one_hom' else 1
                    carriers.write(f'{variant[0]}\t{variant[3]}\t{variant[1]}\t{variant[4]}\t{variant[5]}\t{allele}\t{an[i]}\t{mac[i]}\t{h[i]}\t{r[i]}\t{h[i] + r[i]}\t{missing[i]}\t{label}\t{samples[sample_index]}\t{dosage}\n')
    with open(str(args.out) + '.samples.tsv', 'x') as out:
        out.write('sample\tmac1_het\tmac2_one_hom\tmac2_two_het\n')
        for sample, counts in zip(samples, burden):
            out.write(sample + '\t' + '\t'.join(map(str, counts)) + '\n')
    print('sites mac1_het mac2_one_hom mac2_two_het:', *site_counts)
    print('carrier observations:', *burden.sum(axis=0))


if __name__ == '__main__':
    main()
