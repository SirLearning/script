"""Audit all carriers at sampled sites against read-only final VCF FORMAT."""

import argparse
import csv
import gzip
import math
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np

BCFTOOLS = '/data/home/tusr1/miniconda3/envs/stats/bin/bcftools'
FINAL = Path('/data/home/tusr1/01projects/vmap4/04runScreens/final/VCF').resolve()


def genotype_equal(a, b):
    return sorted(a.replace('|', '/').split('/')) == sorted(b.split('/'))


def two_support(valid_support, expected_carriers):
    """Three-state support: yes, no if complete, or unknown."""
    if sum(value >= 2 for value in valid_support) >= 2:
        return 'yes'
    return 'no' if len(valid_support) == expected_carriers else 'unknown'


def run_arm(arm, sites, run, output):
    source_dir = run if int(arm[3:]) <= 11 else run / ('holdout7' if int(arm[3:]) >= 37 else 'expanded')
    prefix = source_dir / arm
    bim = [line.split() for line in Path(str(prefix) + '.bim').open()]
    samples = [line.split()[1] for line in Path(str(prefix) + '.fam').open()]
    positions = {row[1]: i for i, row in enumerate(bim)}
    if len(positions) != len(bim) or len(samples) != len(set(samples)):
        raise ValueError(f'{arm}: duplicate variants or samples')
    width = (len(samples) + 3) // 4
    bed = Path(str(prefix) + '.bed')
    with bed.open('rb') as f:
        if f.read(3) != b'\x6c\x1b\x01':
            raise ValueError('Expected variant-major BED')
    if bed.stat().st_size != 3 + width * len(bim):
        raise ValueError('BED size mismatch')
    data = np.memmap(bed, dtype=np.uint8, mode='r', offset=3, shape=(len(bim), width))
    expected = {}
    for row in sites:
        index = positions[row['id']]
        variant = bim[index]
        if (variant[0], variant[3], variant[5], variant[4]) != (row['chrom'], row['pos'], row['ref'], row['alt']):
            raise ValueError(f'{arm}: BED allele key mismatch')
        packed = np.asarray(data[index])
        gt = np.stack([(packed >> shift) & 3 for shift in (0, 2, 4, 6)], axis=1).reshape(-1)[:len(samples)]
        alt_count = 2 * int((gt == 0).sum()) + int((gt == 2).sum())
        an = 2 * int((gt != 1).sum())
        minor_alt = 2 * alt_count < an
        mask = (gt == 2) | (gt == (0 if minor_alt else 3))
        indices = np.flatnonzero(mask)
        if len(indices) != int(row['c']) or min(alt_count, an - alt_count) != int(row['mac']):
            raise ValueError(f'{arm}: carrier or MAC recount mismatch')
        calls = {samples[i]: ('0/1' if gt[i] == 2 else ('1/1' if minor_alt else '0/0')) for i in indices}
        if (row['carrier'] not in calls or calls[row['carrier']] != row['carrier_gt'] or
            not math.isclose(float(row['carrier_probability']), 1 / len(calls))):
            raise ValueError(f'{arm}: fixed random carrier missing from BED')
        if len(calls) >= 2:
            if (not row['carrier2'] or row['carrier2'] == row['carrier'] or
                row['carrier2'] not in calls or calls[row['carrier2']] != row['carrier2_gt'] or
                not math.isclose(float(row['carrier2_probability_conditional']), 1 / (len(calls) - 1))):
                raise ValueError(f'{arm}: invalid second random carrier')
        elif row['carrier2'] or row['carrier2_probability_conditional']:
            raise ValueError(f'{arm}: unexpected second carrier')
        expected[row['id']] = (row, calls, minor_alt)
    vcf = FINAL / (arm + '.vcf.gz')
    if vcf.resolve().parent != FINAL or not vcf.exists() or not Path(str(vcf) + '.tbi').exists():
        raise ValueError(f'{arm}: final VCF or index unavailable')
    target = output / arm
    target.mkdir()
    regions, sample_path = target / 'regions.tsv', target / 'samples.txt'
    site_positions = {(r['chrom'], r['pos']) for r in sites}
    if len(site_positions) != len(sites):
        raise ValueError(f'{arm}: duplicate selected coordinates')
    with regions.open('x') as f:
        for chrom, pos in sorted(site_positions, key=lambda v: int(v[1])):
            f.write(f'{chrom}\t{pos}\t{pos}\n')
    query = subprocess.run([BCFTOOLS, 'query', '-l', str(vcf)], capture_output=True, text=True, check=True, timeout=120)
    available = set(query.stdout.splitlines())
    keep = [sample for sample in samples if sample in available]
    with sample_path.open('x') as f:
        f.write('\n'.join(keep) + '\n')
    command = [BCFTOOLS, 'query', '-R', str(regions), '-S', str(sample_path),
               '-f', '%CHROM\t%POS\t%REF\t%ALT[\t%SAMPLE=%GT:%AD]\n', str(vcf)]
    query = subprocess.run(command, capture_output=True, text=True, check=True, timeout=3600)
    with (target / 'query.stderr').open('x') as f:
        f.write(query.stderr)
    records = {}
    for line in query.stdout.splitlines():
        fields = line.split('\t')
        key = tuple(fields[:4])
        if key in records:
            raise ValueError(f'{arm}: duplicate VCF allele key')
        records[key] = dict(item.split('=', 1) for item in fields[4:])
    with (target / 'sites.tsv').open('x', newline='') as out, gzip.open(target / 'carriers.tsv.gz', 'xt') as detail:
        sw = csv.writer(out, delimiter='\t')
        sw.writerow(['id', 'vcf_match', 'expected_carriers', 'gt_agree', 'valid_ad', 'ge2', 'ge3',
                     'fixed1_status', 'fixed1_minor_reads', 'fixed2_status', 'fixed2_minor_reads',
                     'two_carriers_ge2', 'two_carriers_ge3', 'all_carrier_ad_complete'])
        dw = csv.writer(detail, delimiter='\t')
        dw.writerow(['id', 'sample', 'expected_gt', 'vcf_gt', 'ad', 'minor_reads', 'status'])
        for row, calls, minor_alt in expected.values():
            key = (row['chrom'], row['pos'], row['ref'], row['alt'])
            vcf_calls = records.get(key)
            support = []
            results = {}
            gt_agree = 0
            for sample, expected_gt in calls.items():
                value = (vcf_calls or {}).get(sample)
                observed, ad, minor, status = '', '', '', 'missing_vcf_sample_or_record'
                if value is not None:
                    observed, ad = value.split(':', 1)
                    if not genotype_equal(observed, expected_gt):
                        status = 'gt_mismatch_or_missing'
                    else:
                        gt_agree += 1
                        status = 'missing_or_zero_ad'
                        try:
                            depths = [int(x) for x in ad.split(',')]
                            if len(depths) == 2 and min(depths) >= 0 and sum(depths) > 0:
                                minor = depths[1 if minor_alt else 0]
                                support.append(minor)
                                status = 'valid'
                        except ValueError:
                            pass
                results[sample] = (status, minor)
                dw.writerow([row['id'], sample, expected_gt, observed, ad, minor, status])
            first = results[row['carrier']]
            second = results[row['carrier2']] if row['carrier2'] else ('not_applicable', '')
            def at_least_two(threshold):
                if sum(x >= threshold for x in support) >= 2:
                    return 'yes'
                return 'no' if len(support) == len(calls) else 'unknown'
            sw.writerow([row['id'], int(vcf_calls is not None), len(calls), gt_agree, len(support),
                         sum(v >= 2 for v in support), sum(v >= 3 for v in support),
                         *first, *second, at_least_two(2), at_least_two(3), int(len(support) == len(calls))])
    return arm, len(sites), len(samples), len(keep), len(records)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--selected', type=Path, required=True)
    parser.add_argument('--run', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--jobs', type=int, default=3)
    parser.add_argument('--arm', help='Run one arm for a resource and correctness pilot')
    args = parser.parse_args()
    run_root = Path('/data/home/tusr1/01projects/vmap4/20stats.genome/21run_mac_reliability').resolve()
    if (args.run.resolve() != run_root or not args.output.resolve().is_relative_to(run_root) or
        args.jobs < 1 or any(args.output.iterdir())):
        raise ValueError('Output outside run or invalid job count')
    groups = {}
    with args.selected.open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            if args.arm and row['arm'] != args.arm:
                continue
            groups.setdefault(row['arm'], []).append(row)
    if len(groups) != (1 if args.arm else 21):
        raise ValueError('Expected 21 sampled arms')
    with (args.output / 'status.tsv').open('x', buffering=1, newline='') as out:
        writer = csv.writer(out, delimiter='\t')
        writer.writerow(['arm', 'sites', 'panel_samples', 'vcf_samples_present', 'vcf_records'])
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            futures = [pool.submit(run_arm, arm, sites, args.run, args.output) for arm, sites in sorted(groups.items())]
            for future in as_completed(futures):
                try:
                    result = future.result()
                    writer.writerow(result)
                    print(result[0], 'complete', flush=True)
                except Exception:
                    for pending in futures:
                        pending.cancel()
                    raise


if __name__ == '__main__':
    main()
