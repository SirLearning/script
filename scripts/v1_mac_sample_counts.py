"""Historical failed approach: PLINK DIPSINGLE is ALT-oriented; do not use."""

import argparse
import csv
import json
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path


def tsv(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def run_one(row, data, run, output):
    chrom, sg, n = row['chrom'], row['sub_genome'], int(row['n_samples'])
    index = int(chrom[3:])
    source = 'full' if index in (0, 2) else 'large_pilot' if index == 13 else 'full_retry'
    with (run / source / (chrom + '.json')).open() as f:
        expected = json.load(f)
    psam = tsv(data / (chrom + '.plink2.psam'))
    ids = [x['#IID'] for x in psam]
    if len(ids) != n or len(set(ids)) != n:
        raise ValueError(f'{chrom}: invalid sample list')
    result_counts = []
    modes = []
    for mac in (1, 2):
        prefix = output / f'{chrom}.mac{mac}'
        if any(Path(str(prefix) + ext).exists() for ext in ('.log', '.scount')):
            raise FileExistsError(str(prefix))
        if expected.get(f'mac_{mac}', 0) == 0:
            with Path(str(prefix) + '.scount').open('x') as f:
                f.write('#IID\tHET_CT\tDIPLOID_SINGLETON_CT\n')
                for sample in ids:
                    f.write(f'{sample}\t0\t0\n')
            modes.append('zero_sites')
            result_counts.extend((0, 0, 0, 0))
            continue
        modes.append('plink')
        result = subprocess.run(['/data/home/tusr1/miniconda3/envs/stats/bin/plink2',
            '--pfile', str(data / (chrom + '.plink2')), '--chr-set', '44',
            '--keep', str(data / 'sample' / (sg + '.keep')),
            '--mac', str(mac), '--max-mac', str(mac), '--sample-counts', 'cols=dipsingle,het',
            '--threads', '2', '--memory', '16384', '--out', str(prefix)],
            stdout=subprocess.DEVNULL)
        if result.returncode:
            raise RuntimeError(f'{chrom} MAC{mac}: PLINK exit {result.returncode}')
        log = Path(str(prefix) + '.log').read_text()
        match = re.search(r'(\d+) variants? remaining after main filters\.', log)
        if not match or int(match.group(1)) != expected[f'mac_{mac}']:
            raise ValueError(f'{chrom} MAC{mac}: selected variant count mismatch')
        counts = tsv(Path(str(prefix) + '.scount'))
        if [x['#IID'] for x in counts] != ids:
            raise ValueError(f'{chrom} MAC{mac}: sample order mismatch')
        singleton = sum(int(x['DIPLOID_SINGLETON_CT']) for x in counts)
        het = sum(int(x['HET_CT']) for x in counts)
        target = expected['mac_1'] if mac == 1 else expected.get('mac2_one_hom', 0)
        tie_bound = (expected.get('mac_1', 0) - expected.get('c1_het', 0) if mac == 1 else
                     expected.get('mac2_one_hom', 0) - expected.get('c1_hom', 0))
        if tie_bound < 0 or abs(singleton - target) > tie_bound:
            raise ValueError(f'{chrom} MAC{mac}: singleton sum mismatch')
        het_target = expected['mac_1'] if mac == 1 else 2 * expected.get('mac2_two_het', 0)
        if het != het_target:
            raise ValueError(f'{chrom} MAC{mac}: heterozygote sum mismatch')
        result_counts.extend((singleton, target, het, het_target))
    return [chrom, sg, n, expected.get('minor_ties', 0), *modes, *result_counts]


def main():
    raise RuntimeError('Historical failed approach; use v1_mac_sample_corrected.py')
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--run', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--jobs', type=int, default=2)
    parser.add_argument('--ready-only', action='store_true')
    args = parser.parse_args()
    rows = [tsv(p)[0] for p in sorted((args.input / 'variant').glob('chr*.counts.tsv'))]
    if len(rows) != 45 or sum(int(r['n_snp_keep80']) == 0 for r in rows) != 1:
        raise ValueError('Expected 45 chromosome counts with one empty')
    rows = [r for r in rows if int(r['n_snp_keep80'])]
    if args.ready_only:
        statuses = {}
        for source in ('full', 'large_pilot', 'full_retry'):
            entries = tsv(args.run / source / 'status.tsv')
            if len(entries) != len({r['chrom'] for r in entries}):
                raise ValueError(f'{source}: duplicate statuses')
            statuses[source] = {r['chrom']: r for r in entries}
        def ready(row):
            index = int(row['chrom'][3:])
            source = 'full' if index in (0, 2) else 'large_pilot' if index == 13 else 'full_retry'
            status = statuses[source].get(row['chrom'], {})
            return status.get('plink_exit') == '0' and status.get('summarizer_exit') == '0'
        rows = [row for row in rows if ready(row)]
    if not rows or args.jobs <= 0:
        raise ValueError('No ready shards or invalid worker count')
    with (args.output / 'roster.tsv').open('x') as roster:
        roster.write('chrom\n')
        for row in rows:
            roster.write(row['chrom'] + '\n')
    with (args.output / 'status.tsv').open('x', buffering=1) as status:
        status.write('chrom\tsubgenome\tsamples\tminor_ties\tmac1_mode\tmac2_mode\tmac1_single\tmac1_expected\tmac1_het\tmac1_het_expected\tmac2_single\tmac2_expected\tmac2_het\tmac2_het_expected\n')
        failures = []
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            futures = {pool.submit(run_one, row, args.input, args.run, args.output): row for row in rows}
            for future in as_completed(futures):
                try:
                    result = future.result()
                    status.write('\t'.join(map(str, result)) + '\n')
                    print(result[0], 'ok', flush=True)
                except Exception as exc:
                    failures.append((futures[future]['chrom'], repr(exc)))
                    for pending in futures:
                        pending.cancel()
        if failures:
            for chrom, error in failures:
                status.write(f'{chrom}\tERROR\t{error}\n')
            raise SystemExit(1)


if __name__ == '__main__':
    main()
