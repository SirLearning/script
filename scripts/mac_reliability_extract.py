"""Select uniform unfiltered SNP samples from discovery and held-out arms."""

import argparse
import csv
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path


ARMS = {
    'initial': ((1, 'A', 'discovery'), (3, 'B', 'discovery'), (5, 'D', 'discovery'),
                (7, 'A', 'heldout'), (9, 'B', 'heldout'), (11, 'D', 'heldout')),
    'expanded': ((14, 'A', 'discovery'), (16, 'B', 'discovery'), (18, 'D', 'discovery'),
                 (25, 'A', 'discovery'), (27, 'B', 'discovery'), (29, 'D', 'discovery'),
                 (20, 'A', 'heldout'), (22, 'B', 'heldout'), (24, 'D', 'heldout'),
                 (31, 'A', 'heldout'), (33, 'B', 'heldout'), (35, 'D', 'heldout')),
    'holdout7': ((37, 'A', 'heldout'), (39, 'B', 'heldout'), (41, 'D', 'heldout')),
}


def run_one(number, sg, split, source, output, count, seed):
    chrom = f'chr{number:03}'
    prefix = output / chrom
    if any(Path(str(prefix) + ext).exists() for ext in ('.bed', '.bim', '.fam', '.log')):
        raise FileExistsError(f'{chrom}: output prefix already exists')
    with (source / 'variant' / (chrom + '.counts.tsv')).open() as f:
        record = next(csv.DictReader(f, delimiter='\t'))
    n_sites = int(record['n_snp_keep80'])
    if record['sub_genome'] != sg or n_sites < count:
        raise ValueError(f'{chrom}: incorrect sampling frame')
    cmd = ['/data/home/tusr1/miniconda3/envs/stats/bin/plink2', '--pfile',
           str(source / (chrom + '.plink2')), '--chr-set', '44', '--keep',
           str(source / 'sample' / (sg + '.keep')), '--thin-count', str(count),
           '--seed', str(seed + number), '--make-bed', '--threads', '2',
           '--memory', '16384', '--out', str(prefix)]
    process = subprocess.run(cmd, stdout=subprocess.DEVNULL, timeout=3600)
    if process.returncode:
        raise RuntimeError(f'{chrom}: PLINK exit {process.returncode}')
    log = Path(str(prefix) + '.log').read_text()
    if not re.search(rf'\b{n_sites} variants loaded\b', log) or f'--seed {seed + number}' not in log:
        raise ValueError(f'{chrom}: PLINK input count or seed mismatch')
    with Path(str(prefix) + '.bim').open() as f:
        variants = [line.split() for line in f]
    if len(variants) != count or len({v[1] for v in variants}) != count:
        raise ValueError(f'{chrom}: sampled variant count or ID uniqueness failed')
    with Path(str(prefix) + '.fam').open() as f:
        ids = [line.split()[1] for line in f]
    with (source / (chrom + '.plink2.psam')).open() as f:
        expected = [r['#IID'] for r in csv.DictReader(f, delimiter='\t')]
    with (source / 'sample' / (sg + '.keep')).open() as f:
        keep = [line.strip() for line in f if line.strip() and not line.startswith('#')]
    if (ids != expected or len(ids) != int(record['n_samples']) or
        len(set(keep)) != len(keep) or set(ids) != set(keep)):
        raise ValueError(f'{chrom}: sample identity/order mismatch')
    return [chrom, sg, split, seed + number, n_sites, count, count / n_sites, len(ids)]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--count', type=int, default=5000)
    parser.add_argument('--seed', type=int, default=20261220)
    parser.add_argument('--jobs', type=int, default=2)
    parser.add_argument('--batch', choices=tuple(ARMS), default='initial')
    args = parser.parse_args()
    if args.jobs < 1 or args.count < 1:
        raise ValueError('Invalid jobs or sample size')
    run_root = Path('/data/home/tusr1/01projects/vmap4/20stats.genome/21run_mac_reliability').resolve()
    if not args.output.resolve().is_relative_to(run_root):
        raise ValueError('Output is outside the dedicated run')
    with (args.output / 'extract_status.tsv').open('x', buffering=1, newline='') as out:
        writer = csv.writer(out, delimiter='\t')
        writer.writerow(['chrom', 'subgenome', 'split', 'seed', 'frame_sites', 'selected', 'probability', 'samples'])
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            futures = [pool.submit(run_one, *arm, args.input, args.output, args.count, args.seed)
                       for arm in ARMS[args.batch]]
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
