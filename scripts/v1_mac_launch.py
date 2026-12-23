"""Run independent chromosome recounts through named pipes."""

import argparse
import csv
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path


def stop(process):
    if process is None:
        return
    if process.poll() is None:
        process.terminate()
        try:
            process.wait(timeout=10)
        except subprocess.TimeoutExpired:
            process.kill()
    process.wait()


def run_one(chrom, subgenome, samples, expected, root, output, summarizer_path, memory_mb):
    prefix = output / chrom
    fifo = Path(str(prefix) + '.gcount')
    os.mkfifo(fifo)
    command = [
        '/data/home/tusr1/miniconda3/envs/stats/bin/plink2',
        '--pfile', str(root / (chrom + '.plink2')), '--chr-set', '44',
        '--keep', str(root / 'sample' / (subgenome + '.keep')),
        '--geno-counts', 'cols=chrom,pos,ref,alt,homref,refalt,homalt1,hapref,hapalt,missing',
        '--threads', '2', '--memory', str(memory_mb), '--out', str(prefix),
    ]
    # Open FIFO read/write before launch so a failing child cannot block open().
    descriptor = os.open(fifo, os.O_RDWR)
    plink = summarizer = None
    try:
        read_fd = os.open(fifo, os.O_RDONLY | os.O_NONBLOCK)
        os.set_blocking(read_fd, True)
        with os.fdopen(read_fd, 'rb') as source:
            summarizer = subprocess.Popen([
                sys.executable, str(summarizer_path),
                '--samples', str(samples), '--expected', str(expected),
                '--summary', str(prefix) + '.json',
                '--windows', str(prefix) + '.windows.tsv',
            ], stdin=source)
            plink = subprocess.Popen(command, stdout=subprocess.DEVNULL)
            deadline = time.monotonic() + 86400
            while plink.poll() is None:
                if summarizer.poll() is not None:
                    raise RuntimeError('Summarizer exited before PLINK')
                if time.monotonic() >= deadline:
                    raise subprocess.TimeoutExpired(command, 86400)
                time.sleep(0.5)
            plink_exit = plink.returncode
            os.close(descriptor)
            descriptor = None
            summary_exit = summarizer.wait(timeout=60)
    finally:
        if descriptor is not None:
            os.close(descriptor)
        stop(plink)
        stop(summarizer)
    return chrom, plink_exit, summary_exit


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--jobs', type=int, default=4)
    parser.add_argument('--memory-mb', type=int, default=16384)
    parser.add_argument('--chrom', help='Run just one chromosome for validation')
    parser.add_argument('--exclude', action='append', default=[], help='Exclude a previously completed chromosome')
    parser.add_argument('--summarizer', type=Path,
                        default=Path(__file__).with_name('v1_mac_recount.py'))
    parser.add_argument('--status', type=Path, required=True)
    args = parser.parse_args()
    if args.jobs <= 0 or args.memory_mb <= 0:
        raise ValueError('Jobs and memory must be positive')
    jobs = []
    paths = sorted((args.input / 'variant').glob('chr*.counts.tsv'))
    if {p.name for p in paths} != {f'chr{i:03}.counts.tsv' for i in range(45)}:
        raise ValueError('Expected exactly chr000 through chr044 counts')
    for path in paths:
        with path.open() as f:
            row = next(csv.DictReader(f, delimiter='\t'))
        if row['chrom'] != path.name[:6]:
            raise ValueError(f'Chromosome name mismatch: {path}')
        count = int(row['n_snp_keep80'])
        if (row['chrom'] == 'chr044') != (count == 0):
            raise ValueError(f'Unexpected empty or nonempty chromosome: {path}')
        if row['sub_genome'] not in ('A', 'B', 'D', 'Others'):
            raise ValueError(f'Unexpected subgenome: {path}')
        number = int(row['chrom'][3:])
        expected_sg = 'Others' if number in (0, 43, 44) else ('A', 'A', 'B', 'B', 'D', 'D')[(number - 1) % 6]
        if row['sub_genome'] != expected_sg:
            raise ValueError(f'Chromosome/subgenome mismatch: {path}')
        if args.chrom and row['chrom'] != args.chrom:
            continue
        if row['chrom'] in args.exclude:
            continue
        if count:
            jobs.append((row['chrom'], row['sub_genome'], int(row['n_samples']),
                         int(row['n_snp_keep80'])))
    if not jobs:
        raise ValueError('No matching nonempty chromosome')
    failures = []
    with args.status.open('x', buffering=1) as status, ThreadPoolExecutor(max_workers=args.jobs) as pool:
        status.write('chrom\tplink_exit\tsummarizer_exit\n')
        futures = {pool.submit(run_one, *job, args.input, args.output, args.summarizer, args.memory_mb): job for job in jobs}
        for future in as_completed(futures):
            try:
                result = future.result()
                print(*result, flush=True)
                status.write('\t'.join(map(str, result)) + '\n')
                if result[1:] != (0, 0):
                    failures.append(result)
            except Exception as exc:
                print(f'{futures[future]}: {exc!r}', flush=True)
                status.write(f'{futures[future][0]}\tERROR\tERROR\n')
                failures.append(futures[future])
            if failures:
                for pending in futures:
                    pending.cancel()
    if failures:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
