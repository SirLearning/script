"""Per-sample MAC burdens with REF-minor and equal-frequency corrections."""

import argparse
import csv
import json
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

PLINK = '/data/home/tusr1/miniconda3/envs/stats/bin/plink2'


def read_tsv(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def stop(process):
    if process is not None and process.poll() is None:
        process.terminate()
        try:
            process.wait(timeout=10)
        except subprocess.TimeoutExpired:
            process.kill()
            process.wait()


def invoke(args, prefix, expected):
    command = [*args, '--out', str(prefix)]
    result = subprocess.run(command, stdout=subprocess.DEVNULL, timeout=86400)
    if result.returncode:
        raise RuntimeError(f'{prefix}: PLINK exit {result.returncode}')
    log = Path(str(prefix) + '.log').read_text()
    match = re.search(r'(\d+) variants? remaining after main filters\.', log)
    if not match or int(match.group(1)) != expected:
        raise ValueError(f'{prefix}: selected variant count mismatch')


def run_one(row, data, run, output):
    chrom, sg, n = row['chrom'], row['sub_genome'], int(row['n_samples'])
    number = int(chrom[3:])
    source = 'full' if number in (0, 2) else 'large_pilot' if number == 13 else 'full_retry'
    expected = json.loads((run / source / (chrom + '.json')).read_text())
    ids = [r['#IID'] for r in read_tsv(data / (chrom + '.plink2.psam'))]
    if len(ids) != n or len(set(ids)) != n:
        raise ValueError(f'{chrom}: invalid sample list')
    base = [PLINK, '--pfile', str(data / (chrom + '.plink2')), '--chr-set', '44',
            '--keep', str(data / 'sample' / (sg + '.keep')), '--threads', '2', '--memory', '16384']
    prefix = output / chrom
    fifo = Path(str(prefix) + '.gcount')
    os.mkfifo(fifo)
    holder = os.open(fifo, os.O_RDWR)
    read_fd = os.open(fifo, os.O_RDONLY | os.O_NONBLOCK)
    os.set_blocking(read_fd, True)
    plink = selector = None
    paths = {key: Path(str(prefix) + '.' + key + '.ids') for key in ('ref', 'tie1', 'tie2')}
    selection = Path(str(prefix) + '.selection.json')
    try:
        selector = subprocess.Popen([sys.executable, str(Path(__file__).with_name('v1_mac_minor_ref.py')),
            '--gcount', '-', '--ids', str(paths['ref']),
            '--tie1', str(paths['tie1']), '--tie2', str(paths['tie2']),
            '--expected', str(expected['sites']), '--samples', str(n), '--summary', str(selection)],
            stdin=read_fd, stdout=subprocess.DEVNULL)
        plink = subprocess.Popen([*base, '--geno-counts',
            'cols=chrom,pos,ref,alt,homref,refalt,homalt1,hapref,hapalt,missing',
            '--out', str(prefix)], stdout=subprocess.DEVNULL)
        deadline = time.monotonic() + 86400
        while plink.poll() is None:
            if selector.poll() is not None:
                raise RuntimeError(f'{chrom}: selector exited before PLINK')
            if time.monotonic() >= deadline:
                raise TimeoutError(f'{chrom}: genotype count timeout')
            time.sleep(0.5)
        os.close(holder)
        holder = None
        if selector.wait(timeout=120) or plink.returncode:
            raise RuntimeError(f'{chrom}: genotype count or selector failed')
    finally:
        if holder is not None:
            os.close(holder)
        os.close(read_fd)
        stop(plink)
        stop(selector)
    selected = json.loads(selection.read_text())
    if selected['call_ge_98_sites'] != expected.get('call_ge_98_sites', 0):
        raise ValueError(f'{chrom}: independent call-rate recount mismatch')
    if (selected['tie1'] != expected.get('mac_1', 0) - expected.get('c1_het', 0) or
        selected['tie2'] != expected.get('mac2_one_hom', 0) - expected.get('c1_hom', 0) or
        selected['minor_ref'] + selected['minor_alt'] + selected['tie2'] != expected.get('mac2_one_hom', 0)):
        raise ValueError(f'{chrom}: selected direction counts differ from recount')
    vectors = {}
    plans = [('mac1', expected.get('mac_1', 0), ['--mac', '1', '--max-mac', '1'], 'het', 'HET_CT'),
             ('mac2', expected.get('mac_2', 0), ['--mac', '2', '--max-mac', '2'], 'dipsingle,het', None),
             ('ref', selected['minor_ref'], ['--extract', str(paths['ref'])], 'homref', 'HOM_REF_CT'),
             ('tie1', selected['tie1'], ['--extract', str(paths['tie1'])], 'het', 'HET_CT'),
             ('tie2', selected['tie2'], ['--extract', str(paths['tie2'])], 'homalt', 'HOM_ALT_CT')]
    for name, count, filters, cols, column in plans:
        if not count:
            vectors[name] = [0] * n if column else ([0] * n, [0] * n)
            continue
        dest = Path(str(prefix) + '.' + name)
        invoke([*base, *filters, '--sample-counts', 'cols=' + cols], dest, count)
        table = read_tsv(Path(str(dest) + '.scount'))
        if [r['#IID'] for r in table] != ids:
            raise ValueError(f'{chrom} {name}: sample order mismatch')
        if column:
            vectors[name] = [int(r[column]) for r in table]
        else:
            vectors[name] = ([int(r['DIPLOID_SINGLETON_CT']) for r in table],
                             [int(r['HET_CT']) for r in table])
    one, tie1 = vectors['mac1'], vectors['tie1']
    dip, het2 = vectors['mac2']
    ref, tie2 = vectors['ref'], vectors['tie2']
    if (sum(one) != expected.get('mac_1', 0) or sum(tie1) != selected['tie1'] or
        sum(ref) != selected['minor_ref'] or sum(tie2) != selected['tie2'] or
        sum(het2) != 2 * expected.get('mac2_two_het', 0) or
        sum(dip) != selected['minor_alt'] + selected['tie2']):
        raise ValueError(f'{chrom}: per-sample counts disagree with sites')
    corrected = [d + r - t for d, r, t in zip(dip, ref, tie2)]
    if (min(corrected, default=0) < 0 or any(h < t for h, t in zip(one, tie1)) or
        any(d < t for d, t in zip(dip, tie2)) or sum(corrected) != expected.get('c1_hom', 0)):
        raise ValueError(f'{chrom}: corrected homozygote totals mismatch')
    with Path(str(prefix) + '.samples.tsv').open('x', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['sample', 'mac1_het', 'mac1_tie', 'c1_het_oriented',
                         'mac2_one_hom_oriented', 'mac2_two_het_including_ties', 'mac2_tie_alt'])
        for i, sample in enumerate(ids):
            writer.writerow([sample, one[i], tie1[i], one[i] - tie1[i], corrected[i], het2[i], tie2[i]])
    return chrom, n, selected['minor_ref'], selected['tie1'], selected['tie2']


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--run', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--jobs', type=int, default=2)
    parser.add_argument('--chrom', action='append')
    parser.add_argument('--exclude', action='append', default=[])
    args = parser.parse_args()
    rows = [read_tsv(p)[0] for p in sorted((args.input / 'variant').glob('chr*.counts.tsv'))]
    if len(rows) != 45 or sum(int(r['n_snp_keep80']) == 0 for r in rows) != 1 or args.jobs <= 0:
        raise ValueError('Invalid shard inventory or job count')
    rows = [r for r in rows if int(r['n_snp_keep80']) and (not args.chrom or r['chrom'] in args.chrom)
            and r['chrom'] not in args.exclude]
    if not rows:
        raise ValueError('No selected shards')
    with (args.output / 'roster.tsv').open('x') as roster:
        roster.write('chrom\n')
        for row in rows:
            roster.write(row['chrom'] + '\n')
    with (args.output / 'status.tsv').open('x', buffering=1) as status:
        status.write('chrom\tsamples\tminor_ref_mac2_hom\tmac1_tie\tmac2_tie\n')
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
