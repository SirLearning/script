"""Look up sampled sites in the pre-existing indexed 50-BAM site-MQ tracks."""

import argparse
import csv
import math
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

TABIX = '/data/home/tusr1/miniconda3/envs/stats/bin/tabix'


def classify_mq(values):
    if not values:
        return '', 'no_record'
    if len(set(values)) > 1:
        return '', 'duplicate_conflict'
    if values[0] == '.':
        return '', 'dot'
    return values[0], 'numeric_duplicate_identical' if len(values) > 1 else 'numeric'


def run_arm(arm, rows, track_root, output):
    directory = output / arm
    directory.mkdir()
    regions = directory / 'regions.tsv'
    if len({(r['chrom'], r['pos']) for r in rows}) != len(rows):
        raise ValueError(f'{arm}: duplicate positions')
    with regions.open('x') as f:
        for row in sorted(rows, key=lambda r: int(r['pos'])):
            f.write(f"{row['chrom']}\t{row['pos']}\t{row['pos']}\n")
    track = track_root / (arm + '.site_mq.ref.txt.bgz')
    if not track.exists() or not Path(str(track) + '.tbi').exists():
        raise ValueError(f'{arm}: MQ track/index missing')
    query = subprocess.run([TABIX, '-R', str(regions), str(track)], text=True,
                           capture_output=True, check=True, timeout=3600)
    found = {}
    requested = {(r['chrom'], r['pos']) for r in rows}
    for line in query.stdout.splitlines():
        chrom, pos, mq = line.split('\t')[:3]
        key = (chrom, pos)
        if key not in requested:
            raise ValueError(f'{arm}: unexpected MQ coordinate')
        if mq != '.' and (not math.isfinite(float(mq)) or not 0 <= float(mq) <= 255):
            raise ValueError(f'{arm}: invalid MQ value')
        found.setdefault(key, []).append(mq)
    with (directory / 'mq.tsv').open('x', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['id', 'mq', 'status', 'source_rows'])
        for row in rows:
            values = found.get((row['chrom'], row['pos']), [])
            value, status = classify_mq(values)
            writer.writerow([row['id'], value, status, len(values)])
    return arm, len(rows), sum(1 for values in found.values() if len(set(values)) == 1 and values[0] != '.')


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--selected', type=Path, required=True)
    parser.add_argument('--track-root', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--jobs', type=int, default=3)
    parser.add_argument('--arm')
    args = parser.parse_args()
    run_root = Path('/data/home/tusr1/01projects/vmap4/20stats.genome/21run_mac_reliability').resolve()
    track_root = Path('/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v1_pileup_mq').resolve()
    if (args.track_root.resolve() != track_root or not args.output.resolve().is_relative_to(run_root)
        or any(args.output.iterdir())):
        raise ValueError('Unexpected track or output directory')
    groups = {}
    with args.selected.open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            if args.arm and row['arm'] != args.arm:
                continue
            groups.setdefault(row['arm'], []).append(row)
    if len(groups) != (1 if args.arm else 21) or args.jobs < 1:
        raise ValueError('Unexpected arm count or worker limit')
    with (args.output / 'status.tsv').open('x', buffering=1, newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['arm', 'selected_sites', 'numeric_mq_rows'])
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            futures = [pool.submit(run_arm, arm, rows, args.track_root, args.output)
                       for arm, rows in sorted(groups.items())]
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
