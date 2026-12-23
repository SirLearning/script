#!/usr/bin/env python3
"""Collect per-stage resource evidence from 19-window time logs."""
import csv
import json
import os
from pathlib import Path
import re

ROOT = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/ibd/projection85_multichrom_v1')


def seconds(value):
    parts = [float(x) for x in value.split(':')]
    result = 0
    for part in parts:
        result = 60 * result + part
    return result


def main():
    files = [ROOT / 'summary_v1/stage_resources.tsv', ROOT / 'summary_v1/stage_resources.json']
    if any(p.exists() or p.is_symlink() for p in files):
        raise FileExistsError('Output exists')
    freeze = json.loads((ROOT / 'freeze.json').read_text())
    rows = []
    for chrom in sorted(freeze['windows']):
        state = json.loads((ROOT / chrom / 'window.complete.json').read_text())['status']
        stages = ('extract', 'basis') if state == 'training_marker_gate_failed_no_caller' else ('extract', 'basis', 'select', 'ibdseq', 'summarize')
        for stage in stages:
            log = (ROOT / chrom / f'{stage}.stdout').read_text()
            wall = re.search(r'^\s*Elapsed \(wall clock\) time \(h:mm:ss or m:ss\):\s*(\S+)', log, re.M)
            rss = re.search(r'^\s*Maximum resident set size \(kbytes\):\s*(\d+)', log, re.M)
            if not wall or not rss or not re.search(r'^\s*Exit status:\s*0\s*$', log, re.M):
                raise ValueError(f'Incomplete resource evidence: {chrom} {stage}')
            rows.append({'chromosome': chrom, 'stage': stage, 'wall_seconds': seconds(wall.group(1)), 'max_rss_kib': int(rss.group(1))})
    with files[0].open('x', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t')
        w.writeheader()
        w.writerows(rows)
    size = sum((Path(root) / name).stat().st_size for root, _, names in os.walk(ROOT) for name in names)
    with files[1].open('x') as f:
        json.dump({'windows': len(freeze['windows']), 'stages': len(rows), 'stage_wall_seconds_sum': sum(x['wall_seconds'] for x in rows),
                   'max_stage_rss_kib': max(x['max_rss_kib'] for x in rows), 'pilot_directory_logical_bytes': size,
                   'limits': 'Stage sum excludes orchestration; RSS is per stage; no whole-cohort extrapolation.'}, f, indent=2)
        f.write('\n')
    print(f'{len(rows)} stage logs; sum {sum(x["wall_seconds"] for x in rows):.2f}s; max RSS {max(x["max_rss_kib"] for x in rows)} KiB')


if __name__ == '__main__':
    main()
