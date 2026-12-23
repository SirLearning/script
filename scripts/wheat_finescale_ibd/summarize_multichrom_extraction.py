#!/usr/bin/env python3
"""Inventory frozen-window extraction evidence, including the manual first window."""
import csv
from datetime import datetime
import json
from pathlib import Path
import re

RUN = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom')


def elapsed(path):
    text = path.read_text()
    start = re.search(r'^Start time: (.+)$', text, re.M)
    end = re.search(r'^End time: (.+)$', text, re.M)
    if not start or not end:
        raise ValueError(f'Incomplete PLINK log: {path}')
    fmt = '%a %b %d %H:%M:%S %Y'
    return int((datetime.strptime(end.group(1), fmt) - datetime.strptime(start.group(1), fmt)).total_seconds())


def main():
    output = RUN / 'extraction_inventory.tsv'
    report = RUN / 'extraction_inventory.json'
    if any(p.exists() or p.is_symlink() for p in (output, report)):
        raise FileExistsError('Output exists')
    plan = json.loads((RUN / 'map_window_plan_v2.json').read_text())
    expected = {f'chr{i}{s}' for i in range(1, 8) for s in 'ABD'}
    if {x['chromosome'] for x in plan['windows']} != expected or len(plan['windows']) != 21:
        raise ValueError('Plan does not contain exactly 21 chromosomes')
    genotypes = RUN / 'genotypes'
    actual = {p.name[:-len('_raw_vcf.vcf.gz')] for p in genotypes.glob('chr*_raw_vcf.vcf.gz')}
    if actual != expected:
        raise ValueError(f'Unexpected VCF inventory: {sorted(actual ^ expected)}')
    rows = []
    for window in plan['windows']:
        chrom = window['chromosome']
        raw = genotypes / f'{chrom}_raw.log'
        exported = genotypes / f'{chrom}_raw_vcf.log'
        log = raw.read_text()
        match = re.search(r'^(\d+) variants remaining after main filters\.$', log, re.M)
        if not match or '--keep: 32 samples remaining.' not in log:
            raise ValueError(f'Invalid extraction log: {chrom}')
        count = int(match.group(1))
        if chrom != 'chr1A':
            evidence = json.loads((genotypes / f'{chrom}_extraction.json').read_text())
            if evidence['chromosome'] != chrom or evidence['vcf_records'] != count or evidence['sample_count'] != 32:
                raise ValueError(f'JSON/log disagreement: {chrom}')
        rows.append({'chromosome': chrom, 'records': count, 'samples': 32,
                     'extract_seconds': elapsed(raw), 'export_seconds': elapsed(exported),
                     'vcf_bytes': (genotypes / f'{chrom}_raw_vcf.vcf.gz').stat().st_size,
                     'evidence': 'manual PLINK logs and independent VCF check' if chrom == 'chr1A' else 'extraction JSON and PLINK logs'})
    with output.open('x', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)
    with report.open('x') as f:
        json.dump({'chromosomes': len(rows), 'samples': 32, 'records_sum': sum(x['records'] for x in rows),
                   'plink_extract_seconds_sum': sum(x['extract_seconds'] for x in rows),
                   'plink_export_seconds_sum': sum(x['export_seconds'] for x in rows),
                   'scope': '32 samples; one preselected distal window per chromosome; no full-cohort runtime estimate'}, f, indent=2)
        f.write('\n')
    print(json.dumps({'chromosomes': len(rows), 'records': sum(x['records'] for x in rows)}))


if __name__ == '__main__':
    main()
