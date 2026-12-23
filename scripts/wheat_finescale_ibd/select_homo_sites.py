#!/usr/bin/env python3
"""Select an independently audited, complete-homozygote marker set from a VCF."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('vcf', type=Path)
    p.add_argument('markers', type=Path)
    p.add_argument('samples', type=Path)
    p.add_argument('qc', type=Path)
    p.add_argument('output', type=Path)
    args = p.parse_args()
    report = Path(str(args.output) + '.json')
    if any(x.exists() or x.is_symlink() for x in (args.output, report)):
        raise FileExistsError('Output or report exists')
    qc = json.loads(args.qc.read_text())
    if qc.get('passed') is not True:
        raise ValueError('Marker support gate did not pass')
    for path, bucket in ((args.vcf, 'input_sha256'), (args.samples, 'input_sha256'), (args.markers, 'output_sha256')):
        if hashlib.sha256(path.read_bytes()).hexdigest() != qc[bucket].get(str(path)):
            raise ValueError(f'Input differs from support report: {path}')
    with args.markers.open(newline='') as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    keys = [(r['chrom'], r['pos'], r['id'], r['ref'], r['alt']) for r in rows]
    if not keys or len(set(keys)) != len(keys) or len({(x[0], x[1]) for x in keys}) != len(keys):
        raise ValueError('Empty, duplicate or ambiguous markers')
    if len(keys) != qc['counts']['retained'] or {x[0] for x in keys} != {qc['chromosome']}:
        raise ValueError('Marker manifest differs from support report')
    with args.samples.open(newline='') as f:
        sample_rows = list(csv.DictReader(f, delimiter='\t'))
    expected = {r['sample'] for r in sample_rows}
    if len(sample_rows) != 32 or len(expected) != 32:
        raise ValueError('Expected 32 distinct samples')
    selected = set(keys)
    observed = []
    ids = None
    with gzip.open(args.vcf, 'rt') as inp, args.output.open('xb') as raw:
        with gzip.GzipFile(fileobj=raw, mode='wb', mtime=0) as out:
            for line in inp:
                if line.startswith('#CHROM\t'):
                    if ids is not None:
                        raise ValueError('Repeated header')
                    ids = line.rstrip('\n').split('\t')[9:]
                    if len(ids) != 32 or len(set(ids)) != 32 or set(ids) != expected:
                        raise ValueError('Sample mismatch')
                if line.startswith('#'):
                    out.write(line.encode())
                    continue
                fields = line.rstrip('\n').split('\t')
                if ids is None or len(fields) != 41:
                    raise ValueError('VCF header or width invalid')
                key = tuple(fields[:5])
                if key not in selected:
                    continue
                gt = fields[8].split(':').index('GT')
                calls = [cell.split(':')[gt] for cell in fields[9:]]
                if set(calls) != {'0/0', '1/1'}:
                    raise ValueError('Selected marker is not complete homozygous polymorphic')
                observed.append(key)
                out.write(line.encode())
    if ids is None or observed != keys:
        raise ValueError('Selected VCF records differ in identity or order from marker manifest')
    with report.open('x') as f:
        json.dump({'records': len(observed), 'samples': len(ids),
                   'markers_sha256': hashlib.sha256(args.markers.read_bytes()).hexdigest(),
                   'samples_sha256': hashlib.sha256(args.samples.read_bytes()).hexdigest(),
                   'status': 'complete'}, f, indent=2)
        f.write('\n')


if __name__ == '__main__':
    main()
