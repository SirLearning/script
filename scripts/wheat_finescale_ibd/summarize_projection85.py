#!/usr/bin/env python3
"""Audit 85-line IBDseq candidate vectors and pair-callable exposure."""
import collections
import argparse
import csv
import json
import math
from pathlib import Path
import re

from pairwise_report import union

RUN = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom')
ROOT = RUN / 'ibd/benchmark85'
SOURCE = RUN / 'painting/projection_bench_1A'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=ROOT)
    parser.add_argument('--source', type=Path, default=SOURCE)
    parser.add_argument('--chrom', default='chr1A')
    args = parser.parse_args()
    outputs = [args.root / x for x in ('pair_candidates.tsv', 'target_summary.tsv', 'benchmark_summary.json')]
    if any(p.exists() or p.is_symlink() for p in outputs):
        raise FileExistsError('Output exists')
    with (SOURCE / 'samples.tsv').open(newline='') as f:
        samples = list(csv.DictReader(f, delimiter='\t'))
    ids = {r['sample'] for r in samples}
    with (args.source / 'training_basis_v2.markers.tsv').open(newline='') as f:
        positions = {int(r['pos']) for r in csv.DictReader(f, delimiter='\t')}
    with (args.root / 'pair_callability.tsv').open(newline='') as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    if len(ids) != 85 or len(positions) < 100 or len(rows) != 77 * 8:
        raise ValueError('Unexpected fixed benchmark inventory')
    log = (args.root / 'ibdseq.stdout').read_text()
    if 'Exit status: 0' not in log or 'End Time' not in log:
        raise ValueError('Caller did not complete')
    ld = re.search(r'^\s*LD-thinned\s*:\s*(\d+)', log, re.M)
    markers_match = re.search(r'^\s*markers\s*:\s*(\d+)\s*$', log, re.M)
    if not ld or not re.search(r'^\s*samples\s*:\s*85\s*$', log, re.M) or not markers_match or int(markers_match.group(1)) != len(positions):
        raise ValueError('Caller log denominators mismatch')
    calls = collections.defaultdict(list)
    raw_count = 0
    with (args.root / 'ibdseq.ibd').open() as f:
        for line in f:
            fields = line.split()
            raw_count += 1
            if len(fields) != 8 or fields[0] not in ids or fields[2] not in ids or fields[0] == fields[2] or fields[1] != '0' or fields[3] != '0' or fields[4] != args.chrom:
                raise ValueError('Invalid IBDseq record')
            a, b, lod = int(fields[5]), int(fields[6]), float(fields[7])
            if a not in positions or b not in positions or a > b or not math.isfinite(lod) or lod < 0:
                raise ValueError('Invalid candidate coordinates or LOD')
            calls[tuple(sorted((fields[0], fields[2])))].append((a, b))
    for r in rows:
        called, sites = int(r['joint_called']), int(r['sites'])
        if sites != len(positions) or not 0 <= int(r['joint_homozygous']) <= called <= sites:
            raise ValueError('Invalid pair callability')
        spans = union(calls.get(tuple(sorted((r['target'], r['donor']))), []))
        r['candidate_union_bp'] = sum(b - a + 1 for a, b in spans)
        r['eligible_joint50_disjoint_component'] = str(called * 2 >= sites and r['same_component'] == 'False')
    targets = []
    for target in sorted({r['target'] for r in rows}):
        mine = [r for r in rows if r['target'] == target]
        eligible = [r for r in mine if r['eligible_joint50_disjoint_component'] == 'True']
        positives = sum(int(r['candidate_union_bp']) > 0 for r in eligible)
        targets.append({'target': target, 'role': mine[0]['role'], 'area': mine[0]['target_area'],
                        'eligible_donors': len(eligible), 'positive_donors': positives,
                        'zero_candidate_vector': str(positives == 0) if eligible else 'NA_no_eligible_donor',
                        'min_joint_called': min(int(r['joint_called']) for r in mine),
                        'max_joint_called': max(int(r['joint_called']) for r in mine)})
    for path, data in zip(outputs[:2], (rows, targets)):
        with path.open('x', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=list(data[0]), delimiter='\t')
            writer.writeheader()
            writer.writerows(data)
    results = {'samples': 85, 'sites': len(positions), 'ld_retained_sites': int(ld.group(1)),
               'all_raw_ibdseq_segment_lines': raw_count, 'target_donor_pairs': len(rows),
               'eligibility': 'joint called >=50% of selected sites and different recorded component; component inequality does not prove unrelatedness',
               'targets': len(targets), 'targets_no_eligible_donor': sum(r['zero_candidate_vector'] == 'NA_no_eligible_donor' for r in targets),
               'targets_zero_eligible_candidate_vector': sum(r['zero_candidate_vector'] == 'True' for r in targets),
               'scope': '85 LR lines only, 69 previously evaluated; engineering benchmark, not independent validation or ancestry'}
    with outputs[2].open('x') as f:
        json.dump(results, f, indent=2)
        f.write('\n')
    print(json.dumps(results))


if __name__ == '__main__':
    main()
