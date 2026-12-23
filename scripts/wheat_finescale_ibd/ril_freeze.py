#!/usr/bin/env python3
"""Freeze a CsRe RIL pilot using only the public archive header."""
import csv
import hashlib
import json
import os
from pathlib import Path
import random
import sys
import zipfile

RUN = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/53run_wheat_ibd_calibration')
ARCHIVE = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/44run_finescale_ibd_pilot/official_sources/csre_genotyping.zip')
ARCHIVE_SHA = '16c4eed2a155b575b95ed6ff79a5ec34544af9197e63e2171529520e23978b0a'
SEED = 20261219


def assign(ids):
    if len(ids) != 406 or len(set(ids)) != 406 or any(not s or s.strip() != s for s in ids):
        raise ValueError('Expected 406 unique nonempty RIL IDs')
    ids = sorted(ids)
    random.Random(SEED).shuffle(ids)
    dev, tune, final = ids[:32], ids[32:64], ids[64:96]
    return {'development': dev, 'tune': tune, 'final': final,
            'tune_pairs': [[tune[i], tune[i + 1]] for i in range(0, 32, 2)]}


def block_role(bp, width):
    if bp < 1 or width not in (2_000_000, 5_000_000):
        raise ValueError('Invalid coordinate or block size')
    return 'input' if ((bp - 1) // width) % 2 == 0 else 'withheld'


def main():
    if Path.cwd().resolve() != RUN.resolve():
        raise RuntimeError('Run from the calibration run directory')
    if hashlib.sha256(ARCHIVE.read_bytes()).hexdigest() != ARCHIVE_SHA:
        raise ValueError('Archive checksum mismatch')
    with zipfile.ZipFile(ARCHIVE) as z:
        if z.namelist() != ['csre_genotyping.txt']:
            raise ValueError('Unexpected archive contents')
        with z.open('csre_genotyping.txt') as stream:
            header = next(csv.reader([stream.readline().decode('utf-8').rstrip('\r\n')], delimiter='\t'))
    if header[:5] != ['population', 'chr', 'region', 'SNP', 'posSNP']:
        raise ValueError('Unexpected genotype header')
    groups = assign(header[5:])
    design = {
        'archive': str(ARCHIVE), 'archive_sha256': ARCHIVE_SHA,
        'archive_member': 'csre_genotyping.txt', 'source_header_sha256': hashlib.sha256(('\t'.join(header)+'\n').encode()).hexdigest(),
        'source_genotype_columns': 406, 'seed': SEED, 'python_version': sys.version,
        'selection': 'Sort unique IDs, Python random.Random(seed).shuffle, select first 96 into consecutive 32-person folds.',
        'groups': groups, 'pilot_allowed_chromosomes': ['1A', '1B', '1D', '3B'],
        'final_locked_chromosomes': ['6A', '6B', '6D'],
        'development_access': 'Only development and tune genotypes on pilot chromosomes. Do not evaluate final individuals or chr6 records until independent transfer review.',
        'folds_bp': [2000000, 5000000],
        'block_rule': '1-based physical blocks: even floor((bp-1)/width) input; odd withheld. Both sizes prespecified, neither chosen by outcomes.',
        'input': 'UW unphased only, development+tune 64; A/B are same-site parental codes, anonymous homozygous 0/0 or 1/1; - missing. No nucleotide or natural phase claim.',
        'marker_gate': 'At least 100 input SNPs and 50 UW LD-retained sites per chromosome; otherwise sparse descriptive only.',
        'score_gate': 'At least 20 jointly observed withheld markers per pair/chromosome; scored block additionally >=5 jointly called and >=50% jointly called of withheld sites. Zero eligible blocks is NA. A completed no-segment call with adequate support is assessed negative; failure or insufficient support is NA.',
        'outcomes': 'Within heldout eligible blocks report parental-state agreement and disagreement by candidate presence, complete counts and denominators, caller no-calls, longest observed same/opposite runs and their gaps, per-pair/chr/SG exposure. Marker-block and pair dependence prevents naive independent-site uncertainty.',
        'boundaries': 'Bracket state transitions between adjacent observed heldout opposite/same anchors with <=5 Mb gap only; report interval censoring and caller-boundary distance. Do not impute across gaps.',
        'negative_control': 'Opposite-parent observed states are state-specific negatives, not proof of natural non-IBD. Preserve original LD and coordinates; 2 and 5 Mb blocked folds are sensitivity analyses.',
        'cautions': 'Array ascertainment, recombination dependence and adjacent-site correlations persist. No natural-population IBD truth, independent experiment, actual nucleotide orientation or fully independent validation is claimed.',
        'resources': {'max_cores': 2, 'max_process_address_space_gib': 8, 'max_added_disk_gib': 5, 'min_free_tib': 1, 'cwd': str(RUN)},
        'release_gate': 'Technical correctness and sufficient scorable exposure; no adaptive selection using final-fold outcomes.'
    }
    target = RUN / 'ril'
    os.mkdir(target)
    with (target / 'freeze.json').open('x') as stream:
        json.dump(design, stream, indent=2)
        stream.write('\n')
    print(hashlib.sha256((target / 'freeze.json').read_bytes()).hexdigest())


if __name__ == '__main__':
    main()
