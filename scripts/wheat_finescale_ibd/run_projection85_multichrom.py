#!/usr/bin/env python3
"""Freeze and serially execute the reviewed 85-line multiwindow IBDseq pilot."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

RUN = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom')
OLD = RUN.parent / '44run_finescale_ibd_pilot'
BASE = RUN / 'painting/projection_bench_1A'
DEST = RUN / 'ibd/projection85_multichrom_v1'
SCRIPTS = Path(__file__).resolve().parent
PGEN = Path('/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v4_filtered')
PY = '/data/home/tusr1/miniconda3/envs/stats/bin/python'
PLINK = '/data/home/tusr1/miniconda3/envs/popstruct/bin/plink2'
JAVA = '/data/home/tusr1/miniconda3/envs/popstruct/bin/java'
FREEZE_SHA256 = '1c47dcbf67ec8cc4b076583e0f096a2fc57acb648f6c3285d8286ea5c76a3c27'


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def disk_guard():
    total = sum((Path(root) / f).stat().st_size for root, _, files in os.walk(DEST) for f in files)
    if shutil.disk_usage(DEST).free < 1024**4 or total > int(4.5 * 1024**3):
        raise RuntimeError(f'Disk guard: pilot bytes={total}; 0.5 GiB reserve, free floor 1 TiB')


def freeze():
    plan = RUN / 'map_window_plan_v2.json'
    roster = BASE / 'samples.tsv'
    keep = BASE / 'samples.keep'
    previous = BASE / 'freeze.json'
    qc = RUN / 'painting/multichrom_inventory_v2.tsv'
    with roster.open(newline='') as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    ids = {r['sample'] for r in rows}
    frozen = json.loads(previous.read_text())
    if len(rows) != 85 or len(ids) != 85 or sha(roster) != frozen['samples_sha256']:
        raise ValueError('Frozen 85-line manifest mismatch')
    keep_ids = [x.strip().split()[-1] for x in keep.read_text().splitlines() if x.strip() and not x.startswith('#')]
    if len(keep_ids) != 85 or set(keep_ids) != ids:
        raise ValueError('Keep file differs from roster')
    with qc.open(newline='') as f:
        qc_rows = list(csv.DictReader(f, delimiter='\t'))
    passed = {r['chromosome'] for r in qc_rows if r['retained_marker_spacing_le_2mb_and_2cm'] == 'True'}
    expected = {f'chr{i}{s}' for i in range(1, 8) for s in 'ABD'} - {'chr7B'}
    if passed != expected or len(qc_rows) != 21:
        raise ValueError('Unexpected prior 32-line gate inventory')
    p = json.loads(plan.read_text())
    records = {}
    for chrom in sorted(passed - {'chr1A'}):
        mapping = RUN / 'maps' / f'{chrom}.map'
        anchors = OLD / 'official_sources/csre_qc_v2' / f'{chrom}.anchors.tsv'
        psam = PGEN / f'{chrom}.plink2.psam'
        samples = [line.split('\t')[0] for line in psam.read_text().splitlines()[1:] if line]
        if len(samples) != len(set(samples)) or not ids <= set(samples) or sha(anchors) != p['source_anchor_sha256'][chrom]:
            raise ValueError(f'Input sample or anchor mismatch: {chrom}')
        choice = [r for r in p['windows'] if r['chromosome'] == chrom and r['status'] == 'selected']
        if len(choice) != 1:
            raise ValueError('No unique plan window')
        records[chrom] = {'window': choice[0]['window'], 'map_sha256': sha(mapping),
                          'anchor_sha256': sha(anchors), 'psam_sha256': sha(psam)}
    if len(records) != 19:
        raise ValueError('Expected exactly 19 additional windows')
    DEST.mkdir()
    data = {'plan_sha256': sha(plan), 'roster_sha256': sha(roster), 'keep_sha256': sha(keep),
            'original_freeze_sha256': sha(previous), 'prior_qc_sha256': sha(qc), 'windows': records,
            'excluded': {'chr7B': 'prior retained marker spacing failed', 'chr1A': 'previously completed benchmark'},
            'rules': '8 backbone plus 8 surrogate training complete homozygous; backbone polymorphic; targets do not choose sites; observed GT unchanged; 100 sites, 2 cM span, <=2 Mb and <=2 cM retained gaps',
            'limits': '69 targets previously evaluated; 8 surrogates participate in basis; no independent validation or ancestry claims'}
    with (DEST / 'freeze.json').open('x') as f:
        json.dump(data, f, indent=2)
        f.write('\n')
    print('Frozen 85 samples; 19 windows, 7B excluded; hash inventory written', flush=True)


def run(chrom):
    if sha(DEST / 'freeze.json') != FREEZE_SHA256:
        raise ValueError('Pilot freeze changed')
    frozen = json.loads((DEST / 'freeze.json').read_text())
    if chrom not in frozen['windows']:
        raise ValueError('Chromosome outside frozen selection')
    for path, key in ((RUN / 'map_window_plan_v2.json', 'plan_sha256'), (BASE / 'samples.tsv', 'roster_sha256'),
                      (BASE / 'samples.keep', 'keep_sha256'), (BASE / 'freeze.json', 'original_freeze_sha256'),
                      (RUN / 'painting/multichrom_inventory_v2.tsv', 'prior_qc_sha256')):
        if sha(path) != frozen[key]:
            raise ValueError(f'Frozen file changed: {path}')
    w = frozen['windows'][chrom]
    mapping = RUN / 'maps' / f'{chrom}.map'
    anchors = OLD / 'official_sources/csre_qc_v2' / f'{chrom}.anchors.tsv'
    psam = PGEN / f'{chrom}.plink2.psam'
    for path, key in ((mapping, 'map_sha256'), (anchors, 'anchor_sha256'), (psam, 'psam_sha256')):
        if sha(path) != w[key]:
            raise ValueError(f'Frozen chromosome input changed: {path}')
    disk_guard()
    dest = DEST / chrom
    dest.mkdir()
    raw = dest / 'raw'
    basis = dest / 'training_basis_v2'
    ibd = dest / 'ibdseq'
    commands = [
        [PLINK, '--pfile', str(PGEN / f'{chrom}.plink2'), '--allow-extra-chr', '--chr', chrom,
         '--from-bp', str(w['window']['start_bp']), '--to-bp', str(w['window']['end_bp']),
         '--keep', str(BASE / 'samples.keep'), '--snps-only', 'just-acgt', '--max-alleles', '2',
         '--export', 'vcf', 'bgz', '--threads', '2', '--memory', '6000', '--out', str(raw)],
        [PY, '-B', str(SCRIPTS / 'multichrom_projection_markers.py'), str(raw) + '.vcf.gz', str(mapping), str(anchors),
         str(RUN / 'map_window_plan_v2.json'), str(BASE / 'freeze.json'), str(BASE / 'samples.tsv'), str(basis), '--chrom', chrom],
        [PY, '-B', str(SCRIPTS / 'select_projection85.py'), '--source', str(dest), '--out', str(dest), '--samples', str(BASE / 'samples.tsv')],
        [JAVA, '-Xmx4g', '-XX:ActiveProcessorCount=2', '-jar', str(OLD / 'official_sources/ibdseq.r1206.jar'),
         f'gt={dest / "basis_unphased.vcf.gz"}', f'out={ibd}', 'nthreads=2'],
        [PY, '-B', str(SCRIPTS / 'summarize_projection85.py'), '--root', str(dest), '--source', str(dest), '--chrom', chrom],
    ]
    for i, (name, command) in enumerate(zip(('extract', 'basis', 'select', 'ibdseq', 'summarize'), commands)):
        disk_guard()
        if i == 2:
            qc = json.loads((dest / 'training_basis_v2.summary.json').read_text())
            if qc['training_site_gate_pass'] is not True or qc['spacing_le_2mb_2cm'] is not True:
                with (dest / 'window.complete.json').open('x') as f:
                    json.dump({'chromosome': chrom, 'status': 'training_marker_gate_failed_no_caller', 'basis': qc, 'commands': commands[:2]}, f, indent=2)
                    f.write('\n')
                print(chrom, 'training marker gate failed; no caller', flush=True)
                return
        with (dest / f'{name}.stdout').open('x') as f:
            result = subprocess.run(['/usr/bin/time', '-v'] + command, cwd=RUN, stdout=f, stderr=subprocess.STDOUT)
        if result.returncode:
            raise RuntimeError(f'{chrom} {name} exit {result.returncode}; partial files retained')
    with (dest / 'window.complete.json').open('x') as f:
        json.dump({'chromosome': chrom, 'status': 'caller_and_audit_complete', 'commands': commands,
                   'basis_sha256': sha(dest / 'training_basis_v2.markers.tsv'), 'caller_summary_sha256': sha(dest / 'benchmark_summary.json')}, f, indent=2)
        f.write('\n')
    print(chrom, 'caller and audit complete', flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('action', choices=('freeze', 'run'))
    p.add_argument('chromosome', nargs='?')
    args = p.parse_args()
    if args.action == 'freeze' and args.chromosome is None:
        freeze()
    elif args.action == 'run' and args.chromosome:
        run(args.chromosome)
    else:
        sys.exit('Use freeze or run CHROMOSOME')
