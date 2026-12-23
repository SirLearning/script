#!/usr/bin/env python3
"""Run official IBD callers on one independently accepted 32-line window."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess

RUN = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom')
OLD = RUN.parent / '44run_finescale_ibd_pilot'
SCRIPTS = Path(__file__).parent
PYTHON = '/data/home/tusr1/miniconda3/envs/stats/bin/python'
JAVA = '/data/home/tusr1/miniconda3/envs/popstruct/bin/java'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('chromosome')
    chrom = parser.parse_args().chromosome
    plan = json.loads((RUN / 'map_window_plan_v2.json').read_text())
    if chrom == 'chr1A' or len([x for x in plan['windows'] if x['chromosome'] == chrom and x['status'] == 'selected']) != 1:
        raise ValueError('Expected unique selected chromosome with no prior caller run')
    output = RUN / 'ibd'
    if list(output.glob(chrom + '_*')):
        raise FileExistsError('Caller output or partial output exists')
    if shutil.disk_usage(RUN).free < 1024**4:
        raise RuntimeError('Free disk space below 1 TiB')
    painting = RUN / 'painting'
    qc_path = painting / f'{chrom}.report.json'
    qc = json.loads(qc_path.read_text())
    mapping = RUN / 'maps' / f'{chrom}.map'
    if qc.get('passed') is not True or hashlib.sha256(mapping.read_bytes()).hexdigest() != qc['input_sha256'].get(str(mapping)):
        raise ValueError('Map differs from accepted support report')
    vcf = output / f'{chrom}_homo.vcf.gz'
    phased = output / f'{chrom}_homo_phased.vcf.gz'
    ibd = output / f'{chrom}_ibdseq'
    hap = output / f'{chrom}_hapibd'
    samples = OLD / 'panel/cp_train32/train32.tsv'
    commands = [
        [PYTHON, '-B', str(SCRIPTS / 'select_homo_sites.py'), str(RUN / 'genotypes' / f'{chrom}_raw_vcf.vcf.gz'),
         str(painting / f'{chrom}.markers.tsv'), str(samples), str(qc_path), str(vcf)],
        [PYTHON, '-B', str(SCRIPTS / 'homo_phase.py'), str(vcf), str(samples), str(phased), '--chrom', chrom],
        [JAVA, '-Xmx4g', '-XX:ActiveProcessorCount=2', '-jar', str(OLD / 'official_sources/ibdseq.r1206.jar'),
         f'gt={vcf}', f'out={ibd}', 'nthreads=2'],
        [JAVA, '-Xmx4g', '-XX:ActiveProcessorCount=2', '-jar', str(OLD / 'hap_ibd_official_a3fdd2d/hap-ibd.jar'),
         f'gt={phased}', f'map={mapping}', f'out={hap}', 'nthreads=2'],
    ]
    for command in commands[:2]:
        subprocess.run(command, check=True, cwd=RUN)
    for command, prefix in zip(commands[2:], (ibd, hap)):
        with Path(str(prefix) + '.stdout').open('x') as f:
            subprocess.run(command, check=True, cwd=RUN, stdout=f, stderr=subprocess.STDOUT)
    with (output / f'{chrom}_callers.complete.json').open('x') as f:
        json.dump({'chromosome': chrom, 'commands': commands, 'map_sha256': hashlib.sha256(mapping.read_bytes()).hexdigest(),
                   'marker_sha256': hashlib.sha256((painting / f'{chrom}.markers.tsv').read_bytes()).hexdigest(),
                   'records': qc['counts']['retained'], 'status': 'processes exited zero; candidate validation pending'}, f, indent=2)
        f.write('\n')
    print(chrom, qc['counts']['retained'], 'markers; both callers exit 0', flush=True)


if __name__ == '__main__':
    main()
