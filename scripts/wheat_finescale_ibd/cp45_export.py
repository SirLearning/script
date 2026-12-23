#!/usr/bin/env python3
"""Dry-plan and guarded 45-training-line export; one reviewed window per run.

Each window runs two serial PLINK2 commands: a direct VCF/BGZF export whose
raw product is retained, then a source BED export for independent genotype
validation.  The final output.vcf.gz is sample-reordered to
training_ids_ordered and checked genotype-by-genotype against the source BED.
"""
import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import resource
import shutil
import signal
import stat
import struct
import subprocess
import time
import zlib
from itertools import zip_longest
from ril_freeze import RUN
from preflight_cp45_extract import CP, EXPORT, KEEP, FREEZE, PLAN, OLD, REF

PREFLIGHT=RUN/'inputs/cp45_preflight_v1.json'
DRY=RUN/'inputs/cp45_execution_plan_v4.json'
PLINK='/data/home/tusr1/miniconda3/envs/popstruct/bin/plink2'
CHROMS={f'chr{n}{s}' for n in range(2,6) for s in 'ABD'}
VCF_PARAMETERS=['--allow-extra-chr','--snps-only','just-acgt','--max-alleles','2','--export','vcf','bgz','--threads','2','--memory','6000']
BED_PARAMETERS=['--allow-extra-chr','--snps-only','just-acgt','--max-alleles','2','--make-bed','--threads','2','--memory','6000']
BGZF_EOF=bytes.fromhex('1f8b08040000000000ff0600424302001b0003000000000000000000')


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda:f.read(8*1024*1024),b''): h.update(chunk)
    return h.hexdigest()


def snapshot(path):
    s=os.lstat(path)
    if not stat.S_ISREG(s.st_mode): raise ValueError('Source is not a regular file')
    return {'size':s.st_size,'mtime_ns':s.st_mtime_ns,'inode':s.st_ino,'device':s.st_dev}


def same_stat(path, expected):
    return snapshot(path)=={k:expected[k] for k in ('size','mtime_ns','inode','device')}


def validate_roster(ids, expected, protected):
    if len(ids)!=45 or len(set(ids))!=45 or ids!=expected or set(ids)&set(protected): raise ValueError('Training/protected sample mismatch')


def check_gt(value):
    """Unphased, complete diploid GT only; phase and partial missing are rejected."""
    return bool(re.fullmatch(r'(?:0/0|0/1|1/0|1/1|\./\.)',value))


class BGZFWriter:
    """Write the BGZF subset used by htslib, without a third-party dependency."""
    def __init__(self,path):
        self._handle=Path(path).open('xb')
        self._buffer=bytearray()
        self._block_size=64*1024

    def write(self,data):
        if isinstance(data,str): data=data.encode('utf8')
        self._buffer.extend(data)
        while len(self._buffer)>=self._block_size:
            chunk=bytes(self._buffer[:self._block_size]); del self._buffer[:self._block_size]
            self._write_block(chunk)

    def _write_block(self,data):
        if not data: return
        if len(data)>65536: raise ValueError('BGZF uncompressed block too large')
        compressor=zlib.compressobj(6,zlib.DEFLATED,-15)
        payload=compressor.compress(data)+compressor.flush()
        if len(payload)>65510:
            if len(data)<=1: raise RuntimeError('Cannot fit a BGZF block')
            middle=len(data)//2
            self._write_block(data[:middle]); self._write_block(data[middle:]); return
        total=18+len(payload)+8
        header=(b'\x1f\x8b\x08\x04'+b'\x00\x00\x00\x00'+b'\x00\xff'+struct.pack('<H',6)+b'BC'+struct.pack('<H',2)+struct.pack('<H',total-1))
        self._handle.write(header+payload+struct.pack('<II',zlib.crc32(data)&0xffffffff,len(data)))

    def close(self):
        if self._handle.closed: return
        try:
            if self._buffer:
                self._write_block(bytes(self._buffer)); self._buffer.clear()
            self._handle.write(BGZF_EOF)
            self._handle.flush(); os.fsync(self._handle.fileno())
        finally:
            self._handle.close()

    def __enter__(self):
        return self

    def __exit__(self,exc_type,exc,db):
        self.close()


def psam_order(psam, ids):
    with Path(psam).open(newline='') as f:
        rows=list(csv.DictReader(f,delimiter='\t'))
    wanted=set(ids)
    order=[r['#IID'] for r in rows if r['#IID'] in wanted]
    if len(order)!=len(ids) or len(set(order))!=len(ids) or set(order)!=wanted: raise ValueError('Source PSAM sample mismatch')
    return order


def vcf_sample_order(vcf):
    with gzip.open(vcf,'rt') as f:
        for line in f:
            if line.startswith('##'): continue
            if line.startswith('#CHROM'):
                return line.rstrip('\n').split('\t')[9:]
            raise ValueError('VCF data before header')
    raise ValueError('Missing VCF header')


def iter_vcf_records(vcf,expected_order):
    expected_order=list(expected_order); ncols=9+len(expected_order); nheader=0
    with gzip.open(vcf,'rt') as f:
        for line in f:
            if line.startswith('##'): continue
            if line.startswith('#CHROM'):
                nheader+=1
                if nheader!=1: raise ValueError('Repeated VCF header')
                r=line.rstrip('\n').split('\t')
                if len(r)!=ncols or r[9:]!=expected_order: raise ValueError('VCF sample order mismatch')
                continue
            if nheader!=1: raise ValueError('Missing or misplaced VCF header')
            r=line.rstrip('\n').split('\t')
            if len(r)!=ncols: raise ValueError('Invalid VCF record width')
            yield r
    if nheader!=1: raise ValueError('Empty VCF or bad header')


def iter_bim(bim):
    with Path(bim).open() as f:
        for line in f:
            r=line.split()
            if len(r)<6: raise ValueError('Malformed BIM row')
            yield r[0],r[1],int(r[3]),r[4].upper(),r[5].upper()


def read_fam_ids(fam):
    ids=[]
    with Path(fam).open() as f:
        for line in f:
            if not line.strip(): continue
            r=line.split()
            if len(r)<2 or not r[0] or not r[1]: raise ValueError('Malformed FAM row')
            ids.append(r[1])
    if len(ids)!=len(set(ids)): raise ValueError('Duplicate FAM IID')
    return ids


def iter_bed(bed,n_samples,n_variants,chunk_rows=4096):
    if n_samples<1 or n_variants<1: raise ValueError('Empty BED expectation')
    row_bytes=(n_samples+3)//4
    with Path(bed).open('rb') as f:
        if f.read(3)!=b'\x6c\x1b\x01': raise ValueError('Bad BED magic')
        remaining=n_variants
        while remaining:
            count=min(chunk_rows,remaining)
            data=f.read(count*row_bytes)
            if len(data)!=count*row_bytes: raise ValueError('Truncated BED')
            for i in range(count):
                row=data[i*row_bytes:(i+1)*row_bytes]
                yield [((row[j>>2]>>((j&3)*2))&3) for j in range(n_samples)]
            remaining-=count
        if f.read(1): raise ValueError('BED has trailing data')


def gt_to_bed(gt,a1_is_ref):
    if gt=='./.': return 1
    alleles=gt.split('/')
    if len(alleles)!=2 or any(a not in ('0','1') for a in alleles): raise ValueError('Invalid GT for BED')
    if alleles[0]!=alleles[1]: return 2
    hom_ref=alleles[0]=='0'
    if a1_is_ref: return 0 if hom_ref else 3
    return 3 if hom_ref else 0


def write_reordered_vcf(raw_vcf,final_vcf,ids,raw_order):
    raw_order=list(raw_order); index={sample:i for i,sample in enumerate(raw_order)}
    if len(raw_order)!=len(ids) or set(raw_order)!=set(ids): raise ValueError('Raw VCF sample set mismatch')
    order=[index[s] for s in ids]
    with gzip.open(raw_vcf,'rt') as source, BGZFWriter(final_vcf) as target:
        header_seen=0
        for line in source:
            if line.startswith('##'):
                target.write(line); continue
            if line.startswith('#CHROM'):
                header_seen+=1
                if header_seen!=1: raise ValueError('Repeated VCF header')
                r=line.rstrip('\n').split('\t')
                if r[9:]!=raw_order: raise ValueError('Raw VCF sample order changed')
                target.write('\t'.join(r[:9]+[r[9+i] for i in order])+'\n')
                continue
            if header_seen!=1: raise ValueError('Missing or misplaced VCF header')
            r=line.rstrip('\n').split('\t')
            if len(r)!=9+len(ids): raise ValueError('Invalid VCF record width')
            target.write('\t'.join(r[:9]+[r[9+i] for i in order])+'\n')
        if header_seen!=1: raise ValueError('Empty VCF or bad header')


def audit_vcf(vcf,pvar,psam,ids,chrom,lo,hi,expected_order=None):
    psam_order(psam,ids)
    if expected_order is None: expected_order=ids
    expected_order=list(expected_order)
    if len(expected_order)!=len(ids) or len(set(expected_order))!=len(ids) or set(expected_order)!=set(ids): raise ValueError('Expected sample order mismatch')
    exported=[]
    for r in iter_vcf_records(vcf,expected_order):
        if r[0]!=chrom or not lo<=int(r[1])<=hi: raise ValueError('Invalid VCF record')
        if len(r[3])!=1 or len(r[4])!=1 or r[3] not in 'ACGT' or r[4] not in 'ACGT' or r[3]==r[4]: raise ValueError('Invalid alleles')
        fmt=r[8].split(':')
        if 'GT' not in fmt: raise ValueError('GT missing')
        ix=fmt.index('GT')
        if any(len(x.split(':'))<=ix or not check_gt(x.split(':')[ix]) for x in r[9:]): raise ValueError('Malformed genotype')
        exported.append((r[0],int(r[1]),r[2],r[3],r[4]))
    if not exported: raise ValueError('Empty VCF')
    expected=[]
    with Path(pvar).open() as f:
        for line in f:
            if line.startswith('#'): continue
            r=line.rstrip('\n').split('\t'); pos=int(r[1]); ref,alt=r[3],r[4]
            if r[0]==chrom and lo<=pos<=hi and len(ref)==1 and len(alt)==1 and ref in 'ACGT' and alt in 'ACGT' and ref!=alt:
                expected.append((r[0],pos,r[2],ref,alt))
    if exported!=expected: raise ValueError('Export/source allele, ID, position, order, or count mismatch')
    return len(exported),expected_order


def audit_bed_vcf(bed,bim,fam,vcf,ids,expected_order,markers,fam_order_expected=None):
    fam_ids=read_fam_ids(fam)
    if len(fam_ids)!=len(ids) or set(fam_ids)!=set(ids): raise ValueError('FAM sample set mismatch')
    if fam_order_expected is not None and fam_ids!=list(fam_order_expected): raise ValueError('FAM sample order mismatch')
    vcf_order=vcf_sample_order(vcf)
    if len(vcf_order)!=len(ids) or set(vcf_order)!=set(ids): raise ValueError('VCF sample set mismatch')
    expected_order=list(expected_order)
    if vcf_order!=expected_order: raise ValueError('VCF sample order mismatch')
    columns=[vcf_order.index(sample) for sample in fam_ids]
    checked=0
    for record,bim_row,bed_codes in zip_longest(iter_vcf_records(vcf,expected_order),iter_bim(bim),iter_bed(bed,len(fam_ids),markers)):
        if record is None or bim_row is None or bed_codes is None: raise ValueError('BED/BIM/VCF count mismatch')
        chrom,marker_id,pos,a1,a2=bim_row; ref,alt=record[3],record[4]
        if record[0]!=chrom or record[2]!=marker_id or int(record[1])!=pos: raise ValueError('BIM/VCF identity mismatch')
        if a1==a2 or {a1,a2}!={ref,alt}: raise ValueError('BIM/VCF allele mismatch')
        a1_is_ref=(a1==ref and a2==alt)
        fmt=record[8].split(':')
        if 'GT' not in fmt: raise ValueError('GT missing')
        ix=fmt.index('GT')
        for sample_index,code in enumerate(bed_codes):
            fields=record[9+columns[sample_index]].split(':')
            if len(fields)<=ix: raise ValueError('Malformed genotype')
            gt=fields[ix]
            if not check_gt(gt): raise ValueError('Unexpected phase, partial missing, or malformed genotype')
            if gt_to_bed(gt,a1_is_ref)!=code: raise ValueError('BED/VCF genotype mismatch')
        checked+=1
    if checked!=markers: raise ValueError('BED/VCF marker count mismatch')
    return checked


def ensure_fresh(path):
    if path.exists() or path.is_symlink(): raise FileExistsError('Partial or complete attempt already exists')


def tree_size(root):
    total=0
    for directory,_,files in os.walk(root,followlinks=False):
        for name in files:
            p=Path(directory)/name
            if not p.is_symlink(): total+=p.stat().st_size
    return total


def storage_ok():
    return tree_size(RUN)<5*2**30 and shutil.disk_usage(RUN).free>=2**40


def run_guarded(command, log, cwd, affinity, monitor=storage_ok):
    """Reap this controller's child group on signals, errors or resource stop."""
    child=None; received=[]; watched=(signal.SIGTERM,signal.SIGINT)
    previous={s:signal.getsignal(s) for s in watched}
    def terminate_group():
        if child is not None:
            try: os.killpg(child.pid,signal.SIGTERM)
            except ProcessLookupError: pass
    def stop(signum, _frame):
        received.append(signum); terminate_group()
    for s in watched: signal.signal(s,stop)
    blocked=None
    try:
        blocked=signal.pthread_sigmask(signal.SIG_BLOCK,watched)
        def limits():
            os.setsid(); os.sched_setaffinity(0,affinity)
            resource.setrlimit(resource.RLIMIT_AS,(8*2**30,8*2**30))
            signal.pthread_sigmask(signal.SIG_SETMASK,blocked)
        child=subprocess.Popen(command,cwd=cwd,stdout=log,stderr=subprocess.STDOUT,preexec_fn=limits)
        signal.pthread_sigmask(signal.SIG_SETMASK,blocked); blocked=None
        reason=None
        while child.poll() is None:
            if received: reason='controller signal'; terminate_group(); break
            if not monitor(): reason='storage gate'; terminate_group(); break
            time.sleep(.25)
        if received: reason='controller signal'
        code=child.wait(timeout=10)
        if received: reason='controller signal'
        if reason is None and not monitor(): reason='storage gate after exit'
    finally:
        if blocked is not None: signal.pthread_sigmask(signal.SIG_SETMASK,blocked)
        if child is not None:
            terminate_group()
            try: child.wait(timeout=5)
            except subprocess.TimeoutExpired:
                try: os.killpg(child.pid,signal.SIGKILL)
                except ProcessLookupError: pass
                child.wait()
            # If the leader exited first, terminate any surviving descendants
            # in the process group created exclusively for this invocation.
            try: os.killpg(child.pid,signal.SIGKILL)
            except ProcessLookupError: pass
        for s in watched: signal.signal(s,previous[s])
    if received: reason='controller signal'
    return child.pid,code,reason


def read_verified_config():
    if Path.cwd().resolve()!=RUN.resolve(): raise ValueError('Wrong cwd')
    checks=[(CP/'training_export_v1.json',EXPORT),(CP/'training45.keep',KEEP),(CP/'freeze.json',FREEZE),(OLD/'map_window_plan_v2.json',PLAN)]
    if any(sha(p)!=h for p,h in checks): raise ValueError('Frozen input changed')
    conf=json.loads((CP/'training_export_v1.json').read_text()); panel=json.loads((CP/'freeze.json').read_text()); pre=json.loads(PREFLIGHT.read_text())
    lines=(CP/'training45.keep').read_text().splitlines()
    if not lines or lines[0]!='#IID': raise ValueError('Bad keep header')
    protected={i for c in panel['cohorts'].values() for i in c.get('protected',[])}
    validate_roster(lines[1:],conf['training_ids_ordered'],protected)
    if len(pre['source_windows'])!=12 or {w['chromosome'] for w in pre['source_windows']}!=CHROMS: raise ValueError('Incomplete preflight')
    return conf,pre,lines[1:]


def paired_command_templates(window):
    base=window['files']['.pgen']['path'][:-5]
    common=[PLINK,'--pfile',base,'--allow-extra-chr','--keep',str(CP/'training45.keep'),'--chr',window['chromosome'],'--from-bp',str(window['start_bp']),'--to-bp',str(window['end_bp']),'--snps-only','just-acgt','--max-alleles','2','--threads','2','--memory','6000']
    return [
        {'kind':'vcf_export','argv':common+['--export','vcf','bgz','--out','{attempt}/direct'],'primary_output':'{attempt}/direct.vcf.gz'},
        {'kind':'source_bed','argv':common+['--make-bed','--out','{attempt}/source_bed'],'primary_output':'{attempt}/source_bed.bed'},
    ]


def render_command(template, attempt):
    return [argument.replace('{attempt}',str(attempt)) for argument in template['argv']]


def make_plan():
    _,pre,_=read_verified_config()
    windows=[]
    for item in pre['source_windows']:
        window=dict(item); window['paired_commands']=paired_command_templates(window); windows.append(window)
    doc={'plan_version':4,'status':'dry plan; no genotype export','executor_sha256':sha(__file__),'preflight_sha256':sha(PREFLIGHT),'keep_sha256':KEEP,'export_sha256':EXPORT,'panel_freeze_sha256':FREEZE,'map_plan_sha256':PLAN,'plink':PLINK,'plink_sha256':sha(PLINK),'windows':windows,'parameters':VCF_PARAMETERS,'bed_parameters':BED_PARAMETERS,'execution_order':['vcf_export','source_bed'],'serial':True,'vcf_order':'training_ids_ordered','raw_vcf_retained':True,'outputs':{'raw_vcf':'{attempt}/direct.vcf.gz','aligned_vcf':'{attempt}/output.vcf.gz','source_bed':'{attempt}/source_bed.bed'},'paired_validation':{'same_window':True,'same_keep':str(CP/'training45.keep'),'same_filters':True,'serial':True,'commands_per_window':2},'no_maf_or_missing_filter':True,'limits':{'threads':2,'address_space_gib':8,'run_total_gib':5,'minimum_free_tib':1},'cwd':str(RUN),'source_hash_rule':'Recheck preflight stats, freshly SHA-256 PGEN and PVAR immediately before the first command, then restat before/after each serial paired command and after independent BED/VCF audit. PSAM hash checked. Both commands are bound to the same window and use the same guard and budget.'}
    with DRY.open('x') as f: json.dump(doc,f,indent=2); f.write('\n')
    print(sha(DRY),flush=True)


def run(chrom,expected_plan):
    _,_,ids=read_verified_config()
    if chrom not in CHROMS or sha(DRY)!=expected_plan: raise ValueError('Chromosome or plan mismatch')
    plan=json.loads(DRY.read_text())
    if plan.get('plan_version')!=4 or plan.get('vcf_order')!='training_ids_ordered' or not plan.get('serial') or plan.get('execution_order')!=['vcf_export','source_bed']: raise ValueError('Unsupported plan version or execution order')
    if plan['preflight_sha256']!=sha(PREFLIGHT) or sha(PLINK)!=plan['plink_sha256'] or sha(__file__)!=plan['executor_sha256']: raise ValueError('Preflight, executor or PLINK changed')
    if plan.get('keep_sha256')!=KEEP or plan.get('export_sha256')!=EXPORT or plan.get('panel_freeze_sha256')!=FREEZE or plan.get('map_plan_sha256')!=PLAN: raise ValueError('Plan frozen input hash changed')
    w=next(v for v in plan['windows'] if v['chromosome']==chrom); files=w['files']; root=RUN/'inputs/cp45_exports_v1'; root.mkdir(exist_ok=True); attempt=root/chrom; ensure_fresh(attempt); attempt.mkdir()
    try:
        commands=w.get('paired_commands')
        if not isinstance(commands,list) or [c.get('kind') for c in commands]!=['vcf_export','source_bed']: raise ValueError('Paired commands are not bound to this window')
        if commands!=paired_command_templates(w): raise ValueError('Plan paired-command binding changed')
        vcf_command=render_command(commands[0],attempt); bed_command=render_command(commands[1],attempt)
        if not storage_ok(): raise RuntimeError('Storage gate')
        if sha(REF/f'{chrom}.anchors.tsv')!=w['anchor_sha256']: raise ValueError('Anchor hash changed')
        for suffix in ('.pgen','.pvar','.psam'):
            if not same_stat(files[suffix]['path'],files[suffix]): raise ValueError('Source stat changed')
        hashes={s:sha(files[s]['path']) for s in ('.pgen','.pvar','.psam')}
        if hashes['.psam']!=files['.psam']['sha256']: raise ValueError('PSAM hash changed')
        for s in files:
            if not same_stat(files[s]['path'],files[s]): raise ValueError('Source changed while hashing')
        source_order=psam_order(files['.psam']['path'],ids)
        affinity=sorted(os.sched_getaffinity(0))[:2]
        if len(affinity)!=2: raise RuntimeError('Two CPUs unavailable')
        before=resource.getrusage(resource.RUSAGE_CHILDREN); started=time.monotonic()
        with (attempt/'stdout').open('x') as log:
            vcf_pid,vcf_code,vcf_reason=run_guarded(vcf_command,log,RUN,affinity)
        vcf_elapsed=time.monotonic()-started
        if vcf_code or vcf_reason or not storage_ok(): raise RuntimeError(f'PLINK VCF export failed or storage gate: {vcf_code}, {vcf_reason}')
        for s in files:
            if not same_stat(files[s]['path'],files[s]): raise ValueError('Source changed during VCF export')
        bed_started=time.monotonic()
        with (attempt/'bed.stdout').open('x') as log:
            bed_pid,bed_code,bed_reason=run_guarded(bed_command,log,RUN,affinity)
        bed_elapsed=time.monotonic()-bed_started; elapsed=time.monotonic()-started; after=resource.getrusage(resource.RUSAGE_CHILDREN)
        if bed_code or bed_reason or not storage_ok(): raise RuntimeError(f'PLINK BED export failed or storage gate: {bed_code}, {bed_reason}')
        for s in files:
            if not same_stat(files[s]['path'],files[s]): raise ValueError('Source changed during BED export')
        raw_vcf=attempt/'direct.vcf.gz'; final_vcf=attempt/'output.vcf.gz'; bed_prefix=attempt/'source_bed'; bed=attempt/'source_bed.bed'; bim=attempt/'source_bed.bim'; fam=attempt/'source_bed.fam'
        raw_order=vcf_sample_order(raw_vcf)
        n,raw_order=audit_vcf(raw_vcf,files['.pvar']['path'],files['.psam']['path'],ids,chrom,w['start_bp'],w['end_bp'],expected_order=raw_order)
        write_reordered_vcf(raw_vcf,final_vcf,ids,raw_order)
        n_final,final_order=audit_vcf(final_vcf,files['.pvar']['path'],files['.psam']['path'],ids,chrom,w['start_bp'],w['end_bp'],expected_order=ids)
        if n_final!=n: raise ValueError('Aligned VCF marker count changed')
        checked=audit_bed_vcf(bed,bim,fam,final_vcf,ids,final_order,n,fam_order_expected=source_order)
        if checked!=n: raise ValueError('BED/VCF marker count changed')
        for s in files:
            if not same_stat(files[s]['path'],files[s]): raise ValueError('Source changed during audit')
        if not storage_ok(): raise RuntimeError('Storage gate after audit')
        result={'status':'complete','command':vcf_command,'bed_command':bed_command,'cwd':str(RUN),'pid':vcf_pid,'bed_pid':bed_pid,'affinity':affinity,'source_sha256':hashes,'raw_vcf':str(raw_vcf),'raw_vcf_sha256':sha(raw_vcf),'raw_sample_order':raw_order,'source_bed':str(bed),'source_bim':str(bim),'source_fam':str(fam),'source_bed_sha256':{suffix:sha(bed_prefix.with_suffix(suffix)) for suffix in ('.bed','.bim','.fam')},'vcf_sha256':sha(final_vcf),'vcf_order':'training_ids_ordered','samples':45,'markers':n,'sample_order':final_order,'plan_sha256':expected_plan,'elapsed_seconds':elapsed,'vcf_elapsed_seconds':vcf_elapsed,'bed_elapsed_seconds':bed_elapsed,'child_user_cpu_seconds':after.ru_utime-before.ru_utime,'child_system_cpu_seconds':after.ru_stime-before.ru_stime,'children_cumulative_maxrss_kib_upper_bound':after.ru_maxrss}
        tmp=attempt/'complete.json.staged'
        with tmp.open('x') as f: json.dump(result,f,indent=2); f.write('\n'); f.flush(); os.fsync(f.fileno())
        os.replace(tmp,attempt/'complete.json')
        print(json.dumps(result),flush=True)
    except BaseException as e:
        with (attempt/'failed.json').open('x') as f: json.dump({'status':'failed; partial retained, never reuse','error':str(e)},f); f.write('\n')
        raise


def main():
    parser=argparse.ArgumentParser(); sub=parser.add_subparsers(dest='mode',required=True); sub.add_parser('plan'); r=sub.add_parser('run'); r.add_argument('chrom'); r.add_argument('--plan-sha256',required=True); a=parser.parse_args()
    make_plan() if a.mode=='plan' else run(a.chrom,a.plan_sha256)


if __name__=='__main__': main()
