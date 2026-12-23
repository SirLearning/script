#!/usr/bin/env python3
"""Prepare an isolated all-retained-site FastTree benchmark.

Preparation may overlap the gradient run. Inference waits until that run has
finished successfully, because its scheduler rejects competing FastTree jobs.
"""

import hashlib
import fcntl
import json
import os
import resource
import shutil
import subprocess
import sys
import time
import types
from pathlib import Path

MODULE = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome')
OLD = MODULE / '30run_v4_fasttree_p0'
RUN = MODULE / '48run_v4_fasttree_full'
GRADIENT = MODULE / '47run_v4_fasttree_gradient'
GRADIENT_UNIT = 'v4-fasttree-gradient-47-20261219.service'
PINNED = {
    OLD / 'engine/run_p0.py': '483c3f223065a4461dd80be74a96584148a97484f736f8e27d15cc2a8ef3e436',
    OLD / 'inputs/prepare.py': 'bc8131b0d77b02cf92cbf7bc420046cf8c78056ad395c6a875286f558d91cf97',
}
SGS = ('A', 'B', 'D')


def artifact(stem, extension):
    return stem.with_name(stem.name + extension)


def digest(path):
    value = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            value.update(chunk)
    return value.hexdigest()


def prepare_alignment(prep, inputs, target, np, chunk_size=2048):
    """Decode the validated pool to a disk-backed matrix, then publish FASTA.

    All paths must be absent. A crash leaves evidence and blocks an automatic
    retry. The existing preparation module supplies the validated PLINK mapping
    and per-column checks; index arrays remain int64.
    """
    target = Path(target)
    fasta = artifact(target, '.fa')
    temp = artifact(target, '.fa.tmp')
    matrix_path = artifact(target, '.matrix')
    sites = artifact(target, '.sites.txt')
    marker = artifact(target, '.prepared.json')
    if any(path.exists() for path in (fasta, temp, matrix_path, sites, marker)):
        raise ValueError(f'existing or partial output for {target}')
    rows = np.asarray(inputs['pool_rows'], dtype=np.int64)
    if not len(rows) or not np.all(np.diff(rows) > 0):
        raise ValueError('pool rows must be nonempty and strictly ordered')
    n_samples = int(inputs['n_samples'])
    n_sites = int(rows.size)
    if chunk_size <= 0 or n_samples <= 0:
        raise ValueError('invalid chunk or sample count')
    if shutil.disk_usage(target.parent).free < 200 * 1024**3 + 2 * n_samples * n_sites:
        raise ValueError('insufficient disk headroom for matrix and FASTA')
    if len(inputs['sample_names']) != n_samples or len(inputs['pool_ids']) != n_sites:
        raise ValueError('sample or site count mismatch')
    source = prep.input_manifest(inputs)
    with matrix_path.open('xb') as handle:
        os.ftruncate(handle.fileno(), n_samples * n_sites)
        handle.flush()
        os.fsync(handle.fileno())
    matrix = np.memmap(matrix_path, dtype=np.uint8, mode='r+', shape=(n_samples, n_sites))
    bed = prep.open_bed(inputs)
    try:
        for start in range(0, n_sites, chunk_size):
            stop = min(start + chunk_size, n_sites)
            seq, counts = prep.decode_rows(bed, inputs, rows[start:stop])
            prep.verify_columns(f'{inputs["sg"]}/{start}:{stop}', counts,
                                inputs['pool_fcalled'][start:stop],
                                inputs['pool_fvar'][start:stop], n_samples)
            matrix[:, start:stop] = seq
        matrix.flush()
        with sites.open('x', encoding='ascii') as handle:
            handle.write('\n'.join(inputs['pool_ids']) + '\n')
            handle.flush()
            os.fsync(handle.fileno())
        with temp.open('xb') as handle:
            for index, name in enumerate(inputs['sample_names']):
                handle.write(b'>' + name + b'\n')
                for start in range(0, n_sites, chunk_size):
                    handle.write(matrix[index, start:start + chunk_size].tobytes())
                handle.write(b'\n')
            handle.flush()
            os.fsync(handle.fileno())
    finally:
        del bed, matrix
    fasta_sha, _, widths = prep.scan_fasta(temp, inputs['sample_names'], n_sites)
    if widths != {n_sites}:
        raise ValueError('FASTA width mismatch')
    for key, path in source['paths'].items():
        if digest(Path(path)) != source['sha256'][key]:
            raise ValueError(f'input changed while preparing: {path}')
    os.link(temp, fasta)
    record = {'schema': 1, 'subgenome': inputs['sg'], 'inputs': source,
              'samples': n_samples, 'sites': n_sites, 'fasta_sha256': fasta_sha,
              'sites_sha256': digest(sites), 'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    with marker.open('x') as handle:
        json.dump(record, handle, sort_keys=True, indent=2)
        handle.write('\n')
        handle.flush()
        os.fsync(handle.fileno())
    return record


def load_pinned(path, name):
    source = path.read_bytes()
    if hashlib.sha256(source).hexdigest() != PINNED[path]:
        raise ValueError(f'original source fingerprint mismatch: {path}')
    module = types.ModuleType(name)
    module.__file__ = str(path)
    sys.modules[name] = module
    exec(compile(source, str(path), 'exec'), module.__dict__)
    return module


def check_run():
    if RUN.is_symlink() or RUN.resolve() != RUN or not RUN.is_dir():
        raise ValueError('full-site root is not the verified real directory')
    links = {}
    for path in RUN.rglob('*'):
        if path.is_symlink():
            raise ValueError('symlink in full-site run')
        info = path.stat()
        if info.st_uid != os.getuid():
            raise ValueError(f'foreign-owned run path: {path}')
        if path.is_file():
            key = (info.st_dev, info.st_ino)
            count, total = links.get(key, (0, info.st_nlink))
            links[key] = count + 1, total
    if any(count != total for count, total in links.values()):
        raise ValueError('hard link from run to an external path')


def assert_no_fasttree():
    for proc in Path('/proc').iterdir():
        if not proc.name.isdigit():
            continue
        try:
            args = (proc / 'cmdline').read_bytes().split(b'\0')
        except (FileNotFoundError, ProcessLookupError):
            continue
        if args and Path(os.fsdecode(args[0])).name.lower().startswith('fasttree'):
            raise ValueError(f'competing FastTree process: {proc.name}')


def lock_original_scheduler():
    path = OLD / 'engine/state/run.lock'
    if path.is_symlink() or not path.is_file():
        raise ValueError('original scheduler lock is missing or a symlink')
    fd = os.open(path, os.O_RDONLY | os.O_NOFOLLOW)
    try:
        if (os.fstat(fd).st_dev, os.fstat(fd).st_ino) != (path.stat().st_dev, path.stat().st_ino):
            raise ValueError('original scheduler lock changed during open')
        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BaseException:
        os.close(fd)
        raise
    return fd


def gradient_complete():
    result = subprocess.run(['systemctl', '--user', 'show', GRADIENT_UNIT,
                             '-p', 'LoadState', '-p', 'ActiveState', '-p', 'Result'],
                            check=True, capture_output=True, text=True)
    properties = dict(line.split('=', 1) for line in result.stdout.splitlines())
    if properties.get('ActiveState') in ('active', 'activating', 'deactivating'):
        return False
    if properties.get('ActiveState') != 'inactive' or properties.get('Result') != 'success':
        raise ValueError(f'gradient service did not complete successfully: {properties}')
    # systemd reports a collected, absent unit as inactive/success; the durable
    # completion record and every tree hash are mandatory in either case.
    record = json.loads((GRADIENT / 'engine/state/trees_complete.json').read_text())
    expected = {f'{sg}.{size}.r{rep}' for size in (20000, 50000, 100000)
                for rep in (1, 2, 3) for sg in SGS}
    hashes = record.get('output_sha256', {})
    if (record.get('status') != 'trees_complete' or record.get('tree_count') != 27
            or set(hashes) != expected):
        raise ValueError('gradient completion record is incomplete')
    for label, expected_hash in hashes.items():
        if digest(GRADIENT / 'engine/trees' / f'{label}.nwk') != expected_hash:
            raise ValueError(f'gradient completion tree changed: {label}')
    return True


def verify_prepared(prep, inputs, target):
    marker = artifact(target, '.prepared.json')
    record = json.loads(marker.read_text())
    fasta, sites = artifact(target, '.fa'), artifact(target, '.sites.txt')
    if (record['inputs'] != prep.input_manifest(inputs) or record['subgenome'] != inputs['sg']
            or record['sites'] != len(inputs['pool_ids']) or record['samples'] != inputs['n_samples']
            or record['fasta_sha256'] != digest(fasta) or record['sites_sha256'] != digest(sites)):
        raise ValueError(f'prepared provenance mismatch: {target}')
    with sites.open(encoding='ascii') as handle:
        if [line.rstrip('\n') for line in handle] != inputs['pool_ids']:
            raise ValueError(f'prepared sites mismatch: {target}')
    actual, _, widths = prep.scan_fasta(fasta, inputs['sample_names'], record['sites'])
    if actual != record['fasta_sha256'] or widths != {record['sites']}:
        raise ValueError(f'prepared FASTA mismatch: {target}')


def verify_subset(full_stem, sample_stem, np):
    with artifact(full_stem, '.sites.txt').open(encoding='ascii') as handle:
        full_sites = [line.rstrip('\n') for line in handle]
    with artifact(sample_stem, '.sites.txt').open(encoding='ascii') as handle:
        sample_sites = [line.rstrip('\n') for line in handle]
    positions = {site: index for index, site in enumerate(full_sites)}
    if len(positions) != len(full_sites) or len(set(sample_sites)) != len(sample_sites):
        raise ValueError('duplicate site in subset comparison')
    try:
        index = np.asarray([positions[site] for site in sample_sites], dtype=np.int64)
    except KeyError as exc:
        raise ValueError('sampled site absent from full pool') from exc
    full_fa, sample_fa = artifact(full_stem, '.fa'), artifact(sample_stem, '.fa')
    count = 0
    with full_fa.open('rb') as whole, sample_fa.open('rb') as subset:
        while header := whole.readline():
            sequence = whole.readline().rstrip(b'\n')
            other_header = subset.readline()
            other_sequence = subset.readline().rstrip(b'\n')
            if (header != other_header or len(sequence) != len(full_sites)
                    or len(other_sequence) != len(sample_sites)
                    or np.frombuffer(sequence, dtype=np.uint8)[index].tobytes() != other_sequence):
                raise ValueError(f'full versus sampled genotype mismatch at record {count}')
            count += 1
        if subset.read(1):
            raise ValueError('sampled FASTA has extra records')
    if not count:
        raise ValueError('empty subset comparison')
    return {'samples': count, 'sample_sites': len(sample_sites),
            'full_sha256': digest(full_fa), 'sample_sha256': digest(sample_fa)}


def execute():
    os.nice(19)
    os.sched_setscheduler(0, os.SCHED_IDLE, os.sched_param(0))
    subprocess.run(['ionice', '-c', '3', '-p', str(os.getpid())], check=True)
    sys.dont_write_bytecode = True
    check_run()
    driver = load_pinned(OLD / 'engine/run_p0.py', 'full_site_driver')
    prep = load_pinned(OLD / 'inputs/prepare.py', 'full_site_prepare')
    np = prep.np
    paths = driver.Paths(RUN, MODULE / '17run_v4_nj_4dtv_tree/work')
    paths.ensure()
    paths.inputs.mkdir(exist_ok=True)
    check_run()
    descriptor = driver.acquire_lock(paths)
    original_descriptor = None
    try:
        driver.install_signal_handlers()
        logger = driver.RunLogger(paths)
        tasks = tuple(driver.Task(f'{sg}.full.r1', 'gradient', f'full.{sg}', sg, 'full', 1,
                                  paths.inputs / f'{sg}.full.fa') for sg in SGS)
        plan = driver.Plan((), tuple(driver.Round(f'full.{task.sg}', 'gradient', (task,)) for task in tasks))
        state = driver.load_state(paths) or driver.new_state(paths, plan)
        known_trees, known_tmp = set(), set()
        for task in tasks:
            entry = driver.ensure_task_state(state, task)
            status = entry.get('status')
            if status not in ('pending', 'done'):
                raise ValueError(f'interrupted task requires review: {task.label}')
            if status == 'pending' and (task.output_path(paths).exists() or task.ok_path(paths).exists()):
                raise ValueError(f'partial tree requires review: {task.label}')
            if status == 'done':
                marker = json.loads(task.ok_path(paths).read_text())
                if marker.get('label') != task.label or marker.get('exit_code') != 0:
                    raise ValueError(f'completed tree changed: {task.label}')
                known_trees.update((task.output_path(paths), task.ok_path(paths)))
                if not entry.get('last_attempt'):
                    raise ValueError(f'missing attempt: {task.label}')
                temporary = driver.attempt_paths(paths, task.label, entry['last_attempt'])['tmp_output']
                if temporary.exists():
                    known_tmp.add(temporary)
        if set(paths.trees.iterdir()) != known_trees or set(paths.tmp.iterdir()) != known_tmp:
            raise ValueError('unexpected tree or temporary file requires review')
        driver.gate(paths, state, logger)
        for task in tasks:
            entry = state['tasks'][task.label]
            if entry['status'] == 'done':
                marker = json.loads(task.ok_path(paths).read_text())
                temporary = driver.attempt_paths(paths, task.label, entry['last_attempt'])['tmp_output']
                if (marker.get('output', {}).get('sha256') != digest(task.output_path(paths))
                        or marker.get('input', {}).get('sha256') != digest(task.input_path)
                        or (temporary.exists() and digest(temporary) != digest(task.output_path(paths)))):
                    raise ValueError(f'completed tree changed: {task.label}')
        for sg in SGS:
            driver.gate(paths, state, logger)
            check_run()
            inputs = prep.load_inputs(sg)
            target = paths.inputs / f'{sg}.full'
            if artifact(target, '.prepared.json').exists():
                verify_prepared(prep, inputs, target)
            else:
                prepare_alignment(prep, inputs, target, np)
            for source, expected_hash in PINNED.items():
                if digest(source) != expected_hash:
                    raise ValueError(f'original source changed: {source}')
        driver.gate(paths, state, logger)
        subset = verify_subset(paths.inputs / 'A.full', OLD / 'inputs/A.20000.r1', np)
        subset_record = paths.inputs / 'A.subset_check.json'
        if subset_record.exists():
            if json.loads(subset_record.read_text()) != subset:
                raise ValueError('prior subset comparison changed')
        else:
            with subset_record.open('x') as handle:
                json.dump(subset, handle, sort_keys=True)
                handle.flush()
                os.fsync(handle.fileno())
        state['prepare']['status'] = 'done'
        driver.save_state(paths, state)
        logger.emit('full_inputs_ready', message='waiting for successful gradient completion')
        while not gradient_complete():
            if driver.STOP_REQUESTED:
                raise driver.StopRequested('stopped while waiting for gradient completion')
            time.sleep(60)
        original_descriptor = lock_original_scheduler()
        for task in tasks:
            if state['tasks'][task.label]['status'] == 'done':
                continue
            driver.gate(paths, state, logger)
            if not gradient_complete():
                raise ValueError('gradient service became active again')
            check_run()
            assert_no_fasttree()
            timing = paths.logs / f'{task.label}.time.txt'
            if timing.exists():
                raise ValueError(f'existing timing file requires review: {timing}')
            driver.execute_task(paths, task, state, logger,
                                fasttree_argv=('/usr/bin/time', '-v', '-o', str(timing),
                                               str(driver.FASTTREE)))
        outcome = {'status': 'trees_complete', 'assessment': 'pending',
                   'output_sha256': {task.label: digest(task.output_path(paths)) for task in tasks}}
        completion = paths.state_dir / 'full_trees_complete.json'
        if completion.exists():
            if json.loads(completion.read_text()) != outcome:
                raise ValueError('full-site completion record changed')
        else:
            with completion.open('x') as handle:
                json.dump(outcome, handle, sort_keys=True, indent=2)
                handle.write('\n')
                handle.flush()
                os.fsync(handle.fileno())
    finally:
        if original_descriptor is not None:
            os.close(original_descriptor)
        driver.release_lock(descriptor)


if __name__ == '__main__':
    if sys.argv[1:] == ['--execute']:
        execute()
    else:
        print('Full-site benchmark requires --execute; no files read or jobs started.')
