#!/usr/bin/env python3
"""Isolated recovery of the v4 FastTree gradient; execution is opt-in."""

import hashlib
import argparse
import contextlib
import fcntl
import json
import os
import subprocess
import sys
import types
from pathlib import Path

MODULE = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome')
OLD = MODULE / '30run_v4_fasttree_p0'
RUN = MODULE / '47run_v4_fasttree_gradient'
SOURCE_HASHES = {
    OLD / 'engine/run_p0.py': '483c3f223065a4461dd80be74a96584148a97484f736f8e27d15cc2a8ef3e436',
    OLD / 'inputs/prepare.py': 'bc8131b0d77b02cf92cbf7bc420046cf8c78056ad395c6a875286f558d91cf97',
}
POOL = {'A': (327102, 5470), 'B': (362823, 5470), 'D': (235144, 5270)}


def sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def verify_fixed(tree, source, label, source_hash=None):
    marker = json.loads(Path(f'{tree}.ok').read_text())
    if (marker.get('label') != label or marker.get('exit_code') != 0
            or marker.get('output', {}).get('sha256') != sha256(tree)
            or marker.get('input', {}).get('path') != str(source)
            or marker.get('input', {}).get('sha256') != (source_hash or sha256(source))):
        raise ValueError(f'fixed-tree provenance mismatch: {label}')


def verify_sampled(stem, size, rep, sg='A', sample_names=None):
    fasta = Path(f'{stem}.fa')
    sites = Path(f'{stem}.sites.txt')
    paths = (fasta, sites, Path(f'{fasta}.meta.json'), Path(f'{stem}.sites.meta.json'))
    if not all(path.is_file() for path in paths):
        raise ValueError(f'incomplete sampled alignment: {stem}')
    fa_meta, sites_meta = (json.loads(path.read_text()) for path in paths[2:])
    for path, meta, kind in ((fasta, fa_meta, 'fasta'), (sites, sites_meta, 'sites')):
        if (meta.get('kind') != kind or meta.get('subgenome') != sg
                or meta.get('size') != size or meta.get('rep') != rep
                or meta.get('n_sites') != size or meta.get('bytes') != path.stat().st_size
                or meta.get('sha256') != sha256(path)):
            raise ValueError(f'sampled alignment metadata mismatch: {path}')
    samples = POOL[sg][1]
    sg_index = {'A': 1, 'B': 2, 'D': 3}[sg]
    if fa_meta.get('n_samples') != samples or fa_meta.get('seed') != f'20261216,{sg_index},{rep}':
        raise ValueError(f'sampled alignment provenance mismatch: {fasta}')
    with sites.open() as handle:
        ids = [line.rstrip('\n') for line in handle]
    if len(ids) != size or len(set(ids)) != size or not all(ids):
        raise ValueError(f'sampled site list invalid: {sites}')
    count = 0
    with fasta.open('rb') as handle:
        while header := handle.readline():
            sequence = handle.readline().rstrip(b'\n')
            if (not header.startswith(b'>') or len(sequence) != size
                    or (sample_names is not None and
                        (count >= len(sample_names) or header.rstrip(b'\n')[1:] != sample_names[count]))):
                raise ValueError(f'sampled FASTA shape invalid: {fasta}')
            count += 1
    if count != samples:
        raise ValueError(f'sampled FASTA sample count invalid: {fasta}')
    return set(ids)


def preflight():
    for path, expected in SOURCE_HASHES.items():
        if sha256(path) != expected:
            raise ValueError(f'source fingerprint mismatch: {path}')
    for sg in POOL:
        source = MODULE / '17run_v4_nj_4dtv_tree/work' / sg / f'{sg}.ml20k.fa'
        source_hash = sha256(source)
        for rep in (1, 2, 3):
            label = f'{sg}.fixed.r{rep}'
            tree = OLD / 'engine/trees' / f'{label}.nwk'
            verify_fixed(tree, source, label, source_hash)
    observed = {}
    for rep in (1, 2, 3):
        sizes = [verify_sampled(OLD / 'inputs' / f'A.{size}.r{rep}', size, rep)
                 for size in (20000, 50000, 100000)]
        if not sizes[0] <= sizes[1] <= sizes[2]:
            raise ValueError(f'sampled alignments are not nested: A/r{rep}')
        observed[rep] = dict(zip((20000, 50000, 100000), sizes))
    prep_path = OLD / 'inputs/prepare.py'
    source = prep_path.read_bytes()
    if hashlib.sha256(source).hexdigest() != SOURCE_HASHES[prep_path]:
        raise ValueError('preparation source changed during preflight')
    sys.dont_write_bytecode = True
    namespace = {'__name__': 'fasttree_verified_prepare', '__file__': str(prep_path)}
    exec(compile(source, str(prep_path), 'exec'), namespace)
    measured = {}
    for sg in POOL:
        inputs = namespace['load_inputs'](sg)
        measured[sg] = len(inputs['pool_ids'])
        if sg == 'A':
            for entry in namespace['make_plan'](inputs):
                for size in (20000, 50000, 100000):
                    verify_sampled(OLD / 'inputs' / f'A.{size}.r{entry["rep"]}',
                                   size, entry['rep'], 'A', inputs['sample_names'])
                    expected = set(namespace['ids_for'](inputs, entry['sizes'][size]['pool_pos']))
                    if observed[entry['rep']][size] != expected:
                        raise ValueError(f'seeded sample mismatch: A/{size}/r{entry["rep"]}')
    return {
        'fixed_trees_verified': 9,
        'sampled_A_sets_verified': 9,
        'measured_pool_sites': measured,
        'expected_pool_sites': {sg: count for sg, (count, _) in POOL.items()},
        'full_alignment_base_bytes': {
            sg: count * samples for sg, (count, samples) in POOL.items()
        },
        'execution_implemented': True,
    }


def load_pinned(path, name):
    source = path.read_bytes()
    if hashlib.sha256(source).hexdigest() != SOURCE_HASHES[path]:
        raise ValueError(f'source fingerprint mismatch: {path}')
    module = types.ModuleType(name)
    module.__file__ = str(path)
    sys.modules[name] = module
    exec(compile(source, str(path), 'exec'), module.__dict__)
    return module


def assert_run_paths():
    if RUN.is_symlink() or RUN.resolve() != RUN or not RUN.is_dir():
        raise ValueError('recovery root must be the verified real directory')
    for path in RUN.rglob('*'):
        if path.is_symlink():
            raise ValueError(f'symlink in recovery tree: {path}')


def assert_no_competing_fasttree():
    for proc in Path('/proc').iterdir():
        if not proc.name.isdigit() or int(proc.name) == os.getpid():
            continue
        try:
            argv = (proc / 'cmdline').read_bytes().split(b'\0')
        except (FileNotFoundError, ProcessLookupError):
            continue
        args = [os.fsdecode(part) for part in argv if part]
        if (args and Path(args[0]).name.lower().startswith('fasttree')) or any(
            arg in (str(OLD / 'engine/run_p0.py'), str(OLD / 'inputs/prepare.py'))
            for arg in args
        ):
            raise ValueError(f'competing FastTree process: {proc.name}')


def old_lock():
    path = OLD / 'engine/state/run.lock'
    if path.is_symlink() or not path.is_file():
        raise ValueError('old scheduler lock is missing or a symlink')
    fd = os.open(path, os.O_RDONLY | os.O_NOFOLLOW)
    try:
        if (os.fstat(fd).st_dev, os.fstat(fd).st_ino) != (path.stat().st_dev, path.stat().st_ino):
            raise ValueError('old scheduler lock changed during open')
        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BaseException:
        os.close(fd)
        raise
    return fd


def audit_tasks(driver, paths, tasks, state, verify_hashes=True):
    expected_trees = set()
    expected_tmp = set()
    for task in tasks:
        entry = driver.ensure_task_state(state, task)
        status = entry.get('status')
        tree, marker = task.output_path(paths), task.ok_path(paths)
        if status == 'pending':
            if tree.exists() or marker.exists():
                raise ValueError(f'unrecorded output requires review: {task.label}')
        elif status == 'done':
            if not tree.is_file() or not marker.is_file():
                raise ValueError(f'incomplete completed output: {task.label}')
            payload = json.loads(marker.read_text())
            if (payload.get('label') != task.label or payload.get('exit_code') != 0
                    or (verify_hashes and (payload.get('output', {}).get('sha256') != sha256(tree)
                        or payload.get('input', {}).get('sha256') != sha256(task.input_path)))):
                raise ValueError(f'completed task provenance mismatch: {task.label}')
            expected_trees.update((tree, marker))
            attempt = entry.get('last_attempt')
            if not attempt:
                raise ValueError(f'missing attempt: {task.label}')
            temporary = driver.attempt_paths(paths, task.label, attempt)['tmp_output']
            if temporary.exists():
                if verify_hashes and sha256(temporary) != sha256(tree):
                    raise ValueError(f'temporary output mismatch: {task.label}')
                expected_tmp.add(temporary)
        else:
            raise ValueError(f'manual review required for {task.label}: {status}')
    if set(paths.trees.iterdir()) != expected_trees or set(paths.tmp.iterdir()) != expected_tmp:
        raise ValueError('unexpected tree or temporary output requires review')


def write_trees_complete(driver, paths, tasks, state):
    if len(tasks) != 27 or any(state['tasks'][task.label].get('status') != 'done' for task in tasks):
        raise ValueError('cannot record completion without 27 completed gradient trees')
    audit_tasks(driver, paths, tasks, state)
    outcome = {
        'schema': 1,
        'status': 'trees_complete',
        'assessment': 'pending',
        'tree_count': 27,
        'output_sha256': {task.label: sha256(task.output_path(paths)) for task in tasks},
    }
    target = paths.state_dir / 'trees_complete.json'
    if target.exists():
        if json.loads(target.read_text()) != outcome:
            raise ValueError('existing trees_complete record differs')
    else:
        with target.open('x') as handle:
            json.dump(outcome, handle, sort_keys=True, indent=2)
            handle.write('\n')
            handle.flush()
            os.fsync(handle.fileno())


def write_prepare_record(target, results, checks, peak_rss_mb, source_hash):
    with target.open('x') as handle:
        json.dump({'results': results, 'checks': checks, 'peak_rss_mb': peak_rss_mb,
                   'source_sha256': source_hash}, handle)
        handle.flush()
        os.fsync(handle.fileno())


def execute():
    """Recover in the isolated run; partial preparation requires manual review."""
    os.nice(19)
    os.sched_setscheduler(0, os.SCHED_IDLE, os.sched_param(0))
    subprocess.run(['ionice', '-c', '3', '-p', str(os.getpid())], check=True)
    assert_run_paths()
    old_descriptor = old_lock()
    try:
        sys.dont_write_bytecode = True
        driver = load_pinned(OLD / 'engine/run_p0.py', 'fasttree_recovery_driver')
        paths = driver.Paths(RUN, MODULE / '17run_v4_nj_4dtv_tree/work')
        paths.ensure()
        descriptor = driver.acquire_lock(paths)
    except BaseException:
        os.close(old_descriptor)
        raise
    try:
        assert_run_paths()
        assert_no_competing_fasttree()
        logger = driver.RunLogger(paths)
        plan = driver.build_plan(paths)
        gradient_plan = driver.Plan((), plan.gradient_rounds)
        state = driver.load_state(paths) or driver.new_state(paths, gradient_plan)
        tasks = []
        for original in gradient_plan.tasks:
            sg, size, rep = original.sg, original.size, original.rep
            input_path = (OLD / 'inputs' if sg == 'A' else paths.inputs) / f'{sg}.{size}.r{rep}.fa'
            tasks.append(driver.Task(original.label, original.phase, original.round_id,
                                     sg, size, rep, input_path))
        audit_tasks(driver, paths, tasks, state, verify_hashes=False)
        driver.gate(paths, state, logger)
        assert_no_competing_fasttree()
        audit_tasks(driver, paths, tasks, state)
        preflight()
        inputs_dir = paths.inputs
        inputs_dir.mkdir(exist_ok=True)
        assert_run_paths()
        prep_marker = inputs_dir / 'recovery-prepared.json'
        if not prep_marker.exists():
            if any(inputs_dir.iterdir()):
                raise ValueError('partial preparation exists; manual review required')
            prep = load_pinned(OLD / 'inputs/prepare.py', 'fasttree_recovery_prepare')
            prep.RUN_DIR, prep.INPUT_DIR = RUN, inputs_dir
            original_equal = prep.require_equal
            def corrected_equal(code, scope, observed, expected, detail=''):
                if code == 'OUT_REPS' and expected == prep.REPS:
                    expected = len(prep.REPS)
                return original_equal(code, scope, observed, expected, detail)
            prep.require_equal = corrected_equal
            # Existing A alignments stay in 30run; create B/D only here.
            with (paths.logs / 'prepare.log').open('x') as log:
                with contextlib.redirect_stdout(log), contextlib.redirect_stderr(log):
                    results = {}
                    for sg in ('B', 'D'):
                        driver.gate(paths, state, logger)
                        assert_no_competing_fasttree()
                        results[sg] = prep.process_subgenome(sg, None)
                    checks = prep.CHECKS
                    peak_rss_mb = prep.peak_rss_mb()
                    if prep.FAILED or peak_rss_mb >= 4096:
                        raise ValueError('preparation validation or memory limit failed')
            write_prepare_record(prep_marker, results, checks, peak_rss_mb,
                                 SOURCE_HASHES[OLD / 'inputs/prepare.py'])
        elif json.loads(prep_marker.read_text()).get('source_sha256') != SOURCE_HASHES[OLD / 'inputs/prepare.py']:
            raise ValueError('preparation marker mismatch')
        record = json.loads(prep_marker.read_text())
        prep = load_pinned(OLD / 'inputs/prepare.py', 'fasttree_recovery_verify_prepare')
        for sg in ('B', 'D'):
            driver.gate(paths, state, logger)
            current = prep.load_inputs(sg)
            expected = record['results'][sg]
            if prep.input_manifest(current) != expected['inputs']:
                raise ValueError(f'preparation source changed: {sg}')
            plan_by_rep = {entry['rep']: entry for entry in prep.make_plan(current)}
            outputs = {(item['size'], item['rep']): item for item in expected['outputs']}
            for rep in (1, 2, 3):
                sets = []
                for size in (20000, 50000, 100000):
                    stem = inputs_dir / f'{sg}.{size}.r{rep}'
                    ids = verify_sampled(stem, size, rep, sg, current['sample_names'])
                    expected_ids = set(prep.ids_for(current, plan_by_rep[rep]['sizes'][size]['pool_pos']))
                    item = outputs[(size, rep)]
                    if (ids != expected_ids or sha256(Path(f'{stem}.fa')) != item['fasta_sha256']
                            or sha256(Path(f'{stem}.sites.txt')) != item['sites_sha256']):
                        raise ValueError(f'prepared output provenance mismatch: {stem}')
                    sets.append(ids)
                if not sets[0] <= sets[1] <= sets[2]:
                    raise ValueError(f'sampled alignments are not nested: {sg}/r{rep}')
        state['prepare']['status'] = 'done'
        driver.save_state(paths, state)
        for task in tasks:
                entry = driver.ensure_task_state(state, task)
                if entry['status'] == 'done':
                    continue
                assert_run_paths()
                assert_no_competing_fasttree()
                driver.gate(paths, state, logger)
                assert_no_competing_fasttree()
                assert_run_paths()
                driver.execute_task(paths, task, state, logger)
        write_trees_complete(driver, paths, tasks, state)
    finally:
        driver.release_lock(descriptor)
        os.close(old_descriptor)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--execute', action='store_true')
    args = parser.parse_args()
    if args.execute:
        execute()
    else:
        print('Recovery execution requires --execute; no files read or jobs started.')
