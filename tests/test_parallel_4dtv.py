import copy
import fcntl
import importlib.util
import json
import os
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest


ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    'parallel_4dtv_for_test', ROOT / 'scripts/parallel_4dtv.py'
)
parallel = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = parallel
SPEC.loader.exec_module(parallel)


def _file_snapshot(root):
    return {
        str(path.relative_to(root)): (path.read_bytes(), path.stat().st_mtime_ns)
        for path in root.rglob('*')
        if path.is_file()
    }


def _full_geometry(driver, tmp_path):
    run = tmp_path / 'run'
    paths = driver.Paths(run, tmp_path / 'fixed')
    paths.ensure()
    tasks = tuple(
        driver.Task(
            f'{sg}.full.r1', 'gradient', f'full.{sg}', sg, 'full', 1,
            paths.inputs / f'{sg}.full.fa',
        )
        for sg in ('A', 'B', 'D')
    )
    rounds = tuple(
        driver.Round(f'full.{sg}', 'gradient', (task,))
        for sg, task in zip(('A', 'B', 'D'), tasks)
    )
    return paths, tasks, driver.Plan((), rounds)


def _mark_task_done(driver, paths, task, state, attempt=1):
    task.input_path.parent.mkdir(parents=True, exist_ok=True)
    task.input_path.write_text(f'>{task.label}\nAC\n')
    tree = task.output_path(paths)
    tree.write_text(f'({task.label}:1);\n')
    task.ok_path(paths).write_text(json.dumps({
        'label': task.label,
        'exit_code': 0,
        'input': {
            'path': str(task.input_path),
            'sha256': driver.sha256_file(task.input_path),
        },
        'output': {
            'path': str(tree),
            'sha256': driver.sha256_file(tree),
        },
    }))
    state['tasks'][task.label].update({
        'status': 'done',
        'last_attempt': attempt,
        'output_sha256': driver.sha256_file(tree),
    })


def test_stage_geometry_preserves_old_input_mapping_and_locks():
    gradient = parallel.build_stage('gradient')
    assert {task.label for task in gradient.tasks} == parallel.expected_labels('gradient')
    assert len(gradient.tasks) == 27
    for task in gradient.tasks:
        expected = (
            parallel.OLD_RUN / 'inputs' / f'{task.label}.fa'
            if task.sg == 'A'
            else gradient.paths.inputs / f'{task.label}.fa'
        )
        assert task.input_path == expected
    assert parallel._stage_lock_specs(gradient) == (
        (parallel.OLD_RUN / 'engine/state/run.lock', 'shared'),
        (parallel.GRADIENT_RUN / 'engine/state/run.lock', 'exclusive'),
    )

    full = parallel.build_stage('full')
    assert {task.label for task in full.tasks} == parallel.expected_labels('full')
    assert len(full.tasks) == 3
    assert all(task.input_path == full.paths.inputs / f'{task.sg}.full.fa'
               for task in full.tasks)
    assert parallel._stage_lock_specs(full) == (
        (parallel.OLD_RUN / 'engine/state/run.lock', 'shared'),
        (parallel.FULL_RUN / 'engine/state/run.lock', 'exclusive'),
    )
    assert parallel.MAX_WORKERS_BY_STAGE == {'gradient': 4, 'full': 3}
    assert parallel.THREADS_PER_TREE == 4
    assert parallel.GLOBAL_RESERVED_THREADS == 28


def test_dry_run_reports_without_creating_or_writing_files(
        tmp_path, monkeypatch, capsys):
    driver = parallel.RESUME.load_pinned(
        parallel.OLD_RUN / 'engine/run_p0.py', '_dry_run_test_driver'
    )
    run = tmp_path / 'run'
    paths = driver.Paths(run, tmp_path / 'fixed')
    paths.ensure()
    plan = driver.Plan((), driver.build_plan(paths).gradient_rounds)
    state = driver.new_state(paths, plan)
    state['prepare']['status'] = 'done'
    driver.save_state(paths, state)
    stage = parallel.Stage(
        name='gradient', root=run, unit='test.service',
        driver=driver, paths=paths, tasks=tuple(plan.tasks),
        helper=parallel.RESUME, timing=False,
    )
    before = _file_snapshot(run)
    lock_name = parallel._aggregate_lock_path(stage)
    monkeypatch.setattr(parallel, 'build_stage', lambda name: stage)
    monkeypatch.setattr(
        parallel, '_service_probe',
        lambda _stage: parallel.ServiceProbe(
            unit='test.service', load_state='loaded', active_state='inactive',
            sub_state='dead', result='success', invocation_id=None, main_pid=None,
            error=None, self_invocation=False,
        ),
    )
    monkeypatch.setattr(parallel, '_same_stage_processes', lambda _stage: [])
    assert parallel._dry_run('gradient') == 0
    output = capsys.readouterr().out
    assert 'stage=gradient' in output
    assert 'read_only=true' in output
    assert 'pending=A.20000.r1,' in output
    assert 'completion=absent' in output
    assert 'state_issues=none' in output
    assert f'controller_script_sha256={parallel.SCRIPT_SHA256}' in output
    assert 'max_workers=gradient=4,full=3' in output
    assert 'global_reserved_threads=28' in output
    assert 'admission=idle>=0.25' in output
    assert 'lock_plan=shared:' in output
    assert 'locks=not_probed_during_dry_run' in output
    assert _file_snapshot(run) == before
    assert not lock_name.exists()


def test_full_run_path_validation_checks_external_links(tmp_path):
    run = tmp_path / 'valid'
    run.mkdir()
    (run / 'tree.nwk').write_text('(A:1);\n')
    parallel._validate_full_run_paths(SimpleNamespace(root=run))

    linked = tmp_path / 'linked'
    linked.mkdir()
    (linked / 'tree.nwk').write_text('(B:1);\n')
    external = tmp_path / 'external.nwk'
    os.link(linked / 'tree.nwk', external)
    with pytest.raises(parallel.PreconditionError, match='hard link'):
        parallel._validate_full_run_paths(SimpleNamespace(root=linked))

    symlinked = tmp_path / 'symlinked'
    symlinked.mkdir()
    (symlinked / 'tree.nwk').symlink_to(tmp_path / 'missing.nwk')
    with pytest.raises(parallel.PreconditionError, match='symlink'):
        parallel._validate_full_run_paths(SimpleNamespace(root=symlinked))


def test_real_full_preflight_with_shared_old_lock_never_reenters_flock(
        tmp_path, monkeypatch):
    # The live 30run lock is held exclusively by the active old service.  Use
    # the controller's real shared-old + exclusive-stage acquisition on isolated
    # inodes, point the loaded full helper at the held shared inode, then fail
    # on any re-entry instead of touching the live lock.
    old_root = tmp_path / 'old'
    old_lock = old_root / 'engine/state/run.lock'
    old_lock.parent.mkdir(parents=True)
    old_lock.write_bytes(b'held-shared-for-preflight')
    stage_lock = tmp_path / 'stage/engine/state/run.lock'
    stage_lock.parent.mkdir(parents=True)
    stage_lock.write_bytes(b'held-exclusive-for-preflight')
    flock_calls = []
    real_flock = parallel.fcntl.flock

    def guarded_flock(fd, operation, *args, **kwargs):
        flock_calls.append(operation)
        if operation & fcntl.LOCK_EX:
            raise AssertionError('full preflight attempted an exclusive flock')
        return real_flock(fd, operation, *args, **kwargs)

    def forbidden(*args, **kwargs):
        raise AssertionError('full preflight re-entered an old lock probe')

    stage = parallel.build_stage('full')
    monkeypatch.setattr(
        parallel, '_stage_lock_specs',
        lambda _stage: ((old_lock, 'shared'), (stage_lock, 'exclusive')),
    )
    monkeypatch.setattr(parallel.FULL, 'OLD', old_root)
    monkeypatch.setattr(parallel.FULL, 'check_run', forbidden)
    monkeypatch.setattr(parallel.FULL, 'lock_original_scheduler', forbidden)
    descriptors = parallel._acquire_stage_locks(stage)
    monkeypatch.setattr(parallel.fcntl, 'flock', guarded_flock)
    monkeypatch.setattr(parallel, '_acquire_existing_lock', forbidden)
    monkeypatch.setattr(parallel, '_acquire_stage_locks', forbidden)
    monkeypatch.setattr(parallel, '_aggregate_lock', forbidden)
    monkeypatch.setattr(parallel, '_record_controller_run', forbidden)
    try:
        monkeypatch.setattr(stage.driver, 'save_state', forbidden)
        parallel._preflight_full_inputs(stage)
    finally:
        for descriptor in reversed(descriptors):
            os.close(descriptor)
    assert flock_calls == []


def test_verify_inputs_is_read_only_and_checks_completed_trees(
        tmp_path, monkeypatch, capsys):
    driver = parallel.RESUME.load_pinned(
        parallel.OLD_RUN / 'engine/run_p0.py', '_verify_inputs_test_driver'
    )
    paths, tasks, plan = _full_geometry(driver, tmp_path)
    state = driver.new_state(paths, plan)
    state['prepare']['status'] = 'done'
    _mark_task_done(driver, paths, tasks[0], state)
    state['tasks'][tasks[1].label]['status'] = 'running'
    driver.save_state(paths, state)
    stage = parallel.Stage(
        name='full', root=paths.run_dir, unit='test.service',
        driver=driver, paths=paths, tasks=tasks, helper=parallel.FULL, timing=False,
    )
    before = _file_snapshot(paths.run_dir)
    preflight_calls = []

    def forbidden(*args, **kwargs):
        raise AssertionError('verify-inputs must not lock, signal, or start work')

    monkeypatch.setattr(parallel, 'build_stage', lambda _name: stage)
    monkeypatch.setattr(parallel, '_check_sources', lambda _stage: None)
    monkeypatch.setattr(parallel, '_preflight_inputs',
                        lambda selected: preflight_calls.append(selected))
    monkeypatch.setattr(parallel, '_acquire_existing_lock', forbidden)
    monkeypatch.setattr(parallel, '_acquire_stage_locks', forbidden)
    monkeypatch.setattr(parallel, '_aggregate_lock', forbidden)
    monkeypatch.setattr(parallel, '_record_controller_run', forbidden)
    monkeypatch.setattr(parallel, '_service_probe', forbidden)
    monkeypatch.setattr(parallel, '_same_stage_processes', forbidden)
    monkeypatch.setattr(parallel, '_spawn_worker', forbidden)
    monkeypatch.setattr(parallel, '_install_signal_handlers', forbidden)
    monkeypatch.setattr(parallel, '_lower_priority', forbidden)
    monkeypatch.setattr(parallel, 'execute', forbidden)
    monkeypatch.setattr(parallel, '_dry_run', forbidden)
    monkeypatch.setattr(driver, 'save_state', forbidden)

    assert parallel.main(['--stage', 'full', '--verify-inputs']) == 0
    output = capsys.readouterr().out
    assert 'mode=verify-inputs' in output
    assert 'read_only=true' in output
    assert 'state_tasks=done=1,pending=1,running=1' in output
    assert 'completed_trees_verified=1' in output
    assert 'inputs_ok=true' in output
    assert 'verify_inputs=ok' in output
    assert preflight_calls == [stage]
    assert _file_snapshot(paths.run_dir) == before
    assert not parallel._aggregate_lock_path(stage).exists()

    tasks[0].output_path(paths).write_text('(changed:1);\n')
    assert parallel.main(['--stage', 'full', '--verify-inputs']) == (
        parallel.EXIT_PRECONDITION
    )
    assert 'completed hash mismatch' in capsys.readouterr().err
    assert preflight_calls == [stage]


def test_existing_stage_lock_is_not_created_and_is_exclusive(tmp_path):
    lock = tmp_path / 'engine/state/run.lock'
    lock.parent.mkdir(parents=True)
    with pytest.raises(parallel.PreconditionError):
        parallel._acquire_existing_lock(lock)
    assert not lock.exists()

    lock.write_bytes(b'unchanged')
    descriptor = parallel._acquire_existing_lock(lock)
    try:
        with pytest.raises(parallel.LockBusy):
            parallel._acquire_existing_lock(lock)
        assert lock.read_bytes() == b'unchanged'
    finally:
        os.close(descriptor)


def test_shared_stage_lock_blocks_old_exclusive_driver_and_allows_peer(
        tmp_path):
    lock = tmp_path / 'engine/state/run.lock'
    lock.parent.mkdir(parents=True)
    lock.write_bytes(b'unchanged')
    shared_one = parallel._acquire_existing_lock(lock, 'shared')
    shared_two = parallel._acquire_existing_lock(lock, 'shared')
    try:
        with pytest.raises(parallel.LockBusy):
            parallel._acquire_existing_lock(lock, 'exclusive')
        assert lock.read_bytes() == b'unchanged'
    finally:
        os.close(shared_one)
        os.close(shared_two)

    old_driver = parallel._acquire_existing_lock(lock, 'exclusive')
    try:
        with pytest.raises(parallel.LockBusy):
            parallel._acquire_existing_lock(lock, 'shared')
        assert lock.read_bytes() == b'unchanged'
    finally:
        os.close(old_driver)


def test_same_named_unit_invocation_is_recognized_as_self(monkeypatch):
    invocation = 'parallel-self-invocation'
    monkeypatch.setenv('INVOCATION_ID', invocation)
    stage = SimpleNamespace(name='gradient', unit=parallel.UNITS['gradient'])
    monkeypatch.setattr(parallel, '_same_stage_processes', lambda _stage: [])

    class Result:
        returncode = 0
        stderr = ''

    Result.stdout = '\n'.join((
        'LoadState=loaded',
        'ActiveState=active',
        'SubState=running',
        'Result=success',
        f'InvocationID={invocation}',
        'MainPID=12345',
    ))
    monkeypatch.setattr(parallel.subprocess, 'run', lambda *a, **k: Result())
    probe = parallel._service_probe(stage)
    assert probe.self_invocation is True
    assert probe.running is False
    parallel._verify_stage_idle(stage)

    Result.stdout = '\n'.join((
        'LoadState=loaded',
        'ActiveState=active',
        'SubState=running',
        'Result=success',
        'InvocationID=another-invocation',
        'MainPID=12345',
    ))
    probe = parallel._service_probe(stage)
    assert probe.self_invocation is False
    assert probe.running is True
    with pytest.raises(parallel.PreconditionError, match='still running'):
        parallel._verify_stage_idle(stage)


def _admission_sample(**overrides):
    sample = {
        'cpu_slots': 192,
        'load_per_cpu': 0.2,
        'cpu_idle_fraction': 0.25,
        'load_ok': True,
        'cpu_ok': True,
        'iq_count': 3,
        'iq_threads_total': 72,
        'iq_threads_unknown': False,
        'iq_ok': True,
        'mem_available_bytes': 600 * 1024**3,
        'disk_free_bytes': 200 * 1024**3,
        'mem_ok': True,
        'disk_ok': True,
        'safe': True,
    }
    sample.update(overrides)
    return sample


def test_global_admission_reserves_full_28_thread_budget():
    sample = _admission_sample()
    driver = SimpleNamespace(
        sample_resources=lambda _paths, _seconds: copy.deepcopy(sample)
    )
    sampler = parallel._make_global_admission_sampler(driver)
    result = sampler(object())
    assert result['admission_reserved_threads'] == 28
    assert result['admission_reserved_load_per_cpu'] == pytest.approx(28 / 192)
    assert result['projected_load_per_cpu'] == pytest.approx(0.2 + 28 / 192)
    assert result['load_ok'] is True
    assert result['safe'] is True

    unsafe_cases = {
        'cpu_idle_fraction': 0.249,
        'load_per_cpu': 0.61,
        'mem_available_bytes': 600 * 1024**3 - 1,
        'disk_free_bytes': 200 * 1024**3 - 1,
        'iq_count': 4,
        'iq_threads_total': 73,
        'iq_threads_unknown': True,
    }
    for field, value in unsafe_cases.items():
        candidate = _admission_sample(**{field: value})
        fake = SimpleNamespace(
            sample_resources=lambda _paths, _seconds, candidate=candidate:
            copy.deepcopy(candidate)
        )
        result = parallel._make_global_admission_sampler(fake)(object())
        assert result['safe'] is False, field

    zero_cpu = _admission_sample(cpu_slots=0)
    fake = SimpleNamespace(
        sample_resources=lambda _paths, _seconds: copy.deepcopy(zero_cpu)
    )
    result = parallel._make_global_admission_sampler(fake)(object())
    assert result['projected_load_per_cpu'] is None
    assert result['load_ok'] is False
    assert result['safe'] is False


def test_controller_save_record_contains_script_digest_and_config(tmp_path):
    driver = parallel.RESUME.load_pinned(
        parallel.OLD_RUN / 'engine/run_p0.py', '_config_record_test_driver'
    )
    paths, tasks, plan = _full_geometry(driver, tmp_path)
    state = driver.new_state(paths, plan)
    state['prepare']['status'] = 'done'
    state['parallel_controller'] = {
        'schema': 1,
        'history': [{'controller_script': {'sha256': 'prior-run'}}],
    }
    driver.save_state(paths, state)
    stage = parallel.Stage(
        name='full', root=paths.run_dir, unit='test.service',
        driver=driver, paths=paths, tasks=tasks, helper=parallel.FULL, timing=False,
    )

    parallel._record_controller_run(stage)
    parallel._record_controller_run(stage)
    saved = driver.load_state(paths)
    history = saved['parallel_controller']['history']
    assert len(history) == 3
    assert history[0]['controller_script']['sha256'] == 'prior-run'
    record = history[-1]
    assert record == saved['parallel_controller']['last']
    assert record['controller_script'] == {
        'path': str(parallel.SCRIPT_PATH),
        'sha256': parallel._digest(parallel.SCRIPT_PATH),
    }
    assert record['threads_per_tree'] == 4
    assert record['max_workers_by_stage'] == {'gradient': 4, 'full': 3}
    assert record['stage_max_workers'] == 3
    assert record['global_reserved_threads'] == 28
    assert record['locks'] == [
        {'path': str(path), 'mode': mode}
        for path, mode in parallel._stage_lock_specs(stage)
    ]
    assert record['admission']['reserved_threads'] == 28
    assert record['admission']['min_idle_fraction'] == 0.25
    assert record['admission']['max_projected_load_per_cpu'] == 0.75
    assert record['admission']['min_mem_available_bytes'] == 600 * 1024**3
    assert record['admission']['max_iq_threads'] == 72
    assert record['admission']['min_disk_free_bytes'] == 200 * 1024**3


def test_manifest_link_is_exclusive_and_never_overwrites(tmp_path):
    source = tmp_path / 'source.json'
    target = tmp_path / 'manifest.json'
    expected = {'status': 'trees_complete', 'output_sha256': {'A': 'a'}}
    source.write_text(json.dumps(expected))
    assert parallel._link_manifest_exclusive(source, target, expected) is True
    assert source.read_bytes() == target.read_bytes()

    before = target.read_bytes()
    assert parallel._link_manifest_exclusive(source, target, expected) is False
    assert target.read_bytes() == before

    target.write_text('{"different": true}\n')
    conflict = target.read_text()
    with pytest.raises(parallel.ParallelTaskFailed):
        parallel._link_manifest_exclusive(source, target, expected)
    assert target.read_text() == conflict


def test_gradient_completion_is_atomically_published_and_stable(tmp_path):
    driver = parallel.RESUME.load_pinned(
        parallel.OLD_RUN / 'engine/run_p0.py', '_gradient_completion_test_driver'
    )
    run = tmp_path / 'run'
    paths = driver.Paths(run, tmp_path / 'fixed')
    paths.ensure()
    tasks = []
    state = {'tasks': {}, 'failures': []}
    for sg in ('A', 'B', 'D'):
        for size in (20000, 50000, 100000):
            for rep in (1, 2, 3):
                label = f'{sg}.{size}.r{rep}'
                input_path = paths.inputs / f'{label}.fa'
                input_path.parent.mkdir(parents=True, exist_ok=True)
                input_path.write_text(f'>{label}\nAC\n')
                task = driver.Task(
                    label, 'gradient', f'{sg}.{size}', sg, size, rep, input_path
                )
                tasks.append(task)
                tree = task.output_path(paths)
                tree.write_text(f'({label}:1);\n')
                task.ok_path(paths).write_text(json.dumps({
                    'label': label,
                    'exit_code': 0,
                    'input': {
                        'path': str(input_path),
                        'sha256': driver.sha256_file(input_path),
                    },
                    'output': {
                        'path': str(tree),
                        'sha256': driver.sha256_file(tree),
                    },
                }))
                state['tasks'][label] = {
                    'status': 'done',
                    'last_attempt': 1,
                    'output_sha256': driver.sha256_file(tree),
                }
    stage = parallel.Stage(
        name='gradient', root=paths.run_dir, unit='test.service',
        driver=driver, paths=paths, tasks=tuple(tasks), helper=parallel.RESUME,
        timing=False,
    )
    target = paths.state_dir / 'trees_complete.json'
    parallel._write_gradient_completion(stage, state)
    record = json.loads(target.read_text())
    assert record['schema'] == 1
    assert record['status'] == 'trees_complete'
    assert record['assessment'] == 'pending'
    assert record['tree_count'] == 27
    assert set(record['output_sha256']) == {task.label for task in tasks}
    assert target.stat().st_nlink == 1
    assert list(paths.state_dir.glob('.parallel-manifest-*')) == []
    first = target.read_bytes()

    parallel._write_gradient_completion(stage, state)
    assert target.read_bytes() == first
    assert target.stat().st_nlink == 1


def test_aggregate_lock_prevents_overwrite_and_merges_one_task(
        tmp_path, monkeypatch):
    driver = parallel.RESUME.load_pinned(
        parallel.OLD_RUN / 'engine/run_p0.py', '_merge_test_driver'
    )
    paths, tasks, plan = _full_geometry(driver, tmp_path)
    state = driver.new_state(paths, plan)
    state['prepare']['status'] = 'done'
    label_a, label_b, label_d = [task.label for task in tasks]
    state['tasks'][label_a].update({
        'status': 'done', 'output_sha256': 'preserve-a', 'last_attempt': 1,
    })
    state['custom_keep'] = {'marker': 'preserve-me'}
    driver.save_state(paths, state)
    stage = parallel.Stage(
        name='full', root=paths.run_dir, unit='test.service',
        driver=driver, paths=paths, tasks=tasks, helper=parallel.FULL, timing=False,
    )
    entry_b = copy.deepcopy(state['tasks'][label_b])
    entry_b.update({'status': 'done', 'last_attempt': 2, 'output_sha256': 'b-done'})
    state_path = paths.state_dir / 'state.json'
    before = state_path.read_bytes()

    with parallel._aggregate_lock(stage):
        with pytest.raises(parallel.LockBusy):
            parallel._apply_worker_state(
                stage, tasks[1], entry=entry_b, failures=(),
                last_resource=None, ok=True,
            )
    assert state_path.read_bytes() == before

    parallel._apply_worker_state(
        stage, tasks[1], entry=entry_b, failures=(),
        last_resource={'timestamp': '2099-01-01T00:00:00+00:00'}, ok=True,
    )
    saved = driver.load_state(paths)
    assert saved['tasks'][label_b] == entry_b
    assert saved['tasks'][label_a] == state['tasks'][label_a]
    assert saved['custom_keep'] == {'marker': 'preserve-me'}
    assert saved['rounds'] == state['rounds']

    entry_d = copy.deepcopy(saved['tasks'][label_d])
    entry_d.update({'status': 'done', 'last_attempt': 3, 'output_sha256': 'd-done'})
    parallel._apply_worker_state(
        stage, tasks[2], entry=entry_d, failures=(),
        last_resource=None, ok=True,
    )
    second = driver.load_state(paths)
    assert second['tasks'][label_b] == entry_b
    assert second['tasks'][label_d] == entry_d
    assert second['tasks'][label_a] == state['tasks'][label_a]


def test_worker_save_is_private_and_never_calls_real_state_writer(
        tmp_path, monkeypatch):
    run = tmp_path / 'run'
    for directory in (run / 'state', run / 'logs', run / 'trees'):
        directory.mkdir(parents=True)
    label = 'A.full.r1'
    calls = []

    class FakeTask:
        label = 'A.full.r1'
        input_path = run / 'inputs/A.full.fa'

        def output_path(self, paths):
            return paths.trees / f'{self.label}.nwk'

        def ok_path(self, paths):
            return paths.trees / f'{self.label}.nwk.ok'

    def ensure_task_state(state, task):
        return state['tasks'].setdefault(task.label, {'status': 'pending'})

    def atomic_write_json(path, payload):
        Path(path).write_text(json.dumps(payload))

    def original_save(*_args):
        raise AssertionError('worker called the real save_state')

    driver = SimpleNamespace(
        STATE_SCHEMA=1,
        ensure_task_state=ensure_task_state,
        RunLogger=lambda _paths: object(),
        utc_now=lambda: '2026-12-21T00:00:00+00:00',
        compute_phase=lambda _state: 'gradient',
        atomic_write_json=atomic_write_json,
        save_state=original_save,
    )

    def gate(paths, state, logger, sampler=None):
        assert sampler is not None
        calls.append('gate')
        state['gate_seen'] = True
        driver.save_state(paths, state)

    def execute_task(paths, task, state, logger, **_kwargs):
        calls.append('execute')
        state['tasks'][task.label]['status'] = 'done'
        driver.save_state(paths, state)

    driver.gate = gate
    driver.execute_task = execute_task
    paths = SimpleNamespace(
        run_dir=run, state_dir=run / 'state', logs=run / 'logs', trees=run / 'trees'
    )
    stage = parallel.Stage(
        name='full', root=run, unit='test.service',
        driver=driver, paths=paths, tasks=(FakeTask(),),
        helper=parallel.FULL, timing=False,
    )
    private_state = {
        'schema': 1,
        'run_dir': str(run),
        'tasks': {label: {'status': 'pending'}},
        'failures': [],
    }
    state_file = tmp_path / 'worker.state.json'
    state_file.write_text(json.dumps(private_state))
    real_sentinel = paths.state_dir / 'state.json'
    real_sentinel.write_text('{"sentinel": true}\n')

    monkeypatch.setattr(parallel, 'build_stage', lambda _name: stage)
    assert parallel._worker_main('full', label, state_file) == 0
    after = json.loads(state_file.read_text())
    assert calls == ['gate', 'execute']
    assert after['gate_seen'] is True
    assert after['tasks'][label]['status'] == 'done'
    assert real_sentinel.read_text() == '{"sentinel": true}\n'
    assert list(paths.state_dir.iterdir()) == [real_sentinel]


def test_worker_failure_records_failure_and_never_writes_completion(
        tmp_path, monkeypatch):
    driver = parallel.RESUME.load_pinned(
        parallel.OLD_RUN / 'engine/run_p0.py', '_failure_test_driver'
    )
    paths, tasks, plan = _full_geometry(driver, tmp_path)
    state = driver.new_state(paths, plan)
    state['prepare']['status'] = 'done'
    driver.save_state(paths, state)
    stage = parallel.Stage(
        name='full', root=paths.run_dir, unit='test.service',
        driver=driver, paths=paths, tasks=tasks, helper=parallel.FULL, timing=True,
    )
    completion = paths.state_dir / 'full_trees_complete.json'

    class FakeProcess:
        returncode = 1
        pid = 999999

        def poll(self):
            return self.returncode

    def fake_spawn(_stage, _task, _state_path, log_path):
        log_path.write_text('fake worker failure\n')
        return FakeProcess()

    monkeypatch.setattr(parallel, 'build_stage', lambda _name: stage)
    monkeypatch.setattr(parallel, '_lower_priority', lambda: None)
    monkeypatch.setattr(parallel, '_install_signal_handlers', lambda: None)
    monkeypatch.setattr(parallel, '_verify_stage_idle', lambda _stage: None)
    monkeypatch.setattr(parallel, '_acquire_stage_locks', lambda _stage: ())
    monkeypatch.setattr(parallel, '_stage_root_is_real', lambda _stage: None)
    monkeypatch.setattr(parallel, '_check_sources', lambda _stage: None)
    monkeypatch.setattr(parallel, '_preflight_inputs', lambda _stage: None)
    monkeypatch.setattr(parallel, '_spawn_worker', fake_spawn)
    with pytest.raises(parallel.ParallelTaskFailed):
        parallel.execute('full')

    failed = driver.load_state(paths)
    assert failed['failures']
    assert all(entry['status'] == 'failed' for entry in failed['tasks'].values())
    assert failed[parallel.CONTROLLER_STATE_KEY]['history'][-1][
        'controller_script'
    ]['sha256'] == parallel.SCRIPT_SHA256
    assert not completion.exists()
    with pytest.raises(parallel.ParallelTaskFailed):
        parallel._write_full_completion(stage, failed)
    assert not completion.exists()


def test_full_completion_record_uses_three_verified_hashes_and_is_stable(
        tmp_path):
    driver = parallel.RESUME.load_pinned(
        parallel.OLD_RUN / 'engine/run_p0.py', '_completion_test_driver'
    )
    paths, tasks, _plan = _full_geometry(driver, tmp_path)
    state = {
        'tasks': {},
        'failures': [],
    }
    for index, task in enumerate(tasks):
        task.input_path.parent.mkdir(parents=True, exist_ok=True)
        task.input_path.write_text(f'>s{index}\nAC\n')
        tree = task.output_path(paths)
        tree.write_text(f'({index}:1);\n')
        attempt = 1
        temporary = driver.attempt_paths(paths, task.label, attempt)['tmp_output']
        temporary.write_bytes(tree.read_bytes())
        task.ok_path(paths).write_text(json.dumps({
            'label': task.label,
            'exit_code': 0,
            'input': {
                'path': str(task.input_path),
                'sha256': driver.sha256_file(task.input_path),
            },
            'output': {
                'path': str(tree),
                'sha256': driver.sha256_file(tree),
            },
        }))
        state['tasks'][task.label] = {
            'status': 'done',
            'last_attempt': attempt,
            'output_sha256': driver.sha256_file(tree),
        }
    stage = parallel.Stage(
        name='full', root=paths.run_dir, unit='test.service',
        driver=driver, paths=paths, tasks=tasks, helper=parallel.FULL, timing=True,
    )
    parallel._write_full_completion(stage, state)
    target = paths.state_dir / 'full_trees_complete.json'
    first = target.read_bytes()
    record = json.loads(first)
    assert record == {
        'status': 'trees_complete',
        'assessment': 'pending',
        'output_sha256': {
            task.label: driver.sha256_file(task.output_path(paths))
            for task in tasks
        },
    }
    assert target.stat().st_nlink == 1
    assert list(paths.state_dir.glob('.full_trees_complete.json.tmp-*')) == []
    parallel._write_full_completion(stage, state)
    assert target.read_bytes() == first
    assert target.stat().st_nlink == 1
