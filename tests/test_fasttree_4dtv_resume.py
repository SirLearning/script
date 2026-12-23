import hashlib
import importlib.util
import json
import os
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest


SPEC = importlib.util.spec_from_file_location(
    'fasttree_recovery', Path(__file__).resolve().parents[1] / 'scripts/fasttree_4dtv_resume.py'
)
recovery = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(recovery)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_fixed_marker_accepts_nested_hash_and_rejects_tampering(tmp_path):
    source = tmp_path / 'input.fa'
    tree = tmp_path / 'tree.nwk'
    source.write_text('>a\nA\n')
    tree.write_text('(a);\n')
    marker = Path(f'{tree}.ok')
    marker.write_text(json.dumps({'label': 'A.fixed.r1', 'exit_code': 0,
                                  'input': {'path': str(source), 'sha256': digest(source)},
                                  'output': {'sha256': digest(tree)}}))
    recovery.verify_fixed(tree, source, 'A.fixed.r1')
    tree.write_text('(b);\n')
    with pytest.raises(ValueError, match='provenance mismatch'):
        recovery.verify_fixed(tree, source, 'A.fixed.r1')
    tree.write_text('(a);\n')
    source.write_text('>a\nC\n')
    with pytest.raises(ValueError, match='provenance mismatch'):
        recovery.verify_fixed(tree, source, 'A.fixed.r1')


def test_partial_alignment_is_rejected_without_writes(tmp_path):
    stem = tmp_path / 'A.2.r1'
    fasta = Path(f'{stem}.fa')
    fasta.write_text('>a\nAA\n')
    before = {p.name: p.read_bytes() for p in tmp_path.iterdir()}
    with pytest.raises(ValueError, match='incomplete'):
        recovery.verify_sampled(stem, 2, 1)
    assert {p.name: p.read_bytes() for p in tmp_path.iterdir()} == before


def test_old_lock_is_existing_and_exclusive(tmp_path, monkeypatch):
    lock = tmp_path / 'engine/state/run.lock'
    lock.parent.mkdir(parents=True)
    lock.write_bytes(b'unchanged')
    monkeypatch.setattr(recovery, 'OLD', tmp_path)
    first = recovery.old_lock()
    try:
        with pytest.raises(BlockingIOError):
            recovery.old_lock()
        assert lock.read_bytes() == b'unchanged'
    finally:
        os.close(first)


def test_execute_checks_all_state_before_preflight_or_spawn(tmp_path, monkeypatch):
    run = tmp_path / 'run'
    run.mkdir()
    paths = SimpleNamespace(run_dir=run, inputs=run / 'inputs', trees=run / 'trees',
                            tmp=run / 'tmp', logs=run / 'logs')
    for path in (paths.inputs, paths.trees, paths.tmp, paths.logs):
        path.mkdir()
    class Task:
        def __init__(self, label, phase, round_id, sg, size, rep, input_path):
            self.label, self.phase, self.round_id = label, phase, round_id
            self.sg, self.size, self.rep, self.input_path = sg, size, rep, input_path
        def output_path(self, paths):
            return paths.trees / f'{self.label}.nwk'
        def ok_path(self, paths):
            return paths.trees / f'{self.label}.nwk.ok'
    tasks = [Task('A.20000.r1', 'gradient', 'r1', 'A', '20000', 1, tmp_path / 'a'),
             Task('B.20000.r1', 'gradient', 'r1', 'B', '20000', 1, tmp_path / 'b')]
    (paths.trees / 'B.20000.r1.nwk').write_text('orphan')
    plan = SimpleNamespace(gradient_rounds=(SimpleNamespace(tasks=tasks),))
    events = []
    driver = SimpleNamespace(
        Paths=lambda *args: paths, acquire_lock=lambda p: 1, release_lock=lambda fd: events.append('unlock'),
        RunLogger=lambda p: None, build_plan=lambda p: plan,
        Plan=lambda fixed, rounds: SimpleNamespace(gradient_rounds=rounds, tasks=tasks),
        load_state=lambda p: {'tasks': {}, 'prepare': {}}, Task=Task,
        ensure_task_state=lambda state, task: state['tasks'].setdefault(task.label, {'status': 'pending'}),
        gate=lambda *args: events.append('gate'),
    )
    paths.ensure = lambda: None
    monkeypatch.setattr(recovery, 'RUN', run)
    monkeypatch.setattr(recovery, 'old_lock', lambda: os.open('/dev/null', os.O_RDONLY))
    monkeypatch.setattr(recovery, 'load_pinned', lambda *args: driver)
    monkeypatch.setattr(recovery, 'assert_no_competing_fasttree', lambda: None)
    monkeypatch.setattr(recovery, 'preflight', lambda: events.append('preflight'))
    monkeypatch.setattr(recovery.os, 'nice', lambda value: events.append(('nice', value)))
    monkeypatch.setattr(recovery.os, 'sched_setscheduler', lambda *args: events.append(('scheduler', args[1])))
    monkeypatch.setattr(recovery.subprocess, 'run', lambda argv, check: events.append(tuple(argv[:3])))
    with pytest.raises(ValueError, match='unrecorded output'):
        recovery.execute()
    assert ('nice', 19) in events and ('scheduler', os.SCHED_IDLE) in events
    assert ('ionice', '-c', '3') in events
    assert 'preflight' not in events and 'gate' not in events
    assert events[-1] == 'unlock'


def test_interrupted_task_blocks_audit_before_new_work(tmp_path):
    paths = SimpleNamespace(trees=tmp_path / 'trees', tmp=tmp_path / 'tmp')
    paths.trees.mkdir()
    paths.tmp.mkdir()
    task = SimpleNamespace(label='A.20000.r1', output_path=lambda p: p.trees / 'a',
                           ok_path=lambda p: p.trees / 'a.ok')
    driver = SimpleNamespace(ensure_task_state=lambda state, task: {'status': 'running'})
    with pytest.raises(ValueError, match='manual review'):
        recovery.audit_tasks(driver, paths, [task], {})


def test_execute_gates_and_rechecks_before_mock_tree(tmp_path, monkeypatch):
    run = tmp_path / 'run'
    run.mkdir()
    paths = SimpleNamespace(inputs=run / 'inputs', trees=run / 'trees', tmp=run / 'tmp', logs=run / 'logs')
    for path in (paths.inputs, paths.trees, paths.tmp, paths.logs):
        path.mkdir()
    class Task:
        def __init__(self, label, phase, round_id, sg, size, rep, input_path):
            self.label, self.phase, self.round_id = label, phase, round_id
            self.sg, self.size, self.rep, self.input_path = sg, size, rep, input_path
        def output_path(self, paths):
            return paths.trees / f'{self.label}.nwk'
        def ok_path(self, paths):
            return paths.trees / f'{self.label}.nwk.ok'
    tasks = [Task('A.20000.r1', 'gradient', 'r1', 'A', '20000', 1, tmp_path / 'a')]
    plan = SimpleNamespace(gradient_rounds=(SimpleNamespace(tasks=tasks),))
    state = {'tasks': {}, 'prepare': {}}
    events = []
    driver = SimpleNamespace(
        Paths=lambda *args: paths, acquire_lock=lambda p: 1, release_lock=lambda fd: events.append('unlock'),
        RunLogger=lambda p: None, build_plan=lambda p: plan,
        Plan=lambda fixed, rounds: SimpleNamespace(gradient_rounds=rounds, tasks=tasks),
        load_state=lambda p: state, Task=Task,
        ensure_task_state=lambda state, task: state['tasks'].setdefault(task.label, {'status': 'pending'}),
        gate=lambda *args: events.append('gate'), save_state=lambda *args: None,
        execute_task=lambda *args: events.append('mock_fasttree'),
    )
    paths.ensure = lambda: None
    results = {}
    for sg in ('B', 'D'):
        outputs = [{'size': size, 'rep': rep, 'fasta_sha256': 'hash', 'sites_sha256': 'hash'}
                   for rep in (1, 2, 3) for size in (20000, 50000, 100000)]
        results[sg] = {'inputs': {}, 'outputs': outputs}
    prep_path = recovery.OLD / 'inputs/prepare.py'
    (paths.inputs / 'recovery-prepared.json').write_text(json.dumps(
        {'results': results, 'source_sha256': recovery.SOURCE_HASHES[prep_path]}))
    prep = SimpleNamespace(load_inputs=lambda sg: {'sample_names': []}, input_manifest=lambda current: {},
                           make_plan=lambda current: [{'rep': rep, 'sizes': {
                               size: {'pool_pos': None} for size in (20000, 50000, 100000)}}
                               for rep in (1, 2, 3)], ids_for=lambda *args: [1])
    monkeypatch.setattr(recovery, 'RUN', run)
    monkeypatch.setattr(recovery, 'old_lock', lambda: os.open('/dev/null', os.O_RDONLY))
    monkeypatch.setattr(recovery, 'load_pinned', lambda path, name: driver if 'driver' in name else prep)
    monkeypatch.setattr(recovery, 'assert_no_competing_fasttree', lambda: events.append('overlap_check'))
    monkeypatch.setattr(recovery, 'preflight', lambda: events.append('preflight'))
    monkeypatch.setattr(recovery, 'verify_sampled', lambda *args: {1})
    monkeypatch.setattr(recovery, 'sha256', lambda path: 'hash')
    monkeypatch.setattr(recovery, 'write_trees_complete', lambda *args: None)
    monkeypatch.setattr(recovery.os, 'nice', lambda value: None)
    monkeypatch.setattr(recovery.os, 'sched_setscheduler', lambda *args: None)
    monkeypatch.setattr(recovery.subprocess, 'run', lambda *args, **kwargs: None)
    recovery.execute()
    spawn = events.index('mock_fasttree')
    assert events[spawn - 2:spawn] == ['gate', 'overlap_check']
    assert events.index('gate') < events.index('preflight')
    assert events[-1] == 'unlock'


def test_real_pinned_driver_synthetic_tasks_and_resume(tmp_path, monkeypatch):
    driver = recovery.load_pinned(recovery.OLD / 'engine/run_p0.py', 'synthetic_fasttree_driver')
    paths = driver.Paths(tmp_path, tmp_path / 'fixed')
    paths.ensure()
    paths.inputs.mkdir()
    stub = tmp_path / 'stub_fasttree.py'
    stub.write_text(
        "import pathlib, sys\n"
        "args = sys.argv\n"
        "pathlib.Path(args[args.index('-out') + 1]).write_text('(a:1,b:1);\\n')\n"
        "pathlib.Path(args[args.index('-log') + 1]).write_text('FastTree stub\\n')\n"
        "sys.stderr.write('Total time: 0\\n')\n"
    )
    real_plan = driver.build_plan(paths)
    plan = driver.Plan((), real_plan.gradient_rounds)
    state = driver.new_state(paths, plan)
    state['prepare']['status'] = 'done'
    for task in plan.tasks:
        task.input_path.write_text('>a\nAC\n>b\nAC\n')
    monkeypatch.setattr(driver, 'WRAPPER', [])
    monkeypatch.setattr(driver, 'wait_for_safe_window', lambda *args, **kwargs: {'safe': True})
    logger = driver.RunLogger(paths)
    for task in plan.tasks:
        driver.gate(paths, state, logger)
        driver.execute_task(paths, task, state, logger, fasttree_argv=(sys.executable, str(stub)))
    assert sum(item['status'] == 'done' for item in state['tasks'].values()) == 27
    assert not any(item['assessed'] for item in state['rounds'].values())
    recovery.write_trees_complete(driver, paths, plan.tasks, state)
    record = paths.state_dir / 'trees_complete.json'
    before = record.read_bytes()
    assert json.loads(before)['assessment'] == 'pending'
    resumed = driver.load_state(paths)
    recovery.audit_tasks(driver, paths, plan.tasks, resumed)
    recovery.write_trees_complete(driver, paths, plan.tasks, resumed)
    assert record.read_bytes() == before

    prep_record = paths.inputs / 'prepare-test.json'
    result = {'B': {'inputs': {'sha256': {'bed': 'abc'}}, 'seeds': [{'rep': 1}],
                    'outputs': [{'size': 20000, 'fasta_sha256': 'def'}]}}
    recovery.write_prepare_record(prep_record, result, [{'status': 'PASS'}], 128.5, 'source')
    assert json.loads(prep_record.read_text())['results'] == result
    with pytest.raises(FileExistsError):
        recovery.write_prepare_record(prep_record, result, [], 128.5, 'source')
