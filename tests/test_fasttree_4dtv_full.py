import hashlib
import importlib.util
import os
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest


SPEC = importlib.util.spec_from_file_location(
    'full_site_test', Path(__file__).resolve().parents[1] / 'scripts/fasttree_4dtv_full.py'
)
full = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(full)


def test_chunked_extraction_het_missing_and_no_clobber(tmp_path, monkeypatch):
    prep = full.load_pinned(full.OLD / 'inputs/prepare.py', 'synthetic_full_prepare')
    source = tmp_path / 'source'
    source.write_bytes(b'synthetic')
    source_hash = hashlib.sha256(source.read_bytes()).hexdigest()
    manifest = {'paths': {'bed': str(source)}, 'sha256': {'bed': source_hash}}
    monkeypatch.setattr(prep, 'input_manifest', lambda inputs: manifest)
    # PLINK codes 00, 01, 10, 11 => hom A1, missing, het, hom A2.
    monkeypatch.setattr(prep, 'open_bed', lambda inputs: np.array([[228], [228], [228]], dtype=np.uint8))
    monkeypatch.setattr(full.shutil, 'disk_usage', lambda path: SimpleNamespace(free=1024**4))
    inputs = {'sg': 'A', 'n_samples': 4, 'sample_names': [b'a', b'b', b'c', b'd'],
              'pool_rows': np.array([0, 1, 2], dtype=np.int64), 'pool_ids': ['x', 'y', 'z'],
              'pool_fcalled': np.array([2, 2, 2]), 'pool_fvar': np.array([1, 1, 1]),
              'a1_bytes': np.array([65, 65, 65], dtype=np.uint8),
              'a2_bytes': np.array([71, 71, 71], dtype=np.uint8)}
    target = tmp_path / 'A.full'
    record = full.prepare_alignment(prep, inputs, target, np, chunk_size=2)
    assert (tmp_path / 'A.full.fa').read_bytes() == b'>a\nAAA\n>b\nNNN\n>c\nNNN\n>d\nGGG\n'
    assert (tmp_path / 'A.full.sites.txt').read_text() == 'x\ny\nz\n'
    assert record['sites'] == 3 and record['samples'] == 4
    full.verify_prepared(prep, inputs, target)
    sample = tmp_path / 'sample'
    (tmp_path / 'sample.sites.txt').write_text('x\nz\n')
    (tmp_path / 'sample.fa').write_bytes(b'>a\nAA\n>b\nNN\n>c\nNN\n>d\nGG\n')
    assert full.verify_subset(target, sample, np)['samples'] == 4
    (tmp_path / 'sample.fa').write_bytes(b'>a\nAC\n>b\nNN\n>c\nNN\n>d\nGG\n')
    with pytest.raises(ValueError, match='genotype mismatch'):
        full.verify_subset(target, sample, np)
    with pytest.raises(ValueError, match='existing or partial'):
        full.prepare_alignment(prep, inputs, target, np, chunk_size=2)
    broken = tmp_path / 'B.full'
    monkeypatch.setattr(prep, 'decode_rows', lambda *args: (_ for _ in ()).throw(RuntimeError('interrupted')))
    with pytest.raises(RuntimeError, match='interrupted'):
        full.prepare_alignment(prep, inputs, broken, np, chunk_size=2)
    with pytest.raises(ValueError, match='existing or partial'):
        full.prepare_alignment(prep, inputs, broken, np, chunk_size=2)
    source.write_bytes(b'changed')
    assert full.digest(source) != source_hash


def test_disk_headroom_rejects_before_writes(tmp_path, monkeypatch):
    monkeypatch.setattr(full.shutil, 'disk_usage', lambda path: SimpleNamespace(free=0))
    inputs = {'n_samples': 1, 'sample_names': [b'a'], 'pool_rows': np.array([0]), 'pool_ids': ['x']}
    with pytest.raises(ValueError, match='disk headroom'):
        full.prepare_alignment(None, inputs, tmp_path / 'A.full', np)
    assert list(tmp_path.iterdir()) == []


def test_run_rejects_external_hardlink(tmp_path, monkeypatch):
    run = tmp_path / 'run'
    run.mkdir()
    outside = tmp_path / 'outside'
    outside.write_text('untouched')
    (run / 'log').hardlink_to(outside)
    monkeypatch.setattr(full, 'RUN', run)
    with pytest.raises(ValueError, match='hard link'):
        full.check_run()
    assert outside.read_text() == 'untouched'


def test_gradient_active_waits_and_failed_service_blocks(monkeypatch):
    monkeypatch.setattr(full.subprocess, 'run', lambda *args, **kwargs:
                        SimpleNamespace(stdout='Result=success\nActiveState=active\n'))
    assert full.gradient_complete() is False
    monkeypatch.setattr(full.subprocess, 'run', lambda *args, **kwargs:
                        SimpleNamespace(stdout='Result=exit-code\nActiveState=failed\n'))
    with pytest.raises(ValueError, match='did not complete successfully'):
        full.gradient_complete()


def test_full_executor_synthetic_three_trees_and_resume(tmp_path, monkeypatch):
    driver = full.load_pinned(full.OLD / 'engine/run_p0.py', 'synthetic_full_driver')
    prep = full.load_pinned(full.OLD / 'inputs/prepare.py', 'synthetic_full_executor_prep')
    run, old = tmp_path / 'run', tmp_path / 'old'
    run.mkdir()
    (old / 'inputs').mkdir(parents=True)
    (old / 'inputs/A.20000.r1.sites.txt').write_text('x\nz\n')
    (old / 'inputs/A.20000.r1.fa').write_bytes(b'>a\nAA\n>b\nNN\n>c\nNN\n>d\nGG\n')
    source = tmp_path / 'source'
    source.write_bytes(b'synthetic')
    source_hash = full.digest(source)
    manifest = {'paths': {'bed': str(source)}, 'sha256': {'bed': source_hash}}
    stub = tmp_path / 'stub_fasttree'
    stub.write_text("#!/usr/bin/env python3\nimport pathlib,sys\na=sys.argv\n"
                    "pathlib.Path(a[a.index('-out')+1]).write_text('(a,b,c,d);\\n')\n"
                    "pathlib.Path(a[a.index('-log')+1]).write_text('FastTree stub\\n')\n"
                    "sys.stderr.write('Total time: 0\\n')\n")
    stub.chmod(0o700)
    def inputs(sg):
        return {'sg': sg, 'n_samples': 4, 'sample_names': [b'a', b'b', b'c', b'd'],
                'pool_rows': np.array([0, 1, 2], dtype=np.int64), 'pool_ids': ['x', 'y', 'z'],
                'pool_fcalled': np.array([2, 2, 2]), 'pool_fvar': np.array([1, 1, 1]),
                'a1_bytes': np.array([65, 65, 65], dtype=np.uint8),
                'a2_bytes': np.array([71, 71, 71], dtype=np.uint8)}
    monkeypatch.setattr(full, 'RUN', run)
    monkeypatch.setattr(full, 'OLD', old)
    monkeypatch.setattr(full, 'MODULE', tmp_path)
    monkeypatch.setattr(full, 'PINNED', {source: source_hash})
    monkeypatch.setattr(full, 'load_pinned', lambda path, name: driver if name == 'full_site_driver' else prep)
    monkeypatch.setattr(full, 'gradient_complete', lambda: True)
    monkeypatch.setattr(full, 'assert_no_fasttree', lambda: None)
    monkeypatch.setattr(full, 'lock_original_scheduler', lambda: os.open('/dev/null', os.O_RDONLY))
    monkeypatch.setattr(full.os, 'nice', lambda value: None)
    monkeypatch.setattr(full.os, 'sched_setscheduler', lambda *args: None)
    monkeypatch.setattr(full.subprocess, 'run', lambda *args, **kwargs: None)
    monkeypatch.setattr(full.shutil, 'disk_usage', lambda path: SimpleNamespace(free=1024**4))
    monkeypatch.setattr(prep, 'load_inputs', inputs)
    monkeypatch.setattr(prep, 'input_manifest', lambda item: manifest)
    monkeypatch.setattr(prep, 'open_bed', lambda item: np.array([[228], [228], [228]], dtype=np.uint8))
    monkeypatch.setattr(driver, 'install_signal_handlers', lambda: None)
    monkeypatch.setattr(driver, 'wait_for_safe_window', lambda *args, **kwargs: {'safe': True})
    monkeypatch.setattr(driver, 'WRAPPER', [])
    monkeypatch.setattr(driver, 'FASTTREE', stub)
    full.execute()
    result = run / 'engine/state/full_trees_complete.json'
    before = result.read_bytes()
    full.execute()
    assert result.read_bytes() == before
    assert len(list((run / 'engine/trees').glob('*.nwk'))) == 3
