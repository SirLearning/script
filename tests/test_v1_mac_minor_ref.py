"""Validate minor-reference selection, ties, and selector failure cases."""

import json
import os
import subprocess
import sys
from pathlib import Path


def run_selector(tmp_path, rows, suffix):
    header = 'ID\tHOM_REF_CT\tHET_REF_ALT_CTS\tHOM_ALT1_CT\tHAP_REF_CT\tHAP_ALT_CTS\tMISSING_CT\n'
    source = tmp_path / f'input_{suffix}.tsv'
    source.write_text(header + '\n'.join(rows) + '\n')
    script = Path(__file__).resolve().parents[1] / 'scripts/v1_mac_minor_ref.py'
    args = [sys.executable, str(script), '--gcount', str(source), '--expected', str(len(rows)),
            '--samples', '4', '--ids', str(tmp_path / f'ref_{suffix}'),
            '--tie1', str(tmp_path / f'tie1_{suffix}'), '--tie2', str(tmp_path / f'tie2_{suffix}'),
            '--summary', str(tmp_path / f'summary_{suffix}')]
    return subprocess.run(args, capture_output=True, text=True,
                          env=dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1'))


def test_direction_ties_and_call_rate(tmp_path):
    rows = ['ref\t1\t0\t3\t0\t0\t0', 'alt\t3\t0\t1\t0\t0\t0',
            'tie1\t0\t1\t0\t0\t0\t3', 'tie2\t1\t0\t1\t0\t0\t2',
            'tie3\t0\t3\t0\t0\t0\t1', 'tie4\t2\t0\t2\t0\t0\t0']
    result = run_selector(tmp_path, rows, 'valid')
    assert result.returncode == 0, result.stderr
    result = json.loads((tmp_path / 'summary_valid').read_text())
    assert result['minor_ref'] == result['minor_alt'] == 1
    assert result['tie_mac_1_4'] == [1, 1, 1, 1]
    assert result['call_ge_98_sites'] == 3


def test_duplicate_selected_ids_and_invalid_totals_fail(tmp_path):
    duplicate = ['same\t1\t0\t3\t0\t0\t0', 'same\t1\t0\t3\t0\t0\t0']
    assert run_selector(tmp_path, duplicate, 'dup').returncode != 0
    assert run_selector(tmp_path, ['bad\t1\t0\t1\t0\t0\t0'], 'bad').returncode != 0


def test_reads_single_record_from_stdin(tmp_path):
    header = 'ID\tHOM_REF_CT\tHET_REF_ALT_CTS\tHOM_ALT1_CT\tHAP_REF_CT\tHAP_ALT_CTS\tMISSING_CT\n'
    script = Path(__file__).resolve().parents[1] / 'scripts/v1_mac_minor_ref.py'
    args = [sys.executable, str(script), '--gcount', '-', '--expected', '1', '--samples', '4',
            '--ids', str(tmp_path / 'ref'), '--tie1', str(tmp_path / 'tie1'),
            '--tie2', str(tmp_path / 'tie2'), '--summary', str(tmp_path / 'summary')]
    run = subprocess.run(args, input=header + 'ref\t1\t0\t3\t0\t0\t0\n', text=True,
                         capture_output=True, env=dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1'))
    assert run.returncode == 0, run.stderr
    assert json.loads((tmp_path / 'summary').read_text())['minor_ref'] == 1
