"""Checks for diploid counts and malformed input in the MAC recount."""

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from scripts.v1_mac_recount import summarize


def row(ref, het, alt, missing=0, pos=1, hapref=0, hapalt=0):
    return {'#CHROM': '1', 'POS': str(pos), 'REF': 'A', 'ALT': 'G',
            'HOM_REF_CT': str(ref), 'HET_REF_ALT_CTS': str(het),
            'HOM_ALT1_CT': str(alt), 'HAP_REF_CT': str(hapref),
            'HAP_ALT_CTS': str(hapalt), 'MISSING_CT': str(missing)}


def test_minor_orientation_missing_ties_and_windows():
    rows = [row(3, 1, 0), row(0, 1, 3), row(3, 0, 1), row(0, 0, 4, 0, 1000001),
            row(0, 0, 0, 4), row(2, 0, 2), row(2, 2, 0)]
    result, windows = summarize(rows, 4)
    assert result['sites'] == 7
    assert result['all_missing'] == 1
    assert result['minor_ties'] == 1
    assert result['c1_het'] == 2
    assert result['c1_hom'] == 1
    assert result['mac2_one_hom'] == 1
    assert result['mac2_two_het'] == 1
    assert result['mac_ge_1'] == 5
    assert result['mac_ge_3'] == 1
    assert windows['1', 0]['sites'] == 6
    assert windows['1', 1]['sites'] == 1


@pytest.mark.parametrize('record,n', [(row(3, 0, 0), 4), (row(3, 0, 0, hapref=1), 4),
                                      (row(4, 0, 0, pos=0), 4), (row(4, 0, 0), 0)])
def test_rejects_bad_totals_haploids_positions_or_panel(record, n):
    with pytest.raises(ValueError):
        summarize([record], n)


def test_fast_matches_reference_and_rejects_truncation(tmp_path):
    columns = ['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'HOM_REF_CT',
               'HET_REF_ALT_CTS', 'HOM_ALT1_CT', 'HAP_REF_CT', 'HAP_ALT_CTS', 'MISSING_CT']
    records = [dict(row(3, 1, 0), ID='a'), dict(row(0, 1, 3), ID='b'),
               dict(row(3, 0, 1), ID='c'), dict(row(0, 0, 0, 4), ID='d'),
               dict(row(2, 0, 2, pos=1000001), ID='e')]
    data = '\t'.join(columns) + '\n' + ''.join('\t'.join(r[c] for c in columns) + '\n' for r in records)
    scripts = Path(__file__).resolve().parents[1] / 'scripts'
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    results = []
    for name in ('v1_mac_recount.py', 'v1_mac_recount_fast.py'):
        summary, windows = tmp_path / (name + '.json'), tmp_path / (name + '.tsv')
        command = [sys.executable, str(scripts / name), '--samples', '4', '--expected', '5',
                   '--summary', str(summary), '--windows', str(windows)]
        done = subprocess.run(command, input=data, text=True, capture_output=True, env=env)
        assert done.returncode == 0, done.stderr
        results.append((json.loads(summary.read_text()), windows.read_text()))
        truncated = subprocess.run(command, input='\n'.join(data.splitlines()[:-1]) + '\n',
                                   text=True, capture_output=True, env=env)
        assert truncated.returncode != 0
        malformed = subprocess.run(command, input='wrong\n', text=True, capture_output=True, env=env)
        assert malformed.returncode != 0
    assert results[0] == results[1]
