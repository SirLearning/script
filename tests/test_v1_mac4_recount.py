"""Check MAC4 composition, ties, and inclusive call-rate boundaries."""

import json
import os
import subprocess
import sys
from pathlib import Path


def test_mac4_composition_and_call_boundaries(tmp_path):
    header = '#CHROM\tPOS\tID\tREF\tALT\tHOM_REF_CT\tHET_REF_ALT_CTS\tHOM_ALT1_CT\tHAP_REF_CT\tHAP_ALT_CTS\tMISSING_CT\n'
    data = header + ''.join(f'1\t{i}\tv{i}\tA\tG\t{r}\t{h}\t{a}\t0\t0\t{m}\n'
                            for i, (r, h, a, m) in enumerate([(2, 0, 8, 0), (1, 2, 7, 0),
                                                                 (0, 4, 6, 0), (2, 0, 2, 6),
                                                                 (2, 0, 6, 2), (8, 0, 2, 0)], 1))
    script = Path(__file__).resolve().parents[1] / 'scripts/v1_mac4_recount.py'
    summary, windows = tmp_path / 'summary.json', tmp_path / 'windows.tsv'
    run = subprocess.run([sys.executable, str(script), '--samples', '10', '--expected', '6',
                          '--summary', str(summary), '--windows', str(windows)],
                         input=data, text=True, capture_output=True,
                         env=dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1'))
    assert run.returncode == 0, run.stderr
    result = json.loads(summary.read_text())
    assert result['mac4_total'] == 6
    assert result['oriented_h0r2'] == 3
    assert result['oriented_h0r2_call80'] == 3
    assert result['oriented_h0r2_call90'] == 2
    assert result['oriented_h2r1'] == result['oriented_h4r0'] == 1
    assert result['tie_h0r2'] == 1
