"""Exercise PLINK BED allele orientation, missing calls, and padding."""

import csv
import gzip
import os
import subprocess
import sys
from pathlib import Path


def test_carrier_decode(tmp_path):
    prefix = tmp_path / 'pilot.low'
    Path(str(prefix) + '.fam').write_text(''.join(f'0 s{i} 0 0 0 -9\n' for i in range(5)))
    Path(str(prefix) + '.bim').write_text(''.join(f'1 v{i} 0 {i + 1} A G\n' for i in range(4)))
    calls = [[2, 3, 3, 1, 3], [0, 2, 0, 1, 0],
             [0, 3, 0, 1, 0], [2, 2, 0, 1, 0]]
    payload = bytearray(b'\x6c\x1b\x01')
    for row in calls:
        padded = row + [0] * 3
        payload.extend(sum(padded[i + j] << (2 * j) for j in range(4)) for i in (0, 4))
    Path(str(prefix) + '.bed').write_bytes(payload)
    output = tmp_path / 'result'
    script = Path(__file__).resolve().parents[1] / 'scripts/v1_mac_carriers.py'
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    run = subprocess.run([sys.executable, str(script), '--prefix', str(prefix),
                          '--out', str(output)], text=True, capture_output=True, env=env)
    assert run.returncode == 0, run.stderr
    with gzip.open(str(output) + '.carriers.tsv.gz', 'rt') as f:
        carriers = list(csv.DictReader(f, delimiter='\t'))
    assert [(r['id'], r['minor_allele'], r['sample'], r['minor_dosage']) for r in carriers] == [
        ('v0', 'A', 's0', '1'), ('v1', 'G', 's1', '1'),
        ('v2', 'G', 's1', '2'), ('v3', 'G', 's0', '1'), ('v3', 'G', 's1', '1')]
    assert all(r['missing'] == '1' and r['an'] == '8' for r in carriers)
