"""Write the fixed analysis protocol before inspecting held-out evidence."""

import argparse
import json
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    protocol = {
        'version': 1,
        'locked_before': 'held-out FORMAT and reference-risk results',
        'training_homoeologous_groups': [1, 3, 5],
        'heldout_homoeologous_groups': [2, 4, 7],
        'exploratory_homoeologous_groups': [6],
        'split_caveat': 'Prior aggregate per-arm counts are known; prior chr036 FORMAT exploration makes group 6 exploratory.',
        'site_frame': '5000 uniform SNP sites per selected arm before MAC filtering, with arm-specific N/n weights',
        'carrier_selection': 'one uniformly random minor carrier per orientable polymorphic site; a second uniformly chosen without replacement for C>=2',
        'format_sample': {'bins': ['1', '2', '3', '4', '5-9', '10-19', '20-49', '50+'],
                          'per_arm_bin': 15, 'seed': 20261222,
                          'weight': 'inverse of site-stage probability times inverse conditional within-bin probability; do not multiply by C for a site-average random-carrier estimand'},
        'mac_thresholds_inclusive': [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 20, 30, 40, 50],
        'combination_rules': [
            'MAC>=5',
            'MAC>=5 AND call>=0.80',
            'MAC>=5 OR (MAC=4 AND H=0 AND R=2 AND call>=0.80 AND non-tie)',
            'MAC>=3 AND R>=2 AND call>=0.80 AND non-tie',
            'MAC>=2 AND R>=2 AND call>=0.80 AND non-tie'],
        'outcomes': ['retained site fraction from full random frame',
                     'random carrier minor AD<=1 and >=2/3 among aligned nonzero AD observations',
                     'two randomly selected carriers both minor AD>=2/3 when C>=2',
                     'at least two carriers with minor AD>=2/3 among all aligned carriers; opportunity biased',
                     '50-BAM site MQ proxy and ParaMask multi-region proxy, unknown reported separately'],
        'comparison': 'same source site frame and per-arm weights; retained and removed outcomes on each side',
        'uncertainty': '10-Mb chromosome-arm block bootstrap where enough blocks exist; descriptive strata sizes',
        'decision': 'No automatic optimum or FDR claim: state provisional threshold and tradeoffs, evaluate locked rules on held-out groups.',
        'limitations': ['same-source AD is not independent validation', 'low AD is not proof of error',
                        'ParaMask is a coverage-limited proxy on a related panel',
                        'MQ 50-BAM panel is a proxy, not site truth',
                        'high MAC gives more opportunities for any two supported carriers'],
    }
    with args.output.open('x') as f:
        json.dump(protocol, f, indent=2)
        f.write('\n')


if __name__ == '__main__':
    main()
