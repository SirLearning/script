#!/usr/bin/env python3
"""Record diagnostic coverage, sensitivity failures and interpretation limits."""
import hashlib
import json
from pathlib import Path

OUT = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/ibd/projection85_multichrom_v1/pool_proxy_v1')


def main():
    path = OUT / 'limitations_manifest.json'
    if path.exists() or path.is_symlink():
        raise FileExistsError('Output exists')
    score = json.loads((OUT / 'score_summary.json').read_text())
    audit = json.loads((OUT / 'audit.json').read_text())
    checks = {name: hashlib.sha256((OUT / name).read_bytes()).hexdigest() for name in
              ('preregistration.json', 'fit.complete.json', 'score.complete.json', 'sensitivity_unlabeled.tsv', 'coverage_confusion.tsv', 'audit.json')}
    manifest = {'coverage': {'targets': score['targets'], 'scored': score['scored_all'], 'abstained': score['abstained_all'],
                             'represented': score['represented_targets'], 'represented_scored': score['represented_scored'],
                             'represented_matches': score['represented_correct'], 'represented_total_including_abstention': audit['represented_targets'],
                             'outside_reference': audit['out_of_reference_targets'], 'outside_reference_scored': audit['out_of_reference_scored']},
                'density_sensitivity': {'low_unavailable': 69, 'high_unavailable': 69, 'reason': 'at least one SG lacks qualifying windows in each split',
                                        'new_abstention_rule_added': False},
                'limitations': ['Previously evaluated recipients and surrogate genotypes used in site selection; not independent validation.',
                                'Four target labels were inadvertently displayed before fitting; no threshold was adjusted, but analysis was not fully blinded.',
                                'Geographic labels are proxies; no true ancestry, natural IBD truth, independent phase validation, or calibrated OOD guarantee.',
                                'Reference count is eight, relatedness may be unassessed, and study/region are confounded.',
                                'Original sites were ascertained on all samples and IBDseq LD filtering depends on the cohort.',
                                'Physical first-to-last marker span is not callable-genome length.',
                                'CP and IBD inputs and features differ; threshold-class agreement is not equivalence.',
                                'Abstention reasons overlap; a high conditional label match excludes many targets and is not generalizable.'],
                'source_sha256': checks}
    with path.open('x') as f:
        json.dump(manifest, f, indent=2)
        f.write('\n')
    print('Coverage and limitation manifest written')


if __name__ == '__main__':
    main()
