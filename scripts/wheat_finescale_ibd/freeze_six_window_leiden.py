#!/usr/bin/env python3
"""Freeze descriptive weighted Leiden thresholds, seeds and source hashes."""
import hashlib
import json
from pathlib import Path

RUN=Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/52run_finescale_ibd_multiregion')
OUT=RUN/'ibd/six_window_release_v1'


def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    output=OUT/'leiden_preregistration.json'
    if output.exists() or output.is_symlink(): raise FileExistsError('Output exists')
    files=[OUT/'preregistration.json',OUT/'pair_scope.tsv',OUT/'window_pairs.tsv',RUN/'design_v2/roster.tsv']
    record={'input_sha256':{str(p):sha(p) for p in files},'thresholds':[.01,.05,.10],
            'resolutions':[.5,1,2],'seeds':[4101,4102],'objective':'weighted modularity',
            'weights':'mean candidate bp fraction of sampled-marker span, averaged within SG and equally across A/B/D',
            'eligibility':'all required windows joint-called >=50%; no unassessed pair is set to zero',
            'isolates':'membership NA; distinguish no assessed partner from assessed isolate',
            'loco':'at threshold .05 recompute per-pair SG means after removing one window; compare edge Jaccard and adjusted Rand on common nonisolated nodes for each seed/resolution',
            'metadata':'area/study/type/role joined only after graph calculation for descriptive composition; 71 cases previously used, no inference or significance testing',
            'limitations':'Post-exploration small selected cohort, 6 selected windows, unknown relationships, uncalibrated map; no independent ancestry or population clusters.'}
    with output.open('x') as f: json.dump(record,f,indent=2); f.write('\n')
    print('Frozen 3 thresholds, 3 resolutions, 2 seeds and LOCO rules',flush=True)


if __name__=='__main__': main()
