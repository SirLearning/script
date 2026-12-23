#!/usr/bin/env python3
"""Freeze 5% component-disjoint pilot and audit selected-pair callability."""
import collections
import csv
import hashlib
import json
import pathlib
import shutil

import numpy as np
from relationships import markers
from multiregion_freeze import BASE, OLD, REGIONS, STUDY, INPUTS, digest, read, write_tsv

RUN = BASE / '52run_finescale_ibd_multiregion'
OUT = RUN / 'design_v2'
V1 = RUN / 'design/roster.tsv'
SOURCE = BASE / '33run_v4_k10_diversity'
PRUNED = OLD / 'panel/relationships'

def main():
    if RUN.resolve() != RUN or not RUN.is_dir() or OUT.exists():
        raise ValueError('Unverified run root or design_v2 already exists')
    if shutil.disk_usage(RUN).free < 1024**4:
        raise ValueError('Free space below 1 TiB')
    inv = read(INPUTS['inventory'])
    if len({x['sample'] for x in inv}) != len(inv):
        raise ValueError('Duplicate inventory sample')
    rows = [x for x in read(INPUTS['splits']) if x['threshold'] == '0.05' and x['seed'] == '20261219']
    if len({x['sample'] for x in rows}) != len(rows):
        raise ValueError('Duplicate split sample')
    split = {x['sample']: x for x in rows}
    groups = collections.defaultdict(list)
    accession = collections.defaultdict(list)
    for row in inv:
        if row['germplasm_id'].strip():
            accession[row['germplasm_id'].strip()].append(row)
        if row['sample'] in split:
            groups[split[row['sample']]['component']].append(row)
    # Include metadata of supplementary rows sharing an accession with a component.
    metadata = {}
    for component, members in groups.items():
        x = {r['sample']: r for r in members}
        for r in members:
            for q in accession.get(r['germplasm_id'].strip(), []):
                x[q['sample']] = q
        metadata[component] = list(x.values())
    prior = {x['sample']: x for x in read(INPUTS['prior'])}
    oldsets = {k: {x['sample'] for x in read(INPUTS[k])} for k in ('panel128', 'train32', 'regional69')}
    used = set()
    chosen = []
    counts = {}
    def pick(region, klass, count, role, reserved):
        pool = collections.defaultdict(list)
        for comp, members in groups.items():
            if comp in used:
                continue
            meta = metadata[comp]
            studies = {x['study'] for x in meta}
            areas = {x['area_coarse'] for x in meta}
            if len(studies) != 1 or areas != {region} or ((STUDY in studies) != reserved):
                continue
            good = [x for x in members if x['type'] == klass and x['representative'] == 'true' and x['qc_eligible'] == 'true' and x['accession_missing'] == 'false']
            if good:
                row = min(good, key=lambda x: x['sample'])
                pool[row['study']].append((row['sample'], comp, row))
        for items in pool.values():
            items.sort()
        n = 0
        while n < count and any(pool.values()):
            for study in sorted(pool):
                if n == count:
                    break
                if pool[study]:
                    _, comp, row = pool[study].pop(0)
                    used.add(comp)
                    chosen.append((row, comp, role))
                    n += 1
        return n
    for role, reserved in (('study_holdout', True), ('component_holdout', False)):
        for region in REGIONS:
            for klass in ('LR', 'CL'):
                counts[f'{role}|{region}|{klass}'] = pick(region, klass, 4, role, reserved)
    for role, klass in (('LR_donor', 'LR'), ('LR_surrogate', 'LR'), ('CL_supplement', 'CL')):
        for region in REGIONS:
            counts[f'{role}|{region}|{klass}'] = pick(region, klass, 4, role, False)
    by_sample = {r['sample']: (comp, role) for r, comp, role in chosen}
    comp_role = {comp: role for _, comp, role in chosen}
    if len(comp_role) != len(chosen):
        raise ValueError('Component reused')
    ledger = []
    for r in inv:
        iid = r['sample']
        sr = split.get(iid)
        comp = sr['component'] if sr else ''
        members = metadata.get(comp, [])
        mids = {x['sample'] for x in members}
        pr = prior.get(iid, {})
        ledger.append({'sample': iid, 'component_05': comp, 'type': r['type'], 'area': r['area_coarse'], 'study': r['study'], 'role': by_sample.get(iid, ('', ''))[1], 'component_role': comp_role.get(comp, ''), 'whole_study_reserved': str(any(x['study'] == STUDY for x in members)).lower(), 'qc_eligible': r['qc_eligible'], 'representative': r['representative'], 'unassessed_all_primary': sr['unassessed_pairs'] if sr else '', 'prior_128': str(iid in oldsets['panel128']).lower(), 'prior_train32': str(iid in oldsets['train32']).lower(), 'prior_regional69': str(iid in oldsets['regional69']).lower(), 'prior_1A_projected': pr.get('eligible_projection', 'false'), 'component_prior_128': str(bool(mids & oldsets['panel128'])).lower(), 'component_prior_train32': str(bool(mids & oldsets['train32'])).lower(), 'component_prior_regional69': str(bool(mids & oldsets['regional69'])).lower(), 'component_prior_1A_projected': str(any(prior.get(x, {}).get('eligible_projection') == 'true' for x in mids)).lower()})
    roster = [r for r in ledger if r['role']]
    ids = [r['sample'] for r in roster]
    # Recompute exactly the previous LD-pruned, subgenome-stratified pair floors.
    matrices, floors, hashes = [], [], {str(x): digest(x) for x in [*INPUTS.values(), V1]}
    for sg in 'ABD':
        blocks = []
        for chrom in range(1, 8):
            name = f'chr{chrom}{sg}'
            prefix = SOURCE / (name + '.random')
            prune = PRUNED / (name + '.prune.in')
            block, _ = markers(prefix, prune, ids)
            blocks.append(block)
            for path in (prune, *[pathlib.Path(str(prefix) + ext) for ext in ('.bed', '.bim', '.fam')]):
                hashes[str(path)] = digest(path)
        mat = np.concatenate(blocks, axis=1)
        if mat.shape[1] > 10000:
            mat = mat[:, np.linspace(0, mat.shape[1] - 1, 10000, dtype=int)]
        matrices.append(mat)
        floors.append(max(1000, int(np.ceil(.5 * mat.shape[1]))))
    pairs = []
    for i in range(len(ids)):
        for j in range(i + 1, len(ids)):
            joint = []
            disc = []
            for mat in matrices:
                both = (mat[i] != 1) & (mat[j] != 1)
                joint.append(int(both.sum()))
                disc.append(int((both & (mat[i] != mat[j])).sum()))
            assessed = all(x >= y for x, y in zip(joint, floors))
            rate = sum(disc) / sum(joint) if assessed else None
            if assessed and rate <= .05:
                raise ValueError('Selected pair violates 5% component separation')
            pairs.append({'IID1': ids[i], 'IID2': ids[j], 'role1': roster[i]['role'], 'role2': roster[j]['role'], 'A_joint': joint[0], 'B_joint': joint[1], 'D_joint': joint[2], 'assessed': str(assessed).lower(), 'pooled_discordance': '' if rate is None else rate})
    v1 = read(V1)
    v1groups = collections.defaultdict(list)
    for x in v1:
        v1groups[split[x['sample']]['component']].append(x)
    linked = [g for g in v1groups.values() if len(g) > 1]
    v1audit = {'selected': len(v1), 'distinct_05_components': len(v1groups), 'duplicate_components': len(linked), 'linked_selected_pairs': sum(len(g)*(len(g)-1)//2 for g in linked), 'cross_role_linked_pairs': sum(sum(a['role'] != b['role'] for i,a in enumerate(g) for b in g[i+1:]) for g in linked)}
    OUT.mkdir()
    write_tsv(OUT / 'usage_ledger.tsv', ledger, list(ledger[0]))
    write_tsv(OUT / 'roster.tsv', roster, list(ledger[0]))
    write_tsv(OUT / 'selected_pairs.tsv', pairs, list(pairs[0]))
    with (OUT / 'freeze.json').open('x') as f:
        json.dump({'input_sha256': hashes, 'script_sha256': digest(pathlib.Path(__file__).resolve()), 'selection': '0.05 full graph seed 20261219; reserve Watkins including supplementary accession metadata; single-study, single-area components; holdouts then LR donor, LR surrogate, CL supplement; study round-robin and lexical IID', 'requested_per_stratum': 4, 'counts': counts, 'n_inventory': len(inv), 'n_selected': len(roster), 'pair_floors_ABD': floors, 'selected_pairs': len(pairs), 'selected_unassessed_pairs': sum(x['assessed'] == 'false' for x in pairs), 'v1_05_graph_audit': v1audit, 'limits': 'Near-copy screen does not prove unrelatedness. Prior 1A scores and unknown past analyses prevent claiming independent validation.'}, f, indent=2, sort_keys=True)
        f.write('\n')
    print(json.dumps({'counts': counts, 'n_selected': len(roster), 'selected_pairs': len(pairs), 'unassessed': sum(x['assessed'] == 'false' for x in pairs), 'v1_audit': v1audit}, sort_keys=True))

if __name__ == '__main__':
    main()
