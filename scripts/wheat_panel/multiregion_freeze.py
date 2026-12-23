#!/usr/bin/env python3
"""Freeze a component-disjoint exploratory multiregion roster before genotypes."""
import collections
import csv
import hashlib
import json
import pathlib
import shutil

BASE = pathlib.Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome')
OLD = BASE / '44run_finescale_ibd_pilot'
RUN = BASE / '52run_finescale_ibd_multiregion'
OUT = RUN / 'design'
REGIONS = ('Europe', 'East Asia', 'South & Central Asia', 'West Asia', 'Africa', 'Americas')
STUDY = 'Watkins_CRA012590'
INPUTS = {
    'inventory': OLD / 'panel/inventory_v2/inventory.tsv',
    'splits': OLD / 'panel/relationship_v3/splits.tsv',
    'prior': BASE / '51run_finescale_ibd_multichrom/painting/projection_roster_v3/targets_audit.tsv',
    'panel128': OLD / 'compare_17_33/panel.tsv',
    'train32': OLD / 'panel/cp_train32/train32.tsv',
    'regional69': OLD / 'panel/regional_lr_v2/new_holdout.tsv',
}

def read(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))

def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()

def write_tsv(path, rows, fields):
    with path.open('x', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def main():
    if RUN.resolve() != RUN or not RUN.is_dir() or OUT.exists():
        raise ValueError('Unverified run root or design output already exists')
    if shutil.disk_usage(RUN).free < 1024**4:
        raise ValueError('Free space below 1 TiB')
    sources = {k: digest(v) for k, v in INPUTS.items()}
    inventory = read(INPUTS['inventory'])
    if len({x['sample'] for x in inventory}) != len(inventory):
        raise ValueError('Duplicate inventory sample')
    splits = [x for x in read(INPUTS['splits']) if x['threshold'] == '0.01' and x['seed'] == '20261219']
    if len({x['sample'] for x in splits}) != len(splits):
        raise ValueError('Duplicate split sample')
    split = {x['sample']: x for x in splits}
    groups = collections.defaultdict(list)
    for row in inventory:
        if row['sample'] in split:
            groups[split[row['sample']]['component']].append(row)
    prior = {x['sample']: x for x in read(INPUTS['prior'])}
    oldsets = {key: {x['sample'] for x in read(INPUTS[key])} for key in ('panel128', 'train32', 'regional69')}
    used = set()
    chosen = []
    def pick(region, klass, count, role, reserved):
        pool = collections.defaultdict(list)
        for component, members in groups.items():
            if component in used:
                continue
            studies = {x['study'] for x in members}
            areas = {x['area_coarse'] for x in members}
            if len(studies) != 1 or areas != {region} or ((STUDY in studies) != reserved):
                continue
            candidates = [x for x in members if x['type'] == klass and x['representative'] == 'true' and x['qc_eligible'] == 'true' and x['accession_missing'] == 'false']
            if candidates:
                row = min(candidates, key=lambda x: x['sample'])
                pool[row['study']].append((row['sample'], component, row))
        for values in pool.values():
            values.sort()
        study_order = sorted(pool)
        added = 0
        while added < count and any(pool.values()):
            for study in study_order:
                if added == count:
                    break
                if pool[study]:
                    _, component, row = pool[study].pop(0)
                    used.add(component)
                    chosen.append((row, component, role))
                    added += 1
        return added
    counts = {}
    # Reserve whole-study and distinct-component benchmark slots before training.
    for role, reserved in (('study_holdout', True), ('component_holdout', False)):
        for area in REGIONS:
            for kind in ('LR', 'CL'):
                counts[f'{role}|{area}|{kind}'] = pick(area, kind, 4, role, reserved)
    for area in REGIONS:
        for role in ('LR_donor', 'LR_surrogate'):
            counts[f'{role}|{area}|LR'] = pick(area, 'LR', 4, role, False)
    chosen_by_sample = {r['sample']: (comp, role) for r, comp, role in chosen}
    chosen_component = {c: role for _, c, role in chosen}
    if len(chosen_component) != len(chosen):
        raise ValueError('Component reused')
    ledger = []
    for row in inventory:
        iid = row['sample']
        sr = split.get(iid)
        comp = sr['component'] if sr else ''
        pr = prior.get(iid, {})
        role = chosen_by_sample.get(iid, ('', ''))[1]
        ledger.append({'sample': iid, 'component': comp, 'type': row['type'], 'area': row['area_coarse'], 'study': row['study'], 'role': role, 'component_role': chosen_component.get(comp, ''), 'whole_study_reserved': str(bool(comp and any(x['study'] == STUDY for x in groups[comp]))).lower(), 'qc_eligible': row['qc_eligible'], 'representative': row['representative'], 'unassessed_pairs': sr['unassessed_pairs'] if sr else '', 'prior_128': str(iid in oldsets['panel128']).lower(), 'prior_train32': str(iid in oldsets['train32']).lower(), 'prior_regional69': str(iid in oldsets['regional69']).lower(), 'prior_1A_projected': pr.get('eligible_projection', 'false'), 'prior_component_flag': pr.get('prior_component', ''), 'prior_reference_component': pr.get('reference_component', '')})
    roster = [x for x in ledger if x['role']]
    OUT.mkdir()
    fields = list(ledger[0])
    write_tsv(OUT / 'usage_ledger.tsv', ledger, fields)
    write_tsv(OUT / 'roster.tsv', roster, fields)
    with (OUT / 'freeze.json').open('x') as f:
        json.dump({'input_sha256': sources, 'script_sha256': digest(pathlib.Path(__file__).resolve()), 'selection': '0.01 threshold, seed 20261219, single-area and single-study components; reserve Watkins study; holdouts before LR donors and surrogates; round robin study, lexical sample; one representative per component', 'requested_per_region_class': 4, 'counts': counts, 'n_inventory': len(inventory), 'n_selected': len(roster), 'limitations': 'Unassessed relationships remain; all prior 1A projections have previously generated scores; labels and study are observational; no independent or ancestry claim.'}, f, indent=2, sort_keys=True)
        f.write('\n')
    print(json.dumps({'counts': counts, 'n_inventory': len(inventory), 'n_selected': len(roster)}, sort_keys=True))

if __name__ == '__main__':
    main()
