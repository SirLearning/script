#!/usr/bin/env python3
"""Hash-lock six-window scorer, outputs and controls without joining labels."""
import json
from pathlib import Path
from inventory import sha256
from multiregion_basis import PAINT,PLAN,PLAN_HASH
from multiregion_pilot_freeze import ROSTER,EXPECTED
from multiregion_lr24_cp import space

OUTPUT_LOCK=PAINT/'six_window_output_lock.json'
OUTPUT_HASH='807f6bfae0415f03977084d062e3de8d70d0bb9a5823d8be9e1f96683a47df23'
INVENTORY=PAINT.parent.parent/'44run_finescale_ibd_pilot/panel/inventory_v2/inventory.tsv'

def main():
    if sha256(PLAN)!=PLAN_HASH or sha256(ROSTER)!=EXPECTED or sha256(OUTPUT_LOCK)!=OUTPUT_HASH:raise ValueError('Changed frozen input')
    evidence=json.loads(OUTPUT_LOCK.read_text())
    for p,h in evidence['input_sha256'].items():
        if sha256(Path(p))!=h:raise ValueError('Changed six-window evidence '+p)
    blind=PAINT/'six_window_aggregation.blind.tsv';support=PAINT/'six_window_support.blind.tsv'
    if sha256(blind)!=evidence['blind_sha256'] or sha256(support)!=evidence['support_sha256'] or evidence['cases']!=71:raise ValueError('Changed blind results')
    here=Path(__file__).resolve().parent
    files=[PLAN,ROSTER,INVENTORY,OUTPUT_LOCK,blind,support,*[here/x for x in ('multiregion_six_score.py','test_multiregion_six_score.py','multiregion_six_score_freeze.py','inventory.py','multiregion_basis.py','multiregion_lr24_cp.py')]]
    out=PAINT/'six_window_score_lock.json'
    if out.exists() or out.is_symlink():raise FileExistsError('Fresh score lock required')
    space(32*1024**2)
    with out.open('x') as f:
        json.dump({'freeze':str(PLAN),'roster':str(ROSTER),'inventory':str(INVENTORY),'blind':str(blind),'support':str(support),'output_lock_sha256':OUTPUT_HASH,'input_sha256':{str(x):sha256(x) for x in files},'methods':'71 cases; all six required for primary and exact matched sensitivities; missing abstains, 1e-12 ties abstain; training-majority and study with unseen abstain, uniform 1/6, K10 transductive; macro recall includes abstentions, component bootstrap seed 20261219/1000 draws under independence caveat, no interval for <20 components or one study.','status':'FROZEN ONLY; no real case labels joined; run only after separate review','limits':'Post-exploratory after 1A; inputs previously used; outputs are not ancestry.'},f,indent=2);f.write('\n')
    print(json.dumps({'inputs':len(files),'sha256':sha256(out)}))

if __name__=='__main__':main()
