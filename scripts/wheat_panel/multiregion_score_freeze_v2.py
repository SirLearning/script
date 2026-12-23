#!/usr/bin/env python3
"""Hash-lock case scoring inputs and script without reading case labels."""
import json
from pathlib import Path
from inventory import sha256
from multiregion_basis import PAINT, PLAN, PLAN_HASH
from multiregion_pilot_freeze import ROSTER, EXPECTED
from multiregion_lr24_cp import space

def main():
    if sha256(PLAN)!=PLAN_HASH or sha256(ROSTER)!=EXPECTED: raise ValueError('Changed roster or freeze')
    paths={'freeze':PLAN,'roster':ROSTER,'blind':PAINT/'chr1A_lr24_fit.blind.tsv','sensitivity_path':PAINT/'chr1A_lr24_sensitivity.blind.tsv','callability':PAINT/'chr1A_basis.callability_blind.tsv'}
    cp=PAINT/'chr1A_lr24_fixed.status.json'; fit=PAINT/'chr1A_lr24_fit.json'; sens=PAINT/'chr1A_lr24_sensitivity.json'; inputs=list(paths.values())+[cp,fit,sens]
    for path in (cp,fit,sens):
        data=json.loads(path.read_text())
        for key in ('input_sha256','output_sha256'):
            if isinstance(data.get(key),dict):
                for name,h in data[key].items():
                    if sha256(Path(name))!=h: raise ValueError('Changed evidence '+name)
    here=Path(__file__).resolve().parent
    inputs += [here/x for x in ('multiregion_score_locked_v2.py','multiregion_score_freeze_v2.py','inventory.py','multiregion_basis.py','multiregion_pilot_freeze.py','multiregion_lr24_cp.py')]
    out=PAINT/'chr1A_score_lock_v2.json'
    if out.exists() or out.is_symlink(): raise FileExistsError('Fresh scoring lock required')
    space(32*1024**2)
    with out.open('x') as f:
        json.dump({**{k:str(v) for k,v in paths.items()},'input_sha256':{str(x):sha256(x) for x in inputs},'scoring':'all 71 frozen cases, low-call and other abstentions retained, out-of-reference separate; exact ties <=1e-12 abstain; macro recall by role/type averages nonempty represented areas with abstentions failures; uniform expected 1/6; training-only majority and study (unseen abstain)', 'sensitivity_description':'leave-one-surrogate, not confidence; no calibrated OOD threshold', 'status':'FROZEN only; labels not opened; scoring requires separate review'},f,indent=2);f.write('\n')
    print(json.dumps({'path':str(out),'sha256':sha256(out),'input_files':len(inputs)}))

if __name__=='__main__':main()

