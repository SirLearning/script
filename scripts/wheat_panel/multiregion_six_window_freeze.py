#!/usr/bin/env python3
"""Freeze six-window aggregation before joining any new-window case labels."""
import json
from inventory import sha256
from multiregion_basis import PAINT,PLAN,PLAN_HASH,MAP_PLAN,MAP_PLAN_HASH
from multiregion_lr24_cp import space

def main():
    if sha256(PLAN)!=PLAN_HASH or sha256(MAP_PLAN)!=MAP_PLAN_HASH:raise ValueError('Changed frozen roster or map plan')
    freeze=json.loads(PLAN.read_text());cases=freeze['blind_holdout_ids']
    if len(cases)!=71 or len(set(cases))!=71:raise ValueError('Unexpected case cohort')
    out=PAINT/'six_window_aggregation_freeze.json'
    if out.exists() or out.is_symlink():raise FileExistsError('Fresh output required')
    space(32*1024**2)
    spec={'fixed_roster_sha256':PLAN_HASH,'fixed_map_plan_sha256':MAP_PLAN_HASH,'case_ids_ordered':cases,'regions':['Europe','East Asia','South & Central Asia','West Asia','Africa','Americas'],
      'windows_by_subgenome':{'A':['chr1A','chr3A'],'B':['chr1B','chr3B'],'D':['chr1D','chr3D']},
      'input_pattern':'painting/{chrom}_lr24_fit.blind.tsv, corresponding fit.json, fixed.status.json, basis/callability and leave-one-surrogate sensitivity; hashes must be locked after completion',
      'primary':'Per-case within each SG equal mean of its two six-class nonnegative normalized weight vectors, then equal mean across A/B/D; require all six valid site/CP/reference gates and each case scored in all six. No imputation, filling, or dropping a poor window. Report every one of 71 IDs, complete, incomplete, low-call and per-window gate failures. Analysis on complete subset is conditional and potentially selected.',
      'sensitivity':'On predeclared common-case intersections compare chr1-only versus chr3-only equal-SG means, leave-one-window and leave-one-SG means; apply same 1e-12 tie abstention. Record exact matched cases and unsupported windows. Three chromosome-1 versus chromosome-3 comparisons are not genome-wide LOCO.',
      'baselines':'Frozen LR surrogate training majority, training-only study majority with unseen study abstention, uniform expected 1/6; existing K10/PCA if used must be labeled transductive, mapping trained on same surrogates with no label-based posthoc tuning.',
      'outcomes':'By role/type/region include abstentions as incorrect in macro recall over nonempty represented regions; retain prior-use flags and out-of-reference/unassigned denominators; display per-window callability, unsupported areas, fit residual and leave-one-surrogate range.',
      'uncertainty':{'method':'cluster bootstrap 1000 draws with replacement at screened component level; percentile 2.5/97.5 for eligible metrics; seed 20261219; no intervals for fewer than 20 components or fewer than 200 finite draws; relationship screen cannot establish independence','study':'report number of independent study clusters; Watkins transfer has one heldout study, no meaningful study-cluster interval'},
      'fixed_cp':'Ne=100, mutation=0.01, no EM, explicit -f config 0 0; no calibrated c or ancestry interpretation',
      'disclosure':'1A case results previously examined; all six-window aggregation is post-exploration even when weights and scoring are frozen before remaining label joins. Existing cases previously projected or otherwise used are not pristine independent validation.',
      'status':'FROZEN DESIGN; no new-window case labels joined; no score or c calibration authorized'}
    with out.open('x') as f:json.dump(spec,f,indent=2);f.write('\n')
    print(json.dumps({'path':str(out),'sha256':sha256(out),'cases':len(cases)}))

if __name__=='__main__':main()
