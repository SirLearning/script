#!/usr/bin/env python3
"""Read-only sample and source preflight for the separate CP training extract."""
import csv
import json
import os
from pathlib import Path
import shutil
import stat
from ril_freeze import RUN
from ril_pilot_prepare import sha

CP=RUN/'cp/predictive_v1'; OLD=RUN.parent/'51run_finescale_ibd_multichrom'; REF=RUN.parent/'44run_finescale_ibd_pilot/official_sources/csre_qc_v2'; PGEN=Path('/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v4_filtered')
EXPORT='a1264ec2b9b2e51f96cb29ba8b511593f6d935eda5a2c576c7a3e9d21db34220'; KEEP='5cda447548f258946e8c24488fbf6709e24c39916e42df72accd8045bbab8d02'; FREEZE='974e9e8a1706fe5876d4721d2fdcb0a180121999048afe5d0fb7af8bf3ddf948'; PLAN='b590e1512033290b8715d29057b3f2e9688c307b3d5d18415f5d3744af4b997d'


def main():
    if Path.cwd().resolve()!=RUN.resolve(): raise ValueError('Wrong cwd')
    checks=[(CP/'training_export_v1.json',EXPORT),(CP/'training45.keep',KEEP),(CP/'freeze.json',FREEZE),(OLD/'map_window_plan_v2.json',PLAN)]
    if any(sha(p)!=h for p,h in checks): raise ValueError('Frozen input changed')
    ex=json.loads((CP/'training_export_v1.json').read_text()); f=json.loads((CP/'freeze.json').read_text()); plan=json.loads((OLD/'map_window_plan_v2.json').read_text())
    with (CP/'training45.keep').open() as s: lines=[x.strip() for x in s]
    ids=lines[1:]; protected={i for cohort in f['cohorts'].values() for i in cohort.get('protected',[])}
    if lines[0]!='#IID' or ids!=ex['training_ids_ordered'] or len(ids)!=45 or len(set(ids))!=45 or protected & set(ids): raise ValueError('Sample roster mismatch or protected sample')
    source_windows={w['chromosome']:w for w in plan['windows']}; found=[]
    for item in ex['windows']:
        c=item['chromosome']; window=item['window']; old=source_windows[c]
        if old['status']!='selected' or old['window']!=window or item['anchor_sha256']!=plan['source_anchor_sha256'][c]: raise ValueError(f'Map plan mismatch {c}')
        anchor=REF/f'{c}.anchors.tsv'
        if sha(anchor)!=item['anchor_sha256']: raise ValueError('Anchor hash mismatch')
        if c[3] not in '2345': continue
        files={}; prefix=PGEN/f'{c}.plink2'
        for suffix in ('.pgen','.pvar','.psam'):
            path=Path(str(prefix)+suffix); st=os.lstat(path)
            if not stat.S_ISREG(st.st_mode): raise ValueError(f'Not regular {path}')
            files[suffix]={'path':str(path),'size':st.st_size,'mtime_ns':st.st_mtime_ns,'inode':st.st_ino,'device':st.st_dev}
        with Path(str(prefix)+'.psam').open(newline='') as stream:
            rows=list(csv.DictReader(stream,delimiter='\t'))
        if not rows or '#IID' not in rows[0]: raise ValueError('PSAM schema')
        values=[r['#IID'] for r in rows]
        if len(set(values))!=len(values) or not set(ids)<=set(values): raise ValueError(f'PSAM samples {c}')
        files['.psam']['sha256']=sha(Path(str(prefix)+'.psam'))
        files['.psam']['samples']=len(values)
        found.append({'chromosome':c,'start_bp':window['start_bp'],'end_bp':window['end_bp'],'anchor_sha256':item['anchor_sha256'],'files':files,'matched_training':45})
    if len(found)!=12 or len({x['chromosome'] for x in found})!=12: raise ValueError('Expected 12 distinct chr2–5 windows')
    out=RUN/'inputs'; out.mkdir(exist_ok=True)
    with (out/'cp45_preflight_v1.json').open('x') as s:
        json.dump({'status':'read-only preflight; no extraction authorized','training_ids':45,'protected_overlap':0,'source_windows':found,'existing_chr1':'Use 52run matching windows after sample/allele audit, no source re-extraction','available_bytes':shutil.disk_usage(RUN).free,'pgen_pvar_hash_limit':'Only stat fields checked, full content hashes required before extraction or verified prior hashes with matching stat evidence.'},s,indent=2); s.write('\n')
    print('12 windows, 45 IDs, 0 protected overlap; no extraction',flush=True)


if __name__=='__main__': main()
