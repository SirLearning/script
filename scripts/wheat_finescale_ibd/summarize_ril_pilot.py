#!/usr/bin/env python3
"""Audit UW output and summarize withheld parental states, without inference."""
import collections
import csv
import gzip
import json
import math
from pathlib import Path
import re
from ril_freeze import RUN
from ril_pilot_prepare import sha, FROZEN, TRANSFER


def observed_runs(records, max_gap=5000000):
    """Within jointly observed sequence, break at missing calls or large gaps."""
    best={'same':(0,0),'opposite':(0,0)}; kind=None; start=prev=None; n=0
    for bp,a,b in records:
        new=None if '-' in (a,b) else ('same' if a==b else 'opposite')
        if new is None or new!=kind or (prev is not None and bp-prev>max_gap):
            if kind is not None: best[kind]=max(best[kind],(n,prev-start))
            kind=new; start=bp if new else None; n=1 if new else 0
        else: n+=1
        prev=bp if new else None
    if kind is not None: best[kind]=max(best[kind],(n,prev-start))
    return best


def main():
    if Path.cwd().resolve()!=RUN.resolve(): raise RuntimeError('Wrong cwd')
    root=RUN/'ril/pilot_v1'; report=root/'descriptive_v1'; report.mkdir()
    if sha(RUN/'ril/freeze.json')!=FROZEN or sha(RUN/'ril/transfer_protocol.json')!=TRANSFER: raise ValueError('Manifest changed')
    plan=json.loads((RUN/'ril/freeze.json').read_text()); prep=json.loads((root/'prepare.json').read_text()); tune=plan['groups']['tune']; pairs=plan['groups']['tune_pairs']; allowed=set(plan['groups']['development']+tune)
    if len(pairs)!=16 or len(allowed)!=64: raise ValueError('Invalid roster')
    pairrows=[]; blockrows=[]; calls=[]; boundaries=[]
    for entry in prep['rows']:
        c=entry['chromosome']; width=entry['block_bp']; prefix=root/f'chr{c}_{width//1000000}Mb'; uw=Path(str(prefix)+'_uw')
        status=json.loads(Path(str(uw)+'.status.json').read_text()); log=Path(str(uw)+'.log').read_text()
        if status['returncode']!=0 or status['stop_reason'] is not None or 'End Time' not in log: raise ValueError('Unfinished caller')
        def field(name):
            match=re.search(r'^\s*'+re.escape(name)+r'\s*:\s*(\d+)',log,re.M)
            if not match: raise ValueError(f'No {name}')
            return int(match.group(1))
        if field('samples')!=64 or field('markers')!=entry['input_sites']: raise ValueError('Caller count mismatch')
        ld=field('LD-thinned'); positions=set(); header=None
        with gzip.open(str(prefix)+'.vcf.gz','rt') as f:
            for line in f:
                if line.startswith('#'): continue
                p=line.split('\t'); positions.add(int(p[1]))
        segments=collections.defaultdict(list)
        with Path(str(uw)+'.ibd').open() as f:
            for line in f:
                r=line.split()
                if len(r)!=8 or r[0] not in allowed or r[2] not in allowed or r[0]==r[2] or r[4]!=f'chr{c}': raise ValueError('Invalid segment IDs or chr')
                lo,hi=int(r[5]),int(r[6]); lod=float(r[7])
                if lo not in positions or hi not in positions or lo>hi or not math.isfinite(lod): raise ValueError('Invalid segment bounds')
                segments[tuple(sorted((r[0],r[2])))].append((lo,hi))
        rows=[]
        with gzip.open(str(prefix)+'.withheld.tsv.gz','rt') as f:
            reader=csv.reader(f,delimiter='\t'); h=next(reader)
            if h[3:]!=tune: raise ValueError('Heldout IDs changed')
            for r in reader: rows.append((int(r[1]),r[3:]))
        for a,b in pairs:
            ia,ib=tune.index(a),tune.index(b); pair=tuple(sorted((a,b))); seg=segments[pair]
            records=[(bp,s[ia],s[ib]) for bp,s in rows]; jointly=sum('-' not in (x,y) for _,x,y in records); same=sum(x==y and x!='-' for _,x,y in records); opp=jointly-same
            run=observed_runs(records); byblock=collections.defaultdict(list)
            for bp,x,y in records: byblock[(bp-1)//width].append((bp,x,y))
            eligible=0
            for number,br in sorted(byblock.items()):
                both=[(bp,x,y) for bp,x,y in br if '-' not in (x,y)]; ok=jointly>=20 and len(both)>=5 and len(both)/len(br)>=.5
                eligible+=ok
                # Raw overlap describes caller geometry; no scoring under the LD gate.
                covered=sum(any(lo<=bp<=hi for lo,hi in seg) for bp,_,_ in both)
                blockrows.append([c,width,a,b,number,len(br),len(both),len(both)/len(br),sum(x==y for _,x,y in both),covered,ok,ld>=50])
            # A boundary is only a bracket of adjacent observed opposite/same anchors.
            for (p,x,y),(q,u,v) in zip(records,records[1:]):
                if '-' not in (x,y,u,v) and (x==y)!=(u==v) and q-p<=5000000:
                    d=min((0 if p<=z<=q else min(abs(z-p),abs(z-q)) for lo,hi in seg for z in (lo,hi)),default=None)
                    boundaries.append([c,width,a,b,p,q,q-p,d,'low_LD' if ld<50 else 'descriptive'])
            pairrows.append([c,width,a,b,len(records),jointly,same,opp,len(seg),eligible,ld,ld>=50,run['same'][0],run['same'][1],run['opposite'][0],run['opposite'][1], 'underpowered' if ld<50 else ('assessed' if jointly>=20 and eligible else 'unscorable')])
        calls.append([c,width,entry['input_sites'],ld,len(Path(str(uw)+'.ibd').read_text().splitlines()),'insufficient_LD' if ld<50 else 'passes_LD'])
    def write(name,header,rows):
        with (report/name).open('x',newline='') as f:
            w=csv.writer(f,delimiter='\t'); w.writerow(header); w.writerows(rows)
    write('caller_audit.tsv',['chrom','block_bp','input_sites','ld_retained','segments_all64','support'],calls)
    write('pairs.tsv',['chrom','block_bp','sample1','sample2','withheld_sites','jointly_called','same_parent','opposite_parent','candidate_segments','eligible_blocks','ld_retained','ld_gate','longest_same_markers','same_span_bp','longest_opposite_markers','opposite_span_bp','status'],pairrows)
    write('blocks.tsv',['chrom','block_bp','sample1','sample2','block_index','held_sites','jointly_called','joint_fraction','same_parent','raw_covered_held_loci','callability_gate','ld_gate'],blockrows)
    write('boundary_brackets.tsv',['chrom','block_bp','sample1','sample2','left_bp','right_bp','bracket_bp','nearest_boundary_distance_bp','status'],boundaries)
    with (report/'complete.json').open('x') as f: json.dump({'status':'complete','pair_rows':len(pairrows),'block_rows':len(blockrows),'boundary_brackets':len(boundaries),'all_ld_gate_failed':all(r[3]<50 for r in calls),'caveat':'Raw parental states are linked biparental proxy; no caller performance inference under insufficient LD. Boundary brackets are censored, not truth.'},f,indent=2); f.write('\n')
    print(json.dumps(calls),flush=True)


if __name__=='__main__': main()
