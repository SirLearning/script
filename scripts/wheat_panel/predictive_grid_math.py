#!/usr/bin/env python3
"""Pure numerical and predeclared selection rules for the 20-cell CP grid."""
import itertools
import math
import numpy as np

NE=(10.,100.,1000.,10000.,100000.)
MU=(.0001,.001,.01,.1)
CELLS=tuple(itertools.product(NE,MU))
MARGIN=.001
FLOOR=1e-15

def forward_grid(donors,recipients,positions,rates,cells=CELLS):
    if not donors or not recipients or len(set(map(len,donors+recipients)))!=1:raise ValueError('Inconsistent sequences')
    length=len(donors[0]);pos=np.asarray(positions,dtype=np.float64);rate=np.asarray(rates,dtype=np.float64)
    if length!=len(pos) or length!=len(rate) or length<2 or not np.all(np.isfinite(pos)) or not np.all(np.isfinite(rate)) or np.any(np.diff(pos)<=0) or np.any(rate<0):raise ValueError('Invalid map')
    if any(set(x)-set('01') for x in donors) or any(set(x)-set('019') for x in recipients):raise ValueError('Invalid haplotypes')
    pars=np.asarray(cells,dtype=np.float64)
    if pars.ndim!=2 or pars.shape[1]!=2 or not np.all(np.isfinite(pars)) or np.any(pars[:,0]<=0) or np.any(pars[:,1]<=0) or np.any(pars[:,1]>=.5):raise ValueError('Invalid parameter cells')
    d=np.array([list(x) for x in donors]);r=np.array([list(x) for x in recipients]);nr,nd,ng=len(recipients),len(donors),len(cells)
    p=np.full((nr,ng,nd),1/nd,dtype=np.float64);total=np.zeros((nr,ng),dtype=np.float64)
    for k in range(length):
        if k:
            q=-np.expm1(-pars[:,0]*(pos[k]-pos[k-1])*max(rate[k-1],FLOOR));p=(1-q[None,:,None])*p+q[None,:,None]/nd
        match=(r[:,k,None]==d[None,:,k]);emis=np.where(match[:,None,:],1-pars[None,:,1,None],pars[None,:,1,None]);emis=np.where((r[:,k]=='9')[:,None,None],1.,emis);p*=emis
        scale=p.sum(axis=2)
        if not np.all(np.isfinite(scale)) or np.any(scale<=0):raise ValueError('Nonfinite forward likelihood')
        total+=np.log(scale);p/=scale[:,:,None]
    calls=np.array([sum(x in '01' for x in seq) for seq in recipients],dtype=int)
    if np.any(calls<np.ceil(.5*length)) or np.any(calls==0):raise ValueError('Recipient callability gate')
    return total,calls

def oob_forward_grid(donors,positions,rates,cells=CELLS):
    if len(donors)!=24:raise ValueError('OOB requires exactly 24 donor haplotypes')
    outputs=[];calls=[]
    for i,target in enumerate(donors):
        rest=donors[:i]+donors[i+1:]
        score,n=forward_grid(rest,[target],positions,rates,cells)
        outputs.append(score[0]);calls.append(n[0])
    return np.asarray(outputs),np.asarray(calls)

def local_refinements(surface):
    if set(surface)!=set(CELLS) or any(not math.isfinite(x) for x in surface.values()):raise ValueError('Incomplete coarse surface')
    peaks=[];fine=set()
    for i in range(1,len(NE)-1):
        for j in range(1,len(MU)-1):
            cell=(NE[i],MU[j]);neighbors=[surface[(NE[a],MU[b])] for a in range(i-1,i+2) for b in range(j-1,j+2) if (a,b)!=(i,j)]
            if all(surface[cell]>=x for x in neighbors):
                peaks.append(cell)
                for x,y in itertools.product((-.5,-.25,0.,.25,.5),repeat=2):fine.add((10**(math.log10(cell[0])+x),10**(math.log10(cell[1])+y)))
    return peaks,sorted(fine)

def winner(surface,margin=MARGIN):
    if set(surface)!=set(CELLS) or any(not math.isfinite(x) for x in surface.values()):return {'accepted':False,'reason':'missing_or_nonfinite'}
    ranked=sorted(surface.items(),key=lambda x:(-x[1],x[0]));cell,value=ranked[0];gap=value-ranked[1][1]
    if cell[0] in (NE[0],NE[-1]) or cell[1] in (MU[0],MU[-1]):return {'accepted':False,'reason':'edge','cell':cell,'gap':gap}
    if gap<=margin:return {'accepted':False,'reason':'near_tie','cell':cell,'gap':gap}
    return {'accepted':True,'reason':'unique_interior','cell':cell,'gap':gap}

def pooled(scores,windows,recipients,classes=None):
    if len(windows)!=5 or len(set(windows))!=5 or len(set(recipients))!=len(recipients):raise ValueError('Wrong tuning design')
    expected={(w,r,c) for w in windows for r in recipients for c in CELLS}
    if set(scores)!=expected or any(not math.isfinite(x) for x in scores.values()):raise ValueError('Missing, extra or invalid score')
    def aggregate(ws,rs):
        result={}
        for cell in CELLS:
            vals=[]
            for w in ws:
                if classes:
                    groups=sorted({classes[r] for r in rs})
                    if set(groups)!={'CL','LR'}:raise ValueError('Missing joint class')
                    vals.append(sum(sum(scores[w,r,cell] for r in rs if classes[r]==g)/sum(classes[r]==g for r in rs) for g in groups)/2)
                else:vals.append(sum(scores[w,r,cell] for r in rs)/len(rs))
            result[cell]=sum(vals)/len(vals)
        return result
    whole=aggregate(windows,recipients);out={'surface':whole,'winner':winner(whole),'eligible':len(recipients)>=5}
    if not out['eligible']:out['reason']='fewer_than_five_recipients';return out
    target=out['winner'].get('cell') if out['winner']['accepted'] else None
    if target is None:out['reason']='coarse_not_identifiable';return out
    chrom_w=[winner(aggregate([x for x in windows if x!=w],recipients)) for w in windows]
    recipient_w=[winner(aggregate(windows,[x for x in recipients if x!=r])) for r in recipients]
    nwin=sum(x['accepted'] and x['cell']==target for x in chrom_w);nrec=sum(x['accepted'] and x['cell']==target for x in recipient_w)
    out.update({'leave_chromosome_same':nwin,'leave_recipient_same':nrec,'accepted':nwin>=4 and nrec/len(recipients)>=.8,'reason':'pass' if nwin>=4 and nrec/len(recipients)>=.8 else 'leaveout_instability'})
    return out
