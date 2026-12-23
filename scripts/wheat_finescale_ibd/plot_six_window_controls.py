#!/usr/bin/env python3
"""Visualize donor caller baseline and engineered-control geometry."""
import collections
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import seaborn as sns
from infra.utils.graph import TITLE_FONT_SIZE, X_LABEL_FONT_SIZE, Y_LABEL_FONT_SIZE, TICK_FONT_SIZE, LEGEND_FONT_SIZE

RUN=Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/52run_finescale_ibd_multiregion')
OUT=RUN/'ibd/six_window_release_v1'


def read(p):
    with p.open(newline='') as f: return list(csv.DictReader(f,delimiter='\t'))


def main():
    output=OUT/'donor_controls_overview_v2.png'
    if output.exists() or output.is_symlink(): raise FileExistsError('Output exists')
    stats=read(OUT/'caller_stats.tsv'); controls=read(OUT/'controls.tsv')
    windows=['chr1A','chr3A','chr1B','chr3B','chr1D','chr3D']
    test_windows=['chr1A','chr3A','chr3B','chr3D']
    sns.set_style('white')
    fig,(left,right)=plt.subplots(1,2,figsize=(15,6),gridspec_kw={'width_ratios':[1,1.5]})
    x=np.arange(len(windows)); width=.34
    for offset,method,label,color in [(-width/2,'uw','IBDseq','#4c72b0'),(width/2,'hap','hap-IBD','#c44e52')]:
        vals=[]
        for c in windows:
            rows=[r for r in stats if (r['chromosome'],r['cohort'],r['method'])==(c,'donor24',method)]
            if len(rows)!=1: raise ValueError('Missing donor baseline')
            vals.append(int(rows[0]['candidate_pairs']))
        left.bar(x+offset,vals,width,label=label,color=color)
    left.set_xticks(x,[c.replace('chr','') for c in windows],fontsize=TICK_FONT_SIZE-1)
    left.set_ylabel('Candidate-positive donor pairs (of 276)',fontsize=Y_LABEL_FONT_SIZE)
    left.set_title('Untouched 24-donor baseline',fontsize=TITLE_FONT_SIZE)
    left.legend(fontsize=LEGEND_FONT_SIZE-2)
    x=np.arange(len(test_windows)); width=.19
    for offset,cm,method,label,color,hatch in [(-1.5,1,'uw','1 cM IBDseq','#4c72b0','//'),(-.5,1,'hap','1 cM hap-IBD','#c44e52','//'),(.5,4,'uw','4 cM IBDseq','#4c72b0',None),(1.5,4,'hap','4 cM hap-IBD','#c44e52',None)]:
        vals=[]
        for c in test_windows:
            rows=[r for r in controls if r['chromosome']==c and float(r['target_cm'])==cm and r['method']==method]
            if len(rows)!=12: raise ValueError('Missing fixed control pairs')
            vals.append(sum(int(r['control_inside_bp'])>0 for r in rows))
        right.bar(x+offset*width,vals,width,label=label,color=color,hatch=hatch)
    right.set_xticks(x,[c.replace('chr','') for c in test_windows],fontsize=TICK_FONT_SIZE-1)
    right.set_ylim(0,16); right.set_yticks(range(0,13,2))
    right.set_ylabel('Pairs with a candidate inside copy interval (of 12)',fontsize=Y_LABEL_FONT_SIZE)
    right.set_title('Engineered donor-copy controls',fontsize=TITLE_FONT_SIZE)
    right.legend(fontsize=LEGEND_FONT_SIZE-3,loc='upper left',ncol=2)
    for axis in (left,right): axis.tick_params(axis='y',labelsize=TICK_FONT_SIZE-1)
    sns.despine(fig=fig)
    fig.text(.5,.025,'The 1 cM implant is below the hap-IBD default 2 cM output threshold.',ha='center',fontsize=TICK_FONT_SIZE-2)
    fig.text(.5,.0,'Copies change polymorphism and LD filtering. Calls can pre-exist or extend outside intervals. These are not natural IBD accuracy estimates.',ha='center',fontsize=TICK_FONT_SIZE-2)
    fig.tight_layout(rect=(0,.075,1,1)); fig.savefig(output,dpi=300,bbox_inches='tight'); plt.close(fig)
    print(output,flush=True)


if __name__=='__main__': main()
