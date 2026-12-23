#!/usr/bin/env python3
"""Plot descriptive candidate-pair and leave-window-out summaries."""
import collections
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import seaborn as sns
from infra.utils.graph import TITLE_FONT_SIZE, X_LABEL_FONT_SIZE, Y_LABEL_FONT_SIZE, TICK_FONT_SIZE, LEGEND_FONT_SIZE

RUN=Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom')
REPORT=RUN/'ibd/reports_v2'
ROOT=RUN/'ibd/region_sharing_v1'


def read(p):
    with p.open(newline='') as f: return list(csv.DictReader(f,delimiter='\t'))


def main():
    output=ROOT/'candidate_sharing_overview_v3.png'
    if output.exists() or output.is_symlink(): raise FileExistsError('Output exists')
    windows=read(REPORT/'windows.tsv')
    pairwise=read(REPORT/'pairwise.tsv')
    grouped=collections.Counter(r['chromosome'] for r in pairwise if int(r['intersection_bp'])>0)
    expected=[f'chr{i}{s}' for i in range(1,8) for s in 'ABD']
    lookup={r['chromosome']:r for r in windows}
    if set(lookup)!=set(expected) or len(pairwise)!=21*496:
        raise ValueError('Unexpected window or pair inventory')
    groups=read(ROOT/'group_summary.tsv')
    loco=read(ROOT/'leave_window_out.tsv')
    methods=[('ibdseq','IBDseq','#4c72b0'),('hapibd','hap-IBD','#c44e52'),('exact_overlap','Exact overlap','#8172b3')]
    classes=['LR-LR','CL-LR','CL-CL']
    sns.set_style('white')
    fig,(left,right)=plt.subplots(1,2,figsize=(17,7),gridspec_kw={'width_ratios':[1.65,1]})
    xs=np.arange(len(expected)); width=.25
    for j,(method,label,color) in enumerate(methods):
        vals=[int(lookup[c]['ibdseq_pairs'] if method=='ibdseq' else lookup[c]['hapibd_pairs']) if method!='exact_overlap' else grouped[c] for c in expected]
        bars=left.bar(xs+(j-1)*width,vals,width,label=label,color=color)
        bars[expected.index('chr7B')].set_hatch('///'); bars[expected.index('chr7B')].set_alpha(.45)
    left.axvspan(expected.index('chr7B')-.5,expected.index('chr7B')+.5,color='0.9',zorder=0)
    left.set_xticks(xs, [c.replace('chr','') for c in expected],rotation=90,fontsize=TICK_FONT_SIZE-2)
    left.set_ylabel('Candidate-positive pairs (of 496)',fontsize=Y_LABEL_FONT_SIZE)
    left.set_title('Per-window caller candidates',fontsize=TITLE_FONT_SIZE)
    left.text(expected.index('chr7B'),.98,'7B\nexcluded',transform=left.get_xaxis_transform(),ha='center',va='top',fontsize=TICK_FONT_SIZE-2)
    for j,(method,label,color) in enumerate(methods):
        means=[]; low=[]; high=[]
        for group in classes:
            base=[r for r in groups if (r['method'],r['map_variant'],r['scope'],r['grouping'],r['group'])==(method,'base','ABD','pair_class',group)]
            vals=[float(r['mean_equal_sg_bp_fraction']) for r in loco if (r['method'],r['map_variant'],r['pair_class'])==(method,'base',group)]
            if len(base)!=1 or len(vals)!=20: raise ValueError('Group or leave-window inventory mismatch')
            mean=float(base[0]['mean_equal_sg_bp_fraction'])*100
            means.append(mean); low.append(mean-min(vals)*100); high.append(max(vals)*100-mean)
        right.errorbar(np.arange(3)+(j-1)*.18,means,yerr=[low,high],fmt='o',capsize=4,label=label,color=color)
    right.set_xticks(range(3),['LR–LR\n120 pairs','LR–CL\n256 pairs','CL–CL\n120 pairs'],fontsize=TICK_FONT_SIZE-1)
    right.set_ylabel('Mean candidate fraction of sampled span (%)',fontsize=Y_LABEL_FONT_SIZE)
    right.set_title('Average across subgenomes',fontsize=TITLE_FONT_SIZE)
    right.text(.02,.97,'Whiskers show the leave-one-window-out range.\nThey are not confidence intervals.',transform=right.transAxes,va='top',fontsize=TICK_FONT_SIZE-2)
    handles,labels=left.get_legend_handles_labels()
    left.legend(handles+[Patch(facecolor='0.9',edgecolor='0.5',hatch='///')],labels+['7B excluded'],fontsize=LEGEND_FONT_SIZE-2,loc='upper left')
    for axis in (left,right): axis.tick_params(axis='y',labelsize=TICK_FONT_SIZE-1)
    sns.despine(fig=fig)
    fig.text(.5,.01,'32 selected training lines and 20 gated windows. Span is first-to-last sampled marker, not callable bases. Candidates are not validated IBD or ancestry.',ha='center',fontsize=TICK_FONT_SIZE-2)
    fig.tight_layout(rect=(0,.05,1,1))
    fig.savefig(output,dpi=300,bbox_inches='tight')
    plt.close(fig)
    print(output,flush=True)


if __name__=='__main__': main()
