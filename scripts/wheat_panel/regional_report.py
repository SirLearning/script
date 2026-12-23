#!/usr/bin/env python3
"""Describe frozen regional proxy accuracy and shared-study sensitivity."""
import argparse
import csv
import math
from pathlib import Path
from inventory import table


def wilson(k, n):
    if not n: return "", ""
    z=1.95996398454; p=k/n; d=1+z*z/n
    centre=(p+z*z/(2*n))/d; radius=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return centre-radius, centre+radius


p=argparse.ArgumentParser(description=__doc__)
p.add_argument("directory", type=Path)
a=p.parse_args()
rows=table(a.directory / "predictions.tsv")
out=a.directory / "summary_sensitivity.tsv"
with out.open("x",newline="") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n")
    w.writerow(["sg","cohort","selected","scored","abstained","europe_n","east_asia_n","europe_correct","east_asia_correct","total_correct","accuracy","wilson_low","wilson_high","frozen_europe_baseline_correct","observed_majority_label","observed_majority_correct"])
    for sg in "ABD":
        for cohort in ("all_represented", "watkins_only"):
            selected=[r for r in rows if r["subgenome"]==sg and r["scope"]=="represented" and (cohort!="watkins_only" or r["study"]=="Watkins_CRA012590")]
            scored=[r for r in selected if r["status"]=="scored"]
            eu=[r for r in scored if r["area"]=="Europe"]
            ea=[r for r in scored if r["area"]=="East Asia"]
            if len(eu)+len(ea)!=len(scored): raise ValueError("Unexpected reference label")
            ec=sum(float(r["europe_weight"])>=.5 for r in eu); ac=sum(float(r["europe_weight"])<.5 for r in ea); correct=ec+ac; n=len(scored)
            low,high=wilson(correct,n); majority="Europe" if len(eu)>=len(ea) else "East Asia"
            w.writerow([sg,cohort,len(selected),n,len(selected)-n,len(eu),len(ea),ec,ac,correct,correct/n if n else "",low,high,len(eu),majority,max(len(eu),len(ea))])
print("wrote represented and Watkins-only descriptive sensitivity")
