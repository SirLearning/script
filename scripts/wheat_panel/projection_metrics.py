"""Small, explicit baseline and nominal interval helpers for projection audit."""
import collections
import math


def wilson(k,n):
    if not n: return "",""
    if k<0 or k>n: raise ValueError("Invalid numerator")
    z=1.95996398454; q=k/n; d=1+z*z/n; m=(q+z*z/(2*n))/d
    h=z*math.sqrt(q*(1-q)/n+z*z/(4*n*n))/d
    return m-h,m+h


def training_mapping(rows,field):
    counts=collections.defaultdict(collections.Counter)
    for r in rows:
        value=r[field]
        if value not in ("","UNKNOWN","No data","Unassigned"):
            counts[value][r["area"]]+=1
    return {value:min(c,key=lambda x:(-c[x],0 if x=="Europe" else 1,x)) for value,c in counts.items()}


def pca_centroids(surrogates,scores):
    """Standardize PC1/PC2 using training surrogates only; return centroids."""
    if len(surrogates)!=8 or any(r["sample"] not in scores for r in surrogates): raise ValueError("PCA training scores missing")
    values=[scores[r["sample"]] for r in surrogates]
    if any(len(v)!=2 or not all(math.isfinite(x) for x in v) for v in values): raise ValueError("Invalid PCA scores")
    mean=[sum(v[j] for v in values)/8 for j in range(2)]
    scale=[math.sqrt(sum((v[j]-mean[j])**2 for v in values)/8) for j in range(2)]
    if any(s<=0 for s in scale): raise ValueError("Degenerate training PCA scale")
    result={}
    for area in ("Europe","East Asia"):
        group=[scores[r["sample"]] for r in surrogates if r["area"]==area]
        if len(group)!=4: raise ValueError("Expected four surrogates per area")
        result[area]=[sum((v[j]-mean[j])/scale[j] for v in group)/4 for j in range(2)]
    return mean,scale,result


def pca_label(vector,model):
    if vector is None or len(vector)!=2 or not all(math.isfinite(x) for x in vector): return None
    mean,scale,centres=model
    z=[(vector[j]-mean[j])/scale[j] for j in range(2)]
    return min(("Europe","East Asia"),key=lambda area:(sum((z[j]-centres[area][j])**2 for j in range(2)),0 if area=="Europe" else 1))
