"""Global v4_filtered wheat history. Run from 39run_global_history."""

from itertools import combinations

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

from east_asia_structure import (
    BASE, CL, KEY, LABEL, REGIONAL, RUN, SAMPLED, affinity, indexed, inputs, read,
    sampled_pairs, tree, write,
)


def prepare():
    meta = read(BASE/"16run_v3_meta_refresh/info/v3.4dtv.sample.popstruct.meta.tsv")
    x = inputs().merge(meta[["sample", "area_coarse"]], on="sample", validate="m:1")
    assert x["sample"].nunique() == 5704 and x[LABEL].nunique() == 34
    assert not x.duplicated(["subgenome", "sample"]).any()
    assert x.groupby("subgenome").size().tolist() == [5470, 5470, 5270]
    x["type"] = np.select([x[LABEL].eq(CL), x[LABEL].str.startswith("Landrace")],
                          ["CL", "LR"], default="Other")
    x["area"] = x.area_coarse.replace({"No data": "Unknown", "Unassigned": "Unknown",
                                       "South & Central Asia": "CSA", "East Asia": "EA",
                                       "West Asia": "WA"})
    x["accession"] = x.germplasm_id.fillna(x["sample"])
    x["mean_N"] = x.groupby("sample").N_pct.transform("mean")
    samples = x.sort_values(["mean_N", "sample"]).drop_duplicates("sample").copy()
    samples["keep"] = ~samples.duplicated("accession")
    x["keep"] = x["sample"].isin(samples.loc[samples.keep, "sample"])
    w = x.pivot(index="sample", columns="subgenome", values="K10").fillna("-")
    samples = samples.set_index("sample").join(w).reset_index()
    cols = ["sample", "germplasm_id", "germplasm_name", LABEL, "ploidy_classified", "type",
            "study", "country", "area_coarse", "location_name", "keep", "A", "B", "D"]
    write(samples[cols], RUN/"samples.tsv")
    for cols, name in [([LABEL, "area_coarse", "K10"], "class_area"),
                       (["type", "country", "area_coarse", "K10"], "country"),
                       (["K10", LABEL], "composition")]:
        tab = x.groupby(["subgenome", *cols], dropna=False).agg(
            n=("sample", "size"), unique_n=("keep", "sum"), median_q=("max_q", "median")
        ).reset_index()
        assert tab.n.sum() == len(x)
        write(tab, RUN/(name+".tsv"))
    return x


def panels(d):
    geo = d.type.isin(["CL", "LR"])
    labels = {}
    for key in ["area", "country"]:
        valid = geo & d[key].ne("Unknown")
        for mode in ["raw", "unique"]:
            keep = valid if mode == "raw" else valid & d.keep
            tag = (d.type+"_"+d[key]).where(keep)
            labels[key+"_"+mode] = tag.where(tag.map(tag.value_counts()).ge(5))
    labels["K10"] = d.K10
    labels["vs_CL"] = ("nonCL_"+d.K10).mask(d.type.eq("CL"), "Cultivar")
    labels["by_type"] = (d.type+"_"+d.K10).where(geo)
    return labels


def run():
    x = prepare()
    result = []
    for sg in "ABD":
        d = x[x.subgenome.eq(sg)].set_index("sample").sort_index()
        groups = panels(d)
        fst = sampled_pairs(d, sg, groups)
        for name, labels in groups.items():
            a = affinity(d, sg, labels, include_regions=False)
            t = fst[fst.panel.eq(name)].merge(a, on=KEY, validate="1:1")
            assert len(t) == (fst.panel == name).sum()
            result.append(t)
        print(sg, "complete", flush=True)
    tab = pd.concat(result)
    write(tab, RUN/"contrasts.tsv")
    old = read(SAMPLED/"k10.fst.tsv")
    k = tab[tab.panel.eq("K10")].copy()
    for frame in [k, old]:
        frame[["group1", "group2"]] = np.sort(frame[["group1", "group2"]].values, axis=1)
    k = k.merge(old[old.scheme.eq("original")][KEY+["fst"]], on=KEY, validate="1:1",
                suffixes=("_sample", "_full"))
    assert len(k) == 135
    write(k, RUN/"full_K10.tsv")


def matrices(d, sg):
    folder = BASE/"22run_v4_pca/info"
    scores = indexed(folder/f"{sg}.pca.scores.tsv", d.index)
    eigen = read(folder/f"{sg}.pca.variance.tsv").set_index("pc")
    pcs = scores.to_numpy()*np.sqrt(eigen.loc[scores.columns, "eigenvalue"].to_numpy())
    t = tree(sg, BASE/f"31run_v4_tree_delivery/FastTree/{sg}/full.nwk", d.index.to_numpy())
    ids = np.array([t.name_to_node[v] for v in d.index])
    return pcs[:, :10], t, ids, d.K10.to_numpy()


def separation(mat, m, n):
    """Average between and within using distinct individuals in equal cells."""
    within = mat.reshape(m, n, m, n).trace(axis1=0, axis2=2).sum()
    between = (mat.sum() - within) / (m*(m-1)*n*n)
    return 1 - within/(m*n*(n-1)*between) if between else np.nan


def balance(reps=500):
    samples = read(RUN/"samples.tsv").set_index("sample")
    x = inputs()
    rows = []
    for sg in "ABD":
        d = x[x.subgenome.eq(sg)].set_index("sample").sort_index()
        a = samples.loc[d.index]
        pcs, t, ids, k = matrices(d, sg)
        a = a[a.keep & a.type.isin(["CL", "LR"])]
        for mode, key, minimum, cap in [
                ("regions", "area_coarse", 25, 50), ("countries", "country", 10, 20),
                ("Europe", "country", 10, 20), ("IPK", "country", 4, 10)]:
            b = a[~a[key].isin(["Unknown", "Unassigned", "No data"])]
            if mode == "Europe":
                b = b[b.area_coarse.eq("Europe")]
            if mode == "IPK":
                b = b[b.study.eq("IPK")]
            counts = pd.crosstab(b[key], b.type).min(axis=1)
            levels = counts[counts >= minimum].index
            m = len(levels)
            n = min(cap, counts[levels].min())
            assert m >= 3
            rng = np.random.default_rng(20261215)
            stats = {}
            for pop in ("LR", "CL"):
                pools = [d.index.get_indexer(b.index[(b.type == pop) & (b[key] == v)]) for v in levels]
                all_idx = np.concatenate(pools)
                node = ids[all_idx]
                coord = pcs[all_idx]
                labels = k[all_idx]
                distances = [cdist(coord, coord, "sqeuclidean"),
                             t.dist(node[:, None], node, weighted=True),
                             np.not_equal.outer(labels, labels)]
                pools = np.split(np.arange(len(node)), np.cumsum(list(map(len, pools)))[:-1])
                draws = [np.concatenate([rng.choice(p, n, replace=False) for p in pools])
                         for _ in range(reps)]
                stats[pop] = np.array([[separation(mat[np.ix_(idx, idx)], m, n)
                                        for mat in distances] for idx in draws])
            for i, method in enumerate(["PC10_squared", "tree", "K10_mismatch"]):
                lr, cl = stats["LR"][:, i], stats["CL"][:, i]
                valid = np.isfinite(lr+cl)
                lr, cl = lr[valid], cl[valid]
                delta = lr-cl
                rows.append((sg, mode, " / ".join(levels), n, method, len(delta), lr.mean(), cl.mean(),
                             delta.mean(), *np.quantile(delta, [.025, .975]), (delta > 0).mean()))
    write(pd.DataFrame(rows, columns=["subgenome", "panel", "levels", "per_cell", "metric",
          "reps", "LR", "CL", "LR_minus_CL", "q025", "q975", "fraction_LR_higher"]),
          RUN/"balance_valid.tsv")


def basis(a):
    u, s, _ = np.linalg.svd(a, full_matrices=False)
    return u[:, s > 1e-8]


def conditional(reps=499):
    """Absolute incremental multivariate R2 after study fixed effects."""
    x = inputs()
    a = read(RUN/"samples.tsv").set_index("sample")
    a = a[a.keep & a.type.isin(["CL", "LR"])]
    rows = []
    for sg in "ABD":
        d = x[x.subgenome.eq(sg)].set_index("sample").sort_index()
        pcs = matrices(d, sg)[0]
        for mode, key, minimum in [("regions", "area_coarse", 25), ("countries", "country", 10),
                                   ("Europe", "country", 10)]:
            b = a[~a[key].isin(["Unknown", "No data", "Unassigned"])]
            if mode == "Europe":
                b = b[b.area_coarse.eq("Europe")]
            counts = pd.crosstab(b[key], b.type).min(axis=1)
            for pop in ["LR", "CL"]:
                g = b[b.type.eq(pop) & b[key].isin(counts[counts >= minimum].index)]
                study = pd.get_dummies(g.study, dtype=float).to_numpy()
                geo = pd.get_dummies(g[key], dtype=float).to_numpy()
                q = basis(study)
                w = basis(geo)
                z = basis(geo - q @ (q.T @ geo))
                assert z.shape[1] == geo.shape[1]-1
                ids = d.index.get_indexer(g.index)
                assert min(ids) >= 0
                for metric, val in [("PC10", pcs[ids]),
                                    ("K10", pd.get_dummies(g[sg], dtype=float).to_numpy())]:
                    y = val-val.mean(0)
                    y /= np.linalg.norm(y)
                    raw = np.linalg.norm(w.T @ y)**2
                    project = np.linalg.norm(q.T @ y)**2
                    extra = np.linalg.norm(z.T @ y)**2
                    assert 0 <= extra <= 1-project+1e-8
                    blocks = [np.flatnonzero(c) for c in study.T]
                    rng = np.random.default_rng(20261215)
                    null = []
                    for _ in range(reps):
                        order = np.arange(len(g))
                        for block in blocks:
                            order[block] = rng.permutation(block)
                        null.append(np.linalg.norm(z.T @ y[order])**2)
                    rows.append([sg, mode, pop, len(g), metric, raw, project, extra,
                                 np.mean(null), (sum(null >= extra)+1)/(reps+1)])
    write(pd.DataFrame(rows, columns=["subgenome", "panel", "pop", "n", "metric",
          "geo_R2", "study_R2", "extra_geo_R2", "null_mean", "p_within_study"]),
          RUN/"conditional.tsv")


def summarize():
    data = read(RUN/"contrasts.tsv")
    samples = read(RUN/"samples.tsv")
    full = read(RUN/"full_K10.tsv")
    pi = read(SAMPLED/"k10.pi.tsv")
    profiles = read(BASE/"38run_east_asia/profiles_exact.tsv")
    groups = []
    for sg in "ABD":
        for k, t in samples[samples[sg].ne("-")].groupby(sg):
            assert len(t) == pi.loc[(pi.subgenome == sg) & (pi.scheme == "original") &
                                    (pi.group == k), "samples"].item()
            a = data[data.subgenome.eq(sg)]
            vs = a[(a.panel == "vs_CL") & (a.group1 == "Cultivar") & (a.group2 == "nonCL_"+k)]
            assert len(vs) == 1 and vs.n1.item() == 1576
            same = a[(a.panel == "by_type") & (a.group1 == "CL_"+k) & (a.group2 == "LR_"+k)]
            row = dict(subgenome=sg, K=k, n=len(t), nLR=t.type.eq("LR").sum(),
                       nCL=t.type.eq("CL").sum(), nOther=t.type.eq("Other").sum())
            for name, v in [("nonCL_vs_CL", vs), ("LR_vs_CL_sameK", same)]:
                for col in ["fst", "pc10", "tree_net"]:
                    row[name+"_"+col] = v[col].item() if len(v) else np.nan
            for key, col in [("classes", LABEL), ("areas", "area_coarse"), ("countries", "country")]:
                row[key] = " | ".join(f"{c} ({n})" for c, n in t[col].value_counts().head(4).items())
            groups.append(row)
    write(pd.DataFrame(groups), RUN/"K10_history.tsv")
    assert len(groups) == 30
    out = []
    for mode in ["area_raw", "area_unique", "country_raw", "country_unique"]:
        for sg in "ABD":
            a = data[(data.panel == mode) & (data.subgenome == sg)]
            sizes = dict(zip(a.group1, a.n1))
            sizes.update(zip(a.group2, a.n2))
            threshold = 25 if mode.startswith("area") else 10
            levels = [k[3:] for k in sizes if k.startswith("CL_") and sizes[k] >= threshold
                      and sizes.get("LR_"+k[3:], 0) >= threshold]
            for i, j in combinations(sorted(levels), 2):
                row = dict(subgenome=sg, panel=mode, location1=i, location2=j)
                for pop in ["LR", "CL"]:
                    t = a[(a.group1 == pop+"_"+i) & (a.group2 == pop+"_"+j)]
                    for col in ["n1", "n2", "fst", "pc10", "tree_net"]:
                        row[pop+"_"+col] = t[col].item()
                out.append(row)
    pairs = pd.DataFrame(out)
    write(pairs, RUN/"matched_geo.tsv")
    a = samples[samples.keep & samples.type.isin(["LR", "CL"])]
    sig = a.groupby(["type", "A", "B", "D", "area_coarse", "country"]).size().reset_index(name="n")
    book = {"Matched_geography": pairs, "K10_history": pd.DataFrame(groups),
            "K10_full": full, "K10_pi": pi, "Classes": profiles,
            "Classes_full": read(REGIONAL), "Unique_signatures": sig}
    for name in ["conditional", "balance_valid", "contrasts", "class_area", "composition",
                 "country", "samples"]:
        book[name] = read(RUN/(name+".tsv"))
    with (RUN/"global_history.xlsx").open("xb") as f, pd.ExcelWriter(f, engine="openpyxl") as w:
        for key, t in book.items():
            t.to_excel(w, sheet_name=key, index=False)
            ws = w.sheets[key]
            ws.freeze_panes = "C2"
            ws.auto_filter.ref = ws.dimensions
            for col in ws.columns:
                width = max(len(str(c.value)) for c in col[:150])
                ws.column_dimensions[col[0].column_letter].width = max(12, min(55, width+2))
