"""Geographic and K10 checks for the East Asian landrace analysis (38run)."""

from itertools import combinations

import numpy as np
import pandas as pd

from evolution_concordance import BASE, CL, LABEL, RUN, indexed, tree, tree_means, write
from genetics.genomics.plink.evolution_diversity import _estimate
from infra.utils.io import load_df_from_tsv as read

EA = "Landrace_EastAsian (LR_EA)"
RAW = BASE / "32run_v4_evolution_evidence/FastTree"
SAMPLED = BASE / "33run_v4_k10_diversity"


def inputs():
    data = read(RAW / "samples.tsv")
    geo = read(BASE / "16run_v3_meta_refresh/info/v3.4dtv.sample.popstruct.meta.tsv")
    data = data.merge(geo[["sample", "location_name"]], on="sample", validate="m:1")
    data["country"] = data.country_name.fillna("Unknown").replace({
        "UnitedStates": "United States", "UnitedKingdom": "United Kingdom",
        "SovietUnion": "USSR"})
    wide = data[data[LABEL].eq(EA)].pivot(index="sample", columns="subgenome", values="K10")
    assert wide.shape == (472, 3) and not wide.isna().any().any()
    signature = wide["A"] + "/" + wide["B"] + "/" + wide["D"]
    data["signature"] = data["sample"].map(signature)
    return data


def assignments(d):
    """Build parallel sensitivity panels without changing the raw labels."""
    ea, cl = d[LABEL].eq(EA), d[LABEL].eq(CL)
    selected = ea | cl
    hard = pd.Series(np.where(ea, "EA_" + d.K10, "Cultivar"), index=d.index).where(selected)
    representative = d[selected & d.N_over_50pct.eq(0)].sort_values("N_pct", kind="stable")
    unique = representative.drop_duplicates([LABEL, "germplasm_id"]).index
    china = d.country.eq("China")
    countries = hard.where(ea | (cl & d.country.ne("Unknown"))).copy()
    countries.loc[cl & china] = "Cultivar_CN"
    countries.loc[cl & ~china & d.country.ne("Unknown")] = "Cultivar_other"
    joint = hard.copy()
    joint.loc[ea] = d.signature[ea].where(d.signature[ea].map(d.signature.value_counts()) >= 5)
    return dict(primary=hard, unique=hard.where(d.index.isin(unique) | d.germplasm_id.isna()),
                confident=hard.where(cl | d.max_q.ge(.7)), country=countries,
                china_only=hard.where(china), joint=joint)


def sampled_pairs(d, sg, panels):
    frames = []
    for i in range(1, 8):
        prefix = SAMPLED / f"chr{i}{sg}.random"
        ids = pd.read_csv(str(prefix)+".fam", sep=r"\s+", header=None)[1]
        assert ids.is_unique and set(ids) == set(d.index)
        with open(str(prefix)+".bim") as f:
            n = sum(1 for _ in f)
        for name, labels in panels.items():
            codes, groups = pd.factorize(labels.loc[ids], sort=True)
            sizes = np.bincount(codes[codes >= 0])
            with open(str(prefix)+".bed", "rb") as raw:
                _, pairs = _estimate(raw, codes, groups, sizes, n)
            pairs["panel"] = name
            pairs["markers"] = n
            frames.append(pairs)
    t = pd.concat(frames).groupby(["panel", "group1", "group2", "n1", "n2"]).sum().reset_index()
    t["subgenome"] = sg
    t["fst"] = t.num / t.sum_dxy.where(t.sum_dxy > 0)
    return t[(t.n1 >= 2) & (t.n2 >= 2)]


def affinity(d, sg, labels, include_regions=True):
    pcs = BASE / "22run_v4_pca/info"
    scores = indexed(pcs / f"{sg}.pca.scores.tsv", d.index)
    eigen = read(pcs / f"{sg}.pca.variance.tsv").set_index("pc")
    coords = scores.to_numpy() * np.sqrt(eigen.loc[scores.columns, "eigenvalue"].to_numpy())
    t = tree(sg, BASE / f"31run_v4_tree_delivery/FastTree/{sg}/full.nwk", d.index.to_numpy())
    region = d[LABEL].str.startswith("Landrace_") & d[LABEL].ne(EA)
    if include_regions:
        labels = labels.mask(region, d[LABEL])
    labels = labels.fillna("Excluded")
    codes, levels = pd.factorize(labels, sort=True)
    between, net, _ = tree_means(t, codes, np.ones(len(d), bool), len(levels))
    center = np.array([coords[codes == k].mean(0) for k in range(len(levels))])
    rows = []
    for i, j in combinations(range(len(levels)), 2):
        if "Excluded" in [levels[i], levels[j]]:
            continue
        delta = center[i] - center[j]
        rows.append((sg, levels[i], levels[j], np.linalg.norm(delta[:10]),
                     np.linalg.norm(delta), between[i, j], net[i, j]))
    return pd.DataFrame(rows, columns=["subgenome", "group1", "group2", "pc10",
                                       "pc20", "tree_between", "tree_net"])


def describe():
    data = inputs()
    ea = data[data[LABEL].eq(EA)]
    write(ea[["sample", "germplasm_id", "germplasm_name", "country", "location_name",
              "study", "subgenome", "K10", "max_q", "confidence_label", "signature"]],
          RUN / "east_asia_samples.tsv")
    write(ea.groupby(["subgenome", "K10", "country", "location_name"], dropna=False)
          .size().reset_index(name="n"), RUN / "locations.tsv")
    write(data.groupby(["subgenome", LABEL, "country", "K10"]).size().reset_index(name="n"),
          RUN / "all_class_geography.tsv")
    write(ea.pivot_table(index=["subgenome", "K10"], columns="study", values="sample",
                         aggfunc="size", fill_value=0).reset_index(), RUN / "study.tsv")
    tables, sensitivities, rows = [], [], []
    for sg in "ABD":
        d = data[data.subgenome == sg].set_index("sample").sort_index()
        panels = assignments(d)
        tables.append(affinity(d, sg, panels["primary"]))
        cl = d[d[LABEL].eq(CL)]
        for k, g in d[d[LABEL].eq(EA)].groupby("K10"):
            rows.append((sg, "EA_"+k, len(g), g.germplasm_id.nunique(), g.max_q.median(),
                         g.max_q.ge(.7).sum(), g.country.eq("China").sum(),
                         g.location_name.notna().sum(), cl.K10.eq(k).sum(), len(cl)))
        sensitivities.append(sampled_pairs(d, sg, panels))
        print(sg, "done", flush=True)
    write(pd.DataFrame(rows, columns=["subgenome", "group2", "n", "accessions", "median_q",
          "confident", "China", "locality_known", "cultivar_same_K", "cultivar_n"]), RUN/"groups.tsv")
    write(pd.concat(tables), RUN/"affinity.tsv")
    write(pd.concat(sensitivities), RUN/"sampled_fst.tsv")


def local_pca():
    """Within-East-Asia PCA and patristic neighbourhoods after accession deduplication."""
    from scipy.spatial.distance import cdist

    data = inputs()
    rows, scores = [], []
    for sg in "ABD":
        d = data[data.subgenome == sg].set_index("sample").sort_index()
        t = tree(sg, BASE / f"31run_v4_tree_delivery/FastTree/{sg}/full.nwk", d.index.to_numpy())
        pcs = read(RUN / f"local_pca/{sg}.eigenvec").set_index("IID")
        eig = np.loadtxt(RUN / f"local_pca/{sg}.eigenval")
        sub = d.loc[pcs.index].copy()
        assert len(sub) == sub.germplasm_id.nunique() == len(eig) == 419 and sub[LABEL].eq(EA).all()
        coords = pcs[[f"PC{i}" for i in range(1, 11)]].to_numpy() * np.sqrt(eig[:10])
        nodes = np.array([t.name_to_node[x] for x in sub.index])
        groups = sub.K10.to_numpy()
        study = sub.study.to_numpy()
        same = groups[:, None] == groups
        for method, distance in [("PCA", cdist(coords, coords)),
                                 ("tree", t.dist(nodes[:, None], nodes, weighted=True))]:
            np.fill_diagonal(distance, np.inf)
            for mode in ("all", "other_study"):
                valid = np.isfinite(distance)
                if mode == "other_study":
                    valid &= study[:, None] != study
                assert valid.sum(1).min() >= 10
                # Give tied neighbours proportional weight at the tenth rank.
                dist = np.where(valid, distance, np.inf)
                boundary = np.partition(dist, 9, axis=1)[:, 9:10]
                close = dist < boundary
                ties = dist == boundary
                weights = close + ties * ((10 - close.sum(1)) / ties.sum(1))[:, None]
                observed = (weights * same).sum(1) / 10
                baseline = (valid & same).sum(1) / valid.sum(1)
                for g in ["All", *sorted(set(groups))]:
                    mask = np.ones(len(groups), bool) if g == "All" else groups == g
                    rows.append((sg, method, mode, g, mask.sum(), baseline[mask].mean(),
                                 observed[mask].mean(), (observed-baseline)[mask].mean()))
        out = sub[["subgenome", "K10", "max_q", "country", "location_name", "study",
                   "germplasm_id", "signature"]].reset_index()
        for i in range(10):
            out[f"PC{i+1}"] = coords[:, i]
        scores.append(out)
        print(sg, 100*eig[:3]/eig.sum(), 100*eig[:10].sum()/eig.sum())
    write(pd.concat(scores), RUN/"local_scores.tsv")
    write(pd.DataFrame(rows, columns=["subgenome", "method", "pool", "K10", "n",
                                      "baseline", "same_in_10", "excess"]), RUN/"neighbors.tsv")


def matched():
    """Control the comparator's ancestry, and contrast regional pools on the random panel."""
    data = inputs()
    result = []
    for sg in "ABD":
        d = data[data.subgenome == sg].set_index("sample").sort_index()
        ea = d[LABEL].eq(EA)
        region = d[LABEL].str.startswith("Landrace_") & ~ea
        labels = ("EA_" + d.K10).where(ea)
        labels.loc[region] = d.loc[region, LABEL]
        cl = d[LABEL].eq(CL)
        labels.loc[cl] = "CL_" + d.loc[cl, "K10"]
        result.append(sampled_pairs(d, sg, {"matched": labels}))
    write(pd.concat(result), RUN/"matched.tsv")


def plot():
    from infra.utils.graph import plot_scatter_with_thresholds

    data = read(RUN/"local_scores.tsv")
    palette = ["#004c6d", "#bf3041", "#ca8014", "#6543a0", "#098870",
               "#2672c1", "#aa5390", "#617530", "#753818", "#5c6073"]
    for sg in "ABD":
        d = data.loc[data.subgenome.eq(sg)].copy()
        eig = np.loadtxt(RUN/f"local_pca/{sg}.eigenval")
        pct = 100 * eig / eig.sum()
        labels = {k: f"{sg}-{k} (n={n})" for k, n in d.K10.value_counts().items()}
        d["cluster"] = d.K10.map(labels)
        path = RUN / f"{sg}.local.png"
        if path.exists():
            raise FileExistsError(path)
        plot_scatter_with_thresholds(
            data=d, x_col="PC1", y_col="PC2", title=f"East Asian landraces  /  Subgenome {sg}",
            filename=str(path), xlabel=f"PC1 ({pct[0]:.1f}%)", ylabel=f"PC2 ({pct[1]:.1f}%)",
            group_col="cluster", hue_order=list(labels.values()),
            hue_palette=dict(zip(labels.values(), palette)), s=34, alpha=.78, id_col="sample")


PREVIOUS = BASE / "36run_v4_evolution_diversity"
REGIONAL = BASE / "37run_evolution_concordance/concordance.tsv"
KEY = ["subgenome", "group1", "group2"]


def profiles():
    """Use the six regional landrace panels as fixed modern comparators."""
    samples = inputs()
    pairs = read(REGIONAL)
    pi = read(PREVIOUS/"evolution.pi.tsv")
    splits = read(RAW/"classes.tsv")
    rows = []
    for (sg, name), t in samples.groupby(["subgenome", LABEL]):
        k = t.K10.value_counts()
        countries = t.country.value_counts()
        r = dict(subgenome=sg, evolution_classified=name, n=len(t),
                 top_K="|".join(k[k.eq(k.max())].index), share=k.max()/len(t),
                 missing=countries.get("Unknown", 0),
                 origins=", ".join(f"{c} {n}" for c, n in
                                   countries.drop("Unknown", errors="ignore").head(3).items()))
        p = pairs.loc[pairs.subgenome.eq(sg) &
                      (pairs.group1.eq(name) | pairs.group2.eq(name))].copy()
        p["other"] = p.group2.where(p.group1.eq(name), p.group1)
        p = p[p.other.str.startswith("Landrace_")]
        for key in ["fst", "pc10", "tree_net"]:
            if p[key].notna().any():
                near = p.nsmallest(1, key).iloc[0]
                r["nearest_"+key] = near.other.split("LR_")[1][: -1]
                r["min_"+key] = near[key]
        rows.append(r)
    split = splits.loc[splits.dimension.eq("evolution") & ~splits.label.str.startswith("unsure"),
                       ["subgenome", "label", "n", "f1", "reproduced"]].rename(columns={"label": LABEL})
    keys = ["subgenome", LABEL]
    tab = pd.DataFrame(rows).merge(pi, on=keys+["n"], validate="1:1", how="left")
    tab = tab.merge(split, on=keys+["n"], how="left", validate="1:1")
    assert tab[LABEL].nunique() == 34
    write(tab, RUN/"profiles_exact.tsv")


def contrast():
    tests = read(RUN/"sampled_fst.tsv")
    matched = read(RUN/"matched.tsv")
    aff = read(RUN/"affinity.tsv")
    out = []
    for g in read(RUN/"groups.tsv").itertuples():
        sg, label = g.subgenome, g.group2
        d = tests.loc[tests.subgenome.eq(sg) & tests.group2.eq(label)]
        row = dict(subgenome=sg, group1="Cultivar", group2=label)
        for a in d[d.group1.str.startswith("Cultivar")].itertuples():
            key = a.group1 if a.panel == "country" else a.panel
            row[key] = a.fst
            row[key+"_nEA"] = a.n2
        m = matched.loc[matched.subgenome.eq(sg)]
        same = m.loc[m.group1.eq(label.replace("EA_", "CL_")) & m.group2.eq(label)]
        if len(same):
            row["matched"] = same.fst.item()
        regs = m.loc[m.group1.eq(label) & m.group2.str.startswith("Landrace_")]
        regs = regs.merge(aff, on=KEY, validate="1:1")
        assert len(regs) == 5
        for key in ["fst", "pc10", "tree_net"]:
            best = regs.nsmallest(1, key).iloc[0]
            row["near_"+key] = best.group2.split("LR_")[1][:-1]
            row["min_"+key] = best[key]
        out.append(row)
    write(pd.DataFrame(out), RUN/"controls.tsv")


def finish():
    counts = []
    root = "/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v4_filtered/variant"
    for sg in "ABD":
        for i in range(1, 8):
            c = f"chr{i}{sg}"
            n = read(f"{root}/{c}.v4_filter.counts.tsv").n_sites_pass.item()
            t = read(RUN/c/"pi.tsv")
            assert t.sites.eq(n).all()
            counts.append(n)
    assert sum(counts) == 1226147466
    pi = read(RUN/"evolution.pi.tsv")
    ref = read(PREVIOUS/"evolution.pi.tsv")
    def cl_h(t, label):
        return t.loc[t[LABEL].eq(label)].sort_values("subgenome").sum_H
    np.testing.assert_allclose(cl_h(pi, "Cultivar"), cl_h(ref, CL), rtol=1e-8)
    pairs = read(RUN/"chromosome_sensitivity.tsv").merge(
        read(RUN/"affinity.tsv"), on=KEY, validate="1:1")
    assert len(pairs) == 145 and pairs.valid_omissions.eq(7).all()
    focus = pairs[pairs.group1.eq("Cultivar")].merge(
        read(RUN/"groups.tsv"), on=["subgenome", "group2"], validate="1:1")
    controls = read(RUN/"controls.tsv").rename(columns={"confident": "confident_fst"})
    focus = focus.merge(controls, on=KEY, validate="1:1")
    assert len(focus) == 28 and focus.n.eq(focus.n2).all()
    write(focus, RUN/"cultivar.tsv")
    all_pairs = read(REGIONAL)
    regions = all_pairs[all_pairs.group1.str.startswith("Landrace_") &
                        all_pairs.group2.str.startswith("Landrace_")]
    assert len(regions) == 45
    tables = {"Cultivar": focus, "EA_pairs": pairs[pairs.group1.ne("Cultivar")],
              "EA_pi": pi, "Classes": read(RUN/"profiles_exact.tsv"), "Regional": regions,
              "All_pairs": all_pairs}
    for key in ["signatures", "shared", "balanced", "corridor", "neighbors", "sampled_fst",
                "matched", "affinity", "locations",
                "study", "east_asia_samples", "local_scores", "all_class_geography"]:
        tables[key] = read(RUN/f"{key}.tsv")
    with (RUN/"east_asia.xlsx").open("xb") as f, pd.ExcelWriter(f, engine="openpyxl") as x:
        for name, df in tables.items():
            df.to_excel(x, sheet_name=name, index=False)
            sheet = x.sheets[name]
            sheet.freeze_panes = "C2"
            sheet.auto_filter.ref = sheet.dimensions
            for col in sheet.columns:
                width = max(len(str(c.value)) for c in col[:200])
                sheet.column_dimensions[col[0].column_letter].width = min(45, max(12, width+2))


def corridor():
    """Compare EA with country panels within WA and CSA and named Asian classes."""
    data = inputs()
    out = []
    for sg in "ABD":
        d = data[data.subgenome == sg].set_index("sample").sort_index()
        area = d[LABEL].str.extract(r"\(LR_(CSA|WA)\)", expand=False)
        country = area + "_" + d.country
        refs = country.where(country.map(country.value_counts()).ge(10))
        named = d[LABEL].isin(["Indian dwarf wheat", "Tibetan semi-wild",
                               "Xinjiang wheat", "Yunan wheat"])
        refs.loc[named] = d.loc[named, LABEL]
        ea = d[LABEL].eq(EA)
        labels = refs.mask(ea, "EA_"+d.K10)
        panels = {"by_K": labels, "all_EA": refs.mask(ea, "EA_all"),
                  "China": refs.mask(ea & d.country.eq("China"), "EA_China")}
        pairs = sampled_pairs(d, sg, panels)
        for name, panel in panels.items():
            tab = affinity(d, sg, panel, include_regions=False)
            out.append(pairs[pairs.panel.eq(name)].merge(tab, on=KEY, validate="1:1"))
    write(pd.concat(out), RUN/"corridor.tsv")


def balanced(reps=500):
    """Stability of nearest landrace panel under balanced accession subsampling."""
    data = inputs()
    rows = []
    for sg in "ABD":
        d = data[data.subgenome == sg].set_index("sample").sort_index()
        t = tree(sg, BASE / f"31run_v4_tree_delivery/FastTree/{sg}/full.nwk", d.index.to_numpy())
        pcs = BASE / "22run_v4_pca/info"
        scores = indexed(pcs / f"{sg}.pca.scores.tsv", d.index)
        eigen = read(pcs / f"{sg}.pca.variance.tsv").set_index("pc")
        coords = scores.to_numpy() * np.sqrt(eigen.loc[scores.columns, "eigenvalue"].to_numpy())
        region = d[LABEL].str.extract(r"\(LR_(\w+)\)", expand=False)
        country = (region+"_"+d.country).where(region.isin(["CSA", "WA"]))
        country = country.where(country.map(country.value_counts()).ge(10))
        eligible = d[region.notna() & d.germplasm_id.notna() & d.N_over_50pct.eq(0)]
        ids = eligible.sort_values("N_pct", kind="stable").drop_duplicates("germplasm_id").index
        tip_ids = np.array([t.name_to_node[x] for x in d.index])
        rng = np.random.default_rng(20261215)
        for panel, labels, cap in [("region", region, 50), ("country", country, 15)]:
            ref = labels.loc[ids].dropna()
            ref = ref.loc[~ref.eq("EA")]
            pools = {k: d.index.get_indexer(g.index) for k, g in ref.groupby(ref)}
            assert len(pools) == (5 if panel == "region" else 9)
            for key in ["All", *{"A": ["C5", "C4"], "B": ["C5", "C9", "C7"],
                                 "D": ["C6", "C4"]}[sg]]:
                query = d.loc[ids]
                query = query[query[LABEL].eq(EA)]
                if key != "All":
                    query = query[query.K10.eq(key)]
                groups = {"EA": d.index.get_indexer(query.index), **pools}
                size = min(cap, min(map(len, groups.values())))
                assert size >= 5
                means, within, nodes = {}, {}, {}
                for k, pool in groups.items():
                    draws = np.array([rng.choice(pool, size, replace=False) for _ in range(reps)])
                    means[k] = coords[draws, :10].mean(1)
                    nodes[k] = tip_ids[draws]
                    dist = t.dist(nodes[k][:, :, None], nodes[k][:, None, :], weighted=True)
                    within[k] = dist.sum((1, 2)) / (size * (size-1))
                pc, net = [], []
                for k in pools:
                    pc.append(np.linalg.norm(means["EA"] - means[k], axis=1))
                    dist = t.dist(nodes["EA"][:, :, None], nodes[k][:, None, :], weighted=True)
                    net.append(dist.mean((1, 2)) - (within["EA"] + within[k])/2)
                for method, values in [("pc10", pc), ("tree_net", net)]:
                    a = np.array(values)
                    assert np.isfinite(a).all()
                    wins = a == a.min(axis=0)
                    rates = (wins / wins.sum(axis=0)).mean(axis=1)
                    for k, rate in zip(pools, rates):
                        rows.append((sg, panel, key, len(query), k, len(pools[k]), size,
                                     method, reps, rate))
    write(pd.DataFrame(rows, columns=["subgenome", "panel", "K10", "nEA", "ref", "nRef",
                                    "per_group", "method", "reps", "nearest_share"]),
          RUN/"balanced.tsv")


def shared():
    """Test the same three-panel combination in both populations."""
    data = inputs()
    t = data[data[LABEL].isin([EA, CL])].copy()
    wide = t.pivot(index="sample", columns="subgenome", values="K10")
    signature = wide.A + "/" + wide.B + "/" + wide.D
    t["signature"] = t["sample"].map(signature)
    t["min_q"] = t.groupby("sample").max_q.transform("min")
    t["avg_N"] = t.groupby("sample").N_pct.transform("mean")
    t["pop"] = np.where(t[LABEL].eq(EA), "EA", "CL")
    sample = t[t.subgenome.eq("A")].copy().sort_values(["avg_N", "sample"])
    sample["unique_id"] = ~sample.duplicated(["pop", "germplasm_id"]) | sample.germplasm_id.isna()
    write(sample[["sample", "germplasm_id", "germplasm_name", "pop", "signature",
                  "country", "study", "avg_N", "min_q", "unique_id"]], RUN/"signatures.tsv")
    ids = sample.loc[sample.unique_id, "sample"]
    combos = sample.groupby(["signature", "pop"]).size().unstack(fill_value=0)
    combos = combos[combos.min(axis=1) >= 5].index
    rows = []
    for sg in "ABD":
        d = data[data.subgenome == sg].set_index("sample").sort_index()
        u = t[t.subgenome == sg].set_index("sample").reindex(d.index)
        label = u["pop"] + "_" + u.signature.where(u.signature.isin(combos), "rest")
        panels = {"all": label, "dedup": label.where(label.index.isin(ids)),
                  "china": label.where(d.country.eq("China"))}
        pairs = sampled_pairs(d, sg, panels)
        for name, labels in panels.items():
            tab = affinity(d, sg, labels, include_regions=False)
            rows.append(pairs[pairs.panel.eq(name)].merge(tab, on=KEY, validate="1:1"))
    write(pd.concat(rows), RUN/"shared.tsv")
