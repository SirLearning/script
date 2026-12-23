"""Compare raw evolution classes across the 36run Fst, PCA and FastTree panels."""

import json
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr

from v4_evolution_evidence import BASE, RUN, indexed, load_df_from_tsv, require, tree, write

CL = "Cultivar (CL)"
LABEL = "evolution_classified"


def tree_means(t, codes, keep, size):
    """Sum branch lengths weighted by probability of crossing the split."""
    counts = np.zeros((t.n_nodes, size))
    for i, name in enumerate(t.names):
        if keep[i]:
            counts[t.name_to_node[name], codes[i]] = 1
    for node in range(t.n_nodes - 1, 0, -1):
        counts[t.parent[node]] += counts[node]
    n = counts[0].copy()
    q = counts / np.maximum(n, 1)
    one = t.edge_len @ q
    mean = one[:, None] + one - 2 * (q.T * t.edge_len) @ q
    # Exclude self-pairs when estimating within-group variation.
    within = mean.diagonal() * n / np.where(n > 1, n - 1, np.nan)
    net = mean - (within[:, None] + within) / 2
    return mean, net, within


def panel(s, meta, pairs):
    frame = meta.loc[meta.subgenome == s].set_index("sample").sort_index()
    ids = frame.index.to_numpy()
    require(frame.index.is_unique and frame[LABEL].notna().all(), s)
    folder = BASE / "31run_v4_tree_delivery/FastTree" / s
    qc = indexed(folder / "samples.tsv", ids)
    pcdir = BASE / "22run_v4_pca/info"
    pc = indexed(pcdir / f"{s}.pca.scores.tsv", ids)
    eig = load_df_from_tsv(pcdir / f"{s}.pca.variance.tsv").set_index("pc").loc[pc.columns]
    np.testing.assert_allclose(frame[pc.columns], pc, rtol=1e-5, atol=1e-10)
    coords = pc.to_numpy() * np.sqrt(eig.eigenvalue.to_numpy())
    t = tree(s, folder / "full.nwk", ids)
    require(not t.edge_missing.any() and t.edge_len.min() >= 0, "Invalid tree lengths")
    for i in range(1, 8):
        fam = BASE / "36run_v4_evolution_diversity" / f"chr{i}{s}" / f"chr{i}{s}.fam"
        np.testing.assert_array_equal(np.sort(pd.read_csv(fam, sep=r"\s+", header=None)[1]), ids)
    codes, names = pd.factorize(frame[LABEL], sort=True)
    n = np.bincount(codes)
    a = pairs.loc[pairs.subgenome == s].copy()
    x, y = (names.get_indexer(a[col]) for col in ("group1", "group2"))
    require((x >= 0).all() and (y >= 0).all(), s)
    np.testing.assert_array_equal(n[x], a.n1)
    np.testing.assert_array_equal(n[y], a.n2)
    require(set(zip(x, y)) == set(combinations(np.flatnonzero(n >= 2), 2)), s)
    # Sensitivity subset follows 32run: one low-missing representative per accession.
    eligible = qc.N_over_50pct.eq(0)
    acc = frame.germplasm_id.fillna(frame.index.to_series())
    selected = qc[eligible].sort_values("N_pct", kind="stable").index
    dedup = frame.index.isin(selected[~acc.loc[selected].duplicated()])
    for mask, tag in [(np.ones(len(ids), bool), ""), (dedup, "_qc")]:
        mean, net, within = tree_means(t, codes, mask, len(n))
        size = np.bincount(codes[mask], minlength=len(n))
        centers = np.array([coords[(codes == k) & mask].mean(0) if size[k]
                            else np.full(coords.shape[1], np.nan) for k in range(len(n))])
        for k in [2, 10, 20]:
            a[f"pc{k}{tag}"] = cdist(centers[:, :k], centers[:, :k])[x, y]
        a["tree_between" + tag] = mean[x, y]
        a["tree_net" + tag] = net[x, y]
        if tag:
            a["n1_qc"], a["n2_qc"] = size[x], size[y]
            a.loc[(size[x] < 2) | (size[y] < 2), a.columns.str.endswith("_qc") &
                  ~a.columns.str.startswith("n")] = np.nan
        else:
            a["tree_within1"], a["tree_within2"] = within[x], within[y]
            # Validate the edge-sum approach against direct tip-to-tip distances.
            nodes = np.array([t.name_to_node[z] for z in ids])
            for u, v in [(CL, "Landrace_EastAsian (LR_EA)"), (CL, CL)]:
                i, j = names.get_loc(u), names.get_loc(v)
                left, right = nodes[codes == i], nodes[codes == j]
                total = sum(t.dist(block[:, None], right, weighted=True).sum()
                            for block in np.array_split(left, 32))
                np.testing.assert_allclose(total / (len(left) * (len(right) - (i == j))),
                                           within[i] if i == j else mean[i, j], atol=1e-10)
    clean = ~names.str.startswith(("unsure", "corrected", "Other hexaploids")) & (n >= 10)
    regional = names.str.startswith("Landrace_") | (names == CL)
    a["main"] = clean[x] & clean[y]
    a["regional"] = regional[x] & regional[y]
    stats = []
    for subset, chosen in [("main", a.main), ("regional", a.regional), ("all", a.fst.notna())]:
        z = a.loc[chosen]
        for metric in ["pc2", "pc10", "pc20", "tree_between", "tree_net", "pc10_qc", "tree_net_qc"]:
            b = z.dropna(subset=[metric, "fst"])
            stats.append((s, subset, metric, len(b), spearmanr(b.fst, b[metric]).statistic,
                          spearmanr(b.dxy_physical, b[metric]).statistic))
    # Store only coordinates, group codes and tree layout for the offline viewer.
    leaf = {name: k for k, name in enumerate(t.leaf_names)}
    tips = [t.name_to_node[name] for name in ids]
    data = dict(labels=names.tolist(), counts=n.tolist(), codes=codes.tolist(),
                pc=coords[:, :10].round(7).tolist(), variance=eig.variance_pct.round(3).tolist(),
                tip=tips, parent=t.parent, length=t.edge_len.tolist(),
                order=[leaf[name] for name in ids],
                pairs=[[int(i), int(j), *r] for i, j, r in zip(x, y, a[
                    ["fst", "dxy_physical", "pc10", "tree_between", "tree_net"]].values.tolist())])
    print(s, len(ids), int(dedup.sum()), len(a), eig.variance_pct.iloc[:2].sum(), flush=True)
    return a, stats, data


def analyze():
    meta = load_df_from_tsv(BASE / "32run_v4_evolution_evidence/FastTree/samples.tsv")
    pairs = load_df_from_tsv(BASE / "36run_v4_evolution_diversity/chromosome_sensitivity.tsv")
    rows, stats, payload = [], [], {}
    for s in "ABD":
        a, corr, payload[s] = panel(s, meta, pairs)
        rows.append(a)
        stats.extend(corr)
    with (RUN / "viewer.json").open("x") as f:
        json.dump(payload, f, allow_nan=False, separators=(",", ":"))
    write(pd.concat(rows), RUN / "concordance.tsv")
    write(pd.DataFrame(stats, columns=["panel", "subset", "metric", "pairs", "rho_fst", "rho_dxy"]),
          RUN / "correlations.tsv")
    build_viewer()
    workbook()


def workbook():
    """Join the existing best-split results only for identical class memberships."""
    from openpyxl import load_workbook
    from openpyxl.styles import Font, PatternFill

    folder = BASE / "32run_v4_evolution_evidence/FastTree"
    meta = load_df_from_tsv(folder / "samples.tsv")
    split = load_df_from_tsv(folder / "classes.tsv")
    groups = load_df_from_tsv(BASE / "36run_v4_evolution_diversity/evolution.pi.tsv")
    mask = (split.dimension == "evolution") & ~split.label.str.startswith("unsure")
    split = split.loc[mask, ["subgenome", "label", "n", "side_n", "shared", "precision",
                             "recall", "f1", "support", "reproduced"]]
    for row in split.itertuples():
        sg = meta[meta.subgenome == row.subgenome]
        require((sg.label.eq(row.label) == sg[LABEL].eq(row.label)).all(), row.label)
    groups = groups.merge(split.rename(columns={"label": LABEL}), how="left",
                          on=["subgenome", LABEL, "n"], validate="1:1")
    pairs = load_df_from_tsv(RUN / "concordance.tsv")
    focus = pairs.loc[pairs.regional & pairs.group1.eq(CL),
                      ["subgenome", "group2", "n2", "fst", "dxy_physical", "pc10", "pc20",
                       "tree_between", "tree_net", "pc10_qc", "tree_net_qc"]]
    guide = pd.DataFrame([
        ("Scope", "A, B and D each use their own sample set. Compare distances within panels."),
        ("Fst and Dxy", "36run original v4_filtered SNPs. Hudson ratio of sums. Dxy uses physical bp."),
        ("PC10", "Distance between group means on the first ten eigenvalue-scaled axes of the common LD-pruned panel."),
        ("Tree", "Mean FastTree path length on 4DTv markers. Net subtracts half the sum of the two within-group means."),
        ("QC", "PC and tree distances only. Exclude high N and keep one low-N representative per germplasm ID."),
        ("Main", "At least ten samples per class. Exclude unsure, corrected and Other hexaploids."),
        ("Regional", "Cultivar and six regional landrace groups. Rho is descriptive because pairs share groups."),
        ("Tree splits", "Best unrooted split by F1 in 32run. Shared counts class members on the selected side."),
        ("Reproduced", "The exact split also occurs in the alternative 17run tree. Unsure labels have no matched split."),
    ], columns=["Field", "Meaning"])
    sheets = {"Guide": guide, "Cultivar": focus.sort_values(["subgenome", "fst"], ascending=[True, False]),
              "Correlations": load_df_from_tsv(RUN / "correlations.tsv"),
              "Classes": groups, "Pairs": pairs}
    path = RUN / "evolution_comparison.xlsx"
    require(not path.exists(), path)
    with pd.ExcelWriter(path, engine="openpyxl") as writer:
        for name, table in sheets.items():
            table.to_excel(writer, sheet_name=name, index=False)
            sheet = writer.sheets[name]
            sheet.freeze_panes = "B2" if name == "Guide" else "C2"
            sheet.auto_filter.ref = sheet.dimensions
            for col in sheet.columns:
                sheet.column_dimensions[col[0].column_letter].width = max(
                    15, max(len(str(c.value)) for c in col) + 3)
                col[0].fill = PatternFill("solid", fgColor="163B40")
                col[0].font = Font(bold=True, color="FFFFFF")
                for cell in col[1:]:
                    if isinstance(cell.value, float):
                        cell.number_format = "0.000000"
    check = load_workbook(path, read_only=True)
    require([check[name].max_row - 1 for name in sheets] == [9, 18, 63, 87, 1060], "Workbook rows")
    check.close()


def build_viewer():
    template = Path(__file__).with_name("evolution_comparison.html").read_text()
    data = (RUN / "viewer.json").read_text().replace("<", r"\u003c")
    with (RUN / "comparison.html").open("x") as out:
        out.write(template.replace("EVOLUTION_DATA", data))
