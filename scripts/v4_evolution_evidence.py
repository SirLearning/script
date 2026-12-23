"""Describe v4 label concordance using held-out neighbours and unrooted splits."""

import argparse
import csv
import fcntl
import hashlib
import json
import sys
import time
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

RUN = Path.cwd()
BASE = RUN.parent
sys.path[:0] = [str(Path(__file__).resolve().parents[1] / "src/python"),
                str(BASE / "25run_v4_tree_quality")]
from genetics.genomics.population.palettes import normalize_evolution_level  # noqa: E402
from infra.utils.io import load_df_from_tsv, save_df_to_tsv  # noqa: E402
from tree_quality_analysis import TreeData  # noqa: E402


def require(test, msg):
    if not test:
        raise ValueError(msg)


def write(frame, path):
    require(not path.exists(), path)
    save_df_to_tsv(frame.reset_index(drop=True), str(path), float_format="%.7g")


def indexed(path, names=None):
    tab = load_df_from_tsv(str(path)).set_index("sample")
    require(tab.index.is_unique, f"Duplicate IID in {path}")
    if names is not None:
        require(set(tab.index) == set(names), f"IID mismatch in {path}")
        return tab.loc[names]
    return tab.sort_index()


def tree(s, path, names):
    t = TreeData(s, dict(tree_id=path.name, path=path, support_type="numeric",
                         role="reference", label=path.name))
    require(not t.duplicate_names and t.names == list(names), path)
    return t


def distances(t):
    """Tree edges between every pair, using contiguous intervals in traversal order."""
    count = len(t.names)
    d = np.zeros((count, count), dtype=np.int16)
    spans = {}
    end = count
    for i in reversed(range(t.n_nodes)):
        if t.is_leaf[i]:
            spans[i] = (end - 1, end)
            end -= 1
        else:
            children = t.child_idx[i]
            a = spans[children[0]][0]
            for child in children[1:]:
                b, c = spans[child]
                d[a:b, b:c] = d[b:c, a:b] = t.depth[i]
            spans[i] = (a, spans[children[-1]][1])
    order = np.argsort(t.leaf_names)
    depth = t.depth[[t.name_to_node[n] for n in t.names]]
    dist = depth[:, None] + depth - 2 * d[np.ix_(order, order)]
    np.fill_diagonal(dist, 0)
    ix = np.random.default_rng(1412).integers(count, size=(2, 1000))
    nodes = np.array([t.name_to_node[n] for n in t.names])
    require(np.array_equal(dist[tuple(ix)], t.dist(*nodes[ix])), "Tree distance check")
    return dist


def neighbours(data, refs, labels, ids, names, method, studies=None):
    """Give equal fractional votes to all ties at rank 15. Exclude the same accession."""
    levels, codes = np.unique(labels[refs], return_inverse=True)
    codes = codes.ravel()
    n = len(names)
    rows = []
    k = 15
    for start in range(0, n, 128):
        block = slice(start, start + 128)
        if method == "tree":
            dist = data[block][:, refs].astype(float)
        else:
            dist = cdist(data[block], data[refs])
        dist[ids[block, None] == ids[refs]] = np.inf
        if studies is not None:
            dist[studies[block, None] == studies[refs]] = np.inf
        for i, values in enumerate(dist, start):
            bound = np.partition(values, k - 1)[k - 1]
            require(np.isfinite(bound), "Insufficient unrelated references")
            take = np.flatnonzero(values <= bound)
            tie = values[take] == bound
            weights = np.ones(len(take))
            weights[tie] = (k - (~tie).sum()) / tie.sum()
            votes = np.bincount(codes[take], weights, minlength=len(levels)) / k
            winners = np.flatnonzero(np.isclose(votes, votes.max()))
            top = levels[winners[0]] if len(winners) == 1 else "tie"
            order = take[np.argsort(values[take], kind="stable")[:5]]
            require(ids[i] not in ids[refs[take]] and abs(votes.sum()-1) < 1e-8, "Self vote")
            rows.append([top, votes.max(), votes[levels == labels[i]].sum()
                         if labels[i] in levels else np.nan,
                         ",".join(names[refs[order]]), len(take), bound])
    return pd.DataFrame(rows, index=names, columns=[method + "_" + col for col in
                        ["top", "share", "own", "nearest5", "voters", "radius"]])


def masks(values):
    groups = {}
    for i, label in enumerate(values):
        groups[label] = groups.get(label, 0) | (1 << i)
    return groups


def splits(t, second, frame, scale):
    """Best unrooted edge in either orientation. All tips count in the denominator."""
    records, large = [], []
    classes = masks(frame.label)
    for field, groups in [("evolution", classes), ("ploidy", masks(frame.ploidy_classified))]:
        for label, group in groups.items():
            n = group.bit_count()
            best = (-1,)
            for key, v in t.splits.items():
                size = key.bit_count()
                hit = (key & group).bit_count()
                for side, tp, length in ((key, hit, size), (t.full_mask ^ key, n-hit, len(frame)-size)):
                    f1 = 2 * tp / (n + length)
                    if f1 > best[0]:
                        best = f1, tp, length, key, side, v
            f1, tp, length, key, side, v = best
            support = v["support"]
            records.append(dict(dimension=field, label=label, n=n, side_n=length, shared=tp,
                                precision=tp/length, recall=tp/n, f1=f1, node=v["node"],
                                support=support, reproduced=key in second.splits,
                                side_example=t.names[(side & -side).bit_length()-1]))
    for key, v in t.splits.items():
        if v["size"] < 100:
            continue
        side = key if key.bit_count() == v["size"] else t.full_mask ^ key
        counts = sorted([((side & g).bit_count(), name) for name, g in classes.items()], reverse=True)
        large.append(dict(node=v["node"], n=v["size"], support=v["support"],
                          strong=v["support"] >= .95*scale and t.edge_len[v["node"]] > 0,
                          reproduced=key in second.splits, dominant=counts[0][1],
                          dominant_share=counts[0][0]/v["size"],
                          composition=" | ".join(f"{label}={num}" for num, label in counts if num)))
    return pd.DataFrame(records), pd.DataFrame(large)


def analyze(s, source, study, meta):
    delivery = BASE / "31run_v4_tree_delivery"
    folder = delivery / source / s
    require((folder / "SHA256SUMS").is_file(), f"Pending {s}")
    qc = indexed(folder / "samples.tsv")
    names = qc.index.to_numpy()
    info = BASE / "20run_v4_composites/info"
    pcdir = BASE / "22run_v4_pca/info"
    pcs = indexed(pcdir / f"{s}.pca.scores.tsv", names)
    eig = load_df_from_tsv(str(pcdir / f"{s}.pca.variance.tsv")).set_index("pc")
    coords = pcs.to_numpy() * np.sqrt(eig.loc[pcs.columns, "eigenvalue"].to_numpy())
    frame = meta.loc[names, ["evolution_classified", "ploidy_classified", "germplasm_id",
                             "germplasm_name", "country_name", "biological_status"]].copy()
    frame["label"] = frame.evolution_classified.map(normalize_evolution_level).fillna("unsure")
    cohort = study.loc[study.subgenome == s].set_index("sample")
    require(cohort.index.is_unique and set(cohort.index) == set(names), f"Study mismatch {s}")
    frame["study"] = cohort.loc[names, "study"]
    frame["subgenome"] = s
    frame = frame.join(qc).join(pcs)
    ids = frame.germplasm_id.fillna(frame.index.to_series()).to_numpy()
    labels = frame.label.to_numpy()
    known = ~frame.label.str.match(r"^(unsure|corrected |Other hexaploids)")
    frame["reference_label"] = known
    eligible = frame[known & (frame.N_over_50pct == 0)].sort_values("N_pct", kind="stable")
    refs = frame.index.get_indexer(eligible.drop_duplicates("germplasm_id").index)
    require(len(set(ids[refs])) == len(refs) and np.isfinite(coords).all(), s)
    frame["ref_n"] = frame.label.map(frame.iloc[refs].label.value_counts()).fillna(0).astype(int)
    t = tree(s, folder / "full.nwk", names)
    compare = (BASE / f"17run_v4_nj_4dtv_tree/trees/{s}/{s}.ml20k.nwk"
               if source == "FastTree" else delivery / f"FastTree/{s}/full.nwk")
    second = tree(s, compare, names)
    groups, branches = splits(t, second, frame, 1 if source == "FastTree" else 100)
    for k in [10, 5]:
        q = indexed(info / f"{s}.common.admixture.k{k}.Q.tsv", names)
        require(np.allclose(q.sum(axis=1), 1, atol=.0001) and (q >= 0).all().all(), "Q invalid")
        if k == 10:
            require(np.allclose(q.max(axis=1), qc.max_q, atol=.0001), "Q mismatch")
            frame = frame.join(q)
        frame = frame.join(neighbours(np.sqrt(q.to_numpy()), refs, labels, ids, names, f"q{k}"))
    for n in [10, 20]:
        frame = frame.join(neighbours(coords[:, :n], refs, labels, ids, names, f"pc{n}"))
    frame = frame.join(neighbours(distances(t), refs, labels, ids, names, "tree"))
    agree = ((frame.pc10_top == frame.q10_top) & (frame.pc10_share >= .6)
             & (frame.q10_share >= .6) & (frame.pc10_top != "tie"))
    frame["candidate"] = frame.pc10_top.where(agree, "")
    frame["sensitivity"] = agree & (frame.pc20_top == frame.candidate) & (frame.q5_top == frame.candidate)
    frame["tree_agrees"] = agree & (frame.tree_top == frame.candidate) & (frame.tree_share >= .6)
    frame["status"] = np.select(
        [frame.N_over_50pct == 1, ~agree, ~known, frame.ref_n < 16, frame.candidate == frame.label],
        ["high_N", "unresolved", "unclassified_hint", "small_reference", "consistent"],
        default="review")
    frame["priority"] = (frame.status == "review") & frame.sensitivity & frame.tree_agrees
    for tab in [groups, branches]:
        tab.insert(0, "subgenome", s)
    rates = frame.groupby("label").agg(
        ref_n=("ref_n", "first"), pc_same=("pc10_own", "mean"), q_same=("q10_own", "mean"),
        tree_same=("tree_own", "mean"), consistent=("status", lambda x: (x=="consistent").sum()),
        review=("status", lambda x: (x=="review").sum()), priority=("priority", "sum"))
    groups = groups.join(rates, on="label")
    print(s, len(frame), len(refs), frame.status.value_counts().to_dict(), flush=True)
    frame.index.name = "sample"
    return frame.reset_index(), groups, branches


def follow_up(source):
    folder = RUN / source
    raw = load_df_from_tsv(str(folder / "samples.tsv"))
    classes = load_df_from_tsv(str(folder / "classes.tsv"))
    export = BASE.parent / "00data/07germplasm/anno_merged_layer2_germplasm.json"
    records = json.loads(export.read_text())["germplasms"]
    truth = {r["merged_taxon"]: a["value"] for r in records
             for a in (r["germplasm"] or {}).get("attribute_values", [])
             if a["attribute_name"] == "evolution_classified"}
    require(raw["sample"].map(truth).equals(raw.evolution_classified), "Metadata version mismatch")
    blocks = []
    for s in "ABD":
        f = raw[raw.subgenome == s].set_index("sample").sort_index()
        names = f.index.to_numpy()
        ids = f.germplasm_id.fillna(f.index.to_series()).to_numpy()
        labels = f.label.to_numpy()
        eligible = f[f.reference_label & (f.N_over_50pct == 0)].sort_values("N_pct", kind="stable")
        refs = f.index.get_indexer(eligible.drop_duplicates("germplasm_id").index)
        study = f.study.to_numpy()
        pcdir = BASE / "22run_v4_pca/info"
        pcs = indexed(pcdir / f"{s}.pca.scores.tsv", names).iloc[:, :10]
        eig = load_df_from_tsv(str(pcdir / f"{s}.pca.variance.tsv")).set_index("pc")
        pc = pcs.to_numpy() * np.sqrt(eig.loc[pcs.columns, "eigenvalue"].to_numpy())
        q = np.sqrt(f[[f"Q{i}" for i in range(1,11)]].to_numpy())
        ploidy = f.ploidy_classified.str.split(" ").str[0].to_numpy()
        for method, data in [("pc", pc), ("q", q)]:
            ext = neighbours(data, refs, labels, ids, names, method, study)
            f["external_"+method] = ext[method+"_top"]
            f["external_"+method+"_share"] = ext[method+"_share"]
            f["external_"+method+"_nearest5"] = ext[method+"_nearest5"]
            lookup = dict(zip(names, ploidy))
            f[method+"_hexaploid_fraction5"] = [
                sum(lookup[x]=="AABBDD" for x in nn.split(","))/5
                for nn in f[method+"10_nearest5"]]
        f["external_agrees"] = ((f.external_pc == f.candidate) & (f.external_q == f.candidate)
                                & (f.external_pc_share >= .6) & (f.external_q_share >= .6))
        f["strong_review"] = f.priority & f.external_agrees
        t = tree(s, BASE / f"31run_v4_tree_delivery/{source}/{s}/full.nwk", names)
        branch = classes[(classes.subgenome == s) & (classes.label == "AABBDD")].iloc[0]
        key, = [k for k,v in t.splits.items() if v["node"] == branch.node]
        if not key & (1 << t.name_rank[branch.side_example]):
            key ^= t.full_mask
        f["in_hexaploid_branch"] = [bool(key & (1<<i)) for i in range(len(f))]
        f["boundary"] = f.in_hexaploid_branch != (ploidy == "AABBDD")
        require(f.boundary.sum() == branch.n + branch.side_n - 2*branch.shared, "Boundary mismatch")
        low = f[["pc_hexaploid_fraction5","q_hexaploid_fraction5"]].max(axis=1) <= .2
        high = f[["pc_hexaploid_fraction5","q_hexaploid_fraction5"]].min(axis=1) >= .8
        f["boundary_evidence"] = np.select(
            [~f.boundary, f.N_over_50pct == 1, (high & f.in_hexaploid_branch) | (low & ~f.in_hexaploid_branch),
             low | high], ["inside_expected", "high_N", "near_tree_side", "near_recorded_ploidy"],
            default="mixed")
        print(s, f.boundary_evidence.value_counts().to_dict(), int(f.strong_review.sum()), flush=True)
        blocks.append(f.reset_index())
    full = pd.concat(blocks, ignore_index=True)
    roll = []
    for sample, rows in full.groupby("sample", sort=True):
        r = rows.iloc[0]
        calls = rows.candidate.dropna().unique()
        strong = rows[rows.strong_review]
        supported = rows[rows.external_agrees & rows.sensitivity & rows.tree_agrees
                         & (rows.N_over_50pct == 0)]
        roll.append(dict(sample=sample, label=r.label, name=r.germplasm_name, study=r.study,
                         available="".join(rows.subgenome), candidates=" | ".join(calls),
                         primary_votes=rows.candidate.count(), review_sg="".join(strong.subgenome),
                         corroborated_sg="".join(supported.subgenome),
                         boundary_sg="".join(rows.loc[rows.boundary, "subgenome"]),
                         same_alternative_all_three=len(strong)==3 and len(calls)==1,
                         unsure_three=r.label=="unsure" and len(supported)==3 and len(calls)==1))
    summary = pd.DataFrame(roll)
    print("Three-way review and unsure", summary.same_alternative_all_three.sum(), summary.unsure_three.sum())
    write(full, folder / "evidence.tsv")
    write(full[full.boundary], folder / "boundary.tsv")
    write(summary, folder / "overview.tsv")
    write(summary[summary.same_alternative_all_three], folder / "priority.tsv")
    write(summary[summary.unsure_three], folder / "unsure.tsv")


def structure_first(source):
    """Keep the tree out of the decision to flag an accession for review."""
    folder = RUN / source
    with (folder / "evidence.tsv").open() as handle:
        by_sample = {}
        for row in csv.DictReader(handle, delimiter="\t"):
            by_sample.setdefault(row["sample"], []).append(row)
    rows = []
    for sample, group in sorted(by_sample.items()):
        first = group[0]
        chosen = [r for r in group if r["external_agrees"] == r["sensitivity"] == "True"
                  and r["status"] != "high_N"]
        hints = sorted({r["candidate"] for r in chosen})
        outcome = "limited"
        if len(hints) > 1:
            outcome = "discordant"
        elif len(chosen) == len(group):
            outcome = chosen[0]["status"]
        elif not chosen:
            outcome = "unresolved"
        evidence = dict(sample=sample, label=first["label"], status=outcome,
                        name=first["germplasm_name"], study=first["study"],
                        country=first["country_name"], germplasm_id=first["germplasm_id"],
                        ploidy=first["ploidy_classified"], available="".join(r["subgenome"] for r in group),
                        primary_sg="".join(r["subgenome"] for r in chosen),
                        primary_labels=" | ".join(hints),
                        tree_agrees_sg="".join(r["subgenome"] for r in chosen if r["tree_agrees"]=="True"),
                        high_N_sg="".join(r["subgenome"] for r in group if r["status"]=="high_N"))
        for r in group:
            for field in ("pc10_top","pc10_share","q10_top","q10_share","tree_top","tree_share",
                          "K10","max_q","status","sensitivity","external_agrees","boundary_evidence"):
                evidence[r["subgenome"]+"_"+field] = r[field]
        rows.append(evidence)
    table = pd.DataFrame(rows)
    require(len(table) == 5704 and table["sample"].is_unique, "Coverage")
    write(table, folder / "structure_first.tsv")
    for flag, subset in [("review", table.status=="review"),
                         ("unsure", (table.status=="unclassified_hint") & (table.label=="unsure"))]:
        selected = table[subset & (table.available=="ABD")]
        require(set(selected[selected.tree_agrees_sg=="ABD"]["sample"]) ==
                set(load_df_from_tsv(str(folder / ("priority.tsv" if flag=="review" else "unsure.tsv")))["sample"]),
                "Corroboration mismatch")
        write(selected, folder / f"structure_{flag}.tsv")
    print(pd.crosstab(table.status, table.available))


def viewer(source, primary=False):
    folder = RUN / source

    def records(name):
        with (folder / f"{name}.tsv").open() as inp:
            return list(csv.DictReader(inp, delimiter="\t"))

    fields = ("sample subgenome label germplasm_name country_name study ploidy_classified K10 max_q "
              "N_pct status boundary boundary_evidence pc10_top pc10_share q10_top q10_share "
              "tree_top tree_share pc10_nearest5 q10_nearest5 tree_nearest5 pc20_top q5_top "
              "external_pc external_pc_share external_q external_q_share").split()
    data = dict(fields=fields, rows=[[r[k] for k in fields] for r in records("evidence")],
                classes=records("classes"), priority=[r["sample"] for r in records("priority")],
                unknown=[r["sample"] for r in records("unsure")])
    template = Path(__file__).with_name("v4_evidence_viewer.html").read_text()
    if primary:
        data["review"] = [r["sample"] for r in records("structure_review")]
        data["hints"] = [r["sample"] for r in records("structure_unsure")]
    payload = json.dumps(data, separators=(",", ":")).replace("<", r"\u003c")
    with (folder / ("structure.html" if primary else "explore.html")).open("x") as out:
        out.write(template.replace("SOURCE_NAME", source).replace("PAYLOAD_JSON", payload))


def wait_for_iq():
    folder = BASE / "31run_v4_tree_delivery/IQTREE"
    while True:
        pending = [s for s in "ABD" if not (folder / s / "SHA256SUMS").is_file()]
        print(datetime.now(), "Waiting for", pending, flush=True)
        if not pending:
            break
        time.sleep(1800)
    for s in "ABD":
        manifest = (folder / s / "SHA256SUMS").read_text().splitlines()
        checks = {line.split("  ", 1)[1]: line.split("  ", 1)[0] for line in manifest}
        for name in ["samples.tsv", "full.nwk", "quality.json", "consensus.nwk"]:
            require(hashlib.sha256((folder / s / name).read_bytes()).hexdigest() == checks[name],
                    f"Digest mismatch {s} {name}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source", choices=["FastTree", "IQTREE"])
    parser.add_argument("--follow-up", action="store_true")
    parser.add_argument("--viewer", action="store_true")
    parser.add_argument("--structure", action="store_true")
    parser.add_argument("--structure-viewer", action="store_true")
    parser.add_argument("--wait", action="store_true")
    args = parser.parse_args()
    require(RUN.name == "32run_v4_evolution_evidence", "Wrong working directory")
    if args.structure_viewer:
        viewer(args.source, primary=True)
        return
    if args.structure:
        structure_first(args.source)
        return
    if args.viewer:
        viewer(args.source)
        return
    if args.wait:
        require(args.source == "IQTREE", "Only wait for IQ-TREE")
        lock = (RUN / "follow.lock").open("a")
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        sys.stdout = sys.stderr = (RUN / "follow.log").open("a", buffering=1)
        wait_for_iq()
    if args.follow_up:
        follow_up(args.source)
        return
    study = load_df_from_tsv(str(BASE / "22run_v4_pca/info/v4.4dtv.sample.study.tsv"))
    meta = indexed(BASE / "16run_v3_meta_refresh/info/v3.4dtv.sample.popstruct.meta.tsv")
    parts = [analyze(s, args.source, study, meta) for s in "ABD"]
    samples, groups, branches = [pd.concat(x, ignore_index=True) for x in zip(*parts)]
    require(len(samples) == 16210 and not samples.duplicated(["sample", "subgenome"]).any(), "Coverage")
    summary = samples.drop_duplicates("sample").set_index("sample")[["evolution_classified", "label", "germplasm_name", "ploidy_classified"]]
    for s in "ABD":
        tab = samples.loc[samples.subgenome == s].set_index("sample")
        summary = summary.join(tab[["status", "candidate", "tree_agrees", "sensitivity", "priority"]].add_prefix(s+"_"))
    calls = summary[["A_candidate", "B_candidate", "D_candidate"]].fillna("")
    summary["distinct_hints"] = calls.apply(lambda x: len(set(x)-{""}), axis=1)
    summary["n_hints"] = (calls != "").sum(axis=1)
    summary["n_priority"] = summary[["A_priority", "B_priority", "D_priority"]].eq(True).sum(axis=1)
    target = RUN / args.source
    target.mkdir()
    for name, table in [("samples", samples), ("classes", groups), ("large_branches", branches),
                        ("accessions", summary.reset_index()), ("review", samples[samples.priority])]:
        write(table, target / f"{name}.tsv")
    print("Unique sample IDs", len(summary), flush=True)
    if args.wait:
        follow_up(args.source)
        structure_first(args.source)
        viewer(args.source)
        viewer(args.source, primary=True)
        print(datetime.now(), "IQ-TREE evidence complete")


if __name__ == "__main__":
    main()
