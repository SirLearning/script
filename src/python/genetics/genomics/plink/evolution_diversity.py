"""Diversity and Hudson Fst by raw evolution_classified groups."""

import os
import subprocess
import time
from pathlib import Path

import numpy as np
import pandas as pd
from numba import njit

from infra.utils.io import load_df_from_tsv, save_df_to_tsv
from infra.wheat.ref_v1 import get_ref_v1_genome_segment_layout

_CLASS = 'evolution_classified'
_CHROMS = {sg: tuple(f'chr{i}{sg}' for i in range(1, 8)) for sg in 'ABD'}


@njit
def _accumulate(bed, groups, pair_i, pair_j, pi, fst):
    """Accumulate per-group H and pairwise Hudson Fst from BED rows."""
    gcount = pi.shape[0]
    p = np.zeros(gcount)
    h = np.zeros(gcount)
    n = np.zeros(gcount, np.int64)
    x = np.zeros(gcount, np.int64)
    for row in range(len(bed)):
        n[:] = 0
        x[:] = 0
        for i in range(len(groups)):
            g = groups[i]
            if g < 0:
                continue
            code = (bed[row, i // 4] >> (2 * (i % 4))) & 3
            if code != 1:
                n[g] += 1
                if code:
                    x[g] += code - 1
        for g in range(gcount):
            pi[g, 0] += 1
            if n[g] >= 2:
                an = 2 * n[g]
                p[g] = x[g] / an
                h[g] = 2 * x[g] * (an - x[g]) / (an * (an - 1))
                pi[g, 1] += 1
                pi[g, 2] += h[g]
        for k in range(len(pair_i)):
            i = pair_i[k]
            j = pair_j[k]
            if n[i] >= 2 and n[j] >= 2:
                d = p[i] * (1 - p[j]) + p[j] * (1 - p[i])
                if d > 0:
                    fst[k, 0] += 1
                    fst[k, 1] += d - (h[i] + h[j]) / 2
                    fst[k, 2] += d
                fst[k, 3] += 1


def _labels(metadata, fam, sg):
    labels = load_df_from_tsv(metadata)
    labels = labels.loc[labels.subgenome == sg].set_index("sample")[_CLASS]
    ids = pd.read_csv(fam, sep=r"\s+", header=None, dtype=str)[1]
    if (not labels.index.is_unique or not ids.is_unique or labels.isna().any()
            or set(ids) != set(labels.index)):
        raise ValueError(f"{sg}: expected exactly one raw classification per sample")
    groups, levels = pd.factorize(labels.loc[ids], sort=True)
    return groups, levels, np.bincount(groups)


def _estimate(raw, groups, levels, sizes, expected):
    if raw.read(3) != b"\x6c\x1b\x01":
        raise ValueError("Invalid SNP-major BED")
    stride = (len(groups) + 3) // 4
    left, right = np.triu_indices(len(levels), 1)
    pi = np.zeros((len(levels), 3))
    fst = np.zeros((len(left), 4))
    seen = 0
    while data := raw.read(stride * 65536):
        bed = np.frombuffer(data, dtype=np.uint8).reshape(-1, stride)
        _accumulate(bed, groups, left, right, pi, fst)
        seen += len(bed)
        if seen % 4194304 == 0:
            print(seen, expected, flush=True)
    if seen != expected or seen == 0:
        raise ValueError(f"Expected {expected} sites, observed {seen}")
    diversity = pd.DataFrame(pi, columns=["sites", "valid_H", "sum_H"])
    diversity[_CLASS] = levels
    diversity["n"] = sizes
    pairs = pd.DataFrame(fst, columns=["informative", "num", "sum_dxy", "joint_sites"])
    for col, idx in enumerate((left, right), 1):
        pairs[f"group{col}"] = levels[idx]
        pairs[f"n{col}"] = sizes[idx]
    return diversity, pairs


def _save(frame, name):
    if os.path.lexists(name):
        raise FileExistsError(name)
    save_df_to_tsv(frame, name, float_format="%.16g", na_rep="NA")


def chromosome(source, metadata, chrom, plink, keep=None):
    """Read all original v4 SNPs. Each chromosome uses an exclusive directory."""
    sg = chrom[-1]
    if chrom not in _CHROMS[sg]:
        raise ValueError(chrom)
    counts = load_df_from_tsv(Path(source) / "variant" / f"{chrom}.v4_filter.counts.tsv")
    expected = int(counts.n_sites_pass.item())
    out = Path(chrom)
    out.mkdir()
    prefix = out / chrom
    pipe = prefix.with_suffix(".bed")
    os.mkfifo(pipe)
    command = [str(plink), "--pfile", str(Path(source) / (chrom + ".plink2")),
               "--chr", chrom, "--snps-only", "just-acgt", "--max-alleles", "2",
               "--make-bed", "--threads", "2", "--memory", "12000", "--out", str(prefix)]
    if keep is not None:
        command.extend(["--keep", str(keep)])
    fd = os.open(pipe, os.O_RDONLY | os.O_NONBLOCK)
    with os.fdopen(fd, "rb") as raw, (out / "plink.stdout").open("xb") as log:
        proc = subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT)
        try:
            while not raw.peek(3):
                if proc.poll() is not None and not raw.peek(3):
                    raise RuntimeError(f"PLINK failed for {chrom}")
                time.sleep(0.2)
            os.set_blocking(fd, True)
            labels = _labels(metadata, prefix.with_suffix(".fam"), sg)
            pi, pairs = _estimate(raw, *labels, expected)
        finally:
            raw.close()
            status = proc.wait()
    if status:
        raise RuntimeError(f"PLINK exited with {status}")
    for frame, name in ((pi, "pi"), (pairs, "pairs")):
        _save(frame, out / f"{name}.tsv")
    print(chrom, "complete", expected, flush=True)


def summarize(directory):
    """Pool sufficient statistics across all seven chromosomes per subgenome."""
    root = Path(directory)
    segments, _ = get_ref_v1_genome_segment_layout()
    results = {"pi": [], "pairs": []}
    for sg, chroms in _CHROMS.items():
        length = sum(s["length_bp"] for s in segments if s["ref_name"] in chroms)
        for name, keys in (("pi", [_CLASS, "n"]), ("pairs", ["group1", "group2", "n1", "n2"])):
            frames = [load_df_from_tsv(root / c / f"{name}.tsv") for c in chroms]
            grouped = pd.concat(frames).groupby(keys, sort=False)
            if not grouped.size().eq(7).all() or any(f.duplicated(keys).any() for f in frames):
                raise ValueError(f"Inconsistent {sg} {name} keys")
            table = grouped.sum().reset_index()
            table.insert(0, "subgenome", sg)
            table["bp"] = length
            if name == "pi":
                table["pi_physical"] = table.sum_H.where(table.valid_H > 0) / length
                table["small"] = table.n < 10
                table["uncertain"] = table[_CLASS].str.startswith("unsure")
                groups = table.loc[table.n >= 2, _CLASS]
            else:
                table["fst"] = table.num / table.sum_dxy.where(table.sum_dxy > 0)
                table["dxy_physical"] = table.sum_dxy.where(table.joint_sites > 0) / length
                table["small"] = (table.n1 < 10) | (table.n2 < 10)
                table["uncertain"] = table.group1.str.startswith("unsure") | table.group2.str.startswith("unsure")
                table = table[(table.n1 >= 2) & (table.n2 >= 2)]
                matrix = table.pivot(index="group1", columns="group2", values="fst")
                matrix = matrix.reindex(index=groups, columns=groups)
                _save(matrix.combine_first(matrix.T).reset_index(), root / f"{sg}.fst.tsv")
            results[name].append(table)
    for name, frames in results.items():
        _save(pd.concat(frames), root / f"evolution.{name}.tsv")


def compare_chromosomes(directory):
    """Check each pooled Fst after leaving out each of the seven chromosomes."""
    root = Path(directory)
    totals = load_df_from_tsv(root / "evolution.pairs.tsv")
    keys = ["group1", "group2"]
    tables = []
    for sg, chroms in _CHROMS.items():
        pooled = totals.loc[totals.subgenome == sg].set_index(keys)
        values = {}
        for chrom in chroms:
            frame = load_df_from_tsv(root / chrom / "pairs.tsv").set_index(keys).loc[pooled.index]
            den = pooled.sum_dxy - frame.sum_dxy
            values[chrom] = (pooled.num - frame.num) / den.where(den > 0)
        estimates = pd.DataFrame(values)
        pooled["leave_one_out_min"] = estimates.min(axis=1)
        pooled["leave_one_out_max"] = estimates.max(axis=1)
        pooled["max_abs_change"] = estimates.sub(pooled.fst, axis=0).abs().max(axis=1)
        pooled["valid_omissions"] = estimates.count(axis=1)
        tables.append(pooled.reset_index())
    _save(pd.concat(tables), root / "chromosome_sensitivity.tsv")


def draw_matrices(directory):
    """Display the common classification order and Fst color scale across panels."""
    from infra.utils.graph import plot_heatmap_custom

    root = Path(directory)
    pairs = load_df_from_tsv(root / "evolution.pairs.tsv")
    groups = load_df_from_tsv(root / "evolution.pi.tsv")
    upper = np.ceil(pairs.fst.max() * 10) / 10
    lower = min(0, np.floor(pairs.fst.min() * 10) / 10)
    for sg in _CHROMS:
        matrix = load_df_from_tsv(root / f"{sg}.fst.tsv").set_index(_CLASS)
        panel = groups[groups.subgenome == sg].set_index(_CLASS)
        order = sorted(matrix.index, key=lambda x: (
            x.startswith(("unsure", "corrected")), panel.loc[x, "n"] < 10,
            not x.startswith(("Cultivar", "Landrace")), x))
        labels = [f"{x.replace('_', ' ')}  (n={panel.loc[x, 'n']})" for x in order]
        filename = root / f"{sg}.fst.png"
        if os.path.lexists(filename):
            raise FileExistsError(filename)
        plot_heatmap_custom(matrix.loc[order, order].to_numpy(), labels, labels,
                            f"Subgenome {sg}  |  Evolutionary classes",
                            str(filename), cmap="YlGnBu", cbar_label="Hudson Fst",
                            x_rotation=90, x_tick_step=1, y_tick_step=1,
                            vmin=lower, vmax=upper)


def workbook(directory):
    """Package existing TSVs with filterable detail and a shared Fst scale."""
    from openpyxl import Workbook, load_workbook
    from openpyxl.formatting.rule import ColorScaleRule
    from openpyxl.styles import Alignment, Font, PatternFill
    from openpyxl.utils import get_column_letter

    root = Path(directory)
    pairs = load_df_from_tsv(root / "chromosome_sensitivity.tsv")
    pi = load_df_from_tsv(root / "evolution.pi.tsv")
    book = Workbook()
    overview = book.active
    overview.title = "Guide"
    overview.column_dimensions["A"].width = 28
    overview.column_dimensions["B"].width = 105
    for i, (term, description) in enumerate([
        ("V4 • Evolutionary classes", "Hudson Fst, between-group divergence and within-group diversity"),
        ("Comparisons", "Cultivar (CL) versus the six regional landrace groups. Each panel uses its own samples."),
        ("Groups", "Raw evolution_classified categories from 32run. Unsure labels are kept separately."),
        ("A, B, D", "Symmetric Hudson Fst matrices. Blank diagonals indicate self-comparisons."),
        ("Filters", "Use small and uncertain in Pairs to inspect estimates with fewer than ten samples or unsure labels."),
        ("Eligibility", "At least two individuals called per group per site. Singleton classes appear only in Groups."),
        ("Fst", "Sum of Hudson numerators divided by sum of between-group differences across seven chromosomes."),
        ("Dxy and π", "Divide the relevant sum by reference bp. Unobserved positions contribute zero. No callable mask."),
        ("Joint sites", "Both groups have enough calls. Informative sites also have positive between-group difference."),
        ("Sensitivity", "Omit one chromosome at a time. The resulting range measures sensitivity, not a confidence interval."),
        ("Inputs", "v4_filtered • original biallelic SNPs • 32run_v4_evolution_evidence/FastTree/samples.tsv"),
    ], 1):
        overview.append([term, description])
        overview.row_dimensions[i].height = 38
        for cell in overview[i]:
            cell.font = Font(name="Calibri", bold=i == 1 or cell.column == 1,
                             color="FFFFFF" if i == 1 else "153354")
            cell.fill = PatternFill("solid", fgColor="153354" if i == 1 else
                                    ("E7F2F3" if i % 2 == 0 else "F6F9FB"))
            cell.alignment = Alignment(wrap_text=True, vertical="center", indent=1)
    overview.sheet_view.showGridLines = False

    def sheet(title, data, matrix=False):
        ws = book.create_sheet(title)
        ws.freeze_panes = "B2" if matrix else "C2"
        ws.sheet_view.showGridLines = False
        ws.append(list(data.columns))
        for row in data.itertuples(index=False, name=None):
            ws.append([None if pd.isna(x) else x for x in row])
        for idx, key in enumerate(data.columns, 1):
            width = 44 if key in ("evolution_classified", "group1", "group2") else 20
            ws.column_dimensions[get_column_letter(idx)].width = 11 if matrix and idx > 1 else width
        for row in ws:
            for cell in row:
                if cell.row == 1:
                    cell.font = Font(bold=True, color="FFFFFF")
                    cell.fill = PatternFill("solid", fgColor="153354")
                    cell.alignment = Alignment(vertical="center", textRotation=90 if matrix and cell.column > 1 else 0)
                elif cell.row % 2 == 0:
                    cell.fill = PatternFill("solid", fgColor="EBF3F7")
                if isinstance(cell.value, float):
                    cell.number_format = "0.0000" if matrix else "0.000000"
        ws.row_dimensions[1].height = 245 if matrix else 28
        if matrix:
            ws.conditional_formatting.add(f"B2:{get_column_letter(ws.max_column)}{ws.max_row}",
                ColorScaleRule(start_type="num", start_value=0, start_color="F5FCF4",
                               end_type="num", end_value=float(pairs.fst.max()), end_color="288AAB"))
        else:
            ws.auto_filter.ref = ws.dimensions

    focus = pairs[pairs.group1.eq("Cultivar (CL)") & pairs.group2.str.startswith("Landrace_")]
    sheet("Comparisons", focus[["group2", "subgenome", "n1", "n2", "fst", "dxy_physical",
                               "leave_one_out_min", "leave_one_out_max"]].sort_values(["group2", "subgenome"]))
    sheet("Groups", pi)
    sheet("Pairs", pairs)
    for sg in _CHROMS:
        sheet(sg, load_df_from_tsv(root / f"{sg}.fst.tsv"), True)
    path = root / "evolution.xlsx"
    with path.open("xb") as handle:
        book.save(handle)
    check = load_workbook(path, read_only=True)
    try:
        if check["Pairs"].max_row != len(pairs) + 1 or check["Comparisons"].max_row != 19:
            raise ValueError("Unexpected report dimensions")
    finally:
        check.close()


def existing(prefix, metadata, chrom, outdir):
    """Estimate from existing BED/BIM/FAM files without PLINK."""
    sg = chrom[-1]
    if chrom not in _CHROMS[sg]:
        raise ValueError(chrom)
    prefix = str(prefix)
    bim = pd.read_csv(prefix + ".bim", sep="\t", header=None, usecols=[3])
    pos = bim[3].to_numpy()
    segments, _ = get_ref_v1_genome_segment_layout()
    length = sum(s["length_bp"] for s in segments if s["ref_name"] == chrom)
    if len(pos) == 0 or np.any(np.diff(pos) <= 0) or pos[0] < 1 or pos[-1] > length:
        raise ValueError("Invalid BIM positions")
    out = Path(outdir)
    out.mkdir()
    labels = _labels(metadata, prefix + ".fam", sg)
    with open(prefix + ".bed", "rb") as raw:
        pi, pairs = _estimate(raw, *labels, len(pos))
    for frame, name in ((pi, "pi"), (pairs, "pairs")):
        _save(frame, out / f"{name}.tsv")
    return pi, pairs
