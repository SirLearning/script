"""Dropped-site profile across LTR retrotransposons with terminal repeats.

A full LTR retrotransposon is two long terminal repeats (LTRs) around an
internal region that carries the coding sequence. The CLARI-TE GFF marks the
whole element as one ``repeat_region`` and does not give the LTR boundaries, so
they are found from the reference sequence: the two LTR copies are a direct
repeat at the element ends, and a lag scan of the element against itself peaks
at the repeat length.

The profile treats the element as five blocks in plot units, not in base pairs:
2 kb upstream (bp), the 5' LTR (scaled to ``ltr_width``), the internal region
(scaled to ``internal_width``), the 3' LTR (scaled to ``ltr_width``), and 2 kb
downstream (bp). A minus-strand element is reflected so the left side is 5'.
A test_v2 site is counted once per element copy that covers it; the y value is
dropped assignments divided by all assignments in the block bin.
"""

from __future__ import annotations

import logging
from collections.abc import Sequence
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.signal import fftconvolve
from scipy.stats import fisher_exact

from genetics.genomics.variant.mac_het_excess import p_excess_het_binomial
from genetics.genomics.variant.te_drop_profile import (
    F_LINE_COLORS,
    _parse_f_values,
    filter_sites_by_maf,
    load_profile_sites,
)
from infra.utils.errors import fail
from infra.utils.graph import plot_multi_line_series
from infra.utils.io import IndexedFastaReader, save_df_to_tsv

logger = logging.getLogger(__name__)

DEFAULT_F_VALUES: tuple[float, ...] = (0.2, 0.4, 0.6, 0.8, 0.9)
DEFAULT_ALPHA = 1e-6
ELEMENT_TYPES = frozenset({"repeat_region"})
LTR_SUPERFAMILIES = frozenset({"RLG", "RLC"})
DEFAULT_FLANK_BP = 2000
DEFAULT_LTR_WIDTH = 1000
DEFAULT_INTERNAL_WIDTH = 4000
DEFAULT_BIN_WIDTH = 100

MIN_LTR = 80
MAX_LTR = 3000
MIN_INTERNAL = 200
MIN_IDENT = 0.70
MIN_PROMINENCE = 0.15
MIN_ELEMENT = 1000

REGION_ORDER = ("upstream", "ltr5", "internal", "ltr3", "downstream")


def dominant_superfamily(attributes: str) -> tuple[str, float] | None:
    """Highest-percentage ``compo`` token and its percentage."""
    key = "compo="
    pos = attributes.find(key)
    if pos < 0:
        return None
    tokens = attributes[pos + len(key):].split(";", 1)[0].split()
    best = None
    best_pct = -1.0
    index = 0
    while index + 1 < len(tokens):
        name = tokens[index]
        try:
            pct = float(tokens[index + 1])
        except ValueError:
            index += 1
            continue
        if name != "no_match" and pct > best_pct:
            best_pct = pct
            best = name
        index += 2
    return (best, best_pct) if best else None


def load_ltr_elements(gff_path: str | Path) -> pd.DataFrame:
    """Complete ``repeat_region`` rows whose dominant family is RLG or RLC."""
    path = Path(gff_path)
    if not path.is_file():
        fail(f"TE GFF not found: {path}", exc=FileNotFoundError)
    rows = []
    with path.open() as handle:
        for line in handle:
            if not line or line[0] == "#":
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] not in ELEMENT_TYPES:
                continue
            attributes = parts[8]
            if "status=complete" not in attributes:
                continue
            dom = dominant_superfamily(attributes)
            if dom is None:
                continue
            family, pct = dom
            superfamily = family.split("_", 1)[0]
            if superfamily not in LTR_SUPERFAMILIES or pct < 50:
                continue
            start = int(parts[3])
            end = int(parts[4])
            if end - start + 1 < MIN_ELEMENT:
                continue
            rows.append(
                {
                    "chrom": parts[0],
                    "start": start,
                    "end": end,
                    "strand": -1 if parts[6] == "-" else 1,
                    "family": family,
                    "superfamily": superfamily,
                }
            )
    if not rows:
        fail(f"No complete RLG/RLC repeat_region rows in {path}")
    elements = pd.DataFrame(rows)
    logger.info(
        "LTR candidate elements: %s (RLG %s, RLC %s)",
        len(elements),
        int((elements["superfamily"] == "RLG").sum()),
        int((elements["superfamily"] == "RLC").sum()),
    )
    return elements


def _encode(seq: bytes) -> np.ndarray:
    arr = np.frombuffer(seq, dtype=np.uint8)
    codes = np.zeros(arr.shape, dtype=np.uint8)
    codes[arr == ord("A")] = 0
    codes[arr == ord("C")] = 1
    codes[arr == ord("G")] = 2
    codes[arr == ord("T")] = 3
    return codes


def _lag_identity(seq: bytes) -> tuple[np.ndarray, np.ndarray]:
    """Match fraction between ``seq[i]`` and ``seq[d + i]`` for each lag ``d``."""
    codes = _encode(seq)
    length = codes.shape[0]
    window = min(MAX_LTR, length)
    head = codes[:window]
    matches = np.zeros(length, dtype=np.float32)
    for base in range(4):
        head_onehot = (head == base).astype(np.float32)
        seq_onehot = (codes == base).astype(np.float32)
        full = fftconvolve(seq_onehot, head_onehot[::-1], mode="full")
        matches += full[window - 1:window - 1 + length]
    lags = np.arange(length)
    spans = np.minimum(window, length - lags)
    identity = np.divide(
        matches,
        spans,
        out=np.zeros(length, dtype=np.float32),
        where=spans > 0,
    )
    return lags, identity


def detect_terminal_repeat(seq: bytes) -> tuple[int, float] | None:
    """Length and identity of a terminal direct repeat, or ``None``.

    The repeat is accepted when the best lag lies within the allowed LTR length,
    reaches ``MIN_IDENT``, and stands at least ``MIN_PROMINENCE`` above the
    median lag identity of the same element.
    """
    length = len(seq)
    max_ltr = min(MAX_LTR, (length - MIN_INTERNAL) // 2)
    if max_ltr < MIN_LTR:
        return None
    lags, identity = _lag_identity(seq)
    ltr_lengths = length - lags
    keep = (
        (ltr_lengths >= MIN_LTR)
        & (ltr_lengths <= max_ltr)
        & (np.minimum(MAX_LTR, length - lags) >= MIN_LTR)
    )
    if not np.any(keep):
        return None
    ltr_lengths = ltr_lengths[keep]
    identity = identity[keep]
    best_index = int(np.nanargmax(identity))
    best_identity = float(identity[best_index])
    background = float(np.nanmedian(identity))
    if best_identity < MIN_IDENT or best_identity - background < MIN_PROMINENCE:
        return None
    return int(ltr_lengths[best_index]), best_identity


def _annotate_chromosome(
    fasta_path: str,
    fai_path: str | None,
    chrom: str,
    rows: list[tuple[int, int, int, str, str]],
) -> list[tuple[str, int, int, int, str, str, int, float]]:
    out = []
    with IndexedFastaReader(fasta_path, fai_path) as reader:
        for start, end, strand, family, superfamily in rows:
            seq = reader.fetch(chrom, start, end)
            found = detect_terminal_repeat(seq)
            if found is None:
                continue
            ltr_len, identity = found
            out.append((chrom, start, end, strand, family, superfamily, ltr_len, identity))
    return out


def annotate_ltr_copies(
    gff_path: str | Path,
    fasta_path: str | Path,
    output_tsv: str | Path,
    *,
    fai_path: str | Path | None = None,
    workers: int = 8,
) -> pd.DataFrame:
    """Detect the terminal direct repeat of every candidate element."""
    elements = load_ltr_elements(gff_path)
    by_chrom: dict[str, list[tuple[int, int, int, str, str]]] = {}
    for row in elements.itertuples(index=False):
        by_chrom.setdefault(row.chrom, []).append(
            (row.start, row.end, row.strand, row.family, row.superfamily)
        )
    fasta_str = str(fasta_path)
    fai_str = str(fai_path) if fai_path else None
    results: list[tuple] = []
    with ProcessPoolExecutor(max_workers=max(1, int(workers))) as pool:
        futures = {
            pool.submit(_annotate_chromosome, fasta_str, fai_str, chrom, rows): chrom
            for chrom, rows in by_chrom.items()
        }
        for future in futures:
            chrom = futures[future]
            part = future.result()
            logger.info("%s: %s of %s elements with a terminal repeat", chrom, len(part), len(by_chrom[chrom]))
            results.extend(part)
    copies = pd.DataFrame(
        results,
        columns=[
            "chrom",
            "start",
            "end",
            "strand",
            "family",
            "superfamily",
            "ltr_len",
            "ltr_identity",
        ],
    )
    if copies.empty:
        fail("No LTR retrotransposon with a terminal direct repeat was found")
    copies["element_len"] = copies["end"] - copies["start"] + 1
    copies["ltr_fraction"] = copies["ltr_len"] / copies["element_len"]
    save_df_to_tsv(copies, str(output_tsv), float_format="%.4f")
    logger.info(
        "Terminal repeat found for %s of %s elements (%.1f%%); LTR median %s bp",
        len(copies),
        len(elements),
        100.0 * len(copies) / len(elements),
        int(copies["ltr_len"].median()),
    )
    return copies


def load_ltr_copies(copies_tsv: str | Path) -> dict[str, np.ndarray]:
    """Per chromosome array of start, end, strand, LTR length."""
    path = Path(copies_tsv)
    if not path.is_file():
        fail(f"LTR copy table not found: {path}", exc=FileNotFoundError)
    table = pd.read_csv(path, sep="\t")
    arrays = {}
    for chrom, part in table.groupby("chrom", sort=False):
        arrays[chrom] = part[["start", "end", "strand", "ltr_len"]].to_numpy(dtype=np.int64)
    return arrays


def _layout(
    flank_bp: int,
    ltr_width: int,
    internal_width: int,
    bin_width: int,
) -> pd.DataFrame:
    total = 2 * flank_bp + 2 * ltr_width + internal_width
    if total % bin_width != 0:
        fail(f"Profile width {total} is not divisible by bin_width {bin_width}")
    n_bins = total // bin_width
    plot_x = -flank_bp + (np.arange(n_bins) + 0.5) * bin_width
    regions = np.full(n_bins, "upstream", dtype=object)
    regions[plot_x >= 0] = "ltr5"
    regions[plot_x >= ltr_width] = "internal"
    regions[plot_x >= ltr_width + internal_width] = "ltr3"
    regions[plot_x >= 2 * ltr_width + internal_width] = "downstream"
    return pd.DataFrame({"bin": np.arange(n_bins), "plot_x": plot_x, "region": regions})


def _region_bins(
    rel: np.ndarray,
    length: int,
    ltr_len: int,
    *,
    flank_bp: int,
    ltr_width: int,
    internal_width: int,
    bin_width: int,
    n_bins: int,
) -> np.ndarray:
    """Profile bin for positions given as offset from the element 5' end."""
    rel = np.asarray(rel, dtype=np.int64)
    bins = np.full(rel.shape, -1, dtype=np.int32)
    internal_len = length - 2 * ltr_len
    upstream = (rel < 0) & (rel >= -flank_bp)
    if np.any(upstream):
        bins[upstream] = ((rel[upstream] + flank_bp) // bin_width).astype(np.int32)
    five = (rel >= 0) & (rel < ltr_len)
    if np.any(five):
        plot_x = ltr_width * rel[five] / ltr_len
        bins[five] = ((flank_bp + plot_x) // bin_width).astype(np.int32)
    middle = (rel >= ltr_len) & (rel < length - ltr_len)
    if np.any(middle):
        plot_x = ltr_width + internal_width * (rel[middle] - ltr_len) / internal_len
        bins[middle] = ((flank_bp + plot_x) // bin_width).astype(np.int32)
    three = (rel >= length - ltr_len) & (rel < length)
    if np.any(three):
        plot_x = ltr_width + internal_width + ltr_width * (rel[three] - (length - ltr_len)) / ltr_len
        bins[three] = ((flank_bp + plot_x) // bin_width).astype(np.int32)
    downstream = (rel >= length) & (rel <= length + flank_bp)
    if np.any(downstream):
        plot_x = 2 * ltr_width + internal_width + (rel[downstream] - length)
        bins[downstream] = ((flank_bp + plot_x) // bin_width).astype(np.int32)
    return np.clip(bins, -1, n_bins - 1)


def _accumulate_chromosome(
    pos: np.ndarray,
    dropped: np.ndarray,
    copies: np.ndarray,
    *,
    flank_bp: int,
    ltr_width: int,
    internal_width: int,
    bin_width: int,
    n_bins: int,
) -> tuple[np.ndarray, np.ndarray]:
    order = np.argsort(pos, kind="mergesort")
    pos = pos[order]
    dropped = dropped[:, order]
    n_sites = np.zeros(n_bins, dtype=np.int64)
    n_drop = np.zeros((dropped.shape[0], n_bins), dtype=np.int64)
    for start, end, strand, ltr_len in copies:
        start = int(start)
        end = int(end)
        ltr_len = int(ltr_len)
        if ltr_len <= 0 or end - start + 1 <= 2 * ltr_len:
            continue
        left = int(np.searchsorted(pos, start - flank_bp, side="left"))
        right = int(np.searchsorted(pos, end + flank_bp, side="right"))
        if left == right:
            continue
        window = pos[left:right]
        rel = end - window if int(strand) < 0 else window - start
        bins = _region_bins(
            rel,
            end - start + 1,
            ltr_len,
            flank_bp=flank_bp,
            ltr_width=ltr_width,
            internal_width=internal_width,
            bin_width=bin_width,
            n_bins=n_bins,
        )
        valid = bins >= 0
        if not np.any(valid):
            continue
        kept = bins[valid]
        np.add.at(n_sites, kept, 1)
        window_drop = dropped[:, left:right][:, valid]
        for index in range(window_drop.shape[0]):
            np.add.at(n_drop[index], kept, window_drop[index])
    return n_sites, n_drop


def count_ltr_profile(
    sites: pd.DataFrame,
    copies_by_chrom: dict[str, np.ndarray],
    f_values: Sequence[float] | str,
    *,
    alpha: float = DEFAULT_ALPHA,
    flank_bp: int = DEFAULT_FLANK_BP,
    ltr_width: int = DEFAULT_LTR_WIDTH,
    internal_width: int = DEFAULT_INTERNAL_WIDTH,
    bin_width: int = DEFAULT_BIN_WIDTH,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Bin-level profile and the per-region summary with fold and odds ratio.

    Fold and odds ratio compare a region with the internal region at the same F:
    dropped versus retained assignments.
    """
    f_parsed = _parse_f_values(f_values)
    layout = _layout(int(flank_bp), int(ltr_width), int(internal_width), int(bin_width))
    n_bins = len(layout)
    mac = pd.to_numeric(sites["MAC"], errors="coerce").fillna(0).to_numpy(dtype=float)
    het = pd.to_numeric(sites["HET_REF_ALT_CTS"], errors="coerce").fillna(0).to_numpy(dtype=float)
    n_called = pd.to_numeric(sites["Total_Samples"], errors="coerce").to_numpy(dtype=float)
    tested = mac > 0
    dropped = np.vstack(
        [
            tested
            & (
                np.asarray(p_excess_het_binomial(het, mac, f_panel, n_diploid=n_called))
                < float(alpha)
            )
            for f_panel in f_parsed
        ]
    )
    n_sites = np.zeros(n_bins, dtype=np.int64)
    n_drop = np.zeros((len(f_parsed), n_bins), dtype=np.int64)
    chrom = sites["ref_chrom"].to_numpy()
    pos = sites["ref_pos"].to_numpy(dtype=np.int64)
    for name, copies in copies_by_chrom.items():
        mask = chrom == name
        if not np.any(mask):
            continue
        chrom_sites, chrom_drop = _accumulate_chromosome(
            pos[mask],
            dropped[:, mask],
            copies,
            flank_bp=int(flank_bp),
            ltr_width=int(ltr_width),
            internal_width=int(internal_width),
            bin_width=int(bin_width),
            n_bins=n_bins,
        )
        n_sites += chrom_sites
        n_drop += chrom_drop
        logger.info("Profiled %s (%s LTR copies)", name, len(copies))

    frames = []
    for f_index, f_panel in enumerate(f_parsed):
        part = layout.copy()
        part["F"] = f_panel
        part["alpha"] = float(alpha)
        part["n_assignments"] = n_sites
        part["n_drop"] = n_drop[f_index]
        part["frac_drop"] = np.divide(
            n_drop[f_index],
            n_sites,
            out=np.full(n_bins, np.nan),
            where=n_sites > 0,
        )
        frames.append(part)
    profile = pd.concat(frames, ignore_index=True)

    summary = (
        profile.groupby(["F", "alpha", "region"], as_index=False)
        .agg(n_assignments=("n_assignments", "sum"), n_drop=("n_drop", "sum"))
    )
    summary["n_retain"] = summary["n_assignments"] - summary["n_drop"]
    summary["frac_drop"] = summary["n_drop"] / summary["n_assignments"].where(
        summary["n_assignments"] > 0
    )
    rows = []
    for (_f_panel, _alpha), part in summary.groupby(["F", "alpha"], sort=True):
        base = part[part["region"] == "internal"]
        if base.empty:
            continue
        base_row = base.iloc[0]
        for region in REGION_ORDER:
            match = part[part["region"] == region]
            if match.empty:
                continue
            row = match.iloc[0]
            fold = np.nan
            if base_row["frac_drop"] > 0:
                fold = row["frac_drop"] / base_row["frac_drop"]
            odds, p_value = fisher_exact(
                [
                    [int(row["n_drop"]), int(row["n_retain"])],
                    [int(base_row["n_drop"]), int(base_row["n_retain"])],
                ]
            )
            rows.append(
                {
                    "F": float(row["F"]),
                    "alpha": float(row["alpha"]),
                    "region": region,
                    "n_assignments": int(row["n_assignments"]),
                    "n_drop": int(row["n_drop"]),
                    "frac_drop": row["frac_drop"],
                    "fold_vs_internal": fold,
                    "odds_ratio_vs_internal": odds,
                    "fisher_p": p_value,
                }
            )
    summary = pd.DataFrame(rows)
    return profile, summary


def _line_color(value: float) -> str:
    for key, color in F_LINE_COLORS.items():
        if np.isclose(key, value):
            return color
    return "#333333"


def plot_ltr_profile(
    profile: pd.DataFrame,
    filename: str | Path,
    *,
    alpha: float,
    flank_bp: int = DEFAULT_FLANK_BP,
    ltr_width: int = DEFAULT_LTR_WIDTH,
    internal_width: int = DEFAULT_INTERNAL_WIDTH,
    title_suffix: str = "",
) -> None:
    """One line per F. LTR blocks are darker than the scaled internal block."""
    wide = profile.pivot(index="plot_x", columns="F", values="frac_drop").sort_index()
    wide = wide.reset_index()
    f_columns = [column for column in wide.columns if column != "plot_x"]
    y_specs = []
    for f_panel in f_columns:
        column = f"frac_{float(f_panel):g}"
        wide = wide.rename(columns={f_panel: column})
        y_specs.append(
            {
                "y_col": column,
                "label": f"F = {float(f_panel):g}",
                "color": _line_color(float(f_panel)),
                "linewidth": 1.8,
            }
        )
    ymax = float(np.nanmax(profile["frac_drop"].to_numpy(dtype=float)))
    right = 2 * ltr_width + internal_width
    body_start = 0.0
    plot_multi_line_series(
        wide,
        "plot_x",
        y_specs,
        title=f"Dropped sites along LTR retrotransposons (P < {alpha:g}){title_suffix}",
        filename=str(filename),
        x_label="LTR retrotransposon (LTRs and internal region scaled; flanks in bp)",
        y_label="Dropped-site fraction",
        figure_size=(11, 6),
        xlim=(-flank_bp, right + flank_bp),
        ylim=(0, ymax * 1.08 if np.isfinite(ymax) and ymax > 0 else 1),
        spans=[
            {"xmin": body_start, "xmax": ltr_width, "color": "#8c8c8c", "alpha": 0.30},
            {
                "xmin": ltr_width,
                "xmax": ltr_width + internal_width,
                "color": "#d9d9d9",
                "alpha": 0.35,
            },
            {
                "xmin": ltr_width + internal_width,
                "xmax": right,
                "color": "#8c8c8c",
                "alpha": 0.30,
            },
        ],
        vlines=[
            {"x": body_start, "color": "#4d4d4d", "linestyle": "--", "linewidth": 0.8},
            {"x": ltr_width, "color": "#4d4d4d", "linestyle": "--", "linewidth": 0.8},
            {
                "x": ltr_width + internal_width,
                "color": "#4d4d4d",
                "linestyle": "--",
                "linewidth": 0.8,
            },
            {"x": right, "color": "#4d4d4d", "linestyle": "--", "linewidth": 0.8},
        ],
        xticks=[
            -flank_bp / 2,
            ltr_width / 2,
            ltr_width + internal_width / 2,
            right - ltr_width / 2,
            right + flank_bp / 2,
        ],
        xticklabels=["-2 kb", "5' LTR", "internal", "3' LTR", "+2 kb"],
    )


def run_ltr_element_drop_profile(
    gcount_dir: str | Path,
    te_gff: str | Path,
    fasta_path: str | Path,
    output_prefix: str | Path,
    *,
    fai_path: str | Path | None = None,
    subgenomes: Sequence[str] | str = ("A", "B", "D", "Others"),
    f_values: Sequence[float] | str = DEFAULT_F_VALUES,
    alpha: float = DEFAULT_ALPHA,
    flank_bp: int = DEFAULT_FLANK_BP,
    ltr_width: int = DEFAULT_LTR_WIDTH,
    internal_width: int = DEFAULT_INTERNAL_WIDTH,
    bin_width: int = DEFAULT_BIN_WIDTH,
    workers: int = 8,
    min_maf: float = 0.0,
    title_suffix: str = "",
) -> None:
    """Write the LTR copy table, profile table, region summary, and figure."""
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    prefix = str(output_prefix)
    if isinstance(subgenomes, str):
        subgenomes = tuple(part for part in subgenomes.split(",") if part.strip())
    copies_tsv = f"{prefix}.copies.tsv"
    annotate_ltr_copies(
        te_gff,
        fasta_path,
        copies_tsv,
        fai_path=fai_path,
        workers=workers,
    )
    copies = load_ltr_copies(copies_tsv)
    sites = filter_sites_by_maf(load_profile_sites(gcount_dir, subgenomes), float(min_maf))
    profile, summary = count_ltr_profile(
        sites,
        copies,
        f_values,
        alpha=float(alpha),
        flank_bp=int(flank_bp),
        ltr_width=int(ltr_width),
        internal_width=int(internal_width),
        bin_width=int(bin_width),
    )
    save_df_to_tsv(profile, f"{prefix}.tsv", float_format="%.6g")
    save_df_to_tsv(summary, f"{prefix}.regions.tsv", float_format="%.6g")
    plot_ltr_profile(
        profile,
        f"{prefix}.png",
        alpha=float(alpha),
        flank_bp=int(flank_bp),
        ltr_width=int(ltr_width),
        internal_width=int(internal_width),
        title_suffix=title_suffix,
    )
