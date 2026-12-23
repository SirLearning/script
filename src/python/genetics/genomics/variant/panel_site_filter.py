"""All-sample site filters from a main_raw pvar INFO field and a PopDep BED.

The caller already stored allele counts (``AC``), heterozygous genotype
counts (``HT``) and the number of called samples (``NZ``) on every variant.
Those counts match plink2 ``--geno-counts`` on the full pfile, so MAC and
excess heterozygosity can be decided without another pass over the pgen.
PopDep keep80 is a 0-based half-open BED in the same chromosome numbering.

When samples are removed first, the INFO counts no longer describe the panel;
:func:`filter_gcount_panel` applies the same tests to a plink2
``--geno-counts`` table computed on the kept samples.
"""

from __future__ import annotations

import bisect
import gzip
from pathlib import Path

import numpy as np
import pandas as pd

from genetics.genomics.variant.mac_het_excess import p_excess_het_binomial
from infra.utils.io import load_df_generic, save_df_to_tsv

HET_CHUNK = 250_000


def _open_text(path: str | Path):
    path = Path(path)
    if path.name.endswith(".gz"):
        return gzip.open(path, "rt")
    return path.open(encoding="utf-8")


def load_half_open_intervals(
    bed_path: str | Path,
    chrom: str | None = None,
) -> list[tuple[int, int]]:
    """Merge a 0-based half-open BED into disjoint ``[start, end)`` intervals.

    ``chrom`` keeps one sequence name. A genome-wide exon BED must be filtered
    this way; merging every chromosome by coordinate would treat an exon on
    another arm as an exon here.
    """

    raw: list[tuple[int, int]] = []
    wanted = None if chrom is None else str(chrom)
    with _open_text(bed_path) as handle:
        for line in handle:
            if not line or line[0] in "#t":
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            if wanted is not None and parts[0] != wanted:
                continue
            start, end = int(parts[1]), int(parts[2])
            if end > start:
                raw.append((start, end))
    raw.sort()
    merged: list[tuple[int, int]] = []
    for start, end in raw:
        if merged and start <= merged[-1][1]:
            prev_start, prev_end = merged[-1]
            merged[-1] = (prev_start, max(prev_end, end))
        else:
            merged.append((start, end))
    return merged


def position_in_intervals(
    pos_1based: int,
    starts: list[int],
    intervals: list[tuple[int, int]],
) -> bool:
    """True when 1-based ``pos`` falls in a merged 0-based half-open interval."""

    index = bisect.bisect_right(starts, pos_1based - 1) - 1
    if index < 0:
        return False
    start, end = intervals[index]
    return start <= pos_1based - 1 < end


def _info_value(info: str, key: str) -> str | None:
    token = key + "="
    for part in info.split(";"):
        if part.startswith(token):
            return part[len(token):]
    return None


def _biallelic_counts(ac: str) -> tuple[int, int] | None:
    bits = ac.split(",")
    if len(bits) != 2:
        return None
    try:
        return int(float(bits[0])), int(float(bits[1]))
    except ValueError:
        return None


def _flush_het_chunk(
    chunk: list[tuple[float, float, float, str, int]],
    *,
    f_panel: float,
    alpha: float,
    handle,
    exon_handle=None,
    exon_starts: list[int] | None = None,
    exon_intervals: list[tuple[int, int]] | None = None,
) -> tuple[int, int]:
    if not chunk:
        return 0, 0
    het = np.asarray([row[0] for row in chunk], dtype=float)
    mac = np.asarray([row[1] for row in chunk], dtype=float)
    called = np.asarray([row[2] for row in chunk], dtype=float)
    p_values = np.asarray(
        p_excess_het_binomial(het, mac, f_panel, n_diploid=called),
        dtype=float,
    ).reshape(-1)
    kept = 0
    exon_kept = 0
    for row, p_value in zip(chunk, p_values):
        if float(p_value) <= alpha:
            continue
        handle.write(row[3] + "\n")
        kept += 1
        if exon_handle is not None and position_in_intervals(int(row[4]), exon_starts or [], exon_intervals or []):
            exon_handle.write(row[3] + "\n")
            exon_kept += 1
    chunk.clear()
    return kept, exon_kept


def filter_pvar_panel(
    pvar_path: str | Path,
    bed_path: str | Path,
    *,
    f_panel: float,
    output_ids: str | Path,
    output_counts: str | Path,
    min_mac: int = 5,
    alpha: float = 1e-6,
    chunk_size: int = HET_CHUNK,
    exon_bed_path: str | Path | None = None,
    output_exon_ids: str | Path | None = None,
    chrom: str | None = None,
) -> dict[str, int | float]:
    """Keep sites with MAC, PopDep membership, then excess-het P above ``alpha``.

    The three tests are applied in that order. MAC is ``min(AC)`` from the
    pvar INFO field (all samples). PopDep uses the BED. Excess heterozygosity
    is the upper tail ``P(H >= HT | MAC, F)`` and a site is kept only when
    that P is strictly greater than ``alpha``.
    """

    intervals = load_half_open_intervals(bed_path)
    starts = [start for start, _end in intervals]
    exon_intervals = (
        load_half_open_intervals(exon_bed_path, chrom=chrom) if exon_bed_path else []
    )
    exon_starts = [start for start, _end in exon_intervals]
    output_ids = Path(output_ids)
    output_ids.parent.mkdir(parents=True, exist_ok=True)
    exon_path = Path(output_exon_ids) if output_exon_ids else None

    n_rows = 0
    n_bad = 0
    n_mac = 0
    n_mac_popdep = 0
    n_pass = 0
    n_exon = 0
    chunk: list[tuple[float, float, float, str, int]] = []

    exon_out = exon_path.open("w", encoding="utf-8") if exon_path else None
    with output_ids.open("w", encoding="utf-8") as out, _open_text(pvar_path) as handle:
        for line in handle:
            if not line or line[0] == "#":
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6:
                n_bad += 1
                continue
            n_rows += 1
            try:
                pos = int(parts[1])
            except ValueError:
                n_bad += 1
                continue
            variant_id = parts[2]
            ac = _info_value(parts[5], "AC")
            ht = _info_value(parts[5], "HT")
            nz = _info_value(parts[5], "NZ")
            counts = _biallelic_counts(ac) if ac else None
            if counts is None or ht is None or nz is None:
                n_bad += 1
                continue
            try:
                het = int(float(ht))
                called = int(float(nz))
            except ValueError:
                n_bad += 1
                continue
            mac = min(counts)
            if mac < min_mac:
                continue
            n_mac += 1
            if not position_in_intervals(pos, starts, intervals):
                continue
            n_mac_popdep += 1
            chunk.append((float(het), float(mac), float(called), variant_id, pos))
            if len(chunk) >= chunk_size:
                passed, exon_passed = _flush_het_chunk(
                    chunk, f_panel=f_panel, alpha=alpha, handle=out,
                    exon_handle=exon_out, exon_starts=exon_starts, exon_intervals=exon_intervals,
                )
                n_pass += passed
                n_exon += exon_passed
        passed, exon_passed = _flush_het_chunk(
            chunk, f_panel=f_panel, alpha=alpha, handle=out,
            exon_handle=exon_out, exon_starts=exon_starts, exon_intervals=exon_intervals,
        )
        n_pass += passed
        n_exon += exon_passed
    if exon_out is not None:
        exon_out.close()

    stats: dict[str, int | float] = {
        "n_rows": n_rows,
        "n_bad_info": n_bad,
        "n_mac": n_mac,
        "n_mac_popdep": n_mac_popdep,
        "n_pass": n_pass,
        "n_exon": n_exon,
        "min_mac": int(min_mac),
        "alpha": float(alpha),
        "f_panel": float(f_panel),
    }
    save_df_to_tsv(pd.DataFrame([stats]), str(output_counts))
    print(
        f"panel filter: rows={n_rows} mac={n_mac} popdep={n_mac_popdep} "
        f"pass={n_pass} bad={n_bad}"
    )
    return stats


GCOUNT_COLUMNS = ("POS", "ID", "HOM_REF_CT", "HET_REF_ALT_CTS", "TWO_ALT_GENO_CTS")
GCOUNT_CHUNK = 2_000_000


def filter_gcount_panel(
    gcount_path: str | Path,
    bed_path: str | Path,
    *,
    f_panel: float | None,
    output_ids: str | Path,
    output_counts: str | Path,
    min_mac: int = 5,
    alpha: float = 1e-6,
    chunk_size: int = GCOUNT_CHUNK,
    labels: dict[str, str] | None = None,
) -> dict[str, int | float | str]:
    """MAC, PopDep and optional excess-het filters on a plink2 ``--geno-counts`` table.

    Same three tests, in the same order, as :func:`filter_pvar_panel`, but the
    counts come from the samples that were kept for the ``--geno-counts`` run
    rather than from the caller's all-sample INFO field. The table must be
    biallelic and carry ``cols=chrom,pos,homref,refalt,altxy`` (plink2 always
    writes ``ID``).

    ``n_polymorphic`` (MAC >= 1 in the kept samples) is reported separately so
    sites made monomorphic by the sample filter are not mistaken for the MAC
    filter's own effect. ``labels`` adds constant columns (chromosome,
    sub-genome) to the counts table. ``f_panel=None`` skips the excess-het
    test: ``n_pass`` then equals ``n_mac_popdep`` and ``het_filter`` is False.
    """

    intervals = load_half_open_intervals(bed_path)
    starts = np.asarray([start for start, _end in intervals], dtype=np.int64)
    ends = np.asarray([end for _start, end in intervals], dtype=np.int64)
    output_ids = Path(output_ids)
    output_ids.parent.mkdir(parents=True, exist_ok=True)

    totals = dict.fromkeys(("n_rows", "n_polymorphic", "n_mac", "n_mac_popdep", "n_pass"), 0)
    reader = pd.read_csv(
        gcount_path,
        sep="\t",
        usecols=list(GCOUNT_COLUMNS),
        dtype={"ID": str},
        chunksize=int(chunk_size),
    )
    with output_ids.open("w", encoding="utf-8") as out:
        for chunk in reader:
            hom_ref = chunk["HOM_REF_CT"].to_numpy(dtype=np.int64)
            het = chunk["HET_REF_ALT_CTS"].to_numpy(dtype=np.int64)
            hom_alt = chunk["TWO_ALT_GENO_CTS"].to_numpy(dtype=np.int64)
            pos0 = chunk["POS"].to_numpy(dtype=np.int64) - 1
            mac = np.minimum(2 * hom_ref + het, 2 * hom_alt + het)
            totals["n_rows"] += len(chunk)
            totals["n_polymorphic"] += int((mac >= 1).sum())

            mask = mac >= int(min_mac)
            totals["n_mac"] += int(mask.sum())
            if len(starts):
                index = np.searchsorted(starts, pos0, side="right") - 1
                mask &= (index >= 0) & (pos0 < ends[np.clip(index, 0, None)])
            else:
                mask[:] = False
            totals["n_mac_popdep"] += int(mask.sum())

            if f_panel is None:
                passed = chunk["ID"].to_numpy()[mask]
                totals["n_pass"] += len(passed)
                if len(passed):
                    out.write("\n".join(passed) + "\n")
            elif mask.any():
                called = hom_ref[mask] + het[mask] + hom_alt[mask]
                p_values = np.asarray(
                    p_excess_het_binomial(het[mask], mac[mask], f_panel, n_diploid=called),
                    dtype=float,
                ).reshape(-1)
                passed = chunk["ID"].to_numpy()[mask][p_values > float(alpha)]
                totals["n_pass"] += len(passed)
                if len(passed):
                    out.write("\n".join(passed) + "\n")

    stats: dict[str, int | float | str] = dict(labels or {})
    stats.update(totals)
    het_filter = f_panel is not None
    stats.update(
        {
            "min_mac": int(min_mac),
            "het_filter": het_filter,
            "alpha": float(alpha) if het_filter else float("nan"),
            "f_panel": float(f_panel) if het_filter else float("nan"),
        }
    )
    save_df_to_tsv(pd.DataFrame([stats]), str(output_counts), float_format="%.6g")
    print(
        f"gcount panel filter: rows={totals['n_rows']} polymorphic={totals['n_polymorphic']} "
        f"mac={totals['n_mac']} popdep={totals['n_mac_popdep']} pass={totals['n_pass']}"
    )
    return stats


def write_excess_het_keep_ids(
    gcount_path: str | Path,
    output_ids: str | Path,
    *,
    f_panel: float,
    alpha: float = 1e-6,
    chunk_size: int = GCOUNT_CHUNK,
) -> int:
    """Write IDs whose excess-het tail is strictly greater than ``alpha``.

    The table is a biallelic plink2 ``--geno-counts`` file. The binomial uses
    the called sample count, so the frequency is MAC / (2N). MAC 0 and H 0
    have tail probability 1 and are kept. A site is dropped when P <= alpha.
    """

    output_ids = Path(output_ids)
    output_ids.parent.mkdir(parents=True, exist_ok=True)
    n_kept = 0
    reader = pd.read_csv(
        gcount_path,
        sep="\t",
        usecols=list(GCOUNT_COLUMNS),
        dtype={"ID": str},
        chunksize=int(chunk_size),
    )
    with output_ids.open("w", encoding="utf-8") as out:
        for chunk in reader:
            hom_ref = chunk["HOM_REF_CT"].to_numpy(dtype=np.int64)
            het = chunk["HET_REF_ALT_CTS"].to_numpy(dtype=np.int64)
            hom_alt = chunk["TWO_ALT_GENO_CTS"].to_numpy(dtype=np.int64)
            mac = np.minimum(2 * hom_ref + het, 2 * hom_alt + het)
            called = (hom_ref + het + hom_alt).astype(float)
            p_values = np.asarray(
                p_excess_het_binomial(het, mac, float(f_panel), n_diploid=called),
                dtype=float,
            ).reshape(-1)
            passed = chunk["ID"].to_numpy()[p_values > float(alpha)]
            n_kept += int(len(passed))
            if len(passed):
                out.write("\n".join(str(variant_id) for variant_id in passed) + "\n")
    print(f"excess-het keep F={f_panel:g} P>{alpha:g}: {n_kept}")
    return n_kept


def write_maf_above_ids(
    afreq_path: str | Path,
    output_ids: str | Path,
    *,
    min_maf: float = 0.01,
) -> int:
    """Write variant IDs whose minor-allele frequency is strictly above ``min_maf``."""

    frame = load_df_generic(str(afreq_path))
    if frame is None or frame.empty:
        raise ValueError(f"Empty afreq: {afreq_path}")
    if "ID" not in frame.columns or "ALT_FREQS" not in frame.columns:
        raise ValueError(f"afreq missing ID or ALT_FREQS: {afreq_path}")
    freq = pd.to_numeric(frame["ALT_FREQS"], errors="coerce").to_numpy(dtype=float)
    # Round so 1 - 0.99 does not become 0.010000000000000009 and slip past the cut.
    maf = np.round(np.minimum(freq, 1.0 - freq), 8)
    keep = frame.loc[maf > float(min_maf), "ID"].astype(str)
    output_ids = Path(output_ids)
    output_ids.parent.mkdir(parents=True, exist_ok=True)
    output_ids.write_text("".join(f"{variant_id}\n" for variant_id in keep), encoding="utf-8")
    print(f"maf>{min_maf}: {len(keep)} of {len(frame)}")
    return int(len(keep))
