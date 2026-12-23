"""Locate low-IBS segments in combine-name pairs that failed the merge cutoff.

The final combine map merges two samples only when their hom-SNP IBS clears the
merge cutoff. A failed pair can fail in two very different ways:

* **genome-wide low IBS** — the samples are simply different germplasms, or one
  of them has too little callable sequence; or
* **a segmental drop** — most of the genome is nearly identical while one
  contiguous region is clearly different, the signature of a hybrid, an
  introgression, or a sample assembled from more than one individual.

This module scores every failed pair window by window, calls contiguous runs of
low-IBS windows, and separates those two cases. High-IBS merged pairs are scored
with the same code as a negative control, and windows where many unrelated pairs
dip at once are reported separately because a shared dip is far more likely a
reference/mappability artefact than independent recombination.

Library only: paths come from the Nextflow caller; there is no CLI entry point.
"""

from __future__ import annotations

import logging
import re
from collections.abc import Iterable, Sequence
from pathlib import Path

import numpy as np
import pandas as pd

from genetics.genomics.sample.identity import (
    _fam_iids,
    _iter_bed_snp_dosages,
    _plink1_path,
    is_snp_alleles,
)
from infra.utils.errors import fail
from infra.utils.graph import (
    LEGEND_FONT_SIZE,
    TITLE_FONT_SIZE,
    plot_grouped_histogram,
    plot_line_panels,
    plot_scatter_with_thresholds,
)
from infra.utils.io import save_df_to_tsv
from infra.wheat.ref_v1 import (
    get_centromere_end,
    get_centromere_start,
    get_ref_chromosome_length,
    is_ref_v1_chr_name,
    plink_segment_to_ref_position,
)

logger = logging.getLogger(__name__)

PLOIDY_SUBGENOMES = {
    "AABBDD": "ABD",
    "AABB": "AB",
    "DD": "D",
    "AA": "A",
    "SS": "B",
}
SUBGENOME_ORDER = ("A", "B", "D")

# Pair classes returned by :func:`classify_pairs`.
CLASS_SEGMENTAL = "segmental"
CLASS_MOSAIC = "mosaic"
CLASS_PATCHY = "patchy"
CLASS_SHARED_SEGMENT = "shared_segment"
CLASS_SHARED_ONLY = "shared_low_only"
CLASS_GENOME_WIDE = "genome_wide_low"
CLASS_UNIFORM = "uniform_intermediate"
CLASS_NO_LOW = "no_low_window"
CLASS_SPARSE = "sparse"
CLASS_NO_DATA = "no_data"
PAIR_CLASS_ORDER = (
    CLASS_SEGMENTAL,
    CLASS_MOSAIC,
    CLASS_PATCHY,
    CLASS_SHARED_SEGMENT,
    CLASS_SHARED_ONLY,
    CLASS_GENOME_WIDE,
    CLASS_UNIFORM,
    CLASS_NO_LOW,
    CLASS_SPARSE,
    CLASS_NO_DATA,
)
PAIR_CLASS_COLORS = {
    CLASS_SEGMENTAL: "#c44e52",
    CLASS_MOSAIC: "#dd8452",
    CLASS_PATCHY: "#eb6834",
    CLASS_SHARED_SEGMENT: "#64b5cd",
    CLASS_SHARED_ONLY: "#937860",
    CLASS_GENOME_WIDE: "#8172b2",
    CLASS_UNIFORM: "#4c72b0",
    CLASS_NO_LOW: "#1baf7a",
    CLASS_SPARSE: "#7f7f7f",
    CLASS_NO_DATA: "#bcbcbc",
}
SET_COLORS = {
    "not merged": "#2a78d6",
    "merged control": "#1baf7a",
}

WINDOW_COLUMNS = [
    "set",
    "pair_key",
    "germplasm_name",
    "sample1",
    "sample2",
    "subgenome",
    "chrom",
    "plink_chrom",
    "start",
    "end",
    "n_sites",
    "n_comp",
    "n_match",
    "hom_ibs",
    "is_tested",
    "bg_frac_low",
    "bg_median_ibs",
    "bg_n_pairs",
]


def pair_subgenomes(ploidy1: str, ploidy2: str) -> str:
    """Return the subgenomes both samples carry, in ``A``/``B``/``D`` order."""
    first = PLOIDY_SUBGENOMES.get(str(ploidy1).strip().upper(), "")
    second = PLOIDY_SUBGENOMES.get(str(ploidy2).strip().upper(), "")
    return "".join(sg for sg in "ABD" if sg in first and sg in second)


def load_map_pairs(
    decisions_path: str | Path,
    reference_pairs_path: str | Path,
    *,
    include_merged: bool = False,
    include_unmerged: bool = True,
    exclude_sources: Sequence[str] = ("Watkins",),
    ploidy_filter: Sequence[str] | None = None,
    combine_map_path: str | Path | None = None,
    samples_path: str | Path | None = None,
) -> pd.DataFrame:
    """Load merge pairs from the final combine-map edge list.

    ``combine_map.pair_decisions.tsv`` is the single source of truth for the
    merge outcome: ``merges`` is the released decision (hom-SNP IBS > 0.999) and
    ``sources`` names the cohorts the pair spans. Watkins pairs are excluded by
    default because they merge unconditionally, so their IBS says nothing about
    the rule.

    ``include_merged`` and ``include_unmerged`` select which side of the released
    decision to keep: merged only (negative control), unmerged only (review), or
    both. ``ploidy_filter`` (e.g. ``["AABBDD"]``) restricts the pairs to one
    ploidy class, which is what a cohort-restricted set such as the hexaploid
    library needs. ``combine_map_path`` is only used to turn the
    ``germplasm_key`` UUID into a readable name for plot titles.

    The decision table carries no ploidy. A pair is resolved from the published
    pair table first, then from the per-sample ploidy table (``samples_path``,
    needed for cohorts such as IPK that are absent from the WAP/VMap3 pair
    table); a pair that resolves by neither is skipped and counted, never
    guessed.
    """
    path = Path(decisions_path)
    if not path.exists():
        fail(f"Pair-decision table not found: {path}")
    decisions = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    required = {"sample1", "sample2", "hom_ibs", "merges", "sources"}
    missing = required.difference(decisions.columns)
    if missing:
        fail(f"{path} is missing columns: {sorted(missing)}")

    merged_flag = decisions["merges"].str.lower().isin(("true", "1", "yes"))
    keep_mask = pd.Series(False, index=decisions.index)
    if include_merged:
        keep_mask |= merged_flag
    if include_unmerged:
        keep_mask |= ~merged_flag
    if exclude_sources:
        keep_mask &= ~decisions["sources"].isin(set(exclude_sources))
    selected = decisions.loc[keep_mask].copy()
    if selected.empty:
        fail(f"No pairs selected from {path}")

    names: dict[str, str] = {}
    if combine_map_path is not None:
        map_file = Path(combine_map_path)
        if map_file.exists():
            combine = pd.read_csv(
                map_file, sep="\t", dtype=str, keep_default_na=False
            )
            for key, name in zip(
                combine.get("germplasm_id", []), combine.get("germplasm_name", [])
            ):
                if key and name and key not in names:
                    names[key] = name
        else:
            logger.warning("combine map not found for name lookup: %s", map_file)

    reference = pd.read_csv(
        Path(reference_pairs_path), sep="\t", dtype=str, keep_default_na=False
    )
    ploidy: dict[tuple[str, str], tuple[str, str]] = {}
    for _, row in reference.iterrows():
        first, second = str(row["sample1"]), str(row["sample2"])
        ploidy[(first, second)] = (row["ploidy1"], row["ploidy2"])
        ploidy[(second, first)] = (row["ploidy2"], row["ploidy1"])

    sample_ploidy: dict[str, str] = {}
    sample_subgenomes: dict[str, str] = {}
    if samples_path is not None:
        samples_file = Path(samples_path)
        if not samples_file.exists():
            fail(f"Sample ploidy table not found: {samples_file}")
        samples = pd.read_csv(
            samples_file, sep="\t", dtype=str, keep_default_na=False
        )
        missing = {"Sample", "ploidy"}.difference(samples.columns)
        if missing:
            fail(f"{samples_file} is missing columns: {sorted(missing)}")
        for _, row in samples.iterrows():
            name = str(row["Sample"]).strip()
            sample_ploidy[name] = str(row["ploidy"]).strip()
            sample_subgenomes[name] = str(row.get("subgenomes", "")).strip()

    def pair_ploidy(first: str, second: str) -> tuple[str, str] | None:
        found = ploidy.get((first, second))
        if found is not None and found[0] and found[1]:
            return found
        one = sample_ploidy.get(first, "")
        two = sample_ploidy.get(second, "")
        if one and two:
            return (one, two)
        return None

    def pair_sg(first: str, second: str, ploidies: tuple[str, str]) -> str:
        first_sg = sample_subgenomes.get(first, "") or PLOIDY_SUBGENOMES.get(
            str(ploidies[0]).upper(), ""
        )
        second_sg = sample_subgenomes.get(second, "") or PLOIDY_SUBGENOMES.get(
            str(ploidies[1]).upper(), ""
        )
        return "".join(sg for sg in "ABD" if sg in first_sg and sg in second_sg)

    rows: list[dict] = []
    skipped_no_ploidy = 0
    skipped_no_subgenome = 0
    skipped_ploidy = 0
    for _, row in selected.iterrows():
        first, second = sorted(
            (str(row["sample1"]).strip(), str(row["sample2"]).strip())
        )
        ploidies = pair_ploidy(first, second)
        if ploidies is None:
            skipped_no_ploidy += 1
            continue
        if ploidy_filter:
            allowed = {str(value).strip().upper() for value in ploidy_filter}
            if str(ploidies[0]).upper() not in allowed or str(
                ploidies[1]
            ).upper() not in allowed:
                skipped_ploidy += 1
                continue
        subgenomes = pair_sg(first, second, ploidies)
        if not subgenomes:
            skipped_no_subgenome += 1
            continue
        key = str(row.get("germplasm_key", "")).strip()
        is_merged = str(row["merges"]).lower() in {"true", "1", "yes"}
        rows.append(
            {
                "set": "merged control" if is_merged else "not merged",
                "pair_key": f"{key or 'pair'}|{first}|{second}",
                "germplasm_name": names.get(key, key),
                "sample1": first,
                "sample2": second,
                "ploidy1": ploidies[0],
                "ploidy2": ploidies[1],
                "subgenomes": subgenomes,
                "pair_type": str(row.get("sources", "")).strip(),
                "hom_ibs": pd.to_numeric(row.get("hom_ibs", ""), errors="coerce"),
                "coverage_min": np.nan,
                "check_status": "merges_true" if is_merged else "merges_false",
            }
        )
    if skipped_no_ploidy or skipped_no_subgenome or skipped_ploidy:
        logger.warning(
            "%s pairs had no ploidy in %s, %s shared no subgenome and %s were "
            "filtered by ploidy; skipped",
            skipped_no_ploidy,
            reference_pairs_path,
            skipped_no_subgenome,
            skipped_ploidy,
        )
    if not rows:
        fail(f"No usable pairs from {path}")
    pairs = pd.DataFrame(rows)
    logger.info(
        "Combine-map pairs: %s selected -> %s",
        len(pairs),
        pairs["set"].value_counts().to_dict(),
    )
    return pairs



def write_keep_files(
    pairs: pd.DataFrame,
    workdir: str | Path,
    subgenomes: Iterable[str] = SUBGENOME_ORDER,
) -> dict[str, Path]:
    """Write one PLINK ``--keep`` list per subgenome (FID 0 + sample ID)."""
    outdir = Path(workdir)
    outdir.mkdir(parents=True, exist_ok=True)
    paths: dict[str, Path] = {}
    for sg in subgenomes:
        selected = pairs.loc[pairs["subgenomes"].str.contains(sg, regex=False)]
        samples = sorted(set(selected["sample1"]) | set(selected["sample2"]))
        if not samples:
            logger.warning("No pairs carry subgenome %s; keeping nobody", sg)
        path = outdir / f"keep.{sg}.txt"
        path.write_text("".join(f"0\t{sample}\n" for sample in samples))
        paths[sg] = path
        logger.info("keep.%s.txt: %s pairs, %s samples", sg, len(selected), len(samples))
    return paths


def _natural_chrom_key(chrom: str) -> tuple[int, str]:
    digits = re.sub(r"\D", "", str(chrom))
    return (int(digits) if digits else 10**9, str(chrom))


def _emitted_pair_frame(
    pair_index: np.ndarray,
    values: dict[str, np.ndarray],
    n_sites: int,
    chrom: str,
    plink_chrom: str,
    start: int,
    end: int,
) -> pd.DataFrame:
    frame = pd.DataFrame(values)
    frame.insert(0, "pair_index", pair_index)
    frame["n_sites"] = int(n_sites)
    frame["chrom"] = str(chrom)
    frame["plink_chrom"] = str(plink_chrom)
    frame["start"] = int(start)
    frame["end"] = int(end)
    return frame


def plink_chrom_ref_offsets(
    plink_chroms: Iterable[str],
) -> dict[str, tuple[str, int]]:
    """Map a pvar ``#CHROM`` token to ``(ref chromosome, ref_start)``.

    Two codings exist on disk and both must land on the linear reference
    coordinate, otherwise one chromosome is split into two apparent chromosomes:

    - arm-numbered pfiles (``5``/``6`` are the two arms of ``1D``) -> resolve the
      arm through the vmap4 segment table;
    - already-referenced pfiles (``chr1A`` with whole-chromosome POS, which is
      what ``recode_refchr`` publishes) -> identity, offset 0.
    """
    mapping: dict[str, tuple[str, int]] = {}
    for token in plink_chroms:
        key = str(token)
        if key in mapping:
            continue
        if is_ref_v1_chr_name(key):
            token_name = key[3:] if key.startswith("chr") else key
            mapping[key] = (str(token_name), 0)
            continue
        try:
            ref_chrom, ref_start = plink_segment_to_ref_position(int(key), 0)
        except ValueError:
            continue
        mapping[key] = (str(ref_chrom), int(ref_start))
    return mapping


def windowed_hom_ibs(
    bed_prefix: str | Path,
    pairs: pd.DataFrame,
    subgenome: str,
    *,
    window_bp: int = 1_000_000,
    min_hom: int = 50,
    bg_low_max: float = 0.98,
    compute_background: bool = True,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Per-window hom-SNP IBS for every pair on one subgenome.

    Windows are 1 Mb bins on the *linear vmap4 reference* chromosome, so a
    chromosome split into two PLINK arms is scored as one chromosome. Every
    window with at least one site where both samples are homozygous is emitted;
    ``is_tested`` marks the ones that reach ``min_hom`` sites, and only those
    feed the segment call. A window below the floor is kept so a plot can show
    the hole instead of dropping the position silently. Every window also carries a population background computed
    over all pairs of kept samples (``bg_frac_low`` and ``bg_median_ibs``), so a
    pair that is low only because the locus is hypervariable across the cohort
    can be told apart from a pair-private drop.

    Returns ``(windows, totals)`` where ``totals`` holds the whole-subgenome
    ``n_comp``/``n_match`` used as each pair's genome-wide baseline.

    ``compute_background`` can be turned off when only the per-pair values are
    wanted. The background costs a median over every sample pair of the cohort,
    i.e. O(n_samples^2) per window - at a few thousand samples that dominates the
    run by more than an order of magnitude, and none of the pair-level gate
    quantities (window IBS, scored-window count, bad-block structure) reads it.
    The three ``bg_*`` columns are then NaN rather than wrong.
    """
    prefix = str(bed_prefix)
    selected = pairs.loc[
        pairs["subgenomes"].str.contains(subgenome, regex=False)
    ].reset_index(drop=True)
    if selected.empty:
        return (
            pd.DataFrame(columns=WINDOW_COLUMNS),
            pd.DataFrame(columns=["pair_key", "subgenome", "n_comp_total", "n_match_total"]),
        )

    ids = _fam_iids(prefix)
    id_index = {name: index for index, name in enumerate(ids)}
    involved = sorted(set(selected["sample1"]) | set(selected["sample2"]))
    missing = [name for name in involved if name not in id_index]
    if missing:
        fail(
            f"{subgenome}: {len(missing)} pair samples absent from {prefix}.fam: "
            f"{missing[:5]}"
        )
    kept = np.array(sorted(id_index[name] for name in involved), dtype=np.int64)
    remap = {int(original): position for position, original in enumerate(kept)}
    left = np.array(
        [remap[id_index[name]] for name in selected["sample1"]], dtype=np.int64
    )
    right = np.array(
        [remap[id_index[name]] for name in selected["sample2"]], dtype=np.int64
    )
    n_pairs = len(selected)

    bim = pd.read_csv(
        _plink1_path(prefix, ".bim"),
        sep=r"\s+",
        engine="python",
        header=None,
        names=["chrom", "vid", "cm", "pos", "a1", "a2"],
        dtype={"chrom": str, "a1": str, "a2": str},
    )
    snp_mask = np.fromiter(
        (is_snp_alleles(a1, a2) for a1, a2 in zip(bim["a1"], bim["a2"])),
        dtype=bool,
        count=len(bim),
    )
    chroms = bim.loc[snp_mask, "chrom"].to_numpy(dtype=object)
    positions = bim.loc[snp_mask, "pos"].to_numpy(dtype=np.int64)
    offsets = plink_chrom_ref_offsets(set(chroms.astype(str)))
    absent = sorted({str(token) for token in chroms} - set(offsets))
    if absent:
        fail(
            f"{subgenome}: PLINK chromosome ids without a vmap4 reference "
            f"segment: {absent}"
        )
    tokens, inverse = np.unique(chroms.astype(str), return_inverse=True)
    ref_names = np.array([offsets[token][0] for token in tokens], dtype=object)
    ref_starts = np.array([offsets[token][1] for token in tokens], dtype=np.int64)
    ref_chroms = ref_names[inverse]
    ref_positions = positions + ref_starts[inverse]
    logger.info(
        "%s: %s SNPs across %s pairs (%s samples); reference chromosomes: %s",
        subgenome,
        len(chroms),
        n_pairs,
        len(kept),
        ",".join(sorted(set(ref_chroms))),
    )

    total_comp = np.zeros(n_pairs, dtype=np.int64)
    total_match = np.zeros(n_pairs, dtype=np.int64)
    rows: list[pd.DataFrame] = []
    buffered: list[np.ndarray] = []
    current_key: tuple[str, int] | None = None
    current_plink: str = ""
    flushed_keys: set[tuple[str, int]] = set()
    n_sites = 0
    background_index = np.triu_indices(len(kept), k=1)

    def flush() -> None:
        nonlocal n_sites
        if current_key is None or n_sites == 0 or not buffered:
            return
        dosage = np.ascontiguousarray(np.vstack(buffered), dtype=np.float32)
        is_h0 = dosage == 0
        is_h2 = dosage == 2
        is_hom = (is_h0 | is_h2).astype(np.float32)
        h0 = is_h0.astype(np.float32)
        h2 = is_h2.astype(np.float32)
        n_match_matrix = h0.T @ h0 + h2.T @ h2
        n_comp_matrix = is_hom.T @ is_hom
        comp = n_comp_matrix[left, right]
        match = n_match_matrix[left, right]
        # Every window that has at least one site with both samples homozygous is
        # emitted; ``is_tested`` marks the ones that clear ``min_hom``. Windows
        # below it are kept so a plot can show a gap instead of silently hiding
        # that the pair had no usable data there.
        emitted = np.flatnonzero(comp >= 1)
        if emitted.size:
            usable = comp[emitted]
            values = {
                "n_comp": usable.astype(np.int64),
                "n_match": match[emitted].astype(np.int64),
                "hom_ibs": np.divide(
                    match[emitted],
                    usable,
                    out=np.full(emitted.size, np.nan, dtype=float),
                    where=usable > 0,
                ),
                "is_tested": (usable >= int(min_hom)),
            }
            if compute_background:
                background_comp = n_comp_matrix[background_index]
                background_match = n_match_matrix[background_index]
                with np.errstate(invalid="ignore", divide="ignore"):
                    background_ibs = np.where(
                        background_comp > 0,
                        background_match / background_comp,
                        np.nan,
                    )
                valid_background = np.isfinite(background_ibs)
                if valid_background.any():
                    background_values = background_ibs[valid_background]
                    bg_frac_low = float(np.mean(background_values <= float(bg_low_max)))
                    bg_median = float(np.median(background_values))
                else:
                    bg_frac_low = np.nan
                    bg_median = np.nan
                bg_n_pairs = int(valid_background.sum())
            else:
                # Not computed on request: the cohort-wide background needs a
                # median over every sample pair per window, which is the dominant
                # cost at thousands of samples and is never read by the gate.
                bg_frac_low = np.nan
                bg_median = np.nan
                bg_n_pairs = 0
            values["bg_frac_low"] = np.full(emitted.size, bg_frac_low)
            values["bg_median_ibs"] = np.full(emitted.size, bg_median)
            values["bg_n_pairs"] = np.full(emitted.size, bg_n_pairs)
            rows.append(
                _emitted_pair_frame(
                    emitted,
                    values,
                    n_sites,
                    current_key[0],
                    current_plink,
                    current_key[1] * int(window_bp),
                    (current_key[1] + 1) * int(window_bp),
                )
            )
        buffered.clear()

    for ref_chrom, plink_chrom, ref_pos, dosage in zip(
        ref_chroms, chroms, ref_positions, _iter_bed_snp_dosages(prefix, snp_only=True)
    ):
        key = (str(ref_chrom), int(ref_pos) // int(window_bp))
        if key != current_key:
            if key in flushed_keys:
                fail(
                    f"{subgenome}: variants for reference chromosome "
                    f"{key[0]} are not contiguous in {prefix}.bim "
                    "(the same window reappears after another chromosome); "
                    "sort the bfile by reference chromosome and position"
                )
            flush()
            if current_key is not None:
                flushed_keys.add(current_key)
            current_key = key
            current_plink = str(plink_chrom)
            n_sites = 0
        value = dosage[kept]
        buffered.append(value)
        is_h0 = value == 0
        is_h2 = value == 2
        is_hom = is_h0 | is_h2
        hom_left = is_hom[left]
        hom_right = is_hom[right]
        comp = hom_left & hom_right
        match = (is_h0[left] & is_h0[right]) | (is_h2[left] & is_h2[right])
        total_comp += comp
        total_match += match
        n_sites += 1
    flush()

    if not rows:
        logger.warning("%s: no window reached %s informative sites", subgenome, min_hom)
        return (
            pd.DataFrame(columns=WINDOW_COLUMNS),
            pd.DataFrame(
                columns=["pair_key", "subgenome", "n_comp_total", "n_match_total"]
            ),
        )

    windows = pd.concat(rows, ignore_index=True)
    meta_columns = [
        "set",
        "pair_key",
        "germplasm_name",
        "sample1",
        "sample2",
        "ploidy1",
        "ploidy2",
        "hom_ibs",
        "coverage_min",
        "check_status",
    ]
    meta = selected[[c for c in meta_columns if c in selected.columns]]
    meta = meta.rename(columns={"hom_ibs": "pair_hom_ibs"})
    meta.insert(0, "pair_index", np.arange(len(meta)))
    windows = windows.merge(meta, on="pair_index", how="left")
    windows["subgenome"] = subgenome

    totals = pd.DataFrame(
        {
            "pair_key": meta["pair_key"],
            "subgenome": subgenome,
            "n_comp_total": total_comp,
            "n_match_total": total_match,
        }
    )
    totals["genome_hom_ibs"] = np.divide(
        totals["n_match_total"],
        totals["n_comp_total"],
        out=np.full(len(totals), np.nan, dtype=float),
        where=totals["n_comp_total"] > 0,
    )
    windows = windows.drop(columns=["pair_index"])
    trailing = [
        "ploidy1",
        "ploidy2",
        "pair_hom_ibs",
        "coverage_min",
        "check_status",
    ]
    return windows[WINDOW_COLUMNS + [c for c in trailing if c in windows.columns]], totals


def detect_segments(
    windows: pd.DataFrame,
    totals: pd.DataFrame,
    *,
    low_max: float = 0.98,
    high_min: float = 0.995,
    bg_max_frac: float = 0.1,
    max_gap_windows: int = 1,
    min_run_mb: float = 5.0,
    min_segment_sites: int = 100,
    min_tested_frac: float = 0.2,
    min_high_frac: float = 0.5,
    min_private_windows: int = 5,
    min_mismatch: int = 2,
    window_bp: int = 1_000_000,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Call contiguous low-IBS runs and classify each pair.

    Two absolute levels separate "same germplasm" from "different germplasm"
    windows instead of a relative drop: a window is *high* when its IBS reaches
    ``high_min`` (duplicate-like) and *low* when it falls to ``low_max`` or
    below. A relative threshold is not usable here because ordinary genome-wide
    relatedness variation already produces multi-megabase dips below a pair's
    own mean, which would be misread as recombination.

    A low window needs at least ``min_mismatch`` disagreeing homozygous sites, so
    one genotyping error cannot flag it: at the ``min_hom`` floor a single
    mismatch already puts a window below 0.98.

    A low window only counts towards a segment when the population background
    is *not* also low there (``bg_frac_low <= bg_max_frac``). Shared
    hypervariable loci otherwise dominate every pair and would be reported as
    recombination in nearly all of them.

    Consecutive private low windows (allowing up to ``max_gap_windows`` missing
    windows) form a segment; only segments of at least ``min_run_mb`` and
    ``min_segment_sites`` informative sites are kept.

    Only windows with ``is_tested`` set take part in the call and in the
    per-pair aggregates; the untested rows are carried through so a plot can show
    them as a gap.

    Returns ``(pair_summary, segments, windows)`` where ``windows`` carries the
    per-pair ``is_tested``/``is_low``/``is_private_low``/``is_high`` flags.
    """
    if windows.empty:
        empty = pd.DataFrame()
        return empty, empty, windows

    windows = windows.merge(
        totals[["pair_key", "subgenome", "genome_hom_ibs", "n_comp_total"]],
        on=["pair_key", "subgenome"],
        how="left",
    )
    if "is_tested" not in windows.columns:
        windows["is_tested"] = True
    windows["is_tested"] = windows["is_tested"].astype(bool)
    windows["n_mismatch"] = windows["n_comp"].astype(np.int64) - windows[
        "n_match"
    ].astype(np.int64)
    windows["is_low"] = (
        windows["is_tested"]
        & (windows["hom_ibs"] <= float(low_max))
        & (windows["n_mismatch"] >= int(min_mismatch))
    )
    windows["is_shared_low"] = windows["is_low"] & (
        windows["bg_frac_low"] > float(bg_max_frac)
    )
    windows["is_private_low"] = windows["is_low"] & ~windows["is_shared_low"]
    windows["is_high"] = windows["is_tested"] & (
        windows["hom_ibs"] >= float(high_min)
    )

    group_cols = ["pair_key", "subgenome"]
    chromosome_order = {
        chrom: rank
        for rank, chrom in enumerate(
            sorted(windows["chrom"].unique(), key=_natural_chrom_key)
        )
    }
    windows["chrom_rank"] = windows["chrom"].map(chromosome_order)

    tested = windows.loc[windows["is_tested"]]
    base = (
        tested.groupby(group_cols, sort=False)
        .agg(
            n_windows=("hom_ibs", "size"),
            n_low=("is_low", "sum"),
            n_private_low=("is_private_low", "sum"),
            n_shared_low=("is_shared_low", "sum"),
            n_high=("is_high", "sum"),
            median_window_ibs=("hom_ibs", "median"),
            min_window_ibs=("hom_ibs", "min"),
            n_comp_kept=("n_comp", "sum"),
            genome_hom_ibs=("genome_hom_ibs", "first"),
            n_comp_total=("n_comp_total", "first"),
        )
        .reset_index()
    )
    base["frac_low"] = base["n_low"] / base["n_windows"].clip(lower=1)
    base["frac_private_low"] = (
        base["n_private_low"] / base["n_windows"].clip(lower=1)
    )
    base["frac_high"] = base["n_high"] / base["n_windows"].clip(lower=1)
    base["total_low_mb"] = base["n_low"] * float(window_bp) / 1e6
    base["private_low_mb"] = base["n_private_low"] * float(window_bp) / 1e6
    base["shared_low_mb"] = base["n_shared_low"] * float(window_bp) / 1e6
    # The denominator stays "every window the pair covers", tested or not, so
    # ``tested_frac`` keeps meaning "how much of the genome could be scored".
    windows_per_subgenome = (
        windows[["subgenome", "chrom", "start"]]
        .drop_duplicates()
        .groupby("subgenome")
        .size()
        .rename("n_windows_in_subgenome")
    )
    base = base.merge(windows_per_subgenome, on="subgenome", how="left")
    base["tested_frac"] = (
        base["n_windows"] / base["n_windows_in_subgenome"].clip(lower=1)
    )

    low = windows.loc[windows["is_private_low"]].copy()
    segments = _segments_from_windows(
        low,
        max_gap_windows=max_gap_windows,
        min_run_mb=min_run_mb,
        min_segment_sites=min_segment_sites,
        window_bp=window_bp,
    )

    if segments.empty:
        base["n_segments"] = 0
        base["total_segment_mb"] = 0.0
        base["longest_run_mb"] = 0.0
        base["longest_run_chrom"] = ""
        base["longest_run_start"] = np.nan
        base["longest_run_end"] = np.nan
        base["segment_mean_ibs"] = np.nan
    else:
        agg = (
            segments.groupby(group_cols)
            .agg(
                n_segments=("length_bp", "size"),
                total_segment_mb=("length_bp", lambda values: values.sum() / 1e6),
                longest_run_mb=("length_bp", lambda values: values.max() / 1e6),
            )
            .reset_index()
        )
        longest = (
            segments.sort_values("length_bp", ascending=False)
            .drop_duplicates(group_cols)
            .rename(
                columns={
                    "chrom": "longest_run_chrom",
                    "start": "longest_run_start",
                    "end": "longest_run_end",
                    "mean_ibs": "segment_mean_ibs",
                }
            )[group_cols + [
                "longest_run_chrom",
                "longest_run_start",
                "longest_run_end",
                "segment_mean_ibs",
            ]]
        )
        base = base.merge(agg, on=group_cols, how="left").merge(
            longest, on=group_cols, how="left"
        )

    base["pair_class"] = [
        _classify(
            n_windows=int(row.n_windows),
            n_private_low=int(row.n_private_low),
            frac_low=float(row.frac_low),
            frac_high=float(row.frac_high),
            median_window_ibs=float(row.median_window_ibs),
            tested_frac=float(row.tested_frac),
            longest_run_mb=float(row.longest_run_mb),
            has_recurrent_segment=False,
            min_run_mb=min_run_mb,
            min_tested_frac=min_tested_frac,
            min_high_frac=min_high_frac,
            min_private_windows=min_private_windows,
            low_max=low_max,
        )
        for row in base.itertuples()
    ]
    base = base.merge(
        windows[group_cols + [
            "germplasm_name",
            "sample1",
            "sample2",
            "set",
            "coverage_min",
            "pair_hom_ibs",
            "check_status",
        ]]
        .drop_duplicates(group_cols),
        on=group_cols,
        how="left",
    )
    return base, segments, windows


def _segments_from_windows(
    low: pd.DataFrame,
    *,
    max_gap_windows: int,
    min_run_mb: float,
    min_segment_sites: int,
    window_bp: int,
) -> pd.DataFrame:
    """Collapse sorted low windows into runs, keeping long well-supported ones."""
    columns = [
        "pair_key",
        "subgenome",
        "chrom",
        "start",
        "end",
        "length_bp",
        "n_windows",
        "n_comp",
        "n_match",
        "mean_ibs",
        "min_ibs",
    ]
    if low.empty:
        return pd.DataFrame(columns=columns)

    grouped = low.sort_values(["pair_key", "subgenome", "chrom_rank", "start"])
    keys = ["pair_key", "subgenome"]
    previous_end = grouped.groupby(keys, sort=False)["end"].shift()
    previous_chrom = grouped.groupby(keys, sort=False)["chrom"].shift()
    new_run = (
        (grouped["chrom"] != previous_chrom)
        | (
            grouped["start"] - previous_end
            > int(max_gap_windows) * int(window_bp)
        )
    )
    grouped = grouped.assign(run_id=new_run.groupby(
        [grouped["pair_key"], grouped["subgenome"]]
    ).cumsum())

    runs = (
        grouped.groupby([*keys, "run_id"], sort=False)
        .agg(
            chrom=("chrom", "first"),
            start=("start", "min"),
            end=("end", "max"),
            n_windows=("hom_ibs", "size"),
            n_comp=("n_comp", "sum"),
            n_match=("n_match", "sum"),
            min_ibs=("hom_ibs", "min"),
        )
        .reset_index()
    )
    runs["length_bp"] = runs["end"] - runs["start"]
    runs["mean_ibs"] = np.divide(
        runs["n_match"],
        runs["n_comp"],
        out=np.full(len(runs), np.nan, dtype=float),
        where=runs["n_comp"] > 0,
    )
    runs = runs.loc[
        (runs["length_bp"] >= float(min_run_mb) * 1e6)
        & (runs["n_comp"] >= int(min_segment_sites))
    ]
    if runs.empty:
        return pd.DataFrame(columns=columns)
    runs = runs[columns].sort_values(
        ["pair_key", "subgenome", "length_bp"], ascending=[True, True, False]
    )
    return runs.reset_index(drop=True)


def _classify(
    *,
    n_windows: int,
    n_private_low: int,
    frac_low: float,
    frac_high: float,
    median_window_ibs: float,
    tested_frac: float,
    longest_run_mb: float,
    has_recurrent_segment: bool,
    min_run_mb: float,
    min_tested_frac: float,
    min_high_frac: float,
    min_private_windows: int,
    low_max: float,
) -> str:
    if n_windows == 0:
        return CLASS_NO_DATA
    if tested_frac < float(min_tested_frac):
        return CLASS_SPARSE
    if frac_low >= 0.5 or median_window_ibs <= float(low_max):
        return CLASS_GENOME_WIDE
    if longest_run_mb >= float(min_run_mb):
        if frac_high >= float(min_high_frac):
            return CLASS_SEGMENTAL
        return CLASS_MOSAIC
    if n_private_low >= int(min_private_windows):
        return CLASS_PATCHY
    if has_recurrent_segment:
        return CLASS_SHARED_SEGMENT
    if frac_low > 0:
        return CLASS_SHARED_ONLY
    if frac_high >= float(min_high_frac):
        return CLASS_NO_LOW
    return CLASS_UNIFORM


def annotate_segment_recurrence(
    segments: pd.DataFrame,
    *,
    overlap_frac: float = 0.5,
) -> pd.DataFrame:
    """Mark segments that recur in other germplasms at the same coordinates.

    A segment shared with unrelated germplasms is a property of the locus (a
    divergent haplotype block, a collapsed repeat, or a reference artefact),
    not evidence that this pair recombined. Only germplasm-private segments
    survive into the pair class.
    """
    columns = [
        "n_overlapping_pairs",
        "n_overlapping_germplasms",
        "segment_scope",
    ]
    if segments.empty:
        for column in columns:
            segments[column] = pd.Series(dtype=object)
        return segments
    out = segments.copy()
    out["germplasm_key"] = (
        out["pair_key"].astype(str).str.split("|").str[0]
    )
    n_pairs: list[int] = []
    n_germplasms: list[int] = []
    scopes: list[str] = []
    for row in out.itertuples():
        same = out.loc[
            (out["subgenome"] == row.subgenome)
            & (out["chrom"] == row.chrom)
            & (out["pair_key"] != row.pair_key)
        ]
        if same.empty:
            n_pairs.append(0)
            n_germplasms.append(0)
            scopes.append("private")
            continue
        overlap = np.minimum(row.end, same["end"]) - np.maximum(
            row.start, same["start"]
        )
        shorter = np.minimum(
            row.end - row.start, same["end"] - same["start"]
        )
        hit = same.loc[
            (overlap > 0) & (overlap >= float(overlap_frac) * shorter)
        ]
        other_germplasms = hit.loc[
            hit["germplasm_key"] != row.germplasm_key
        ]
        n_pairs.append(int(hit["pair_key"].nunique()))
        n_germplasms.append(int(other_germplasms["germplasm_key"].nunique()))
        scopes.append("private" if other_germplasms.empty else "recurrent")
    out["n_overlapping_pairs"] = n_pairs
    out["n_overlapping_germplasms"] = n_germplasms
    out["segment_scope"] = scopes
    logger.info(
        "Segment recurrence: %s private, %s recurrent",
        int((out["segment_scope"] == "private").sum()),
        int((out["segment_scope"] == "recurrent").sum()),
    )
    return out.drop(columns=["germplasm_key"])


def summarise_private_segments(
    summary: pd.DataFrame,
    segments: pd.DataFrame,
    *,
    min_run_mb: float,
    min_tested_frac: float,
    min_high_frac: float,
    min_private_windows: int,
    low_max: float,
) -> pd.DataFrame:
    """Replace segment statistics with germplasm-private segments only."""
    if summary.empty:
        return summary
    out = summary.copy()
    group_cols = ["pair_key", "subgenome"]
    out["shared_segment_mb"] = out.get("total_segment_mb", 0.0)
    if segments.empty or "segment_scope" not in segments.columns:
        out["shared_segment_mb"] = 0.0
        return out
    private = segments.loc[segments["segment_scope"] == "private"]
    if private.empty:
        out["n_segments"] = 0
        out["total_segment_mb"] = 0.0
        out["longest_run_mb"] = 0.0
        out["longest_run_chrom"] = ""
        out["longest_run_start"] = np.nan
        out["longest_run_end"] = np.nan
        out["segment_mean_ibs"] = np.nan
        out["shared_segment_mb"] = (
            out["total_segment_mb"].fillna(0.0)
        )
    else:
        agg = (
            private.groupby(group_cols)
            .agg(
                n_segments=("length_bp", "size"),
                total_segment_mb=("length_bp", lambda values: values.sum() / 1e6),
                longest_run_mb=("length_bp", lambda values: values.max() / 1e6),
            )
            .reset_index()
        )
        longest = (
            private.sort_values("length_bp", ascending=False)
            .drop_duplicates(group_cols)
            .rename(
                columns={
                    "chrom": "longest_run_chrom",
                    "start": "longest_run_start",
                    "end": "longest_run_end",
                    "mean_ibs": "segment_mean_ibs",
                }
            )[group_cols + [
                "longest_run_chrom",
                "longest_run_start",
                "longest_run_end",
                "segment_mean_ibs",
            ]]
        )
        shared_mb = (
            segments.loc[segments["segment_scope"] == "recurrent"]
            .groupby(group_cols)["length_bp"]
            .sum()
            .div(1e6)
            .rename("shared_segment_mb")
            .reset_index()
        )
        out = out.drop(
            columns=[
                "n_segments",
                "total_segment_mb",
                "longest_run_mb",
                "longest_run_chrom",
                "longest_run_start",
                "longest_run_end",
                "segment_mean_ibs",
                "shared_segment_mb",
            ],
            errors="ignore",
        )
        out = (
            out.merge(agg, on=group_cols, how="left")
            .merge(longest, on=group_cols, how="left")
            .merge(shared_mb, on=group_cols, how="left")
        )
        for column in (
            "n_segments",
            "total_segment_mb",
            "longest_run_mb",
            "shared_segment_mb",
        ):
            out[column] = out[column].fillna(0.0)

    has_recurrent = (out["shared_segment_mb"] > 0).to_numpy()
    out["pair_class"] = [
        _classify(
            n_windows=int(row.n_windows),
            n_private_low=int(row.n_private_low),
            frac_low=float(row.frac_low),
            frac_high=float(row.frac_high),
            median_window_ibs=float(row.median_window_ibs),
            tested_frac=float(row.tested_frac),
            longest_run_mb=float(row.longest_run_mb),
            has_recurrent_segment=bool(recurrent),
            min_run_mb=min_run_mb,
            min_tested_frac=min_tested_frac,
            min_high_frac=min_high_frac,
            min_private_windows=min_private_windows,
            low_max=low_max,
        )
        for row, recurrent in zip(out.itertuples(), has_recurrent)
    ]
    return out


def hotspot_table(
    windows: pd.DataFrame,
    *,
    hotspot_frac: float = 0.2,
    min_pairs: int = 5,
    max_names: int = 8,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Per-window recurrence of low IBS across pairs, and the flagged subset.

    A window where a large share of *unrelated* pairs dip at the same time is
    unlikely to be independent recombination; it is kept in the returned track
    so a shared reference/mappability artefact can be told apart from a
    germplasm-specific segment.
    """
    if windows.empty:
        empty = pd.DataFrame()
        return empty, empty
    keys = ["subgenome", "chrom", "start"]
    if "is_tested" in windows.columns:
        windows = windows.loc[windows["is_tested"].astype(bool)]
        if windows.empty:
            empty = pd.DataFrame()
            return empty, empty
    tested = (
        windows.groupby(keys, sort=False)
        .agg(n_tested=("pair_key", "nunique"), n_comp=("n_comp", "sum"))
        .reset_index()
    )
    low = windows.loc[windows["is_low"]]
    if low.empty:
        tested["n_low_pairs"] = 0
        tested["frac_low_pairs"] = 0.0
        tested["low_germplasms"] = ""
        return tested, tested.iloc[0:0]
    recurrence = (
        low.groupby(keys, sort=False)
        .agg(
            n_low_pairs=("pair_key", "nunique"),
            low_germplasms=(
                "germplasm_name",
                lambda values: "|".join(
                    list(pd.unique(values))[: int(max_names)]
                ),
            ),
        )
        .reset_index()
    )
    track = tested.merge(recurrence, on=keys, how="left")
    track["n_low_pairs"] = track["n_low_pairs"].fillna(0).astype(int)
    track["low_germplasms"] = track["low_germplasms"].fillna("")
    track["frac_low_pairs"] = track["n_low_pairs"] / track["n_tested"].clip(lower=1)
    track["chrom_rank"] = track["chrom"].map(
        {chrom: rank for rank, chrom in enumerate(sorted(track["chrom"].unique(), key=_natural_chrom_key))}
    )
    track = track.sort_values(["subgenome", "chrom_rank", "start"]).drop(
        columns=["chrom_rank"]
    )
    hotspots = track.loc[
        (track["n_low_pairs"] >= int(min_pairs))
        & (track["frac_low_pairs"] >= float(hotspot_frac))
    ].copy()
    return track.reset_index(drop=True), hotspots.reset_index(drop=True)


def _cumulative_track(
    sub: pd.DataFrame,
    *,
    value_column: str = "value",
    tested_column: str | None = None,
) -> tuple[np.ndarray, np.ndarray, list[dict]]:
    """Concatenate chromosomes on one axis, breaking the line at each boundary.

    With ``tested_column`` the untested rows are dropped from the solid line and
    each hole becomes a dashed ``gaps`` entry, so masked windows show as a gap
    that is still visibly continuous.
    """
    x_values: list[float] = []
    y_values: list[float] = []
    gap_x: list[float] = []
    gap_y: list[float] = []
    offset = 0.0
    for chrom in sorted(sub["chrom"].unique(), key=_natural_chrom_key):
        part = sub.loc[sub["chrom"] == chrom].sort_values("start")
        if tested_column is not None:
            flags = part[tested_column].astype(bool).to_numpy()
            xs = (part["start"].to_numpy(dtype=float) + offset) / 1e6
            ys = part[value_column].to_numpy(dtype=float)
            previous: tuple[float, float] | None = None
            in_gap = False
            for x_value, y_value, tested in zip(xs, ys, flags):
                if tested:
                    if in_gap and previous is not None:
                        gap_x.extend([previous[0], x_value, np.nan])
                        gap_y.extend([previous[1], y_value, np.nan])
                    x_values.append(x_value)
                    y_values.append(y_value)
                    previous = (x_value, y_value)
                    in_gap = False
                else:
                    in_gap = True
        else:
            x_values.extend(((part["start"] + offset) / 1e6).tolist())
            y_values.extend(part[value_column].tolist())
        if x_values:
            x_values.append(x_values[-1])
            y_values.append(np.nan)
        offset += float(part["end"].max())
    gaps: list[dict] = []
    if gap_x:
        # One NaN-separated series: a per-hole ``plot`` call is far slower and
        # would add one legend row per hole.
        gaps.append(
            {
                "x": np.asarray(gap_x, dtype=float),
                "y": np.asarray(gap_y, dtype=float),
            }
        )
    return (
        np.asarray(x_values, dtype=float),
        np.asarray(y_values, dtype=float),
        gaps,
    )


def pair_folder_name(sample1: str, sample2: str, limit: int = 32) -> str:
    """Short per-pair folder name: the two sample IDs joined by ``__``."""
    return f"{_slug(sample1, limit)}__{_slug(sample2, limit)}"


def _is_finite(value: object) -> bool:
    try:
        return bool(np.isfinite(float(value)))
    except (TypeError, ValueError):
        return False


def write_pair_bundle(
    windows: pd.DataFrame,
    summary: pd.DataFrame,
    segments: pd.DataFrame,
    pair_key: str,
    output_dir: str | Path,
    *,
    bin_mb: float = 1.0,
    min_comp: int = 50,
    merge_cutoff: float = 0.999,
    low_max: float = 0.98,
    high_min: float = 0.995,
) -> list[str]:
    """Write every figure and table for one combine pair into its own folder.

    The folder is named after the two samples only (``ABD_0630__P1185A``), so
    long germplasm keys stay out of filenames. Contents:

    - ``{A,B,D}.png`` — per-chromosome IBS panels at ``bin_mb`` bins;
    - ``bins.{A,B,D}.tsv`` — the binned values behind those panels;
    - ``pair.summary.tsv`` / ``pair.segments.tsv`` — this pair's rows only.
    """
    rows = summary.loc[summary["pair_key"] == pair_key]
    pair_windows = windows.loc[windows["pair_key"] == pair_key].copy()
    if rows.empty or pair_windows.empty:
        return []
    folder = Path(output_dir)
    folder.mkdir(parents=True, exist_ok=True)
    written: list[str] = []

    for sg in SUBGENOME_ORDER:
        if pair_windows.loc[pair_windows["subgenome"] == sg].empty:
            continue
        name = plot_pair_ibs_panels(
            windows,
            pair_key,
            folder,
            subgenome=sg,
            bin_mb=bin_mb,
            min_comp=min_comp,
            merge_cutoff=merge_cutoff,
            low_max=low_max,
            high_min=high_min,
        )
        if name:
            written.append(name)
        table = bin_pair_windows(
            windows, pair_key, sg, bin_mb=bin_mb, min_comp=min_comp
        )
        if not table.empty:
            table = table.drop(
                columns=[
                    column
                    for column in ("sample1", "sample2")
                    if column in table.columns
                ]
            )
            save_df_to_tsv(
                table, str(folder / f"bins.{sg}.tsv"), float_format="%.6g"
            )
            written.append(f"bins.{sg}.tsv")

    save_df_to_tsv(rows, str(folder / "pair.summary.tsv"), float_format="%.6g")
    written.append("pair.summary.tsv")
    if segments is not None and not segments.empty:
        pair_segments = segments.loc[segments["pair_key"] == pair_key]
        if not pair_segments.empty:
            save_df_to_tsv(
                pair_segments,
                str(folder / "pair.segments.tsv"),
                float_format="%.6g",
            )
            written.append("pair.segments.tsv")
    return written


def _centromere_spans(ref_chrom: str) -> list[dict]:
    """Centromere shading for one vmap4 chromosome, in Mb."""
    try:
        start = get_centromere_start(ref_chrom)
        end = get_centromere_end(ref_chrom)
    except (KeyError, TypeError):
        return []
    if start is None or end is None:
        return []
    return [
        {
            "start": float(start) / 1e6,
            "end": float(end) / 1e6,
            "color": "#2ca02c",
            "alpha": 0.18,
            "label": "Centromere",
        }
    ]


def bin_pair_windows(
    windows: pd.DataFrame,
    pair_key: str,
    subgenome: str,
    *,
    bin_mb: float = 1.0,
    min_comp: int = 50,
) -> pd.DataFrame:
    """Pool 1 Mb windows into ``bin_mb`` bins on the reference chromosome.

    Counts are summed before dividing, so the binned IBS is the exact
    site-weighted hom-SNP IBS of the bin rather than an average of window
    ratios. Bins below ``min_comp`` usable sites are kept and flagged
    ``is_tested = False``: the plot omits them and joins the surrounding points
    with a dashed line, so a low-coverage stretch is visible as a gap instead of
    looking like a real IBS value or vanishing from the axis.
    """
    sub = windows.loc[
        (windows["pair_key"] == pair_key) & (windows["subgenome"] == subgenome)
    ].copy()
    empty = pd.DataFrame(
        columns=[
            "chrom",
            "bin_start",
            "pos_mb",
            "n_comp",
            "n_match",
            "hom_ibs",
            "is_tested",
        ]
    )
    if sub.empty:
        return empty
    bin_bp = max(1, int(round(float(bin_mb) * 1e6)))
    sub["bin_id"] = (pd.to_numeric(sub["start"]) // bin_bp).astype(np.int64)
    agg = (
        sub.groupby(["chrom", "bin_id"], sort=True)
        .agg(
            n_comp=("n_comp", "sum"),
            n_match=("n_match", "sum"),
            n_sites=("n_sites", "max"),
            bg_frac_low=("bg_frac_low", "mean"),
            sample1=("sample1", "first"),
            sample2=("sample2", "first"),
        )
        .reset_index()
    )
    agg["bin_start"] = agg["bin_id"] * bin_bp
    agg["pos_mb"] = (agg["bin_start"] + bin_bp / 2.0) / 1e6
    agg["hom_ibs"] = np.divide(
        agg["n_match"],
        agg["n_comp"],
        out=np.full(len(agg), np.nan, dtype=float),
        where=agg["n_comp"] > 0,
    )
    agg["is_tested"] = agg["n_comp"] >= int(min_comp)
    agg["chrom_rank"] = agg["chrom"].map(
        {chrom: rank for rank, chrom in enumerate(sorted(agg["chrom"].unique(), key=_natural_chrom_key))}
    )
    return agg.sort_values(["chrom_rank", "bin_start"]).drop(columns=["chrom_rank"])


def _line_segments(
    table: pd.DataFrame, bin_mb: float
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Split one chromosome's bins into solid runs and dashed gap bridges.

    Returns ``(solid_x, solid_y, gap_x, gap_y)``. Consecutive tested bins no
    more than 1.5 bins apart are joined by a **solid** run; two tested bins with
    at least one untested bin between them are bridged by a **dashed** segment
    and belong to different solid runs. Both series are NaN-separated so each
    needs only one ``plot`` call.

    Drawing the solid line from these runs instead of the plotting helper's
    ``connect=True`` is what removes the solid line that used to run underneath
    every dashed bridge: ``connect`` joins *all* plotted points, holes included.
    """
    empty = np.empty(0, dtype=float)
    if table.empty or "is_tested" not in table.columns:
        return empty, empty, empty, empty
    tested = table.loc[table["is_tested"].astype(bool)].sort_values("pos_mb")
    if len(tested) < 2:
        return empty, empty, empty, empty
    xs = pd.to_numeric(tested["pos_mb"], errors="coerce").to_numpy(dtype=float)
    ys = pd.to_numeric(tested["hom_ibs"], errors="coerce").to_numpy(dtype=float)
    hole = np.diff(xs) > 1.5 * float(bin_mb)

    solid_x: list[float] = []
    solid_y: list[float] = []
    gap_x: list[float] = []
    gap_y: list[float] = []
    run_start = 0
    for index, is_hole in enumerate(hole):
        if is_hole:
            solid_x.extend(xs[run_start : index + 1].tolist())
            solid_y.extend(ys[run_start : index + 1].tolist())
            solid_x.append(np.nan)
            solid_y.append(np.nan)
            gap_x.extend([xs[index], xs[index + 1], np.nan])
            gap_y.extend([ys[index], ys[index + 1], np.nan])
            run_start = index + 1
    solid_x.extend(xs[run_start:].tolist())
    solid_y.extend(ys[run_start:].tolist())
    return (
        np.asarray(solid_x, dtype=float),
        np.asarray(solid_y, dtype=float),
        np.asarray(gap_x, dtype=float),
        np.asarray(gap_y, dtype=float),
    )


def _draw_ibs_panels(
    table: pd.DataFrame,
    output_dir: str | Path,
    *,
    subgenome: str,
    bin_mb: float = 1.0,
    min_comp: int = 50,
    merge_cutoff: float = 0.999,
    low_max: float = 0.98,
    high_min: float = 0.995,
    ylim: tuple[float, float] | None = None,
    title_samples: tuple[str, str] | None = None,
) -> str | None:
    """Draw the stacked per-chromosome panels from an already binned table.

    Split out from :func:`plot_pair_ibs_panels` so a figure can be rebuilt from a
    published ``bins.<sg>.tsv`` without re-scoring genotypes.
    """
    import matplotlib.pyplot as plt

    if table.empty:
        return None
    present = set(table["chrom"].astype(str))
    chromosomes = [f"{index}{subgenome}" for index in range(1, 8)]
    chromosomes = [chrom for chrom in chromosomes if chrom in present]
    chromosomes += sorted(present - set(chromosomes), key=_natural_chrom_key)
    if not chromosomes:
        return None

    # The y range comes from tested bins only: an untested bin's ratio rests on a
    # handful of sites and would stretch the axis without meaning anything.
    scored = table.loc[table["is_tested"].astype(bool)]
    values = pd.to_numeric(scored["hom_ibs"], errors="coerce").dropna()
    if ylim is None:
        low = max(0.0, float(values.min()) - 0.02) if len(values) else 0.0
        ylim = (low, 1.001)

    thresholds_h = [
        {
            "value": float(merge_cutoff),
            "color": "#c0392b",
            "linestyle": "--",
            "label": f"merge cutoff {merge_cutoff:g}",
        },
        {
            "value": float(high_min),
            "color": "#7f7f7f",
            "linestyle": ":",
            "label": f"duplicate-like {high_min:g}",
        },
        {
            "value": float(low_max),
            "color": "#8e44ad",
            "linestyle": "-.",
            "label": f"low window {low_max:g}",
        },
    ]

    n = len(chromosomes)
    fig, axes = plt.subplots(n, 1, figsize=(12, 2.15 * n), sharey=True)
    if n == 1:
        axes = [axes]
    n_omitted = 0
    gap_label = f"gap (< {min_comp} sites)"
    gap_label_used = False
    for index, (chrom, ax) in enumerate(zip(chromosomes, axes)):
        last = index == n - 1
        part = table.loc[table["chrom"].astype(str) == chrom]
        try:
            chrom_len_mb = get_ref_chromosome_length(chrom) / 1e6
        except ValueError:
            chrom_len_mb = float(part["pos_mb"].max()) * 1.05
        solid_x, solid_y, gap_x, gap_y = _line_segments(part, bin_mb)
        n_omitted += int((~part["is_tested"].astype(bool)).sum())
        overlays = [
            {
                "x": solid_x,
                "y": solid_y,
                "color": "#1f6fb2",
                "linestyle": "-",
                "linewidth": 1.2,
                "zorder": 3,
            }
        ]
        gap_label_done = gap_label_used
        if gap_x.size:
            overlays.append(
                {
                    "x": gap_x,
                    "y": gap_y,
                    "color": "#555555",
                    "linestyle": "--",
                    "linewidth": 1.2,
                    "label": None if gap_label_done else gap_label,
                    "zorder": 2,
                }
            )
            gap_label_used = True
        plot_scatter_with_thresholds(
            data=part.loc[part["is_tested"].astype(bool)],
            x_col="pos_mb",
            y_col="hom_ibs",
            title=f"chr{chrom}",
            filename=None,
            thresholds_h=thresholds_h if index == 0 else None,
            xlabel="Position (Mb)" if last else "",
            ylabel=f"{bin_mb:g} Mb hom-SNP IBS" if index == 0 else "",
            color="steelblue",
            alpha=0.9,
            s=18,
            figure_size=(12, 4.5),
            xlim=(0.0, float(chrom_len_mb)),
            ylim=ylim,
            x_spans=_centromere_spans(chrom),
            # The solid line comes from ``line_overlays`` (broken at every gap);
            # the helper's own ``connect`` would join all points and draw a solid
            # segment underneath each dashed bridge.
            connect=False,
            line_overlays=overlays,
            ax=ax,
            save=False,
            show_legend=False,
            legend_outside=False,
        )
    # Collect from every panel: a series may only appear on a later chromosome
    # (the gap marker, for instance, only exists where a hole exists), and a
    # label that lives only on axes[0] would drop out of the figure legend.
    unique: dict[str, object] = {}
    for ax in axes:
        handles, labels = ax.get_legend_handles_labels()
        for handle, label in zip(handles, labels):
            if label and label not in unique:
                unique[label] = handle
    if unique:
        # Fixed order so the reader always finds the same entry in the same slot.
        order = [
            f"merge cutoff {merge_cutoff:g}",
            f"duplicate-like {high_min:g}",
            f"low window {low_max:g}",
            gap_label,
            "Centromere",
        ]
        keys = [key for key in order if key in unique]
        keys += [key for key in unique if key not in keys]
        # Anchored below the figure edge with ``bbox_inches="tight"`` growing the
        # canvas, so the legend cannot land on the last panel or hide its xlabel.
        fig.legend(
            [unique[key] for key in keys],
            keys,
            loc="upper center",
            bbox_to_anchor=(0.5, -0.005),
            ncol=min(5, len(keys)),
            fontsize=LEGEND_FONT_SIZE,
            frameon=False,
        )
    sample1 = ""
    sample2 = ""
    if title_samples is not None:
        sample1, sample2 = title_samples
    elif "sample1" in table.columns:
        sample1 = table.iloc[0].get("sample1", "")
        sample2 = table.iloc[0].get("sample2", "")
    fig.suptitle(
        f"{subgenome} genome, {bin_mb:g} Mb window hom-SNP IBS — "
        f"{sample1} vs {sample2}",
        fontsize=TITLE_FONT_SIZE,
        y=0.997,
    )
    fig.tight_layout(rect=(0, 0.004, 1, 0.985))
    folder = Path(output_dir)
    folder.mkdir(parents=True, exist_ok=True)
    filename = folder / f"{subgenome}.png"
    fig.savefig(filename, dpi=300, bbox_inches="tight")
    plt.close(fig)
    logger.info(
        "Wrote %s (%s chromosomes, %s untested windows omitted)",
        filename,
        n,
        n_omitted,
    )
    return filename.name


def plot_pair_ibs_panels(
    windows: pd.DataFrame,
    pair_key: str,
    output_dir: str | Path,
    *,
    subgenome: str,
    bin_mb: float = 1.0,
    min_comp: int = 50,
    merge_cutoff: float = 0.999,
    low_max: float = 0.98,
    high_min: float = 0.995,
    ylim: tuple[float, float] | None = None,
) -> str | None:
    """Stacked per-chromosome IBS panels for one pair, ``bin_mb`` bins wide.

    Mirrors the along-chromosome LD figure: one panel per reference chromosome
    (chr1-chr7 of the subgenome), x = position in Mb, y = binned hom-SNP IBS,
    points joined by a line, centromere shaded, and the merge/low cutoffs drawn
    as horizontal guides. Bins with fewer than ``min_comp`` usable sites are left
    out of the line and bridged by a grey dashed segment, so a low-coverage hole
    reads as missing data rather than as an IBS value. Writes ``<subgenome>.png``
    into ``output_dir``, the pair's own folder, and returns that file name.
    """
    table = bin_pair_windows(
        windows, pair_key, subgenome, bin_mb=bin_mb, min_comp=min_comp
    )
    if table.empty:
        logger.info("%s %s: no binned window; no panel figure", pair_key, subgenome)
        return None
    return _draw_ibs_panels(
        table,
        output_dir,
        subgenome=subgenome,
        bin_mb=bin_mb,
        min_comp=min_comp,
        merge_cutoff=merge_cutoff,
        low_max=low_max,
        high_min=high_min,
        ylim=ylim,
    )


def replot_pair_folders(
    source_root: str | Path,
    output_root: str | Path,
    *,
    folders: Sequence[str] | None = None,
    subgenomes: Sequence[str] = SUBGENOME_ORDER,
    bin_mb: float = 1.0,
    min_comp: int = 50,
    merge_cutoff: float = 0.999,
    low_max: float = 0.98,
    high_min: float = 0.995,
) -> int:
    """Rebuild ``{A,B,D}.png`` for the given pair folders (or all of them).

    ``source_root`` is read only and ``output_root`` is where the figures land, so
    a Nextflow process can read the publish tree and write its own work dir for
    ``publishDir`` to copy back. ``folders`` limits the work to one shard.
    Returns the number of figures written.
    """
    root = Path(source_root)
    if not root.is_dir():
        fail(f"Pair plot root not found: {root}")
    target_root = Path(output_root)
    if folders is None:
        candidates = sorted(p for p in root.iterdir() if p.is_dir())
    else:
        candidates = [root / name for name in folders]
    written = 0
    for folder in candidates:
        if not folder.is_dir():
            logger.warning("Skipping missing pair folder: %s", folder)
            continue
        summary_file = folder / "pair.summary.tsv"
        samples: tuple[str, str] | None = None
        if summary_file.exists():
            summary = pd.read_csv(summary_file, sep="\t")
            if {"sample1", "sample2"}.issubset(summary.columns) and len(summary):
                samples = (
                    str(summary.iloc[0]["sample1"]),
                    str(summary.iloc[0]["sample2"]),
                )
        for sg in subgenomes:
            bins_file = folder / f"bins.{sg}.tsv"
            if not bins_file.exists():
                continue
            table = pd.read_csv(bins_file, sep="\t")
            if table.empty or "is_tested" not in table.columns:
                continue
            target = target_root / folder.name
            target.mkdir(parents=True, exist_ok=True)
            name = _draw_ibs_panels(
                table,
                target,
                subgenome=sg,
                bin_mb=bin_mb,
                min_comp=min_comp,
                merge_cutoff=merge_cutoff,
                low_max=low_max,
                high_min=high_min,
                title_samples=samples,
            )
            if name:
                written += 1
    logger.info("Replotted %s panels from %s into %s", written, root, target_root)
    return written


def _slug(text: str, limit: int = 80) -> str:
    cleaned = re.sub(r"[^0-9A-Za-z_.-]+", "_", str(text)).strip("_")
    return cleaned[:limit] or "pair"


def plot_summary(
    summary: pd.DataFrame,
    track: pd.DataFrame,
    output_prefix: str | Path,
    *,
    min_run_mb: float = 5.0,
    merge_cutoff: float = 0.999,
    low_max: float = 0.98,
    high_min: float = 0.995,
    window_bp: int = 1_000_000,
) -> list[str]:
    """Distribution, scatter, and recurrence-track summary figures."""
    written: list[str] = []
    plot_df = summary.loc[
        summary["pair_class"].isin([*PAIR_CLASS_ORDER])
        & summary["longest_run_mb"].notna()
    ].copy()
    if not plot_df.empty:
        plot_df["set_label"] = plot_df["set"]
        filename = f"{output_prefix}.longest_run.distribution.png"
        plot_grouped_histogram(
            data=plot_df,
            x_col="longest_run_mb",
            hue_col="set_label",
            hue_order=["not merged", "merged control"],
            palette_map=SET_COLORS,
            hue_labels={
                "not merged": "failed pairs",
                "merged control": "merged control pairs",
            },
            title=(
                "Longest germplasm-private low-IBS run per pair\n"
                f"low window: IBS <= {low_max:g}; duplicate-like: IBS >= {high_min:g}; "
                f"minimum run {min_run_mb:g} Mb"
            ),
            filename=filename,
            xlabel="Longest low-IBS run (Mb)",
            ylabel="Density",
            xlim=(0.0, float(plot_df["longest_run_mb"].max()) * 1.05 or 1.0),
            bins=60,
        )
        written.append(Path(filename).name)

        filename = f"{output_prefix}.genome_vs_longest.scatter.png"
        plot_scatter_with_thresholds(
            data=plot_df,
            x_col="genome_hom_ibs",
            y_col="longest_run_mb",
            title="Genome-wide IBS vs longest low-IBS run",
            filename=filename,
            thresholds_v=[
                {
                    "value": float(merge_cutoff),
                    "color": "#c0392b",
                    "linestyle": "--",
                    "label": f"merge cutoff {merge_cutoff:g}",
                }
            ],
            thresholds_h=[
                {
                    "value": float(min_run_mb),
                    "color": "#7f7f7f",
                    "linestyle": ":",
                    "label": f"{min_run_mb:g} Mb run floor",
                }
            ],
            xlabel="Genome-wide hom-SNP IBS",
            ylabel="Longest low-IBS run (Mb)",
            group_col="pair_class",
            hue_palette=PAIR_CLASS_COLORS,
            hue_order=list(PAIR_CLASS_ORDER),
            alpha=0.6,
            s=22,
            figure_size=(10, 7),
        )
        written.append(Path(filename).name)

    if not track.empty:
        panels = []
        for sg in SUBGENOME_ORDER:
            part = track.loc[track["subgenome"] == sg].copy()
            if part.empty:
                continue
            part["value"] = part["frac_low_pairs"]
            part["end"] = part["start"] + int(window_bp)
            x_values, y_values, _ = _cumulative_track(part)
            panels.append(
                {
                    "x": x_values,
                    "y": y_values,
                    "title": f"{sg} subgenome",
                    "note": f"{part['n_tested'].max()} pairs tested per window",
                }
            )
        if panels:
            filename = f"{output_prefix}.low_recurrence.png"
            plot_line_panels(
                panels,
                x_label="Concatenated chromosome position (Mb)",
                y_label="Fraction of pairs with low IBS",
                filename=filename,
                suptitle="Low-IBS recurrence across failed pairs",
                y_lim=(0.0, 1.001),
                figure_size=(15, 4.5),
                line_width=1.2,
            )
            written.append(Path(filename).name)
    logger.info("Wrote %s summary figures", len(written))
    return written


def plot_track_pairs(
    windows: pd.DataFrame,
    summary: pd.DataFrame,
    segments: pd.DataFrame,
    output_prefix: str | Path,
    *,
    track_pairs: Sequence[str] = (),
    track_bin_mb: float = 1.0,
    auto_top_n: int = 6,
    track_all: bool = False,
    merge_cutoff: float = 0.999,
    low_max: float = 0.98,
    high_min: float = 0.995,
    min_comp: int = 50,
    pair_plot_dir: str = "pair_plots",
) -> list[str]:
    """Per-chromosome IBS panels for the requested (or the most interesting) pairs.

    ``track_pairs`` entries are ``sample1:sample2`` (``=`` also accepted) and
    restrict the output to those pairs. With ``track_all`` every scored pair
    gets a folder: all failed pairs first, then the merged controls, each group
    ordered by the longest private low-IBS run. Otherwise only the
    ``auto_top_n`` pairs with the largest germplasm-private segments are drawn,
    so a quick run still produces review figures.
    """
    if windows.empty:
        return []
    available = set(windows["pair_key"].astype(str))
    selected: list[str] = []
    if track_pairs:
        by_samples = {
            (str(row.sample1), str(row.sample2)): str(row.pair_key)
            for row in summary.drop_duplicates("pair_key").itertuples()
        }
        for entry in track_pairs:
            text = str(entry).strip()
            if not text:
                continue
            parts = [part for part in re.split(r"[:=]", text) if part]
            if len(parts) < 2:
                logger.warning("Ignoring unusable track pair spec: %s", text)
                continue
            lookup = tuple(sorted((parts[0].strip(), parts[1].strip())))
            pair_key = by_samples.get(lookup)
            if pair_key is None:
                candidates = [
                    key
                    for key in available
                    if lookup[0] in key.split("|") and lookup[1] in key.split("|")
                ]
                pair_key = candidates[0] if candidates else None
            if pair_key is None or pair_key not in available:
                logger.warning(
                    "Requested pair %s is not in the analysed set; skipped", text
                )
                continue
            selected.append(pair_key)
    elif track_all:
        ordered = summary.drop_duplicates("pair_key").copy()
        ordered["set_rank"] = (
            ordered["set"].map({"not merged": 0, "merged control": 1}).fillna(2)
        )
        ordered = ordered.sort_values(
            ["set_rank", "longest_run_mb", "genome_hom_ibs"],
            ascending=[True, False, False],
        )
        selected = [
            str(key) for key in ordered["pair_key"] if str(key) in available
        ]
    else:
        private = (
            segments.loc[segments["segment_scope"] == "private"]
            if not segments.empty and "segment_scope" in segments.columns
            else pd.DataFrame()
        )
        if not private.empty:
            ranked = (
                private.groupby("pair_key")["length_bp"].sum().sort_values(ascending=False)
            )
            selected = list(ranked.index[: int(auto_top_n)])
        else:
            ranked = (
                summary.loc[summary["longest_run_mb"] > 0]
                .groupby("pair_key")["longest_run_mb"]
                .max()
                .sort_values(ascending=False)
            )
            selected = list(ranked.index[: int(auto_top_n)])

    written: list[str] = []
    seen: set[str] = set()
    pair_root = Path(pair_plot_dir)
    pair_root.mkdir(parents=True, exist_ok=True)
    for pair_key in selected:
        if pair_key in seen:
            continue
        seen.add(pair_key)
        rows = summary.loc[summary["pair_key"] == pair_key]
        if rows.empty:
            continue
        folder = pair_root / pair_folder_name(
            str(rows.iloc[0]["sample1"]), str(rows.iloc[0]["sample2"])
        )
        names = write_pair_bundle(
            windows,
            summary,
            segments,
            pair_key,
            folder,
            bin_mb=track_bin_mb,
            min_comp=min_comp,
            merge_cutoff=merge_cutoff,
            low_max=low_max,
            high_min=high_min,
        )
        written.extend(f"{folder.name}/{name}" for name in names)
    logger.info(
        "Wrote %s pair bundles under %s", len(seen), pair_root
    )
    return written


DECISION_MERGE = "merge"
DECISION_REVIEW = "review"
DECISION_KEEP = "keep_separate"
DECISION_COVERAGE = "insufficient_coverage"
DECISION_ORDER = (
    DECISION_MERGE,
    DECISION_REVIEW,
    DECISION_KEEP,
    DECISION_COVERAGE,
)

# Merge-decision gates, calibrated on the 60 merged controls of test_common_inter.
# Controls span genome hom-IBS 0.99928-0.99997, longest private run 0 Mb,
# per-chromosome private-low fraction <= 0.30%, total private-low windows <= 12 Mb.
DECISION_PARAMS = {
    "genome_merge": 0.999,
    "genome_review_min": 0.995,
    "run_max_mb": 5.0,
    "frac_max": 0.01,
    "frac_reject": 0.10,
    "private_mb_max": 20.0,
    "private_mb_reject": 100.0,
    "min_coverage": 2.0,
}


def decide_merge(
    summary: pd.DataFrame,
    *,
    genome_merge: float = DECISION_PARAMS["genome_merge"],
    genome_review_min: float = DECISION_PARAMS["genome_review_min"],
    run_max_mb: float = DECISION_PARAMS["run_max_mb"],
    frac_max: float = DECISION_PARAMS["frac_max"],
    frac_reject: float = DECISION_PARAMS["frac_reject"],
    private_mb_max: float = DECISION_PARAMS["private_mb_max"],
    private_mb_reject: float = DECISION_PARAMS["private_mb_reject"],
    min_coverage: float = DECISION_PARAMS["min_coverage"],
) -> pd.DataFrame:
    """Turn the per-pair window table into a merge recommendation.

    The rule has one global gate and three segment gates, all measured on the
    same 1 Mb windows that produced the IBS profile:

    * ``genome_hom_ibs`` (worst shared subgenome) — whole-genome identity;
    * longest germplasm-private low-IBS run — a contiguous replaced block;
    * largest per-chromosome share of private low windows — diffuse mosaicism;
    * total private low distance — overall tolerance budget.

    ``merge`` needs every gate inside the calibrated budget, ``keep_separate``
    is triggered by a broken global gate or a long/oversized segment, and
    anything between them is ``review``. A pair whose lower-coverage member is
    below ``min_coverage`` cannot be judged and is reported separately.
    """
    if summary.empty:
        return pd.DataFrame()

    frame = summary.copy()
    for column in (
        "genome_hom_ibs",
        "longest_run_mb",
        "frac_private_low",
        "private_low_mb",
        "total_segment_mb",
        "n_segments",
        "coverage_min",
    ):
        if column not in frame.columns:
            frame[column] = np.nan
        frame[column] = pd.to_numeric(frame[column], errors="coerce")

    group_cols = ["pair_key"]
    grouped = frame.groupby(group_cols, sort=False)
    per_pair = grouped.agg(
        sample1=("sample1", "first"),
        sample2=("sample2", "first"),
        germplasm_name=("germplasm_name", "first"),
        set=("set", "first"),
        check_status=("check_status", "first"),
        n_subgenomes=("subgenome", "nunique"),
        genome_min=("genome_hom_ibs", "min"),
        genome_max=("genome_hom_ibs", "max"),
        longest_private_mb=("longest_run_mb", "max"),
        max_chrom_private_frac=("frac_private_low", "max"),
        private_mb_total=("private_low_mb", "sum"),
        segment_mb_total=("total_segment_mb", "sum"),
        n_private_segments=("n_segments", "sum"),
        coverage_min=("coverage_min", "min"),
    ).reset_index()

    worst = (
        frame.sort_values("longest_run_mb", ascending=False)
        .drop_duplicates("pair_key")[["pair_key", "longest_run_chrom", "longest_run_start", "longest_run_end"]]
        .rename(
            columns={
                "longest_run_chrom": "longest_run_chrom",
                "longest_run_start": "longest_run_start",
                "longest_run_end": "longest_run_end",
            }
        )
    )
    per_pair = per_pair.merge(worst, on="pair_key", how="left")
    by_sg = (
        frame.assign(
            label=frame["subgenome"].astype(str)
            + ":"
            + frame["genome_hom_ibs"].map(lambda value: f"{value:.5f}")
        )
        .groupby("pair_key")["label"]
        .agg("|".join)
        .rename("genome_by_subgenome")
        .reset_index()
    )
    per_pair = per_pair.merge(by_sg, on="pair_key", how="left")

    decisions: list[str] = []
    failed: list[str] = []
    notes: list[str] = []
    for row in per_pair.itertuples():
        gaps: list[str] = []
        note = ""
        genome = float(row.genome_min) if np.isfinite(row.genome_min) else np.nan
        longest = (
            float(row.longest_private_mb)
            if np.isfinite(row.longest_private_mb)
            else 0.0
        )
        frac = (
            float(row.max_chrom_private_frac)
            if np.isfinite(row.max_chrom_private_frac)
            else 0.0
        )
        private_mb = (
            float(row.private_mb_total)
            if np.isfinite(row.private_mb_total)
            else 0.0
        )
        coverage = row.coverage_min

        coverage_low = np.isfinite(coverage) and coverage < float(min_coverage)
        if np.isfinite(coverage):
            if coverage_low:
                gaps.append(f"coverage_min {coverage:.2f}x < {min_coverage:g}x")
        else:
            note = "coverage_unknown"

        if not np.isfinite(genome):
            gaps.append("no_genome_ibs")
        elif genome < float(genome_review_min):
            gaps.append(
                f"genome_ibs {genome:.5f} < {genome_review_min:g}"
            )
        if longest >= float(run_max_mb):
            gaps.append(
                f"private_run {longest:.1f} Mb >= {run_max_mb:g} Mb"
                + (
                    f" on chr{row.longest_run_chrom}"
                    if isinstance(row.longest_run_chrom, str)
                    and row.longest_run_chrom
                    else ""
                )
            )
        if frac >= float(frac_reject):
            gaps.append(
                f"chrom_private_frac {frac:.1%} >= {frac_reject:.0%}"
            )
        if private_mb >= float(private_mb_reject):
            gaps.append(
                f"private_low {private_mb:.0f} Mb >= {private_mb_reject:g} Mb"
            )

        hard = [
            gap
            for gap in gaps
            if gap.startswith(("genome_ibs", "private_run", "chrom_private_frac", "private_low", "no_genome"))
        ]
        if coverage_low:
            decision = DECISION_COVERAGE
        elif hard:
            decision = DECISION_KEEP
        elif (
            genome >= float(genome_merge)
            and frac < float(frac_max)
            and private_mb < float(private_mb_max)
        ):
            decision = DECISION_MERGE
        else:
            if genome < float(genome_merge):
                gaps.append(
                    f"genome_ibs {genome:.5f} < merge bar {genome_merge:g}"
                )
            if frac >= float(frac_max):
                gaps.append(
                    f"chrom_private_frac {frac:.1%} >= {frac_max:.0%}"
                )
            if private_mb >= float(private_mb_max):
                gaps.append(
                    f"private_low {private_mb:.0f} Mb >= {private_mb_max:g} Mb"
                )
            decision = DECISION_REVIEW
        decisions.append(decision)
        failed.append("; ".join(gaps))
        notes.append(note)

    per_pair["decision"] = decisions
    per_pair["failed_gates"] = failed
    per_pair["note"] = notes
    return per_pair.sort_values(
        ["decision", "genome_min"], ascending=[True, True]
    ).reset_index(drop=True)


def summarise_decisions(decisions: pd.DataFrame) -> pd.DataFrame:
    """Count decisions per source set, for a quick sanity table."""
    if decisions.empty:
        return pd.DataFrame()
    grouped = (
        decisions.groupby(["set", "decision"], sort=False)
        .agg(
            n_pairs=("pair_key", "nunique"),
            min_genome_ibs=("genome_min", "min"),
            median_longest_run_mb=("longest_private_mb", "median"),
            max_private_mb=("private_mb_total", "max"),
        )
        .reset_index()
    )
    return grouped.sort_values(["set", "decision"]).reset_index(drop=True)


def write_merge_decisions(
    summary_path: str | Path,
    output_prefix: str | Path,
    **params,
) -> pd.DataFrame:
    """Read the published pair summary and write the merge-decision tables.

    The decision only needs the aggregated summary columns, which already carry
    the private-run and private-window totals, so no genotypes are read.
    """
    summary_file = Path(summary_path)
    if not summary_file.exists():
        fail(f"Pair summary not found: {summary_file}")
    summary = pd.read_csv(summary_file, sep="\t")
    decisions = decide_merge(summary, **params)
    if decisions.empty:
        fail(f"No pairs to decide in {summary_file}")
    prefix = str(output_prefix)
    save_df_to_tsv(decisions, f"{prefix}.merge_decision.tsv", float_format="%.6g")
    counts = summarise_decisions(decisions)
    save_df_to_tsv(counts, f"{prefix}.merge_decision.summary.tsv", float_format="%.6g")
    logger.info(
        "Merge decisions: %s",
        decisions["decision"].value_counts().to_dict(),
    )
    return counts


def summarise_classes(summary: pd.DataFrame) -> pd.DataFrame:
    """Counts of pair classes per set and subgenome."""
    if summary.empty:
        return pd.DataFrame()
    grouped = (
        summary.groupby(["set", "subgenome", "pair_class"], sort=False)
        .agg(
            n_pairs=("pair_key", "nunique"),
            median_genome_ibs=("genome_hom_ibs", "median"),
            median_longest_run_mb=("longest_run_mb", "median"),
            max_longest_run_mb=("longest_run_mb", "max"),
        )
        .reset_index()
    )
    return grouped.sort_values(["set", "subgenome", "pair_class"]).reset_index(drop=True)


def prepare_analysis_inputs(
    decisions_path: str | Path,
    reference_pairs_path: str | Path,
    workdir: str | Path,
    *,
    subgenomes: Iterable[str] = SUBGENOME_ORDER,
    extra_pairs: Sequence[str] = (),
    pair_set: str = "map_unmerged",
    exclude_sources: Sequence[str] = ("Watkins",),
    ploidy_filter: Sequence[str] | None = None,
    combine_map_path: str | Path | None = None,
    samples_path: str | Path | None = None,
) -> Path:
    """Build the pair table and per-subgenome PLINK ``--keep`` lists.

    The pair universe comes from ``combine_map.pair_decisions.tsv`` alone:
    ``merges=False`` is a pair the released map kept apart, ``merges=True`` is
    one it merged. ``Watkins`` is excluded by default because those pairs merge
    unconditionally, so their IBS says nothing about the rule.

    ``pair_set``:

    - ``map_unmerged`` (default) — the unmerged (``merges=False``) pairs;
    - ``map_merged`` — merged pairs only, i.e. the negative control;
    - ``map_all`` — both sides;
    - ``extra_only`` — nothing but ``extra_pairs``, so a handful of control pairs
      can be scored in minutes instead of re-running the whole universe.

    ``extra_pairs`` entries are ``sample1:sample2[:PLOIDY]`` and are always added
    on top. Ploidy is read from the reference pair table, then from the per-sample
    ploidy table when the pair is absent there.

    The caller then subsets the per-subgenome bfile with ``plink2 --keep`` and
    passes the subset prefixes to :func:`run_combine_low_ibs_segments`.
    """
    outdir = Path(workdir)
    outdir.mkdir(parents=True, exist_ok=True)
    mode = str(pair_set or "map_unmerged").strip().lower()
    if mode == "extra_only":
        if not extra_pairs:
            fail("pair_set=extra_only needs at least one --combine_track_pairs entry")
        pairs = pd.DataFrame(
            columns=[
                "set",
                "pair_key",
                "germplasm_name",
                "sample1",
                "sample2",
                "ploidy1",
                "ploidy2",
                "subgenomes",
                "pair_type",
                "hom_ibs",
                "coverage_min",
                "check_status",
            ]
        )
    else:
        include_merged = mode in {"map_all", "map_merged", "all", "decisions_all"}
        include_unmerged = mode != "map_merged"
        pairs = load_map_pairs(
            decisions_path,
            reference_pairs_path,
            include_merged=include_merged,
            include_unmerged=include_unmerged,
            exclude_sources=exclude_sources,
            ploidy_filter=ploidy_filter,
            combine_map_path=combine_map_path,
            samples_path=samples_path,
        )
        if pairs.empty:
            fail(f"pair_set={mode} selected no pair; check the decisions table")
    frames = [pairs] if not pairs.empty else []
    requested = _load_requested_pairs(
        extra_pairs,
        reference_pairs_path,
        existing=pairs,
        decisions_path=decisions_path,
        samples_path=samples_path,
    )
    if not requested.empty:
        frames.append(requested)
    if not frames:
        fail("prepare_analysis_inputs selected no pair")
    all_pairs = pd.concat(frames, ignore_index=True)
    all_pairs = all_pairs.drop_duplicates("pair_key").reset_index(drop=True)
    table_path = outdir / "analysis.pairs.tsv"
    save_df_to_tsv(all_pairs, str(table_path))
    write_keep_files(all_pairs, outdir, subgenomes)
    logger.info(
        "Prepared %s pairs (mode=%s, %s) + %s requested -> %s",
        len(all_pairs),
        mode,
        all_pairs["set"].value_counts().to_dict(),
        len(requested),
        table_path,
    )
    return table_path


def _load_requested_pairs(
    extra_pairs: Sequence[str],
    reference_pairs_path: str | Path,
    *,
    existing: pd.DataFrame,
    decisions_path: str | Path | None = None,
    samples_path: str | Path | None = None,
) -> pd.DataFrame:
    """Parse ``sample1:sample2[:PLOIDY]`` specs into analysis rows.

    When ``decisions_path`` is given, each requested pair is labelled from the
    combine-map edge list (``merged control`` for ``merges=True``, ``not merged``
    otherwise) instead of the neutral ``requested``, so a control-only launch
    lands in the right summary bucket.
    """
    columns = [
        "set",
        "pair_key",
        "germplasm_name",
        "sample1",
        "sample2",
        "ploidy1",
        "ploidy2",
        "subgenomes",
        "pair_type",
        "hom_ibs",
        "coverage_min",
        "check_status",
    ]
    if not extra_pairs:
        return pd.DataFrame(columns=columns)
    reference = pd.read_csv(
        Path(reference_pairs_path), sep="\t", dtype=str, keep_default_na=False
    )
    ploidy = {
        (str(row["sample1"]), str(row["sample2"])): (row["ploidy1"], row["ploidy2"])
        for _, row in reference.iterrows()
    }
    sample_ploidy: dict[str, str] = {}
    if samples_path is not None:
        samples_file = Path(samples_path)
        if samples_file.exists():
            samples = pd.read_csv(
                samples_file, sep="\t", dtype=str, keep_default_na=False
            )
            sample_ploidy = dict(
                zip(samples["Sample"].astype(str), samples["ploidy"].astype(str))
            )
    decisions: dict[tuple[str, str], dict] = {}
    if decisions_path is not None:
        table = Path(decisions_path)
        if table.exists():
            frame = pd.read_csv(
                table, sep="\t", dtype=str, keep_default_na=False
            )
            for _, row in frame.iterrows():
                key = tuple(
                    sorted((str(row["sample1"]), str(row["sample2"])))
                )
                decisions[key] = {
                    "merges": str(row.get("merges", "")).lower()
                    in {"true", "1", "yes"},
                    "hom_ibs": pd.to_numeric(
                        row.get("hom_ibs", ""), errors="coerce"
                    ),
                    "sources": str(row.get("sources", "")),
                }
    known = set(
        zip(existing["sample1"].astype(str), existing["sample2"].astype(str))
    )
    rows: list[dict] = []
    for entry in extra_pairs:
        text = str(entry).strip()
        if not text:
            continue
        parts = [part.strip() for part in re.split(r"[:=]", text)]
        if len(parts) < 2 or not parts[0] or not parts[1]:
            logger.warning("Ignoring unusable requested pair: %s", text)
            continue
        first, second = sorted((parts[0], parts[1]))
        ploidies = ploidy.get((first, second), ("", ""))
        if len(parts) >= 3 and parts[2]:
            token = parts[2].upper()
            ploidies = (token, token)
        if not ploidies[0] or not ploidies[1]:
            ploidies = (
                sample_ploidy.get(first, ""),
                sample_ploidy.get(second, ""),
            )
        if not ploidies[0] or not ploidies[1]:
            logger.warning(
                "Requested pair %s has no ploidy in %s; add it as "
                "sample1:sample2:PLOIDY",
                text,
                reference_pairs_path,
            )
            continue
        if (first, second) in known:
            continue
        subgenomes = pair_subgenomes(ploidies[0], ploidies[1])
        if not subgenomes:
            logger.warning("Requested pair %s shares no subgenome", text)
            continue
        meta = decisions.get((first, second), {})
        label = "requested"
        status = "requested"
        hom = np.nan
        if meta:
            label = "merged control" if meta["merges"] else "not merged"
            status = "merges_true" if meta["merges"] else "merges_false"
            hom = meta["hom_ibs"]
        rows.append(
            {
                "set": label,
                "pair_key": f"{status}|{first}|{second}",
                "germplasm_name": meta.get("sources", "requested"),
                "sample1": first,
                "sample2": second,
                "ploidy1": ploidies[0],
                "ploidy2": ploidies[1],
                "subgenomes": subgenomes,
                "pair_type": meta.get("sources", "requested"),
                "hom_ibs": hom,
                "coverage_min": np.nan,
                "check_status": status,
            }
        )
    return pd.DataFrame(rows, columns=columns)


def run_combine_low_ibs_segments(
    bed_prefixes: dict[str, str | Path],
    pairs_table_path: str | Path,
    output_prefix: str | Path,
    *,
    window_bp: int = 1_000_000,
    min_hom: int = 50,
    min_mismatch: int = 2,
    low_max: float = 0.98,
    high_min: float = 0.995,
    bg_max_frac: float = 0.1,
    max_gap_windows: int = 1,
    min_run_mb: float = 5.0,
    min_segment_sites: int = 100,
    min_tested_frac: float = 0.2,
    min_high_frac: float = 0.5,
    min_private_windows: int = 5,
    hotspot_frac: float = 0.2,
    min_hotspot_pairs: int = 5,
    plot_top_n: int = 12,
    merge_cutoff: float = 0.999,
    track_pairs: Sequence[str] = (),
    track_bin_mb: float = 1.0,
    track_all: bool = False,
    pair_plot_dir: str = "pair_plots",
) -> dict[str, object]:
    """Score the selected pairs and write the artefacts.

    ``pair_plot_dir`` keeps the per-pair figure bundles separate: the failed-pair
    review uses ``pair_plots`` and the merged negative controls use
    ``pair_plots_negctrl``, so the two are never mixed in one folder.
    """
    all_pairs = pd.read_csv(
        Path(pairs_table_path), sep="\t", dtype=str, keep_default_na=False
    )
    all_pairs["hom_ibs"] = pd.to_numeric(all_pairs["hom_ibs"], errors="coerce")
    all_pairs["coverage_min"] = pd.to_numeric(
        all_pairs["coverage_min"], errors="coerce"
    )
    n_failed = int((all_pairs["set"] == "not merged").sum())
    n_control = int((all_pairs["set"] == "merged control").sum())
    logger.info("Scoring %s failed pairs and %s merged controls", n_failed, n_control)

    window_frames: list[pd.DataFrame] = []
    total_frames: list[pd.DataFrame] = []
    for sg, prefix in bed_prefixes.items():
        if sg not in SUBGENOME_ORDER:
            continue
        windows, totals = windowed_hom_ibs(
            prefix,
            all_pairs,
            sg,
            window_bp=window_bp,
            min_hom=min_hom,
            bg_low_max=low_max,
        )
        if windows.empty:
            continue
        window_frames.append(windows)
        total_frames.append(totals)

    if not window_frames:
        fail("No subgenome produced any window; nothing to analyse")

    windows = pd.concat(window_frames, ignore_index=True)
    totals = pd.concat(total_frames, ignore_index=True)

    summary, segments, windows = detect_segments(
        windows,
        totals,
        low_max=low_max,
        high_min=high_min,
        bg_max_frac=bg_max_frac,
        max_gap_windows=max_gap_windows,
        min_run_mb=min_run_mb,
        min_segment_sites=min_segment_sites,
        min_tested_frac=min_tested_frac,
        min_high_frac=min_high_frac,
        min_private_windows=min_private_windows,
        min_mismatch=min_mismatch,
        window_bp=window_bp,
    )
    segments = annotate_segment_recurrence(segments)
    summary = summarise_private_segments(
        summary,
        segments,
        min_run_mb=min_run_mb,
        min_tested_frac=min_tested_frac,
        min_high_frac=min_high_frac,
        min_private_windows=min_private_windows,
        low_max=low_max,
    )
    track, hotspots = hotspot_table(
        windows,
        hotspot_frac=hotspot_frac,
        min_pairs=min_hotspot_pairs,
    )
    class_summary = summarise_classes(summary)
    if not segments.empty:
        segment_meta = summary[
            [
                "pair_key",
                "subgenome",
                "set",
                "germplasm_name",
                "sample1",
                "sample2",
                "check_status",
                "genome_hom_ibs",
            ]
        ].drop_duplicates(["pair_key", "subgenome"])
        segments = segments.merge(
            segment_meta, on=["pair_key", "subgenome"], how="left"
        )

    low_windows = windows.loc[windows["is_private_low"]].copy()
    low_windows = low_windows.sort_values(
        ["subgenome", "chrom_rank", "start", "pair_key"]
    ).drop(columns=["chrom_rank"])

    prefix = str(output_prefix)
    save_df_to_tsv(
        summary.sort_values(
            ["set", "subgenome", "pair_class", "longest_run_mb"],
            ascending=[True, True, True, False],
        ),
        f"{prefix}.pair_summary.tsv",
        float_format="%.6g",
    )
    save_df_to_tsv(segments, f"{prefix}.segments.tsv", float_format="%.6g")
    save_df_to_tsv(
        low_windows, f"{prefix}.private_low_windows.tsv", float_format="%.6g"
    )
    save_df_to_tsv(hotspots, f"{prefix}.hotspots.tsv", float_format="%.6g")
    save_df_to_tsv(class_summary, f"{prefix}.class_summary.tsv", float_format="%.6g")

    plot_track_pairs(
        windows,
        summary,
        segments,
        prefix,
        track_pairs=track_pairs,
        track_bin_mb=track_bin_mb,
        auto_top_n=plot_top_n,
        track_all=track_all,
        merge_cutoff=merge_cutoff,
        low_max=low_max,
        high_min=high_min,
        min_comp=min_hom,
        pair_plot_dir=pair_plot_dir,
    )
    plot_summary(
        summary,
        track,
        prefix,
        min_run_mb=min_run_mb,
        merge_cutoff=merge_cutoff,
        low_max=low_max,
        high_min=high_min,
        window_bp=window_bp,
    )

    counts = (
        summary.loc[summary["set"] == "not merged", "pair_class"]
        .value_counts()
        .to_dict()
    )
    control_counts = (
        summary.loc[summary["set"] == "merged control", "pair_class"]
        .value_counts()
        .to_dict()
    )
    logger.info("Failed-pair classes: %s", counts)
    logger.info("Merged-control classes: %s", control_counts)
    logger.info(
        "Segments kept: %s; hotspot windows: %s",
        len(segments),
        len(hotspots),
    )
    return {
        "pairs": n_failed,
        "controls": n_control,
        "windows": len(windows),
        "segments": len(segments),
        "hotspots": len(hotspots),
        "classes": counts,
        "control_classes": control_counts,
    }


PAIR_PLOT_COLUMNS = [
    "set",
    "pair_key",
    "germplasm_name",
    "sample1",
    "sample2",
    "ploidy1",
    "ploidy2",
    "subgenomes",
    "hom_ibs",
]


def prepare_pair_plot_inputs(
    pairs_path: str | Path,
    workdir: str | Path,
    *,
    min_hom_ibs: float = 0.0,
    subgenomes: Iterable[str] = SUBGENOME_ORDER,
    extra_pairs: Sequence[str] = (),
    include_threshold: bool = True,
) -> Path:
    """Select pairs from any published pair table and write the plot inputs.

    The table needs ``sample1``, ``sample2`` and ``hom_ibs``; ploidy and
    subgenome columns are used when present, otherwise the pair is assumed to
    carry every requested subgenome. Writes ``analysis.pairs.tsv`` plus one
    PLINK ``--keep`` list per subgenome, which the caller uses to subset the
    bed files before scoring.

    ``extra_pairs`` entries are ``sample1:sample2[:PLOIDY]`` and are added even
    when their hom-SNP IBS sits below ``min_hom_ibs``, which is how negative
    controls and deliberately low-IBS pairs get plotted. Their ploidy and score
    are read from the same table when the pair is present there. Set
    ``include_threshold`` to ``False`` to plot only those extra pairs.
    """
    outdir = Path(workdir)
    outdir.mkdir(parents=True, exist_ok=True)
    all_pairs = pd.read_csv(Path(pairs_path), sep="\t", dtype=str, keep_default_na=False)
    required = {"sample1", "sample2", "hom_ibs"}
    missing = required.difference(all_pairs.columns)
    if missing:
        fail(f"{pairs_path} is missing columns: {sorted(missing)}")

    all_pairs["hom_ibs"] = pd.to_numeric(all_pairs["hom_ibs"], errors="coerce")
    if include_threshold:
        pairs = all_pairs.loc[all_pairs["hom_ibs"] >= float(min_hom_ibs)].copy()
    else:
        pairs = all_pairs.iloc[0:0].copy()

    if extra_pairs:
        wanted = _parse_extra_pairs(extra_pairs)
        present = {
            (str(row["sample1"]), str(row["sample2"])): row
            for _, row in all_pairs.iterrows()
        }
        known = {
            (str(row["sample1"]), str(row["sample2"]))
            for _, row in pairs.iterrows()
        }
        additions: list[dict] = []
        for first, second, ploidy in wanted:
            if (first, second) in known:
                continue
            known.add((first, second))
            source = present.get((first, second), present.get((second, first)))
            if source is not None:
                additions.append(dict(source))
                continue
            if not ploidy:
                logger.warning(
                    "Extra pair %s-%s is absent from %s and has no ploidy; "
                    "assuming every requested subgenome",
                    first,
                    second,
                    pairs_path,
                )
            additions.append(
                {
                    "sample1": first,
                    "sample2": second,
                    "ploidy1": ploidy,
                    "ploidy2": ploidy,
                    "subgenomes": "".join(subgenomes),
                    "hom_ibs": np.nan,
                }
            )
        if additions:
            pairs = pd.concat([pairs, pd.DataFrame(additions)], ignore_index=True)
        logger.info(
            "Added %s requested pair(s); %s below the %s threshold",
            len(additions),
            sum(1 for row in additions if not _is_finite(row.get("hom_ibs")) or float(row["hom_ibs"]) < float(min_hom_ibs)),
            min_hom_ibs,
        )

    if pairs.empty:
        fail(
            f"No pair selected from {pairs_path} "
            f"(threshold hom-SNP IBS >= {min_hom_ibs}, {len(extra_pairs)} extra requested)"
        )

    for column in ("ploidy1", "ploidy2"):
        if column not in pairs.columns:
            pairs[column] = ""
    if "subgenomes" not in pairs.columns:
        pairs["subgenomes"] = "".join(subgenomes)
    pairs["subgenomes"] = [
        text if text else "".join(subgenomes) for text in pairs["subgenomes"].astype(str)
    ]
    if "germplasm_name" not in pairs.columns:
        pairs["germplasm_name"] = ""
    # Downstream window scoring expects these two; the source table may lack them.
    for column in ("coverage_min", "check_status"):
        if column not in pairs.columns:
            pairs[column] = ""
    extra_keys = {f"{first}|{second}" for first, second, _ in _parse_extra_pairs(extra_pairs)}
    pairs["set"] = [
        "requested" if f"{first}|{second}" in extra_keys else "selected"
        for first, second in zip(pairs["sample1"], pairs["sample2"])
    ]
    pairs["pair_key"] = [
        f"{label}|{first}|{second}"
        for label, first, second in zip(pairs["set"], pairs["sample1"], pairs["sample2"])
    ]
    pairs = pairs.loc[:, [column for column in PAIR_PLOT_COLUMNS if column in pairs.columns]]
    pairs = pairs.sort_values("hom_ibs", ascending=False).reset_index(drop=True)

    table_path = outdir / "analysis.pairs.tsv"
    save_df_to_tsv(pairs, str(table_path))
    write_keep_files(pairs, outdir, subgenomes)
    logger.info(
        "Prepared %s pairs for per-pair plots (%s above threshold, %s requested)",
        len(pairs),
        int((pairs["set"] == "selected").sum()),
        int((pairs["set"] == "requested").sum()),
    )
    return table_path


def _parse_extra_pairs(extra_pairs: Sequence[str]) -> list[tuple[str, str, str]]:
    """Parse ``sample1:sample2[:PLOIDY]`` specs into ordered sample pairs."""
    parsed: list[tuple[str, str, str]] = []
    for entry in extra_pairs:
        text = str(entry).strip()
        if not text:
            continue
        parts = [part.strip() for part in re.split(r"[:=]", text)]
        if len(parts) < 2 or not parts[0] or not parts[1]:
            logger.warning("Ignoring unusable requested pair: %s", text)
            continue
        first, second = sorted((parts[0], parts[1]))
        ploidy = parts[2].upper() if len(parts) >= 3 and parts[2] else ""
        parsed.append((first, second, ploidy))
    return parsed


def run_pair_ibs_plots(
    bed_prefixes: dict[str, str | Path],
    pairs_table_path: str | Path,
    output_dir: str | Path,
    *,
    window_bp: int = 1_000_000,
    min_hom: int = 50,
    bin_mb: float = 1.0,
    min_comp: int = 50,
    merge_cutoff: float = 0.999,
    low_max: float = 0.98,
    high_min: float = 0.995,
) -> dict[str, object]:
    """Write per-pair IBS plot bundles for every selected pair.

    Produces the same folder layout as the combine low-IBS track
    (``<sample1>__<sample2>/`` holding ``{A,B,D}.png``, ``bins.*.tsv`` and
    ``pair.summary.tsv``), without the segment and hotspot analysis that track
    adds on top.
    """
    pairs = pd.read_csv(
        Path(pairs_table_path), sep="\t", dtype=str, keep_default_na=False
    )
    pairs["hom_ibs"] = pd.to_numeric(pairs["hom_ibs"], errors="coerce")
    if pairs.empty:
        fail(f"No pair to plot in {pairs_table_path}")

    window_frames: list[pd.DataFrame] = []
    total_frames: list[pd.DataFrame] = []
    for sg, prefix in bed_prefixes.items():
        if sg not in SUBGENOME_ORDER:
            continue
        windows, totals = windowed_hom_ibs(
            prefix,
            pairs,
            sg,
            window_bp=window_bp,
            min_hom=min_hom,
            bg_low_max=low_max,
        )
        if windows.empty:
            continue
        window_frames.append(windows)
        total_frames.append(totals)
    if not window_frames:
        fail("No subgenome produced any window; nothing to plot")

    windows = pd.concat(window_frames, ignore_index=True)
    totals = pd.concat(total_frames, ignore_index=True)

    summary = totals.copy()
    summary["pair_class"] = np.where(
        summary["genome_hom_ibs"] >= float(high_min),
        "duplicate-like",
        np.where(
            summary["genome_hom_ibs"] < float(low_max), "low hom-SNP IBS", "intermediate"
        ),
    )
    meta = pairs.loc[
        :, [c for c in ("pair_key", "germplasm_name", "sample1", "sample2") if c in pairs.columns]
    ].drop_duplicates("pair_key")
    summary = summary.merge(meta, on="pair_key", how="left")

    root = Path(output_dir)
    root.mkdir(parents=True, exist_ok=True)
    written_pairs = 0
    for pair_key in summary["pair_key"].drop_duplicates():
        folder = root / pair_folder_name(
            str(summary.loc[summary["pair_key"] == pair_key, "sample1"].iloc[0]),
            str(summary.loc[summary["pair_key"] == pair_key, "sample2"].iloc[0]),
        )
        written = write_pair_bundle(
            windows,
            summary,
            None,
            pair_key,
            folder,
            bin_mb=bin_mb,
            min_comp=min_comp,
            merge_cutoff=merge_cutoff,
            low_max=low_max,
            high_min=high_min,
        )
        if written:
            written_pairs += 1
        else:
            logger.warning("%s: no figure written", pair_key)

    save_df_to_tsv(summary, str(root.parent / f"{root.name}.pair_summary.tsv"), float_format="%.6g")
    logger.info(
        "Wrote per-pair bundles for %s of %s pairs under %s",
        written_pairs,
        len(summary["pair_key"].drop_duplicates()),
        root,
    )
    return {
        "pairs": int(len(summary["pair_key"].drop_duplicates())),
        "bundles": written_pairs,
        "windows": len(windows),
    }
