"""Load and validate GCTA/PLINK2 GRM files for the WAP association panel.

The GRM is stored in GCTA's single-precision triangular binary format.  These
helpers expand that format into a symmetric matrix, verify the sample IDs and
marker QC, and write the small review artefacts used by the association team.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from pathlib import Path

import numpy as np
import pandas as pd

from infra.wheat.ref_v1 import get_ref_v1_chr_name, plink_segment_to_ref_position
from infra.utils.io import save_df_to_tsv


_SELECTED_CODING_MASKS = frozenset(
    {"plof_high", "mis_consensus", "mis_severe", "protein_altering"}
)


def _read_ids(path: str | Path) -> list[str]:
    """Read IDs from keep, BIM, GCTA id, or extract files.

    One-column files use column 1; two-column GCTA IDs and six-column BIM
    files use the IID/ID column.  Header/comment rows are ignored.
    """

    ids: list[str] = []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split()
            ids.append(fields[0] if len(fields) == 1 else fields[1])
    return ids


def _arm_id_to_ref(arm_id: str, local_pos: int) -> tuple[str, int]:
    """Map a PLINK arm ID and local position exactly as v1_1_exon_refchr.nf.

    The chromosome name comes from ``get_ref_v1_chr_name`` and the linear
    reference position from ``plink_segment_to_ref_position``.  For example,
    ``2-82978`` maps to ``chr1A:471386983``.
    """

    arm = int(arm_id)
    _, ref_pos = plink_segment_to_ref_position(arm, local_pos)
    return get_ref_v1_chr_name(arm), ref_pos


def _parse_chrompos_prefixes(ids: Sequence[str]) -> tuple[set[str], list[str]]:
    """Return chromosome prefixes and malformed values for ``<chrom>-<pos>`` IDs."""

    prefixes: set[str] = set()
    malformed: list[str] = []
    for value in ids:
        parts = value.split("-")
        if len(parts) != 2 or not all(part.isdigit() for part in parts):
            malformed.append(value)
        else:
            prefixes.add(parts[0])
    return prefixes, malformed


def _parse_chrompos(value: str) -> tuple[str, int] | None:
    """Parse a proven ``<prefix>-<pos>`` identifier, or return ``None``."""

    parts = value.split("-")
    if len(parts) != 2 or not parts[0] or not parts[1].isdigit():
        return None
    return parts[0], int(parts[1])


def _is_missing_gene(value: str) -> bool:
    return value.strip().upper() in {"", "-", ".", "NA", "NAN"}


def _read_named_column(path: str | Path, column: str) -> set[str]:
    """Read one named TSV column, skipping blank/comment rows."""

    values: set[str] = set()
    with open(path, encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        if column not in header:
            raise ValueError(f"{path} has no {column!r} column")
        index = header.index(column)
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if index < len(fields):
                values.add(fields[index])
    return values


def _iter_bim_rows(path: str | Path):
    """Yield ``(chrom, id, pos, a1, a2)`` from a PLINK BIM file."""

    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) < 6:
                continue
            try:
                pos = int(fields[3])
            except ValueError:
                continue
            yield fields[0], fields[1], pos, fields[4], fields[5]


def _position_map(rows: Mapping[str, tuple[str, int, str, str]]):
    positions: dict[tuple[str, int], list[tuple[str, frozenset[str]]]] = {}
    for marker_id, (chrom, pos, a1, a2) in rows.items():
        positions.setdefault((chrom, pos), []).append(
            (marker_id, frozenset((a1, a2)))
        )
    return positions


def _reconstruct_exact_masks(
    variant_sets_path: str | Path,
    wap_counts_path: str | Path,
    wgs_counts_path: str | Path,
    exclude_ids: set[str],
) -> dict[str, object]:
    """Rebuild the 52run exact pLoF/protein flags from variant sets and counts.

    This mirrors ``gene_bed_analysis.R``: selected coding masks are joined to
    WAP and WGS-core allele counts, then the exact rare masks are computed
    before the N-codon/gene exclusions used by the association runs.
    """

    selected: dict[str, tuple[str, str]] = {}
    duplicate_selected = 0
    malformed_sets = 0
    with open(variant_sets_path, encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        index = {name: i for i, name in enumerate(header)}
        for name in ("ID", "coding_mask", "Gene"):
            if name not in index:
                raise ValueError(f"{variant_sets_path} has no {name!r} column")
        id_i, cm_i, gene_i = index["ID"], index["coding_mask"], index["Gene"]
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if max(id_i, cm_i, gene_i) >= len(fields):
                malformed_sets += 1
                continue
            cm = fields[cm_i]
            if cm not in _SELECTED_CODING_MASKS:
                continue
            sid = fields[id_i]
            if sid in selected:
                duplicate_selected += 1
                continue
            selected[sid] = (cm, fields[gene_i])

    def load_counts(path: str | Path):
        counts: dict[str, tuple[float, float, str, str]] = {}
        malformed = 0
        with open(path, encoding="utf-8") as handle:
            header = handle.readline().rstrip("\n").split("\t")
            index = {name: i for i, name in enumerate(header)}
            for name in ("ID", "REF", "ALT", "ALT_CTS", "OBS_CT"):
                if name not in index:
                    raise ValueError(f"{path} has no {name!r} column")
            id_i, ref_i, alt_i, ac_i, an_i = (
                index["ID"],
                index["REF"],
                index["ALT"],
                index["ALT_CTS"],
                index["OBS_CT"],
            )
            for line in handle:
                if not line.strip() or line.startswith("#"):
                    continue
                fields = line.rstrip("\n").split("\t")
                if max(id_i, ref_i, alt_i, ac_i, an_i) >= len(fields):
                    malformed += 1
                    continue
                sid = fields[id_i]
                if sid not in selected:
                    continue
                try:
                    ac = float(fields[ac_i])
                    an = float(fields[an_i])
                except ValueError:
                    ac = an = float("nan")
                counts[sid] = (ac, an, fields[ref_i], fields[alt_i])
        return counts, malformed

    wap_counts, malformed_wap = load_counts(wap_counts_path)
    wgs_counts, malformed_wgs = load_counts(wgs_counts_path)

    no_gene_ids = {
        sid for sid, (_, gene) in selected.items() if _is_missing_gene(gene)
    }
    excluded_selected = set(selected) & exclude_ids
    exact_plof_pre: set[str] = set()
    exact_protein_pre: set[str] = set()
    missing_wap = 0
    missing_wgs = 0
    allele_mismatch = 0
    invalid_counts = 0
    for sid, (cm, _gene) in selected.items():
        wap = wap_counts.get(sid)
        wgs = wgs_counts.get(sid)
        if wap is None:
            missing_wap += 1
            continue
        if wgs is None:
            missing_wgs += 1
            continue
        wac, wan, wref, walt = wap
        gac, gan, gref, galt = wgs
        if wref != gref or walt != galt:
            allele_mismatch += 1
            continue
        if not (
            np.isfinite(wac)
            and np.isfinite(wan)
            and np.isfinite(gac)
            and np.isfinite(gan)
            and 0 <= wac <= wan
            and 0 <= gac <= gan
        ):
            invalid_counts += 1
            continue
        wmin = min(wac, wan - wac)
        gmin = min(gac, gan - gac)
        wap_rare = wan > 0 and wmin > 0 and 100 * wmin < wan
        wgs_rare = gan > 0 and gmin > 0 and 100 * gmin < gan
        if wap_rare and cm == "plof_high":
            exact_plof_pre.add(sid)
        if wap_rare and wgs_rare:
            exact_protein_pre.add(sid)

    removed_plof = {
        sid
        for sid in exact_plof_pre
        if sid in excluded_selected and sid not in no_gene_ids
    }
    removed_protein = {
        sid
        for sid in exact_protein_pre
        if sid in excluded_selected and sid not in no_gene_ids
    }
    exact_plof = exact_plof_pre - no_gene_ids - excluded_selected
    exact_protein = exact_protein_pre - no_gene_ids - excluded_selected

    return {
        "exact_plof_pre": exact_plof_pre,
        "exact_protein_pre": exact_protein_pre,
        "exact_plof": exact_plof,
        "exact_protein": exact_protein,
        "exact_pre_union": exact_plof_pre | exact_protein_pre,
        "exact_union": exact_plof | exact_protein,
        "removed_plof": removed_plof,
        "removed_protein": removed_protein,
        "diagnostics": {
            "selected": len(selected),
            "duplicate_selected": duplicate_selected,
            "malformed_sets": malformed_sets,
            "malformed_wap": malformed_wap,
            "malformed_wgs": malformed_wgs,
            "missing_wap": missing_wap,
            "missing_wgs": missing_wgs,
            "allele_mismatch": allele_mismatch,
            "invalid_counts": invalid_counts,
            "no_gene": len(no_gene_ids),
            "excluded_candidates": len(excluded_selected),
            "removed_plof": len(removed_plof),
            "removed_protein": len(removed_protein),
        },
    }


def _add_rare_overlap_checks(
    add: Callable[..., None],
    group: str,
    rare_ids: set[str],
    rare_allele_bim: str | Path,
    candidate_rows: Mapping[str, tuple[str, int, str, str]],
    candidate_prefix_chrom: Mapping[str, Sequence[str]],
    final_rows: Mapping[str, tuple[str, int, str, str]],
    exact_info: Mapping[str, object] | None,
) -> None:
    """Add coordinate/allele overlap checks for one A/B/D rare source."""

    candidate_positions = _position_map(candidate_rows)
    final_positions = _position_map(final_rows)

    exact_pre_union: set[str] = set()
    if exact_info is not None:
        exact_pre_union = set(exact_info["exact_pre_union"])  # type: ignore[arg-type]
    target_ids = rare_ids | exact_pre_union

    add(f"rare_extract_ids_{group}", True, len(rare_ids), "reported")
    if exact_info is not None:
        exact_eligible = set(exact_info["exact_union"])  # type: ignore[arg-type]
        removed = set(exact_info["removed_plof"]) | set(  # type: ignore[arg-type]
            exact_info["removed_protein"]  # type: ignore[arg-type]
        )
        add(f"rare_exact_pre_ids_{group}", True, len(exact_pre_union), "reported")
        add(f"rare_exact_eligible_ids_{group}", True, len(exact_eligible), "reported")
        add(f"rare_exact_removed_by_exclude_{group}", True, len(removed), "reported")
        add(
            f"rare_exact_pre_not_in_extracts_{group}",
            True,
            len(exact_pre_union - rare_ids),
            "reported",
        )

    found_ids: set[str] = set()
    duplicate_ids = 0
    malformed_ids = 0
    arm_to_ref_mismatches = 0
    invalid_alleles = 0
    rare_prefix_chrom: dict[str, set[str]] = {}

    candidate_position_overlap: set[str] = set()
    candidate_allele_overlap: set[str] = set()
    candidate_allele_mismatch: set[str] = set()
    final_position_overlap: set[str] = set()
    final_allele_overlap: set[str] = set()
    final_allele_mismatch: set[str] = set()
    raw_position_overlap: set[str] = set()
    raw_allele_overlap: set[str] = set()
    exact_position_overlap: set[str] = set()
    exact_allele_overlap: set[str] = set()

    for chrom, marker_id, pos, a1, a2 in _iter_bim_rows(rare_allele_bim):
        if marker_id not in target_ids:
            continue
        if marker_id in found_ids:
            duplicate_ids += 1
        else:
            found_ids.add(marker_id)

        parsed = _parse_chrompos(marker_id)
        if parsed is None:
            malformed_ids += 1
        else:
            prefix, id_pos = parsed
            rare_prefix_chrom.setdefault(prefix, set()).add(chrom)
            try:
                expected_chrom, expected_pos = _arm_id_to_ref(prefix, id_pos)
            except (TypeError, ValueError):
                arm_to_ref_mismatches += 1
            else:
                if expected_chrom != chrom or expected_pos != pos:
                    arm_to_ref_mismatches += 1

        allele_set = frozenset((a1, a2))
        if not allele_set <= {"A", "C", "G", "T"}:
            invalid_alleles += 1

        key = (chrom, pos)
        position_overlap = key in candidate_positions or key in final_positions
        allele_overlap = False
        if key in candidate_positions:
            for marker_id_c, marker_alleles in candidate_positions[key]:
                candidate_position_overlap.add(marker_id_c)
                if marker_alleles == allele_set:
                    candidate_allele_overlap.add(marker_id_c)
                    allele_overlap = True
                else:
                    candidate_allele_mismatch.add(marker_id_c)
        if key in final_positions:
            for marker_id_f, marker_alleles in final_positions[key]:
                final_position_overlap.add(marker_id_f)
                if marker_alleles == allele_set:
                    final_allele_overlap.add(marker_id_f)
                    allele_overlap = True
                else:
                    final_allele_mismatch.add(marker_id_f)

        if position_overlap:
            if marker_id in rare_ids:
                raw_position_overlap.add(marker_id)
            if marker_id in exact_pre_union:
                exact_position_overlap.add(marker_id)
        if allele_overlap:
            if marker_id in rare_ids:
                raw_allele_overlap.add(marker_id)
            if marker_id in exact_pre_union:
                exact_allele_overlap.add(marker_id)

    candidate_prefix_sets = {
        prefix: set(chroms) for prefix, chroms in candidate_prefix_chrom.items()
    }
    unknown_prefixes: set[str] = set()
    prefix_mismatches = 0
    for prefix, chroms in rare_prefix_chrom.items():
        expected = candidate_prefix_sets.get(prefix)
        if expected is None:
            unknown_prefixes.add(prefix)
        elif expected != chroms:
            prefix_mismatches += 1

    add(
        f"rare_allele_source_ids_found_{group}",
        found_ids == target_ids,
        len(found_ids),
        len(target_ids),
    )
    add(
        f"rare_allele_source_duplicate_ids_{group}",
        duplicate_ids == 0,
        duplicate_ids,
        0,
    )
    add(
        f"rare_allele_source_id_malformed_{group}",
        malformed_ids == 0,
        malformed_ids,
        0,
    )
    add(
        f"rare_allele_source_arm_to_ref_matches_bim_{group}",
        arm_to_ref_mismatches == 0,
        arm_to_ref_mismatches,
        0,
    )
    add(
        f"rare_allele_source_known_prefixes_{group}",
        not unknown_prefixes,
        len(unknown_prefixes),
        0,
    )
    add(
        f"rare_allele_source_prefix_chrom_matches_candidate_{group}",
        prefix_mismatches == 0,
        prefix_mismatches,
        0,
    )
    add(
        f"rare_allele_source_alleles_valid_{group}",
        invalid_alleles == 0,
        invalid_alleles,
        0,
    )
    add(
        f"candidate_rare_position_overlap_{group}",
        not candidate_position_overlap,
        len(candidate_position_overlap),
        0,
    )
    add(
        f"candidate_rare_allele_overlap_{group}",
        not candidate_allele_overlap,
        len(candidate_allele_overlap),
        0,
    )
    add(
        f"candidate_rare_allele_mismatch_at_shared_position_{group}",
        not candidate_allele_mismatch,
        len(candidate_allele_mismatch),
        0,
    )
    add(
        f"final_rare_position_overlap_{group}",
        not final_position_overlap,
        len(final_position_overlap),
        0,
    )
    add(
        f"final_rare_allele_overlap_{group}",
        not final_allele_overlap,
        len(final_allele_overlap),
        0,
    )
    add(
        f"final_rare_allele_mismatch_at_shared_position_{group}",
        not final_allele_mismatch,
        len(final_allele_mismatch),
        0,
    )
    if exact_info is not None:
        exact_found = exact_pre_union & found_ids
        raw_found = rare_ids & found_ids
        add(
            f"rare_extract_ids_found_{group}",
            raw_found == rare_ids,
            len(raw_found),
            len(rare_ids),
        )
        add(
            f"rare_exact_ids_found_{group}",
            exact_found == exact_pre_union,
            len(exact_found),
            len(exact_pre_union),
        )
        add(
            f"rare_extract_position_overlap_{group}",
            not raw_position_overlap,
            len(raw_position_overlap),
            0,
        )
        add(
            f"rare_extract_allele_overlap_{group}",
            not raw_allele_overlap,
            len(raw_allele_overlap),
            0,
        )
        add(
            f"rare_exact_position_overlap_{group}",
            not exact_position_overlap,
            len(exact_position_overlap),
            0,
        )
        add(
            f"rare_exact_allele_overlap_{group}",
            not exact_allele_overlap,
            len(exact_allele_overlap),
            0,
        )


def expand_lower_triangle(values: np.ndarray, n_samples: int) -> np.ndarray:
    """Expand GCTA's row-wise lower triangle into a symmetric float64 matrix."""

    expected = n_samples * (n_samples + 1) // 2
    if values.size != expected:
        raise ValueError(
            f"Triangular GRM has {values.size} values, expected {expected} "
            f"for {n_samples} samples"
        )
    matrix = np.zeros((n_samples, n_samples), dtype=np.float64)
    offset = 0
    for row in range(n_samples):
        stop = offset + row + 1
        matrix[row, : row + 1] = values[offset:stop]
        offset = stop
    return matrix + matrix.T - np.diag(np.diag(matrix))


def load_gcta_grm(prefix: str | Path) -> tuple[list[str], np.ndarray, np.ndarray | None]:
    """Read ``<prefix>.grm.bin``, ``.grm.N.bin`` and ``.grm.id``."""

    prefix = str(prefix)
    ids = _read_ids(f"{prefix}.grm.id")
    values = np.fromfile(f"{prefix}.grm.bin", dtype=np.float32)
    if values.size != len(ids) * (len(ids) + 1) // 2:
        raise ValueError(
            f"{prefix}.grm.bin size {values.size} does not match {len(ids)} IDs"
        )
    n_path = Path(f"{prefix}.grm.N.bin")
    n_values = np.fromfile(n_path, dtype=np.float32) if n_path.exists() else None
    if n_values is not None and n_values.size != values.size:
        raise ValueError(f"{n_path} has {n_values.size} values, expected {values.size}")
    return ids, values, n_values


def _load_marker_table(
    bim_path: str | Path,
    afreq_path: str | Path,
    vmiss_path: str | Path,
) -> pd.DataFrame:
    bim = pd.read_csv(
        bim_path,
        sep="\t",
        header=None,
        names=["CHROM", "ID", "CM", "POS", "A1", "A2"],
        dtype={"CHROM": str, "ID": str, "A1": str, "A2": str},
    )
    af = pd.read_csv(afreq_path, sep="\t")
    vm = pd.read_csv(vmiss_path, sep="\t")
    af = af.rename(columns={"#CHROM": "CHROM"})
    vm = vm.rename(columns={"#CHROM": "CHROM"})
    af = af.copy()
    af["ALT_FREQS"] = pd.to_numeric(af["ALT_FREQS"], errors="coerce")
    af["MAF"] = np.minimum(af["ALT_FREQS"], 1.0 - af["ALT_FREQS"])
    vm = vm.copy()
    vm["F_MISS"] = pd.to_numeric(vm["F_MISS"], errors="coerce")
    markers = bim.merge(
        af[["ID", "REF", "ALT", "ALT_FREQS", "MAF"]], on="ID", how="left", validate="one_to_one"
    ).merge(
        vm[["ID", "F_MISS"]], on="ID", how="left", validate="one_to_one"
    )
    if markers[["ALT_FREQS", "MAF", "F_MISS"]].isna().any().any():
        raise ValueError("Final marker QC table has missing allele-frequency/missingness values")
    return markers[
        [
            "CHROM",
            "POS",
            "ID",
            "A1",
            "A2",
            "REF",
            "ALT",
            "ALT_FREQS",
            "MAF",
            "F_MISS",
        ]
    ]


def run_grm_checks(
    grm_prefix: str | Path,
    expected_ids_path: str | Path,
    final_bim_path: str | Path,
    final_afreq_path: str | Path,
    final_vmiss_path: str | Path,
    candidate_bims: Mapping[str, str | Path],
    rare_extract_groups: Mapping[str, Sequence[str | Path]],
    check_path: str | Path,
    markers_path: str | Path,
    matrix_path: str | Path,
    *,
    expected_sample_count: int = 1993,
    expected_candidate_markers: int = 75234,
    maf_min: float = 0.05,
    miss_max: float = 0.2,
    eig_tolerance: float = 1e-5,
    rare_allele_bims: Mapping[str, str | Path] | None = None,
    rare_exact_variant_sets: Mapping[str, str | Path] | None = None,
    rare_exact_wap_counts: Mapping[str, str | Path] | None = None,
    rare_exact_wgs_counts: Mapping[str, str | Path] | None = None,
    rare_exact_exclude_path: str | Path | None = None,
) -> int:
    """Validate a GRM and write check, marker, and matrix tables.

    ``grm_prefix`` is the PLINK2 ``--out`` base; files are
    ``<prefix>.grm.bin``, ``<prefix>.grm.N.bin``, and ``<prefix>.grm.id``.
    Returns the number of failed checks; callers should exit non-zero when it
    is non-zero.  The check table is written even when checks fail.
    """

    ids, values, n_values = load_gcta_grm(grm_prefix)
    expected_ids = _read_ids(expected_ids_path)
    keep_lines = Path(expected_ids_path).read_text(encoding="utf-8").splitlines()
    keep_headers = [line.strip() for line in keep_lines if line.strip().startswith("#")]
    keep_data_lines = [
        line.strip()
        for line in keep_lines
        if line.strip() and not line.strip().startswith("#")
    ]
    grm_id_lines = [
        line
        for line in Path(f"{grm_prefix}.grm.id").read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    n_samples = len(ids)
    matrix = expand_lower_triangle(values, n_samples)
    markers = _load_marker_table(final_bim_path, final_afreq_path, final_vmiss_path)
    marker_ids = set(markers["ID"])

    candidate_ids_by_group: dict[str, set[str]] = {}
    candidate_prefixes_by_group: dict[str, set[str]] = {}
    candidate_malformed_by_group: dict[str, list[str]] = {}
    candidate_ambiguous_by_group: dict[str, dict[str, list[str]]] = {}
    candidate_row_counts: dict[str, int] = {}
    candidate_rows_by_group: dict[str, dict[str, tuple[str, int, str, str]]] = {}
    candidate_prefix_chrom_by_group: dict[str, dict[str, list[str]]] = {}
    candidate_arm_to_ref_mismatches: dict[str, int] = {}
    candidate_coordinate_errors: dict[str, int] = {}
    candidate_invalid_alleles: dict[str, int] = {}
    for group, path in candidate_bims.items():
        group_ids: list[str] = []
        prefix_chrom: dict[str, set[str]] = {}
        rows: dict[str, tuple[str, int, str, str]] = {}
        coordinate_errors = 0
        arm_to_ref_mismatches = 0
        invalid_alleles = 0
        with open(path, encoding="utf-8") as handle:
            for line in handle:
                if not line.strip() or line.startswith("#"):
                    continue
                fields = line.split()
                if len(fields) < 2:
                    group_ids.append("")
                    coordinate_errors += 1
                    continue
                chrom, marker_id = fields[0], fields[1]
                group_ids.append(marker_id)
                prefix = marker_id.split("-")[0]
                prefix_chrom.setdefault(prefix, set()).add(chrom)
                if len(fields) < 6:
                    coordinate_errors += 1
                    continue
                try:
                    pos = int(fields[3])
                except ValueError:
                    coordinate_errors += 1
                    continue
                parsed = _parse_chrompos(marker_id)
                if parsed is None:
                    coordinate_errors += 1
                else:
                    try:
                        expected_chrom, expected_pos = _arm_id_to_ref(parsed[0], parsed[1])
                    except (TypeError, ValueError):
                        arm_to_ref_mismatches += 1
                    else:
                        if expected_chrom != chrom or expected_pos != pos:
                            arm_to_ref_mismatches += 1
                if fields[4] not in {"A", "C", "G", "T"} or fields[5] not in {
                    "A",
                    "C",
                    "G",
                    "T",
                }:
                    invalid_alleles += 1
                rows[marker_id] = (chrom, pos, fields[4], fields[5])
        prefixes, malformed = _parse_chrompos_prefixes(group_ids)
        candidate_ids_by_group[group] = set(group_ids)
        candidate_prefixes_by_group[group] = prefixes
        candidate_malformed_by_group[group] = malformed
        candidate_ambiguous_by_group[group] = {
            prefix: sorted(chroms)
            for prefix, chroms in prefix_chrom.items()
            if len(chroms) != 1
        }
        candidate_row_counts[group] = len(group_ids)
        candidate_rows_by_group[group] = rows
        candidate_prefix_chrom_by_group[group] = {
            prefix: sorted(chroms) for prefix, chroms in prefix_chrom.items()
        }
        candidate_arm_to_ref_mismatches[group] = arm_to_ref_mismatches
        candidate_coordinate_errors[group] = coordinate_errors
        candidate_invalid_alleles[group] = invalid_alleles
    candidate_ids = set().union(*candidate_ids_by_group.values()) if candidate_ids_by_group else set()
    candidate_total = sum(candidate_row_counts.values())

    rare_ids_by_group: dict[str, set[str]] = {}
    rare_prefixes_by_group: dict[str, set[str]] = {}
    rare_malformed_by_group: dict[str, list[str]] = {}
    for group, paths in rare_extract_groups.items():
        group_ids = []
        for path in paths:
            group_ids.extend(_read_ids(path))
        prefixes, malformed = _parse_chrompos_prefixes(group_ids)
        rare_ids_by_group[group] = set(group_ids)
        rare_prefixes_by_group[group] = prefixes
        rare_malformed_by_group[group] = malformed
    rare_ids = set().union(*rare_ids_by_group.values()) if rare_ids_by_group else set()
    marker_prefixes, marker_malformed = _parse_chrompos_prefixes(marker_ids)

    candidate_prefix_chrom_union: dict[str, set[str]] = {}
    for prefix_map in candidate_prefix_chrom_by_group.values():
        for prefix, chroms in prefix_map.items():
            candidate_prefix_chrom_union.setdefault(prefix, set()).update(chroms)
    final_rows: dict[str, tuple[str, int, str, str]] = {}
    marker_arm_to_ref_mismatches = 0
    marker_prefix_chrom_mismatches = 0
    for chrom, pos, marker_id, a1, a2 in markers[
        ["CHROM", "POS", "ID", "A1", "A2"]
    ].itertuples(index=False, name=None):
        chrom = str(chrom)
        marker_id = str(marker_id)
        pos = int(pos)
        final_rows[marker_id] = (chrom, pos, str(a1), str(a2))
        parsed = _parse_chrompos(marker_id)
        if parsed is None:
            marker_arm_to_ref_mismatches += 1
            continue
        prefix, id_pos = parsed
        try:
            expected_chrom, expected_pos = _arm_id_to_ref(prefix, id_pos)
        except (TypeError, ValueError):
            marker_arm_to_ref_mismatches += 1
        else:
            if expected_chrom != chrom or expected_pos != pos:
                marker_arm_to_ref_mismatches += 1
        if candidate_prefix_chrom_union.get(prefix) != {chrom}:
            marker_prefix_chrom_mismatches += 1

    diagonal = matrix.diagonal()
    symmetric_diff = float(np.max(np.abs(matrix - matrix.T)))
    eigenvalues = np.linalg.eigvalsh(matrix)
    eigen_min = float(eigenvalues.min())
    grm_rank = int(np.linalg.matrix_rank(matrix))
    grm_rank_effective = int(np.sum(eigenvalues > eig_tolerance))
    grm_rank_with_identity = int(
        np.linalg.matrix_rank(matrix + np.eye(n_samples, dtype=np.float64))
    )
    checks: list[dict[str, object]] = []

    def add(name: str, ok: bool, value: object, expected: object) -> None:
        checks.append(
            {
                "check": name,
                "status": "pass" if ok else "fail",
                "value": value,
                "expected": expected,
            }
        )

    try:
        example_chrom, example_pos = _arm_id_to_ref("2", 82978)
        example_ok = example_chrom == "chr1A" and example_pos == 471386983
        example_value = f"{example_chrom}:{example_pos}"
    except (TypeError, ValueError) as exc:
        example_ok = False
        example_value = f"error:{exc}"
    add(
        "arm_id_example_2_82978",
        example_ok,
        example_value,
        "chr1A:471386983",
    )

    add("samples", n_samples == expected_sample_count, n_samples, expected_sample_count)
    add("sample_ids_unique", len(set(ids)) == n_samples, len(set(ids)), n_samples)
    add(
        "sample_id_set_matches_expected",
        set(ids) == set(expected_ids),
        len(set(ids) & set(expected_ids)),
        len(expected_ids),
    )
    add("sample_id_order_matches_expected", ids == expected_ids, ids == expected_ids, True)
    add(
        "sample_id_match_expected",
        n_samples == expected_sample_count
        and set(ids) == set(expected_ids)
        and ids == expected_ids,
        len(set(ids) & set(expected_ids)),
        expected_sample_count,
    )
    add("keep_header_is_IID", keep_headers == ["#IID"], ";".join(keep_headers), "#IID")
    add(
        "keep_id_count",
        len(keep_data_lines) == expected_sample_count,
        len(keep_data_lines),
        expected_sample_count,
    )
    add(
        "grm_id_line_count",
        len(grm_id_lines) == expected_sample_count,
        len(grm_id_lines),
        expected_sample_count,
    )
    add(
        "grm_id_has_no_header",
        not any(line.lstrip().startswith("#") for line in grm_id_lines),
        int(any(line.lstrip().startswith("#") for line in grm_id_lines)),
        0,
    )
    add(
        "grm_id_two_columns",
        all(len(line.split()) == 2 for line in grm_id_lines),
        sum(len(line.split()) != 2 for line in grm_id_lines),
        0,
    )
    add("grm_values_finite", bool(np.isfinite(values).all()), bool(np.isfinite(values).all()), True)
    add("grm_symmetric", symmetric_diff == 0.0, symmetric_diff, 0.0)
    add("grm_diagonal_positive", bool((diagonal > 0).all()), float(diagonal.min()), "> 0")
    add("grm_diagonal_min", True, float(diagonal.min()), "reported")
    add("grm_diagonal_max", True, float(diagonal.max()), "reported")
    add("grm_diagonal_mean", True, float(diagonal.mean()), "reported")
    add(
        "grm_positive_semidefinite",
        eigen_min >= -eig_tolerance,
        eigen_min,
        f">= {-eig_tolerance:g}",
    )
    add("grm_rank", grm_rank == expected_sample_count, grm_rank, expected_sample_count)
    add(
        "grm_rank_effective_at_eig_tolerance",
        True,
        grm_rank_effective,
        "reported",
    )
    add(
        "grm_rank_with_identity",
        grm_rank_with_identity == expected_sample_count,
        grm_rank_with_identity,
        expected_sample_count,
    )
    if n_values is not None:
        add(
            "grm_N_matches_marker_count",
            bool(np.allclose(n_values, len(markers), rtol=0.0, atol=0.5)),
            ",".join(f"{v:g}" for v in np.unique(n_values)[:5]),
            len(markers),
        )
    else:
        add("grm_N_present", False, "", "required")
    add("markers_nonempty", len(markers) > 0, len(markers), "> 0")
    add("marker_ids_unique", markers["ID"].is_unique, int(markers["ID"].nunique()), len(markers))
    add(
        "marker_alleles_acgt",
        bool(markers[["A1", "A2", "REF", "ALT"]].isin(list("ACGT")).all().all()),
        int(markers[["A1", "A2", "REF", "ALT"]].isin(list("ACGT")).all().all()),
        True,
    )
    add(
        "markers_maf_threshold",
        float(markers["MAF"].min()) >= maf_min - 1e-6,
        float(markers["MAF"].min()),
        f">= {maf_min:g}",
    )
    add(
        "markers_missingness_threshold",
        float(markers["F_MISS"].max()) <= miss_max + 1e-6,
        float(markers["F_MISS"].max()),
        f"<= {miss_max:g}",
    )
    add(
        "marker_ids_parse_as_chrompos",
        not marker_malformed,
        len(marker_malformed),
        0,
    )
    add(
        "marker_arm_to_ref_matches_bim",
        marker_arm_to_ref_mismatches == 0,
        marker_arm_to_ref_mismatches,
        0,
    )
    add(
        "marker_prefix_chrom_matches_candidate",
        marker_prefix_chrom_mismatches == 0,
        marker_prefix_chrom_mismatches,
        0,
    )
    add(
        "candidate_groups_are_A_B_D",
        set(candidate_bims) == {"A", "B", "D"},
        ",".join(sorted(candidate_bims)),
        "A,B,D",
    )
    add(
        "rare_groups_match_candidate_groups",
        set(rare_extract_groups) == set(candidate_bims),
        ",".join(sorted(rare_extract_groups)),
        ",".join(sorted(candidate_bims)),
    )
    for group in sorted(candidate_bims):
        add(
            f"candidate_ids_parse_{group}",
            not candidate_malformed_by_group[group],
            len(candidate_malformed_by_group[group]),
            0,
        )
        add(
            f"candidate_prefix_chrom_map_{group}",
            not candidate_ambiguous_by_group[group],
            len(candidate_ambiguous_by_group[group]),
            0,
        )
        add(
            f"candidate_coordinates_parse_{group}",
            candidate_coordinate_errors[group] == 0,
            candidate_coordinate_errors[group],
            0,
        )
        add(
            f"candidate_arm_to_ref_matches_bim_{group}",
            candidate_arm_to_ref_mismatches[group] == 0,
            candidate_arm_to_ref_mismatches[group],
            0,
        )
        add(
            f"candidate_alleles_acgt_{group}",
            candidate_invalid_alleles[group] == 0,
            candidate_invalid_alleles[group],
            0,
        )
    rare_prefix_union = (
        set().union(*rare_prefixes_by_group.values()) if rare_prefixes_by_group else set()
    )
    add(
        "marker_prefixes_covered_by_rare_scheme",
        marker_prefixes <= rare_prefix_union,
        len(marker_prefixes & rare_prefix_union),
        len(marker_prefixes),
    )
    for group in sorted(rare_extract_groups):
        candidate_prefixes = candidate_prefixes_by_group.get(group, set())
        add(
            f"rare_ids_parse_{group}",
            not rare_malformed_by_group[group],
            len(rare_malformed_by_group[group]),
            0,
        )
        add(
            f"rare_ids_nonempty_{group}",
            bool(rare_ids_by_group[group]),
            len(rare_ids_by_group[group]),
            "> 0",
        )
        add(
            f"rare_prefixes_match_candidate_{group}",
            rare_prefixes_by_group[group] == candidate_prefixes,
            f"{len(rare_prefixes_by_group[group])}/{len(candidate_prefixes)}",
            "equal",
        )
    add(
        "markers_subset_of_candidate",
        marker_ids <= candidate_ids,
        len(marker_ids & candidate_ids),
        len(marker_ids),
    )
    add(
        "candidate_markers_match_expected",
        candidate_total == expected_candidate_markers,
        candidate_total,
        expected_candidate_markers,
    )
    add("candidate_marker_ids_unique", len(candidate_ids) == candidate_total, len(candidate_ids), candidate_total)
    overlap = marker_ids & rare_ids
    add("markers_overlap_tested_rare", len(overlap) == 0, len(overlap), 0)

    exact_requested = any(
        value is not None
        for value in (
            rare_exact_variant_sets,
            rare_exact_wap_counts,
            rare_exact_wgs_counts,
            rare_exact_exclude_path,
        )
    )
    exact_mappings_complete = False
    if exact_requested:
        exact_mappings_complete = all(
            mapping is not None and set(mapping) >= set(candidate_bims)
            for mapping in (
                rare_exact_variant_sets,
                rare_exact_wap_counts,
                rare_exact_wgs_counts,
            )
        )
    exact_complete = (
        rare_exact_variant_sets is not None
        and rare_exact_wap_counts is not None
        and rare_exact_wgs_counts is not None
        and rare_exact_exclude_path is not None
        and exact_mappings_complete
    )
    add(
        "rare_exact_inputs_complete",
        exact_complete,
        exact_complete,
        True,
    )
    add(
        "rare_allele_source_provided",
        rare_allele_bims is not None,
        "present" if rare_allele_bims is not None else "absent",
        "present",
    )
    if rare_allele_bims is not None:
        add(
            "rare_allele_source_groups",
            set(rare_allele_bims) == set(candidate_bims),
            ",".join(sorted(rare_allele_bims)),
            ",".join(sorted(candidate_bims)),
        )

    if exact_complete:
        exclude_ids = _read_named_column(rare_exact_exclude_path, "ID")
    else:
        exclude_ids = set()

    for group in sorted(candidate_bims):
        exact_info = None
        if exact_complete:
            exact_info = _reconstruct_exact_masks(
                rare_exact_variant_sets[group],
                rare_exact_wap_counts[group],
                rare_exact_wgs_counts[group],
                exclude_ids,
            )
            diagnostics = exact_info["diagnostics"]
            reconstruction_ok = all(
                diagnostics[key] == 0
                for key in (
                    "duplicate_selected",
                    "malformed_sets",
                    "malformed_wap",
                    "malformed_wgs",
                    "missing_wap",
                    "missing_wgs",
                    "allele_mismatch",
                    "invalid_counts",
                )
            )
            add(
                f"rare_exact_selected_ids_{group}",
                True,
                diagnostics["selected"],
                "reported",
            )
            add(
                f"rare_exact_no_gene_{group}",
                True,
                diagnostics["no_gene"],
                "reported",
            )
            add(
                f"rare_exact_inputs_valid_{group}",
                reconstruction_ok,
                ";".join(
                    f"{key}={diagnostics[key]}"
                    for key in (
                        "duplicate_selected",
                        "malformed_sets",
                        "malformed_wap",
                        "malformed_wgs",
                        "missing_wap",
                        "missing_wgs",
                        "allele_mismatch",
                        "invalid_counts",
                    )
                ),
                True,
            )

        if rare_allele_bims is None or group not in rare_allele_bims:
            add(
                f"rare_allele_source_present_{group}",
                False,
                "absent",
                "present",
            )
            continue
        add(
            f"rare_allele_source_present_{group}",
            True,
            "present",
            "present",
        )
        _add_rare_overlap_checks(
            add,
            group,
            rare_ids_by_group.get(group, set()),
            rare_allele_bims[group],
            candidate_rows_by_group[group],
            candidate_prefix_chrom_by_group[group],
            final_rows,
            exact_info,
        )

    save_df_to_tsv(pd.DataFrame(checks), str(check_path), float_format="%.8g")
    save_df_to_tsv(markers, str(markers_path), float_format="%.8g")
    matrix_table = pd.DataFrame(matrix, columns=ids)
    matrix_table.insert(0, "IID", ids)
    save_df_to_tsv(matrix_table, str(matrix_path), float_format="%.7g")
    return sum(row["status"] == "fail" for row in checks)
