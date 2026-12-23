#!/usr/bin/env python3
"""Gene-burden Pearson correlation matrices for the WAPAtlas project.

The variant selection, exclusion, minor-allele flip, per-trait complete-case
sample sets, monomorphic removal and mean imputation are the 52run/59run
contract from ``lmm_select_variants`` / ``lmm_prepare_mask``.  This module only
adds a genotype-burden correlation product:

* one ``<refchr>.<mask>.<N>.bc`` matrix per chromosome, mask and trait
  complete-case sample set;
* one ``<refchr>.<mask>.<N>.genes.tsv`` companion with the matrix gene order.

The binary layout is the common LD matrix layout described in the task:
``uint32 n``, ``uint32[n]`` 1-based gene anchors, ``Float64[n+1]`` cumulative
byte offsets relative to the value section, then ``uint8`` upper-triangle
values ``round((r + 1) * 127)`` with ``255`` for missing.  Only ``j > i`` pairs
whose gene anchor positions differ by at most 10 Mb are stored, ordered by
position and then gene.

Nothing in this module publishes to the data1 tree.  The Nextflow workflow
owns the publication destination; this module writes only into the directory
given on its command line.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import sys
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

PANELS = ("A", "B", "D")
MASK_SET_COLUMNS = {
    "plof": "set_plof_rare_wap",
    "protein": "set_protein_altering_rare_both",
}
ALLOWED_CODING_MASKS = (
    "plof_high",
    "mis_consensus",
    "mis_severe",
    "protein_altering",
)
PAIR_WINDOW_BP = 10_000_000
MISSING_BYTE = 255
_BED_MAGIC = b"\x6c\x1b\x01"
_BED_DOSAGE = np.array([2, -1, 1, 0], dtype=np.int8)


SELECTION_AUDIT_FIELDS = (
    "selected",
    "missing_gene",
    "missing_wap",
    "missing_wgs",
    "monomorphic_wap",
    "maf_at_least_1pct",
    "prior_plof_disagreements",
    "prior_protein_disagreements",
    "ambiguous_coding_candidates",
    "ambiguous_plof_removed",
    "ambiguous_protein_removed",
    "plof_eligible",
    "protein_eligible",
    "eligible",
    "total_genes",
)


def sha256_file(path: Path) -> str:
    """Return the SHA-256 hex digest of a file."""
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def read_fam_ids(path: Path) -> List[str]:
    """Read BED/FAM sample IDs in file order, rejecting missing duplicates."""
    ids: List[str] = []
    with Path(path).open("r", encoding="utf-8") as handle:
        for line in handle:
            if not line.strip():
                continue
            fields = line.split()
            if len(fields) < 2:
                raise ValueError("Invalid fam row")
            ids.append(fields[1])
    if not ids:
        raise ValueError("Fam file has no samples")
    if len(set(ids)) != len(ids):
        raise ValueError("Duplicate genotype sample IDs")
    return ids


def _read_bim(path: Path) -> pd.DataFrame:
    bim = pd.read_csv(
        path,
        sep="\t",
        header=None,
        names=["chrom", "id", "cm", "position", "a1", "a2"],
        engine="c",
        dtype={
            "chrom": "category",
            "id": "string",
            "cm": "float64",
            "position": "int64",
            "a1": "category",
            "a2": "category",
        },
    )
    if bim.shape[1] != 6:
        raise ValueError("Invalid BED bim file")
    if bim["position"].isna().any():
        raise ValueError("Missing BED position")
    return bim


def _flag_values(series: pd.Series) -> np.ndarray:
    """Return boolean values for a logical/string set-selection column."""
    if isinstance(series.dtype, pd.CategoricalDtype):
        categories = series.cat.categories
        if pd.api.types.is_bool_dtype(categories.dtype):
            truth = np.asarray(categories, dtype=bool)
            codes = series.cat.codes.to_numpy()
            out = np.zeros(codes.shape[0], dtype=bool)
            present = codes >= 0
            out[present] = truth[codes[present]]
            return out
    return series.isin(
        [True, "True", "TRUE", "true", "1", "T"]
    ).to_numpy(dtype=bool)


def _read_count_table(path: Path) -> pd.DataFrame:
    frame = pd.read_csv(
        path,
        sep="\t",
        engine="c",
        dtype={
            "#CHROM": "category",
            "ID": "string",
            "REF": "category",
            "ALT": "category",
            "ALT_CTS": "float64",
            "OBS_CT": "float64",
        },
    )
    required = ["#CHROM", "ID", "REF", "ALT", "ALT_CTS", "OBS_CT"]
    if any(column not in frame.columns for column in required):
        raise ValueError("Count table is missing required columns")
    return frame


def select_panel_variants(
    bim_path: Path,
    sets_path: Path,
    wap_counts_path: Path,
    wgs_counts_path: Path,
    exclude_path: Path,
    exclude_sha: Optional[str] = None,
) -> Tuple[pd.DataFrame, Dict[str, int]]:
    """Reproduce the 52run variant selection for one subgenome panel.

    Returns the eligible polymorphic rare variants with the same allele
    orientation and the global selection audit fields.  The BED index is the
    zero-based row in the BED/bim file order.  Variant-gene membership is
    unique by (ID, Gene), while one ID may contribute to multiple genes.
    """
    if exclude_sha is not None and str(exclude_sha).strip():
        actual = sha256_file(Path(exclude_path))
        if actual.lower() != str(exclude_sha).lower():
            raise ValueError("Exclusion file sha256 does not match the expected value")

    bim = _read_bim(Path(bim_path))
    if not bim["id"].is_unique:
        raise ValueError("Duplicate BED variant IDs")
    af = _read_count_table(Path(wap_counts_path))
    wgs = _read_count_table(Path(wgs_counts_path))
    if not af["ID"].is_unique or not wgs["ID"].is_unique:
        raise ValueError("Duplicate frequency variant IDs")
    if len(af) != len(bim) or not af["ID"].equals(bim["id"]):
        raise ValueError("WAP counts are not aligned with BED variant order")
    if len(wgs) != len(bim) or not wgs["ID"].equals(bim["id"]):
        raise ValueError("WGS counts are not aligned with BED variant order")

    sets = pd.read_csv(
        Path(sets_path),
        sep="\t",
        engine="c",
        usecols=[
            "ID",
            "Gene",
            "coding_mask",
            "set_plof_rare_wap",
            "set_protein_altering_rare_both",
        ],
        dtype={
            "ID": "string",
            "Gene": "category",
            "coding_mask": "category",
            "set_plof_rare_wap": "category",
            "set_protein_altering_rare_both": "category",
        },
    )
    if sets[["ID", "Gene"]].duplicated().any():
        raise ValueError("Duplicate set (ID, Gene) pairs")
    selected = sets.loc[
        sets["coding_mask"].isin(ALLOWED_CODING_MASKS)
    ].reset_index(drop=True)
    del sets
    if selected.empty:
        raise ValueError("No eligible polymorphic rare variants")

    bim_index = pd.Index(bim["id"])
    bi = bim_index.get_indexer(selected["ID"])
    if (bi < 0).any():
        raise ValueError("Selected variants missing from BED or frequency table")

    a1 = bim["a1"].to_numpy()[bi]
    a2 = bim["a2"].to_numpy()[bi]
    ref = af["REF"].to_numpy()[bi]
    alt = af["ALT"].to_numpy()[bi]
    wgs_ref = wgs["REF"].to_numpy()[bi]
    wgs_alt = wgs["ALT"].to_numpy()[bi]
    ac = af["ALT_CTS"].to_numpy(dtype=np.float64)[bi]
    an = af["OBS_CT"].to_numpy(dtype=np.float64)[bi]
    wc = wgs["ALT_CTS"].to_numpy(dtype=np.float64)[bi]
    wn = wgs["OBS_CT"].to_numpy(dtype=np.float64)[bi]

    if not np.all(
        ((a1 == ref) & (a2 == alt)) | ((a1 == alt) & (a2 == ref))
    ):
        raise ValueError("BED and AF allele mismatch")
    if not np.array_equal(ref, wgs_ref) or not np.array_equal(alt, wgs_alt):
        raise ValueError("WAP and WGS allele mismatch")
    if (
        not np.isfinite(ac).all()
        or not np.isfinite(an).all()
        or not np.isfinite(wc).all()
        or not np.isfinite(wn).all()
        or np.any(ac < 0)
        or np.any(ac > an)
        or np.any(wc < 0)
        or np.any(wc > wn)
    ):
        raise ValueError("Invalid allele counts")

    wap_minor = np.minimum(ac, an - ac)
    wgs_minor = np.minimum(wc, wn - wc)
    wap_rare = (an > 0) & (wap_minor > 0) & (100 * wap_minor < an)
    wgs_rare = (wn > 0) & (100 * wgs_minor < wn)
    exact_plof = (
        selected["coding_mask"].to_numpy(dtype=object) == "plof_high"
    ) & wap_rare
    exact_protein = wap_rare & wgs_rare
    previous_plof = _flag_values(selected["set_plof_rare_wap"])
    previous_protein = _flag_values(
        selected["set_protein_altering_rare_both"]
    )

    no_gene = (
        selected["Gene"].isna()
        | selected["Gene"].isin(["", "-", "."])
    ).to_numpy(dtype=bool)
    exclude = pd.read_csv(
        Path(exclude_path),
        sep="\t",
        engine="c",
        usecols=["ID"],
        dtype={"ID": "string"},
    )
    exclude_ids = set(exclude["ID"].dropna().astype(str).unique())
    excluded = selected["ID"].isin(exclude_ids).to_numpy(dtype=bool)

    audit = {
        "selected": int(len(selected)),
        "missing_gene": int(no_gene.sum()),
        "missing_wap": int((an == 0).sum()),
        "missing_wgs": int((wn == 0).sum()),
        "monomorphic_wap": int(((an > 0) & (wap_minor == 0)).sum()),
        "maf_at_least_1pct": int(((an > 0) & (100 * wap_minor >= an)).sum()),
        "prior_plof_disagreements": int((previous_plof != exact_plof).sum()),
        "prior_protein_disagreements": int(
            (previous_protein != exact_protein).sum()
        ),
        "ambiguous_coding_candidates": int(excluded.sum()),
        "ambiguous_plof_removed": int(
            (exact_plof & ~no_gene & excluded).sum()
        ),
        "ambiguous_protein_removed": int(
            (exact_protein & ~no_gene & excluded).sum()
        ),
        "plof_eligible": int((exact_plof & ~no_gene & ~excluded).sum()),
        "protein_eligible": int(
            (exact_protein & ~no_gene & ~excluded).sum()
        ),
    }
    eligible = (exact_plof | exact_protein) & ~no_gene & ~excluded
    audit["eligible"] = int(eligible.sum())
    if not eligible.any():
        raise ValueError("No eligible polymorphic rare variants")

    flip = ((a1 == alt) & (2 * ac > an)) | (
        (a1 == ref) & (2 * ac < an)
    )
    bi_sel = bi[eligible]
    final = pd.DataFrame(
        {
            "chrom": bim["chrom"].to_numpy()[bi_sel],
            "position": bim["position"].to_numpy(dtype=np.int64)[bi_sel],
            "id": selected["ID"].to_numpy()[eligible],
            "gene": selected["Gene"].to_numpy()[eligible],
            "bed_index": bi_sel.astype(np.int64),
            "flip": flip[eligible].astype(bool),
            "plof": exact_plof[eligible].astype(bool),
            "protein": exact_protein[eligible].astype(bool),
        }
    )
    audit["total_genes"] = int(final["gene"].nunique())
    audit["n_variants_bed"] = int(len(bim))

    chrom_pairs = final[["gene", "chrom"]].drop_duplicates()
    if chrom_pairs["gene"].duplicated().any():
        raise ValueError("A gene occurs on more than one chromosome")
    if final["position"].min() < 1 or final["position"].max() > (2**32 - 1):
        raise ValueError("Gene anchor positions must fit 1-based uint32")

    return final, audit


def trait_complete_case_subsets(
    fam_ids: Sequence[str],
    phenotype_path: Path,
    pca_path: Path,
    expected_ns: Optional[Iterable[str]] = None,
) -> List[Dict[str, object]]:
    """Return distinct trait complete-case sample sets in fam order."""
    fam = np.asarray([str(value) for value in fam_ids], dtype=object)
    pheno = pd.read_csv(Path(phenotype_path), sep="\t", engine="c")
    pcs = pd.read_csv(Path(pca_path), sep="\t", engine="c")
    if "IID" not in pheno.columns:
        raise ValueError("Missing phenotype IID column")
    if "#IID" not in pcs.columns:
        raise ValueError("Missing PC #IID column")
    pc_names = [f"PC{i}" for i in range(1, 11)]
    if any(name not in pcs.columns for name in pc_names):
        raise ValueError("Missing PC columns")
    if pheno["IID"].duplicated().any() or pcs["#IID"].duplicated().any():
        raise ValueError("Duplicate phenotype or PC sample IDs")

    pi = pd.Index(pheno["IID"].astype(str)).get_indexer(fam)
    ci = pd.Index(pcs["#IID"].astype(str)).get_indexer(fam)
    if (ci < 0).any() or len(pcs) != len(fam):
        raise ValueError("PC IDs do not exactly match BED samples")
    x = pcs.iloc[ci][pc_names].to_numpy(dtype=np.float64)
    if not np.isfinite(x).all():
        raise ValueError("Nonfinite PC values")

    trait_columns = [name for name in pheno.columns if name != "IID"]
    if not trait_columns:
        raise ValueError("Phenotype table has no trait columns")
    groups: Dict[Tuple[int, ...], List[str]] = {}
    for trait in trait_columns:
        values = (
            pd.to_numeric(pheno[trait], errors="coerce")
            .to_numpy(dtype=np.float64)
        )
        y = np.full(len(fam), np.nan, dtype=np.float64)
        present = pi >= 0
        y[present] = values[pi[present]]
        complete = np.isfinite(y)
        if complete.sum() < 2:
            raise ValueError(f"Trait has too few complete cases: {trait}")
        key = tuple(np.flatnonzero(complete).tolist())
        groups.setdefault(key, []).append(trait)

    subsets: List[Dict[str, object]] = []
    labels: Dict[str, Tuple[int, ...]] = {}
    for key, traits in groups.items():
        label = str(len(key))
        if label in labels and labels[label] != key:
            raise ValueError(
                f"Two different trait sample sets share sample count {label}"
            )
        labels[label] = key
        subsets.append(
            {
                "label": label,
                "n_samples": int(len(key)),
                "sample_indices": np.asarray(key, dtype=np.int64),
                "traits": list(traits),
            }
        )
    subsets.sort(key=lambda item: (-int(item["n_samples"]), item["label"]))
    if expected_ns is not None:
        expected = {str(value) for value in expected_ns}
        got = {str(item["label"]) for item in subsets}
        if got != expected:
            raise ValueError(
                "Trait complete-case sample sets do not match expected N labels: "
                f"got {sorted(got)}, expected {sorted(expected)}"
            )
    return subsets


class BedReader:
    """Variant-major PLINK BED reader returning A1 dosage (missing = -1)."""

    def __init__(self, path: Path, n_samples: int, n_variants: int):
        self.path = Path(path)
        self.n_samples = int(n_samples)
        self.n_variants = int(n_variants)
        self.width = (self.n_samples + 3) // 4
        expected_size = 3 + self.n_variants * self.width
        if self.path.stat().st_size != expected_size:
            raise ValueError("BED size does not match BIM and FAM")
        with self.path.open("rb") as handle:
            if handle.read(3) != _BED_MAGIC:
                raise ValueError("Not a variant-major PLINK BED")
        self.data = np.memmap(
            self.path,
            dtype=np.uint8,
            mode="r",
            offset=3,
            shape=(self.n_variants, self.width),
        )

    def decode(
        self, rows: Sequence[int], flips: Optional[Sequence[bool]] = None
    ) -> np.ndarray:
        rows = np.asarray(rows, dtype=np.int64)
        if rows.size == 0:
            return np.empty((0, self.n_samples), dtype=np.int8)
        if rows.min() < 0 or rows.max() >= self.n_variants:
            raise ValueError("BED row index out of bounds")
        packed = np.asarray(self.data[rows], dtype=np.uint8)
        if packed.ndim != 2 or packed.shape[1] != self.width:
            raise ValueError("Invalid BED packed block")
        calls = np.empty((packed.shape[0], self.width * 4), dtype=np.uint8)
        for offset, shift in enumerate((0, 2, 4, 6)):
            calls[:, offset::4] = (packed >> shift) & 3
        calls = calls[:, : self.n_samples]
        dosage = _BED_DOSAGE[calls]
        if flips is not None:
            flips = np.asarray(flips, dtype=bool)
            if flips.shape[0] != dosage.shape[0]:
                raise ValueError("BED flip vector length mismatch")
            flipped = np.flatnonzero(flips)
            if flipped.size:
                block = dosage[flipped]
                dosage[flipped] = np.where(
                    block < 0, -1, 2 - block
                ).astype(np.int8)
        return dosage


def _standardize_burdens(
    burden: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray]:
    """Center and unit-scale rows; mark constant/nonfinite rows invalid."""
    values = np.asarray(burden, dtype=np.float64)
    if values.ndim != 2:
        raise ValueError("Burden matrix must be two-dimensional")
    n_genes, n_samples = values.shape
    valid = np.zeros(n_genes, dtype=bool)
    standardized = np.zeros((n_genes, n_samples), dtype=np.float64)
    if n_genes == 0:
        return standardized, valid
    finite_rows = np.isfinite(values).all(axis=1)
    row_max = np.max(np.abs(values), axis=1)
    span = np.ptp(values, axis=1)
    tolerance = 1e-12 * np.maximum(1.0, row_max)
    mean = np.mean(values, axis=1)
    centered = values - mean[:, None]
    sumsq = np.einsum("ij,ij->i", centered, centered)
    norm = np.sqrt(sumsq)
    valid = (
        finite_rows
        & np.isfinite(mean)
        & (span > tolerance)
        & np.isfinite(norm)
        & (norm > 0)
    )
    if valid.any():
        standardized[valid] = centered[valid] / norm[valid, None]
    return standardized, valid


def correlation_to_byte(
    correlation: np.ndarray, missing: np.ndarray
) -> np.ndarray:
    """Quantize Pearson r to ``round((r + 1) * 127)``; missing is 255."""
    correlation = np.asarray(correlation, dtype=np.float64)
    missing = np.asarray(missing, dtype=bool)
    out = np.full(correlation.shape, MISSING_BYTE, dtype=np.uint8)
    use = (~missing) & np.isfinite(correlation)
    if use.any():
        clipped = np.clip(correlation[use], -1.0, 1.0)
        out[use] = np.rint((clipped + 1.0) * 127.0).astype(np.uint8)
    return out


def _write_tsv_exclusive(
    path: Path, header: Sequence[str], rows: Iterable[Sequence[object]]
) -> None:
    with Path(path).open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(list(header))
        for row in rows:
            writer.writerow(list(row))


def write_selection_audit(
    path: Path, panel: str, audit: Mapping[str, object]
) -> None:
    header = ["panel", *SELECTION_AUDIT_FIELDS, "n_variants_bed"]
    row = [panel]
    row.extend(audit.get(field, "") for field in SELECTION_AUDIT_FIELDS)
    row.append(audit.get("n_variants_bed", ""))
    _write_tsv_exclusive(path, header, [row])


def write_sample_subset_audit(
    path: Path, subsets: Sequence[Mapping[str, object]]
) -> None:
    rows = []
    for subset in subsets:
        rows.append(
            [subset["n_samples"], ",".join(str(item) for item in subset["traits"])]
        )
    _write_tsv_exclusive(path, ["n_samples", "traits"], rows)


def write_chromosome_audit(
    path: Path,
    chrom: str,
    mask: str,
    subset: Mapping[str, object],
    gene_names: np.ndarray,
    positions: np.ndarray,
    n_input: np.ndarray,
    n_tested: np.ndarray,
    n_carriers: np.ndarray,
) -> None:
    header = [
        "chrom",
        "mask",
        "n_samples",
        "gene",
        "position",
        "n_variants_input",
        "n_variants_tested",
        "n_carriers",
    ]
    rows = []
    for index, gene in enumerate(gene_names):
        rows.append(
            [
                chrom,
                mask,
                subset["n_samples"],
                gene,
                int(positions[index]),
                int(n_input[index]),
                int(n_tested[index]),
                int(n_carriers[index]),
            ]
        )
    _write_tsv_exclusive(path, header, rows)


def write_correlation_matrix(
    bc_path: Path,
    genes_path: Path,
    gene_names: Sequence[object],
    positions: Sequence[int],
    burden: np.ndarray,
    window_bp: int = PAIR_WINDOW_BP,
) -> Dict[str, object]:
    """Write one upper-triangle correlation matrix and its gene companion."""
    genes = np.asarray(list(gene_names), dtype=object)
    pos = np.asarray(positions, dtype=np.int64)
    values = np.asarray(burden, dtype=np.float64)
    if values.ndim != 2 or values.shape[0] != genes.shape[0] or pos.shape[0] != genes.shape[0]:
        raise ValueError("Gene, position and burden dimensions differ")
    if pos.size and np.any(np.diff(pos) < 0):
        raise ValueError("Gene anchors must be ordered by position")
    if pos.size and (pos.min() < 1 or pos.max() > (2**32 - 1)):
        raise ValueError("Gene anchors must fit 1-based uint32")
    for gene in genes:
        text = str(gene)
        if "\t" in text or "\n" in text or "\r" in text:
            raise ValueError("Gene name contains a tab or newline")

    n_genes = int(genes.shape[0])
    standardized, valid = _standardize_burdens(values)
    if pos.size:
        ends = np.searchsorted(pos, pos + int(window_bp), side="right")
        counts = ends - np.arange(n_genes, dtype=np.int64) - 1
    else:
        counts = np.empty(0, dtype=np.int64)
    if np.any(counts < 0):
        raise ValueError("Invalid correlation pair counts")
    offsets = np.empty(n_genes + 1, dtype=np.float64)
    offsets[0] = 0.0
    if n_genes:
        offsets[1:] = np.cumsum(counts, dtype=np.float64)
    total_pairs = int(counts.sum())
    packed_values = np.empty(total_pairs, dtype=np.uint8)

    cursor = 0
    block = 256
    for start in range(0, n_genes, block):
        stop = min(n_genes, start + block)
        end_max = int(
            np.searchsorted(
                pos, pos[stop - 1] + int(window_bp), side="right"
            )
        )
        product = standardized[start:stop] @ standardized[start:end_max].T
        for index in range(start, stop):
            count = int(counts[index])
            if count == 0:
                continue
            first = index + 1
            last = first + count
            pair_r = product[index - start, first - start : last - start]
            missing = (~valid[index]) | (~valid[first:last])
            packed_values[cursor : cursor + count] = correlation_to_byte(
                pair_r, missing
            )
            cursor += count
    if cursor != total_pairs:
        raise ValueError("Internal correlation packing length mismatch")

    anchors = pos.astype("<u4")
    with Path(bc_path).open("xb") as handle:
        handle.write(np.asarray([n_genes], dtype="<u4").tobytes())
        handle.write(anchors.tobytes())
        handle.write(offsets.astype("<f8").tobytes())
        handle.write(packed_values.tobytes())

    with Path(genes_path).open("x", encoding="utf-8", newline="") as handle:
        handle.write("gene\tposition\n")
        for gene, position in zip(genes, pos):
            handle.write(f"{gene}\t{int(position)}\n")
    return {
        "n_genes": n_genes,
        "n_pairs": total_pairs,
        "n_invalid_genes": int((~valid).sum()),
    }


def read_bc_file(path: Path) -> Dict[str, object]:
    """Read a correlation matrix in the common binary layout."""
    with Path(path).open("rb") as handle:
        raw = handle.read(4)
        if len(raw) != 4:
            raise ValueError("Truncated bc header")
        n_genes = int(np.frombuffer(raw, dtype="<u4", count=1)[0])
        anchors = np.frombuffer(
            handle.read(4 * n_genes), dtype="<u4", count=n_genes
        ).copy()
        offsets = np.frombuffer(
            handle.read(8 * (n_genes + 1)), dtype="<f8", count=n_genes + 1
        ).copy()
        packed = handle.read()
    if anchors.shape[0] != n_genes or offsets.shape[0] != n_genes + 1:
        raise ValueError("Truncated bc arrays")
    if not np.all(np.isfinite(offsets)) or np.any(offsets < 0):
        raise ValueError("Invalid bc offsets")
    if offsets[0] != 0:
        raise ValueError("bc offsets must start at zero")
    if not np.all(offsets == np.floor(offsets)):
        raise ValueError("bc offsets must be integral byte offsets")
    if int(offsets[-1]) != packed.size:
        raise ValueError("bc value length does not match offsets")
    return {
        "n_genes": n_genes,
        "anchors": anchors,
        "offsets": offsets.astype(np.int64),
        "values": np.frombuffer(packed, dtype=np.uint8).copy(),
    }


def _expected_chromosomes(panel: str) -> Tuple[str, ...]:
    return tuple(f"chr{i}{panel}" for i in range(1, 8))


def _parse_labels(text: Optional[str]) -> Optional[List[str]]:
    if text is None:
        return None
    labels = [item.strip() for item in str(text).split(",") if item.strip()]
    return labels or None


def _preflight(paths: Sequence[Path]) -> None:
    existing = [str(path) for path in paths if Path(path).exists()]
    if existing:
        raise FileExistsError("Refusing to overwrite existing output: " + existing[0])


def _prepare_chromosome(
    df_chrom: pd.DataFrame,
    masks: Sequence[str],
) -> Dict[str, Dict[str, object]]:
    meta: Dict[str, Dict[str, object]] = {}
    n_variants = len(df_chrom)
    for mask in masks:
        flag = df_chrom[mask].to_numpy(dtype=bool)
        masked = df_chrom.loc[flag, ["gene", "position"]]
        if len(masked):
            gene_pos = (
                masked.groupby("gene", sort=False)["position"]
                .min()
                .reset_index()
            )
            gene_pos = gene_pos.sort_values(
                ["position", "gene"], kind="mergesort"
            ).reset_index(drop=True)
            genes = gene_pos["gene"].to_numpy(dtype=object)
            positions = gene_pos["position"].to_numpy(dtype=np.int64)
            if len(set(genes)) != len(genes):
                raise ValueError("Duplicate gene in matrix gene order")
            if positions.min() < 1 or positions.max() > (2**32 - 1):
                raise ValueError("Gene anchor positions must fit 1-based uint32")
        else:
            genes = np.empty(0, dtype=object)
            positions = np.empty(0, dtype=np.int64)
        n_genes = int(genes.shape[0])
        if n_variants:
            gene_index = pd.Index(genes)
            mapped = gene_index.get_indexer(df_chrom["gene"].to_numpy())
            gids = np.full(n_variants, -1, dtype=np.int64)
            if flag.any():
                if (mapped[flag] < 0).any():
                    raise ValueError("Mask variant gene absent from matrix order")
                gids[flag] = mapped[flag]
        else:
            gids = np.empty(0, dtype=np.int64)
        if flag.any():
            n_input = np.bincount(gids[flag], minlength=n_genes).astype(np.int64)
        else:
            n_input = np.zeros(n_genes, dtype=np.int64)
        meta[mask] = {
            "genes": genes,
            "positions": positions,
            "gids": gids,
            "flag": flag,
            "n_input": n_input,
        }
    return meta


def _process_chromosome(
    chrom: str,
    df_chrom: pd.DataFrame,
    bed_reader: BedReader,
    subsets: Sequence[Mapping[str, object]],
    masks: Sequence[str],
    out_dir: Path,
    audit_dir: Optional[Path],
) -> Dict[str, object]:
    n_variants = len(df_chrom)
    df_chrom = df_chrom.sort_values("bed_index", kind="mergesort").reset_index(
        drop=True
    )
    bed_indices = df_chrom["bed_index"].to_numpy(dtype=np.int64)
    flip_array = df_chrom["flip"].to_numpy(dtype=bool)
    meta = _prepare_chromosome(df_chrom, masks)

    burdens: Dict[Tuple[str, str], np.ndarray] = {}
    carriers: Dict[Tuple[str, str], np.ndarray] = {}
    tested: Dict[Tuple[str, str], np.ndarray] = {}
    for mask in masks:
        n_genes = int(meta[mask]["genes"].shape[0])
        for subset in subsets:
            key = (mask, str(subset["label"]))
            n_samples = int(subset["n_samples"])
            burdens[key] = np.zeros((n_genes, n_samples), dtype=np.float64)
            carriers[key] = np.zeros((n_genes, n_samples), dtype=bool)
            tested[key] = np.zeros(n_genes, dtype=np.int64)

    chunk_size = 8192
    for start in range(0, n_variants, chunk_size):
        stop = min(n_variants, start + chunk_size)
        rows = bed_indices[start:stop]
        z_block = bed_reader.decode(
            rows, flips=flip_array[start:stop]
        )
        for mask in masks:
            flag_chunk = meta[mask]["flag"][start:stop]
            if not flag_chunk.any():
                continue
            z_mask = z_block[flag_chunk]
            gids = meta[mask]["gids"][start:stop][flag_chunk]
            order = np.argsort(gids, kind="stable")
            z_mask = z_mask[order]
            gids = gids[order]
            for subset in subsets:
                label = str(subset["label"])
                key = (mask, label)
                sample_indices = subset["sample_indices"]
                z_subset = z_mask[:, sample_indices]
                c0 = np.count_nonzero(z_subset == 0, axis=1)
                c1 = np.count_nonzero(z_subset == 1, axis=1)
                c2 = np.count_nonzero(z_subset == 2, axis=1)
                present = (
                    (c0 > 0).astype(np.int8)
                    + (c1 > 0).astype(np.int8)
                    + (c2 > 0).astype(np.int8)
                )
                keep = present > 1
                if not keep.any():
                    continue
                n_obs = (c0 + c1 + c2)[keep]
                mean = (c1 + 2 * c2)[keep].astype(np.float64) / n_obs
                z_kept = z_subset[keep]
                g_kept = gids[keep]
                missing = z_kept < 0
                z_imputed = np.where(
                    missing, mean[:, None], z_kept
                ).astype(np.float64, copy=False)
                starts = np.flatnonzero(
                    np.r_[True, g_kept[1:] != g_kept[:-1]]
                )
                unique_groups = g_kept[starts]
                burdens[key][unique_groups] += np.add.reduceat(
                    z_imputed, starts, axis=0
                )
                positive = z_kept > 0
                carriers[key][unique_groups] |= np.logical_or.reduceat(
                    positive, starts, axis=0
                )
                tested[key] += np.bincount(g_kept, minlength=burdens[key].shape[0])

    summary = {"chrom": chrom, "variants": n_variants, "files": 0}
    for mask in masks:
        genes = meta[mask]["genes"]
        positions = meta[mask]["positions"]
        n_genes = int(genes.shape[0])
        n_input = meta[mask]["n_input"]
        for subset in subsets:
            label = str(subset["label"])
            key = (mask, label)
            n_carriers = carriers[key].sum(axis=1)
            write_correlation_matrix(
                out_dir / f"{chrom}.{mask}.{label}.bc",
                out_dir / f"{chrom}.{mask}.{label}.genes.tsv",
                genes,
                positions,
                burdens[key],
            )
            summary["files"] = int(summary["files"]) + 2
            if audit_dir is not None:
                write_chromosome_audit(
                    audit_dir / f"{chrom}.{mask}.{label}.audit.tsv",
                    chrom,
                    mask,
                    subset,
                    genes,
                    positions,
                    n_input,
                    tested[key],
                    n_carriers,
                )
                summary["files"] = int(summary["files"]) + 1
            del burdens[key]
            del carriers[key]
            del tested[key]
    return summary


def run_panel(
    panel: str,
    *,
    bed_path: Path,
    bim_path: Path,
    fam_path: Path,
    sets_path: Path,
    wap_counts_path: Path,
    wgs_counts_path: Path,
    phenotype_path: Path,
    pca_path: Path,
    exclude_path: Path,
    out_dir: Path,
    audit_dir: Optional[Path] = None,
    ns: Optional[Iterable[str]] = None,
    masks: Sequence[str] = ("plof", "protein"),
    chromosomes: Optional[Sequence[str]] = None,
    expected_ns: Optional[Iterable[str]] = None,
    exclude_sha: Optional[str] = None,
) -> Dict[str, object]:
    """Run selection and all requested chromosome/mask/N correlation files."""
    panel = str(panel)
    if panel not in PANELS:
        raise ValueError(f"Panel must be one of {PANELS}")
    masks = tuple(str(mask) for mask in masks)
    if not masks or any(mask not in MASK_SET_COLUMNS for mask in masks):
        raise ValueError("Masks must be plof and/or protein")

    selected, selection_audit = select_panel_variants(
        Path(bim_path),
        Path(sets_path),
        Path(wap_counts_path),
        Path(wgs_counts_path),
        Path(exclude_path),
        exclude_sha=exclude_sha,
    )
    fam_ids = read_fam_ids(Path(fam_path))
    all_subsets = trait_complete_case_subsets(
        fam_ids,
        Path(phenotype_path),
        Path(pca_path),
        expected_ns=expected_ns,
    )
    if ns is None:
        subsets = list(all_subsets)
    else:
        requested = [str(value) for value in ns]
        available = {str(item["label"]) for item in all_subsets}
        missing_labels = [label for label in requested if label not in available]
        if missing_labels:
            raise ValueError(
                "Requested N labels are not present: " + ",".join(missing_labels)
            )
        subsets = [
            item for item in all_subsets if str(item["label"]) in set(requested)
        ]
        if len(subsets) != len(set(requested)):
            raise ValueError("Duplicate requested N labels")
    if not subsets:
        raise ValueError("No sample subsets selected")

    expected_all = set(_expected_chromosomes(panel))
    observed_chroms = set(selected["chrom"].astype(str).unique())
    if not observed_chroms.issubset(expected_all):
        raise ValueError(
            f"Selected variants contain unexpected chromosomes: "
            f"{sorted(observed_chroms - expected_all)}"
        )
    if chromosomes is None:
        chroms = list(_expected_chromosomes(panel))
    else:
        chroms = [str(value) for value in chromosomes]
        if len(set(chroms)) != len(chroms):
            raise ValueError("Duplicate chromosome labels")
        if not set(chroms).issubset(expected_all):
            raise ValueError("Requested chromosome does not belong to panel")

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    audit_path = None
    if audit_dir is not None:
        audit_path = Path(audit_dir)
        audit_path.mkdir(parents=True, exist_ok=True)

    output_paths: List[Path] = []
    for chrom in chroms:
        for mask in masks:
            for subset in subsets:
                label = str(subset["label"])
                output_paths.append(out_dir / f"{chrom}.{mask}.{label}.bc")
                output_paths.append(
                    out_dir / f"{chrom}.{mask}.{label}.genes.tsv"
                )
    audit_paths: List[Path] = []
    if audit_path is not None:
        audit_paths.append(audit_path / f"{panel}.selection.audit.tsv")
        audit_paths.append(audit_path / f"{panel}.sample_subsets.tsv")
        for chrom in chroms:
            for mask in masks:
                for subset in subsets:
                    audit_paths.append(
                        audit_path
                        / f"{chrom}.{mask}.{subset['label']}.audit.tsv"
                    )
    _preflight(output_paths + audit_paths)

    if audit_path is not None:
        write_selection_audit(
            audit_path / f"{panel}.selection.audit.tsv",
            panel,
            selection_audit,
        )
        write_sample_subset_audit(
            audit_path / f"{panel}.sample_subsets.tsv", all_subsets
        )

    bed_reader = BedReader(
        Path(bed_path), len(fam_ids), int(selection_audit["n_variants_bed"])
    )
    summary = {
        "panel": panel,
        "selected_variants": int(len(selected)),
        "selection": dict(selection_audit),
        "ns": [str(item["label"]) for item in subsets],
        "masks": list(masks),
        "chromosomes": chroms,
        "chromosome_summaries": [],
    }
    for chrom in chroms:
        chrom_frame = selected.loc[selected["chrom"].astype(str) == chrom]
        result = _process_chromosome(
            chrom,
            chrom_frame.copy(),
            bed_reader,
            subsets,
            masks,
            out_dir,
            audit_path,
        )
        summary["chromosome_summaries"].append(result)
    return summary


def _add_run_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--panel", required=True, choices=PANELS)
    parser.add_argument("--bim", required=True, type=Path)
    parser.add_argument("--sets", required=True, type=Path)
    parser.add_argument("--wap-counts", required=True, type=Path)
    parser.add_argument("--wgs-counts", required=True, type=Path)
    parser.add_argument("--exclude", required=True, type=Path)
    parser.add_argument("--exclude-sha", default=None)


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="WAPAtlas gene-burden correlation matrices"
    )
    sub = parser.add_subparsers(dest="command", required=True)

    select_parser = sub.add_parser(
        "select", help="run and audit the 52run variant selection only"
    )
    _add_run_arguments(select_parser)
    select_parser.add_argument("--audit-tsv", required=True, type=Path)
    select_parser.add_argument("--variants-tsv", default=None, type=Path)

    run_parser = sub.add_parser(
        "run", help="select variants and write correlation matrices"
    )
    _add_run_arguments(run_parser)
    run_parser.add_argument("--bed", required=True, type=Path)
    run_parser.add_argument("--fam", required=True, type=Path)
    run_parser.add_argument("--phenotype", required=True, type=Path)
    run_parser.add_argument("--pca", required=True, type=Path)
    run_parser.add_argument("--out-dir", required=True, type=Path)
    run_parser.add_argument("--audit-dir", default=None, type=Path)
    run_parser.add_argument("--ns", default=None)
    run_parser.add_argument("--masks", default="plof,protein")
    run_parser.add_argument("--chromosomes", default=None)
    run_parser.add_argument("--expected-ns", default=None)
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)
    if args.command == "select":
        selected, audit = select_panel_variants(
            args.bim,
            args.sets,
            args.wap_counts,
            args.wgs_counts,
            args.exclude,
            exclude_sha=args.exclude_sha,
        )
        write_selection_audit(args.audit_tsv, args.panel, audit)
        if args.variants_tsv is not None:
            ordered = selected[
                [
                    "chrom",
                    "position",
                    "id",
                    "bed_index",
                    "gene",
                    "flip",
                    "plof",
                    "protein",
                ]
            ]
            ordered.to_csv(
                args.variants_tsv, sep="\t", index=False, mode="x"
            )
        print(
            f"[select {args.panel}] selected={audit['selected']} "
            f"eligible={audit['eligible']} genes={audit['total_genes']}",
            flush=True,
        )
        return 0
    if args.command == "run":
        masks = _parse_labels(args.masks)
        ns = _parse_labels(args.ns)
        chromosomes = _parse_labels(args.chromosomes)
        expected_ns = _parse_labels(args.expected_ns)
        if not masks:
            raise ValueError("At least one mask is required")
        summary = run_panel(
            args.panel,
            bed_path=args.bed,
            bim_path=args.bim,
            fam_path=args.fam,
            sets_path=args.sets,
            wap_counts_path=args.wap_counts,
            wgs_counts_path=args.wgs_counts,
            phenotype_path=args.phenotype,
            pca_path=args.pca,
            exclude_path=args.exclude,
            out_dir=args.out_dir,
            audit_dir=args.audit_dir,
            ns=ns,
            masks=masks,
            chromosomes=chromosomes,
            expected_ns=expected_ns,
            exclude_sha=args.exclude_sha,
        )
        print(
            f"[run {summary['panel']}] variants={summary['selected_variants']} "
            f"ns={','.join(summary['ns'])} masks={','.join(summary['masks'])} "
            f"chromosomes={len(summary['chromosomes'])}",
            flush=True,
        )
        return 0
    raise ValueError("Unknown command")


if __name__ == "__main__":
    sys.exit(main())
