"""Codon-degeneracy site lists for the population-structure trees.

Four-fold degenerate sites (4DTv) are the near-neutral marker set used by
Cheng et al. 2024 for both their neighbour-joining and maximum-likelihood
trees. This module scores the VEP ``Codons`` column against the standard
genetic code and joins the surviving variants to vmap4 reference coordinates,
so the result can be applied with ``plink2 --extract`` to the merged
whole-genome pfile.

The reference-coordinate join goes through
:func:`genetics.genomics.variant.ld_along_chr.load_pvar_ref_variants`, which
already normalises arm-numbered and whole-chromosome pvar codings. A site list
written here carries ``chr1A:523587`` style ids, the same form the merged
pfile uses after its ``--set-all-var-ids '@:#'`` pass.
"""

from __future__ import annotations

from pathlib import Path
from typing import Callable, Iterable, Sequence

import pandas as pd

from genetics.genomics.variant.ld_along_chr import load_pvar_ref_variants

# Standard genetic code. ``*`` marks a stop codon.
GENETIC_CODE: dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

# Number of synonymous alternatives at one codon position -> fold label.
FOLD_BY_SYNONYMOUS: dict[int, str] = {0: "0fold", 1: "2fold", 2: "3fold", 3: "4fold"}

# Degeneracy classes that site lists can be built for.
FOLD_LABELS: tuple[str, ...] = ("0fold", "2fold", "3fold", "4fold")

MASK_FOLD_COLUMN = "fold"


def fold_of(codon: str, position: int) -> str | None:
    """Degeneracy class of ``codon[position]``, or None if it cannot be scored.

    ``position`` is 0-based. A stop codon and a codon containing anything
    other than A/C/G/T return None, because the synonymous count is undefined
    there.
    """

    codon = codon.upper()
    if len(codon) != 3 or position not in (0, 1, 2):
        return None
    if any(base not in "ACGT" for base in codon):
        return None
    amino = GENETIC_CODE.get(codon)
    if amino is None or amino == "*":
        return None
    synonymous = 0
    for base in "ACGT":
        if base == codon[position]:
            continue
        mutated = codon[:position] + base + codon[position + 1:]
        if GENETIC_CODE.get(mutated) == amino:
            synonymous += 1
    return FOLD_BY_SYNONYMOUS[synonymous]


def codons_fold(codons: str) -> str | None:
    """Degeneracy class from a VEP ``Codons`` field such as ``CtG/CtA``.

    VEP upper-cases exactly the edited base. Rows without a single upper-case
    base (indels, multi-base substitutions, UTR rows carrying ``-``) return
    None.
    """

    if not codons or codons == "-":
        return None
    parts = codons.split("/")
    if len(parts) != 2:
        return None
    reference = parts[0]
    if len(reference) != 3:
        return None
    edited = [index for index, base in enumerate(reference) if base.isupper()]
    if len(edited) != 1:
        return None
    return fold_of(reference, edited[0])


def read_mask_folds(mask_path: str | Path) -> pd.DataFrame:
    """Read a VEP coding mask and attach the degeneracy class per variant.

    Returns ``Uploaded_variation`` and ``fold``; rows that cannot be scored
    keep a NA fold rather than being dropped here, so callers can count them.
    """

    table = pd.read_csv(mask_path, sep="\t", dtype=str, keep_default_na=False)
    if "Uploaded_variation" not in table.columns or "Codons" not in table.columns:
        raise ValueError(f"{mask_path} lacks Uploaded_variation/Codons columns")
    folds = [codons_fold(value) for value in table["Codons"]]
    out = pd.DataFrame(
        {
            "Uploaded_variation": table["Uploaded_variation"].astype(str),
            MASK_FOLD_COLUMN: pd.Series(folds, dtype="object"),
        }
    )
    return out.drop_duplicates(subset=["Uploaded_variation"]).reset_index(drop=True)


def read_pvar_maf(pvar_path: str | Path) -> pd.DataFrame:
    """Variant id and minor-allele frequency from a PLINK2 pvar ``INFO`` field.

    Variants without a parseable ``MAF=`` entry are omitted; the merged WAP
    pfiles always carry one.
    """

    ids: list[str] = []
    maf: list[float] = []
    with open(pvar_path, encoding="utf-8") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6:
                continue
            value = None
            for field in parts[5].split(";"):
                if field.startswith("MAF="):
                    try:
                        value = float(field[4:])
                    except ValueError:
                        value = None
                    break
            if value is None:
                continue
            ids.append(parts[2])
            maf.append(value)
    return pd.DataFrame({"ID": ids, "maf": maf})


def _subgenome_token(path: str | Path) -> str:
    """``A_test.plink2.pvar`` -> ``A``; ``A.coding_mask.tsv`` -> ``A``."""

    name = Path(path).name
    return name.split(".")[0].split("_")[0]


def build_degeneracy_sitelist(
    pvar_paths: Sequence[str | Path],
    mask_paths: Sequence[str | Path],
    *,
    fold: str = "4fold",
    maf_min: float = 0.0,
    maf_max: float | None = None,
    universe_ids: Iterable[str] | None = None,
    log: Callable[[str], None] | None = None,
) -> pd.DataFrame:
    """Join VEP degeneracy, pvar MAF and reference coordinates per subgenome.

    ``pvar_paths`` and ``mask_paths`` are paired by their leading subgenome
    token (A/B/D), not by position, so a caller cannot silently pair A's mask
    with B's variants. ``universe_ids`` restricts the result to variants the
    target pfile actually carries; that keeps ``plink2 --extract`` from
    warning about ids it has never seen.

    ``maf_min`` defaults to 0: the merged WAP pfiles already carry the panel
    MAC/MAF filter, and an extra floor on a 4DTv list would bias the near-neutral
    set toward common variants, which is the opposite of its purpose.

    Returns one row per retained variant: ``site`` (``chr1A:523587``), ``fold``,
    ``maf`` and ``subgenome``.
    """

    if fold not in FOLD_LABELS:
        raise ValueError(f"fold must be one of {FOLD_LABELS}, got {fold!r}")

    masks = {_subgenome_token(path): path for path in mask_paths}
    pvars = {_subgenome_token(path): path for path in pvar_paths}
    if set(masks) != set(pvars):
        raise ValueError(
            "subgenome mismatch between pvars "
            f"{sorted(pvars)} and masks {sorted(masks)}"
        )

    keep_ids = None if universe_ids is None else set(universe_ids)
    rows: list[pd.DataFrame] = []
    for subgenome in sorted(pvars):
        variants = load_pvar_ref_variants(str(pvars[subgenome]))
        variants = variants[["ID", "ref_chrom", "ref_pos"]]
        folds = read_mask_folds(masks[subgenome])
        maf = read_pvar_maf(pvars[subgenome])
        merged = (
            variants.merge(maf, on="ID", how="inner")
            .merge(folds, left_on="ID", right_on="Uploaded_variation", how="inner")
        )
        merged = merged[merged[MASK_FOLD_COLUMN] == fold]
        merged = merged[merged["maf"] >= float(maf_min)]
        if maf_max is not None:
            merged = merged[merged["maf"] <= float(maf_max)]
        merged = merged.assign(site=merged["ref_chrom"].map(lambda c: f"chr{c}") + ":" + merged["ref_pos"].astype(str))
        if keep_ids is not None:
            merged = merged[merged["site"].isin(keep_ids)]
        merged = merged.assign(subgenome=subgenome)
        rows.append(merged[["site", "fold", "maf", "subgenome"]])
        if log is not None:
            log(
                f"{subgenome}: {len(variants)} variants, "
                f"{int((folds[MASK_FOLD_COLUMN] == fold).sum())} {fold} rows, "
                f"{len(merged)} kept after MAF >= {maf_min}"
            )

    if not rows:
        return pd.DataFrame(columns=["site", "fold", "maf", "subgenome"])
    table = pd.concat(rows, ignore_index=True)
    return table.drop_duplicates(subset=["site"]).reset_index(drop=True)


def write_degeneracy_sitelist(
    pvar_paths: Sequence[str | Path],
    mask_paths: Sequence[str | Path],
    out_path: str | Path,
    *,
    fold: str = "4fold",
    maf_min: float = 0.0,
    maf_max: float | None = None,
    universe_ids: Iterable[str] | None = None,
    log: Callable[[str], None] | None = None,
) -> dict[str, int]:
    """Write the site list plus a sibling TSV of site, fold, maf, subgenome.

    Returns counts keyed by ``n_sites`` and the per-subgenome totals, which the
    Nextflow process echoes into its log.
    """

    table = build_degeneracy_sitelist(
        pvar_paths,
        mask_paths,
        fold=fold,
        maf_min=maf_min,
        maf_max=maf_max,
        universe_ids=universe_ids,
        log=log,
    )
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(table["site"]) + "\n", encoding="utf-8")
    table.to_csv(out_path.with_suffix(".info.tsv"), sep="\t", index=False)
    counts = {"n_sites": int(len(table))}
    for subgenome, group in table.groupby("subgenome"):
        counts[f"n_{subgenome}"] = int(len(group))
    return counts
