"""Recode a PLINK .bim chromosome column to integer codes for ADMIXTURE.

ADMIXTURE accepts only integer chromosome codes and has no equivalent of
``--allow-extra-chr``. The recode is confined to the ADMIXTURE input copy; the
merged pfile keeps its ``chr1A`` names. The mapping is written beside the output
so a code can always be traced back to a chromosome.

Called from the pipeline as an inline script:
``recode_bim_chrom("<in.bim>", "<out.bim>", "<map.tsv>")``.
"""

from __future__ import annotations

from pathlib import Path


def recode_bim_chrom(in_bim: str | Path, out_bim: str | Path, map_tsv: str | Path) -> Path:
    """Write ``out_bim`` with numeric chromosome codes and a chrom->code map."""
    rows = [
        line.split("\t")
        for line in Path(in_bim).read_text(encoding="utf-8").splitlines()
        if line
    ]
    if not rows:
        raise ValueError(f"{in_bim}: empty .bim")

    chroms: list[str] = []
    for row in rows:
        if row[0] not in chroms:
            chroms.append(row[0])

    # File order is the linear vmap4 chromosome order (chr1A, chr1B, chr1D,
    # chr2A, ...), so codes follow the same order used elsewhere in the project.
    mapping = {chrom: index + 1 for index, chrom in enumerate(chroms)}

    with open(out_bim, "w", encoding="utf-8") as handle:
        for row in rows:
            row[0] = str(mapping[row[0]])
            handle.write("\t".join(row) + "\n")

    with open(map_tsv, "w", encoding="utf-8") as handle:
        handle.write("chrom\tcode\n")
        for chrom, code in mapping.items():
            handle.write(f"{chrom}\t{code}\n")

    print(f"recoded {len(rows)} variants across {len(mapping)} chromosomes")
    return Path(out_bim)
