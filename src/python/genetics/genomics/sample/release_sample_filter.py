"""Sample filter of the merged-germplasm release panel (scan3 columns).

Every scan3 column is a merged germplasm whose source taxa are listed in the
sub-genome ``taxaMergeMap``. A column is classified through its sources, never
through the merged name: ``ABD_0451_1063_1180_P0361`` is one VMap3 hexaploid
merged with a WAP duplicate.

Filters, in reporting order (the first failing step is the drop reason):

1. ``excluded_sample``  a source taxon is on the explicit exclusion list
                        (e.g. the ``CS_mp_2018_8X`` mate-pair library).
2. ``low_depth``        merged coverage below ``min_depth`` (default 1x; the
                        ``Coverage-Of-All-Bams`` column of the merged map).
3. ``cohort``           only hexaploids, VMap3 tetraploids and Strangulata
                        (``D_`` sources whose dd_lineage starts with ``L2``)
                        stay; A. urartu, Ae. speltoides and the other
                        Ae. tauschii lineages are dropped.

Library module: paths come from the Nextflow caller.
"""

from __future__ import annotations

import logging
from pathlib import Path

import pandas as pd

from genetics.genomics.sample.scan3_subset import load_dd_lineage, read_merge_map
from infra.utils.errors import fail
from infra.utils.io import save_df_to_tsv

LOG = logging.getLogger(__name__)

SUB_GENOMES = ("A", "B", "D", "ALL")
#: Sub-genome label of the published keep lists; ``ALL`` serves chr000/043/044.
SUB_GENOME_LABEL = {"A": "A", "B": "B", "D": "D", "ALL": "Others"}
MERGE_MAP_TEMPLATE = "final.{sub_genome}.taxaMergeMap.txt"
BAM_MAP_TEMPLATE = "final.{sub_genome}.taxaBamMap.txt"

#: Ordered source-taxon prefix table: ``(prefix, cohort, ploidy_class)``.
#: Longer prefixes come first (``ABD_`` before ``AB_`` before ``A_``).
PREFIX_RULES = (
    ("ABD_", "VMap3", "hexaploid"),
    ("AB_", "VMap3", "tetraploid"),
    ("A_", "VMap3", "urartu"),
    ("D_", "VMap3", "tauschii"),
    ("S_", "VMap3", "speltoides"),
    ("CS_", "VMap3", "hexaploid"),
    ("IDE", "VMap3", "hexaploid"),
    ("DE", "VMap3", "tetraploid"),
    ("Du", "VMap3", "tetraploid"),
    ("WE", "VMap3", "tetraploid"),
    ("wj_", "VMap3", "hexaploid"),
    ("CRR", "Watkins", "hexaploid"),
    ("SAMEA", "IPK", "hexaploid"),
    ("JZ", "HZAU", "hexaploid"),
    ("P", "WAP", "hexaploid"),
)
STRANGULATA_LINEAGE_PREFIX = "L2"
KEEP_CLASSES = ("hexaploid", "tetraploid", "strangulata")
DEFAULT_EXCLUDE = ("CS_mp_2018_8X",)
DEFAULT_MIN_DEPTH = 1.0
DROP_STEPS = ("excluded_sample", "low_depth", "cohort")


def classify_source(name: str, lineage: dict[str, str]) -> tuple[str, str]:
    """Return ``(cohort, ploidy_class)`` of one source taxon.

    ``D_`` sources become ``strangulata`` when their dd_lineage starts with
    ``L2`` (L2, L2E, L2W) and ``tauschii_other`` otherwise (L1*, L3, missing).
    """
    for prefix, cohort, ploidy in PREFIX_RULES:
        if name.startswith(prefix):
            if ploidy == "tauschii":
                label = lineage.get(name, "")
                ploidy = "strangulata" if label.startswith(STRANGULATA_LINEAGE_PREFIX) else "tauschii_other"
            return cohort, ploidy
    fail(f"source taxon {name!r} matches no cohort prefix")


def read_merged_coverage(path) -> dict[str, float]:
    """Merged coverage per taxon from a ``taxaBamMap`` (ragged BAM columns)."""
    coverage: dict[str, float] = {}
    with open(path, encoding="utf-8") as handle:
        next(handle, None)
        for line in handle:
            fields = line.rstrip("\n").split("\t", 2)
            if len(fields) < 2 or not fields[0]:
                continue
            coverage[fields[0]] = float(fields[1])
    LOG.info("Read coverage of %d merged taxa from %s", len(coverage), path)
    return coverage


def build_sample_filter_table(
    merge_map: pd.DataFrame,
    coverage: dict[str, float],
    lineage: dict[str, str],
    *,
    min_depth: float = DEFAULT_MIN_DEPTH,
    exclude=DEFAULT_EXCLUDE,
) -> pd.DataFrame:
    """One row per merged germplasm with its class, depth and drop reason."""
    excluded = set(exclude)
    rows: list[dict] = []
    for merged, sources in zip(merge_map["merged_taxon"], merge_map["sources"]):
        labels = [classify_source(source, lineage) for source in sources]
        ploidies = {ploidy for _cohort, ploidy in labels}
        if len(ploidies) != 1:
            fail(f"merged column {merged} mixes ploidy classes {sorted(ploidies)}")
        if merged not in coverage:
            fail(f"merged column {merged} has no coverage in the taxaBamMap")
        ploidy = ploidies.pop()
        depth = coverage[merged]
        if excluded & set(sources):
            reason = "excluded_sample"
        elif depth < float(min_depth):
            reason = "low_depth"
        elif ploidy not in KEEP_CLASSES:
            reason = "cohort"
        else:
            reason = ""
        rows.append(
            {
                "merged_taxon": merged,
                "cohorts": "|".join(sorted({cohort for cohort, _ploidy in labels})),
                "ploidy_class": ploidy,
                "depth": depth,
                "n_sources": len(sources),
                "keep": reason == "",
                "drop_reason": reason,
            }
        )
    return pd.DataFrame(rows)


def build_sample_filter_tables(
    merge_map_dir,
    taxonomy_path,
    *,
    sub_genomes=SUB_GENOMES,
    min_depth: float = DEFAULT_MIN_DEPTH,
    exclude=DEFAULT_EXCLUDE,
) -> dict[str, pd.DataFrame]:
    """Sample filter table per sub-genome label (A, B, D, Others)."""
    lineage = load_dd_lineage(taxonomy_path)
    tables: dict[str, pd.DataFrame] = {}
    for sub_genome in sub_genomes:
        root = Path(merge_map_dir)
        merge_map = read_merge_map(root / MERGE_MAP_TEMPLATE.format(sub_genome=sub_genome))
        coverage = read_merged_coverage(root / BAM_MAP_TEMPLATE.format(sub_genome=sub_genome))
        table = build_sample_filter_table(
            merge_map, coverage, lineage, min_depth=min_depth, exclude=exclude
        )
        label = SUB_GENOME_LABEL[sub_genome]
        table.insert(0, "sub_genome", label)
        tables[label] = table
        LOG.info("%s: keep %d of %d merged taxa", label, int(table["keep"].sum()), len(table))
    return tables


def summarize_sample_filter(tables: dict[str, pd.DataFrame]) -> pd.DataFrame:
    """Remaining sample count after each step, per sub-genome."""
    rows = []
    for label, table in tables.items():
        remaining = len(table)
        rows.append({"sub_genome": label, "step": "input", "n_removed": 0, "n_remaining": remaining})
        for step in DROP_STEPS:
            removed = int((table["drop_reason"] == step).sum())
            remaining -= removed
            rows.append({"sub_genome": label, "step": step, "n_removed": removed, "n_remaining": remaining})
    return pd.DataFrame(rows)


def summarize_kept_composition(tables: dict[str, pd.DataFrame]) -> pd.DataFrame:
    """Kept samples per sub-genome, cohort signature and ploidy class."""
    kept = pd.concat(tables.values(), ignore_index=True)
    kept = kept[kept["keep"]]
    return (
        kept.groupby(["sub_genome", "ploidy_class", "cohorts"], sort=True)
        .size()
        .rename("n_samples")
        .reset_index()
    )


def ploidy_class_ids(
    table: pd.DataFrame,
    ploidy_class: str,
    panel_ids: set[str] | None = None,
) -> list[str]:
    """Merged taxa of one ploidy class that are present in the panel.

    Order follows the sample-filter table. ``panel_ids`` drops taxa that are
    not columns of the pfile being analysed.
    """
    missing = {"ploidy_class", "merged_taxon"} - set(table.columns)
    if missing:
        raise ValueError(f"sample filter table missing {sorted(missing)}")
    chosen = table.loc[table["ploidy_class"].astype(str) == str(ploidy_class), "merged_taxon"].astype(str)
    if panel_ids is not None:
        chosen = chosen[chosen.isin(panel_ids)]
    ids = chosen.drop_duplicates().tolist()
    if not ids:
        raise ValueError(f"no panel samples with ploidy_class {ploidy_class!r}")
    return ids


def write_sample_filter_outputs(tables: dict[str, pd.DataFrame], output_dir) -> None:
    """Write ``<sg>.keep`` (PLINK2 ``--keep``), the per-sample table and summaries."""
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    for label, table in tables.items():
        keep_path = output / f"{label}.keep"
        names = table.loc[table["keep"], "merged_taxon"].astype(str)
        keep_path.write_text("#IID\n" + "".join(f"{name}\n" for name in names), encoding="utf-8")
        save_df_to_tsv(table, str(output / f"{label}.sample_filter.tsv"))
        LOG.info("Wrote %s (%d samples)", keep_path, len(names))
    save_df_to_tsv(summarize_sample_filter(tables), str(output / "all.sample_filter.steps.tsv"))
    save_df_to_tsv(summarize_kept_composition(tables), str(output / "all.sample_filter.kept_composition.tsv"))
