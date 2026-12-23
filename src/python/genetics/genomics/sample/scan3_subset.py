"""Cohort subset of the FastCall3 scan3 VCFs.

scan3 writes one VCF column per merged germplasm, and merged names are built
from their source taxa without a cohort prefix: ``ABD_0451_1063_1180_P0361`` is
a VMap3 accession (ABD_0451/1063/1180) merged with its WAP duplicate P0361.
A cohort subset therefore cannot be selected by sample-name prefix. This module
maps every source taxon of a ``taxaMergeMap`` to its cohort label (the
``sample_group`` table) and keeps a merged germplasm when any of its sources
belongs to a requested cohort.

The output is the two-column sample list consumed by ``bcftools view -S``::

    ABD_0001                    ABD_0001
    ABD_0451_1063_1180_P0361    ABD_0451_1063_1180_merged

The second column is the reported name in the subset VCF. A column that merges
a kept cohort with a cohort listed in ``rename_groups`` drops the dropped
cohort's identifiers so the delivered VCF carries one accession identifier per
column. The rename happens in the VCF header only, so it costs no extra pass.

Every sub-genome has its own merge map (A/B/D/ALL) and therefore its own list;
chromosomes use the list of their sub-genome. The same merged germplasm always
receives the same reported name across sub-genomes.

Figure-free module: it writes the summary/rename tables through
:mod:`infra.utils.io` and the headerless keep lists straight to TSV, since
``bcftools view -S`` rejects a header line.
"""

from __future__ import annotations

import logging
from pathlib import Path

import pandas as pd

from infra.utils import io as infra_io

LOG = logging.getLogger(__name__)

SUB_GENOMES = ("A", "B", "D", "ALL")
DEFAULT_KEEP_GROUPS = ("ABD", "AB", "D", "HZNU", "Watkins")
DEFAULT_RENAME_GROUPS = ("WAP",)
#: Release subset: VMap3 columns whose members start with these prefixes, plus
#: every HZAU and Watkins column. A merged column that also carries another
#: prefix stays. ``D_`` members must be an L2-family dd_lineage.
RELEASE_RULE = "vmap3_hzau_watkins"
#: Second pass: an explicit merged-taxon list, applied to keep lists whose
#: second column is already the sample name in the input VCF.
LIST_RULE = "sample_list"
VMAP3_KEEP_PREFIXES = frozenset({"ABD_", "AB_", "D_"})
L2_LINEAGES = frozenset({"L2", "L2E", "L2W"})
_ORDERED_PREFIXES = ("ABD_", "AB_", "D_", "A_", "S_", "wj_", "CS_")
_CURATION_COLUMNS = (
    (
        "curation_germplasm_combine_name_groups.tsv",
        {"wap_pq_combine_names": "WAP", "vmap3_combine_names": "VMap3"},
    ),
    (
        "curation_germplasm_combine_name_groups_ipk_hzau_watkins.tsv",
        {
            "ipk_combine_names": "IPK",
            "hzau_combine_names": "HZAU",
            "watkins_combine_names": "Watkins",
        },
    ),
)
#: Prefix of the identifiers of each cohort that can be renamed away. Merged
#: names append later sources as ``_``-joined tokens, so the identifiers of the
#: dropped cohort always start a trailing token run.
RENAME_ID_PREFIXES = {"WAP": ("P",)}
RENAME_SUFFIX = "_merged"
MERGE_MAP_TEMPLATE = "final.{sub_genome}.taxaMergeMap.txt"
KEEP_COLUMNS = ("merged_taxon", "reported_name")


def load_sample_groups(path) -> dict[str, str]:
    """Load the ``sample_group`` table (two columns, no header)."""
    frame = infra_io.load_df_from_space_sep_no_header(
        str(path), ["sample", "cohort"]
    )
    groups = dict(zip(frame["sample"].astype(str), frame["cohort"].astype(str)))
    LOG.info("Loaded %d sample cohorts from %s", len(groups), path)
    return groups


def read_merge_map(path) -> pd.DataFrame:
    """Read a ``taxaMergeMap``: ``merged \t coverage \t src1 \t src2 ...``.

    The source columns are ragged, so the file is parsed line by line instead of
    through pandas (a fixed-width read would have to pad every row).
    """
    rows: list[dict] = []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            rows.append(
                {
                    "merged_taxon": fields[0],
                    "sources": [field for field in fields[2:] if field],
                }
            )
    frame = pd.DataFrame(rows)
    LOG.info("Read %d merged taxa from %s", len(frame), path)
    return frame


def classify_merged_taxa(merge_map: pd.DataFrame, sample_groups: dict[str, str]):
    """Attach the cohort label set of every merged germplasm."""
    frame = merge_map.copy()
    frame["cohorts"] = [
        "|".join(sorted({sample_groups.get(source, "NA") for source in sources}))
        for sources in frame["sources"]
    ]
    frame["n_sources"] = frame["sources"].map(len)
    return frame


def truncate_merged_name(name: str, prefixes: tuple[str, ...]) -> str:
    """Drop the trailing identifiers of the renamed cohort from a merged name.

    ``ABD_0052_P2045A`` -> ``ABD_0052``; ``ABD_0747_P_1617_1717`` ->
    ``ABD_0747``; ``ABD_KT_UA_CS_1JY_1K1_P11RA`` -> ``ABD_KT_UA_CS_1JY_1K1``.
    Numeric continuation tokens of the leading accession (``ABD_0085_0219``)
    are kept because they do not start with a renamed-cohort prefix.
    """
    tokens = name.split("_")
    cut = len(tokens)
    for index, token in enumerate(tokens):
        if token.startswith(prefixes):
            cut = index
            break
    if cut == 0:
        raise ValueError(f"merged name {name!r} starts with a dropped identifier")
    return "_".join(tokens[:cut])


def build_keep_table(
    merge_map: pd.DataFrame,
    sample_groups: dict[str, str],
    keep_groups=DEFAULT_KEEP_GROUPS,
    rename_groups=DEFAULT_RENAME_GROUPS,
) -> pd.DataFrame:
    """Select merged germplasms of the requested cohorts and name the columns."""
    frame = classify_merged_taxa(merge_map, sample_groups)
    keep_set = set(keep_groups)
    rename_set = set(rename_groups)
    unknown = rename_set - set(RENAME_ID_PREFIXES)
    if unknown:
        raise ValueError(f"no identifier prefix known for cohorts: {sorted(unknown)}")
    prefixes = tuple(
        prefix for group in rename_groups for prefix in RENAME_ID_PREFIXES[group]
    )

    kept = frame[
        frame["cohorts"].map(lambda value: bool(set(value.split("|")) & keep_set))
    ].copy()
    if kept.empty:
        raise ValueError("no merged germplasm belongs to the requested cohorts")

    reported_names: list[str] = []
    renamed: list[bool] = []
    for merged, cohorts in zip(kept["merged_taxon"], kept["cohorts"]):
        if set(cohorts.split("|")) & rename_set:
            reported_names.append(truncate_merged_name(merged, prefixes) + RENAME_SUFFIX)
            renamed.append(True)
        else:
            reported_names.append(merged)
            renamed.append(False)
    kept["reported_name"] = reported_names
    kept["renamed"] = renamed
    LOG.info(
        "Kept %d of %d merged taxa (%d renamed)",
        len(kept),
        len(frame),
        int(sum(renamed)),
    )
    return kept[["merged_taxon", "reported_name", "renamed", "cohorts", "n_sources"]]


def validate_keep_table(table: pd.DataFrame, all_merged: set[str]) -> None:
    """Reject duplicated reported names and collisions with untouched columns."""
    duplicated = table["reported_name"][table["reported_name"].duplicated()]
    if not duplicated.empty:
        raise ValueError(f"duplicated reported names: {sorted(set(duplicated))[:5]}")
    untouched = all_merged - set(table["merged_taxon"])
    collisions = set(table["reported_name"]) & untouched
    if collisions:
        raise ValueError(f"reported names collide with kept columns: {sorted(collisions)[:5]}")


def build_keep_tables(
    merge_map_dir,
    sample_groups: dict[str, str],
    sub_genomes=SUB_GENOMES,
    keep_groups=DEFAULT_KEEP_GROUPS,
    rename_groups=DEFAULT_RENAME_GROUPS,
) -> dict[str, pd.DataFrame]:
    """Build the keep table of every sub-genome and cross-check the renames."""
    tables: dict[str, pd.DataFrame] = {}
    reported_by_merged: dict[str, str] = {}
    for sub_genome in sub_genomes:
        path = Path(merge_map_dir) / MERGE_MAP_TEMPLATE.format(sub_genome=sub_genome)
        frame = read_merge_map(path)
        table = build_keep_table(frame, sample_groups, keep_groups, rename_groups)
        validate_keep_table(table, set(frame["merged_taxon"]))

        for merged, reported in zip(table["merged_taxon"], table["reported_name"]):
            previous = reported_by_merged.setdefault(merged, reported)
            if previous != reported:
                raise ValueError(
                    f"{merged} is renamed differently across sub-genomes: "
                    f"{previous} vs {reported}"
                )
        tables[sub_genome] = table
        LOG.info("%s: kept %d of %d", sub_genome, len(table), len(frame))
    return tables


def summarize_keep(tables: dict[str, pd.DataFrame]) -> pd.DataFrame:
    """One row per sub-genome and cohort signature."""
    rows = []
    for sub_genome, table in tables.items():
        for cohorts, group in table.groupby("cohorts", sort=True):
            rows.append(
                {
                    "sub_genome": sub_genome,
                    "cohorts": cohorts,
                    "n_taxa": len(group),
                    "n_renamed": int(group["renamed"].sum()),
                }
            )
    return pd.DataFrame(rows)


def rename_table(tables: dict[str, pd.DataFrame]) -> pd.DataFrame:
    """One row per renamed germplasm (merged or reported name collide)."""
    unique = pd.concat(tables.values(), ignore_index=True)
    unique = unique[unique["renamed"]].drop_duplicates("merged_taxon")
    return unique[["merged_taxon", "reported_name"]].sort_values("merged_taxon")


def sample_prefix(name: str) -> str:
    """Identifier family of one source taxon (``ABD_`` before ``AB_`` and ``D_``)."""
    for prefix in _ORDERED_PREFIXES:
        if name.startswith(prefix):
            return prefix
    index = 0
    while index < len(name) and name[index].isalpha():
        index += 1
    return name[:index]


def load_curation_sources(resource_dir) -> dict[str, set[str]]:
    """Map each curated combine name to the cohorts that list it."""
    root = Path(resource_dir)
    sources: dict[str, set[str]] = {}
    for filename, columns in _CURATION_COLUMNS:
        path = root / filename
        table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        for column, cohort in columns.items():
            for field in table[column]:
                for name in str(field).split("|"):
                    token = name.strip()
                    if token:
                        sources.setdefault(token, set()).add(cohort)
    LOG.info("Loaded curated names from %s (%d)", root, len(sources))
    return sources


def load_dd_lineage(path) -> dict[str, str]:
    """Read ``d_token -> dd_lineage`` from the D taxonomy table."""
    table = pd.read_csv(
        path, sep="\t", dtype=str, keep_default_na=False, usecols=["d_token", "dd_lineage"]
    )
    lineage = dict(zip(table["d_token"], table["dd_lineage"]))
    LOG.info("Loaded %d dd_lineage labels from %s", len(lineage), path)
    return lineage


def source_cohorts(name: str, curation: dict[str, set[str]]) -> set[str]:
    """Cohorts of one source, accepting the trailing-``A`` genotype form."""
    found = set(curation.get(name, ()))
    if name.endswith("A"):
        found |= set(curation.get(name[:-1], ()))
    found |= set(curation.get(f"{name}A", ()))
    return found


def release_signature(
    members: list[str],
    curation: dict[str, set[str]],
    lineage: dict[str, str],
) -> set[str] | None:
    """Cohorts that keep this merged column, or ``None`` when it is excluded.

    VMap3 stays when one member starts with ``ABD_``, ``AB_``, or ``D_``. A
    ``D_`` VMap3 member labeled outside the L2 family (L2, L2E, L2W) removes
    the whole column. HZAU and Watkins columns stay. WAP is recorded when a
    kept column absorbed a WAP duplicate, so the reported name can drop it.
    """
    tagged = [(member, source_cohorts(member, curation)) for member in members]
    present: set[str] = set()
    for _member, cohorts in tagged:
        present |= cohorts
    vmap3_members = [member for member, cohorts in tagged if "VMap3" in cohorts]
    if any(
        sample_prefix(member) == "D_"
        and "VMap3" in cohorts
        and lineage.get(member, "") not in L2_LINEAGES
        for member, cohorts in tagged
    ):
        return None
    kept: set[str] = set()
    if vmap3_members and (
        {sample_prefix(member) for member in vmap3_members} & VMAP3_KEEP_PREFIXES
    ):
        kept.add("VMap3")
    if "HZAU" in present:
        kept.add("HZAU")
    if "Watkins" in present:
        kept.add("Watkins")
    if not kept:
        return None
    if "WAP" in present:
        kept.add("WAP")
    return kept


def build_release_keep_table(
    merge_map: pd.DataFrame,
    curation: dict[str, set[str]],
    lineage: dict[str, str],
) -> pd.DataFrame:
    """Select the VMap3 / HZAU / Watkins release columns of one merge map."""
    rows: list[dict] = []
    for merged, members in zip(merge_map["merged_taxon"], merge_map["sources"]):
        signature = release_signature(list(members), curation, lineage)
        if signature is None:
            continue
        renamed = "WAP" in signature
        reported = (
            truncate_merged_name(merged, RENAME_ID_PREFIXES["WAP"]) + RENAME_SUFFIX
            if renamed
            else merged
        )
        rows.append(
            {
                "merged_taxon": merged,
                "reported_name": reported,
                "renamed": renamed,
                "cohorts": "|".join(sorted(signature)),
                "n_sources": len(members),
            }
        )
    if not rows:
        raise ValueError("release subset kept no merged germplasm")
    kept = pd.DataFrame(rows)
    LOG.info(
        "Release subset kept %d of %d (%d renamed)",
        len(kept),
        len(merge_map),
        int(kept["renamed"].sum()),
    )
    return kept


def build_release_keep_tables(
    merge_map_dir,
    curation_dir,
    taxonomy_path,
    sub_genomes=SUB_GENOMES,
) -> dict[str, pd.DataFrame]:
    """Build the release keep table of every sub-genome."""
    curation = load_curation_sources(curation_dir)
    lineage = load_dd_lineage(taxonomy_path)
    tables: dict[str, pd.DataFrame] = {}
    reported_by_merged: dict[str, str] = {}
    for sub_genome in sub_genomes:
        path = Path(merge_map_dir) / MERGE_MAP_TEMPLATE.format(sub_genome=sub_genome)
        frame = read_merge_map(path)
        table = build_release_keep_table(frame, curation, lineage)
        validate_keep_table(table, set(frame["merged_taxon"]))
        for merged, reported in zip(table["merged_taxon"], table["reported_name"]):
            previous = reported_by_merged.setdefault(merged, reported)
            if previous != reported:
                raise ValueError(
                    f"{merged} is renamed differently across sub-genomes: "
                    f"{previous} vs {reported}"
                )
        tables[sub_genome] = table
        LOG.info("%s: release kept %d of %d", sub_genome, len(table), len(frame))
    return tables


def read_listed_taxa(path) -> set[str]:
    """Merged taxa in a headered list. The column is ``merged_taxon``."""
    frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if "merged_taxon" not in frame.columns:
        raise ValueError(f"{path} has no merged_taxon column")
    taxa = {value.strip() for value in frame["merged_taxon"] if value.strip()}
    if not taxa:
        raise ValueError(f"{path} lists no merged taxa")
    LOG.info("Loaded %d listed taxa from %s", len(taxa), path)
    return taxa


def build_listed_keep_tables(
    name_map_dir,
    sample_list_path,
    sub_genomes=SUB_GENOMES,
) -> dict[str, pd.DataFrame]:
    """Keep an explicit sample list, per sub-genome.

    ``name_map_dir`` holds the parent extract's headerless ``keep.<sub>.tsv``
    files (merged taxon, reported name). The input VCF of a second pass uses
    the reported name as its column id, so both columns of the new keep file
    are that name and no further rename is applied.
    """
    wanted = read_listed_taxa(sample_list_path)
    found: set[str] = set()
    tables: dict[str, pd.DataFrame] = {}
    root = Path(name_map_dir)
    for sub_genome in sub_genomes:
        path = root / f"keep.{sub_genome}.tsv"
        if not path.exists():
            raise FileNotFoundError(f"missing parent keep list: {path}")
        frame = pd.read_csv(
            path,
            sep="\t",
            header=None,
            names=["merged_taxon", "reported_name"],
            dtype=str,
        )
        kept = frame[frame["merged_taxon"].isin(wanted)]
        if kept.empty:
            raise ValueError(f"{sub_genome} contains none of the listed taxa")
        found.update(kept["merged_taxon"])
        vcf_name = kept["reported_name"].tolist()
        tables[sub_genome] = pd.DataFrame(
            {
                "merged_taxon": vcf_name,
                "reported_name": vcf_name,
                "renamed": False,
                "cohorts": "listed",
                "n_sources": 1,
            }
        )
        LOG.info("%s: listed %d samples", sub_genome, len(kept))
    missing = wanted - found
    if missing:
        examples = ", ".join(sorted(missing)[:5])
        raise ValueError(
            f"{len(missing)} listed taxa are absent from every keep file ({examples})"
        )
    return tables


def write_keep_tables(tables: dict[str, pd.DataFrame], output_dir) -> None:
    """Write ``keep.<sub>.tsv`` plus the summary and rename tables.

    The keep files are headerless two-column lists: ``bcftools view -S`` reads
    the first column as the sample to keep and the second as its new name.
    """
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    for sub_genome, table in tables.items():
        path = output / f"keep.{sub_genome}.tsv"
        table[list(KEEP_COLUMNS)].to_csv(path, sep="\t", header=False, index=False)
        LOG.info("Wrote %s (%d samples)", path, len(table))
    infra_io.save_df_to_tsv(summarize_keep(tables), str(output / "keep.summary.info.tsv"))
    infra_io.save_df_to_tsv(rename_table(tables), str(output / "keep.rename.info.tsv"))
