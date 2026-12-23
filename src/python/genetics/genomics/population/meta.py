"""Sample metadata assembly for population-structure analyses.

The structure cohort needs one flat, auditable sample table: which sequencing
libraries are in the cohort, which germplasm each library represents, whether
the accession carries a biological status or a country, and how deep the BAM
is. This module builds that table and two companion reports. It is metadata
only: genotypes, PCs, ancestry proportions and clusters belong to the analysis
processes.

Inputs are passed in by the caller (no embedded publish paths): the WAP
sequencing map, the dbone germplasm export described by
``src/resource/popstruct/wap_sample_db_meta.sql``, the combine map, and the
cohort BAM quality screen.

Outputs, all named ``<prefix>``:

``<prefix>.meta.tsv``
    One row per cohort sample.
``<prefix>.cohort_flow.tsv``
    How many samples survive each step from the sequencing map to the
    structure cohort.
``<prefix>.duplicates.tsv``
    Combine-group sizes inside the cohort, so tightly packed PCA clumps can be
    read as duplicate germplasm rather than as population structure.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import pandas as pd

from infra.utils.io import (
    load_df_from_tsv,
    load_df_from_tsv_no_header,
    save_df_to_tsv,
)

META_COLUMNS = [
    "sample",
    "cohort",
    "ploidy",
    "db_match",
    "germplasm_id",
    "combine_group_id",
    "combine_final_name",
    "combine_n_members",
    "dup_group_size",
    # Sequencing depth stays in the table because the PCA panels tier it into
    # `depth_tier`; without the raw number that panel cannot be derived and is
    # silently dropped.
    "genome_mean",
    "germplasm_name",
    "germplasm_name_cn",
    "biological_status",
    "country_name",
    "country_code",
    "location_name",
    "genus",
    "species",
    "subtaxa",
    "taxonomy",
    "evolution_classified",
    # Source population of the accession (WAP / VMap3 / Watkins / IPK / HZAU / ...).
    # Needed because a composite panel of a mixed cohort must show which sequencing
    # project each tip came from.
    "population",
    "covered_fraction",
    "qc_flagged",
    "qc_flags",
    "in_panel",
    "pass_qc",
    "in_structure",
    "exclusion_reason",
]

DB_META_COLUMNS = [
    "sample",
    "germplasm_id",
    "germplasm_name",
    "germplasm_name_cn",
    "biological_status",
    "country_name",
    "country_code",
    "location_name",
    "genus",
    "species",
    "subtaxa",
    "evolution_classified",
]


def _require_columns(df: pd.DataFrame, columns: list[str], label: str) -> None:
    missing = [column for column in columns if column not in df.columns]
    if missing:
        raise ValueError(f"{label}: missing column(s) {', '.join(missing)}")


def load_wap_map(path: str | Path) -> pd.DataFrame:
    """Load the cohort sequencing map (Taxa + depth column).

    The maps under ``00data/05taxaBamMap`` come in two shapes: ``final.ALL``
    carries a ``Taxa`` header while the per-population maps such as
    ``WAP.taxaBamMap.txt`` are headerless. Both are accepted.
    """
    with open(path, encoding="utf-8") as handle:
        first_line = handle.readline()
    first_cell = first_line.split("\t")[0].strip().lower()
    has_header = first_cell in {"taxa", "sample", "sample_unit_name", "iid"}

    if has_header:
        df = load_df_from_tsv(path)
        taxa_column = df.columns[0]
        out = pd.DataFrame({"sample": df[taxa_column].astype(str).str.strip()})
        coverage_column = next(
            (column for column in df.columns[1:] if str(column).startswith("Coverage")),
            None,
        )
        out["map_coverage"] = (
            pd.to_numeric(df[coverage_column], errors="coerce")
            if coverage_column
            else pd.NA
        )
    else:
        n_cols = max(len(first_line.rstrip("\n").split("\t")), 2)
        col_names = ["taxa", "coverage"] + [
            f"extra_{index}" for index in range(n_cols - 2)
        ]
        df = load_df_from_tsv_no_header(path, col_names)
        out = pd.DataFrame({"sample": df["taxa"].astype(str).str.strip()})
        out["map_coverage"] = pd.to_numeric(df["coverage"], errors="coerce")

    out = out[out["sample"].ne("") & out["sample"].ne("nan")]
    return out.drop_duplicates("sample").reset_index(drop=True)


def normalize_sample_id(sample: str) -> str:
    """Strip the sequencing-library suffix from a WAP accession name.

    The WAP sequencing map carries 1,073 names as ``P####A`` while dbone stores
    the same accessions as ``P####``. No numeric stem appears both ways in the
    map, so the trailing ``A`` is a library suffix rather than part of the
    accession, and stripping it is unambiguous. Names that do not match the
    ``P<digits>A`` shape are returned unchanged.
    """
    text = str(sample).strip()
    return re.sub(r"^(P\d+)A$", r"\1", text)


def taxonomy_label(genus, species, subtaxa) -> str | None:
    """Build one clean taxon label from the three germplasm taxonomy fields.

    The export carries author citations on ``subtaxa`` ("durum (Desf.) M. van
    Slageren", "sphaerococcum (Percival) Mac Key") that are inconsistent between
    records: the same durum accession can appear as "durum (Desf.) M. van Slageren"
    or "durum (Desf.) van Slageren". Keeping the citation would split one subspecies
    into two figure levels, so only the leading epithet is kept.

    Returns ``None`` when the record has no taxonomy at all, so a caller can tell
    "not determined" from a named taxon.
    """
    def _epithet(value) -> str:
        if value is None or (isinstance(value, float) and pd.isna(value)):
            return ""
        text = str(value).strip()
        if not text or text.lower() in {"nan", "none"}:
            return ""
        # The first token is the rank epithet; anything after it is an author
        # citation, which varies between records for the same taxon.
        return text.split()[0]

    genus_e = _epithet(genus)
    species_e = _epithet(species)
    subtaxa_e = _epithet(subtaxa)
    if not (genus_e or species_e or subtaxa_e):
        return None
    if genus_e and species_e and subtaxa_e:
        return f"{genus_e} {species_e} subsp. {subtaxa_e}"
    if genus_e and species_e:
        return f"{genus_e} {species_e}"
    return genus_e or species_e or subtaxa_e


def attribute_value(record: dict, name: str) -> str | None:
    """Read one ``attribute_values`` entry from a germplasm record.

    The germplasm service returns free-form attributes as a list of
    ``{attribute_name, value, ...}`` entries rather than fixed columns, so a field
    such as ``evolution_classified`` has to be looked up by name. Returns ``None``
    when the record carries no such attribute.
    """
    germplasm = record.get("germplasm") or record
    for attribute in germplasm.get("attribute_values") or []:
        if attribute.get("attribute_name") == name:
            value = attribute.get("value")
            return value if value not in ("", None) else None
    return None


def _json_record_to_row(record: dict) -> dict:
    """Flatten one ``anno_wap_layer2_germplasm.json`` record to a flat row."""
    germplasm = record.get("germplasm") or {}
    location = germplasm.get("origin_location") or {}
    taxonomy = germplasm.get("taxonomy") or {}
    status = germplasm.get("biological_status")
    if isinstance(status, dict):
        status = status.get("name")
    return {
        "sample": record.get("sample_unit_name") or record.get("iid"),
        "germplasm_id": germplasm.get("id"),
        "germplasm_name": germplasm.get("name"),
        "germplasm_name_cn": germplasm.get("name_cn"),
        "biological_status": status,
        "country_name": location.get("country_name"),
        "country_code": location.get("country_code"),
        "location_name": location.get("location_name"),
        "genus": taxonomy.get("genus"),
        "species": taxonomy.get("species"),
        "subtaxa": taxonomy.get("subtaxa"),
        # A ploidy-aware evolution class curated per accession (Cultivar,
        # Landrace_<region>, tauschii, Wild emmer, ...), richer than the MCPD
        # biological status and the label the composite panel plots.
        "evolution_classified": attribute_value(record, "evolution_classified"),
    }


def _merged_lookup(records: list[dict], read) -> dict[str, str | None]:
    """Map every name a germplasm record answers to onto one annotation value.

    A record is keyed by ``merged_taxon``, but the cohort's sequencing names do
    not always equal it: the WAP map uses ``P0203A`` while the merged export keys
    the same accession as ``ABD_0483_P0203A``. All three spellings are therefore
    registered — the merged taxon itself and, when it has the ``<study>_<id>_<name>``
    shape, the trailing id — so a plain exact join still resolves most rows.

    ``read`` extracts the field of interest from one record, so the same name
    resolution serves every annotation taken from this export.
    """
    lookup: dict[str, str | None] = {}
    for record in records:
        value = read(record)
        name = record.get("merged_taxon")
        if name:
            lookup[name] = value
            tail = name.rsplit("_", 1)[-1]
            if tail and tail != name:
                lookup.setdefault(tail, value)
    return lookup


def _attach_merged_field(
    meta: pd.DataFrame,
    records: list[dict],
    column: str,
    read,
    label: str,
) -> pd.DataFrame:
    """Attach one merged-export annotation to a cohort table, in place-safe copy.

    Matching falls back in a fixed order so a row is never silently mislabelled:
    the sample name itself, then the name without a trailing sequencing-library
    ``A`` (``P0203A`` -> ``P0203``). A row that resolves to neither is left empty
    and counted, so the caller can report how much of the cohort is covered
    instead of assuming full coverage.
    """
    lookup = _merged_lookup(records, read)
    values: list[str | None] = []
    matched = 0
    for sample in meta["sample"].astype(str):
        value = lookup.get(sample)
        if value is None and sample.endswith("A"):
            value = lookup.get(sample[:-1])
        if value is not None:
            matched += 1
        values.append(value)
    out = meta.copy()
    out[column] = values
    print(
        f"{label}: {matched}/{len(out)} rows matched "
        f"({out[column].nunique(dropna=True)} levels, "
        f"{int(out[column].isna().sum())} unmatched)"
    )
    return out


def add_evolution_class(
    meta: pd.DataFrame,
    records: list[dict],
    column: str = "evolution_classified",
) -> pd.DataFrame:
    """Attach the curated evolution class to a cohort table."""
    return _attach_merged_field(
        meta,
        records,
        column,
        lambda record: attribute_value(record, "evolution_classified"),
        "evolution class",
    )


def add_population(
    meta: pd.DataFrame,
    records: list[dict],
    column: str = "population",
) -> pd.DataFrame:
    """Attach the source population (study/panel the accession came from).

    The merged export carries this as a record-level field (``WAP``, ``VMap3``,
    ``Watkins``, ``IPK``, ``HZAU``, ``VMap3+WAP``, ``WAP_SHW``), which is what makes
    a mixed-ploidy panel readable: without it, a v3 tree cannot show that its tips
    come from several sequencing projects rather than one population.
    """
    return _attach_merged_field(
        meta,
        records,
        column,
        lambda record: record.get("population"),
        "population",
    )


def load_db_json(path: str | Path) -> pd.DataFrame:
    """Load a germplasm JSON export (``{"count": n, "germplasms": [...]}``)."""
    payload = json.loads(Path(path).read_text(encoding="utf-8"))
    if isinstance(payload, dict):
        records = payload.get("germplasms") or payload.get("records") or []
    elif isinstance(payload, list):
        records = payload
    else:
        raise ValueError(f"{path}: unsupported germplasm JSON payload")
    if not records:
        raise ValueError(f"{path}: no germplasm records")
    rows = [_json_record_to_row(record) for record in records]
    return pd.DataFrame(rows, columns=DB_META_COLUMNS)


def load_db_meta(path: str | Path) -> pd.DataFrame:
    """Load the germplasm metadata export, one row per sample name.

    Accepts either the flat TSV described by
    ``src/resource/popstruct/wap_sample_db_meta.sql`` or the nested JSON export
    written by the germplasm service. The format is chosen by file extension.
    """
    suffix = Path(path).suffix.lower()
    if suffix == ".json":
        df = load_db_json(path)
    else:
        df = load_df_from_tsv(path)
    _require_columns(df, ["sample"], f"{path}")
    for column in DB_META_COLUMNS:
        if column not in df.columns:
            df[column] = pd.NA
    df = df[DB_META_COLUMNS].copy()
    df["sample"] = df["sample"].astype(str).str.strip()
    # The export can repeat a name when the database holds several sample units
    # for one accession; prefer the row that carries a biological status.
    df["_has_status"] = df["biological_status"].notna()
    df = (
        df.sort_values(["sample", "_has_status"], ascending=[True, False])
        .drop_duplicates("sample")
        .drop(columns="_has_status")
        .reset_index(drop=True)
    )
    return df


def load_combine_map(path: str | Path) -> pd.DataFrame:
    """Expand the combine map to one row per member sample."""
    df = load_df_from_tsv(path)
    _require_columns(df, ["germplasm_id", "final_name", "members"], f"{path}")
    rows: list[tuple[str, str, str, int]] = []
    for record in df.itertuples(index=False):
        members = [member.strip() for member in str(record.members).split("|")]
        members = [member for member in members if member and member != "nan"]
        if not members:
            continue
        n_members = (
            int(record.n_members)
            if hasattr(record, "n_members") and pd.notna(record.n_members)
            else len(members)
        )
        for member in members:
            rows.append((member, str(record.germplasm_id), str(record.final_name), n_members))
    return pd.DataFrame(
        rows,
        columns=["sample", "combine_group_id", "combine_final_name", "combine_n_members"],
    ).drop_duplicates("sample")


def load_bam_qc(path: str | Path) -> pd.DataFrame:
    """Load per-sample depth from the cohort BAM quality screen."""
    df = load_df_from_tsv(path)
    _require_columns(df, ["sample"], f"{path}")
    out = pd.DataFrame({"sample": df["sample"].astype(str).str.strip()})
    for column in ("genome_mean", "covered_fraction"):
        out[column] = (
            pd.to_numeric(df[column], errors="coerce")
            if column in df.columns
            else pd.NA
        )
    return out.drop_duplicates("sample")


def load_flagged_samples(path: str | Path) -> set[str]:
    """Return the sample names listed in the BAM quality screen flag table."""
    df = load_df_from_tsv(path)
    _require_columns(df, ["sample"], f"{path}")
    return set(df["sample"].astype(str).str.strip())


def load_flag_reasons(path: str | Path) -> pd.DataFrame:
    """Load the per-sample flag text from the BAM quality screen, if present."""
    df = load_df_from_tsv(path)
    _require_columns(df, ["sample"], f"{path}")
    out = pd.DataFrame({"sample": df["sample"].astype(str).str.strip()})
    for column in ("flags", "flag_reason"):
        out[column] = df[column].astype("object") if column in df.columns else pd.NA
    return out.drop_duplicates("sample")


def build_sample_meta(
    wap_map: str | Path,
    db_meta: str | Path,
    combine_map: str | Path,
    bam_qc: str | Path,
    flagged: str | Path,
    prefix: str,
    cohort: str = "WAP",
    ploidy: str = "AABBDD",
    min_depth: float = 2.0,
    out_dir: str | Path = ".",
    panel_members_only: bool = True,
    exclude_flagged: bool = False,
    annotation_json: str | Path | None = None,
) -> dict[str, Path]:
    """Write the cohort metadata table plus the flow and duplicate reports.

    Two gates decide ``in_structure``:

    ``in_panel``
        The sample carries a germplasm record in the export. That export is the
        WAP panel definition (P0001-P2083, 2,000 accessions); the ``WAP_add``
        accessions P2085-P2096 are a separate study, are absent from it, and
        must not enter the WAP structure analysis.

    ``pass_qc``
        Genome mean depth of at least ``min_depth``. This removes P0255, the
        0.34x pile-up library. It deliberately does **not** gate on the BAM
        quality flag table: the remaining flagged samples are aneuploidy
        (one chromosome at under half its expected read share), which is a
        biological property of the accession, not a library failure. Their
        low-depth sites are removed at calling time with the FastCall MinDR
        filter instead, so this pipeline keeps them and annotates the flags in
        ``qc_flags`` / ``qc_flagged``.

    ``exclusion_reason`` records which gate dropped each sample so the
    attrition in ``cohort_flow.tsv`` can be audited sample by sample.

    ``annotation_json`` optionally adds the curated ``evolution_classified`` label
    and the source ``population``. The WAP phenotype export carries neither — only
    the merged germplasm export does — so both columns would otherwise be written
    empty and the composite panel would lose its evolution and population strips.
    """
    samples = load_wap_map(wap_map)
    if samples.empty:
        raise ValueError(f"{wap_map}: no sample rows")

    # Join the germplasm export on the library-suffix-free accession name. The
    # map and the database disagree on the trailing `A` for 1,073 accessions,
    # so matching on the raw name would silently drop half the cohort.
    db = load_db_meta(db_meta)
    db["_key"] = db["sample"].map(normalize_sample_id)
    db["_has_status"] = db["biological_status"].notna()
    db = (
        db.sort_values("_has_status", ascending=False)
        .drop_duplicates("_key")
        .drop(columns="_has_status")
        .rename(columns={"sample": "db_sample"})
    )

    samples["_key"] = samples["sample"].map(normalize_sample_id)
    meta = samples.merge(db, on="_key", how="left")
    matched = meta["db_sample"].notna()
    meta["db_match"] = "none"
    meta.loc[matched & (meta["sample"] == meta["db_sample"]), "db_match"] = "exact"
    meta.loc[matched & (meta["sample"] != meta["db_sample"]), "db_match"] = "suffix_strip"

    meta = meta.merge(load_combine_map(combine_map), on="sample", how="left")
    meta = meta.merge(load_bam_qc(bam_qc), on="sample", how="left")

    flagged_samples = load_flagged_samples(flagged)
    meta["qc_flagged"] = meta["sample"].isin(flagged_samples)
    try:
        reasons = load_flag_reasons(flagged)
        meta = meta.merge(reasons, on="sample", how="left")
    except (ValueError, FileNotFoundError):
        meta["flags"] = pd.NA
        meta["flag_reason"] = pd.NA
    meta["qc_flags"] = meta["flags"].astype("object").where(meta["flags"].notna(), "")

    # Prefer the mosdepth mean; fall back to the map depth for samples the
    # quality screen did not cover.
    meta["genome_mean"] = meta["genome_mean"].where(
        meta["genome_mean"].notna(), meta["map_coverage"]
    )

    # Gate 1 — panel membership. The germplasm export is the WAP panel list, so a
    # sample with no record there belongs to a different study (WAP_add).
    in_panel = meta["germplasm_id"].notna()
    if not panel_members_only:
        in_panel = pd.Series(True, index=meta.index)

    # Gate 2 — depth only. Aneuploidy samples stay (see the docstring); they are
    # annotated in qc_flagged / qc_flags.
    depth_ok = meta["genome_mean"].fillna(0.0) >= float(min_depth)
    if exclude_flagged:
        depth_ok = depth_ok & ~meta["qc_flagged"]

    meta["in_panel"] = in_panel
    meta["pass_qc"] = depth_ok
    meta["in_structure"] = in_panel & depth_ok

    reason = pd.Series("included", index=meta.index, dtype="object")
    reason.loc[~in_panel] = "not_in_panel"
    reason.loc[in_panel & ~depth_ok] = "low_depth"
    both = ~in_panel & ~depth_ok
    reason.loc[both] = "not_in_panel+low_depth"
    meta["exclusion_reason"] = reason

    # Samples absent from the combine map are their own single-member group, so
    # every row has a usable duplicate-group size.
    in_combine = meta["combine_group_id"].notna()
    meta["combine_group_id"] = meta["combine_group_id"].fillna(meta["sample"])
    meta["combine_final_name"] = meta["combine_final_name"].fillna(meta["sample"])
    meta["combine_n_members"] = meta["combine_n_members"].fillna(1).astype(int)
    meta["dup_group_size"] = meta["combine_n_members"]
    meta["cohort"] = cohort
    meta["ploidy"] = ploidy

    # One clean taxon label, so figure legends do not print raw author citations
    # and do not split one subspecies across two levels.
    meta["taxonomy"] = [
        taxonomy_label(genus, species, subtaxa)
        for genus, species, subtaxa in zip(
            meta["genus"], meta["species"], meta["subtaxa"], strict=False
        )
    ]

    # Curated annotations from the merged export when one is supplied. The cohort's
    # own germplasm export carries neither field, so without this both columns are
    # written empty and the composite strips are skipped as missing.
    if annotation_json is not None and Path(annotation_json).exists():
        payload = json.loads(Path(annotation_json).read_text(encoding="utf-8"))
        records = payload.get("germplasms") or payload.get("records") or payload
        meta = add_evolution_class(meta, records)
        meta = add_population(meta, records)
    else:
        meta["evolution_classified"] = pd.NA
        meta["population"] = pd.NA

    meta = meta[META_COLUMNS].sort_values("sample").reset_index(drop=True)

    flow = _cohort_flow(meta, samples, depth_ok, in_combine, in_panel)
    duplicates = _duplicate_groups(meta)

    out = Path(out_dir)
    paths = {
        "meta": out / f"{prefix}.meta.tsv",
        "cohort_flow": out / f"{prefix}.cohort_flow.tsv",
        "duplicates": out / f"{prefix}.duplicates.tsv",
    }
    save_df_to_tsv(meta, paths["meta"])
    save_df_to_tsv(flow, paths["cohort_flow"])
    save_df_to_tsv(duplicates, paths["duplicates"])

    print(f"cohort {cohort}: {len(meta)} samples, {int(meta['in_structure'].sum())} in structure")
    for label, n in meta["db_match"].value_counts().items():
        print(f"  germplasm join {label}: {n}")
    print(
        "metadata coverage (within the panel):"
        f" country {int(meta.loc[meta['in_panel'], 'country_name'].notna().sum())},"
        f" status {int(meta.loc[meta['in_panel'], 'biological_status'].notna().sum())},"
        f" name {int(meta.loc[meta['in_panel'], 'germplasm_name'].notna().sum())}"
    )
    excluded = meta.loc[meta["exclusion_reason"].ne("included"), "exclusion_reason"].value_counts()
    for reason, n in excluded.items():
        print(f"  excluded {reason}: {n}")
    duplicated = int((meta["dup_group_size"] > 1).sum())
    print(f"duplicate groups: {duplicated} samples sit in multi-member combine groups")
    return paths


def _cohort_flow(
    meta: pd.DataFrame,
    samples: pd.DataFrame,
    depth_ok: pd.Series,
    in_combine: pd.Series,
    in_panel: pd.Series,
) -> pd.DataFrame:
    """Summarize how many samples survive each cohort gate."""
    steps = [
        ("cohort_map", len(samples), "samples in the sequencing map"),
        ("in_panel", int(in_panel.sum()), "carry a record in the panel germplasm export"),
        ("not_in_panel", int((~in_panel).sum()), "excluded: belongs to another study (WAP_add)"),
        ("in_combine_map", int((in_panel & in_combine).sum()), "panel samples mapped to a combine group"),
        ("with_country", int(meta.loc[in_panel, "country_name"].notna().sum()), "panel samples with an origin country"),
        ("with_biological_status", int(meta.loc[in_panel, "biological_status"].notna().sum()), "panel samples with an MCPD biological status"),
        ("depth_at_least_min", int((in_panel & depth_ok).sum()), "panel samples with genome mean depth above the gate"),
        ("aneuploidy_flagged_kept", int((in_panel & depth_ok & meta["qc_flagged"]).sum()), "kept: aneuploidy, low-depth sites filtered at calling (MinDR)"),
        ("in_structure", int(meta["in_structure"].sum()), "pass panel membership and depth"),
    ]
    return pd.DataFrame(steps, columns=["step", "n", "note"])


def _duplicate_groups(meta: pd.DataFrame) -> pd.DataFrame:
    """Tabulate combine-group sizes among cohort samples."""
    sizes = meta["dup_group_size"].astype(int)
    table = (
        sizes.value_counts()
        .sort_index()
        .rename_axis("dup_group_size")
        .reset_index(name="n_samples")
    )
    table["n_groups"] = table.apply(
        lambda row: _n_groups_of_size(meta, int(row["dup_group_size"])),
        axis=1,
    )
    return table[["dup_group_size", "n_groups", "n_samples"]]


def _n_groups_of_size(meta: pd.DataFrame, size: int) -> int:
    groups = meta.loc[meta["dup_group_size"].astype(int) == size, "combine_group_id"]
    return int(groups.nunique())
