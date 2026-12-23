"""Study annotation for merged vmap4 samples (layer-2 germplasm JSON)."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

# Study families in legend/colour order. One family = the study that contributed
# the sequencing (or, for the WAP panel, the only study recorded for it).
STUDY_FAMILY_ORDER = (
    "VMap3",
    "WAP_PQ",
    "Watkins",
    "IPK",
    "VMap4_HZAU",
    "WAP_SHW",
    "no study",
)

# VMap3 sub-projects shown when the split is requested. A sample sequenced by more
# than one sub-project is grouped as ``VMap3 (multi-institution)`` because the
# source JSON lists every contributing sub-study without a primary one.
VMap3_MULTI = "VMap3 (multi-institution)"
VMap3_UNSPECIFIED = "VMap3 (unspecified)"
STUDY_DETAIL_ORDER = (
    "WAP_PQ",
    "Watkins",
    "IPK",
    "VMap4_HZAU",
    "WAP_SHW",
    VMap3_UNSPECIFIED,
    VMap3_MULTI,
    "VMap3_HENU",
    "VMap3_WEGA",
    "VMap3_JIC",
    "VMap3_CAU",
    "VMap3_CAAS",
    "VMap3_NWAFU",
    "VMap3_XD",
    "VMap3_SDAU",
    "VMap3_CS",
    "VMap1_Jiao",
    "no study",
)

# Umbrella entries that would swallow every specific study if kept.
_OMICS_AGGREGATORS = frozenset({"VMap_overall"})


def _study_family(omics_codes: list[str], phenotype_codes: list[str]) -> str:
    """Collapse the study list of one sample to one family label."""
    for code in omics_codes:
        if code.startswith("WAP_SHW"):
            return "WAP_SHW"
        if code.startswith("Watkins"):
            return "Watkins"
        if code == "IPK":
            return "IPK"
        if code.startswith("VMap4_HZAU"):
            return "VMap4_HZAU"
    for code in omics_codes:
        if code.startswith("VMap3") or code.startswith("VMap1"):
            return "VMap3"
    # The WAP panel carries a phenotype study only; report that code rather than
    # calling the sample unannotated.
    if phenotype_codes:
        return str(phenotype_codes[0])
    return "no study"


def _study_detail(family: str, omics_codes: list[str]) -> str:
    """Split the VMap3 family by contributing sub-project; other families pass through."""
    if family != "VMap3":
        return family
    specific = sorted(code for code in omics_codes if code.startswith("VMap3_"))
    if not specific:
        if "VMap1_Jiao" in omics_codes:
            return "VMap1_Jiao"
        return VMap3_UNSPECIFIED
    if len(specific) == 1:
        return specific[0]
    return VMap3_MULTI


def load_germplasm_study_table(json_path: str | Path) -> pd.DataFrame:
    """
    Read a layer-2 germplasm JSON and return one row per merged sample.

    Columns: ``Sample`` (``merged_taxon``), ``Study`` (family, e.g. ``VMap3``),
    ``Study_detail`` (family or VMap3 sub-project), ``Population``,
    ``Ploidy_group``, ``Evolution_class``, ``Studies_all`` (code list) and
    ``Study_types`` (for example ``omics`` or ``omics+phenotype``).

    ``Study`` uses the omics study that contributed the BAMs, ignoring the
    ``VMap_overall`` umbrella entry. Samples whose only study is a phenotype
    study (the WAP panel) keep that study code.
    """
    path = Path(json_path)
    with path.open("r", encoding="utf-8") as handle:
        payload = json.load(handle)
    records = payload.get("germplasms") or []
    if not records:
        raise ValueError(f"No germplasms in {path}")

    rows = []
    for record in records:
        studies = record.get("studies") or []
        omics = [
            str(s.get("study_code"))
            for s in studies
            if s.get("study_type") == "omics" and s.get("study_code") not in _OMICS_AGGREGATORS
        ]
        phenotype = [
            str(s.get("study_code"))
            for s in studies
            if s.get("study_type") == "phenotype" and s.get("study_code")
        ]
        family = _study_family(omics, phenotype)
        types = sorted({str(s.get("study_type")) for s in studies if s.get("study_type")})
        germplasm = record.get("germplasm") or {}
        attribute_values = germplasm.get("attribute_values") or []
        evolution = ""
        for entry in attribute_values:
            # Layer-2 records store the value under "value", not "attribute_value".
            if entry.get("attribute_name") == payload.get("attribute"):
                evolution = str(entry.get("value") or entry.get("attribute_value") or "")
                break
        rows.append(
            {
                "Sample": str(record.get("merged_taxon")),
                "Study": family,
                "Study_detail": _study_detail(family, omics),
                "Population": str(record.get("population") or ""),
                "Ploidy_group": str(record.get("ploidy_group") or ""),
                "Evolution_class": evolution,
                "Studies_all": ",".join(
                    str(s.get("study_code")) for s in studies if s.get("study_code")
                ),
                "Study_types": "+".join(types),
                "Bam_count": int(record.get("bam_count") or 0),
            }
        )

    return pd.DataFrame(rows).sort_values("Sample").reset_index(drop=True)


#: Subgenomes carried by each corrected ploidy group (layer-2 ``ploidy_group``).
PLOIDY_GENOMES = {
    "AA": frozenset({"A"}),
    "AABB": frozenset({"A", "B"}),
    "AABBDD": frozenset({"A", "B", "D"}),
    "DD": frozenset({"D"}),
}


def subgenome_status(ploidy_group, subgenome) -> str:
    """
    Whether the corrected ploidy actually contains the panel's subgenome.

    ``ploidy_group`` is the operator-corrected group (AA, AABB, AABBDD, DD). A
    sample can still sit in a subgenome table it has no DNA for, because the
    release filter classes ploidy from the BAM name prefix. ``Others`` collects the
    unplaced contigs and is not judged here.
    """
    genomes = PLOIDY_GENOMES.get(str(ploidy_group).strip().upper())
    if genomes is None:
        return "unknown_ploidy"
    sub = str(subgenome).strip()
    if sub in ("Others", "ALL"):
        return "not_applicable"
    return "present" if sub in genomes else "absent_by_ploidy"


def ploidy_absent_samples(
    study_table: pd.DataFrame,
    subgenome: str,
    samples,
) -> list[str]:
    """
    Samples in ``samples`` whose corrected ploidy lacks ``subgenome``.

    Used to build the removal list for a ploidy-clean panel: these are the BAMs
    that only entered the subgenome table because of their name prefix.
    """
    wanted = {str(s) for s in samples}
    sub = study_table.loc[study_table["Sample"].astype(str).isin(wanted)]
    if sub.empty:
        return []
    status = sub["Ploidy_group"].map(lambda value: subgenome_status(value, subgenome))
    absent = sub.loc[status == "absent_by_ploidy", "Sample"].astype(str).tolist()
    return sorted(absent)


def samples_with_ploidy(
    study_table: pd.DataFrame,
    ploidies,
    samples,
) -> list[str]:
    """
    Samples in ``samples`` whose corrected ploidy is one of ``ploidies``.

    Used for a whole-panel drop: a sample whose corrected ploidy is ``AA`` has no
    business in any hexaploid/tetraploid panel, not just in the B panel where the
    per-subgenome rule already catches it.
    """
    drop = {str(p).strip().upper() for p in ploidies if str(p).strip()}
    if not drop:
        return []
    wanted = {str(s) for s in samples}
    sub = study_table.loc[study_table["Sample"].astype(str).isin(wanted)]
    if sub.empty:
        return []
    hit = sub["Ploidy_group"].astype(str).str.strip().str.upper().isin(drop)
    return sorted(sub.loc[hit, "Sample"].astype(str).tolist())


def annotate_with_studies(
    df: pd.DataFrame,
    study_table: pd.DataFrame,
    sample_col: str = "Sample",
) -> pd.DataFrame:
    """Left-join study columns onto ``df``; unmatched samples become ``no study``."""
    study_cols = [
        "Sample",
        "Study",
        "Study_detail",
        "Population",
        "Ploidy_group",
        "Evolution_class",
        "Studies_all",
        "Study_types",
    ]
    table = study_table[study_cols].copy()
    merged = df.merge(table, left_on=sample_col, right_on="Sample", how="left")
    for col in ("Study", "Study_detail", "Population", "Ploidy_group"):
        merged[col] = merged[col].fillna("no study")
    merged["Evolution_class"] = merged["Evolution_class"].fillna("")
    merged["Studies_all"] = merged["Studies_all"].fillna("")
    merged["Study_types"] = merged["Study_types"].fillna("")
    missing = int((merged["Study"] == "no study").sum())
    if missing:
        print(f"[Warning] {missing} samples have no study annotation")
    return merged
