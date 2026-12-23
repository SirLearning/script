"""Sample selection helpers for v1_phylo_all derived subsets."""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path
from typing import Any


HEX_PREFIXES = ("wj_",)
TET_PREFIXES = ("AB_", "DE", "Du", "WE")
DD_PREFIX = "D_"
DD_LINEAGE_PREFIXES = ("L2", "L3")


def _extract_attr(record: dict[str, Any], attr_name: str) -> str:
    """Return an attribute value from a merged germplasm record."""
    germplasm = record.get("germplasm") or {}
    for item in germplasm.get("attribute_values") or []:
        if item.get("attribute_name") == attr_name:
            return str(item.get("value") or "")
    return ""


def load_germplasm_index(germplasm_json: Path) -> dict[str, dict[str, Any]]:
    """Load merged germplasm records keyed by merged_taxon."""
    payload = json.loads(germplasm_json.read_text(encoding="utf-8"))
    records = payload.get("germplasms")
    if not isinstance(records, list):
        raise ValueError(f"Expected 'germplasms' list in {germplasm_json}")
    return {
        str(rec["merged_taxon"]): rec
        for rec in records
        if rec.get("merged_taxon")
    }


def classify_v1_phylo_sample(
    sample_id: str,
    record: dict[str, Any] | None,
) -> str | None:
    """Classify a sample into 'hexaploid', 'tetraploid', 'strangulata_L23', or None."""
    ploidy_group = record.get("ploidy_group") if record else None
    if ploidy_group == "AABBDD" or sample_id.startswith(HEX_PREFIXES):
        return "hexaploid"
    if ploidy_group == "AABB" and sample_id.startswith(TET_PREFIXES):
        return "tetraploid"
    if sample_id.startswith(DD_PREFIX):
        lineage = _extract_attr(record, "ddLineage") if record else ""
        if lineage.startswith(DD_LINEAGE_PREFIXES):
            return "strangulata_L23"
    return None


def read_psam_ids(psam_path: Path) -> list[str]:
    """Read sample IIDs from a PLINK2 .psam file in file order."""
    ids: list[str] = []
    with psam_path.open(encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            ids.append(line.split("\t", 1)[0].strip())
    return ids


def select_subset_samples(
    psam_ids: list[str],
    germplasm_index: dict[str, dict[str, Any]],
    subset: str,
) -> tuple[list[str], dict[str, int]]:
    """Filter psam_ids for 'v1_1_cross' or 'v1_2_hex' and return (kept_ids, counts)."""
    if subset == "v1_1_cross":
        allowed = {"hexaploid", "tetraploid", "strangulata_L23"}
    elif subset == "v1_2_hex":
        allowed = {"hexaploid"}
    else:
        raise ValueError(f"Unsupported subset: {subset!r}")

    kept: list[str] = []
    counts: Counter[str] = Counter()
    for sid in psam_ids:
        category = classify_v1_phylo_sample(sid, germplasm_index.get(sid))
        if category in allowed:
            kept.append(sid)
            counts[category] += 1
        else:
            counts["excluded"] += 1
    counts["kept_total"] = len(kept)
    counts["input_total"] = len(psam_ids)
    return kept, dict(counts)
