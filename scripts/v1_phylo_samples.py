#!/usr/bin/env python
"""Author V1_phylo sample lists from merged-germplasm annotation.

The V1_phylo tree has three sub-genome panels.  A/B use all corrected
hexaploids plus the VMap3 tetraploids whose merged names use one of the four
strict prefixes ``AB_``, ``DE``, ``Du``, ``WE``.  D uses the hexaploids only.
The A/B/D outgroups are wild+domesticated einkorn, ``S_`` speltoides and
corrected DD ``strangulata (L2)``, respectively.

Two explicit wrong-ploidy lists are removed from their source libraries and
never reassigned: 13 names from the AABBDD library (corrected AABB) and 5 names
from the AABB library (corrected AA).  Merged coverage below 1x and the
CS_mp_2018_8X mate-pair library are excluded.

The downstream 4DTv/FastTree site rules start from main_v1 and add PopDep
keep80, MAC >= 5 recomputed on each sub-genome's core after sample removal
(raw valid GT, heterozygotes still counted; never the old INFO/AC), indel
removal and the fixed-F excess-heterozygosity filter (F=0.6, P<1e-06) limited
to the core.  Outgroups take GT at the same homologous sites and do not
participate in any threshold.  This script writes sample IDs only and records
those rules in its manifest.

Usage (dry-run does not create the output directory or any file)::

    python scripts/v1_phylo_samples.py \
        --run-dir /data/home/tusr1/01projects/vmap4/22popstruct.genome/58run_v1_phylo \
        --dry-run
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import re
import sys
from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from io import StringIO
from pathlib import Path
from typing import Any

DEFAULT_TAXA_MAP = Path(
    "/data/home/tusr1/01projects/vmap4/00data/05taxaBamMap/final.ALL.taxaBamMap.txt"
)
DEFAULT_GERMPLASM = Path(
    "/data/home/tusr1/01projects/vmap4/00data/07germplasm/"
    "anno_merged_layer2_germplasm.json"
)

SUBGENOMES = ("A", "B", "D")
PLOIDY_HEXAPLOID = "AABBDD"
PLOIDY_TETRAPLOID = "AABB"
PLOIDY_EINKORN = "AA"
PLOIDY_SPELTOIDES = "SS"
PLOIDY_TAUSCHII = "DD"
TETRAPLOID_PREFIXES = ("AB_", "DE", "Du", "WE")
EINKORN_CLASSES = ("wild einkorn", "domesticated einkorn")
URARTU_CLASS = "urartu"
STRANGULATA_CLASS = "strangulata (L2)"
MIN_DEPTH = 1.0
EXCLUDED_SAMPLE = "CS_mp_2018_8X"

#: Removed from the AABBDD library; their corrected ploidy is AABB and they are
#: not reassigned to the AABB library.
AABBDD_LIBRARY_WRONG_PLOIDY = (
    "ABD_0042",
    "ABD_0298",
    "ABD_0315",
    "ABD_0317",
    "JZ174",
    "P1499A",
    "P1508A",
    "P1567A",
    "P1568A",
    "P1581A",
    "P1613A",
    "P1828A",
    "P2029A",
)

#: Removed from the AABB library; their corrected ploidy is AA and they are not
#: reassigned to the einkorn outgroup.
AABB_LIBRARY_WRONG_PLOIDY = (
    "AB_0043",
    "AB_0092",
    "AB_0144",
    "AB_0205",
    "WE092A",
)

EXPLICIT_EXCLUSIONS = frozenset(
    (*AABBDD_LIBRARY_WRONG_PLOIDY, *AABB_LIBRARY_WRONG_PLOIDY)
)
LIBRARY_ORDER = ("AABBDD", "AABB", "outgroup_A", "outgroup_B", "outgroup_D")
REASON_ORDER = ("wrong_ploidy", "low_depth", "excluded_sample", "urartu", "not_L2")
AUDIT_COLUMNS = (
    "merged_taxon",
    "library",
    "population",
    "ploidy_group",
    "ploidy_classified",
    "evolution_classified",
    "depth",
    "n_sources",
    "source_taxa",
    "reason",
    "detail",
)

SITE_POLICY = {
    "source": "main_v1",
    "sample_scope": "per-subgenome core after sample removal",
    "site_universe": "PopDep keep80",
    "mac_filter": {
        "minimum": 5,
        "recompute_on": "per-subgenome core after sample removal",
        "genotypes": "raw valid GT counts; heterozygous genotypes still count",
        "do_not_use": "do not use existing INFO/AC fields",
    },
    "indels": "removed",
    "excess_heterozygosity_filter": {
        "F": 0.6,
        "P": 1e-06,
        "scope": "per-subgenome core only",
    },
    "outgroups": (
        "take GT at the same homologous sites; do not participate in "
        "MAC, PopDep, F or P thresholds"
    ),
    "note": (
        "Recorded for the downstream 4DTv/FastTree site filter; "
        "this script writes sample IDs only."
    ),
}

EXPECTED_V1_PHYLO: dict[str, Any] = {
    "input": 6211,
    "libraries": {
        "AABBDD": {"total": 5086, "kept": 5036, "excluded": 50},
        "AABB": {"total": 426, "kept": 421, "excluded": 5},
        "outgroup_A": {"total": 91, "kept": 60, "excluded": 31},
        "outgroup_B": {"total": 10, "kept": 10, "excluded": 0},
        "outgroup_D": {"total": 598, "kept": 234, "excluded": 364},
    },
    "core": {"A": 5457, "B": 5457, "D": 5036},
    "outgroup": {"A": 60, "B": 10, "D": 234},
    "tree": {"A": 5517, "B": 5467, "D": 5270},
    "wj_in_core": {"A": 6, "B": 6, "D": 6},
    "hexaploid": 5036,
    "tetraploid": 421,
    "tetraploid_prefixes": {"AB_": 232, "DE": 50, "Du": 81, "WE": 58},
    "excluded_total": 450,
    "reasons": {
        "wrong_ploidy": 18,
        "low_depth": 36,
        "excluded_sample": 1,
        "urartu": 31,
        "not_L2": 364,
    },
}


@dataclass(frozen=True)
class MergedSample:
    """One merged germplasm joined to the ALL taxaBamMap coverage."""

    merged_taxon: str
    population: str
    ploidy_group: str
    ploidy_classified: str
    evolution_classified: str
    depth: float
    source_taxa: tuple[str, ...]


@dataclass(frozen=True)
class SampleSelection:
    """Selected ID files, exclusion audit rows and their verification checks."""

    lists: dict[str, dict[str, list[str]]]
    audit_rows: tuple[dict[str, str], ...]
    summary: dict[str, Any]
    checks: dict[str, Any]
    samples: dict[str, MergedSample]


def sha256_bytes(content: bytes) -> str:
    """SHA-256 of bytes."""
    return hashlib.sha256(content).hexdigest()


def sha256_file(path: Path) -> str:
    """SHA-256 of a file, streamed."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def attribute_value(record: Mapping[str, Any], attribute_name: str) -> str:
    """One germplasm attribute value; conflicting duplicates are an error."""
    germplasm = record.get("germplasm") or {}
    values = [
        str(item.get("value") or "")
        for item in germplasm.get("attribute_values") or []
        if item.get("attribute_name") == attribute_name
    ]
    if len(set(values)) > 1:
        raise ValueError(
            f"{record.get('merged_taxon')!r}: conflicting {attribute_name!r} values {values!r}"
        )
    return values[0] if values else ""


def read_taxa_map(path: str | Path) -> dict[str, float]:
    """Read merged taxon coverage from the ALL taxaBamMap."""
    source = Path(path)
    if not source.is_file():
        raise ValueError(f"taxaBamMap not found: {source}")
    coverage: dict[str, float] = {}
    with source.open(encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        if header[:2] != ["Taxa", "Coverage-Of-All-Bams"]:
            raise ValueError(
                f"{source}: expected Taxa/Coverage-Of-All-Bams header, got {header[:2]!r}"
            )
        for line_number, line in enumerate(handle, start=2):
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2 or not fields[0]:
                raise ValueError(f"{source}:{line_number}: malformed taxaBamMap row")
            name = fields[0]
            if name in coverage:
                raise ValueError(f"{source}: duplicate taxon {name!r}")
            try:
                depth = float(fields[1])
            except ValueError as exc:
                raise ValueError(
                    f"{source}:{line_number}: invalid coverage {fields[1]!r} for {name!r}"
                ) from exc
            if not math.isfinite(depth):
                raise ValueError(f"{source}:{line_number}: non-finite coverage for {name!r}")
            coverage[name] = depth
    return coverage


def read_germplasm(path: str | Path) -> list[dict[str, Any]]:
    """Read and validate the layer-2 germplasm export."""
    source = Path(path)
    if not source.is_file():
        raise ValueError(f"germplasm annotation not found: {source}")
    payload = json.loads(source.read_text(encoding="utf-8"))
    records = payload.get("germplasms")
    if not isinstance(records, list):
        raise ValueError(f"{source}: missing germplasms list")
    if "count" in payload and int(payload["count"]) != len(records):
        raise ValueError(
            f"{source}: count {payload['count']} != {len(records)} germplasm records"
        )
    names: set[str] = set()
    for record in records:
        name = record.get("merged_taxon")
        if not isinstance(name, str) or not name:
            raise ValueError(f"{source}: germplasm record without merged_taxon")
        if name in names:
            raise ValueError(f"{source}: duplicate merged_taxon {name!r}")
        names.add(name)
    return sorted(records, key=lambda record: str(record["merged_taxon"]))


def load_inputs(
    taxa_map_path: str | Path, germplasm_path: str | Path
) -> tuple[dict[str, float], list[dict[str, Any]]]:
    """Read both inputs."""
    return read_taxa_map(taxa_map_path), read_germplasm(germplasm_path)


def _sample_from_record(
    record: Mapping[str, Any], coverage: Mapping[str, float]
) -> MergedSample:
    name = str(record["merged_taxon"])
    if name not in coverage:
        raise ValueError(f"merged taxon {name!r} is missing from taxaBamMap coverage")
    source_taxa = record.get("source_taxa") or []
    if not isinstance(source_taxa, list) or not all(
        isinstance(item, str) for item in source_taxa
    ):
        raise ValueError(f"{name!r}: source_taxa must be a list of strings")
    return MergedSample(
        merged_taxon=name,
        population=str(record.get("population") or ""),
        ploidy_group=str(record.get("ploidy_group") or ""),
        ploidy_classified=attribute_value(record, "ploidy_classified"),
        evolution_classified=attribute_value(record, "evolution_classified"),
        depth=float(coverage[name]),
        source_taxa=tuple(source_taxa),
    )


def library_of(sample: MergedSample) -> str:
    """Assign exactly one selection library, explicit exclusions first."""
    name = sample.merged_taxon
    if name in AABBDD_LIBRARY_WRONG_PLOIDY:
        return "AABBDD"
    if name in AABB_LIBRARY_WRONG_PLOIDY:
        return "AABB"
    if sample.ploidy_group == PLOIDY_HEXAPLOID:
        return "AABBDD"
    if sample.population == "VMap3" and name.startswith(TETRAPLOID_PREFIXES):
        return "AABB"
    if name.startswith("A_"):
        return "outgroup_A"
    if name.startswith("S_"):
        return "outgroup_B"
    if sample.ploidy_group == PLOIDY_TAUSCHII:
        return "outgroup_D"
    raise ValueError(
        f"{name!r}: no selection library for population={sample.population!r}, "
        f"ploidy_group={sample.ploidy_group!r}"
    )


def _wrong_ploidy_detail(sample: MergedSample, library: str) -> str:
    return (
        f"explicit {library}-library exclusion; corrected ploidy "
        f"{sample.ploidy_group}; not reassigned"
    )


def decide_sample(sample: MergedSample, library: str) -> tuple[bool, str, str, str]:
    """Return ``(keep, selected_category, reason, detail)``."""
    name = sample.merged_taxon
    if library == "AABBDD":
        if name in AABBDD_LIBRARY_WRONG_PLOIDY:
            return False, "", "wrong_ploidy", _wrong_ploidy_detail(sample, library)
        if name == EXCLUDED_SAMPLE:
            return False, "", "excluded_sample", "CS_mp_2018_8X explicitly excluded"
        if sample.depth < MIN_DEPTH:
            return (
                False,
                "",
                "low_depth",
                f"Coverage-Of-All-Bams {sample.depth:.6g} < {MIN_DEPTH:g}",
            )
        return True, "core_hexaploid", "", ""
    if library == "AABB":
        if name in AABB_LIBRARY_WRONG_PLOIDY:
            return False, "", "wrong_ploidy", _wrong_ploidy_detail(sample, library)
        if sample.depth < MIN_DEPTH:
            return (
                False,
                "",
                "low_depth",
                f"Coverage-Of-All-Bams {sample.depth:.6g} < {MIN_DEPTH:g}",
            )
        if sample.ploidy_group != PLOIDY_TETRAPLOID:
            raise ValueError(
                f"{name!r}: AABB library entry has ploidy_group={sample.ploidy_group!r}"
            )
        return True, "core_tetraploid", "", ""
    if library == "outgroup_A":
        if sample.depth < MIN_DEPTH:
            return (
                False,
                "",
                "low_depth",
                f"Coverage-Of-All-Bams {sample.depth:.6g} < {MIN_DEPTH:g}",
            )
        if sample.evolution_classified in EINKORN_CLASSES:
            return True, "outgroup_A", "", ""
        if sample.evolution_classified == URARTU_CLASS:
            return (
                False,
                "",
                "urartu",
                "urartu excluded; A outgroup is wild+domesticated einkorn only",
            )
        raise ValueError(
            f"{name!r}: unexpected A_ evolution_classified="
            f"{sample.evolution_classified!r}"
        )
    if library == "outgroup_B":
        if sample.depth < MIN_DEPTH:
            return (
                False,
                "",
                "low_depth",
                f"Coverage-Of-All-Bams {sample.depth:.6g} < {MIN_DEPTH:g}",
            )
        if sample.ploidy_group != PLOIDY_SPELTOIDES:
            raise ValueError(
                f"{name!r}: S_ outgroup entry has ploidy_group={sample.ploidy_group!r}"
            )
        return True, "outgroup_B", "", ""
    if library == "outgroup_D":
        if sample.depth < MIN_DEPTH:
            return (
                False,
                "",
                "low_depth",
                f"Coverage-Of-All-Bams {sample.depth:.6g} < {MIN_DEPTH:g}",
            )
        if sample.evolution_classified == STRANGULATA_CLASS:
            return True, "outgroup_D", "", ""
        return (
            False,
            "",
            "not_L2",
            "evolution_classified is not strangulata (L2)",
        )
    raise ValueError(f"{name!r}: unknown library {library!r}")


def _audit_row(sample: MergedSample, library: str, reason: str, detail: str) -> dict[str, str]:
    return {
        "merged_taxon": sample.merged_taxon,
        "library": library,
        "population": sample.population,
        "ploidy_group": sample.ploidy_group,
        "ploidy_classified": sample.ploidy_classified,
        "evolution_classified": sample.evolution_classified,
        "depth": f"{sample.depth:.6g}",
        "n_sources": str(len(sample.source_taxa)),
        "source_taxa": ",".join(sample.source_taxa),
        "reason": reason,
        "detail": detail,
    }


def validate_selected_lists(
    lists: Mapping[str, Mapping[str, Sequence[str]]],
    samples: Mapping[str, MergedSample],
    *,
    explicit_exclusions: frozenset[str] = EXPLICIT_EXCLUSIONS,
) -> dict[str, Any]:
    """Validate missing IDs, duplicates, set relations and cross-group classes."""
    core = {sg: list(lists["core"][sg]) for sg in SUBGENOMES}
    outgroup = {sg: list(lists["outgroup"][sg]) for sg in SUBGENOMES}
    tree = {sg: list(lists["tree"][sg]) for sg in SUBGENOMES}

    id_sets: dict[tuple[str, str], set[str]] = {}
    for kind, table in (("core", core), ("outgroup", outgroup), ("tree", tree)):
        for sg in SUBGENOMES:
            id_sets[(kind, sg)] = set(table[sg])

    all_ids = set().union(*id_sets.values())
    missing = sorted(name for name in all_ids if name not in samples)
    if missing:
        raise ValueError(f"selected IDs missing from annotation: {missing[:10]}")

    duplicate_ids = sum(
        len(table[sg]) - len(set(table[sg]))
        for table in (core, outgroup, tree)
        for sg in SUBGENOMES
    )
    core_outgroup_overlap = sum(
        len(id_sets[("core", sg)] & id_sets[("outgroup", sg)]) for sg in SUBGENOMES
    )
    outgroup_pair_overlap = sum(
        len(id_sets[("outgroup", left)] & id_sets[("outgroup", right)])
        for left, right in (("A", "B"), ("A", "D"), ("B", "D"))
    )
    core_union = set().union(*(id_sets[("core", sg)] for sg in SUBGENOMES))
    outgroup_union = set().union(*(id_sets[("outgroup", sg)] for sg in SUBGENOMES))
    outgroup_vs_core_overlap = len(core_union & outgroup_union)

    tree_equals_core_plus_outgroup = all(
        sorted(id_sets[("core", sg)] | id_sets[("outgroup", sg)]) == tree[sg]
        for sg in SUBGENOMES
    )
    core_A_equals_core_B = id_sets[("core", "A")] == id_sets[("core", "B")]
    core_D_subset_core_A = id_sets[("core", "D")] <= id_sets[("core", "A")]

    core_A = id_sets[("core", "A")]
    core_B = id_sets[("core", "B")]
    core_D = id_sets[("core", "D")]
    a_tetraploid = {name for name in core_A if samples[name].ploidy_group == PLOIDY_TETRAPLOID}
    b_tetraploid = {name for name in core_B if samples[name].ploidy_group == PLOIDY_TETRAPLOID}
    a_hexaploid = {name for name in core_A if samples[name].ploidy_group == PLOIDY_HEXAPLOID}
    d_hexaploid = {name for name in core_D if samples[name].ploidy_group == PLOIDY_HEXAPLOID}
    core_A_minus_D_equals_tetraploid = (core_A - core_D) == a_tetraploid
    hexaploid_in_all_cores = a_hexaploid == d_hexaploid
    tetraploid_in_A_B_only = (
        a_tetraploid == b_tetraploid and not (a_tetraploid & core_D)
    )
    core_A_allowed = all(
        samples[name].ploidy_group in (PLOIDY_HEXAPLOID, PLOIDY_TETRAPLOID)
        for name in core_A
    )
    core_B_allowed = all(
        samples[name].ploidy_group in (PLOIDY_HEXAPLOID, PLOIDY_TETRAPLOID)
        for name in core_B
    )
    core_D_allowed = all(
        samples[name].ploidy_group == PLOIDY_HEXAPLOID for name in core_D
    )
    outgroup_A_is_einkorn = all(
        samples[name].evolution_classified in EINKORN_CLASSES
        for name in id_sets[("outgroup", "A")]
    )
    outgroup_B_is_S = all(name.startswith("S_") for name in id_sets[("outgroup", "B")])
    outgroup_D_is_L2 = all(
        samples[name].evolution_classified == STRANGULATA_CLASS
        for name in id_sets[("outgroup", "D")]
    )
    explicit_absent = not (set(explicit_exclusions) & (core_union | outgroup_union))

    checks: dict[str, Any] = {
        "selected_missing_annotation": len(missing),
        "output_duplicate_ids": duplicate_ids,
        "core_outgroup_overlap": core_outgroup_overlap,
        "outgroup_pair_overlap": outgroup_pair_overlap,
        "outgroup_vs_core_overlap": outgroup_vs_core_overlap,
        "tree_equals_core_plus_outgroup": tree_equals_core_plus_outgroup,
        "core_A_equals_core_B": core_A_equals_core_B,
        "core_D_subset_core_A": core_D_subset_core_A,
        "core_A_minus_D_equals_tetraploid": core_A_minus_D_equals_tetraploid,
        "hexaploid_in_all_cores": hexaploid_in_all_cores,
        "tetraploid_in_A_B_only": tetraploid_in_A_B_only,
        "core_A_allowed_ploidies": core_A_allowed,
        "core_B_allowed_ploidies": core_B_allowed,
        "core_D_only_hexaploid": core_D_allowed,
        "outgroup_A_is_einkorn": outgroup_A_is_einkorn,
        "outgroup_B_is_S": outgroup_B_is_S,
        "outgroup_D_is_L2": outgroup_D_is_L2,
        "explicit_18_absent": explicit_absent,
    }

    failures: list[str] = []
    if duplicate_ids:
        failures.append(f"duplicate IDs ({duplicate_ids})")
    if core_outgroup_overlap:
        failures.append(f"core/outgroup overlap ({core_outgroup_overlap})")
    if outgroup_pair_overlap:
        failures.append(f"outgroup pair overlap ({outgroup_pair_overlap})")
    if outgroup_vs_core_overlap:
        failures.append(f"outgroup/core overlap ({outgroup_vs_core_overlap})")
    for key in (
        "tree_equals_core_plus_outgroup",
        "core_A_equals_core_B",
        "core_D_subset_core_A",
        "core_A_minus_D_equals_tetraploid",
        "hexaploid_in_all_cores",
        "tetraploid_in_A_B_only",
        "core_A_allowed_ploidies",
        "core_B_allowed_ploidies",
        "core_D_only_hexaploid",
        "outgroup_A_is_einkorn",
        "outgroup_B_is_S",
        "outgroup_D_is_L2",
        "explicit_18_absent",
    ):
        if not checks[key]:
            failures.append(key)
    if failures:
        raise ValueError("selection checks failed: " + "; ".join(failures))
    return checks


def _verify_expected(summary: Mapping[str, Any], expected: Mapping[str, Any]) -> None:
    scalar_keys = (
        "input",
        "hexaploid",
        "tetraploid",
        "excluded_total",
    )
    for key in scalar_keys:
        if summary.get(key) != expected.get(key):
            raise ValueError(f"expected {key}={expected.get(key)!r}, got {summary.get(key)!r}")
    mapping_keys = (
        "libraries",
        "core",
        "outgroup",
        "tree",
        "wj_in_core",
        "tetraploid_prefixes",
        "reasons",
    )
    for key in mapping_keys:
        if summary.get(key) != expected.get(key):
            raise ValueError(f"expected {key}={expected.get(key)!r}, got {summary.get(key)!r}")


def build_sample_selection(
    records: Sequence[Mapping[str, Any]],
    coverage: Mapping[str, float],
    *,
    expected: Mapping[str, Any] | None = None,
) -> SampleSelection:
    """Classify all merged taxa and build core, outgroup and tree ID lists."""
    record_by_name: dict[str, Mapping[str, Any]] = {}
    for record in records:
        name = record.get("merged_taxon")
        if not isinstance(name, str) or not name:
            raise ValueError("germplasm record without merged_taxon")
        if name in record_by_name:
            raise ValueError(f"duplicate merged_taxon {name!r}")
        record_by_name[name] = record

    coverage_names = set(coverage)
    json_names = set(record_by_name)
    missing_from_map = sorted(json_names - coverage_names)
    extra_in_map = sorted(coverage_names - json_names)
    if missing_from_map or extra_in_map:
        raise ValueError(
            "taxaBamMap and germplasm IDs differ: "
            f"{len(missing_from_map)} missing from map, {len(extra_in_map)} extra in map"
        )

    for name in AABBDD_LIBRARY_WRONG_PLOIDY:
        if name not in record_by_name:
            raise ValueError(f"explicit AABBDD-library exclusion missing: {name!r}")
        sample = _sample_from_record(record_by_name[name], coverage)
        if sample.ploidy_group == PLOIDY_HEXAPLOID:
            raise ValueError(f"{name!r} is not wrong-ploidy for the AABBDD library")
    for name in AABB_LIBRARY_WRONG_PLOIDY:
        if name not in record_by_name:
            raise ValueError(f"explicit AABB-library exclusion missing: {name!r}")
        sample = _sample_from_record(record_by_name[name], coverage)
        if sample.ploidy_group == PLOIDY_TETRAPLOID:
            raise ValueError(f"{name!r} is not wrong-ploidy for the AABB library")
    if len(EXPLICIT_EXCLUSIONS) != 18:
        raise ValueError(f"expected 18 explicit exclusions, got {len(EXPLICIT_EXCLUSIONS)}")

    samples = {
        name: _sample_from_record(record, coverage)
        for name, record in sorted(record_by_name.items())
    }
    kept_by_category: dict[str, set[str]] = {
        "core_hexaploid": set(),
        "core_tetraploid": set(),
        "outgroup_A": set(),
        "outgroup_B": set(),
        "outgroup_D": set(),
    }
    audit_rows: list[dict[str, str]] = []
    library_by_name: dict[str, str] = {}
    for name, sample in samples.items():
        library = library_of(sample)
        library_by_name[name] = library
        keep, category, reason, detail = decide_sample(sample, library)
        if keep:
            kept_by_category[category].add(name)
        else:
            audit_rows.append(_audit_row(sample, library, reason, detail))

    hexaploid_ids = sorted(kept_by_category["core_hexaploid"])
    tetraploid_ids = sorted(kept_by_category["core_tetraploid"])
    core = {
        "A": sorted(set(hexaploid_ids) | set(tetraploid_ids)),
        "B": sorted(set(hexaploid_ids) | set(tetraploid_ids)),
        "D": list(hexaploid_ids),
    }
    outgroup = {sg: sorted(kept_by_category[f"outgroup_{sg}"]) for sg in SUBGENOMES}
    tree = {
        sg: sorted(set(core[sg]) | set(outgroup[sg])) for sg in SUBGENOMES
    }
    lists = {"core": core, "outgroup": outgroup, "tree": tree}

    checks = validate_selected_lists(lists, samples)
    checks["selected_missing_coverage"] = sum(
        1
        for table in (core, outgroup, tree)
        for sg in SUBGENOMES
        for name in table[sg]
        if name not in coverage
    )
    if checks["selected_missing_coverage"]:
        raise ValueError("selected IDs missing from taxaBamMap coverage")

    selected_union = set().union(
        *(set(core[sg]) for sg in SUBGENOMES),
        *(set(outgroup[sg]) for sg in SUBGENOMES),
    )
    checks["all_inputs_accounted"] = (
        len(selected_union) + len(audit_rows) == len(samples)
    )
    if not checks["all_inputs_accounted"]:
        raise ValueError("selected plus excluded counts do not cover the input")

    library_total = Counter(library_by_name.values())
    kept_by_library = Counter(
        library_by_name[name] for name in selected_union
    )
    library_summary = {
        library: {
            "total": int(library_total[library]),
            "kept": int(kept_by_library[library]),
            "excluded": int(library_total[library] - kept_by_library[library]),
        }
        for library in LIBRARY_ORDER
    }
    tetraploid_prefix_counts = {
        prefix: sum(1 for name in tetraploid_ids if name.startswith(prefix))
        for prefix in TETRAPLOID_PREFIXES
    }
    reason_counts = {reason: 0 for reason in REASON_ORDER}
    for row in audit_rows:
        reason_counts[row["reason"]] = reason_counts.get(row["reason"], 0) + 1

    summary: dict[str, Any] = {
        "input": len(samples),
        "libraries": library_summary,
        "core": {sg: len(core[sg]) for sg in SUBGENOMES},
        "outgroup": {sg: len(outgroup[sg]) for sg in SUBGENOMES},
        "tree": {sg: len(tree[sg]) for sg in SUBGENOMES},
        "wj_in_core": {
            sg: sum(1 for name in core[sg] if name.startswith("wj_"))
            for sg in SUBGENOMES
        },
        "hexaploid": len(hexaploid_ids),
        "tetraploid": len(tetraploid_ids),
        "tetraploid_prefixes": tetraploid_prefix_counts,
        "excluded_total": len(audit_rows),
        "reasons": reason_counts,
    }

    if expected is not None:
        _verify_expected(summary, expected)
        checks["expected_counts_verified"] = True
    else:
        checks["expected_counts_verified"] = False

    audit_rows.sort(key=lambda row: (row["library"], row["reason"], row["merged_taxon"]))
    return SampleSelection(
        lists=lists,
        audit_rows=tuple(audit_rows),
        summary=summary,
        checks=checks,
        samples=samples,
    )


def _id_file_bytes(ids: Sequence[str]) -> bytes:
    if not ids:
        return b""
    return ("\n".join(ids) + "\n").encode("utf-8")


def _tsv_bytes(columns: Sequence[str], rows: Sequence[Mapping[str, str]]) -> bytes:
    buffer = StringIO()
    writer = csv.DictWriter(
        buffer, fieldnames=list(columns), delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    for row in rows:
        writer.writerow(row)
    return buffer.getvalue().encode("utf-8")


def selection_rules() -> dict[str, Any]:
    """Describe the selection rules written to the manifest and dry-run report."""
    return {
        "hexaploid_library": (
            "AABBDD source library = corrected ploidy_group AABBDD records; the "
            "13 named wrong-ploidy records are audited as AABBDD-library "
            "exclusions and are never selected"
        ),
        "AABBDD_library_wrong_ploidy_exclusions": list(AABBDD_LIBRARY_WRONG_PLOIDY),
        "tetraploid_library": (
            "AABB source library = VMap3 merged records with merged-name "
            "prefixes AB_, DE, Du or WE; the 5 named wrong-ploidy records are "
            "audited as AABB-library exclusions and are never selected"
        ),
        "AABB_library_wrong_ploidy_exclusions": list(AABB_LIBRARY_WRONG_PLOIDY),
        "no_reassignment": True,
        "min_depth": MIN_DEPTH,
        "excluded_sample": EXCLUDED_SAMPLE,
        "outgroup_A": "A_ records classified wild einkorn or domesticated einkorn; urartu excluded",
        "outgroup_B": "S_ records (ploidy_group SS)",
        "outgroup_D": "corrected DD records classified strangulata (L2)",
        "library_definitions": {
            "AABBDD": (
                "AABBDD source library: corrected AABBDD plus the 13 named "
                "audit-only wrong-ploidy records"
            ),
            "AABB": (
                "AABB source library: VMap3 AB_/DE/Du/WE plus the 5 named "
                "audit-only wrong-ploidy records"
            ),
            "outgroup_A": "all A_ merged records",
            "outgroup_B": "all S_ merged records",
            "outgroup_D": "all corrected DD merged records",
        },
    }


def build_output_plan(
    selection: SampleSelection,
    *,
    run_dir: Path,
    taxa_map: Path,
    germplasm: Path,
    script_path: Path,
) -> dict[str, bytes]:
    """Build every output file in memory, including manifest and SHA256SUMS."""
    files: dict[str, bytes] = {}
    for sg in SUBGENOMES:
        for kind in ("core", "outgroup", "tree"):
            files[f"{sg}.{kind}.txt"] = _id_file_bytes(selection.lists[kind][sg])
    files["exclusion_audit.tsv"] = _tsv_bytes(AUDIT_COLUMNS, selection.audit_rows)

    base_hashes = {name: sha256_bytes(content) for name, content in sorted(files.items())}
    manifest = {
        "schema": "v1_phylo_samples.v1",
        "run_dir": str(run_dir),
        "output_dir": str(run_dir / "samples"),
        "script": {
            "path": str(script_path),
            "sha256": sha256_file(script_path),
        },
        "inputs": {
            "taxa_bam_map": {
                "path": str(taxa_map),
                "sha256": sha256_file(taxa_map),
            },
            "germplasm": {
                "path": str(germplasm),
                "sha256": sha256_file(germplasm),
            },
        },
        "selection_rules": selection_rules(),
        "site_policy_downstream": SITE_POLICY,
        "counts": selection.summary,
        "checks": selection.checks,
        "files": base_hashes,
    }
    manifest_bytes = (
        json.dumps(manifest, indent=2, sort_keys=True, ensure_ascii=False).encode("utf-8")
        + b"\n"
    )
    files["manifest.json"] = manifest_bytes

    hashed_names = sorted(name for name in files if name != "SHA256SUMS")
    checksum_lines = [
        f"{sha256_bytes(files[name])}  {name}\n" for name in hashed_names
    ]
    files["SHA256SUMS"] = "".join(checksum_lines).encode("utf-8")
    return files


def validate_run_dir(run_dir: str | Path) -> Path:
    """Require the canonical, owned, new/empty NNrun_v1_phylo directory."""
    path = Path(run_dir)
    if not path.is_absolute():
        raise ValueError("--run-dir must be an absolute path")
    if path.is_symlink():
        raise ValueError("--run-dir must not be a symlink")
    resolved = path.resolve(strict=True)
    if resolved != path:
        raise ValueError(f"--run-dir is not canonical: {path} -> {resolved}")
    if not resolved.is_dir():
        raise ValueError(f"--run-dir is not a directory: {resolved}")
    if not re.fullmatch(r"\d+run_v1_phylo", resolved.name):
        raise ValueError(f"--run-dir must be named NNrun_v1_phylo: {resolved.name!r}")
    owner = resolved.stat().st_uid
    if owner != os.getuid():
        raise ValueError(f"--run-dir owner {owner} != current uid {os.getuid()}")
    entries = list(resolved.iterdir())
    extra = [entry.name for entry in entries if entry.name != "samples"]
    if extra:
        raise ValueError(f"--run-dir must contain only samples/: {extra}")
    samples = resolved / "samples"
    if samples.exists():
        if samples.is_symlink() or not samples.is_dir():
            raise ValueError(f"samples must be a directory, not a link/file: {samples}")
        if any(samples.iterdir()):
            raise ValueError(f"samples is not empty; refusing to overwrite: {samples}")
    return resolved


def write_output_plan(plan: Mapping[str, bytes], samples_dir: Path) -> None:
    """Create samples/ and write each planned file without overwriting."""
    samples = Path(samples_dir)
    if samples.exists():
        if samples.is_symlink() or not samples.is_dir():
            raise ValueError(f"samples must be a directory: {samples}")
        if any(samples.iterdir()):
            raise ValueError(f"samples is not empty; refusing to overwrite: {samples}")
    else:
        os.mkdir(samples)
    for name in plan:
        target = samples / name
        if target.exists():
            raise FileExistsError(f"refusing to overwrite existing output: {target}")
    for name, content in plan.items():
        target = samples / name
        with target.open("xb") as handle:
            handle.write(content)


def _input_summary(taxa_map: Path, germplasm: Path) -> dict[str, Any]:
    return {
        "taxa_bam_map": {"path": str(taxa_map), "sha256": sha256_file(taxa_map)},
        "germplasm": {"path": str(germplasm), "sha256": sha256_file(germplasm)},
    }


def _report(
    *,
    status: str,
    selection: SampleSelection,
    run_dir: Path,
    script_path: Path,
    taxa_map: Path,
    germplasm: Path,
    plan: Mapping[str, bytes],
) -> dict[str, Any]:
    return {
        "status": status,
        "run_dir": str(run_dir),
        "output_dir": str(run_dir / "samples"),
        "source": {"path": str(script_path), "sha256": sha256_file(script_path)},
        "inputs": _input_summary(taxa_map, germplasm),
        "selection_rules": selection_rules(),
        "site_policy_downstream": SITE_POLICY,
        "counts": selection.summary,
        "checks": selection.checks,
        "outputs": {
            name: {"bytes": len(content), "sha256": sha256_bytes(content)}
            for name, content in sorted(plan.items())
        },
    }


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--run-dir",
        required=True,
        type=Path,
        help="Absolute new empty NNrun_v1_phylo directory; only samples/ is written.",
    )
    parser.add_argument("--taxa-map", type=Path, default=DEFAULT_TAXA_MAP)
    parser.add_argument("--germplasm", type=Path, default=DEFAULT_GERMPLASM)
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Validate and print the planned outputs without creating samples/.",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        run_dir = validate_run_dir(args.run_dir)
        taxa_map = Path(args.taxa_map).resolve(strict=True)
        germplasm = Path(args.germplasm).resolve(strict=True)
        coverage, records = load_inputs(taxa_map, germplasm)
        selection = build_sample_selection(
            records, coverage, expected=EXPECTED_V1_PHYLO
        )
        script_path = Path(__file__).resolve()
        plan = build_output_plan(
            selection,
            run_dir=run_dir,
            taxa_map=taxa_map,
            germplasm=germplasm,
            script_path=script_path,
        )
        status = "dry_run_ok" if args.dry_run else "written"
        if not args.dry_run:
            write_output_plan(plan, run_dir / "samples")
        report = _report(
            status=status,
            selection=selection,
            run_dir=run_dir,
            script_path=script_path,
            taxa_map=taxa_map,
            germplasm=germplasm,
            plan=plan,
        )
        print(json.dumps(report, indent=2, sort_keys=True, ensure_ascii=False))
        return 0
    except (ValueError, OSError, json.JSONDecodeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
