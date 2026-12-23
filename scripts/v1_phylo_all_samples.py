#!/usr/bin/env python
"""Author the corrected V1_phylo all-sample panels from main_v1 psams.

The corrected design starts from every IID that is actually present in the
``main_v1`` per-arm PLINK2 psams, not from the old 58run lists.  All 45 arms
(14 A, 14 B, 14 D and 3 Others) must agree with the source-library membership
of the merged germplasm annotation: the A arms contain the AABBDD library,
the AABB library and the A_ records; the B arms contain the AABBDD library,
the AABB library and the S_ records; the D arms contain the AABBDD library and
the DD records; the Others arms contain every input sample.

Only three classes are removed: merged coverage below 1x, ``CS_mp_2018_8X``
and the 18 explicit original-library wrong-ploidy records.  The 13 wrong-ploidy
AABBDD-library records stay attributed to AABBDD and the 5 wrong-ploidy
AABB-library records stay attributed to AABB; corrected ploidy never reassigns
a record to another source library.  Urartu and every DD lineage are retained,
and diploids remain in the panels except for those five explicit AABB-library
records.  The old 58run, including its D_L1 tree-layer outputs, is historical
and is never read or modified here.

Each panel is the actual psam IID order minus those removals.  For A, B and D
the tree list is the whole panel; only rooting uses the ingroup/outgroup split:
A outgroup is the 60 einkorn records (31 urartu remain in the ingroup), B
outgroup is the 10 S_ records and D outgroup is the 359 pure L1-family DD
records (L2, the single L3 record D_0084 and the four L1/L2 mixed records stay
in the D ingroup).  Other samples use every panel member as a tree tip.

This authoring script writes only under ``<run>/samples``.  Site filtering
(PFILE under v1_phylo/), FASTA (fourdtv/) and trees are downstream steps and
are not run here.  Dry-run builds the complete plan in memory, reports every
SHA-256 and creates nothing.

Usage (full absolute run path; a new NNrun_v1_phylo_all directory)::

    python scripts/v1_phylo_all_samples.py \
        --run-dir /data/home/tusr1/01projects/vmap4/22popstruct.genome/59run_v1_phylo_all \
        --dry-run
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

for _thread_var in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ.setdefault(_thread_var, "1")
sys.dont_write_bytecode = True

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts import v1_phylo_d_samples as v1_d  # noqa: E402
from scripts import v1_phylo_samples as v1_samples  # noqa: E402

DEFAULT_MAIN_V1 = Path(
    "/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/main_v1"
)
DEFAULT_TAXA_MAP = v1_samples.DEFAULT_TAXA_MAP
DEFAULT_GERMPLASM = v1_samples.DEFAULT_GERMPLASM

PANEL_NAMES = ("A", "B", "D", "Others")
TREE_GROUPS = ("A", "B", "D")
A_ARM_NUMBERS = (1, 2, 7, 8, 13, 14, 19, 20, 25, 26, 31, 32, 37, 38)
B_ARM_NUMBERS = (3, 4, 9, 10, 15, 16, 21, 22, 27, 28, 33, 34, 39, 40)
D_ARM_NUMBERS = tuple(v1_d.D_ARM_NUMBERS)
OTHER_ARM_NUMBERS = (0, 43, 44)
ARM_NUMBERS_BY_PANEL: dict[str, tuple[int, ...]] = {
    "A": A_ARM_NUMBERS,
    "B": B_ARM_NUMBERS,
    "D": D_ARM_NUMBERS,
    "Others": OTHER_ARM_NUMBERS,
}
ARM_GROUP = {
    arm: group
    for group in PANEL_NAMES
    for arm in ARM_NUMBERS_BY_PANEL[group]
}
ALL_ARM_NUMBERS = tuple(sorted(ARM_GROUP))

LIBRARY_ORDER = ("AABBDD", "AABB", "outgroup_A", "outgroup_B", "outgroup_D")
PLOIDY_ORDER = ("AABBDD", "AABB", "AA", "SS", "DD")
REASON_ORDER = ("wrong_ploidy", "low_depth", "excluded_sample")
EXCLUSION_REASONS = frozenset(REASON_ORDER)
RETAINED_OLD_EXCLUSIONS = frozenset(("urartu", "not_L2"))
D_SPECIAL_INGROUP_IDS = ("D_0084",)
NON_DD_AA_SOURCE_LIBRARIES = frozenset(("AABBDD", "AABB", "outgroup_B"))

EXPECTED_PANELS_BY_LIBRARY: dict[str, frozenset[str]] = {
    "AABBDD": frozenset(("A", "B", "D", "Others")),
    "AABB": frozenset(("A", "B", "Others")),
    "outgroup_A": frozenset(("A", "Others")),
    "outgroup_B": frozenset(("B", "Others")),
    "outgroup_D": frozenset(("D", "Others")),
}

EXCLUDED_COLUMNS = ("sample", "depth", "source_library", "reason")
ALL_COLUMNS = (
    "sample",
    "depth",
    "source_library",
    "ploidy_group",
    "ploidy_classified",
    "evolution_classified",
    "ddLineage",
    "status",
    "A_role",
    "B_role",
    "D_role",
    "Others_role",
    "excluded_reason",
)

SITE_POLICY = {
    "source": "main_v1",
    "sample_scope": "whole-arm filtered panel; every group sample, outgroups included",
    "site_universe": "PopDep keep80",
    "mac_filter": {
        "minimum": 5,
        "recompute_on": "per-arm whole panel after sample removal",
        "genotypes": "raw valid GT counts; heterozygous genotypes still count",
        "do_not_use": "existing INFO/AC fields",
    },
    "indels": "removed",
    "excess_heterozygosity_filter": {
        "F": 0.6,
        "P": 1e-06,
        "decision": "drop if P < 1e-6; retain if P >= 1e-6",
        "scope": "per-arm whole panel including outgroups",
    },
    "outgroups": "included in genotype counts and site thresholds",
    "extra_filters": "no additional MAF or LD filter",
    "old_info": "not used",
}

FASTA_POLICY = {
    "scope": "every sample in the group panel (all tree tips, outgroups included)",
    "missing_or_heterozygous": "N",
    "min_non_N_fraction": 0.5,
    "alleles": "both REF and ALT observed as homozygotes",
    "tree_tips": "every sample in the group panel; no core-only tip set",
    "rooting_only": "ingroup/outgroup lists are used only for rooting",
}

ROOTING_POLICY = {
    "tree_tips": "every sample in the group panel; tree list equals panel",
    "A": {
        "outgroup": "einkorn records (wild einkorn or domesticated einkorn)",
        "ingroup": "all remaining A panel samples, including the 31 urartu records",
    },
    "B": {
        "outgroup": "S_ records",
        "ingroup": "all remaining B panel samples",
    },
    "D": {
        "outgroup": "only pure L1-family DD records by ddLineage",
        "ingroup": (
            "all remaining D panel samples, including L2, the L3 record "
            "D_0084 and the four L1/L2 mixed records"
        ),
    },
}

DOWNSTREAM_LAYOUT = {
    "samples": {"dir": "samples", "written_by": "this script"},
    "pfile": {
        "dir": "v1_phylo",
        "written_by": "downstream site filter",
        "note": "per-arm PFILEs",
    },
    "fasta": {
        "dir": "fourdtv",
        "written_by": "downstream 4DTv extraction",
        "note": "FASTA alignments",
    },
    "trees": {
        "dir": "trees",
        "written_by": "downstream tree builder",
        "note": "trees",
    },
}

EXPECTED_ALL: dict[str, Any] = {
    "input": 6211,
    "kept": 6156,
    "excluded_total": 55,
    "panels": {"A": 5548, "B": 5467, "D": 5634, "Others": 6156},
    "trees": {"A": 5548, "B": 5467, "D": 5634},
    "ingroup": {"A": 5488, "B": 5457, "D": 5275},
    "outgroup": {"A": 60, "B": 10, "D": 359},
    "arms": {
        "A": {"input": 5603, "kept": 5548, "excluded": 55},
        "B": {"input": 5522, "kept": 5467, "excluded": 55},
        "D": {"input": 5684, "kept": 5634, "excluded": 50},
        "Others": {"input": 6211, "kept": 6156, "excluded": 55},
    },
    "source_libraries": {
        "AABBDD": {"total": 5086, "kept": 5036, "excluded": 50},
        "AABB": {"total": 426, "kept": 421, "excluded": 5},
        "outgroup_A": {"total": 91, "kept": 91, "excluded": 0},
        "outgroup_B": {"total": 10, "kept": 10, "excluded": 0},
        "outgroup_D": {"total": 598, "kept": 598, "excluded": 0},
    },
    "ploidy_groups": {
        "AABBDD": {"total": 5073, "kept": 5036, "excluded": 37},
        "AABB": {"total": 434, "kept": 421, "excluded": 13},
        "AA": {"total": 96, "kept": 91, "excluded": 5},
        "SS": {"total": 10, "kept": 10, "excluded": 0},
        "DD": {"total": 598, "kept": 598, "excluded": 0},
    },
    "diploid": {"total": 704, "kept": 699, "excluded": 5},
    "dd": {
        "total": 598,
        "classes": {"L1": 359, "L2": 234, "L3": 1, "L1/L2": 4},
        "ingroup": 239,
        "outgroup": 359,
    },
    "urartu_in_ingroup": 31,
    "reasons": {"wrong_ploidy": 18, "low_depth": 36, "excluded_sample": 1},
    "excluded_sources": {
        "AABBDD": 50,
        "AABB": 5,
        "outgroup_A": 0,
        "outgroup_B": 0,
        "outgroup_D": 0,
    },
}


@dataclass(frozen=True)
class PsamArm:
    """One actual main_v1 psam and its validated IID order."""

    group: str
    arm: int
    path: Path
    sha256: str
    iids: tuple[str, ...]


@dataclass(frozen=True)
class AllSampleSelection:
    """Corrected all-sample panels, root roles, audit rows and checks."""

    samples: dict[str, v1_samples.MergedSample]
    source_library: dict[str, str]
    dd_lineage: dict[str, str]
    dd_family: dict[str, str]
    panels: dict[str, tuple[str, ...]]
    tree: dict[str, tuple[str, ...]]
    ingroup: dict[str, tuple[str, ...]]
    outgroup: dict[str, tuple[str, ...]]
    all_rows: tuple[dict[str, str], ...]
    excluded_rows: tuple[dict[str, str], ...]
    summary: dict[str, Any]
    checks: dict[str, Any]
    arms: tuple[PsamArm, ...]


def _format_depth(value: float) -> str:
    return f"{value:.6g}"


def _arm_layout(arms: Sequence[PsamArm]) -> dict[str, tuple[str, ...]]:
    """Validate the 45-arm layout and return one IID order per panel group."""
    if len(arms) != len(ALL_ARM_NUMBERS):
        raise ValueError(
            f"expected {len(ALL_ARM_NUMBERS)} main_v1 psam arms, got {len(arms)}"
        )
    if sorted(item.arm for item in arms) != list(ALL_ARM_NUMBERS):
        raise ValueError("main_v1 psam arm numbers do not match the 45-arm layout")
    order_by_group: dict[str, tuple[str, ...]] = {}
    for group in PANEL_NAMES:
        group_arms = sorted(
            (item for item in arms if item.group == group), key=lambda item: item.arm
        )
        expected_arms = ARM_NUMBERS_BY_PANEL[group]
        actual_arms = tuple(item.arm for item in group_arms)
        if actual_arms != expected_arms:
            raise ValueError(
                f"{group} arms mismatch: expected {expected_arms}, got {actual_arms}"
            )
        order = group_arms[0].iids
        for item in group_arms[1:]:
            if item.iids != order:
                raise ValueError(
                    f"{group} arms are not identical in IDs/order: "
                    f"{group_arms[0].path.name} and {item.path.name}"
                )
        order_by_group[group] = order
    union_all = set().union(*(set(order) for order in order_by_group.values()))
    if union_all != set(order_by_group["Others"]):
        raise ValueError("union of A/B/D/Others arm IIDs differs from the Others arms")
    return order_by_group


def load_psam_arms(main_v1: str | Path) -> tuple[PsamArm, ...]:
    """Read all 45 actual main_v1 psams and require the fixed arm layout."""
    directory = Path(main_v1)
    if not directory.is_dir():
        raise ValueError(f"main_v1 is not a directory: {directory}")
    expected_names = {
        f"chr{arm:03d}.plink2.psam" for arm in ALL_ARM_NUMBERS
    }
    present_names = {
        path.name
        for path in directory.glob("chr*.plink2.psam")
        if path.is_file()
    }
    missing = sorted(expected_names - present_names)
    extra = sorted(present_names - expected_names)
    if missing or extra:
        raise ValueError(
            f"{directory}: main_v1 psam layout differs; "
            f"missing={missing}, extra={extra}"
        )
    arms: list[PsamArm] = []
    for arm in ALL_ARM_NUMBERS:
        path = directory / f"chr{arm:03d}.plink2.psam"
        iids = v1_d._read_psam_iids(path)
        arms.append(
            PsamArm(
                group=ARM_GROUP[arm],
                arm=arm,
                path=path,
                sha256=v1_samples.sha256_file(path),
                iids=iids,
            )
        )
    _arm_layout(arms)
    return tuple(arms)


def _validate_explicit_exclusions(
    samples: Mapping[str, v1_samples.MergedSample],
    source_library: Mapping[str, str],
) -> None:
    """Validate the 13+5 original-library wrong-ploidy records and CS_mp."""
    wrong_aabbdd = tuple(v1_samples.AABBDD_LIBRARY_WRONG_PLOIDY)
    wrong_aabb = tuple(v1_samples.AABB_LIBRARY_WRONG_PLOIDY)
    if len(wrong_aabbdd) != 13 or len(wrong_aabb) != 5:
        raise ValueError("expected 13 AABBDD-library and 5 AABB-library wrong-ploidy IDs")
    if set(wrong_aabbdd) & set(wrong_aabb):
        raise ValueError("explicit wrong-ploidy ID lists overlap")
    for name in wrong_aabbdd:
        if name not in samples:
            raise ValueError(f"explicit AABBDD-library exclusion missing: {name!r}")
        if source_library[name] != "AABBDD":
            raise ValueError(
                f"explicit wrong-ploidy record {name!r} is not attributed to AABBDD"
            )
        if samples[name].ploidy_group != v1_samples.PLOIDY_TETRAPLOID:
            raise ValueError(
                f"{name!r} is not a corrected AABB record for the AABBDD library"
            )
    for name in wrong_aabb:
        if name not in samples:
            raise ValueError(f"explicit AABB-library exclusion missing: {name!r}")
        if source_library[name] != "AABB":
            raise ValueError(
                f"explicit wrong-ploidy record {name!r} is not attributed to AABB"
            )
        if samples[name].ploidy_group != v1_samples.PLOIDY_EINKORN:
            raise ValueError(
                f"{name!r} is not a corrected AA record for the AABB library"
            )
    excluded_sample = v1_samples.EXCLUDED_SAMPLE
    if excluded_sample not in samples or source_library[excluded_sample] != "AABBDD":
        raise ValueError(f"{excluded_sample!r} is missing from the AABBDD source library")


def _source_library_sets(
    samples: Mapping[str, v1_samples.MergedSample],
    source_library: Mapping[str, str],
) -> dict[str, set[str]]:
    by_library: dict[str, set[str]] = {library: set() for library in LIBRARY_ORDER}
    for name in samples:
        library = source_library[name]
        if library not in by_library:
            raise ValueError(f"{name!r}: unknown source library {library!r}")
        by_library[library].add(name)
    return by_library


def _build_dd_maps(
    record_by_name: Mapping[str, Mapping[str, Any]],
    coverage: Mapping[str, float],
    samples: Mapping[str, v1_samples.MergedSample],
) -> tuple[dict[str, str], dict[str, str]]:
    """Validate DD records through the reused D sample helper and group them."""
    dd_lineage: dict[str, str] = {}
    dd_family: dict[str, str] = {}
    for name, record in record_by_name.items():
        if samples[name].ploidy_group != v1_samples.PLOIDY_TAUSCHII:
            continue
        sample = v1_d._dd_sample_from_record(record, coverage)
        dd_lineage[name] = sample.dd_lineage
        dd_family[name] = sample.dd_family
    if not dd_family:
        raise ValueError("no DD records found in the merged germplasm annotation")

    unknown_families = sorted(set(dd_family.values()) - set(v1_d.DD_CLASS_ORDER))
    if unknown_families:
        raise ValueError(f"unknown DD coarse families: {unknown_families}")
    l3_ids = sorted(name for name, family in dd_family.items() if family == "L3")
    if l3_ids != sorted(D_SPECIAL_INGROUP_IDS):
        raise ValueError(
            f"expected L3 IDs {sorted(D_SPECIAL_INGROUP_IDS)}, got {l3_ids}"
        )
    mixed_ids = sorted(
        name for name, family in dd_family.items() if family == "L1/L2"
    )
    if set(mixed_ids) != set(v1_d.MIXED_INGROUP_IDS):
        raise ValueError(
            f"L1/L2 mixed IDs differ from the expected four: {mixed_ids}"
        )
    return dd_lineage, dd_family


def _exclusion_reasons(
    samples: Mapping[str, v1_samples.MergedSample],
    source_library: Mapping[str, str],
) -> dict[str, str]:
    """Apply the corrected removal rule through the old per-library decision helper.

    The old helper's urartu and not_L2 rejections are deliberately retained as
    candidates under the corrected design; only its wrong_ploidy, low_depth and
    excluded_sample reasons are removals.
    """
    excluded: dict[str, str] = {}
    for name, sample in samples.items():
        keep, _category, old_reason, _detail = v1_samples.decide_sample(
            sample, source_library[name]
        )
        if keep:
            continue
        if old_reason in EXCLUSION_REASONS:
            excluded[name] = old_reason
        elif old_reason not in RETAINED_OLD_EXCLUSIONS:
            raise ValueError(
                f"{name!r}: unexpected exclusion reason {old_reason!r}"
            )
    return excluded


def _root_roles(
    panels: Mapping[str, Sequence[str]],
    samples: Mapping[str, v1_samples.MergedSample],
    source_library: Mapping[str, str],
    dd_family: Mapping[str, str],
) -> tuple[dict[str, tuple[str, ...]], dict[str, tuple[str, ...]]]:
    ingroup: dict[str, tuple[str, ...]] = {}
    outgroup: dict[str, tuple[str, ...]] = {}
    for group in TREE_GROUPS:
        inside: list[str] = []
        outside: list[str] = []
        for name in panels[group]:
            sample = samples[name]
            is_outgroup = False
            if group == "A":
                if source_library[name] == "outgroup_A":
                    if sample.evolution_classified in v1_samples.EINKORN_CLASSES:
                        is_outgroup = True
                    elif sample.evolution_classified == v1_samples.URARTU_CLASS:
                        is_outgroup = False
                    else:
                        raise ValueError(
                            f"{name!r}: unexpected A_ evolution_classified="
                            f"{sample.evolution_classified!r}"
                        )
            elif group == "B":
                is_outgroup = source_library[name] == "outgroup_B"
            elif group == "D":
                is_outgroup = (
                    source_library[name] == "outgroup_D"
                    and dd_family.get(name) == v1_d.DD_OUTGROUP_FAMILY
                )
            if is_outgroup:
                outside.append(name)
            else:
                inside.append(name)
        ingroup[group] = tuple(inside)
        outgroup[group] = tuple(outside)
    return ingroup, outgroup


def _library_summary(
    mapping: Mapping[str, str], names: Sequence[str]
) -> dict[str, dict[str, int]]:
    total = Counter(mapping[name] for name in mapping)
    kept = Counter(mapping[name] for name in names)
    return {
        library: {
            "total": int(total[library]),
            "kept": int(kept[library]),
            "excluded": int(total[library] - kept[library]),
        }
        for library in LIBRARY_ORDER
    }


def _ploidy_summary(
    samples: Mapping[str, v1_samples.MergedSample], kept_ids: set[str]
) -> dict[str, dict[str, int]]:
    observed = sorted({sample.ploidy_group for sample in samples.values()})
    extra = sorted(set(observed) - set(PLOIDY_ORDER))
    if extra:
        raise ValueError(f"unexpected ploidy_group values: {extra}")
    total = Counter(sample.ploidy_group for sample in samples.values())
    kept = Counter(samples[name].ploidy_group for name in kept_ids)
    return {
        ploidy: {
            "total": int(total[ploidy]),
            "kept": int(kept[ploidy]),
            "excluded": int(total[ploidy] - kept[ploidy]),
        }
        for ploidy in PLOIDY_ORDER
    }


def _dd_class_summary(dd_family: Mapping[str, str]) -> dict[str, int]:
    counts = Counter(dd_family.values())
    return {label: int(counts[label]) for label in v1_d.DD_CLASS_ORDER}


def _selection_rules() -> dict[str, Any]:
    return {
        "base": (
            "actual IID rows of the 45 main_v1 chrNNN.plink2.psam files; the "
            "annotation, coverage and psam IID union must be identical"
        ),
        "arm_groups": {
            group: list(numbers) for group, numbers in ARM_NUMBERS_BY_PANEL.items()
        },
        "removed_only": [
            "merged coverage below 1x",
            v1_samples.EXCLUDED_SAMPLE,
            "the 18 explicit original-library wrong-ploidy IDs",
        ],
        "wrong_ploidy": {
            "AABBDD_library": list(v1_samples.AABBDD_LIBRARY_WRONG_PLOIDY),
            "AABB_library": list(v1_samples.AABB_LIBRARY_WRONG_PLOIDY),
            "attribution": (
                "records stay in their original source library; corrected ploidy "
                "never reassigns them to another library"
            ),
        },
        "no_reassignment": True,
        "retained_old_exclusions": [
            "urartu records stay in the A ingroup",
            "every DD lineage stays in the D panel; only pure L1 is D outgroup",
        ],
        "diploids": (
            "all AA/SS/DD samples are retained except the five explicit "
            "AABB-library wrong-ploidy records"
        ),
        "source_library_definitions": {
            "AABBDD": (
                "AABBDD source library: corrected AABBDD records plus the 13 "
                "named audit-only wrong-ploidy records"
            ),
            "AABB": (
                "AABB source library: VMap3 AB_/DE/Du/WE records plus the 5 "
                "named audit-only wrong-ploidy records"
            ),
            "outgroup_A": "all A_ merged records",
            "outgroup_B": "all S_ merged records",
            "outgroup_D": "all corrected DD merged records",
        },
        "history": (
            "the old 58run_v1_phylo directory, including the whole D_L1 tree-layer "
            "set, is historical; this script neither reads nor modifies it"
        ),
    }


def build_selection(
    records: Sequence[Mapping[str, Any]],
    coverage: Mapping[str, float],
    arms: Sequence[PsamArm],
    *,
    expected: Mapping[str, Any] | None = None,
) -> AllSampleSelection:
    """Build corrected panels, root roles and audit rows from actual psams."""
    order_by_group = _arm_layout(arms)

    record_by_name: dict[str, Mapping[str, Any]] = {}
    for record in records:
        name = record.get("merged_taxon")
        if not isinstance(name, str) or not name:
            raise ValueError("germplasm record without merged_taxon")
        if name in record_by_name:
            raise ValueError(f"duplicate merged_taxon {name!r}")
        record_by_name[name] = record
    if set(record_by_name) != set(coverage):
        raise ValueError("taxaBamMap and germplasm IDs differ")
    samples = {
        name: v1_samples._sample_from_record(record, coverage)
        for name, record in record_by_name.items()
    }
    psam_ids = set(order_by_group["Others"])
    if set(samples) != psam_ids:
        psam_only = sorted(psam_ids - set(samples))
        annotation_only = sorted(set(samples) - psam_ids)
        raise ValueError(
            "main_v1 psam IIDs differ from the annotation: "
            f"psam_only={psam_only[:5]} ({len(psam_only)}), "
            f"annotation_only={annotation_only[:5]} ({len(annotation_only)})"
        )

    source_library = {
        name: v1_samples.library_of(sample) for name, sample in samples.items()
    }
    _validate_explicit_exclusions(samples, source_library)
    dd_lineage, dd_family = _build_dd_maps(record_by_name, coverage, samples)
    excluded_reasons = _exclusion_reasons(samples, source_library)
    excluded_set = set(excluded_reasons)
    kept_ids = set(samples) - excluded_set

    for name in v1_samples.EXPLICIT_EXCLUSIONS:
        if excluded_reasons.get(name) != "wrong_ploidy":
            raise ValueError(f"explicit wrong-ploidy ID not excluded: {name!r}")
    if excluded_reasons.get(v1_samples.EXCLUDED_SAMPLE) != "excluded_sample":
        raise ValueError(
            f"{v1_samples.EXCLUDED_SAMPLE!r} is not excluded as excluded_sample"
        )
    low_depth_ids = {
        name for name, sample in samples.items() if sample.depth < v1_samples.MIN_DEPTH
    }
    if low_depth_ids - excluded_set:
        raise ValueError(
            f"below-1x samples not excluded: {sorted(low_depth_ids - excluded_set)[:5]}"
        )
    if any(
        samples[name].depth >= v1_samples.MIN_DEPTH
        for name, reason in excluded_reasons.items()
        if reason == "low_depth"
    ):
        raise ValueError("low_depth exclusion has coverage >= 1x")
    if any(samples[name].depth < v1_samples.MIN_DEPTH for name in kept_ids):
        raise ValueError("kept sample has coverage below 1x")

    diploid_ids = {
        name
        for name, sample in samples.items()
        if sample.ploidy_group in ("AA", "SS", "DD")
    }
    excluded_diploids = diploid_ids & excluded_set
    if excluded_diploids != set(v1_samples.AABB_LIBRARY_WRONG_PLOIDY):
        raise ValueError(
            "diploid retention differs from the five explicit AABB-library records: "
            f"excluded={sorted(excluded_diploids)}"
        )

    by_library = _source_library_sets(samples, source_library)
    expected_group_sets = {
        "A": (
            by_library["AABBDD"] | by_library["AABB"] | by_library["outgroup_A"]
        ),
        "B": (
            by_library["AABBDD"] | by_library["AABB"] | by_library["outgroup_B"]
        ),
        "D": by_library["AABBDD"] | by_library["outgroup_D"],
        "Others": set(samples),
    }
    for group in PANEL_NAMES:
        actual = set(order_by_group[group])
        expected_set = expected_group_sets[group]
        if actual != expected_set:
            raise ValueError(
                f"{group} arm ID set differs from its source-library union: "
                f"missing={sorted(expected_set - actual)[:5]} ({len(expected_set - actual)}), "
                f"extra={sorted(actual - expected_set)[:5]} ({len(actual - expected_set)})"
            )

    panels: dict[str, tuple[str, ...]] = {}
    for group in PANEL_NAMES:
        expected_kept = expected_group_sets[group] - excluded_set
        panel = tuple(
            name for name in order_by_group[group] if name not in excluded_set
        )
        if set(panel) != expected_kept:
            raise ValueError(
                f"{group} panel differs from arm IIDs minus the defined exclusions"
            )
        if len(panel) != len(set(panel)):
            raise ValueError(f"{group} panel contains duplicate IDs")
        panels[group] = panel
    panel_sets = {group: set(ids) for group, ids in panels.items()}
    if set().union(*panel_sets.values()) != kept_ids:
        raise ValueError("panels do not cover exactly the kept input IDs")

    ingroup, outgroup = _root_roles(
        panels, samples, source_library, dd_family
    )
    ingroup_sets = {group: set(ids) for group, ids in ingroup.items()}
    outgroup_sets = {group: set(ids) for group, ids in outgroup.items()}
    tree = {group: panels[group] for group in TREE_GROUPS}
    for group in TREE_GROUPS:
        if ingroup_sets[group] & outgroup_sets[group]:
            raise ValueError(f"{group} ingroup/outgroup overlap")
        if ingroup_sets[group] | outgroup_sets[group] != panel_sets[group]:
            raise ValueError(f"{group} ingroup/outgroup do not partition the panel")

    urartu_ids = {
        name
        for name, sample in samples.items()
        if sample.evolution_classified == v1_samples.URARTU_CLASS
    }
    if urartu_ids - ingroup_sets["A"]:
        raise ValueError(
            "urartu records outside the A ingroup: "
            f"{sorted(urartu_ids - ingroup_sets['A'])[:5]}"
        )
    if urartu_ids & outgroup_sets["A"]:
        raise ValueError("urartu record found in the A outgroup")
    if not all(
        samples[name].evolution_classified in v1_samples.EINKORN_CLASSES
        for name in outgroup_sets["A"]
    ):
        raise ValueError("A outgroup is not restricted to einkorn records")
    if not all(
        name.startswith("S_")
        and samples[name].ploidy_group == v1_samples.PLOIDY_SPELTOIDES
        for name in outgroup_sets["B"]
    ):
        raise ValueError("B outgroup is not restricted to S_ records")
    l1_ids = {
        name
        for name, family in dd_family.items()
        if family == v1_d.DD_OUTGROUP_FAMILY
    }
    if l1_ids != outgroup_sets["D"]:
        raise ValueError(
            "D outgroup is not exactly the pure L1-family DD set: "
            f"missing={sorted(l1_ids - outgroup_sets['D'])[:5]}, "
            f"extra={sorted(outgroup_sets['D'] - l1_ids)[:5]}"
        )
    dd_in_ingroup = {name for name in ingroup_sets["D"] if name in dd_family}
    if not all(
        dd_family[name] in v1_d.DD_INGROUP_FAMILIES for name in dd_in_ingroup
    ):
        raise ValueError("D ingroup contains a DD family outside L2/L3/L1-L2")
    if set(dd_family) != dd_in_ingroup | outgroup_sets["D"]:
        raise ValueError("not every DD record is accounted for in D surface lists")
    special_ids = set(v1_d.MIXED_INGROUP_IDS) | set(D_SPECIAL_INGROUP_IDS)
    if special_ids - ingroup_sets["D"]:
        raise ValueError(
            f"special D ingroup IDs are not all inside D ingroup: "
            f"{sorted(special_ids - ingroup_sets['D'])}"
        )

    excluded_rows_raw = []
    for name, reason in excluded_reasons.items():
        sample = samples[name]
        excluded_rows_raw.append(
            {
                "sample": name,
                "depth": _format_depth(sample.depth),
                "source_library": source_library[name],
                "reason": reason,
            }
        )
    excluded_rows_raw.sort(
        key=lambda row: (
            LIBRARY_ORDER.index(row["source_library"]),
            REASON_ORDER.index(row["reason"]),
            row["sample"],
        )
    )
    excluded_rows = tuple(excluded_rows_raw)

    all_rows_list: list[dict[str, str]] = []
    for name in order_by_group["Others"]:
        sample = samples[name]
        status = "excluded" if name in excluded_set else "kept"
        row = {
            "sample": name,
            "depth": _format_depth(sample.depth),
            "source_library": source_library[name],
            "ploidy_group": sample.ploidy_group,
            "ploidy_classified": sample.ploidy_classified,
            "evolution_classified": sample.evolution_classified,
            "ddLineage": dd_lineage.get(name, ""),
            "status": status,
            "A_role": "",
            "B_role": "",
            "D_role": "",
            "Others_role": "",
            "excluded_reason": excluded_reasons.get(name, ""),
        }
        if status == "kept":
            for group in TREE_GROUPS:
                if name in panel_sets[group]:
                    row[f"{group}_role"] = (
                        "outgroup"
                        if name in outgroup_sets[group]
                        else "ingroup"
                    )
            if name in panel_sets["Others"]:
                row["Others_role"] = "panel"
        all_rows_list.append(row)
    all_rows = tuple(all_rows_list)

    arm_summary = {}
    for group in PANEL_NAMES:
        input_ids = order_by_group[group]
        excluded_in_arm = sum(1 for name in input_ids if name in excluded_set)
        arm_summary[group] = {
            "input": len(input_ids),
            "kept": len(panels[group]),
            "excluded": excluded_in_arm,
        }

    ploidy_groups = _ploidy_summary(samples, kept_ids)
    diploid_total = len(diploid_ids)
    diploid_kept = len(kept_ids & diploid_ids)
    source_libraries = _library_summary(source_library, sorted(kept_ids))
    reasons = Counter(excluded_reasons.values())
    excluded_sources = Counter(
        source_library[name] for name in excluded_set
    )

    summary: dict[str, Any] = {
        "input": len(samples),
        "kept": len(kept_ids),
        "excluded_total": len(excluded_set),
        "panels": {group: len(panels[group]) for group in PANEL_NAMES},
        "trees": {group: len(tree[group]) for group in TREE_GROUPS},
        "ingroup": {group: len(ingroup[group]) for group in TREE_GROUPS},
        "outgroup": {group: len(outgroup[group]) for group in TREE_GROUPS},
        "arms": arm_summary,
        "source_libraries": source_libraries,
        "ploidy_groups": ploidy_groups,
        "diploid": {
            "total": diploid_total,
            "kept": diploid_kept,
            "excluded": diploid_total - diploid_kept,
        },
        "dd": {
            "total": len(dd_family),
            "classes": _dd_class_summary(dd_family),
            "ingroup": len(dd_in_ingroup),
            "outgroup": len(outgroup_sets["D"]),
        },
        "urartu_in_ingroup": len(urartu_ids & ingroup_sets["A"]),
        "reasons": {
            reason: int(reasons[reason]) for reason in REASON_ORDER
        },
        "excluded_sources": {
            library: int(excluded_sources[library]) for library in LIBRARY_ORDER
        },
    }

    partial_missing = {library: 0 for library in LIBRARY_ORDER}
    non_dd_aa_partial_missing = 0
    for name in samples:
        library = source_library[name]
        actual_membership = frozenset(
            group for group in PANEL_NAMES if name in panel_sets[group]
        )
        expected_membership = (
            frozenset()
            if name in excluded_set
            else EXPECTED_PANELS_BY_LIBRARY[library]
        )
        if actual_membership != expected_membership:
            partial_missing[library] += 1
            if library in NON_DD_AA_SOURCE_LIBRARIES:
                non_dd_aa_partial_missing += 1

    duplicate_ids = sum(
        len(table[group]) - len(set(table[group]))
        for table in (panels, tree, ingroup, outgroup)
        for group in table
    )
    checks: dict[str, Any] = {
        "psam_arm_count": len(arms),
        "psam_arm_groups": dict(
            Counter(item.group for item in arms)
        ),
        "psam_union_iids": len(psam_ids),
        "psam_union_equals_annotation": set(samples) == psam_ids,
        "psam_union_equals_others": set().union(
            *(set(order) for order in order_by_group.values())
        )
        == set(order_by_group["Others"]),
        "psam_group_ids_identical": True,
        "psam_group_orders_identical": True,
        "all_inputs_accounted": (
            set().union(*panel_sets.values()) | excluded_set == set(samples)
        ),
        "output_duplicate_ids": duplicate_ids,
        "ingroup_outgroup_overlap": {
            group: len(ingroup_sets[group] & outgroup_sets[group])
            for group in TREE_GROUPS
        },
        "tree_equals_panel": all(
            tree[group] == panels[group] for group in TREE_GROUPS
        ),
        "ingroup_equals_panel_minus_outgroup": all(
            ingroup_sets[group] == panel_sets[group] - outgroup_sets[group]
            for group in TREE_GROUPS
        ),
        "explicit_18_present": all(
            name in samples for name in v1_samples.EXPLICIT_EXCLUSIONS
        ),
        "explicit_18_source_libraries": all(
            source_library.get(name) == "AABBDD"
            for name in v1_samples.AABBDD_LIBRARY_WRONG_PLOIDY
        )
        and all(
            source_library.get(name) == "AABB"
            for name in v1_samples.AABB_LIBRARY_WRONG_PLOIDY
        ),
        "explicit_18_excluded": v1_samples.EXPLICIT_EXCLUSIONS <= excluded_set,
        "excluded_sample_excluded": v1_samples.EXCLUDED_SAMPLE in excluded_set,
        "kept_depth_all_ge_min": all(
            samples[name].depth >= v1_samples.MIN_DEPTH for name in kept_ids
        ),
        "low_depth_all_excluded": not (low_depth_ids - excluded_set),
        "no_hidden_removals": all(
            set(panels[group]) == expected_group_sets[group] - excluded_set
            for group in PANEL_NAMES
        ),
        "arm_sets_match_source_libraries": all(
            set(order_by_group[group]) == expected_group_sets[group]
            for group in PANEL_NAMES
        ),
        "partial_missing": partial_missing,
        "non_dd_aa_partial_missing": non_dd_aa_partial_missing,
        "wrong_ploidy_not_reassigned": True,
        "diploids_kept_except_explicit": (
            excluded_diploids == set(v1_samples.AABB_LIBRARY_WRONG_PLOIDY)
        ),
        "outgroup_A_einkorn": all(
            samples[name].evolution_classified in v1_samples.EINKORN_CLASSES
            for name in outgroup_sets["A"]
        ),
        "urartu_in_A_ingroup": urartu_ids <= ingroup_sets["A"],
        "outgroup_B_S": all(
            name.startswith("S_") for name in outgroup_sets["B"]
        ),
        "outgroup_D_pure_L1": l1_ids == outgroup_sets["D"],
        "dd_special_ids_in_ingroup": special_ids <= ingroup_sets["D"],
        "dd_all_accounted": (
            set(dd_family) == dd_in_ingroup | outgroup_sets["D"]
        ),
        "all_samples_rows": len(all_rows),
        "excluded_rows": len(excluded_rows),
        "expected_counts_verified": False,
    }

    failures: list[str] = []
    if checks["psam_arm_count"] != len(ALL_ARM_NUMBERS):
        failures.append("psam_arm_count")
    if not checks["psam_union_equals_annotation"]:
        failures.append("psam_union_equals_annotation")
    if not checks["psam_union_equals_others"]:
        failures.append("psam_union_equals_others")
    if not checks["all_inputs_accounted"]:
        failures.append("all_inputs_accounted")
    if checks["output_duplicate_ids"]:
        failures.append("output_duplicate_ids")
    if any(checks["ingroup_outgroup_overlap"].values()):
        failures.append("ingroup_outgroup_overlap")
    for key in (
        "tree_equals_panel",
        "ingroup_equals_panel_minus_outgroup",
        "explicit_18_present",
        "explicit_18_source_libraries",
        "explicit_18_excluded",
        "excluded_sample_excluded",
        "kept_depth_all_ge_min",
        "low_depth_all_excluded",
        "no_hidden_removals",
        "arm_sets_match_source_libraries",
        "wrong_ploidy_not_reassigned",
        "diploids_kept_except_explicit",
        "outgroup_A_einkorn",
        "urartu_in_A_ingroup",
        "outgroup_B_S",
        "outgroup_D_pure_L1",
        "dd_special_ids_in_ingroup",
        "dd_all_accounted",
    ):
        if not checks[key]:
            failures.append(key)
    if any(partial_missing.values()):
        failures.append(f"partial_missing={partial_missing}")
    if non_dd_aa_partial_missing:
        failures.append(
            f"non_dd_aa_partial_missing={non_dd_aa_partial_missing}"
        )
    if failures:
        raise ValueError("selection checks failed: " + "; ".join(failures))

    if expected is not None:
        if summary != expected:
            raise ValueError(
                f"expected counts differ: expected={expected}, got={summary}"
            )
        checks["expected_counts_verified"] = True

    return AllSampleSelection(
        samples=samples,
        source_library=source_library,
        dd_lineage=dd_lineage,
        dd_family=dd_family,
        panels=panels,
        tree=tree,
        ingroup=ingroup,
        outgroup=outgroup,
        all_rows=all_rows,
        excluded_rows=excluded_rows,
        summary=summary,
        checks=checks,
        arms=tuple(arms),
    )


def build_output_plan(
    selection: AllSampleSelection,
    *,
    run_dir: Path,
    main_v1: Path,
    taxa_map: Path,
    germplasm: Path,
    script_path: Path,
) -> dict[str, bytes]:
    """Build every output file in memory, including manifest and SHA256SUMS."""
    files: dict[str, bytes] = {}
    for group in PANEL_NAMES:
        files[f"{group}.panel.txt"] = v1_samples._id_file_bytes(
            selection.panels[group]
        )
    for group in TREE_GROUPS:
        files[f"{group}.tree.txt"] = v1_samples._id_file_bytes(
            selection.tree[group]
        )
        files[f"{group}.ingroup.txt"] = v1_samples._id_file_bytes(
            selection.ingroup[group]
        )
        files[f"{group}.outgroup.txt"] = v1_samples._id_file_bytes(
            selection.outgroup[group]
        )
    files["all_samples.tsv"] = v1_samples._tsv_bytes(
        ALL_COLUMNS, selection.all_rows
    )
    files["excluded.tsv"] = v1_samples._tsv_bytes(
        EXCLUDED_COLUMNS, selection.excluded_rows
    )
    base_hashes = {
        name: v1_samples.sha256_bytes(content)
        for name, content in sorted(files.items())
    }

    arm_entries = [
        {
            "arm": item.arm,
            "group": item.group,
            "file": item.path.name,
            "path": str(item.path),
            "rows": len(item.iids),
            "unique_iids": len(set(item.iids)),
            "sha256": item.sha256,
        }
        for item in sorted(selection.arms, key=lambda value: value.arm)
    ]
    manifest = {
        "schema": "v1_phylo_all_samples.v1",
        "run_dir": str(run_dir),
        "output_dir": str(run_dir / "samples"),
        "script": {
            "path": str(script_path),
            "sha256": v1_samples.sha256_file(script_path),
        },
        "inputs": {
            "taxa_bam_map": {
                "path": str(taxa_map),
                "sha256": v1_samples.sha256_file(taxa_map),
            },
            "germplasm": {
                "path": str(germplasm),
                "sha256": v1_samples.sha256_file(germplasm),
            },
            "main_v1": {
                "path": str(main_v1),
                "psam_count": len(arm_entries),
                "psams": arm_entries,
            },
        },
        "table_columns": {
            "all_samples.tsv": list(ALL_COLUMNS),
            "excluded.tsv": list(EXCLUDED_COLUMNS),
        },
        "selection_rules": _selection_rules(),
        "rooting_rules": ROOTING_POLICY,
        "site_policy_downstream": SITE_POLICY,
        "fasta_policy_downstream": FASTA_POLICY,
        "downstream_layout": DOWNSTREAM_LAYOUT,
        "counts": selection.summary,
        "checks": selection.checks,
        "files": base_hashes,
    }
    files["manifest.json"] = (
        json.dumps(manifest, indent=2, sort_keys=True, ensure_ascii=False).encode(
            "utf-8"
        )
        + b"\n"
    )

    hashed_names = sorted(name for name in files if name != "SHA256SUMS")
    checksum_lines = [
        f"{v1_samples.sha256_bytes(files[name])}  {name}\n"
        for name in hashed_names
    ]
    files["SHA256SUMS"] = "".join(checksum_lines).encode("utf-8")
    return files


def validate_run_dir(run_dir: str | Path) -> Path:
    """Require the canonical, owned, new NNrun_v1_phylo_all directory."""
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
    if not re.fullmatch(r"\d+run_v1_phylo_all", resolved.name):
        raise ValueError(
            f"--run-dir must be named NNrun_v1_phylo_all: {resolved.name!r}"
        )
    owner = resolved.stat().st_uid
    if owner != os.getuid():
        raise ValueError(f"--run-dir owner {owner} != current uid {os.getuid()}")
    entries = sorted(entry.name for entry in resolved.iterdir())
    extra = [name for name in entries if name != "samples"]
    if extra:
        raise ValueError(f"--run-dir must contain only samples/: {extra}")
    samples = resolved / "samples"
    if samples.exists():
        if samples.is_symlink() or not samples.is_dir():
            raise ValueError(f"samples must be a directory, not a link/file: {samples}")
        if any(samples.iterdir()):
            raise ValueError(f"samples is not empty; refusing to overwrite: {samples}")
    return resolved


def write_output_plan(plan: Mapping[str, bytes], run_dir: Path) -> None:
    """Create samples/ and write every planned file without overwriting."""
    v1_samples.write_output_plan(plan, Path(run_dir) / "samples")


def _report(
    *, status: str, run_dir: Path, plan: Mapping[str, bytes]
) -> dict[str, Any]:
    manifest = json.loads(plan["manifest.json"].decode("utf-8"))
    report = dict(manifest)
    report["status"] = status
    report["outputs"] = {
        name: {
            "bytes": len(content),
            "sha256": v1_samples.sha256_bytes(content),
        }
        for name, content in sorted(plan.items())
    }
    return report


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--run-dir",
        required=True,
        type=Path,
        help=(
            "Absolute existing NNrun_v1_phylo_all run root; only its samples/ "
            "directory is written."
        ),
    )
    parser.add_argument("--main-v1", type=Path, default=DEFAULT_MAIN_V1)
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
        main_v1 = Path(args.main_v1).resolve(strict=True)
        taxa_map = Path(args.taxa_map).resolve(strict=True)
        germplasm = Path(args.germplasm).resolve(strict=True)
        if not main_v1.is_dir():
            raise ValueError(f"--main-v1 is not a directory: {main_v1}")
        if not taxa_map.is_file():
            raise ValueError(f"--taxa-map is not a file: {taxa_map}")
        if not germplasm.is_file():
            raise ValueError(f"--germplasm is not a file: {germplasm}")
        arms = load_psam_arms(main_v1)
        coverage, records = v1_samples.load_inputs(taxa_map, germplasm)
        selection = build_selection(
            records, coverage, arms, expected=EXPECTED_ALL
        )
        script_path = Path(__file__).resolve()
        plan = build_output_plan(
            selection,
            run_dir=run_dir,
            main_v1=main_v1,
            taxa_map=taxa_map,
            germplasm=germplasm,
            script_path=script_path,
        )
        status = "dry_run_ok" if args.dry_run else "written"
        if not args.dry_run:
            write_output_plan(plan, run_dir)
        report = _report(status=status, run_dir=run_dir, plan=plan)
        print(json.dumps(report, indent=2, sort_keys=True, ensure_ascii=False))
        return 0
    except (ValueError, OSError, json.JSONDecodeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
