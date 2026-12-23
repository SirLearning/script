#!/usr/bin/env python
"""Author the corrected V1_phylo D tree-layer sample lists.

The 58run D core stays the unchanged 5036 hexaploid list.  This script rebuilds
only the D outgroup/tree layer from the merged layer-2 germplasm annotation:

* DD outgroup: only coarse L1 family (L1/L1E/L1EX/L1EY/L1W).
* DD ingroup: coarse L2 and L3 families plus all four L1/L2 mixed records.
* D.ingroup.txt: 5036 existing core IDs + 239 DD in-group IDs = 5275.
* D.outgroup.txt: 359 DD L1-family IDs.
* D.tree.txt: 5634 IDs.
* The 37 D_0565-D_0601 new-download records remain in their L2 family.

The four L1/L2 mixed IDs are explicitly accepted in D.ingroup.txt per the
corrected D definition.  The merged ddLineage attribute is authoritative for
DD grouping; evolution_classified is recorded in the audit but does not drive
the tree-layer assignment.  The technical new_download batch label is not used
as a lineage class.

Writes only under D_L1/samples/ and never modifies the existing 58run/samples
or A/B lists.  Dry-run does not create D_L1 or any output file.

Usage (full absolute run path)::

    python scripts/v1_phylo_d_samples.py \
        --run-dir /data/home/tusr1/01projects/vmap4/22popstruct.genome/58run_v1_phylo \
        --dry-run
"""

from __future__ import annotations

import argparse
import importlib.util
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
):
    os.environ.setdefault(_thread_var, "1")
sys.dont_write_bytecode = True

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts import v1_phylo_samples as v1_samples  # noqa: E402


def _load_lineage_groups(module_name: str = "_v1_phylo_d_lineage_groups") -> Any:
    """Load the lineage module directly, avoiding optional genomics package imports."""
    source = (
        REPO_ROOT
        / "src"
        / "python"
        / "genetics"
        / "genomics"
        / "sample"
        / "lineage_groups.py"
    )
    if not source.is_file():
        raise RuntimeError(f"lineage_groups source not found: {source}")
    spec = importlib.util.spec_from_file_location(module_name, source)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load lineage_groups from {source}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module


_LINEAGE_GROUPS = _load_lineage_groups()
COARSE_MAP: Mapping[str, str] = _LINEAGE_GROUPS.COARSE_MAP
NEW_DOWNLOAD_TOKENS = _LINEAGE_GROUPS.NEW_DOWNLOAD_TOKENS

DEFAULT_RUN_DIR = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/58run_v1_phylo"
)
DEFAULT_MAIN_V1 = Path(
    "/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/main_v1"
)
D_L1_DIR = "D_L1"
D_ARM_NUMBERS = (5, 6, 11, 12, 17, 18, 23, 24, 29, 30, 35, 36, 41, 42)
MIXED_INGROUP_IDS = ("D_0341", "D_0368", "D_0394", "D_0549")
DD_CLASS_ORDER = ("L1", "L2", "L3", "L1/L2")
DD_INGROUP_FAMILIES = frozenset({"L2", "L3", "L1/L2"})
DD_OUTGROUP_FAMILY = "L1"

EXPECTED_D: dict[str, Any] = {
    "core": 5036,
    "dd_total": 598,
    "dd_classes": {"L1": 359, "L2": 234, "L3": 1, "L1/L2": 4},
    "dd_ingroup": 239,
    "dd_outgroup": 359,
    "ingroup": 5275,
    "outgroup": 359,
    "tree": 5634,
    "new_download": 37,
}

AUDIT_COLUMNS = (
    "merged_taxon",
    "ddLineage",
    "coarse_family",
    "group",
    "detail",
    "depth",
    "population",
    "ploidy_group",
    "ploidy_classified",
    "evolution_classified",
    "n_sources",
    "source_taxa",
    "n_bams",
    "bams",
    "new_download",
)


@dataclass(frozen=True)
class DdSample:
    """One merged DD record used by the corrected D tree-layer selection."""

    merged_taxon: str
    population: str
    ploidy_group: str
    ploidy_classified: str
    evolution_classified: str
    depth: float
    source_taxa: tuple[str, ...]
    dd_lineage: str
    dd_family: str
    bams: tuple[str, ...]


@dataclass(frozen=True)
class ExistingSamples:
    """Verified existing 58run/samples directory and its D core list."""

    samples_dir: Path
    sha256sums_path: Path
    sha256sums_sha256: str
    files: dict[str, str]
    extra_files: tuple[str, ...]
    core_ids: tuple[str, ...]


@dataclass(frozen=True)
class DdSelection:
    """Corrected D tree-layer ID lists, DD audit and verification checks."""

    lists: dict[str, list[str]]
    audit_rows: tuple[dict[str, str], ...]
    summary: dict[str, Any]
    checks: dict[str, Any]
    dd_samples: dict[str, DdSample]
    mixed_ids: tuple[str, ...]
    new_download_ids: tuple[str, ...]
    d_arm_ids: tuple[str, ...]


def verify_existing_samples(samples_dir: Path) -> ExistingSamples:
    """Verify every existing SHA256SUMS entry and read the sorted D.core list."""
    directory = Path(samples_dir)
    if directory.is_symlink() or not directory.is_dir():
        raise ValueError(f"existing samples must be a directory: {directory}")
    sums_path = directory / "SHA256SUMS"
    if not sums_path.is_file():
        raise ValueError(f"existing SHA256SUMS not found: {sums_path}")

    checksums: dict[str, str] = {}
    for line_number, line in enumerate(
        sums_path.read_text(encoding="utf-8").splitlines(), start=1
    ):
        if not line.strip():
            continue
        parts = line.split("  ", 1)
        if len(parts) != 2:
            raise ValueError(f"{sums_path}:{line_number}: malformed SHA256SUMS row")
        digest, name = parts
        if not re.fullmatch(r"[0-9a-f]{64}", digest):
            raise ValueError(f"{sums_path}:{line_number}: invalid sha256 digest")
        if not name or Path(name).name != name:
            raise ValueError(f"{sums_path}:{line_number}: invalid file name {name!r}")
        if name in checksums:
            raise ValueError(f"{sums_path}:{line_number}: duplicate file {name!r}")
        checksums[name] = digest
    if "D.core.txt" not in checksums:
        raise ValueError(f"{sums_path}: D.core.txt is not covered")

    for name, expected_digest in checksums.items():
        target = directory / name
        if not target.is_file():
            raise ValueError(f"existing sample file missing: {target}")
        actual_digest = v1_samples.sha256_file(target)
        if actual_digest != expected_digest:
            raise ValueError(
                f"existing sample SHA mismatch for {target}: "
                f"expected {expected_digest}, got {actual_digest}"
            )

    core_tokens = [
        line.strip()
        for line in (directory / "D.core.txt").read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    if not core_tokens:
        raise ValueError("existing D.core.txt is empty")
    if len(core_tokens) != len(set(core_tokens)):
        raise ValueError("existing D.core.txt contains duplicate IDs")
    if core_tokens != sorted(core_tokens):
        raise ValueError("existing D.core.txt is not lexicographically sorted")
    listed = set(checksums)
    extra_files = tuple(
        sorted(
            entry.name
            for entry in directory.iterdir()
            if entry.name not in listed and entry.name != "SHA256SUMS"
        )
    )
    return ExistingSamples(
        samples_dir=directory,
        sha256sums_path=sums_path,
        sha256sums_sha256=v1_samples.sha256_file(sums_path),
        files={name: checksums[name] for name in sorted(checksums)},
        extra_files=extra_files,
        core_ids=tuple(core_tokens),
    )


def _read_psam_iids(path: Path) -> tuple[str, ...]:
    """Read IID column values from a PLINK2 psam; require nonempty unique IDs."""
    source = Path(path)
    if not source.is_file():
        raise ValueError(f"psam not found: {source}")
    with source.open(encoding="utf-8") as handle:
        header_line = handle.readline()
        if not header_line:
            raise ValueError(f"{source}: empty psam")
        header_fields = [field.lstrip("#") for field in header_line.rstrip("\r\n").split("\t")]
        if "IID" not in header_fields:
            raise ValueError(f"{source}: psam header lacks IID")
        iid_index = header_fields.index("IID")
        ids: list[str] = []
        for line_number, line in enumerate(handle, start=2):
            if not line.strip():
                raise ValueError(f"{source}:{line_number}: blank psam row")
            fields = line.rstrip("\r\n").split("\t")
            if iid_index >= len(fields) or not fields[iid_index].strip():
                raise ValueError(f"{source}:{line_number}: empty psam IID")
            ids.append(fields[iid_index])
    if not ids:
        raise ValueError(f"{source}: psam has no sample rows")
    if len(ids) != len(set(ids)):
        raise ValueError(f"{source}: duplicate IID in psam")
    return tuple(ids)


def verify_d_arms(
    main_v1: Path,
    tree_ids: Sequence[str],
    d_arm_ids: Sequence[str],
) -> tuple[dict[str, Any], ...]:
    """Require all 14 D arms to equal the complete D-arm ID universe, uniquely.

    The D-arm universe is every AABBDD-library record (including the explicit
    wrong-ploidy and audit-excluded AABBDD-library records) plus every DD
    record.  The D tree IDs are the 5634 selected tree-layer IDs within that
    universe; the remaining universe IDs stay in the psams but are not in the
    tree lists.
    """
    directory = Path(main_v1)
    if directory.is_symlink() or not directory.is_dir():
        raise ValueError(f"main_v1 must be a directory: {directory}")
    tree = set(tree_ids)
    expected = set(d_arm_ids)
    if len(tree) != len(tree_ids):
        raise ValueError("D.tree contains duplicate IDs")
    if len(expected) != len(d_arm_ids):
        raise ValueError("expected D-arm universe contains duplicate IDs")
    if not tree <= expected:
        raise ValueError("D.tree contains IDs outside the expected D-arm universe")
    if len(D_ARM_NUMBERS) != 14:
        raise ValueError(f"expected 14 D arms, configured {len(D_ARM_NUMBERS)}")

    checks: list[dict[str, Any]] = []
    for arm_number in D_ARM_NUMBERS:
        psam = directory / f"chr{arm_number:03d}.plink2.psam"
        ids = _read_psam_iids(psam)
        present = set(ids)
        missing = sorted(expected - present)
        extra = sorted(present - expected)
        if missing or extra:
            raise ValueError(
                f"{psam}: D-arm ID set differs from expected "
                f"(missing={len(missing)} first={missing[:5]}, "
                f"extra={len(extra)} first={extra[:5]})"
            )
        missing_tree = sorted(tree - present)
        if missing_tree:
            raise ValueError(
                f"{psam}: missing {len(missing_tree)} D.tree IDs, "
                f"first {missing_tree[:5]}"
            )
        checks.append(
            {
                "arm": arm_number,
                "file": psam.name,
                "path": str(psam),
                "sha256": v1_samples.sha256_file(psam),
                "rows": len(ids),
                "unique_iids": len(present),
                "missing_expected": 0,
                "extra_outside_expected": 0,
                "missing_tree": 0,
                "extra_beyond_tree": len(present - tree),
            }
        )
    return tuple(checks)


def _dd_sample_from_record(
    record: Mapping[str, Any], coverage: Mapping[str, float]
) -> DdSample:
    base = v1_samples._sample_from_record(record, coverage)
    name = base.merged_taxon
    dd_lineage = v1_samples.attribute_value(record, "ddLineage")
    if dd_lineage not in COARSE_MAP:
        raise ValueError(f"{name!r}: unknown merged ddLineage {dd_lineage!r}")

    raw_bams = record.get("bams")
    if (
        not isinstance(raw_bams, list)
        or not raw_bams
        or not all(isinstance(item, str) and item for item in raw_bams)
    ):
        raise ValueError(f"{name!r}: bams must be a nonempty list of strings")
    if len(raw_bams) != len(set(raw_bams)):
        raise ValueError(f"{name!r}: duplicate BAM IDs in merged metadata")
    if record.get("bam_count") != len(raw_bams):
        raise ValueError(
            f"{name!r}: bam_count {record.get('bam_count')!r} != {len(raw_bams)} bams"
        )
    if set(raw_bams) != set(base.source_taxa):
        raise ValueError(f"{name!r}: merged bams do not match source_taxa")

    return DdSample(
        merged_taxon=name,
        population=base.population,
        ploidy_group=base.ploidy_group,
        ploidy_classified=base.ploidy_classified,
        evolution_classified=base.evolution_classified,
        depth=base.depth,
        source_taxa=base.source_taxa,
        dd_lineage=dd_lineage,
        dd_family=COARSE_MAP[dd_lineage],
        bams=tuple(raw_bams),
    )


def _audit_row(sample: DdSample, group: str, detail: str) -> dict[str, str]:
    return {
        "merged_taxon": sample.merged_taxon,
        "ddLineage": sample.dd_lineage,
        "coarse_family": sample.dd_family,
        "group": group,
        "detail": detail,
        "depth": f"{sample.depth:.6g}",
        "population": sample.population,
        "ploidy_group": sample.ploidy_group,
        "ploidy_classified": sample.ploidy_classified,
        "evolution_classified": sample.evolution_classified,
        "n_sources": str(len(sample.source_taxa)),
        "source_taxa": ",".join(sample.source_taxa),
        "n_bams": str(len(sample.bams)),
        "bams": ",".join(sample.bams),
        "new_download": "yes" if sample.merged_taxon in NEW_DOWNLOAD_TOKENS else "no",
    }


def build_d_selection(
    records: Sequence[Mapping[str, Any]],
    coverage: Mapping[str, float],
    core_ids: Sequence[str],
    *,
    expected: Mapping[str, Any] | None = None,
    mixed_ids: Sequence[str] | None = None,
    new_download_tokens: frozenset[str] | None = None,
) -> DdSelection:
    """Build corrected D ingroup/outgroup/tree lists and DD grouping audit."""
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
    if len(core_ids) != len(set(core_ids)) or list(core_ids) != sorted(core_ids):
        raise ValueError("existing D.core IDs must be unique and sorted")
    core_set = set(core_ids)
    missing_core = sorted(core_set - set(record_by_name))
    if missing_core:
        raise ValueError(f"existing D.core IDs missing from annotation: {missing_core[:5]}")

    kept_hexaploids = {
        name
        for name, record in record_by_name.items()
        if record.get("ploidy_group") == v1_samples.PLOIDY_HEXAPLOID
        and name != v1_samples.EXCLUDED_SAMPLE
        and name not in v1_samples.AABBDD_LIBRARY_WRONG_PLOIDY
        and coverage[name] >= v1_samples.MIN_DEPTH
    }
    if core_set != kept_hexaploids:
        raise ValueError(
            "existing D.core does not equal the kept hexaploid D list: "
            f"existing={len(core_set)}, kept={len(kept_hexaploids)}, "
            f"existing-only={sorted(core_set - kept_hexaploids)[:5]}, "
            f"kept-only={sorted(kept_hexaploids - core_set)[:5]}"
        )

    dd_samples: dict[str, DdSample] = {}
    for name, record in sorted(record_by_name.items()):
        if record.get("ploidy_group") != v1_samples.PLOIDY_TAUSCHII:
            continue
        sample = _dd_sample_from_record(record, coverage)
        if sample.depth < v1_samples.MIN_DEPTH:
            raise ValueError(
                f"{name!r}: DD depth {sample.depth} below {v1_samples.MIN_DEPTH}"
            )
        dd_samples[name] = sample
    if not dd_samples:
        raise ValueError("no DD records found in merged germplasm annotation")

    class_counts = Counter(sample.dd_family for sample in dd_samples.values())
    ingroup_dd = sorted(
        name for name, sample in dd_samples.items() if sample.dd_family in DD_INGROUP_FAMILIES
    )
    outgroup = sorted(
        name for name, sample in dd_samples.items() if sample.dd_family == DD_OUTGROUP_FAMILY
    )
    core_dd_overlap = sorted(core_set & set(dd_samples))
    if core_dd_overlap:
        raise ValueError(f"existing D.core overlaps DD IDs: {core_dd_overlap[:5]}")
    ingroup = sorted(core_set | set(ingroup_dd))
    tree = sorted(set(ingroup) | set(outgroup))

    d_arm_ids = tuple(
        sorted(
            name
            for name, record in record_by_name.items()
            if v1_samples.library_of(
                v1_samples._sample_from_record(record, coverage)
            )
            in ("AABBDD", "outgroup_D")
        )
    )
    if not set(tree) <= set(d_arm_ids):
        raise ValueError("D.tree contains IDs outside the D-arm universe")

    resolved_mixed_ids = tuple(MIXED_INGROUP_IDS if mixed_ids is None else mixed_ids)
    actual_mixed_ids = tuple(
        sorted(name for name, sample in dd_samples.items() if sample.dd_family == "L1/L2")
    )
    if set(actual_mixed_ids) != set(resolved_mixed_ids):
        raise ValueError(
            f"L1/L2 mixed IDs differ from the four accepted IDs: "
            f"actual={actual_mixed_ids}, expected={tuple(sorted(resolved_mixed_ids))}"
        )
    mixed_all_in_ingroup = set(actual_mixed_ids) <= set(ingroup_dd)
    if not mixed_all_in_ingroup:
        raise ValueError("not all L1/L2 mixed IDs are in D ingroup")

    resolved_tokens = frozenset(
        NEW_DOWNLOAD_TOKENS if new_download_tokens is None else new_download_tokens
    )
    missing_new_download = sorted(resolved_tokens - set(dd_samples))
    if missing_new_download:
        raise ValueError(
            f"new-download DD IDs missing from annotation: {missing_new_download[:5]}"
        )
    new_download_ids = tuple(sorted(resolved_tokens))
    new_download_classes = {
        dd_samples[name].dd_family for name in new_download_ids
    }
    if new_download_classes != {"L2"}:
        raise ValueError(
            f"new-download IDs must remain L2 family, got {sorted(new_download_classes)}"
        )
    new_download_all_in_ingroup = set(new_download_ids) <= set(ingroup_dd)
    if not new_download_all_in_ingroup:
        raise ValueError("not all new-download IDs are in D ingroup")

    audit_rows: list[dict[str, str]] = []
    for name, sample in sorted(dd_samples.items()):
        if sample.dd_family == "L1":
            group, detail = "outgroup", "pure L1 family; D outgroup"
        elif sample.dd_family == "L2":
            group, detail = "ingroup", "pure L2 family; D ingroup"
        elif sample.dd_family == "L3":
            group, detail = "ingroup", "L3; D ingroup"
        elif sample.dd_family == "L1/L2":
            group, detail = (
                "ingroup",
                "L1/L2 mixed; D ingroup by explicit user correction",
            )
        else:
            raise ValueError(f"{name!r}: unhandled DD family {sample.dd_family!r}")
        audit_rows.append(_audit_row(sample, group, detail))

    summary: dict[str, Any] = {
        "core": len(core_set),
        "dd_total": len(dd_samples),
        "dd_classes": {label: int(class_counts[label]) for label in DD_CLASS_ORDER},
        "dd_ingroup": len(ingroup_dd),
        "dd_outgroup": len(outgroup),
        "ingroup": len(ingroup),
        "outgroup": len(outgroup),
        "tree": len(tree),
        "new_download": len(new_download_ids),
    }
    checks: dict[str, Any] = {
        "core_matches_kept_hexaploids": True,
        "core_dd_overlap": 0,
        "dd_all_bams_consistent": True,
        "dd_all_depth_ge_min": True,
        "dd_accounted": len(ingroup_dd) + len(outgroup) == len(dd_samples),
        "mixed_ids_match_expected": True,
        "mixed_all_in_ingroup": mixed_all_in_ingroup,
        "new_download_all_l2": True,
        "new_download_all_in_ingroup": new_download_all_in_ingroup,
        "output_duplicate_ids": 0,
        "ingroup_outgroup_overlap": len(set(ingroup) & set(outgroup)),
        "d_arm_universe_contains_tree": set(tree) <= set(d_arm_ids),
        "tree_equals_ingroup_plus_outgroup": tree
        == sorted(set(ingroup) | set(outgroup)),
    }
    if not checks["dd_accounted"]:
        raise ValueError("not every DD record is assigned to ingroup or outgroup")
    if checks["ingroup_outgroup_overlap"]:
        raise ValueError("D ingroup and outgroup overlap")
    if not checks["tree_equals_ingroup_plus_outgroup"]:
        raise ValueError("D.tree is not the union of D.ingroup and D.outgroup")

    if expected is not None:
        if summary != expected:
            raise ValueError(f"expected counts differ: expected={expected}, got={summary}")
        checks["expected_counts_verified"] = True
    else:
        checks["expected_counts_verified"] = False

    return DdSelection(
        lists={"ingroup": ingroup, "outgroup": outgroup, "tree": tree},
        audit_rows=tuple(audit_rows),
        summary=summary,
        checks=checks,
        dd_samples=dd_samples,
        mixed_ids=actual_mixed_ids,
        new_download_ids=new_download_ids,
        d_arm_ids=d_arm_ids,
    )


def selection_rules(selection: DdSelection) -> dict[str, Any]:
    """Describe the D-only rules recorded in the manifest and dry-run report."""
    return {
        "dd_source": (
            "merged layer-2 germplasm annotation; each merged record's ddLineage "
            "attribute is authoritative"
        ),
        "dd_classification": (
            "exact ddLineage -> COARSE_MAP; evolution_classified is audited but "
            "does not drive D tree grouping"
        ),
        "dd_outgroup": (
            "only coarse L1 family (fine L1, L1E, L1EX, L1EY, L1W)"
        ),
        "dd_ingroup": (
            "coarse L2 and L3 families plus L1/L2 mixed; all four mixed IDs "
            "stay in D ingroup"
        ),
        "mixed_ingroup_ids": list(selection.mixed_ids),
        "new_download": (
            "D_0565-D_0601 technical batch stays in its L2 family; the batch "
            "label does not override ddLineage grouping"
        ),
        "new_download_ids": list(selection.new_download_ids),
        "existing_core": (
            "reuse unchanged existing 58run/samples/D.core.txt (5036 AABBDD); "
            "D core is not regenerated"
        ),
        "core_equivalence": (
            "existing D.core must equal the kept AABBDD records under merged "
            "annotation and coverage >= 1x, excluding CS_mp_2018_8X"
        ),
        "d_arm_check": (
            "all 14 D arms from main_v1 must equal the complete D-arm universe "
            "(all AABBDD-library records including audit-excluded/wrong-ploidy "
            "names plus all DD records), with every D.tree ID present and no "
            "duplicate IID"
        ),
        "output_scope": (
            "write only D_L1/samples/; refuse existing output; existing "
            "58run/samples and A/B lists are read-only inputs"
        ),
        "downstream_scope": (
            "v1_phylo main body and MAC/F/P thresholds still use D.core "
            "(5036); D.ingroup/D.outgroup are tree-layer lists only"
        ),
    }


def build_output_plan(
    selection: DdSelection,
    *,
    run_dir: Path,
    existing: ExistingSamples,
    arm_checks: Sequence[Mapping[str, Any]],
    main_v1: Path,
    taxa_map: Path,
    germplasm: Path,
    script_path: Path,
) -> dict[str, bytes]:
    """Build all D_L1 outputs in memory, with output hashes in the manifest."""
    files: dict[str, bytes] = {
        "D.ingroup.txt": v1_samples._id_file_bytes(selection.lists["ingroup"]),
        "D.outgroup.txt": v1_samples._id_file_bytes(selection.lists["outgroup"]),
        "D.tree.txt": v1_samples._id_file_bytes(selection.lists["tree"]),
        "DD_grouping_audit.tsv": v1_samples._tsv_bytes(
            AUDIT_COLUMNS, selection.audit_rows
        ),
    }
    base_hashes = {name: v1_samples.sha256_bytes(content) for name, content in sorted(files.items())}
    checks = dict(selection.checks)
    checks["existing_sample_hashes_match"] = True
    checks["existing_sample_files_checked"] = len(existing.files)
    checks["d_arm_count"] = len(arm_checks)
    checks["d_arm_expected_ids"] = len(selection.d_arm_ids)
    checks["d_arms_expected_complete"] = all(
        arm["missing_expected"] == 0 and arm["extra_outside_expected"] == 0
        for arm in arm_checks
    )
    checks["d_arms_tree_complete"] = all(
        arm["missing_tree"] == 0 for arm in arm_checks
    )
    checks["d_arm_iid_duplicates"] = 0

    manifest = {
        "schema": "v1_phylo_d_samples.v1",
        "run_dir": str(run_dir),
        "output_dir": str(run_dir / D_L1_DIR / "samples"),
        "existing_samples_dir": str(run_dir / "samples"),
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
            "existing_samples_sha256sums": {
                "path": str(existing.sha256sums_path),
                "sha256": existing.sha256sums_sha256,
            },
            "existing_D_core": {
                "path": str(run_dir / "samples" / "D.core.txt"),
                "sha256": existing.files["D.core.txt"],
                "count": len(existing.core_ids),
            },
            "existing_samples_files": existing.files,
        },
        "existing_samples": {
            "all_sha256_match": True,
            "checked_files": len(existing.files),
            "extra_unlisted_files": list(existing.extra_files),
            "D_core_used": "D.core.txt",
            "stale_D_files_verified_not_used": [
                name
                for name in ("D.outgroup.txt", "D.tree.txt")
                if name in existing.files
            ],
        },
        "selection_rules": selection_rules(selection),
        "site_policy_downstream": v1_samples.SITE_POLICY,
        "counts": selection.summary,
        "checks": checks,
        "d_arms": {
            "main_v1": str(main_v1),
            "expected_ids": len(selection.d_arm_ids),
            "count": len(arm_checks),
            "tree_ids": len(selection.lists["tree"]),
            "all_expected_present": True,
            "all_tree_present": True,
            "missing_expected": 0,
            "extra_outside_expected": 0,
            "duplicate_iids": 0,
            "arms": list(arm_checks),
        },
        "files": base_hashes,
    }
    files["manifest.json"] = (
        json.dumps(manifest, indent=2, sort_keys=True, ensure_ascii=False).encode(
            "utf-8"
        )
        + b"\n"
    )
    return files


def validate_run_dir(run_dir: Path) -> Path:
    """Require the canonical, owned, existing NNrun_v1_phylo run root."""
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
    return resolved


def validate_target(run_dir: Path) -> Path:
    """Allow only an absent or empty D_L1 container; never reuse its contents."""
    target = run_dir / D_L1_DIR
    if target.exists():
        if target.is_symlink() or not target.is_dir():
            raise ValueError(f"{target} must be a directory, not a link/file")
        if any(target.iterdir()):
            raise ValueError(f"{target} is not empty; refusing to overwrite")
    return target


def write_output_plan(plan: Mapping[str, bytes], run_dir: Path) -> None:
    """Create D_L1/samples and write every file exclusively, refusing overwrite."""
    target = validate_target(run_dir)
    if not target.exists():
        os.mkdir(target)
    v1_samples.write_output_plan(plan, target / "samples")


def _report(
    *, status: str, run_dir: Path, plan: Mapping[str, bytes]
) -> dict[str, Any]:
    manifest = json.loads(plan["manifest.json"].decode("utf-8"))
    report = dict(manifest)
    report["status"] = status
    report["outputs"] = {
        name: {"bytes": len(content), "sha256": v1_samples.sha256_bytes(content)}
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
            "Absolute existing NNrun_v1_phylo run root; outputs go only under "
            f"its {D_L1_DIR}/samples/"
        ),
    )
    parser.add_argument("--taxa-map", type=Path, default=v1_samples.DEFAULT_TAXA_MAP)
    parser.add_argument("--germplasm", type=Path, default=v1_samples.DEFAULT_GERMPLASM)
    parser.add_argument("--main-v1", type=Path, default=DEFAULT_MAIN_V1)
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Validate and print planned outputs without creating D_L1 or files.",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        run_dir = validate_run_dir(args.run_dir)
        validate_target(run_dir)
        existing = verify_existing_samples(run_dir / "samples")
        taxa_map = Path(args.taxa_map).resolve(strict=True)
        germplasm = Path(args.germplasm).resolve(strict=True)
        main_v1 = Path(args.main_v1).resolve(strict=True)
        if not taxa_map.is_file() or not germplasm.is_file():
            raise ValueError("taxa-map and germplasm must be files")
        coverage, records = v1_samples.load_inputs(taxa_map, germplasm)
        selection = build_d_selection(
            records,
            coverage,
            existing.core_ids,
            expected=EXPECTED_D,
            mixed_ids=MIXED_INGROUP_IDS,
        )
        arm_checks = verify_d_arms(
            main_v1, selection.lists["tree"], selection.d_arm_ids
        )
        script_path = Path(__file__).resolve()
        plan = build_output_plan(
            selection,
            run_dir=run_dir,
            existing=existing,
            arm_checks=arm_checks,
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
