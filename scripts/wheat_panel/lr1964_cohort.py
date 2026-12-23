#!/usr/bin/env python3
"""Reproduce and read-only validate the 57run LR/CL cohort manifest.

This is the repository implementation of the generation logic retained as the
frozen snapshot ``cohort_v1/build_cohort.py``.  It reads only the 56run
coverage metadata and the 22 actual v4_filtered PLINK2 psam tables; no
``.pgen`` or ``.pvar`` file is opened.

The module never deletes, cleans, truncates or overwrites.  ``validate`` is
read-only.  ``materialize-new`` reproduces the frozen payload and its
``SHA256SUMS`` into a new directory by exclusive creation only; it does not
generate genotypes and must not be used to build in the existing run.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import os
import stat
import sys
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Mapping, Sequence


DEFAULT_RUN_ROOT = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/57run_wheat_lr1964"
)
DEFAULT_COHORT_DIR = DEFAULT_RUN_ROOT / "cohort_v1"
DEFAULT_SNAPSHOT = DEFAULT_COHORT_DIR / "build_cohort.py"
COVERAGE = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/"
    "56run_wheat_cp_stability/coverage_v1/v4_panel_coverage.tsv"
)
COVERAGE_README = COVERAGE.parent / "README.md"
PSAM_ROOT = Path(
    "/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v4_filtered"
)
SUBGENOMES = ("A", "B", "D")
CHROMS = [f"chr{i}{sg}" for sg in SUBGENOMES for i in range(1, 8)]
EXPECTED_TYPES = {"LR": 1964, "CL": 1576, "Other": 2164}
EXPECTED_TOTAL = 5704
EXPECTED_LR = 1964
EXPECTED_CL = 1576
GENERATION_SNAPSHOT_SHA256 = (
    "d8593a01b9a2155b09d200071f121ed55c7788b91e512c2b439601b040280b79"
)
GENERATED_FILE_ORDER = (
    "README.md",
    "chromosome_checks.tsv",
    "cl.ids",
    "cl.keep",
    "cohort_baseline.tsv",
    "cohort_baseline_summary.tsv",
    "input_provenance.tsv",
    "lr.ids",
    "lr.keep",
    "pair_denominators.tsv",
    "subgenome_checks.tsv",
)
SNAPSHOT_NAME = "build_cohort.py"
MANIFEST_NAME = "SHA256SUMS"

README_TEXT = """# 57run_wheat_lr1964 cohort_v1

Production LR/CL cohort manifest for the full landrace and modern-variety
panels, built from the 56run `coverage_v1` baseline and the actual
`v4_filtered` `.plink2.psam` tables.

## Frozen population

- 5,704 v4 samples: **1,964 LR**, **1,576 CL**, 2,164 Other.
- All 1,964 LR and 1,576 CL are present in A, B, and D and are common to the
  three subgenomes.
- The 21 chromosome psams are checked independently by subgenome, plus
  `chrUn` for the canonical ID order. Every checked membership and order test
  passed.
- `lr.ids` and `cl.ids` are one ID per line, no header, in fixed `chrUn` relative
  order. `lr.keep` and `cl.keep` are single-column `#IID` PLINK2 keep files.
- **No legacy protected, holdout, training, or target-role subtraction was
  applied.** All 1,964 LR and 1,576 CL retained. These are production lists,
  not an independent validation cohort; prior-use samples remain included.

## Files

- `cohort_baseline.tsv`: one row per 5,704 v4 samples, with chrUn rank, LR/CL
  rank, coverage membership and actual seven-psam membership.
- `cohort_baseline_summary.tsv`: aggregate counts by type and subgenome.
- `pair_denominators.tsv`: A/B/D pair denominators. Sample-pair columns are per
  genome; `*_pair_chromosome_units` multiply by the seven chromosomes in each
  subgenome. `LR_to_CL_directed_pairs` is the LR-donor -> CL-recipient
  projection denominator.
- `chromosome_checks.tsv`: per-chromosome membership and chrUn-order checks
  (includes a `chrUn` order-reference row).
- `subgenome_checks.tsv`: A/B/D independent aggregation of the chromosome
  checks.
- `input_provenance.tsv`: absolute input paths, byte sizes, and SHA-256.
- `SHA256SUMS`: SHA-256 for these outputs (excluding `SHA256SUMS` itself).

All 1,964 x 1,963 / 2 = 1,927,666 LR-LR unordered pairs, 1,576 x 1,575 / 2 =
1,241,100 CL-CL unordered pairs, and 1,964 x 1,576 = 3,095,264 directed
LR-to-CL projection pairs are counted for each subgenome independently. No
pair denominator is reduced by any earlier role.

## Limits

Only metadata, `.psam` tables and the coverage table were read. No `.pgen`,
`.pvar`, or genotype record was opened; no fineSTRUCTURE, hap-IBD, or
ChromoPainter job was run. The cohort is not an independent validation set and
does not support an independence or natural-accuracy claim.

Build command (single-core stats Python):

```bash
cd /data/home/tusr1/01projects/vmap4/22popstruct.genome/57run_wheat_lr1964
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \\
  /data/home/tusr1/miniconda3/envs/stats/bin/python -B \\
  /data/home/tusr1/01projects/vmap4/22popstruct.genome/57run_wheat_lr1964/cohort_v1/build_cohort.py
```
"""


class CohortError(RuntimeError):
    """Fail-closed input, path, or output validation error."""


def _fail(message: str) -> None:
    raise CohortError(message)


def _absolute(path: Path, label: str) -> Path:
    path = Path(path)
    if not path.is_absolute():
        _fail(f"{label} must be absolute: {path}")
    normalized = Path(os.path.abspath(os.fspath(path)))
    if normalized != path:
        _fail(f"{label} is not canonical: {path}")
    return path


def _reject_symlinks(path: Path, label: str) -> None:
    current = Path(path.anchor)
    for part in path.parts[1:]:
        current = current / part
        try:
            info = current.lstat()
        except FileNotFoundError:
            break
        if stat.S_ISLNK(info.st_mode):
            _fail(f"{label} has a symlink component: {current}")


def _owned_path(path: Path, label: str, *, directory: bool) -> Path:
    path = _absolute(path, label)
    _reject_symlinks(path, label)
    try:
        info = path.lstat()
    except FileNotFoundError as exc:
        raise CohortError(f"missing {label}: {path}") from exc
    wanted = stat.S_ISDIR if directory else stat.S_ISREG
    if not wanted(info.st_mode):
        kind = "directory" if directory else "file"
        _fail(f"{label} is not a regular {kind}: {path}")
    if info.st_uid != os.getuid():
        _fail(f"{label} owner uid {info.st_uid} != current uid {os.getuid()}: {path}")
    return path


def _owned_directory(path: Path, label: str) -> Path:
    return _owned_path(path, label, directory=True)


def _owned_file(path: Path, label: str) -> Path:
    return _owned_path(path, label, directory=False)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def read_psam(path: Path) -> list[str]:
    path = _owned_file(path, "psam")
    with path.open("r", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        if not header or header[0] != "#IID":
            _fail(f"{path}: header does not start with #IID")
        ids: list[str] = []
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if not fields or not fields[0]:
                _fail(f"{path}: empty IID record")
            ids.append(fields[0])
    if len(ids) != len(set(ids)):
        _fail(f"{path}: duplicate IID")
    return ids


def tsv_text(header: Sequence[str], rows: Sequence[Mapping[str, object]]) -> str:
    buffer = io.StringIO()
    writer = csv.writer(buffer, delimiter="\t", lineterminator="\n")
    writer.writerow(header)
    for row in rows:
        writer.writerow([row.get(column, "") for column in header])
    return buffer.getvalue()


def _is_true(value: str) -> bool:
    if value not in ("true", "false"):
        _fail(f"non-boolean coverage value: {value!r}")
    return value == "true"


@dataclass(frozen=True)
class RenderedCohort:
    files: Mapping[str, bytes]
    lr_count: int
    cl_count: int
    disjoint: bool
    subgenome_checks: tuple[Mapping[str, object], ...]


@dataclass(frozen=True)
class ValidationReport:
    run_root: Path
    cohort_dir: Path
    snapshot_sha256: str
    files: int
    manifest_entries: int
    lr_count: int
    cl_count: int
    disjoint: bool
    subgenome_checks: tuple[Mapping[str, object], ...]


def render_artifacts(run_root: Path = DEFAULT_RUN_ROOT) -> RenderedCohort:
    """Recompute the 11 cohort payload files in memory, without writing."""
    run_root = _owned_directory(run_root, "run root")
    coverage = _owned_file(COVERAGE, "coverage table")
    coverage_readme = _owned_file(COVERAGE_README, "coverage README")
    psam_root = _owned_directory(PSAM_ROOT, "psam root")

    with coverage.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        coverage_header = reader.fieldnames or []
        coverage_rows = list(reader)
    required = {"sample", "type", "in_A", "in_B", "in_D"}
    if not required.issubset(coverage_header):
        _fail(
            f"coverage table lacks required columns: {sorted(required - set(coverage_header))}"
        )
    if len(coverage_rows) != EXPECTED_TOTAL:
        _fail(f"coverage row count {len(coverage_rows)} != {EXPECTED_TOTAL}")
    coverage_ids = [row["sample"] for row in coverage_rows]
    if len(coverage_ids) != len(set(coverage_ids)):
        _fail("coverage table has duplicate sample IDs")
    type_counts = Counter(row["type"] for row in coverage_rows)
    if dict(type_counts) != EXPECTED_TYPES:
        _fail(f"coverage type counts {dict(type_counts)} != {EXPECTED_TYPES}")
    coverage_by_id = {row["sample"]: row for row in coverage_rows}
    coverage_set = set(coverage_ids)

    for row in coverage_rows:
        if row["type"] in ("LR", "CL"):
            if not all(_is_true(row[f"in_{sg}"]) for sg in SUBGENOMES):
                _fail(f"{row['sample']} LR/CL but not in all A/B/D")

    chr_un_ids = read_psam(psam_root / "chrUn.plink2.psam")
    if len(chr_un_ids) != EXPECTED_TOTAL or set(chr_un_ids) != coverage_set:
        _fail("chrUn psam does not contain exactly the 5704 coverage samples")
    lr_ids = [sample for sample in chr_un_ids if coverage_by_id[sample]["type"] == "LR"]
    cl_ids = [sample for sample in chr_un_ids if coverage_by_id[sample]["type"] == "CL"]
    if len(lr_ids) != EXPECTED_LR or len(cl_ids) != EXPECTED_CL:
        _fail(f"LR/CL counts are {len(lr_ids)}/{len(cl_ids)}")
    lr_set = set(lr_ids)
    cl_set = set(cl_ids)
    if not lr_set.isdisjoint(cl_set):
        _fail("LR and CL are not disjoint")
    lr_rank = {sample: rank for rank, sample in enumerate(lr_ids, 1)}
    cl_rank = {sample: rank for rank, sample in enumerate(cl_ids, 1)}
    chr_un_rank = {sample: rank for rank, sample in enumerate(chr_un_ids, 1)}
    chr_un_set = set(chr_un_ids)

    def check_row(
        chromosome: str,
        subgenome: str,
        role: str,
        ids: list[str],
        coverage_ids_for_unit: set[str],
    ) -> dict[str, object]:
        id_set = set(ids)
        unknown = id_set - coverage_set
        if unknown:
            _fail(f"{chromosome}: psam IDs absent from coverage: {sorted(unknown)}")
        lr_seq = [sample for sample in ids if coverage_by_id[sample]["type"] == "LR"]
        cl_seq = [sample for sample in ids if coverage_by_id[sample]["type"] == "CL"]
        other_count = sum(
            coverage_by_id[sample]["type"] == "Other" for sample in ids
        )
        return {
            "chromosome": chromosome,
            "subgenome": subgenome,
            "role": role,
            "psam_rows": len(ids),
            "coverage_rows": len(coverage_ids_for_unit),
            "psam_set_equals_coverage": id_set == coverage_ids_for_unit,
            "unique_iid": len(ids) == len(id_set),
            "LR_count": len(lr_seq),
            "CL_count": len(cl_seq),
            "Other_count": other_count,
            "LR_all_present": lr_set.issubset(id_set),
            "CL_all_present": cl_set.issubset(id_set),
            "LR_order_matches_chrUn": lr_seq == lr_ids,
            "CL_order_matches_chrUn": cl_seq == cl_ids,
            "LR_CL_disjoint": set(lr_seq).isdisjoint(cl_seq),
        }

    chr_un_check = check_row(
        "chrUn", "un", "order_reference", chr_un_ids, coverage_set
    )
    chromosome_checks = [chr_un_check]
    subgenome_checks: list[dict[str, object]] = []
    pair_rows: list[dict[str, object]] = []
    sg_intersections: dict[str, set[str]] = {}
    for sg in SUBGENOMES:
        coverage_sg_set = {
            row["sample"] for row in coverage_rows if _is_true(row[f"in_{sg}"])
        }
        psam_sets: list[set[str]] = []
        lr_order_ok: list[bool] = []
        cl_order_ok: list[bool] = []
        for chromosome in [f"chr{i}{sg}" for i in range(1, 8)]:
            ids = read_psam(psam_root / f"{chromosome}.plink2.psam")
            psam_sets.append(set(ids))
            check = check_row(chromosome, sg, "chromosome", ids, coverage_sg_set)
            chromosome_checks.append(check)
            lr_order_ok.append(bool(check["LR_order_matches_chrUn"]))
            cl_order_ok.append(bool(check["CL_order_matches_chrUn"]))
        common = set.intersection(*psam_sets)
        sg_intersections[sg] = common
        sg_lr = [sample for sample in lr_ids if sample in common]
        sg_cl = [sample for sample in cl_ids if sample in common]
        n_lr, n_cl = len(sg_lr), len(sg_cl)
        n_cohort = n_lr + n_cl
        all_sets_identical = len({frozenset(ids) for ids in psam_sets}) == 1
        all_sets_equal_coverage = all(ids == coverage_sg_set for ids in psam_sets)
        all_lr_present = all(lr_set.issubset(ids) for ids in psam_sets)
        all_cl_present = all(cl_set.issubset(ids) for ids in psam_sets)
        all_lr_order = all(lr_order_ok)
        all_cl_order = all(cl_order_ok)
        disjoint = set(sg_lr).isdisjoint(sg_cl)
        checks_pass = all(
            [
                len(psam_sets) == 7,
                all_sets_identical,
                all_sets_equal_coverage,
                all_lr_present,
                all_cl_present,
                all_lr_order,
                all_cl_order,
                disjoint,
                n_lr == EXPECTED_LR,
                n_cl == EXPECTED_CL,
            ]
        )
        subgenome_checks.append(
            {
                "subgenome": sg,
                "n_psams": len(psam_sets),
                "psam_rows_min": min(len(ids) for ids in psam_sets),
                "psam_rows_max": max(len(ids) for ids in psam_sets),
                "all_psam_sets_identical": all_sets_identical,
                "all_psam_sets_equal_coverage": all_sets_equal_coverage,
                "all_LR_present": all_lr_present,
                "all_CL_present": all_cl_present,
                "all_LR_order_matches_chrUn": all_lr_order,
                "all_CL_order_matches_chrUn": all_cl_order,
                "LR_CL_disjoint": disjoint,
                "n_LR": n_lr,
                "n_CL": n_cl,
                "n_cohort": n_cohort,
                "all_checks_pass": checks_pass,
            }
        )
        lr_lr = n_lr * (n_lr - 1) // 2
        cl_cl = n_cl * (n_cl - 1) // 2
        lr_cl_unordered = n_lr * n_cl
        lr_to_cl = n_lr * n_cl
        cohort_unordered = n_cohort * (n_cohort - 1) // 2
        cohort_directed = n_cohort * (n_cohort - 1)
        pair_rows.append(
            {
                "subgenome": sg,
                "chromosomes": 7,
                "n_LR": n_lr,
                "n_CL": n_cl,
                "n_cohort": n_cohort,
                "LR_LR_unordered_pairs": lr_lr,
                "CL_CL_unordered_pairs": cl_cl,
                "LR_CL_unordered_pairs": lr_cl_unordered,
                "LR_to_CL_directed_pairs": lr_to_cl,
                "cohort_unordered_pairs": cohort_unordered,
                "cohort_directed_pairs": cohort_directed,
                "LR_LR_pair_chromosome_units": lr_lr * 7,
                "CL_CL_pair_chromosome_units": cl_cl * 7,
                "LR_to_CL_pair_chromosome_units": lr_to_cl * 7,
                "cohort_pair_chromosome_units": cohort_unordered * 7,
            }
        )

    if not all(row["all_checks_pass"] for row in subgenome_checks):
        _fail("subgenome validation failed")
    if not all(
        all(
            bool(value)
            for key, value in row.items()
            if key
            not in {
                "chromosome",
                "subgenome",
                "role",
                "psam_rows",
                "coverage_rows",
                "LR_count",
                "CL_count",
                "Other_count",
            }
        )
        for row in chromosome_checks
    ):
        _fail("chromosome validation failed")
    if not all(
        row["LR_count"] == EXPECTED_LR
        and row["CL_count"] == EXPECTED_CL
        and row["LR_all_present"]
        and row["CL_all_present"]
        and row["LR_order_matches_chrUn"]
        and row["CL_order_matches_chrUn"]
        and row["LR_CL_disjoint"]
        for row in chromosome_checks
    ):
        _fail("chromosome LR/CL membership/order validation failed")

    baseline_rows: list[dict[str, object]] = []
    for sample in chr_un_ids:
        row = coverage_by_id[sample]
        baseline_rows.append(
            {
                "sample": sample,
                "type": row["type"],
                "chrUn_rank": chr_un_rank[sample],
                "lr_rank": lr_rank.get(sample, ""),
                "cl_rank": cl_rank.get(sample, ""),
                "in_chrUn": "true",
                "coverage_in_A": "true" if _is_true(row["in_A"]) else "false",
                "coverage_in_B": "true" if _is_true(row["in_B"]) else "false",
                "coverage_in_D": "true" if _is_true(row["in_D"]) else "false",
                "psam_A_7of7": "true" if sample in sg_intersections["A"] else "false",
                "psam_B_7of7": "true" if sample in sg_intersections["B"] else "false",
                "psam_D_7of7": "true" if sample in sg_intersections["D"] else "false",
            }
        )

    baseline_summary: list[dict[str, object]] = []
    groups = [
        ("LR", {"LR"}),
        ("CL", {"CL"}),
        ("Cohort_LR_CL", {"LR", "CL"}),
        ("Other", {"Other"}),
        ("All", {"LR", "CL", "Other"}),
    ]
    for label, members in groups:
        subset = [row for row in coverage_rows if row["type"] in members]
        baseline_summary.append(
            {
                "type": label,
                "n": len(subset),
                "in_chrUn": sum(row["sample"] in chr_un_set for row in subset),
                "coverage_in_A": sum(_is_true(row["in_A"]) for row in subset),
                "coverage_in_B": sum(_is_true(row["in_B"]) for row in subset),
                "coverage_in_D": sum(_is_true(row["in_D"]) for row in subset),
                "coverage_common_A_B_D": sum(
                    all(_is_true(row[f"in_{sg}"]) for sg in SUBGENOMES)
                    for row in subset
                ),
                "psam_7of7_A": sum(
                    row["sample"] in sg_intersections["A"] for row in subset
                ),
                "psam_7of7_B": sum(
                    row["sample"] in sg_intersections["B"] for row in subset
                ),
                "psam_7of7_D": sum(
                    row["sample"] in sg_intersections["D"] for row in subset
                ),
            }
        )

    input_rows: list[dict[str, object]] = []
    for role, path in (
        [("coverage_table", coverage), ("coverage_readme", coverage_readme)]
        + [
            ("order_reference_psam", psam_root / "chrUn.plink2.psam"),
        ]
        + [
            ("chromosome_psam", psam_root / f"{chromosome}.plink2.psam")
            for chromosome in CHROMS
        ]
    ):
        path = _owned_file(path, role)
        input_rows.append(
            {
                "role": role,
                "path": str(path),
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
            }
        )

    files = {
        "lr.ids": ("\n".join(lr_ids) + "\n").encode("utf-8"),
        "cl.ids": ("\n".join(cl_ids) + "\n").encode("utf-8"),
        "lr.keep": ("#IID\n" + "\n".join(lr_ids) + "\n").encode("utf-8"),
        "cl.keep": ("#IID\n" + "\n".join(cl_ids) + "\n").encode("utf-8"),
        "cohort_baseline.tsv": tsv_text(
            [
                "sample",
                "type",
                "chrUn_rank",
                "lr_rank",
                "cl_rank",
                "in_chrUn",
                "coverage_in_A",
                "coverage_in_B",
                "coverage_in_D",
                "psam_A_7of7",
                "psam_B_7of7",
                "psam_D_7of7",
            ],
            baseline_rows,
        ).encode("utf-8"),
        "cohort_baseline_summary.tsv": tsv_text(
            [
                "type",
                "n",
                "in_chrUn",
                "coverage_in_A",
                "coverage_in_B",
                "coverage_in_D",
                "coverage_common_A_B_D",
                "psam_7of7_A",
                "psam_7of7_B",
                "psam_7of7_D",
            ],
            baseline_summary,
        ).encode("utf-8"),
        "pair_denominators.tsv": tsv_text(
            [
                "subgenome",
                "chromosomes",
                "n_LR",
                "n_CL",
                "n_cohort",
                "LR_LR_unordered_pairs",
                "CL_CL_unordered_pairs",
                "LR_CL_unordered_pairs",
                "LR_to_CL_directed_pairs",
                "cohort_unordered_pairs",
                "cohort_directed_pairs",
                "LR_LR_pair_chromosome_units",
                "CL_CL_pair_chromosome_units",
                "LR_to_CL_pair_chromosome_units",
                "cohort_pair_chromosome_units",
            ],
            pair_rows,
        ).encode("utf-8"),
        "chromosome_checks.tsv": tsv_text(
            [
                "chromosome",
                "subgenome",
                "role",
                "psam_rows",
                "coverage_rows",
                "psam_set_equals_coverage",
                "unique_iid",
                "LR_count",
                "CL_count",
                "Other_count",
                "LR_all_present",
                "CL_all_present",
                "LR_order_matches_chrUn",
                "CL_order_matches_chrUn",
                "LR_CL_disjoint",
            ],
            chromosome_checks,
        ).encode("utf-8"),
        "subgenome_checks.tsv": tsv_text(
            [
                "subgenome",
                "n_psams",
                "psam_rows_min",
                "psam_rows_max",
                "all_psam_sets_identical",
                "all_psam_sets_equal_coverage",
                "all_LR_present",
                "all_CL_present",
                "all_LR_order_matches_chrUn",
                "all_CL_order_matches_chrUn",
                "LR_CL_disjoint",
                "n_LR",
                "n_CL",
                "n_cohort",
                "all_checks_pass",
            ],
            subgenome_checks,
        ).encode("utf-8"),
        "input_provenance.tsv": tsv_text(
            ["role", "path", "bytes", "sha256"], input_rows
        ).encode("utf-8"),
        "README.md": README_TEXT.encode("utf-8"),
    }
    return RenderedCohort(
        files={name: files[name] for name in GENERATED_FILE_ORDER},
        lr_count=len(lr_ids),
        cl_count=len(cl_ids),
        disjoint=lr_set.isdisjoint(cl_set),
        subgenome_checks=tuple(subgenome_checks),
    )


def _manifest_bytes(files: Mapping[str, bytes], snapshot_bytes: bytes) -> bytes:
    entries = dict(files)
    entries[SNAPSHOT_NAME] = snapshot_bytes
    names = sorted(entries)
    return "".join(
        f"{_sha256_bytes(entries[name])}  {name}\n" for name in names
    ).encode("utf-8")


def _load_snapshot(snapshot_path: Path) -> tuple[Path, bytes, str]:
    snapshot_path = _owned_file(snapshot_path, "generation snapshot")
    data = snapshot_path.read_bytes()
    digest = _sha256_bytes(data)
    if digest != GENERATION_SNAPSHOT_SHA256:
        _fail(
            "generation snapshot hash "
            f"{digest} != frozen {GENERATION_SNAPSHOT_SHA256}: {snapshot_path}"
        )
    return snapshot_path, data, digest


def validate_existing(
    run_root: Path = DEFAULT_RUN_ROOT,
    cohort_dir: Path | None = None,
) -> ValidationReport:
    """Validate every existing cohort artifact without writing anything."""
    run_root = _owned_directory(Path(run_root), "run root")
    if cohort_dir is None:
        cohort_dir = run_root / "cohort_v1"
    cohort_dir = _owned_directory(Path(cohort_dir), "cohort directory")
    snapshot_path, snapshot_bytes, snapshot_digest = _load_snapshot(
        cohort_dir / SNAPSHOT_NAME
    )

    rendered = render_artifacts(run_root)
    expected_entries = set(rendered.files) | {SNAPSHOT_NAME, MANIFEST_NAME}
    actual_entries = {path.name for path in cohort_dir.iterdir()}
    if actual_entries != expected_entries:
        _fail(
            "unexpected cohort entries: "
            f"missing={sorted(expected_entries - actual_entries)} "
            f"extra={sorted(actual_entries - expected_entries)}"
        )
    for name in GENERATED_FILE_ORDER:
        path = _owned_file(cohort_dir / name, f"cohort output {name}")
        actual = path.read_bytes()
        if actual != rendered.files[name]:
            _fail(f"cohort output differs from recomputed bytes: {path}")

    manifest_path = _owned_file(cohort_dir / MANIFEST_NAME, "cohort manifest")
    expected_manifest = _manifest_bytes(rendered.files, snapshot_bytes)
    if manifest_path.read_bytes() != expected_manifest:
        _fail(f"cohort manifest differs from expected: {manifest_path}")

    return ValidationReport(
        run_root=run_root,
        cohort_dir=cohort_dir,
        snapshot_sha256=snapshot_digest,
        files=len(expected_entries),
        manifest_entries=len(rendered.files) + 1,
        lr_count=rendered.lr_count,
        cl_count=rendered.cl_count,
        disjoint=rendered.disjoint,
        subgenome_checks=rendered.subgenome_checks,
    )


def _write_new_file(path: Path, data: bytes) -> None:
    flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL
    flags |= getattr(os, "O_CLOEXEC", 0)
    descriptor = os.open(path, flags, 0o600)
    with os.fdopen(descriptor, "wb") as handle:
        handle.write(data)


def materialize_new(
    target: Path,
    run_root: Path = DEFAULT_RUN_ROOT,
    snapshot_path: Path | None = None,
) -> dict[str, object]:
    """Write the frozen payload to an absent directory, without overwriting.

    The target directory must not exist.  Every file is created with
    O_CREAT|O_EXCL; no cleanup or rollback is performed on failure because
    deletion is outside this module's contract.
    """
    target = _absolute(Path(target), "target directory")
    run_root = _owned_directory(Path(run_root), "run root")
    if target.exists():
        _fail(f"target already exists; refusing to overwrite: {target}")
    _reject_symlinks(target, "target directory")
    _owned_directory(target.parent, "target parent")

    if snapshot_path is None:
        snapshot_path = run_root / "cohort_v1" / SNAPSHOT_NAME
    _, snapshot_bytes, snapshot_digest = _load_snapshot(Path(snapshot_path))
    rendered = render_artifacts(run_root)

    os.mkdir(target, 0o700)
    _write_new_file(target / SNAPSHOT_NAME, snapshot_bytes)
    for name in GENERATED_FILE_ORDER:
        _write_new_file(target / name, rendered.files[name])
    _write_new_file(target / MANIFEST_NAME, _manifest_bytes(rendered.files, snapshot_bytes))

    return {
        "target": target,
        "snapshot_sha256": snapshot_digest,
        "files": len(GENERATED_FILE_ORDER) + 2,
        "manifest_entries": len(GENERATED_FILE_ORDER) + 1,
        "lr_count": rendered.lr_count,
        "cl_count": rendered.cl_count,
    }


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)

    validate = subparsers.add_parser(
        "validate", help="read-only validate of an existing cohort directory"
    )
    validate.add_argument("--run-root", type=Path, default=DEFAULT_RUN_ROOT)
    validate.add_argument("--cohort-dir", type=Path, default=None)

    materialize = subparsers.add_parser(
        "materialize-new",
        help="exclusively create a new copy of the frozen artifact set",
    )
    materialize.add_argument("--run-root", type=Path, default=DEFAULT_RUN_ROOT)
    materialize.add_argument("--target", type=Path, required=True)
    materialize.add_argument("--snapshot", type=Path, default=None)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)
    try:
        if args.command == "validate":
            report = validate_existing(args.run_root, args.cohort_dir)
            print(f"validated {report.cohort_dir}")
            print(f"snapshot_sha256={report.snapshot_sha256}")
            print(
                f"files={report.files} manifest_entries={report.manifest_entries} "
                f"all_checks_pass=True"
            )
            print(
                f"LR={report.lr_count} CL={report.cl_count} "
                f"disjoint={report.disjoint}"
            )
            for row in report.subgenome_checks:
                print(
                    f"{row['subgenome']}: psam_rows={row['psam_rows_min']}/"
                    f"{row['psam_rows_max']} n={row['n_cohort']} "
                    f"checks={row['all_checks_pass']}"
                )
            return 0
        if args.command == "materialize-new":
            report = materialize_new(args.target, args.run_root, args.snapshot)
            print(f"materialized {report['target']}")
            print(f"snapshot_sha256={report['snapshot_sha256']}")
            print(
                f"files={report['files']} manifest_entries={report['manifest_entries']} "
                f"LR={report['lr_count']} CL={report['cl_count']}"
            )
            return 0
        _fail(f"unsupported command: {args.command}")
    except CohortError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
