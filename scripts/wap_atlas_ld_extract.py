#!/usr/bin/env python3
"""Extract the common WAP SNP panel used by the unphased-dosage LD atlas.

Source genotypes are the pre-MAC ``v1_check_mac`` arm pfiles (PLINK2
chromosome codes 1-42).  For every arm this module keeps the fixed WAP
association panel, applies the contract filters, and rewrites PLINK arm
coordinates to linear RefSeq v1.0 chromosomes with ``infra.wheat.ref_v1``.
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
from pathlib import Path

_DEFAULT_REPO_SRC = Path(__file__).resolve().parents[1] / "src" / "python"
REPO_SRC = Path(os.environ.get("WAP_ATLAS_LD_SRC", str(_DEFAULT_REPO_SRC))).resolve()
if not REPO_SRC.is_dir():
    REPO_SRC = _DEFAULT_REPO_SRC
if str(REPO_SRC) not in sys.path:
    sys.path.insert(0, str(REPO_SRC))

from infra.wheat.ref_v1 import (  # noqa: E402
    get_ref_chromosome_length,
    get_ref_v1_chr_name,
    get_ref_v1_plink_chr_length,
    plink_chr_ids_for_ref_chrom,
    plink_segment_to_ref_position,
)

ATLAS_ARMS = tuple(range(1, 43))
EXPECTED_WAP_SAMPLES = 1993
MAF_MIN = 0.05
MAX_GENO = 0.1
ACGT_SINGLE = frozenset("ACGT")
BED_SNP_MAJOR_MAGIC = b"\x6c\x1b\x01"


def arm_label(arm: int) -> str:
    """Return the source-file label (``chr001``) for an arm number."""
    return f"chr{int(arm):03d}"


def atlas_chromosomes() -> tuple[str, ...]:
    """Return chr1A..chr7D in reference-scan order."""
    names: list[str] = []
    for arm in ATLAS_ARMS:
        name = get_ref_v1_chr_name(arm)
        if name not in names:
            names.append(name)
    return tuple(names)


def chromosome_arms(chrom: str) -> tuple[int, ...]:
    """Return the (first, second) arm numbers that make up one chromosome."""
    token = str(chrom)
    if token.startswith("chr"):
        token = token[3:]
    return tuple(int(item) for item in plink_chr_ids_for_ref_chrom(token))


def manifest_rows() -> list[dict[str, str | int]]:
    """Return the per-chromosome arm and ref_v1 length manifest."""
    rows: list[dict[str, str | int]] = []
    for chrom in atlas_chromosomes():
        rows.append(
            {
                "chrom": chrom,
                "arms": ",".join(str(arm) for arm in chromosome_arms(chrom)),
                "length_bp": get_ref_chromosome_length(chrom),
            }
        )
    return rows


def _is_acgt_snp(ref: str, alt: str) -> bool:
    return (
        len(ref) == 1
        and len(alt) == 1
        and ref in ACGT_SINGLE
        and alt in ACGT_SINGLE
    )


def read_keep_ids(path: str | Path) -> list[str]:
    """Return unique sample IDs from a PLINK2 ``#IID`` keep file in file order."""
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    if not lines or lines[0].strip() != "#IID":
        raise ValueError(f"{path}: expected a #IID header")
    ids: list[str] = []
    seen: set[str] = set()
    for line in lines[1:]:
        if not line.strip():
            continue
        iid = line.split("\t", 1)[0].strip()
        if not iid:
            raise ValueError(f"{path}: empty sample ID")
        if iid in seen:
            raise ValueError(f"{path}: duplicate sample ID {iid}")
        seen.add(iid)
        ids.append(iid)
    if not ids:
        raise ValueError(f"{path}: no sample IDs")
    return ids


def check_keep_count(
    keep_ids: list[str], expected: int | None = EXPECTED_WAP_SAMPLES
) -> None:
    """Require the fixed WAP panel size (1,993) unless explicitly disabled."""
    if expected is not None and len(keep_ids) != int(expected):
        raise ValueError(
            f"keep file has {len(keep_ids)} samples; expected {int(expected)}"
        )


def arm_offset(arm: int) -> int:
    """Return one arm's 0-based linear offset, checked against ref_v1 lengths."""
    arm = int(arm)
    expected = 0 if arm % 2 else get_ref_v1_plink_chr_length(arm - 1)
    mapped_chrom, first_ref_pos = plink_segment_to_ref_position(arm, 1)
    chrom = get_ref_v1_chr_name(arm)
    if mapped_chrom.removeprefix("chr") != chrom.removeprefix("chr"):
        raise ValueError(f"arm {arm}: ref_v1 maps to {mapped_chrom}, not {chrom}")
    if first_ref_pos - 1 != expected:
        raise ValueError(f"arm {arm}: ref_v1 offset {first_ref_pos - 1} != {expected}")
    arm_length = get_ref_v1_plink_chr_length(arm)
    chromosome_length = get_ref_chromosome_length(chrom)
    if expected + arm_length > chromosome_length:
        raise ValueError(
            f"arm {arm}: offset {expected} + length {arm_length} "
            f"exceeds {chrom} length"
        )
    if arm % 2 == 0 and expected + arm_length != chromosome_length:
        raise ValueError(
            f"arm {arm}: final arm end {expected + arm_length} "
            f"!= {chrom} length {chromosome_length}"
        )
    return expected


def recode_pvar_file(src_pvar: str | Path, dst_pvar: str | Path, arm: int) -> int:
    """Stream one arm pvar to whole-chromosome linear reference coordinates."""
    src = Path(src_pvar)
    dst = Path(dst_pvar)
    if dst.exists():
        raise FileExistsError(dst)
    arm = int(arm)
    ref_chrom = get_ref_v1_chr_name(arm)
    offset = arm_offset(arm)
    n = 0
    last_pos = 0
    with src.open("r", encoding="utf-8") as handle, dst.open("x", encoding="utf-8") as out:
        for line in handle:
            if line.startswith("#"):
                out.write(line)
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                raise ValueError(f"{src}: expected at least 5 pvar columns")
            chrom, pos_text, var_id, ref, alt = parts[:5]
            if chrom != str(int(arm)):
                raise ValueError(f"{src}: chromosome {chrom} does not match arm {arm}")
            if not _is_acgt_snp(ref, alt):
                raise ValueError(f"{src}: non-ACGT biallelic SNP at {var_id}: {ref}>{alt}")
            pos = int(pos_text)
            if pos < 1:
                raise ValueError(f"{src}: non-positive position at {var_id}")
            mapped_chrom, ref_pos = plink_segment_to_ref_position(arm, pos)
            if (
                mapped_chrom.removeprefix("chr") != ref_chrom.removeprefix("chr")
                or ref_pos != pos + offset
            ):
                raise ValueError(f"{src}: arm {arm} offset mismatch at {var_id}")
            if ref_pos <= last_pos:
                raise ValueError(
                    f"{src}: positions are not strictly increasing at {var_id}"
                )
            last_pos = ref_pos
            parts[0] = ref_chrom
            parts[1] = str(ref_pos)
            out.write("\t".join(parts) + "\n")
            n += 1
    return n


def build_extract_command(
    plink2: str | Path,
    source_prefix: str | Path,
    keep_path: str | Path,
    out_prefix: str | Path,
    *,
    threads: int,
    memory_mb: int,
) -> list[str]:
    """Build the PLINK2 command that extracts and filters one source arm."""
    return [
        str(plink2),
        "--pfile",
        str(source_prefix),
        "--keep",
        str(keep_path),
        "--indiv-sort",
        "f",
        str(keep_path),
        "--allow-extra-chr",
        "--snps-only",
        "just-acgt",
        "--max-alleles",
        "2",
        "--maf",
        f"{MAF_MIN}",
        "--geno",
        f"{MAX_GENO}",
        "--make-pgen",
        "pvar-cols=xheader",
        "--threads",
        str(int(threads)),
        "--memory",
        str(int(memory_mb)),
        "--out",
        str(out_prefix),
    ]


def build_merge_command(
    plink2: str | Path,
    merge_list: str | Path,
    keep_path: str | Path,
    out_prefix: str | Path,
    *,
    threads: int,
    memory_mb: int,
) -> list[str]:
    """Build the PLINK2 command that merges the two recoded arms of one chromosome."""
    return [
        str(plink2),
        "--pmerge-list",
        str(merge_list),
        "--indiv-sort",
        "f",
        str(keep_path),
        "--allow-extra-chr",
        "--make-bed",
        "--threads",
        str(int(threads)),
        "--memory",
        str(int(memory_mb)),
        "--out",
        str(out_prefix),
    ]


def read_psam_ids(path: str | Path) -> list[str]:
    """Return the IID column of a PLINK2 psam in file order."""
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    if not lines or not lines[0].startswith("#"):
        raise ValueError(f"{path}: expected a psam header")
    header = lines[0].lstrip("#").split("\t")
    if "IID" not in header:
        raise ValueError(f"{path}: psam header has no IID column")
    index = header.index("IID")
    return [line.split("\t")[index] for line in lines[1:] if line.strip()]


def validate_psam(prefix: str | Path, keep_ids: list[str]) -> None:
    """Require samples to be exactly the keep list in its original order."""
    psam = Path(str(prefix) + ".psam")
    ids = read_psam_ids(psam)
    if ids != list(keep_ids):
        raise ValueError(
            f"{psam}: {len(ids)} samples differ from the {len(keep_ids)}-sample keep order"
        )


def validate_chromosome_pvar(prefix: str | Path, chrom: str) -> int:
    """Check merged pvar order, alleles, and chromosome, returning variant count."""
    pvar = Path(str(prefix) + ".pvar")
    max_pos = get_ref_chromosome_length(chrom)
    n = 0
    last_pos = 0
    with pvar.open("r", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                raise ValueError(f"{pvar}: expected at least 5 pvar columns")
            this_chrom, pos_text, var_id, ref, alt = parts[:5]
            if this_chrom != chrom:
                raise ValueError(f"{pvar}: chromosome {this_chrom} != {chrom}")
            if not _is_acgt_snp(ref, alt):
                raise ValueError(f"{pvar}: non-ACGT biallelic SNP at {var_id}: {ref}>{alt}")
            pos = int(pos_text)
            if pos < 1 or pos > max_pos:
                raise ValueError(f"{pvar}: position {pos} outside {chrom} (1..{max_pos})")
            if pos <= last_pos:
                raise ValueError(
                    f"{pvar}: positions are not strictly increasing at {var_id}"
                )
            last_pos = pos
            n += 1
    return n


def count_bim_variants(prefix: str | Path) -> int:
    """Count non-empty BIM rows emitted by the merge."""
    bim = Path(str(prefix) + ".bim")
    return sum(1 for line in bim.read_text(encoding="utf-8").splitlines() if line.strip())


def validate_bed_package(
    prefix: str | Path,
    chrom: str,
    keep_ids: list[str],
    n_variants: int,
) -> None:
    """Validate the SNP-major BED+BIM+FAM handoff for the r2 engine."""
    bed = Path(str(prefix) + ".bed")
    bim = Path(str(prefix) + ".bim")
    fam = Path(str(prefix) + ".fam")
    max_pos = get_ref_chromosome_length(chrom)

    fam_lines = [line for line in fam.read_text(encoding="utf-8").splitlines() if line.strip()]
    fam_ids: list[str] = []
    for line in fam_lines:
        fields = line.split()
        if len(fields) < 2:
            raise ValueError(f"{fam}: malformed FAM row")
        fam_ids.append(fields[1])
    if fam_ids != list(keep_ids):
        raise ValueError(
            f"{fam}: {len(fam_ids)} FAM samples differ from the {len(keep_ids)}-sample keep order"
        )

    bim_n = 0
    last_pos = 0
    with bim.open("r", encoding="utf-8") as handle:
        for line in handle:
            if not line.strip():
                raise ValueError(f"{bim}: blank BIM line")
            parts = line.split()
            if len(parts) < 6:
                raise ValueError(f"{bim}: expected 6 BIM columns")
            this_chrom, var_id, _, pos_text, a1, a2 = parts[:6]
            if this_chrom != chrom:
                raise ValueError(f"{bim}: chromosome {this_chrom} != {chrom}")
            if not _is_acgt_snp(a1, a2) or a1 == a2:
                raise ValueError(f"{bim}: invalid biallelic SNP alleles at {var_id}")
            pos = int(pos_text)
            if pos < 1 or pos > max_pos:
                raise ValueError(f"{bim}: position {pos} outside {chrom} (1..{max_pos})")
            if pos <= last_pos:
                raise ValueError(f"{bim}: positions are not strictly increasing at {var_id}")
            last_pos = pos
            bim_n += 1
    if bim_n != int(n_variants):
        raise ValueError(f"{bim}: {bim_n} markers != {n_variants}")

    with bed.open("rb") as handle:
        magic = handle.read(3)
    if magic != BED_SNP_MAJOR_MAGIC:
        raise ValueError(f"{bed}: not SNP-major PLINK BED format")
    expected_size = 3 + int(n_variants) * ((len(keep_ids) + 3) // 4)
    actual_size = bed.stat().st_size
    if actual_size != expected_size:
        raise ValueError(
            f"{bed}: size {actual_size} != expected {expected_size} for "
            f"{n_variants} markers x {len(keep_ids)} samples"
        )


def _require_files(prefix: str | Path, extensions: tuple[str, ...]) -> None:
    for extension in extensions:
        path = Path(str(prefix) + extension)
        if not path.is_file():
            raise FileNotFoundError(path)


def run_command(command: list[str]) -> None:
    """Run a PLINK2 command and fail on a nonzero exit."""
    print("+ " + " ".join(command), flush=True)
    subprocess.run(command, check=True)


def extract_arm(
    plink2: str | Path,
    source_dir: str | Path,
    keep_path: str | Path,
    extract_dir: str | Path,
    arm: int,
    *,
    threads: int,
    memory_mb: int,
    expected_samples: int | None = EXPECTED_WAP_SAMPLES,
) -> dict[str, int | str]:
    """Extract, filter, and recode one arm; return a small manifest record."""
    arm = int(arm)
    label = arm_label(arm)
    keep_ids = read_keep_ids(keep_path)
    check_keep_count(keep_ids, expected_samples)
    source_prefix = Path(source_dir) / f"{label}.plink2"
    arm_dir = Path(extract_dir) / "arms" / label
    arm_dir.mkdir(parents=True, exist_ok=True)
    raw_prefix = arm_dir / f"{label}.raw.plink2"
    final_prefix = arm_dir / f"{label}.wap.plink2"

    _require_files(source_prefix, (".pgen", ".pvar", ".psam"))
    for prefix in (raw_prefix, final_prefix):
        for extension in (".pgen", ".pvar", ".psam"):
            path = Path(str(prefix) + extension)
            if path.exists():
                raise FileExistsError(path)

    run_command(
        build_extract_command(
            plink2,
            source_prefix,
            keep_path,
            raw_prefix,
            threads=threads,
            memory_mb=memory_mb,
        )
    )
    _require_files(raw_prefix, (".pgen", ".pvar", ".psam"))
    validate_psam(raw_prefix, keep_ids)
    n_variants = recode_pvar_file(
        Path(str(raw_prefix) + ".pvar"),
        Path(str(final_prefix) + ".pvar"),
        arm,
    )
    if n_variants == 0:
        raise ValueError(f"{source_prefix}: no variants passed the contract filters")
    os.link(Path(str(raw_prefix) + ".pgen"), Path(str(final_prefix) + ".pgen"))
    os.link(Path(str(raw_prefix) + ".psam"), Path(str(final_prefix) + ".psam"))
    validate_psam(final_prefix, keep_ids)
    return {
        "arm": arm,
        "chromosome": get_ref_v1_chr_name(arm),
        "samples": len(keep_ids),
        "variants": n_variants,
    }


def merge_chromosome(
    plink2: str | Path,
    extract_dir: str | Path,
    chrom: str,
    keep_path: str | Path,
    *,
    threads: int,
    memory_mb: int,
    expected_samples: int | None = EXPECTED_WAP_SAMPLES,
) -> dict[str, int | str]:
    """Merge the two recoded arms and validate the BED/BIM/FAM handoff."""
    keep_ids = read_keep_ids(keep_path)
    check_keep_count(keep_ids, expected_samples)
    arms = chromosome_arms(chrom)
    prefixes: list[Path] = []
    for arm in arms:
        label = arm_label(arm)
        prefix = Path(extract_dir) / "arms" / label / f"{label}.wap.plink2"
        _require_files(prefix, (".pgen", ".pvar", ".psam"))
        validate_psam(prefix, keep_ids)
        prefixes.append(prefix)

    out_dir = Path(extract_dir) / "chromosomes"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_prefix = out_dir / f"{chrom}.wap.plink2"
    for extension in (".pgen", ".pvar", ".psam", ".bed", ".bim", ".fam"):
        path = Path(str(out_prefix) + extension)
        if path.exists():
            raise FileExistsError(path)
    merge_list = Path(str(out_prefix) + ".merge_list.txt")
    if merge_list.exists():
        raise FileExistsError(merge_list)
    with merge_list.open("x", encoding="utf-8") as handle:
        for prefix in prefixes:
            handle.write(f"{prefix}\n")

    run_command(
        build_merge_command(
            plink2,
            merge_list,
            keep_path,
            out_prefix,
            threads=threads,
            memory_mb=memory_mb,
        )
    )
    _require_files(out_prefix, (".bed", ".bim", ".fam"))
    n_variants = count_bim_variants(out_prefix)
    if n_variants == 0:
        raise ValueError(f"{chrom}: merged bed has no variants")
    validate_bed_package(out_prefix, chrom, keep_ids, n_variants)
    return {
        "arms": ",".join(str(arm) for arm in arms),
        "chromosome": chrom,
        "samples": len(keep_ids),
        "variants": n_variants,
    }


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plink2", default="plink2")
    sub = parser.add_subparsers(dest="command", required=True)

    arm = sub.add_parser("extract-arm", help="extract and recode one source arm")
    arm.add_argument("--source-dir", required=True)
    arm.add_argument("--keep", required=True)
    arm.add_argument("--extract-dir", required=True)
    arm.add_argument("--arm", type=int, required=True, choices=ATLAS_ARMS)
    arm.add_argument("--threads", type=int, default=6)
    arm.add_argument("--memory-mb", type=int, default=24576)
    arm.add_argument("--expected-samples", type=int, default=EXPECTED_WAP_SAMPLES)

    chrom = sub.add_parser("merge-chromosome", help="merge and validate one chromosome")
    chrom.add_argument("--extract-dir", required=True)
    chrom.add_argument("--keep", required=True)
    chrom.add_argument("--chrom", required=True, choices=atlas_chromosomes())
    chrom.add_argument("--threads", type=int, default=8)
    chrom.add_argument("--memory-mb", type=int, default=65536)
    chrom.add_argument("--expected-samples", type=int, default=EXPECTED_WAP_SAMPLES)

    sub.add_parser("manifest", help="print the chromosome/arm/length manifest")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.command == "manifest":
        print("chrom\tarms\tlength_bp")
        for row in manifest_rows():
            print(f"{row['chrom']}\t{row['arms']}\t{row['length_bp']}")
        return 0
    if args.command == "extract-arm":
        record = extract_arm(
            args.plink2,
            args.source_dir,
            args.keep,
            args.extract_dir,
            args.arm,
            threads=args.threads,
            memory_mb=args.memory_mb,
            expected_samples=args.expected_samples,
        )
    else:
        record = merge_chromosome(
            args.plink2,
            args.extract_dir,
            args.chrom,
            args.keep,
            threads=args.threads,
            memory_mb=args.memory_mb,
            expected_samples=args.expected_samples,
        )
    print("\t".join(f"{key}={value}" for key, value in record.items()), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
