#!/usr/bin/env python3
"""Verify regular sampled BED trios, then run PLINK sample hardcall counts."""
import argparse
import json
import os
import re
import stat
import subprocess
from pathlib import Path


def regular(path):
    if not stat.S_ISREG(os.lstat(path).st_mode):
        raise ValueError(f"Not a regular file: {path}")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("plink")
    p.add_argument("--verify-only", action="store_true")
    args = p.parse_args()
    records, families = [], {}
    for number in range(1, 8):
        for sg in "ABD":
            chrom = f"chr{number}{sg}"
            prefix = args.source / f"{chrom}.random"
            bed, bim, fam, log = [Path(str(prefix) + s) for s in (".bed", ".bim", ".fam", ".log")]
            for path in (bed, bim, fam, log):
                regular(path)
            text = log.read_text()
            expected = f"--pfile /data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v4_filtered/{chrom}.plink2"
            options = {line.strip() for line in text.splitlines() if line.startswith("  --")}
            if not all(x in options for x in (expected, "--thin 0.001", "--seed 20261215", "--snps-only just-acgt", "--max-alleles 2")) or not re.search(r"^End time: .+", text, re.M):
                raise ValueError(f"Unverified provenance: {chrom}")
            samples = [line.split()[:2] for line in fam.read_text().splitlines()]
            ids = [row[1] for row in samples if len(row) == 2]
            if len(ids) != len(samples) or len(ids) != len(set(ids)):
                raise ValueError(f"Invalid or duplicate IID: {chrom}")
            family = [tuple(row) for row in samples]
            if sg in families and families[sg] != family:
                raise ValueError(f"Unstable FID/IID order in {sg}")
            families[sg] = family
            count = duplicate = non_acgt = 0
            previous = None
            first = last = max_gap = None
            with bim.open() as f:
                for line in f:
                    row = line.split()
                    if len(row) != 6 or row[0] != chrom:
                        raise ValueError(f"Invalid BIM row: {chrom}")
                    pos = int(row[3])
                    if previous is not None and pos < previous:
                        raise ValueError(f"Unsorted coordinates: {chrom}")
                    if previous == pos:
                        duplicate += 1
                    if any(a not in ("A", "C", "G", "T") for a in row[4:]):
                        non_acgt += 1
                    if previous is not None:
                        max_gap = max(max_gap or 0, pos - previous)
                    first = pos if first is None else first
                    previous = last = pos
                    count += 1
            with bed.open("rb") as f:
                if f.read(3) != b"\x6c\x1b\x01":
                    raise ValueError(f"Invalid SNP-major BED header: {chrom}")
            expected_bytes = 3 + ((len(ids) + 3) // 4) * count
            if bed.stat().st_size != expected_bytes:
                raise ValueError(f"BED byte count mismatch: {chrom}")
            if not re.search(rf"^{len(ids)} samples .* loaded from$", text, re.M) or not re.search(rf"^{count} variants remaining after main filters\.$", text, re.M):
                raise ValueError(f"Source log sample/marker mismatch: {chrom}")
            records.append({"chromosome": chrom, "prefix": str(prefix), "samples": len(ids), "markers": count,
                            "first_bp": first, "last_bp": last, "max_gap_bp": max_gap,
                            "duplicate_coordinate_records": duplicate, "non_acgt_allele_records": non_acgt,
                            "bed_bytes": expected_bytes})
    if args.verify_only:
        print(f"Verified {len(records)} regular chromosome trios and source logs")
        return
    for record in records:
        out = args.output / f"genomeqc_{record['chromosome']}"
        if list(args.output.glob(out.name + ".*")):
            raise FileExistsError(out)
    audit = args.output / "genomeqc_manifest.json"
    with audit.open("x") as f:
        json.dump(records, f, indent=2)
        f.write("\n")
    for record in records:
        out = args.output / f"genomeqc_{record['chromosome']}"
        subprocess.run([args.plink, "--bfile", record["prefix"], "--allow-extra-chr", "--sample-counts",
                        "cols=fid,hom,het,missing", "--missing", "--threads", "2", "--memory", "3000",
                        "--out", str(out)], check=True)


if __name__ == "__main__":
    main()
