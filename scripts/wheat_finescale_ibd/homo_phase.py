#!/usr/bin/env python3
"""Encode only fully homozygous complete GTs as phased without assigning het phase."""
import argparse
import csv
import gzip
import json
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("vcf", type=Path)
    p.add_argument("manifest", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--chrom", required=True)
    args = p.parse_args()
    report = Path(str(args.output) + ".qc.json")
    if any(x.exists() or x.is_symlink() for x in (args.output, report)):
        raise FileExistsError("Output exists")
    with args.manifest.open(newline="") as f:
        manifest = list(csv.DictReader(f, delimiter="\t"))
    expected = {r["sample"] for r in manifest}
    if len(expected) != 32 or len(manifest) != 32:
        raise ValueError("Expected 32 distinct samples")
    n = 0
    previous, chrom, ids = None, None, None
    with gzip.open(args.vcf, "rt") as inp, args.output.open("xb") as raw:
        with gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as out:
            for line in inp:
                if line.startswith("#CHROM"):
                    if ids is not None:
                        raise ValueError("Repeated VCF header")
                    ids = line.rstrip("\n").split("\t")[9:]
                    if len(ids) != 32 or len(set(ids)) != 32 or set(ids) != expected:
                        raise ValueError("VCF samples do not match manifest")
                if line.startswith("#"):
                    out.write(line.encode())
                    continue
                fields = line.rstrip("\n").split("\t")
                if ids is None or len(fields) != 41 or fields[3] not in "ACGT" or fields[4] not in "ACGT" or len(fields[3]) != 1 or len(fields[4]) != 1 or fields[3] == fields[4]:
                    raise ValueError("Invalid SNP or record width")
                if chrom is None:
                    chrom = fields[0]
                pos = int(fields[1])
                if fields[0] != args.chrom or fields[0] != chrom or previous is not None and pos <= previous:
                    raise ValueError("Chromosome mismatch or duplicate/unsorted positions")
                previous = pos
                gt_index = fields[8].split(":").index("GT")
                for j in range(9, len(fields)):
                    cell = fields[j].split(":")
                    if cell[gt_index] not in ("0/0", "1/1"):
                        raise ValueError("Unexpected missing, phased or heterozygous GT")
                    cell[gt_index] = cell[gt_index].replace("/", "|")
                    fields[j] = ":".join(cell)
                out.write(("\t".join(fields) + "\n").encode())
                n += 1
    if ids is None or n == 0:
        raise ValueError("Missing header or empty VCF")
    with report.open("x") as f:
        json.dump({"chromosome": chrom, "samples": 32, "records": n, "gt_policy": "called homozygotes only; separator change has no phase ambiguity"}, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
