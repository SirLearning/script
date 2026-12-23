#!/usr/bin/env python3
"""Summarize a diploid GT VCF without interpreting sharing as IBD."""

import argparse
import collections
import csv
import gzip
import json
import os


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("vcf", help="BGZF/gzip VCF to inspect")
    parser.add_argument("output_prefix", help="New output prefix; existing files are not replaced")
    args = parser.parse_args()
    paths = [args.output_prefix + suffix for suffix in (".samples.tsv", ".sites.tsv", ".summary.json", ".complete")]
    if any(os.path.lexists(path) for path in paths):
        raise FileExistsError("Output already exists; choose a new prefix")
    counts = collections.Counter()
    positions = set()
    sites = []
    sample_counts = None
    sample_ids = None
    with gzip.open(args.vcf, "rt") as handle:
        for line in handle:
            if line.startswith("##"):
                continue
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#CHROM"):
                if sample_ids is not None:
                    raise ValueError("Repeated VCF header")
                sample_ids = fields[9:]
                if not sample_ids or any(not x for x in sample_ids) or len(sample_ids) != len(set(sample_ids)):
                    raise ValueError("Empty or duplicate sample IDs")
                sample_counts = [collections.Counter() for _ in sample_ids]
                continue
            if sample_counts is None or len(fields) != len(sample_ids) + 9:
                raise ValueError("Invalid VCF header or record width")
            key = (fields[0], fields[1])
            counts["records"] += 1
            if key in positions:
                counts["duplicate_coordinate_records"] += 1
            positions.add(key)
            if len(fields[3]) != 1 or any(len(a) != 1 for a in fields[4].split(",")):
                counts["non_snp_records"] += 1
            if "," in fields[4]:
                counts["multiallelic_records"] += 1
            usable_snp = len(fields[3]) == 1 and fields[3] in "ACGT" and len(fields[4]) == 1 and fields[4] in "ACGT" and fields[3] != fields[4]
            counts["biallelic_acgt_snp_records"] += usable_snp
            fmt = fields[8].split(":")
            if "GT" not in fmt:
                raise ValueError("GT absent")
            gt_idx = fmt.index("GT")
            site_counts = collections.Counter()
            for sample_id, sample, cell in zip(sample_ids, sample_counts, fields[9:]):
                gt = cell.split(":")[gt_idx]
                if "/" in gt and "|" in gt:
                    raise ValueError(f"Mixed GT delimiters at {key}, sample {sample_id}: {gt}")
                delimiter = "|" if "|" in gt else "/" if "/" in gt else None
                alleles = gt.split(delimiter) if delimiter else [gt]
                for allele in alleles:
                    if allele != "." and (not allele.isascii() or not allele.isdigit() or int(allele) > len(fields[4].split(","))):
                        raise ValueError(f"Invalid allele at {key}, sample {sample_id}: {gt}")
                if len(alleles) != 2:
                    category = "non_diploid"
                elif alleles.count(".") == 2:
                    category = "missing"
                elif "." in alleles:
                    category = "partial_missing"
                elif alleles[0] == alleles[1]:
                    category = "hom"
                else:
                    category = "het"
                sample[category] += 1
                site_counts[category] += 1
                counts[category] += 1
                if delimiter == "|":
                    counts["pipe_genotypes"] += 1
            sites.append((fields[0], fields[1], int(usable_snp), site_counts))
    if sample_counts is None:
        raise ValueError("No VCF header")
    counts["samples"] = len(sample_ids)
    columns = ["hom", "het", "missing", "partial_missing", "non_diploid"]
    for column in columns + ["records", "duplicate_coordinate_records", "non_snp_records", "multiallelic_records", "biallelic_acgt_snp_records", "pipe_genotypes"]:
        counts.setdefault(column, 0)
    with open(paths[0], "x", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample", *columns])
        for sample_id, sample in zip(sample_ids, sample_counts):
            writer.writerow([sample_id, *(sample[c] for c in columns)])
    with open(paths[1], "x", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["chrom", "pos", "biallelic_acgt_snp", *columns])
        for chrom, pos, usable, site in sites:
            writer.writerow([chrom, pos, usable, *(site[c] for c in columns)])
    with open(paths[2], "x") as out:
        json.dump(dict(counts), out, indent=2, sort_keys=True)
        out.write("\n")
    # Only a fully closed set of outputs is marked complete.
    with open(paths[3], "x") as out:
        out.write("complete\n")


if __name__ == "__main__":
    main()
