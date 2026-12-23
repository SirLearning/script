#!/usr/bin/env python3
"""Audit CsRe marker identities and integrate contiguous meiotic rate intervals."""
import argparse
import collections
import csv
import hashlib
import io
import json
import math
import zipfile
from pathlib import Path


def verified_zip(path, expected):
    digest = hashlib.md5(path.read_bytes()).hexdigest()
    if digest != expected:
        raise ValueError(f"Checksum mismatch: {path}")
    z = zipfile.ZipFile(path)
    if len(z.namelist()) != 1:
        raise ValueError("Expected one member")
    return z


def build_blocks(rows):
    """Rows are (left, right, left SNP, right SNP, cM/Mb)."""
    blocks = []
    current = []
    for left, right, snpl, snpr, rate in sorted(rows):
        if left >= right or not math.isfinite(rate) or rate < 0:
            raise ValueError("Invalid interval/rate")
        if current and left < current[-1][0]:
            raise ValueError("Overlapping intervals")
        if not current or left != current[-1][0] or snpl != current[-1][2]:
            if current:
                blocks.append(current)
            current = [(left, 0., snpl)]
        cm = current[-1][1] + rate * (right - left) / 1_000_000
        current.append((right, cm, snpr))
    if current:
        blocks.append(current)
    return blocks


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("s3", type=Path)
    p.add_argument("genotyping", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    outputs = [args.output / f"chr{i}{sg}.anchors.tsv" for i in range(1, 8) for sg in "ABD"]
    outputs += [args.output / f"chr1{sg}_17_33.map" for sg in "ABD"]
    outputs.append(args.output / "csre_audit.json")
    if any(x.exists() or x.is_symlink() for x in outputs):
        raise FileExistsError("Output exists")
    z = verified_zip(args.genotyping, "76b74fa8ef6fa340a8da1c9c051d6694")
    markers = {}
    duplicate_marker_rows = 0
    with io.TextIOWrapper(z.open(z.namelist()[0])) as f:
        header = f.readline().rstrip("\n").split("\t")
        if header[:5] != ["population", "chr", "region", "SNP", "posSNP"]:
            raise ValueError("Unexpected genotype columns")
        for line in f:
            pop, chrom, region, snp, pos, _ = line.rstrip("\n").split("\t", 5)
            if pop != "CsRe":
                continue
            key = (chrom, snp)
            if key in markers:
                duplicate_marker_rows += 1
                if markers[key] != int(pos):
                    raise ValueError(f"Marker position conflict: {key}")
            markers[key] = int(pos)
    z.close()
    z = verified_zip(args.s3, "fea23d8d4aea427c2b801ddb9e751234")
    intervals = collections.defaultdict(list)
    mismatch = []
    skipped = collections.Counter()
    with io.TextIOWrapper(z.open(z.namelist()[0])) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["population"] != "CsRe":
                continue
            chrom, snpl, snpr = r["chr"], r["SNPl"], r["SNPr"]
            left, right = int(r["posl"]), int(r["posr"])
            if markers.get((chrom, snpl)) != left or markers.get((chrom, snpr)) != right:
                mismatch.append([chrom, snpl, left, snpr, right])
                continue
            try:
                rate = float(r["meiotic_rec_rate"])
            except ValueError:
                skipped[chrom] += 1
                continue
            if not math.isfinite(rate) or rate < 0 or left >= right:
                skipped[chrom] += 1
                continue
            intervals[chrom].append((left, right, snpl, snpr, rate))
    z.close()
    if mismatch:
        raise ValueError(f"S3/genotype marker-position mismatches: {len(mismatch)}; first {mismatch[0]}")
    reports = []
    pilot = {}
    all_blocks = {}
    for i in range(1, 8):
        for sg in "ABD":
            chrom = str(i) + sg
            blocks = build_blocks(intervals[chrom])
            if not blocks:
                raise ValueError(f"No valid blocks: {chrom}")
            all_blocks[chrom] = blocks
            covers = [b for b in blocks if b[0][0] <= 17000000 and b[-1][0] >= 33000000] if i == 1 else []
            if i == 1 and len(covers) == 1:
                pilot[chrom] = covers[0]
            reports.append({"chromosome": "chr" + chrom, "intervals": len(intervals[chrom]), "blocks": len(blocks),
                            "skipped_invalid_intervals": skipped[chrom], "pilot_fully_bracketed_by_one_block": bool(covers) if i == 1 else None,
                            "max_within_block_gap_bp": max(b[j + 1][0] - b[j][0] for b in blocks for j in range(len(b) - 1))})
    for path in outputs[:21]:
        chrom = path.name.removeprefix("chr").removesuffix(".anchors.tsv")
        with path.open("x", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(["chromosome", "block", "bp", "relative_cm", "marker"])
            for number, block in enumerate(all_blocks[chrom], 1):
                for bp, cm, marker in block:
                    w.writerow(["chr" + chrom, number, bp, f"{cm:.12g}", marker])
    for sg in "ABD":
        chrom = "1" + sg
        if chrom in pilot:
            block = pilot[chrom]
            left = max(i for i, x in enumerate(block) if x[0] <= 17000000)
            right = min(i for i, x in enumerate(block) if x[0] >= 33000000)
            with (args.output / f"chr1{sg}_17_33.map").open("x") as f:
                for bp, cm, marker in block[left:right + 1]:
                    f.write(f"chr{chrom}\t{marker}\t{cm:.12g}\t{bp}\n")
    with (args.output / "csre_audit.json").open("x") as f:
        json.dump({"source": "Zenodo 4486586 S3 and 4486612", "rate_units": "cM/Mb", "integration": "relative cM, rate times physical width / 1e6; reset at gaps", "marker_position_mismatches": len(mismatch), "duplicate_genotype_marker_rows": duplicate_marker_rows, "chromosomes": reports}, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
