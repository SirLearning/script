#!/usr/bin/env python3
"""Create unphased matched-call copy controls for engineering evaluation only."""
import argparse
import csv
import gzip
import json
from pathlib import Path


def paired_holdouts(rows):
    pairs = []
    for group in ("LR", "CL"):
        ids = sorted(r["sample"] for r in rows if r["split"] == "holdout" and r["type"] == group)
        if len(ids) != 16 or len(set(ids)) != 16:
            raise ValueError("Expected 16 unique holdout samples per class")
        pairs.extend((group, ids[i], ids[i + 1]) for i in range(0, 16, 2))
    return pairs


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("vcf", type=Path)
    p.add_argument("panel", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--start", type=int, default=24000000)
    p.add_argument("--end", type=int, default=25000000, help="Exclusive physical end")
    args = p.parse_args()
    if args.start < 17000000 or args.end > 33000001 or args.start >= args.end:
        raise ValueError("Invalid planted interval")
    truth = Path(str(args.output) + ".truth.json")
    if any(x.exists() or x.is_symlink() for x in (args.output, truth)):
        raise FileExistsError("Output exists")
    with args.panel.open(newline="") as f:
        pairs = paired_holdouts(list(csv.DictReader(f, delimiter="\t")))
    stats = {a + "\t" + b: {"type": group, "source": a, "recipient": b, "joint_called": 0, "changed": 0} for group, a, b in pairs}
    with gzip.open(args.vcf, "rt") as inp, args.output.open("xb") as raw:
        with gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as out:
            for line in inp:
                if line.startswith("#CHROM"):
                    ids = line.rstrip("\n").split("\t")[9:]
                    if len(ids) != len(set(ids)) or len(ids) != 128:
                        raise ValueError("Unexpected VCF sample header")
                    indices = [(ids.index(a) + 9, ids.index(b) + 9, stats[a + "\t" + b]) for _, a, b in pairs]
                if line.startswith("#"):
                    out.write(line.encode())
                    continue
                fields = line.rstrip("\n").split("\t")
                if len(fields) != len(ids) + 9:
                    raise ValueError("Unexpected record width")
                if args.start <= int(fields[1]) < args.end:
                    fmt = fields[8].split(":")
                    gt = fmt.index("GT")
                    for a, b, count in indices:
                        source, target = fields[a].split(":"), fields[b].split(":")
                        ga, gb = source[gt], target[gt]
                        if "|" in ga or "|" in gb:
                            raise ValueError("Expected unphased genotypes")
                        if ga not in ("0/0", "0/1", "1/0", "1/1", "./.") or gb not in ("0/0", "0/1", "1/0", "1/1", "./."):
                            raise ValueError("Unexpected genotype")
                        if ga != "./." and gb != "./.":
                            count["joint_called"] += 1
                            count["changed"] += ga != gb
                            target[gt] = ga
                            fields[b] = ":".join(target)
                out.write(("\t".join(fields) + "\n").encode())
    with truth.open("x") as out:
        json.dump({"start_bp_inclusive": args.start, "end_bp_exclusive": args.end,
                   "pairs": list(stats.values()), "purpose": "engineering positive control; no biological IBD claim"}, out, indent=2)
        out.write("\n")


if __name__ == "__main__":
    main()
