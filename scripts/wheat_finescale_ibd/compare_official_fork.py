#!/usr/bin/env python3
"""Compare raw official and modified IBDseq outputs on matching inputs."""
import argparse
import collections
import json
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("run", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    result = []
    for sg in "ABD":
        for kind in ("baseline", "short", "long", "train32"):
            official = args.run / f"chr1{sg}_official_{kind}"
            fork = args.run / (f"chr1{sg}_train32_ibdseq" if kind == "train32" else f"chr1{sg}_ibdseq_{kind}")
            for prefix in (official, fork):
                if "End Time" not in Path(str(prefix) + ".log").read_text():
                    raise ValueError(f"Incomplete caller run {prefix}")
            entry = {"chromosome": "chr1" + sg, "kind": kind}
            for suffix in (".ibd", ".hbd", ".r2.filtered"):
                a = collections.Counter(Path(str(official) + suffix).read_text().splitlines())
                b = collections.Counter(Path(str(fork) + suffix).read_text().splitlines())
                entry[suffix[1:]] = {"official_rows": sum(a.values()), "fork_rows": sum(b.values()),
                                     "identical_multiset": a == b, "official_only": sum((a - b).values()), "fork_only": sum((b - a).values())}
            result.append(entry)
    with args.output.open("x") as f:
        json.dump({"purpose": "matched-input engineering comparison, not a proof of implementation equivalence", "results": result}, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
