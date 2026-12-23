import csv
import gzip
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


class BeagleMaskTest(unittest.TestCase):
    def test_rejects_malformed_records_and_repeated_header(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            panel = root / "panel.tsv"
            ids = [f"s{i}" for i in range(128)]
            with panel.open("w", newline="") as f:
                writer = csv.writer(f, delimiter="\t")
                writer.writerow(["sample", "type", "split"])
                writer.writerows((i, "LR", "train") for i in ids)
            mp = root / "map"
            mp.write_text("chr1A . 0 1\nchr1A . 1 100\n")
            header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(ids) + "\n"
            def record(chrom="chr1A", pos=5, ref="A", alt="C"):
                return f"{chrom}\t{pos}\tid{pos}\t{ref}\t{alt}\t.\t.\t.\tGT\t" + "\t".join(["0/0"] * 128) + "\n"
            for i, body in enumerate((record(), record(alt="A"), record(chrom="chr1B"), record() + record(), record() + header)):
                src = root / f"in{i}.vcf.gz"
                with gzip.open(src, "wt") as f:
                    f.write("##fileformat=VCFv4.2\n" + header + body)
                result = subprocess.run([sys.executable, "-B", str(Path(__file__).with_name("beagle_mask.py")), str(src), str(panel), str(root / f"out{i}"), "--map", str(mp)], capture_output=True)
                self.assertEqual(result.returncode == 0, i == 0, result.stderr.decode())


if __name__ == "__main__":
    unittest.main()
