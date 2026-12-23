import csv
import gzip
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).with_name("homo_phase.py")


class HomoPhaseTest(unittest.TestCase):
    def test_homozygous_conversion_and_heterozygote_rejection(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            ids = [f"S{i}" for i in range(32)]
            with (root / "panel.tsv").open("w", newline="") as f:
                w = csv.writer(f, delimiter="\t"); w.writerow(["sample"]); w.writerows([i] for i in ids)
            header = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(ids) + "\n"
            for suffix, gt, succeeds in (("ok", "0/0", True), ("bad", "0/1", False)):
                with gzip.open(root / f"{suffix}.vcf.gz", "wt") as f:
                    f.write(header + "chr1A\t1\tm\tA\tG\t.\t.\t.\tGT\t" + "\t".join([gt] * 32) + "\n")
                r = subprocess.run([sys.executable, str(SCRIPT), str(root / f"{suffix}.vcf.gz"), str(root / "panel.tsv"), str(root / f"{suffix}.out.gz"), "--chrom", "chr1A"], capture_output=True, text=True)
                self.assertEqual(r.returncode == 0, succeeds, r.stderr)
                if succeeds:
                    with gzip.open(root / "ok.out.gz", "rt") as f:
                        self.assertIn("0|0", f.read())
                else:
                    self.assertFalse((root / "bad.out.gz.qc.json").exists())

    def test_reject_missing_repeated_empty_and_wrong_chromosome(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            ids = [f"S{i}" for i in range(32)]
            (root / "panel.tsv").write_text("sample\n" + "\n".join(ids) + "\n")
            h = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(ids) + "\n"
            row = "chr1B\t1\tm\tA\tG\t.\t.\t.\tGT\t" + "\t".join(["0/0"] * 32) + "\n"
            for name, content in (("missing", row), ("repeated", h + h + row), ("empty", h), ("wrong", h + row)):
                with gzip.open(root / f"{name}.vcf.gz", "wt") as f:
                    f.write(content)
                result = subprocess.run([sys.executable, str(SCRIPT), str(root / f"{name}.vcf.gz"), str(root / "panel.tsv"), str(root / f"{name}.out.gz"), "--chrom", "chr1A"], capture_output=True, text=True)
                self.assertNotEqual(result.returncode, 0, name)
                self.assertFalse((root / f"{name}.out.gz.qc.json").exists())


if __name__ == "__main__":
    unittest.main()
