import gzip
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).with_name("qc_vcf.py")
HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n"


class QualityTest(unittest.TestCase):
    def run_case(self, path, gt, prefix):
        with gzip.open(path, "wt") as out:
            out.write(HEADER + f"chr1A\t1\tx\tA\tG\t.\t.\t.\tGT\t{gt}\t0/.\n")
        return subprocess.run([sys.executable, str(SCRIPT), str(path), str(prefix)], capture_output=True, text=True)

    def test_counts_and_invalid_allele(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            result = self.run_case(root / "test.gz", "0|1", root / "ok")
            self.assertEqual(result.returncode, 0, result.stderr)
            data = json.loads((root / "ok.summary.json").read_text())
            self.assertEqual((data["het"], data["partial_missing"], data["pipe_genotypes"]), (1, 1, 1))
            self.assertTrue((root / "ok.complete").exists())
            result = self.run_case(root / "bad.gz", "0/2", root / "bad")
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("sample s1", result.stderr)
            self.assertFalse((root / "bad.summary.json").exists())

    def test_existing_summary_never_creates_samples(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "out.summary.json").write_text("sentinel")
            result = self.run_case(root / "test.gz", "0/0", root / "out")
            self.assertNotEqual(result.returncode, 0)
            self.assertEqual((root / "out.summary.json").read_text(), "sentinel")
            self.assertFalse((root / "out.samples.tsv").exists())

    def test_repeated_header_and_identical_alleles(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            path = root / "test.gz"
            with gzip.open(path, "wt") as out:
                out.write(HEADER + HEADER)
            result = subprocess.run([sys.executable, str(SCRIPT), str(path), str(root / "dup")], capture_output=True, text=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertFalse((root / "dup.complete").exists())
            with gzip.open(path, "wt") as out:
                out.write(HEADER + "chr1A\t1\tx\tA\tA\t.\t.\t.\tGT\t0/0\t0/0\n")
            result = subprocess.run([sys.executable, str(SCRIPT), str(path), str(root / "same")], capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(json.loads((root / "same.summary.json").read_text())["biallelic_acgt_snp_records"], 0)


if __name__ == "__main__":
    unittest.main()
