import unittest

from inventory import build


def metadata(sample, accession, kind="LR"):
    return {"sample": sample, "germplasm_id": accession, "type": kind}


def qc(sample, sg, missing=0, het=0, total=20000):
    return {"IID": sample, "subgenome": sg, "total": str(total), "called": str(total - missing), "missing": str(missing), "het": str(het)}


class InventoryTest(unittest.TestCase):
    def test_selection_and_explicit_exclusions(self):
        meta = [metadata("a", "same"), metadata("b", "same"), metadata("c", ""), metadata("d", ""), metadata("e", "x", "Other"), metadata("f", "z")]
        q = [qc(r["sample"], sg, missing=100 if r["sample"] == "a" else 0) for r in meta for sg in "ABD" if not (r["sample"] == "f" and sg == "D")]
        rows = {r["sample"]: r for r in build(meta, q)}
        self.assertEqual(rows["a"]["representative_id"], "b")
        self.assertEqual(rows["a"]["reasons"], "nonrepresentative_same_accession")
        self.assertEqual(rows["b"]["representative"], "true")
        self.assertEqual(rows["c"]["representative_id"], "c")
        self.assertEqual(rows["d"]["representative_id"], "d")
        self.assertIn("supplementary_type", rows["e"]["reasons"])
        self.assertIn("D_no_qc", rows["f"]["reasons"])
        self.assertEqual(rows["b"]["relationship_status"], "not_screened")

    def test_thresholds_and_invalid_counts(self):
        m = [metadata("a", "x")]
        rows = build(m, [qc("a", "A", total=9999), qc("a", "B", missing=4001), qc("a", "D", het=1001)])
        for expected in ("A_low_denominator", "B_missing_gt_0.20_or_undefined", "D_het_gt_0.05_or_undefined"):
            self.assertIn(expected, rows[0]["reasons"])
        with self.assertRaises(ValueError):
            build(m, [qc("a", "A"), qc("a", "A")])


if __name__ == "__main__":
    unittest.main()
