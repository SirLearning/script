import tempfile
import unittest
from pathlib import Path

from relationships import Components, markers, partition


class RelationshipsTest(unittest.TestCase):
    def test_bed_sample_order_and_missing_code(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "x"
            p.with_suffix(".fam").write_text("0 a 0 0 0 -9\n0 b 0 0 0 -9\n0 c 0 0 0 -9\n0 d 0 0 0 -9\n")
            p.with_suffix(".bim").write_text("chr1A m1 0 1 A C\nchr1A m2 0 2 A C\n")
            p.with_suffix(".bed").write_bytes(bytes([0x6c, 0x1b, 0x01, 0xe4, 0x1b]))
            prune = Path(tmp) / "prune"
            prune.write_text("m1\nm2\n")
            actual, count = markers(p, prune, ["d", "b"])
            self.assertEqual(count, 2)
            self.assertEqual(actual.tolist(), [[3, 0], [1, 2]])

    def test_components_and_deterministic_partition(self):
        c = Components(["a", "b", "c"])
        c.union("b", "c")
        c.union("a", "b")
        self.assertEqual(c.root("a"), c.root("c"))
        self.assertEqual(partition(c.root("a"), 9), partition(c.root("c"), 9))


if __name__ == "__main__":
    unittest.main()
