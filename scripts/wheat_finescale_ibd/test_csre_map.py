import unittest
from csre_map import build_blocks


class CsReTest(unittest.TestCase):
    def test_integrates_and_resets_at_gap(self):
        blocks = build_blocks([(0, 1000000, "a", "b", 2.), (1000000, 2000000, "b", "c", 1.), (3000000, 4000000, "d", "e", 3.)])
        self.assertEqual([b[-1][1] for b in blocks], [3., 3.])
        self.assertEqual(blocks[1][0][1], 0.)

    def test_rejects_overlaps_and_negative_rate(self):
        with self.assertRaises(ValueError):
            build_blocks([(0, 10, "a", "b", 1.), (9, 20, "c", "d", 1.)])
        with self.assertRaises(ValueError):
            build_blocks([(0, 10, "a", "b", -1.)])


if __name__ == "__main__":
    unittest.main()
