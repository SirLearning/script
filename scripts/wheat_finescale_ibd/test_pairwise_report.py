import unittest
from pairwise_report import cm_at, subtract, union


class PairwiseTest(unittest.TestCase):
    def test_union_mask_and_interpolation(self):
        self.assertEqual(union([(1, 5), (4, 8), (12, 13)]), [(1, 8), (12, 13)])
        self.assertEqual(subtract([(1, 8), (12, 13)], [(4, 6)]), [(1, 3), (7, 8), (12, 13)])
        self.assertEqual(cm_at(5, [(0, 0.), (10, 1.)]), .5)
        with self.assertRaises(ValueError):
            cm_at(11, [(0, 0.), (10, 1.)])


if __name__ == "__main__":
    unittest.main()
