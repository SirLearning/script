import unittest
from csre_resolution import summarize


class ResolutionTest(unittest.TestCase):
    def test_union_mask_and_distinct_blocks(self):
        x = summarize([[(0, 0.), (10, 1.), (30, 1.5), (40, 5.), (50, 5.5)]], bp_limit=15, cm_limit=2.)
        self.assertEqual((x["physical_gaps_gt_2mb"], x["genetic_steps_gt_2cm"], x["masked_bp"]), (1, 1, 30))
        self.assertEqual((x["valid_blocks"], x["longest_valid_bp"]), (2, 10))

    def test_rejects_reverse_map(self):
        with self.assertRaises(ValueError):
            summarize([[(0, 1.), (10, 0.)]])


if __name__ == "__main__":
    unittest.main()
