import unittest
from plant_ibd import paired_holdouts


class PairTest(unittest.TestCase):
    def test_pairs_are_within_group_and_disjoint(self):
        rows = [{"sample": f"{group}{i:02}", "type": group, "split": "holdout"} for group in ("LR", "CL") for i in range(16)]
        pairs = paired_holdouts(rows)
        self.assertEqual(len(pairs), 16)
        self.assertEqual(len({x for _, a, b in pairs for x in (a, b)}), 32)
        self.assertTrue(all(a.startswith(group) and b.startswith(group) for group, a, b in pairs))


if __name__ == "__main__":
    unittest.main()
