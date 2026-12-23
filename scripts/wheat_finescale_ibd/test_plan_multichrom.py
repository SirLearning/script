import unittest
from plan_multichrom import select_window


class WindowTest(unittest.TestCase):
    def test_maximizes_and_respects_exclusion(self):
        rows = [(i * 100, i * .2, 1) for i in range(30)]
        result = select_window(rows, max_bp=1500, min_anchors=5)
        self.assertEqual((result["start_bp"], result["end_bp"], result["anchors"]), (0, 1500, 16))
        excluded = select_window(rows, exclude=(0, 1500), max_bp=1500, min_anchors=5)
        self.assertGreater(excluded["start_bp"], 1500)

    def test_rejects_dominant_jump_and_gaps(self):
        self.assertIsNone(select_window([(0, 0., 1), (1, .1, 1), (2, 2., 1)], min_anchors=3))
        self.assertIsNone(select_window([(0, 0., 1), (3000000, 2., 1)], min_anchors=2))


if __name__ == "__main__":
    unittest.main()
