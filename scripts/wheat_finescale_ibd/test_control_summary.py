import unittest
from control_summary import union_overlap


class IntervalTest(unittest.TestCase):
    def test_clips_and_unions_inclusive_segments(self):
        self.assertEqual(union_overlap([(1, 6), (5, 10), (20, 22)], 3, 21), 9)
        self.assertEqual(union_overlap([], 3, 21), 0)


if __name__ == "__main__":
    unittest.main()
