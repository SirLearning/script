import unittest
from map_qc import interval


class MapTest(unittest.TestCase):
    def test_bracket_and_interpolate(self):
        pts, a, b = interval([(0, 0.), (10, 1.), (20, 2.)], 5, 15)
        self.assertEqual((a, b, len(pts)), (.5, 1.5, 3))

    def test_reject_extrapolation_reversal_and_conflict(self):
        for pts, a, b in [([(0, 0.), (10, 1.)], -1, 8), ([(0, 0.), (10, 2.), (20, 1.)], 5, 15), ([(0, 0.), (10, 1.), (10, 2.), (20, 3.)], 5, 15), ([(0, 0.), (10, float('nan')), (20, 2.)], 5, 15), ([(0, 0.), (10, float('inf')), (20, 2.)], 5, 15)]:
            with self.assertRaises(ValueError):
                interval(pts, a, b)


if __name__ == "__main__":
    unittest.main()
