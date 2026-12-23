import unittest

import numpy as np
from duplicate_candidates import compare, validate_metadata


class CompareTest(unittest.TestCase):
    def test_known_bed_codes(self):
        # BED codes 00/11 are opposite homozygotes, 10 heterozygous, 01 missing.
        a = np.array([[0], [3], [2], [1], [1], [0]], dtype=np.uint8)
        b = np.array([[0], [0], [2], [0], [1], [1]], dtype=np.uint8)
        self.assertEqual(compare(a, b).tolist(), [[3, 1, 2, 1]])

    def test_reject_duplicate_metadata_and_invalid_keep(self):
        rows = [{"sample": "s", "type": "LR"}, {"sample": "s", "type": "CL"}]
        with self.assertRaises(ValueError):
            validate_metadata(rows, ["#IID", "s"])
        with self.assertRaises(ValueError):
            validate_metadata(rows[:1], ["IID", "s"])


if __name__ == "__main__":
    unittest.main()
