import itertools
import unittest

import numpy as np
from smoke import smooth


class SmoothingTest(unittest.TestCase):
    def test_against_enumeration_with_missing_emission(self):
        positions = np.array([10, 100010, 300010])
        prior = np.array([.98, .02])
        emissions = np.array([[.7, .99], [1., 1.], [.2, .01]])
        expected = np.zeros((3, 2))
        total = 0.
        for states in itertools.product(range(2), repeat=3):
            probability = prior[states[0]] * emissions[0, states[0]]
            for i in (1, 2):
                s = np.exp(-(positions[i] - positions[i - 1]) / 500000.)
                probability *= (s * (states[i - 1] == states[i]) + (1 - s) * prior[states[i]]) * emissions[i, states[i]]
            total += probability
            for i, state in enumerate(states):
                expected[i, state] += probability
        np.testing.assert_allclose(smooth(emissions, positions, prior), expected / total, rtol=1e-12)


if __name__ == "__main__":
    unittest.main()
