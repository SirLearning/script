"""Validate closed segment boundaries and unclassified gaps."""

import numpy as np
import pytest

from scripts.mac_reliability_paramask import annotate


def test_closed_segments_and_gaps():
    values = annotate(np.array([1, 10, 11, 12, 20, 21]),
                      np.array([1, 12]), np.array([10, 20]), np.array([0, 1]))
    assert values.tolist() == ['single_region', 'single_region', 'unclassified',
                               'multi_region', 'multi_region', 'unclassified']


def test_overlapping_segments_rejected():
    with pytest.raises(ValueError):
        annotate(np.array([2]), np.array([1, 2]), np.array([2, 3]), np.array([0, 1]))
