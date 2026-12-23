"""Tests for threshold semantics and weighted estimates."""

import numpy as np
import pandas as pd

from scripts.mac_reliability_analyze import rules, weighted_quantile, weighted_ratio


def test_rules_are_inclusive_and_two_r_rules_coincide():
    frame = pd.DataFrame({'mac': [0, 1, 4, 4, 5, np.nan], 'h': [0, 1, 0, 0, 1, 0],
                          'r': [0, 0, 2, 2, 2, 0], 'missing': [0, 0, 2, 3, 0, 0],
                          'samples': [10] * 6, 'tie': [0, 0, 0, 0, 0, 0]})
    result = rules(frame)
    assert result['mac_ge_5'].tolist() == [False, False, False, False, True, False]
    assert result['mac5_or_mac4_h0r2_call80'].tolist() == [False, False, True, False, True, False]
    assert result['mac2_r2_call80'].equals(result['mac3_r2_call80'])


def test_weighted_ratio_uses_conditional_denominator_and_quantiles():
    weight = pd.Series([1., 2., 7.])
    assert weighted_ratio(weight, pd.Series([True, False, True]), pd.Series([True, True, False])) == 1 / 3
    assert np.isnan(weighted_ratio(weight, pd.Series([True] * 3), pd.Series([False] * 3)))
    assert weighted_quantile(np.array([10, 20, 30]), np.array([1, 2, 7]), 0.5) == 30
