"""Drop-share curves versus F and versus P for the excess-het model."""

import pytest

from genetics.genomics.variant.mac_het_excess import (
    DROP_CURVE_F_GRID,
    _linspace_spec,
    drop_fraction_curve_by_f,
    drop_fraction_curve_by_p,
)
import pandas as pd


def _sites(mac, het, n_called):
    return pd.DataFrame(
        {
            "MAC": mac,
            "HET_REF_ALT_CTS": het,
            "Total_Samples": n_called,
        }
    )


def test_f_grid_covers_zero_to_099_in_hundred_steps():
    values = _linspace_spec(None, DROP_CURVE_F_GRID)
    assert len(values) == 100
    assert values[0] == 0.0
    assert values[-1] == 0.99


def test_curve_by_f_percent_and_all_columns():
    sites = {
        "A": _sites([10, 10, 0], [10, 0, 5], [100, 100, 100]),
        "B": _sites([10], [0], [100]),
    }
    table = drop_fraction_curve_by_f(sites, (0.0, 0.9), alpha=1e-6)
    assert list(table.columns) == ["F", "A", "A_n_drop", "B", "B_n_drop", "All", "All_n_drop"]
    assert table.loc[0, "A_n_drop"] == 0
    assert table.loc[0, "All"] == 0
    assert table.loc[1, "A_n_drop"] == 1
    assert table.loc[1, "A"] == pytest.approx(50.0)
    assert table.loc[1, "All_n_drop"] == 1
    assert table.loc[1, "All"] == pytest.approx(100.0 / 3)


def test_curve_by_p_is_monotone_in_the_threshold():
    sites = {"A": _sites([100, 100], [8, 40], [1000, 1000])}
    table = drop_fraction_curve_by_p(sites, 0.95, [0.1, 1e-6, 1e-12])
    assert list(table.columns) == [
        "neglog10_p",
        "p_threshold",
        "A",
        "A_n_drop",
        "All",
        "All_n_drop",
    ]
    counts = table["A_n_drop"].tolist()
    assert counts == sorted(counts, reverse=True)
    assert table.loc[0, "neglog10_p"] == pytest.approx(1.0)
    assert table.loc[2, "neglog10_p"] == pytest.approx(12.0)


def test_pooled_all_counts_only_tested_sites():
    sites = {"A": _sites([0, 10], [0, 10], [100, 100])}
    table = drop_fraction_curve_by_f(sites, (0.9,), alpha=1e-6)
    assert table.loc[0, "A"] == pytest.approx(100.0)
    assert table.loc[0, "All_n_drop"] == 1
    assert table.loc[0, "All"] == pytest.approx(100.0)
