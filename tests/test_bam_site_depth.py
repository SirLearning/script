import numpy as np
import pandas as pd
import pytest

from genetics.genomics.variant.bam_site_depth import (
    _weighted_median,
    pick_random_windows,
    plot_window_mean_density,
)


def _lengths() -> dict[int, int]:
    return {1: 471_304_005, 2: 122_798_051, 3: 438_720_154}


def test_pick_random_windows_stays_in_bounds():
    windows = pick_random_windows(_lengths(), windows_per_chr=5, window_bp=4000, seed=7)
    assert len(windows) == 15
    for row in windows.itertuples(index=False):
        assert 1 <= row.start <= _lengths()[row.chr_id] - 4000
        assert row.end - row.start + 1 == 4000


def test_pick_random_windows_is_seed_deterministic():
    first = pick_random_windows(_lengths(), windows_per_chr=5, window_bp=2000, seed=3)
    second = pick_random_windows(_lengths(), windows_per_chr=5, window_bp=2000, seed=3)
    pd.testing.assert_frame_equal(first, second)


def test_pick_random_windows_skips_short_contigs():
    windows = pick_random_windows({1: 5000, 2: 1000}, windows_per_chr=3, window_bp=4000)
    assert set(windows["chr_id"]) == {1}


def test_weighted_median_uses_counts_not_bins():
    # 60 sites at depth 0 and 40 at depth 10 -> median falls in the depth-0 bin.
    hist = pd.DataFrame({"depth": [0, 10], "n_sites": [60, 40]})
    assert _weighted_median(hist) == pytest.approx(0.0)


def test_weighted_median_nan_for_empty_hist():
    assert np.isnan(_weighted_median(pd.DataFrame(columns=["depth", "n_sites"])))


def test_plot_window_mean_density_handles_zero_inflation(tmp_path):
    window_stats = pd.DataFrame(
        {
            "chr_id": [1] * 40,
            "start": range(40),
            "end": range(40),
            "mean_depth": [0.0] * 30 + [0.02, 0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2, 6.4, 12.8],
        }
    )
    out = plot_window_mean_density(window_stats, tmp_path / "win.png", sample="X")
    assert out.exists() and out.stat().st_size > 0


def test_plot_window_mean_density_rejects_all_zero(tmp_path):
    window_stats = pd.DataFrame({"mean_depth": [0.0, 0.0]})
    with pytest.raises(ValueError):
        plot_window_mean_density(window_stats, tmp_path / "win.png", sample="X")
