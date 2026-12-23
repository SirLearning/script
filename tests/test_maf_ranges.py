"""Linear MAF windows used by test_v2_common."""

from pathlib import Path

import numpy as np

from genetics.genomics.variant.maf import _maf_bound_token, _plot_maf_range_panels


def test_maf_bound_token_matches_historical_names():
    assert _maf_bound_token(0.01) == "0.01"
    assert _maf_bound_token(0.1) == "0.1"
    assert _maf_bound_token(0.5) == "0.5"


def test_maf_range_panels_write_requested_windows(tmp_path: Path):
    maf = np.array([0.06, 0.08, 0.2, 0.4], dtype=np.float64)
    prefix = str(tmp_path / "A.variant.maf")
    _plot_maf_range_panels(maf, prefix, mean_maf=0.2, median_maf=0.14, ranges=[0.01, 0.1, 0.5])
    for token in ("0.01", "0.1", "0.5"):
        assert (tmp_path / f"A.variant.maf.dist.{token}.linear.png").exists()
