"""Composition profiles: multicopy versus single-copy share per element bin."""

import numpy as np
import pandas as pd

from genetics.genomics.variant.paramask_multicopy_profile import (
    count_multicopy_profile,
    count_multicopy_ltr_profile,
)


def _sites(positions):
    return pd.DataFrame(
        {
            "ref_chrom": ["chr1A"] * len(positions),
            "ref_pos": positions,
        }
    )


def test_te_profile_splits_multicopy_from_singlecopy():
    sites = _sites([9000, 9500, 10000, 10500, 11500, 12000, 12500])
    multicopy = np.array([True, False, True, False, True, False, True])
    copies = {"chr1A": np.array([[10000, 12000, 1]], dtype=np.int64)}
    profile = count_multicopy_profile(
        sites,
        copies,
        multicopy,
        flank_bp=2000,
        flank_bin_bp=100,
        body_bins=4,
    )
    body = profile[profile["region"] == "body"]
    # Sites at 10000, 10500, 11500, 12000 fall in the body.
    assert int(body["n_assignments"].sum()) == 4
    assert int(body["n_multicopy"].sum()) == 2
    assert int(body["n_singlecopy"].sum()) == 2
    # Non-empty body bins hold 2, 1 and 1 assignments at 0.5, 1.0 and 0.0.
    assert body["frac_multicopy"].mean() == pytest_approx(0.5)
    total = profile["frac_multicopy"] + profile["frac_singlecopy"]
    assert np.allclose(total.dropna(), 1.0)


def test_te_profile_counts_one_assignment_per_copy():
    sites = _sites([10500])
    multicopy = np.array([True])
    copies = {
        "chr1A": np.array([[10000, 11000, 1], [10400, 10600, 1]], dtype=np.int64)
    }
    profile = count_multicopy_profile(
        sites, copies, multicopy, flank_bp=500, flank_bin_bp=100, body_bins=2
    )
    assert int(profile["n_assignments"].sum()) == 2
    assert int(profile["n_multicopy"].sum()) == 2


def pytest_approx(value):
    import pytest

    return pytest.approx(value)


def test_ltr_profile_covers_every_block():
    # One site per block: upstream flank, 5' LTR, internal, 3' LTR, downstream flank.
    # Copy 10000-12000 with 200 bp LTRs, so the internal region is 10200-11800.
    sites = _sites([9000, 10100, 11000, 11900, 13000])
    multicopy = np.array([False, True, False, True, False])
    copies = {"chr1A": np.array([[10000, 12000, 1, 200]], dtype=np.int64)}
    profile = count_multicopy_ltr_profile(
        sites,
        copies,
        multicopy,
        flank_bp=2000,
        ltr_width=1000,
        internal_width=4000,
        bin_width=100,
    )
    # The LTR profile geometry is 2 kb + 1 kb + 4 kb + 1 kb + 2 kb = 100 bins.
    assert len(profile) == 100
    regions = set(profile["region"])
    assert regions == {"upstream", "ltr5", "internal", "ltr3", "downstream"}
    body = profile[~profile["region"].isin(["upstream", "downstream"])]
    assert int(body["n_assignments"].sum()) == 3
    assert np.allclose(
        (profile["frac_multicopy"] + profile["frac_singlecopy"]).dropna(), 1.0
    )
