"""Terminal-repeat detection and LTR region binning."""

import numpy as np
import pandas as pd

from genetics.genomics.variant.ltr_element_profile import (
    _region_bins,
    count_ltr_profile,
    detect_terminal_repeat,
)


def _random_seq(length, seed):
    rng = np.random.default_rng(seed)
    alphabet = np.frombuffer(b"ACGT", dtype=np.uint8)
    return rng.choice(alphabet, size=length).tobytes()


def _mutate(seq, rate, seed):
    rng = np.random.default_rng(seed)
    arr = np.frombuffer(seq, dtype=np.uint8).copy()
    for index in range(len(arr)):
        if rng.random() < rate:
            choices = [base for base in b"ACGT" if base != arr[index]]
            arr[index] = int(rng.choice(choices))
    return arr.tobytes()


def test_terminal_repeat_is_found_at_the_true_length():
    ltr = _random_seq(500, 1)
    internal = _random_seq(3000, 2)
    element = ltr + internal + _mutate(ltr, 0.02, 3)
    found = detect_terminal_repeat(element)
    assert found is not None
    length, identity = found
    assert abs(length - 500) <= 3
    assert identity > 0.9


def test_random_sequence_has_no_terminal_repeat():
    assert detect_terminal_repeat(_random_seq(5000, 4)) is None


def test_region_bins_map_each_block():
    length, ltr_len = 1001, 200
    geometry = {
        "flank_bp": 200,
        "ltr_width": 100,
        "internal_width": 400,
        "bin_width": 100,
        "n_bins": 10,
    }
    # offsets from the 5' end, in order: upstream, 5' LTR, internal, 3' LTR, downstream
    rel = np.array([-150, -1, 0, 199, 200, 800, 801, 1000, 1001, 1100])
    bins = _region_bins(rel, length, ltr_len, **geometry)
    assert list(bins[:2]) == [0, 1]
    assert list(bins[2:4]) == [2, 2]
    assert bins[4] == 3
    assert bins[5] == 6
    assert bins[6] == 7
    assert list(bins[7:9]) == [7, 8]
    assert bins[9] == 8


def test_profile_summary_splits_ltr_from_internal():
    sites = pd.DataFrame(
        {
            "ref_chrom": ["chr1A"] * 5,
            "ref_pos": [900, 1100, 2000, 2900, 3100],
            "MAC": [10] * 5,
            "HET_REF_ALT_CTS": [0, 10, 0, 0, 0],
            "Total_Samples": [100] * 5,
        }
    )
    copies = {"chr1A": np.array([[1000, 3000, 1, 200]], dtype=np.int64)}
    profile, summary = count_ltr_profile(
        sites,
        copies,
        (0.9,),
        alpha=1e-6,
        flank_bp=2000,
        ltr_width=1000,
        internal_width=4000,
        bin_width=100,
    )
    counts = summary.set_index("region")["n_assignments"].to_dict()
    assert counts["upstream"] == 1
    assert counts["ltr5"] == 1
    assert counts["internal"] == 1
    assert counts["ltr3"] == 1
    assert counts["downstream"] == 1
    internal = summary[summary["region"] == "internal"].iloc[0]
    ltr5 = summary[summary["region"] == "ltr5"].iloc[0]
    assert internal["n_drop"] == 0
    assert ltr5["n_drop"] == 1
    assert ltr5["frac_drop"] == 1
    assert np.isnan(ltr5["fold_vs_internal"])
    assert np.isinf(ltr5["odds_ratio_vs_internal"])
