"""Bin assignment for the intact-TE drop profile."""

import numpy as np
import pandas as pd

from genetics.genomics.variant.te_drop_profile import (
    _accumulate_chromosome,
    profile_bins_for_te,
)


def _bins(pos, start, end, strand, flank_bp=100, flank_bin_bp=50, body_bins=2):
    return profile_bins_for_te(
        np.asarray(pos, dtype=np.int64),
        start,
        end,
        strand,
        flank_bp=flank_bp,
        flank_bin_bp=flank_bin_bp,
        body_bins=body_bins,
    )


def test_plus_strand_bins_run_upstream_body_downstream():
    start, end = 100, 200
    pos = [-1, 0, 50, 99, 100, 200, 201, 250, 300, 301]
    bins = _bins(pos, start, end, strand=1)
    assert bins[0] == -1
    assert list(bins[1:4]) == [0, 1, 1]
    assert list(bins[4:6]) == [2, 3]
    assert list(bins[6:9]) == [4, 4, 5]
    assert bins[9] == -1


def test_minus_strand_puts_genomic_right_on_the_upstream_side():
    start, end = 100, 200
    # Genomic end is the 5' end. Far upstream is the right-hand edge of the window.
    bins = _bins([200, 201, 300, 100, 99, 0], start, end, strand=-1)
    assert list(bins[:3]) == [2, 1, 0]
    assert bins[3] == 3
    assert list(bins[4:]) == [4, 5]


def test_accumulate_counts_a_dropped_site_once_per_copy():
    pos = np.array([100], dtype=np.int64)
    dropped = np.array([[True], [False]])
    copies = np.array([[100, 100, 1], [100, 100, 1]], dtype=np.int64)
    n_sites, n_drop = _accumulate_chromosome(
        pos,
        dropped,
        copies,
        flank_bp=100,
        flank_bin_bp=50,
        body_bins=2,
        n_bins=6,
    )
    assert n_sites.sum() == 2
    assert n_drop[0].sum() == 2
    assert n_drop[1].sum() == 0
    assert n_sites[2] == 2


def test_profile_table_fraction_uses_assignments():
    from genetics.genomics.variant.te_drop_profile import count_drop_profile

    sites = pd.DataFrame(
        {
            "ref_chrom": ["chr1A", "chr1A"],
            "ref_pos": [100, 50],
            "MAC": [10, 10],
            "HET_REF_ALT_CTS": [10, 0],
            "Total_Samples": [100, 100],
        }
    )
    copies = {"chr1A": np.array([[100, 100, 1]], dtype=np.int64)}
    profile = count_drop_profile(
        sites,
        copies,
        (0.9,),
        alpha=1e-6,
        flank_bp=100,
        flank_bin_bp=50,
        body_bins=2,
    )
    body = profile[(profile["region"] == "body") & (profile["bin"] == 2)].iloc[0]
    upstream = profile[(profile["region"] == "upstream") & (profile["bin"] == 1)].iloc[0]
    assert body["n_assignments"] == 1
    assert body["n_drop"] == 1
    assert body["frac_drop"] == 1
    assert upstream["n_assignments"] == 1
    assert upstream["n_drop"] == 0
    assert upstream["frac_drop"] == 0


def test_copy_sets_keep_every_te_and_the_intact_subset(tmp_path):
    from genetics.genomics.variant.te_drop_profile import load_te_copy_sets

    gff = tmp_path / "te.gff3"
    gff.write_text(
        "\n".join(
            [
                "chr1A\t.\trepeat_region\t10\t20\t.\t+\t.\tID=a;status=complete",
                "chr1A\t.\trepeat_region\t30\t40\t.\t-\t.\tID=b;status=fragmented",
                "chr1A\t.\trepeat_fragment\t50\t60\t.\t+\t.\tID=c",
                "chr1A\t.\tnested_repeat\t70\t80\t.\t+\t.\tID=d;status=complete;soloLTR=soloLTR",
                "chr1A\t.\tgene\t1\t2\t.\t+\t.\tID=e",
                "",
            ]
        )
    )
    all_copies, intact = load_te_copy_sets(gff)
    assert list(all_copies["chr1A"][:, 0]) == [10, 30, 50, 70]
    assert all_copies["chr1A"][1, 2] == -1
    assert len(intact["chr1A"]) == 1
    assert list(intact["chr1A"][0, :2]) == [10, 20]


def test_looser_p_threshold_keeps_the_intermediate_site():
    from genetics.genomics.variant.mac_het_excess import p_excess_het_binomial
    from genetics.genomics.variant.te_drop_profile import count_drop_profile

    p_value = float(p_excess_het_binomial(8, 100, 0.95, n_diploid=1000))
    assert 0 < p_value < 1
    loose_alpha = p_value * 10 if p_value * 10 < 1 else (p_value + 1) / 2
    sites = pd.DataFrame(
        {
            "ref_chrom": ["chr1A"],
            "ref_pos": [100],
            "MAC": [100],
            "HET_REF_ALT_CTS": [8],
            "Total_Samples": [1000],
        }
    )
    copies = {"chr1A": np.array([[100, 100, 1]], dtype=np.int64)}
    profile = count_drop_profile(
        sites,
        copies,
        (0.95,),
        alphas=(p_value / 10, loose_alpha),
        flank_bp=100,
        flank_bin_bp=50,
        body_bins=2,
    )
    body = profile[profile["region"] == "body"]
    strict = body[body["alpha"] < p_value].iloc[0]
    loose = body[body["alpha"] > p_value].iloc[0]
    assert strict["n_assignments"] == loose["n_assignments"] == 1
    assert strict["n_drop"] == 0
    assert loose["n_drop"] == 1


def test_maf_filter_uses_within_subgenome_denominator():
    from genetics.genomics.variant.te_drop_profile import filter_sites_by_maf

    sites = pd.DataFrame(
        {
            "MAC": [1, 11, 21, 40],
            "Total_Samples": [5125, 5125, 5125, 2512],
        }
    )
    kept = filter_sites_by_maf(sites, 0.002)
    # 0.002 * 2 * 5125 = 20.5, so MAC 21 is the first that passes on the A panel.
    assert kept["MAC"].tolist() == [21, 40]
    # The last site is MAF 0.00796 on a 2512-sample panel, so it passes too.
    assert filter_sites_by_maf(sites, 0.0).shape[0] == 4


def test_several_f_and_several_p_together_are_rejected():
    import pytest

    from genetics.genomics.variant.te_drop_profile import count_drop_profile
    from infra.utils.errors import DataLoadError

    sites = pd.DataFrame(
        {
            "ref_chrom": ["chr1A"],
            "ref_pos": [100],
            "MAC": [10],
            "HET_REF_ALT_CTS": [10],
            "Total_Samples": [100],
        }
    )
    copies = {"chr1A": np.array([[100, 100, 1]], dtype=np.int64)}
    with pytest.raises(DataLoadError):
        count_drop_profile(
            sites,
            copies,
            (0.2, 0.9),
            alphas=(1e-6, 0.1),
            flank_bp=100,
            flank_bin_bp=50,
            body_bins=2,
        )
