"""Allocation and low-MAC three-class rules for v1_check_mac_dist."""

import numpy as np
import pandas as pd

from genetics.genomics.variant.v1_check_mac_dist import (
    allocate_largest_remainder,
    classify_genotype_counts,
    read_gcount_files,
)


def _counts():
    return pd.DataFrame(
        {
            "chrom": ["chr001", "chr002", "chr003", "chr044"],
            "sub_genome": ["A", "B", "D", "Others"],
            "n_samples": [5470, 5470, 5270, 5704],
            "n_snp_keep80": [10, 10, 10, 0],
        }
    )


def test_largest_remainder_sum_with_tie_break_and_empty_row():
    alloc = allocate_largest_remainder(_counts(), target_total=10, base_seed=20261222, seed_step=1009)

    assert alloc["target_sites"].tolist() == [4, 3, 3, 0]
    assert int(alloc["target_sites"].sum()) == 10
    assert alloc.loc[alloc["chrom"] == "chr044", "allocation_status"].item() == "empty_counts_row"
    assert alloc["seed"].tolist() == [20261222 + 1009 * n for n in (1, 2, 3, 44)]
    # Re-running from the same inputs must reproduce the same allocation.
    again = allocate_largest_remainder(_counts(), target_total=10, base_seed=20261222, seed_step=1009)
    pd.testing.assert_frame_equal(alloc, again)


def test_classes_exclusions_and_mac1_mac2_preserved():
    df = pd.DataFrame(
        {
            "chrom": ["chr001"] * 7,
            "pos": np.arange(7),
            "site_id": [f"s{i}" for i in range(7)],
            "hom_ref": [0, 5, 1, 2, 2, 3, 0],
            "n_het": [0, 0, 2, 1, 2, 0, 1],
            "hom_alt": [0, 0, 1, 0, 1, 1, 2],
        }
    )
    out = classify_genotype_counts(df)

    assert out["category"].tolist() == [
        "all_missing",
        "mac0",
        "equal_frequency",
        "Het_only",
        "Mixed",
        "Hom_only",
        "Het_only",
    ]
    assert out.loc[0, ["AN", "MAC", "H", "R"]].tolist() == [0, 0, 0, 0]
    assert out.loc[1, "MAC"] == 0
    assert out.loc[2, ["ref_allele", "alt_allele"]].tolist() == [4, 4]
    assert out.loc[3, ["MAC", "H", "R"]].tolist() == [1, 1, 0]
    assert out.loc[4, ["MAC", "H", "R"]].tolist() == [4, 2, 1]
    assert out.loc[5, ["MAC", "H", "R"]].tolist() == [2, 0, 1]
    # MAC 1 and MAC 2 sites must remain plotted; there is no MAC >= 3 gate.
    assert out.loc[3, "is_plotted"] and out.loc[5, "is_plotted"]
    assert set(out["category"].unique()) == {
        "all_missing",
        "mac0",
        "equal_frequency",
        "Het_only",
        "Mixed",
        "Hom_only",
    }


def test_read_gcount_files_normalises_plink2_columns(tmp_path):
    path = tmp_path / "chr002.thin.gcount"
    path.write_text(
        "#CHROM\tPOS\tID\tHOM_REF_CT\tHET_REF_ALT_CTS\tTWO_ALT_GENO_CTS\n"
        "2\t100\t2-100\t10\t2\t1\n"
    )

    out = read_gcount_files([path])

    assert out.loc[0, "chrom"] == "chr002"
    assert out.loc[0, ["pos", "hom_ref", "n_het", "hom_alt"]].tolist() == [100, 10, 2, 1]
