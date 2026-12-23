"""Uncertainty of the variant-discovery saturation curve."""

import itertools

import numpy as np
import pandas as pd
import pytest

from genetics.genomics.variant.saturation_uncertainty import (
    analytic_polymorphism_curve,
    carrier_csr_from_coo,
    discovery_curve_from_rank,
    n_for_fraction,
    n_for_share_by_replicate,
    summarize_permutations,
)
from genetics.genomics.variant.site_saturation import rarefaction_polymorphic_counts


def _counts(rows):
    return pd.DataFrame(rows, columns=["hom_ref", "het", "hom_alt", "missing"])


def test_analytic_expectation_matches_rarefaction():
    counts = _counts(
        [
            (10, 1, 0, 1),
            (8, 2, 1, 1),
            (12, 0, 0, 0),
            (5, 3, 1, 3),
        ]
    )
    total = 12
    sizes = [1, 2, 5, 12]
    analytic = analytic_polymorphism_curve(counts, sizes, total_samples=total)
    rare = rarefaction_polymorphic_counts(counts, sizes, total_samples=total)
    assert analytic["expected_mac1"].to_numpy() == pytest.approx(rare["n_mac1"].to_numpy())
    assert analytic["expected_mac2"].to_numpy() == pytest.approx(rare["n_mac2"].to_numpy())


def test_analytic_variance_is_zero_at_full_sample_size():
    counts = _counts([(10, 1, 0, 1), (8, 2, 1, 1)])
    curve = analytic_polymorphism_curve(counts, [12], total_samples=12)
    assert curve["sd_indep_mac1"].iloc[0] == pytest.approx(0.0, abs=1e-9)


def test_analytic_variance_matches_binomial_for_one_site():
    # A single site with one carrier out of 10: p = N/10, Var = p(1-p).
    counts = _counts([(9, 1, 0, 0)])
    curve = analytic_polymorphism_curve(counts, [2], total_samples=10)
    p = 2 / 10
    assert curve["expected_mac1"].iloc[0] == pytest.approx(p)
    assert curve["sd_indep_mac1"].iloc[0] == pytest.approx(np.sqrt(p * (1 - p)))


def test_analytic_rejects_inconsistent_totals():
    counts = _counts([(9, 1, 0, 0), (8, 1, 0, 0)])
    with pytest.raises(ValueError):
        analytic_polymorphism_curve(counts, [5], total_samples=10)


def _toy_dosage():
    return np.array(
        [
            [1, 0, 0, 0],
            [2, 0, 0, 0],
            [1, 1, 0, 0],
        ],
        dtype=np.int8,
    )


def _toy_csr(dosage):
    sites, samples, doses = [], [], []
    for site in range(dosage.shape[0]):
        for sample in range(dosage.shape[1]):
            if dosage[site, sample]:
                sites.append(site)
                samples.append(sample)
                doses.append(dosage[site, sample])
    return carrier_csr_from_coo(
        np.array(sites, dtype=np.int64),
        np.array(samples, dtype=np.int64),
        np.array(doses, dtype=np.int8),
        site_count=dosage.shape[0],
    )


def test_carrier_csr_groups_by_site():
    indptr, sample, dose = _toy_csr(_toy_dosage())
    assert indptr.tolist() == [0, 1, 2, 4]
    assert sample.tolist() == [0, 0, 0, 1]
    assert dose.tolist() == [1, 2, 1, 1]


@pytest.mark.parametrize("n_samples", [1, 2, 3])
def test_permutation_discovery_matches_enumeration(n_samples):
    dosage = _toy_dosage()
    total = dosage.shape[1]
    indptr, sample, dose = _toy_csr(dosage)

    mac1 = []
    mac2 = []
    for chosen in itertools.combinations(range(total), n_samples):
        ac = dosage[:, list(chosen)].sum(axis=1)
        mac1.append(int((ac >= 1).sum()))
        mac2.append(int((ac >= 2).sum()))
    expected = (float(np.mean(mac1)), float(np.mean(mac2)))

    sums = np.zeros(2)
    perms = 0
    for perm in itertools.permutations(range(total)):
        rank = np.empty(total, dtype=np.int64)
        rank[list(perm)] = np.arange(1, total + 1)
        curve = discovery_curve_from_rank(indptr, sample, dose, rank, [n_samples])
        sums += [curve["n_mac1"].iloc[0], curve["n_mac2"].iloc[0]]
        perms += 1
    assert sums[0] / perms == pytest.approx(expected[0])
    assert sums[1] / perms == pytest.approx(expected[1])


def test_permutation_full_sample_size_recovers_every_site():
    dosage = _toy_dosage()
    total = dosage.shape[1]
    indptr, sample, dose = _toy_csr(dosage)
    rank = np.arange(1, total + 1, dtype=np.int64)
    curve = discovery_curve_from_rank(indptr, sample, dose, rank, [total])
    # Sites 1 (two alt alleles) and 2 (two het) reach MAC>=2; site 0 never does.
    assert curve["n_mac1"].iloc[0] == 3
    assert curve["n_mac2"].iloc[0] == 2


def test_summarize_permutations_reports_band_and_cv():
    curves = pd.DataFrame(
        {
            "perm": np.repeat([0, 1, 2, 3], 2),
            "n_samples": np.tile([10, 20], 4),
            "n_mac1": [10, 90, 12, 95, 14, 99, 16, 100],
            "n_mac2": [5, 50, 6, 55, 7, 60, 8, 65],
        }
    )
    out = summarize_permutations(curves)
    row = out.loc[out["n_samples"] == 10].iloc[0]
    assert row["mean_mac1"] == pytest.approx(13.0)
    assert row["sd_mac1"] == pytest.approx(np.std([10, 12, 14, 16], ddof=1))
    assert row["q025_mac1"] <= row["mean_mac1"] <= row["q975_mac1"]
    assert row["cv_mac1"] == pytest.approx(row["sd_mac1"] / row["mean_mac1"] * 100.0)
    assert int(row["n_perm"]) == 4


def test_n_for_fraction_interpolates_between_grid_points():
    share = pd.DataFrame(
        {"n_samples": [50, 100, 150], "frac": [0.5, 0.9, 1.0]}
    )
    assert n_for_fraction(share, "frac", 0.7) == pytest.approx(75.0)
    assert n_for_fraction(share, "frac", 0.95) == pytest.approx(125.0)
    assert np.isnan(n_for_fraction(share, "frac", 1.2))


def test_n_for_share_by_replicate_reports_spread():
    curves = pd.DataFrame(
        {
            "perm": np.repeat([0, 1, 2], 3),
            "n_samples": np.tile([10, 20, 30], 3),
            "n_mac1": [50, 96, 100, 60, 95, 100, 70, 85, 90],
            "n_mac2": [0, 0, 0, 0, 0, 0, 0, 0, 0],
        }
    )
    out = n_for_share_by_replicate(curves, n_sites_total=100, target=0.95)
    assert out.loc[out["perm"] == 0, "n_required"].iloc[0] == 20
    assert out.loc[out["perm"] == 1, "n_required"].iloc[0] == 20
    # Replicate 2 tops out at 90 % of the library and never reaches the target.
    assert np.isnan(out.loc[out["perm"] == 2, "n_required"].iloc[0])

